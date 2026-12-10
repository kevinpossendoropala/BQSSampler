#!/usr/bin/env python3
"""Run the physics checks of tests/physics/checks.yaml.

    run_check.py --bin build --work /tmp/bqs-physics pbpb_2d_all static_cell
    run_check.py --bin build --work /tmp/bqs-physics --all
    run_check.py --bin build --work /tmp/bqs-physics --all --capped     (coverage: a few events)

--bin is the build directory of a -DBQSSAMPLER_TESTING=ON build: particlizer, and
tests/ana and tests/build_df_coeff in it.

Each check gets its inputs (the surface, verified by SHA-256; the shipped Grad table,
assembled from tables/grad_coeffs.dat.part_* once and kept in $BQS_PHYSICS_CACHE,
default ~/.cache/bqs-physics; the Chapman-Enskog table, made by build_df_coeff), writes
one config for particlizer and ana, runs them and compares (compare.py). The numbers go
to <work>/<check>/result.json, a Markdown report to --report (default: standard output).

A check fails only if a program fails, an output is malformed, an input does not match
its checksum, a particle is off its mass shell, an event of a conserved mode misses its
target, or a quantity is outside a tolerance of tests/physics/tolerances.yaml. That file
is empty: every comparison is measured and shown, none is judged yet.

With --capped each check runs for a few events with a small momentum grid and only the
form of the outputs is checked (used by the coverage build).
"""

import argparse
import hashlib
import json
import lzma
import os
import pathlib
import platform
import shutil
import subprocess
import sys
import time

import numpy as np
import yaml

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parent.parent
sys.path.insert(0, str(HERE))
import compare as cmp  # noqa: E402


class CheckFailed(Exception):
    pass


# ---------------------------------------------------------------------------- inputs
def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def cache_dir():
    d = pathlib.Path(
        os.environ.get("BQS_PHYSICS_CACHE", pathlib.Path.home() / ".cache" / "bqs-physics")
    )
    d.mkdir(parents=True, exist_ok=True)
    return d


def grad_table(spec):
    """The shipped Grad table, assembled from its parts in the repository (once)."""
    out = cache_dir() / "grad_coeffs.dat"
    if out.exists() and sha256(out) == spec["sha256"]:
        return out
    parts = sorted((REPO / "tables").glob("grad_coeffs.dat.part_*"))
    if not parts:
        raise CheckFailed("tables/grad_coeffs.dat.part_* are not in the checkout")
    tmp = out.with_suffix(".tmp")
    with open(tmp, "wb") as f:
        for p in parts:
            with open(p, "rb") as part:
                shutil.copyfileobj(part, f, 1 << 24)
    if sha256(tmp) != spec["sha256"]:
        tmp.unlink()
        raise CheckFailed("the assembled grad_coeffs.dat does not match its checksum")
    tmp.replace(out)
    return out


def surface_file(name, spec, check_dir, scale_diffusion=1.0):
    """The surface of a check, decompressed or generated, in check_dir; scale_diffusion
    multiplies its diffusion currents (to make their delta-f visible)."""
    out = check_dir / "freeze_out.dat"
    if "generated" in spec:
        out.write_text(static_cell_surface())
        return out
    with lzma.open(HERE / spec["file"], "rb") as src, open(out, "wb") as dst:
        shutil.copyfileobj(src, dst)
    if sha256(out) != spec["sha256"]:
        raise CheckFailed(f"surface {name} does not match its checksum")
    if scale_diffusion != 1.0:
        scale_diffusion_columns(out, int(spec["dimension"]), scale_diffusion)
    return out


def scale_diffusion_columns(path, dimension, factor):
    """Multiply the 12 diffusion columns of a ccakev2 surface (0-based 27-38 in 2D, 32-43 in 3D)."""
    first = 27 if dimension == 2 else 32
    lines = []
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                lines.append(line)
                continue
            v = line.split()
            for c in range(first, first + 12):
                v[c] = repr(float(v[c]) * factor)
            lines.append(" ".join(v) + "\n")
    path.write_text("".join(lines))


def static_cell_surface():
    """One cell at rest (ccakev2, 2D): V = 1000 fm^3, T = 150 MeV, mu_B = 200 MeV, no viscosity."""
    hbarc = 0.1973269718
    cols = [
        1,
        0,
        0,
        1,
        0,
        0,
        1000.0,
        0,
        0,
        0,
        0,
        0,
        0,
        1.0,
        0,
        0,  # dsigma, u, m/sigma, Pi, pi, tau x y
        1.0,
        1.0,
        0.150,
        0.200 / hbarc,
        0,
        0,
        1.4,
        0.2,
        0,
        0,
        0,
    ] + [0] * 12
    return "# 0 0 0\n" + " ".join(repr(float(c)) for c in cols) + "\n"


def tables_dir(kind, settings, check_dir, bins):
    """A tables directory for one check: links to the tracked small tables, the Grad table,
    and for kind ce the Chapman-Enskog table made by the generator."""
    d = check_dir / "tables"
    d.mkdir(exist_ok=True)
    for f in (REPO / "tables").glob("*.dat"):
        if not (d / f.name).exists():
            (d / f.name).symlink_to(f)
    grad = grad_table(settings["grad_table"])
    if not (d / "grad_coeffs.dat").exists():
        (d / "grad_coeffs.dat").symlink_to(grad)
    if kind == "ce":
        gen = run_generator(settings["generator"], settings["generator_dir"], bins)
        label = settings["generator"]["charge_label"]
        for name in (f"grad_coeffs_{label}.dat", f"ce_coeffs_{label}.dat"):
            if not (d / name).exists():
                (d / name).symlink_to(gen / name)
    return d


# ---------------------------------------------------------------------------- running
def write_config(path, keys):
    with open(path, "w") as f:
        for k, v in keys.items():
            f.write(f"{k} {v}\n")


def run(cmd, cwd, log, threads):
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    t0 = time.time()
    with open(log, "w") as out:
        rc = subprocess.run(cmd, cwd=cwd, stdout=out, stderr=subprocess.STDOUT, env=env).returncode
    seconds = time.time() - t0
    if rc != 0:
        raise CheckFailed(f"{pathlib.Path(cmd[0]).name} exited with {rc} (see {log})")
    return seconds


def run_generator(spec, work, bins, threads=None):
    """build_df_coeff on the grid of checks.yaml; returns its directory."""
    label = spec["charge_label"]
    if (work / f"ce_coeffs_{label}.dat").exists():
        return work
    work.mkdir(parents=True, exist_ok=True)
    tables = work / "tables"
    tables.mkdir(exist_ok=True)
    for f in (REPO / "tables").glob("*.dat"):
        if not (tables / f.name).exists():
            (tables / f.name).symlink_to(f)
    T = spec["T"]
    keys = {
        "tables_path": tables,
        "charge_label": label,
        "use_B": "true",
        "use_Q": "true",
        "use_S": "true",
        "T_min": T[0],
        "T_max": T[1],
        "T_pts": T[2],
    }
    for c in ("muB", "muQ", "muS"):
        lo, hi, n = spec[c]
        keys.update({f"{c}_min": lo, f"{c}_max": hi, f"{c}_pts": n})
    write_config(work / "generator.cfg", keys)
    run(
        [str(bins["generator"]), "generator.cfg"],
        work,
        work / "generator.log",
        threads or os.cpu_count(),
    )
    return work


def log_number(log_text, key, after=None):
    """The number after `after` on the first line containing `key`."""
    for line in log_text.splitlines():
        if key in line:
            rest = line.split(after if after else key, 1)[1]
            return float(rest.replace(",", " ").split()[0])
    return None


def check_output_form(events, dimension, y_max):
    """Mass shell, finite numbers, the rapidity window in 2D. Raises CheckFailed."""
    d = events["data"]
    if d.size == 0:
        return {"particles": 0}
    if not np.all(np.isfinite(d)):
        raise CheckFailed("non-finite number in the output")
    m, E, px, py, pz = d[:, 5], d[:, 6], d[:, 7], d[:, 8], d[:, 9]
    shell = np.abs(E * E - px * px - py * py - pz * pz - m * m)
    if shell.max() > 1e-7:
        raise CheckFailed(f"particle off its mass shell by {shell.max():.2e} GeV^2")
    info = {"particles": int(len(d)), "largest_mass_shell_residual": float(shell.max())}
    if dimension == 2:
        y = 0.5 * np.log((E + pz) / (E - pz))
        if np.abs(y).max() > y_max + 1e-7:
            raise CheckFailed(f"particle at |y| = {np.abs(y).max():.6f} beyond y_max {y_max}")
    return info


def read_events(path):
    """Per-event particle arrays (pid t x y z mass E px py pz); raises CheckFailed if malformed."""
    events, rows, open_event = [], [], False
    with open(path) as f:
        for line in f:
            if line.startswith("# event "):
                if open_event:
                    raise CheckFailed("event not closed")
                open_event, rows = True, []
            elif line.startswith(" end "):
                if not open_event:
                    raise CheckFailed("end without event")
                events.append(np.array(rows, dtype=float).reshape(-1, 10))
                open_event = False
            else:
                if not open_event:
                    raise CheckFailed("particle line outside an event")
                rows.append(line.split())
    if open_event:
        raise CheckFailed("last event not closed")
    data = np.concatenate(events) if events else np.zeros((0, 10))
    return {"events": events, "data": data}


def pdg_mesons():
    """((B, S, Q), mass) of every meson with a mass in tables/pdg.dat."""
    out = []
    with open(REPO / "tables" / "pdg.dat") as f:
        for line in f:
            fields = line.split()
            if len(fields) == 12 and float(fields[5]) == 0 and float(fields[2]) > 0:
                out.append(((0.0, float(fields[6]), float(fields[10])), float(fields[2])))
    return out


def pdg_charges():
    out = {}
    with open(REPO / "tables" / "pdg.dat") as f:
        for line in f:
            fields = line.split()
            if len(fields) == 12:
                out[int(fields[0])] = (float(fields[5]), float(fields[6]), float(fields[10]))
    return out


# ---------------------------------------------------------------------------- checks
def provenance(bins):
    info = {"python": platform.python_version(), "machine": platform.machine()}
    try:
        info["cpu"] = next(
            line.split(":", 1)[1].strip()
            for line in open("/proc/cpuinfo")
            if line.startswith("model name")
        )
    except (OSError, StopIteration):
        pass
    try:
        info["commit"] = subprocess.run(
            ["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True
        ).stdout.strip()
    except OSError:
        pass
    for k, v in bins.items():
        if v.exists():
            info[f"sha256_{k}"] = sha256(v)
    cache = pathlib.Path(bins["particlizer"]).parent / "CMakeCache.txt"
    if cache.exists():
        for line in cache.read_text().splitlines():
            if line.startswith(
                ("CMAKE_CXX_COMPILER:", "CMAKE_CXX_FLAGS:", "BQSSAMPLER_ARCH:", "CMAKE_BUILD_TYPE:")
            ):
                k, _, v = line.partition("=")
                info[k.split(":")[0]] = v
    return info


def base_keys(settings, check, surface, capped):
    keys = dict(settings["defaults"]["sampler"])
    keys["dimension"] = surface["dimension"]
    keys["eos_column"] = surface["eos_column"]
    keys.update(check.get("sampler", {}))
    keys["samples"] = (
        settings["defaults"]["capped"]["samples"] if capped else check.get("samples", 100)
    )
    return keys


def check_analytical(name, check, settings, check_dir, bins, threads, capped):
    surface = settings["surfaces"][check["surface"]]
    keys = base_keys(settings, check, surface, capped)
    keys["input_file"] = surface_file(
        check["surface"], surface, check_dir, check.get("scale_diffusion", 1.0)
    )
    keys["tables_path"] = tables_dir(check.get("tables", "grad"), settings, check_dir, bins)
    keys["output_file"] = check_dir / "sampler.dat"
    keys["negative_output_file"] = check_dir / "sampler_neg.dat"
    ana = dict(settings["defaults"]["analytical"])
    if capped:
        ana.update(settings["defaults"]["capped"]["analytical"])
    keys.update(ana)
    keys["ana_output_file"] = check_dir / "ana.dat"
    keys["omp_threads"] = threads
    write_config(check_dir / "config.cfg", keys)

    result = {"times": {}}
    result["times"]["particlizer"] = run(
        [str(bins["particlizer"]), "config.cfg"], check_dir, check_dir / "particlizer.log", 1
    )
    result["times"]["ana"] = run(
        [str(bins["ana"]), "config.cfg"], check_dir, check_dir / "ana.log", threads
    )
    log = (check_dir / "particlizer.log").read_text()
    result["log"] = {
        "cooper_frye_B": log_number(log, "Cooper-Frye surface integral", "B = "),
        "cooper_frye_S": log_number(log, "Cooper-Frye surface integral", "S = "),
        "cooper_frye_Q": log_number(log, "Cooper-Frye surface integral", "Q = "),
        "net_B_hydro": log_number(log, "Net baryon over the surface", "hydro "),
        "net_B_gas": log_number(log, "Net baryon over the surface", "gas "),
        "average_B": log_number(log, "[check_total_charge_average]", "Avg B: "),
        "skipped_cells": log_number(log, "Skipped ", "Skipped "),
        "cells_without_deltaf_coefficients": log_number(
            log, "cells have (T, mu) next to delta-f", "Warning: "
        )
        or 0,
    }
    ana_log = (check_dir / "ana.log").read_text()
    result["log"]["ana_cells_without_deltaf_coefficients"] = (
        log_number(ana_log, "cells have (T, mu) next to", "Warning: ") or 0
    )
    events = read_events(check_dir / "sampler.dat")
    result["events"] = len(events["events"])
    if result["events"] != int(keys["samples"]):
        raise CheckFailed(f"{result['events']} events written, {keys['samples']} asked")
    result["form"] = check_output_form(events, int(surface["dimension"]), float(keys["y_max"]))
    result["sha256_sampler_output"] = sha256(check_dir / "sampler.dat")
    if capped:
        return result, None
    comparison = cmp.compare(str(check_dir / "config.cfg"))
    result["comparison"] = cmp.to_json(comparison)
    result["notebook_verdict"] = cmp.notebook_verdict(comparison)
    rows = result["comparison"]["rows"]
    result["summary"] = {
        "largest_abs_pull": max(
            (
                max(abs(r["pull_N"]), abs(r["pull_mean_pT"]), abs(r["pull_v2"]))
                for r in rows
                if r.get("compared")
            ),
            default=None,
        ),
        "smallest_p_pT": min((r["p_pT"] for r in rows if r.get("compared")), default=None),
    }
    return result, cmp.markdown(comparison)


def check_conserved(name, check, settings, check_dir, bins, threads, capped):
    surface = settings["surfaces"][check["surface"]]
    charges = pdg_charges()
    result, lines = {"methods": {}}, []
    for method in check["methods"]:
        d = check_dir / method
        d.mkdir(exist_ok=True)
        keys = base_keys(settings, check, surface, capped)
        keys["sampling_method"] = method
        keys["input_file"] = surface_file(check["surface"], surface, d)
        keys["tables_path"] = tables_dir(check.get("tables", "grad"), settings, d, bins)
        keys["output_file"] = d / "sampler.dat"
        write_config(d / "config.cfg", keys)
        seconds = run([str(bins["particlizer"]), "config.cfg"], d, d / "particlizer.log", 1)
        log = (d / "particlizer.log").read_text()
        if "exact charge conservation may be violated" in log:
            raise CheckFailed(f"{method}: the sampler could not deliver a fixed yield")
        target = {c: log_number(log, "Conservation target", f"{c} = ") for c in "BSQ"}
        events = read_events(d / "sampler.dat")
        form = check_output_form(events, int(surface["dimension"]), float(keys["y_max"]))
        off = {c: 0 for c in "BSQ"}
        for ev in events["events"]:
            net = [0.0, 0.0, 0.0]
            for pid in ev[:, 0].astype(int):
                for k in range(3):
                    net[k] += charges[pid][k]
            for k, c in enumerate("BSQ"):
                if net[k] != target[c]:
                    off[c] += 1
        result["methods"][method] = {
            "target": target,
            "events": len(events["events"]),
            "events_off_target": off,
            "seconds": seconds,
            "form": form,
        }
        checked = "BSQ" if method == "conserved_charge" else "B"
        bad = {c: off[c] for c in checked if off[c]}
        lines.append(
            f"- `{method}`: target B = {target['B']:g}, S = {target['S']:g}, Q = {target['Q']:g}; "
            f"{len(events['events'])} events, {form['particles']} particles; events off target: "
            + ", ".join(f"{c} {off[c]}" for c in checked)
        )
        if bad:
            raise CheckFailed(f"{method}: events off target {bad}")
    return result, "\n".join(lines) + "\n"


def check_generator(name, check, settings, check_dir, bins, threads, capped):
    spec = settings["generator"]
    t0 = time.time()
    gen = run_generator(spec, settings["generator_dir"], bins, threads)
    seconds = time.time() - t0
    label = spec["charge_label"]
    g = np.loadtxt(gen / f"grad_coeffs_{label}.dat", comments="#")
    ce = np.loadtxt(gen / f"ce_coeffs_{label}.dat", comments="#")
    # the shipped table: 31 x 31 x 31 x 51 points, mu from -2 in steps of 2/15, T from 0.1 in steps of 0.004
    index = {}
    for r, row in enumerate(g):
        i, j, k = (int(round((row[c] + 2.0) * 7.5)) for c in range(3))
        l_ = int(round((row[3] - 0.1) / 0.004))
        index[((i * 31 + j) * 31 + k) * 51 + l_] = r
    shipped = np.full_like(g, np.nan)
    with open(grad_table(settings["grad_table"])) as f:
        f.readline()
        for n, line in enumerate(f):
            r = index.get(n)
            if r is not None:
                shipped[r] = np.array(line.split(), dtype=float)
    if np.isnan(shipped[:, :4]).any():
        raise CheckFailed("a generator point is not a point of the shipped table")
    if np.abs(shipped[:, :4] - g[:, :4]).max() > 1e-9:
        raise CheckFailed("generator and shipped grid points differ")
    # NaN marks the points without an ideal hadron gas: check that they are exactly the
    # points where a meson's chemical potential |Q muQ + S muS| reaches its mass
    mesons = np.array([(m, q, s) for (b, s, q), m in pdg_mesons()])
    condensed = np.array(
        [np.any(np.abs(mesons[:, 1] * r[1] + mesons[:, 2] * r[2]) >= mesons[:, 0]) for r in g]
    )
    grad_nan = ~np.isfinite(g[:, 4:]).all(axis=1)
    ce_nan = ~np.isfinite(ce[:, 4:9]).all(axis=1)
    if np.any(condensed & ~grad_nan) or np.any(condensed & ~ce_nan):
        raise CheckFailed("a point where a meson is condensed has coefficients (expected NaN)")
    grad_failed = int((grad_nan & ~condensed).sum())
    ce_failed = int((ce_nan & ~condensed).sum())
    ok = ~grad_nan
    if not ok.any():
        raise CheckFailed("no generator point with coefficients")
    diff = np.abs(g[ok, 4:] - shipped[ok, 4:]).max(axis=0) / np.abs(shipped[ok, 4:]).max(axis=0)
    result = {
        "points": int(len(g)),
        "seconds": seconds,
        "points_compared": int(ok.sum()),
        "largest_difference_over_column_scale": [float(x) for x in diff],
        "points_with_a_condensed_meson": int(condensed.sum()),
        "grad_points_without_solution": grad_failed,
        "chapman_enskog_points_without_solution": ce_failed,
    }
    names = [
        "A_T",
        "A_E",
        "A_b",
        "A_q",
        "A_s",
        "A_V_bb",
        "A_V_bq",
        "A_V_bs",
        "A_V_qq",
        "A_V_qs",
        "A_V_ss",
        "A_q_b",
        "A_q_q",
        "A_q_s",
    ]
    lines = [
        f"{len(g)} points, every one a point of the shipped table; {int(condensed.sum())} of them have a meson whose "
        "chemical potential reaches its mass and are NaN in both tables, as they should be. At the other "
        f"{int(ok.sum())}, the largest |generated - shipped| over the largest |shipped| of each column:",
        "",
        "| " + " | ".join(names) + " |",
        "|" + "---|" * len(names),
        "| " + " | ".join(f"{x:.1e}" for x in diff) + " |",
        "",
        f"No solution (NaN) elsewhere: Grad {grad_failed}, Chapman-Enskog bulk {ce_failed} points.",
    ]
    return result, "\n".join(lines) + "\n"


KINDS = {"analytical": check_analytical, "conserved": check_conserved, "generator": check_generator}


# ---------------------------------------------------------------------------- tolerances
def judge(name, result, tolerances):
    """Apply tests/physics/tolerances.yaml (empty: nothing is judged). Returns failures."""
    failures = []
    for quantity, limit in (tolerances or {}).get(name, {}).items():
        value = result.get("summary", {}).get(quantity)
        if value is None:
            failures.append(f"{quantity}: not measured")
        elif quantity.startswith("largest") and value > limit:
            failures.append(f"{quantity} = {value:.3g} > {limit}")
        elif quantity.startswith("smallest") and value < limit:
            failures.append(f"{quantity} = {value:.3g} < {limit}")
    return failures


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("checks", nargs="*")
    parser.add_argument("--all", action="store_true", help="every check of checks.yaml")
    parser.add_argument("--bin", required=True, help="build directory with particlizer and tests/")
    parser.add_argument("--work", required=True, help="directory for the runs")
    parser.add_argument(
        "--threads", type=int, default=os.cpu_count(), help="threads of ana and the generator"
    )
    parser.add_argument("--capped", action="store_true", help="a few events, small grid: form only")
    parser.add_argument("--report", help="write the Markdown report here (appended)")
    args = parser.parse_args(argv)

    settings = yaml.safe_load((HERE / "checks.yaml").read_text())
    tolerances = yaml.safe_load((HERE / "tolerances.yaml").read_text()) or {}
    names = list(settings["checks"]) if args.all else args.checks
    unknown = [n for n in names if n not in settings["checks"]]
    if unknown or not names:
        parser.error(f"unknown or no checks: {unknown}; known: {list(settings['checks'])}")
    b = pathlib.Path(args.bin).resolve()
    bins = {
        "particlizer": b / "particlizer",
        "ana": b / "tests" / "ana",
        "generator": b / "tests" / "build_df_coeff",
    }
    work = pathlib.Path(args.work).resolve()
    work.mkdir(parents=True, exist_ok=True)
    prov = provenance(bins)
    # One generator run per call, shared by the checks that need its tables; --capped
    # (coverage, without optimisation) uses the smaller grid of defaults.capped.generator.
    if args.capped:
        settings["generator"] = {
            **settings["generator"],
            **settings["defaults"]["capped"]["generator"],
        }
    settings["generator_dir"] = work / ("_generator_capped" if args.capped else "_generator")
    if settings["generator_dir"].exists():
        shutil.rmtree(settings["generator_dir"])

    report = [f"## BQSSampler physics checks{' (capped)' if args.capped else ''}", ""]
    failed = []
    for name in names:
        check = settings["checks"][name]
        check_dir = work / name
        if check_dir.exists():
            shutil.rmtree(check_dir)
        check_dir.mkdir(parents=True)
        t0 = time.time()
        try:
            result, text = KINDS[check["kind"]](
                name, check, settings, check_dir, bins, args.threads, args.capped
            )
            problems = [] if args.capped else judge(name, result, tolerances)
            status = "failed: " + "; ".join(problems) if problems else "measured"
        except CheckFailed as e:
            result, text, status = {}, None, f"failed: {e}"
        if status.startswith("failed"):
            failed.append(name)
        result.update(
            {
                "check": name,
                "status": status,
                "seconds": time.time() - t0,
                "provenance": prov,
                "capped": args.capped,
            }
        )
        (check_dir / "result.json").write_text(
            json.dumps(cmp.to_json(result), indent=1, default=str)
        )
        report += [f"### {name}: {status}", ""]
        if text:
            report += [text]
        print(f"{name}: {status} ({time.time() - t0:.0f} s)", file=sys.stderr)

    text = "\n".join(report) + "\n"
    if args.report:
        with open(args.report, "a") as f:
            f.write(text)
    else:
        print(text)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
