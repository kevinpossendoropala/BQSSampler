#!/usr/bin/env python3
"""Sampler (particlizer) against the analytical Cooper-Frye code (ana).

The same comparison as analytical/compare_sampler.ipynb, as a module and a
command-line script, without plots:

    python3 tests/physics/compare.py CONFIG [--json out.json] [--markdown out.md]

CONFIG is the config both programs were run with. For every species of `pids`
and each part (pos: p.dsigma > 0; neg: p.dsigma < 0 when sample_negative is on)
it computes, from both sides and over the same rapidity range:

    N         yield;  mean_pT;  N_pT  yield in pT bins
    v1..v4    <cos n(phi - Psi_n)>, Psi_n the event plane of the analytical spectrum
    dNdy      (3D) yield per unit rapidity in bins of the analytical y grid

and the pull (sampler - analytical) / (statistical error of the sampler) of N,
mean_pT and v2, and the chi2 of the binned pT spectrum (and dN/dy in 3D).

Nothing here decides pass or fail: the numbers are returned and printed. The
notebook's own limits (|pull| < 3, p > 1e-3) are reported as "notebook verdict"
for information.
"""

import argparse
import json
import math
import os
import sys

import numpy as np

HARMONICS = (1, 2, 3, 4)
PT_EDGES = np.linspace(0.0, 3.0, 31)
NOTEBOOK_MAX_PULL = 3.0
NOTEBOOK_MIN_PVALUE = 1e-3


def read_config(path):
    """key value lines, '#' comments: the format of the sampler's config."""
    cfg = {}
    with open(path) as f:
        for line in f:
            key, _, value = line.split("#")[0].strip().partition(" ")
            if key:
                cfg[key] = value.strip()
    return cfg


def species(cfg):
    return [int(p) for p in cfg.get("pids", cfg.get("pid", "211")).replace(",", " ").split()]


def analytical_file(cfg, tag):
    base, ext = os.path.splitext(cfg.get("ana_output_file", cfg.get("output_file")))
    return f"{base}_{tag}{ext}"


def load_analytical(cfg, pid):
    """d^3N/(dy pT dpT dphi): grids y, pT, phi and pos/neg[iy, ipT, iphi]."""
    d = np.loadtxt(analytical_file(cfg, f"pid{pid}"))
    y, pT, phi = np.unique(d[:, 0]), np.unique(d[:, 1]), np.unique(d[:, 2])
    shape = (len(y), len(pT), len(phi))
    return dict(y=y, pT=pT, phi=phi, pos=d[:, 3].reshape(shape), neg=d[:, 4].reshape(shape))


def load_sampler(path):
    """Number of events and, per particle, pid, pT, phi and rapidity."""
    n_events, rows = 0, []
    with open(path) as f:
        for line in f:
            if line[0] == "#":
                n_events += 1
            elif line[0] != " ":
                rows.append(line)
    d = np.array(" ".join(rows).split(), dtype=float).reshape(-1, 10) if rows else np.zeros((0, 10))
    E, px, py, pz = d[:, 6], d[:, 7], d[:, 8], d[:, 9]
    return dict(
        n_events=n_events,
        pid=d[:, 0].astype(int),
        pT=np.hypot(px, py),
        phi=np.arctan2(py, px),
        y=0.5 * np.log((E + pz) / (E - pz)),
    )


def y_bins(y_grid):
    """Rapidity bins for dN/dy(y): edges between the points of the analytical grid."""
    mid = 0.5 * (y_grid[1:] + y_grid[:-1])
    return mid, y_grid[1:-1]


def _spline(x, f, axis=0):
    from scipy.interpolate import CubicSpline

    return CubicSpline(x, f, axis=axis)


def analytical_observables(a, part, y_range):
    f, pT, phi = a[part], a["pT"], a["phi"]
    dphi = 2 * np.pi / len(phi)
    obs = {}
    if len(a["y"]) == 1:  # boost invariant: dN/dy times the rapidity window
        f_y = f[0] * (y_range[1] - y_range[0])
    else:
        f_y = _spline(a["y"], f).integrate(*y_range)
        edges, _ = y_bins(a["y"])
        dNdy_grid = _spline(pT, (f * pT[None, :, None]).sum(axis=2) * dphi, axis=1).integrate(
            pT[0], pT[-1]
        )
        s = _spline(a["y"], dNdy_grid)
        obs["dNdy"] = np.array(
            [s.integrate(lo, hi) / (hi - lo) for lo, hi in zip(edges[:-1], edges[1:])]
        )

    def pT_integral(g, lo=pT[0], hi=pT[-1]):
        return float(_spline(pT, g * pT).integrate(lo, hi))

    spec = f_y.sum(axis=1) * dphi
    obs["N"] = pT_integral(spec)
    obs["mean_pT"] = pT_integral(spec * pT) / obs["N"] if obs["N"] > 0 else 0.0
    obs["N_pT"] = np.array(
        [pT_integral(spec, lo, hi) for lo, hi in zip(PT_EDGES[:-1], PT_EDGES[1:])]
    )
    obs["psi"], obs["vn"] = {}, {}
    for n in HARMONICS:
        c = (f_y * np.cos(n * phi)).sum(axis=1) * dphi
        s = (f_y * np.sin(n * phi)).sum(axis=1) * dphi
        C, S = pT_integral(c), pT_integral(s)
        obs["psi"][n] = math.atan2(S, C) / n
        obs["vn"][n] = math.hypot(C, S) / obs["N"] if obs["N"] > 0 else 0.0
    return obs


def sampler_observables(s, pid, psi, y_range, y_grid):
    """Value and statistical error of each observable (Poisson counts; means: std/sqrt(n))."""
    sel = (
        (s["pid"] == pid)
        & (s["y"] >= y_range[0])
        & (s["y"] < y_range[1])
        & (s["pT"] < PT_EDGES[-1])
    )
    pT, phi, y, nev = s["pT"][sel], s["phi"][sel], s["y"][sel], s["n_events"]
    n = len(pT)

    def mean_err(x):
        return (
            (float(x.mean()), float(x.std() / np.sqrt(len(x)))) if len(x) > 1 else (0.0, math.inf)
        )

    obs = {"count": n, "N": (n / nev, math.sqrt(n) / nev), "mean_pT": mean_err(pT)}
    counts, _ = np.histogram(pT, PT_EDGES)
    obs["counts_pT"] = counts
    obs["vn"] = {k: mean_err(np.cos(k * (phi - psi[k]))) for k in HARMONICS}
    if len(y_grid) > 1:
        edges, _ = y_bins(y_grid)
        cy, _ = np.histogram(y, edges)
        obs["counts_y"] = cy
    return obs


def chi2_counts(observed, expected_per_event, n_events):
    """chi2, ndf and p-value of Poisson counts against their expectation (bins with >= 10 expected)."""
    from scipy.stats import chi2

    expected = np.asarray(expected_per_event) * n_events
    ok = expected >= 10
    if ok.sum() == 0:
        return 0.0, 0, 1.0
    x2 = float(((observed[ok] - expected[ok]) ** 2 / expected[ok]).sum())
    return x2, int(ok.sum()), float(chi2.sf(x2, ok.sum()))


def pull(value_error, reference):
    v, e = value_error
    return (v - reference) / e if e > 0 and math.isfinite(e) else 0.0


def compare(config_path):
    """All rows of the comparison, as a list of dicts."""
    cfg = read_config(config_path)
    pids = species(cfg)
    analytical = {pid: load_analytical(cfg, pid) for pid in pids}
    parts = {"pos": load_sampler(cfg["output_file"])}
    if cfg.get("sample_negative", "false").lower() in ("true", "1"):
        parts["neg"] = load_sampler(cfg["negative_output_file"])
    y_grid = analytical[pids[0]]["y"]
    if len(y_grid) == 1:
        y_range = (-float(cfg["y_max"]), float(cfg["y_max"]))
    else:
        y_range = (float(y_grid[0]), float(y_grid[-1]))

    rows = []
    for part, s in parts.items():
        nev = s["n_events"]
        for pid in pids:
            a = analytical_observables(analytical[pid], part, y_range)
            o = sampler_observables(s, pid, a["psi"], y_range, y_grid)
            row = {
                "part": part,
                "pid": pid,
                "events": nev,
                "count": o["count"],
                "N_sampler": o["N"][0],
                "N_error": o["N"][1],
                "N_analytical": a["N"],
                "mean_pT_sampler": o["mean_pT"][0],
                "mean_pT_error": o["mean_pT"][1],
                "mean_pT_analytical": a["mean_pT"],
            }
            if o["count"] < 100 and a["N"] * nev < 100:
                row["compared"] = False
                rows.append(row)
                continue
            row["compared"] = True
            row["pull_N"] = pull(o["N"], a["N"])
            row["pull_mean_pT"] = pull(o["mean_pT"], a["mean_pT"])
            for n in HARMONICS:
                row[f"v{n}_sampler"], row[f"v{n}_error"] = o["vn"][n]
                row[f"v{n}_analytical"] = a["vn"][n]
                row[f"pull_v{n}"] = pull(o["vn"][n], a["vn"][n])
            row["chi2_pT"], row["ndf_pT"], row["p_pT"] = chi2_counts(o["counts_pT"], a["N_pT"], nev)
            if "dNdy" in a:
                edges, _ = y_bins(y_grid)
                row["chi2_y"], row["ndf_y"], row["p_y"] = chi2_counts(
                    o["counts_y"], a["dNdy"] * np.diff(edges), nev
                )
            rows.append(row)
    return {"config": os.path.abspath(config_path), "rapidity_range": list(y_range), "rows": rows}


def notebook_verdict(result):
    """The notebook's PASS/FAIL, for information only."""
    for r in result["rows"]:
        if not r.get("compared"):
            continue
        if max(abs(r["pull_N"]), abs(r["pull_mean_pT"]), abs(r["pull_v2"])) >= NOTEBOOK_MAX_PULL:
            return "FAIL"
        if r["p_pT"] <= NOTEBOOK_MIN_PVALUE or r.get("p_y", 1.0) <= NOTEBOOK_MIN_PVALUE:
            return "FAIL"
    return "PASS"


def markdown(result):
    lines = [
        "| part | pid | N sampler | N analytical | pull N | pull <pT> | pull v2 | pT chi2/ndf | p |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for r in result["rows"]:
        if not r.get("compared"):
            lines.append(
                f"| {r['part']} | {r['pid']} | fewer than 100 particles: not compared | | | | | | |"
            )
            continue
        lines.append(
            f"| {r['part']} | {r['pid']} | {r['N_sampler']:.5g} ± {r['N_error']:.2g} | {r['N_analytical']:.5g} | "
            f"{r['pull_N']:.2f} | {r['pull_mean_pT']:.2f} | {r['pull_v2']:.2f} | "
            f"{r['chi2_pT']:.1f}/{r['ndf_pT']} | {r['p_pT']:.2g} |"
        )
    lines.append("")
    lines.append(
        f"Notebook verdict, for information (|pull| < {NOTEBOOK_MAX_PULL}, p > {NOTEBOOK_MIN_PVALUE}): "
        f"{notebook_verdict(result)}"
    )
    return "\n".join(lines) + "\n"


def to_json(obj):
    if isinstance(obj, dict):
        return {k: to_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_json(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, float) and not math.isfinite(obj):
        return None
    return obj


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("config")
    parser.add_argument("--json", help="write the rows here")
    parser.add_argument("--markdown", help="write the table here")
    args = parser.parse_args(argv)
    result = compare(args.config)
    text = markdown(result)
    print(text)
    if args.json:
        with open(args.json, "w") as f:
            json.dump(to_json(result), f, indent=1)
    if args.markdown:
        with open(args.markdown, "w") as f:
            f.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
