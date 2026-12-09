"""tests/physics/compare.py on small synthetic inputs with known answers."""

import math
import pathlib
import sys

import numpy as np
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "physics"))
import compare  # noqa: E402


def write_analytical(path, pid, value, pT, phi):
    """A flat 2D analytical spectrum (one y): d^3N/(dy pT dpT dphi) = value."""
    rows = [f"0 {p} {f} {value} 0\n" for p in pT for f in phi]
    path.with_name(f"ana_pid{pid}.dat").write_text("".join(rows))


def write_sampler(path, events):
    lines = []
    for i, ev in enumerate(events):
        lines.append(f"# event {i}\n")
        for pid, px, py, pz, m in ev:
            E = math.sqrt(m * m + px * px + py * py + pz * pz)
            lines.append(f"{pid} 0 0 0 0 {m} {E} {px} {py} {pz}\n")
        lines.append(f" end {i} \n")
    path.write_text("".join(lines))


def test_read_config_comments(tmp_path):
    cfg = tmp_path / "c.cfg"
    cfg.write_text("# comment\npids 211, -211 2212   # species\n\ny_max 1.0\n")
    c = compare.read_config(cfg)
    assert c == {"pids": "211, -211 2212", "y_max": "1.0"}
    assert compare.species(c) == [211, -211, 2212]


def test_load_sampler(tmp_path):
    f = tmp_path / "s.dat"
    write_sampler(f, [[(211, 0.3, 0.4, 0.0, 0.138)], [], [(2212, 1.0, 0.0, 0.5, 0.938)]])
    s = compare.load_sampler(f)
    assert s["n_events"] == 3
    assert list(s["pid"]) == [211, 2212]
    assert s["pT"][0] == pytest.approx(0.5)
    assert s["y"][0] == pytest.approx(0.0)
    assert s["phi"][1] == pytest.approx(0.0)


def test_flat_spectrum_observables(tmp_path):
    # flat in pT on [0, 3] and in phi: N = value * 2 y_max * pi pT_max^2, <pT> = 2/3 pT_max, vn = 0
    pT, phi = np.linspace(0.0, 3.0, 31), np.linspace(0, 2 * np.pi, 24, endpoint=False)
    write_analytical(tmp_path / "ana.dat", 211, 0.5, pT, phi)
    a = compare.load_analytical({"ana_output_file": str(tmp_path / "ana.dat")}, 211)
    obs = compare.analytical_observables(a, "pos", (-1.0, 1.0))
    assert obs["N"] == pytest.approx(0.5 * 2.0 * np.pi * 9.0, rel=1e-12)
    assert obs["mean_pT"] == pytest.approx(2.0, rel=1e-12)
    for n in compare.HARMONICS:
        assert obs["vn"][n] == pytest.approx(0.0, abs=1e-12)
    assert obs["N_pT"].sum() == pytest.approx(obs["N"], rel=1e-12)


def test_chi2_of_the_expectation_is_zero():
    x2, ndf, p = compare.chi2_counts(np.array([20.0, 30.0, 5.0]), [2.0, 3.0, 0.5], 10)
    assert (x2, ndf, p) == (0.0, 2, 1.0)


def test_pull():
    assert compare.pull((10.5, 0.5), 10.0) == pytest.approx(1.0)
    assert compare.pull((10.0, math.inf), 3.0) == 0.0


def test_verdict_and_markdown():
    row = {
        "part": "pos",
        "pid": 211,
        "compared": True,
        "N_sampler": 1.0,
        "N_error": 0.1,
        "N_analytical": 1.0,
        "pull_N": 0.0,
        "pull_mean_pT": 0.5,
        "pull_v2": -1.0,
        "chi2_pT": 10.0,
        "ndf_pT": 9,
        "p_pT": 0.35,
    }
    result = {"rows": [row]}
    assert compare.notebook_verdict(result) == "PASS"
    assert "| pos | 211 |" in compare.markdown(result)
    row["pull_v2"] = 3.5
    assert compare.notebook_verdict(result) == "FAIL"


def test_to_json_drops_non_finite():
    assert compare.to_json({"a": np.float64(1.5), "b": [np.int64(2), math.inf]}) == {
        "a": 1.5,
        "b": [2, None],
    }
