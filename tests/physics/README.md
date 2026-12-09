# Physics checks

Whole runs of the sampler compared with something independent of it. They take seconds to
minutes each, so they are not unit tests: `.github/workflows/physics.yml` runs them nightly, by
hand, and on pull requests that change the code or the tables.

```bash
# a build with the tests on: particlizer, tests/ana and tests/build_df_coeff
cmake -S . -B build -DBQSSAMPLER_TESTING=ON && cmake --build build -j
python3 tests/physics/run_check.py --bin build --work /tmp/bqs-physics --all
python3 tests/physics/run_check.py --bin build --work /tmp/bqs-physics pbpb_2d_all static_cell
```

Python needs numpy, scipy and PyYAML. The shipped Grad table is assembled from
`tables/grad_coeffs.dat.part_*` once, checked against its SHA-256, and kept in
`$BQS_PHYSICS_CACHE` (default `~/.cache/bqs-physics`). The report is Markdown; the numbers of
each check are in `<work>/<check>/result.json`, with the commit, compiler, flags, CPU, seed and
the SHA-256 of the sampler output.

| Check | Surface | What is compared |
|---|---|---|
| `static_cell` | one cell at rest, ideal gas | sampler against `ana` for pi+-, K+-, p, pbar, Lambda |
| `pbpb_2d_ideal` | Pb+Pb, B/S/Q, diffusion (`pbpb_2d/README.md`) | the same, no delta-f; positive and negative (p.dsigma < 0) parts |
| `pbpb_2d_shear`, `_bulk`, `_bulk_ce`, `_diffusion` | same | one delta-f term at a time (Grad bulk, Chapman-Enskog bulk, B/S/Q diffusion) |
| `pbpb_2d_diffusion_x100` | same, diffusion currents x 100 | the diffusion term where it shows: at the surface's own strength it moves the yields by less than 0.1% |
| `pbpb_2d_all`, `_all_nonorm` | same | all terms, with and without `normalize_deltaf` |
| `pbpb_2d_conserved` | same | `conserved_charge` (B, S, Q) and `conserved_baryon` (B): the net charges of every event against the target |
| `generator` | none | `build_df_coeff` on 38,192 points of the shipped grid: NaN exactly where a meson's chemical potential reaches its mass (no ideal hadron gas), the shipped Grad table everywhere else; it also makes the Chapman-Enskog table of `pbpb_2d_bulk_ce` |

**Sampler against `ana`** (`compare.py`, the comparison of `analytical/compare_sampler.ipynb`):
per species and part, the yield, <pT> and v1..v4 (event plane of the analytical spectrum), with
pulls (sampler - analytical) / statistical error, and the chi2 of the binned pT spectrum. The
notebook's verdict (|pull| < 3 and p > 1e-3) is printed for information.

**What fails a check:** a program that fails, a malformed output, an input that does not match
its checksum, a particle off its mass shell or outside |y| <= y_max, an event of a conserved
mode off its target, and a quantity outside its limit in `tolerances.yaml`. That file is
empty: every comparison is measured and shown, none is judged until limits are chosen.

**Seeds.** Every check has a fixed seed, so one build on one machine gives the same output each
time. Another compiler or standard library gives other random streams: the numbers then move
within their statistical errors, and `sha256_sampler_output` in `result.json` changes. Nothing
is compared with a stored output.

**`--capped`** runs each check for two events with a small momentum grid and checks only the
form of the outputs; the coverage workflow uses it.

On Delta: `tests/physics/delta_submit.sh` (see its header).
