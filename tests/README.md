# Tests

```bash
cmake -S . -B build -DBQSSAMPLER_TESTING=ON
cmake --build build -j
ctest --test-dir build -LE quarantine     # must all pass
ctest --test-dir build -L quarantine      # known issues: expected to fail
```

`BQSSAMPLER_TESTING=ON` also builds the analytical Cooper-Frye code (`ana`) and the
delta-f table generator (`build_df_coeff`, needs OpenMP) against the same `sampler_core`
as `particlizer`. Their own CMake projects in `analytical/` and `deltaf_coeff_generator/`
are unchanged. GoogleTest is taken from the system if CMake finds it, otherwise
downloaded at configure time. A machine-independent build for CI or a mixed cluster:
`-DBQSSAMPLER_ARCH=x86-64-v3`; without link-time optimisation: `-DBQSSAMPLER_LTO=OFF`.

## What runs

| Program (`unit/`) | What it checks |
|---|---|
| `settings_test` | the config reader: comments, values with spaces, booleans, missing keys |
| `tables_test` | `Table2D`, `Table4D` (exact for multilinear data; NaN points read and counted; short or garbled files refused), the tracked weight tables, `DeltaFCoefficients` (files, labels, Grad and Chapman-Enskog columns, grid limits, cells next to NaN points) |
| `integrator_test` | the tracked Gauss-Laguerre (alpha 0-6) and Gauss-Legendre rules on polynomial moments |
| `particle_system_test` | `pdg.dat` (761 species, every baryon with its antibaryon), statistics, densities and their conventions; the quadrature against the Bessel series is printed, not judged |
| `surface_test` | CCAKE's `freeze_out.dat` columns in 2D and 3D, `eos_column`, the v1 layout, units, `u.dsigma = m/sigma`, the rebuilt `pi^{tau i}` and `q^tau`, the charge integrals |
| `lrf_test` | the rest-frame basis and the boosts of dsigma, momenta, `pi^{munu}` and `V^mu`, Milne and Cartesian |
| `deltaf_test` | shear, Grad and Chapman-Enskog bulk, and diffusion delta-f of the sampler (`include/deltaf_corrections.h`) against the covariant forms of the analytical code (`analytical/distribution.h`): two independent implementations, equal to round-off; no bulk or diffusion correction next to NaN table points |
| `analytical_test` | grids and weights, the contractions of `geometry.h`, the exact spectrum of a single cell in 2D and 3D, yields |
| `sampler_test` | whole `particlizer` runs: the same seed gives the same output, the first events of a longer run, comments, `use_mu*`, `force_temperature`, `eos_column`, `sample_negative`, Milne against Cartesian; mass shell, rapidity window and positions of every particle; `conserved_charge` and `conserved_baryon` hit their target in every event |
| `cli_test` | exit codes, refused values, the charges printed in the log, the warnings of `particlizer` and `ana` about cells next to NaN table points |
| `python_tests` | `pytest tests/python` |

The tests write a small tables directory of their own (links to the tracked particle list,
weight tables and quadrature rules, plus a 16-row synthetic delta-f table), so none of them
needs the 535 MB `grad_coeffs.dat`.

Runs use fixed seeds, and outputs are compared only between runs of one build. The random
streams of the C++ standard library and the floating-point code differ between compilers,
so no test compares with a stored output file.

## Known issues

A test in the suite `KnownIssue` (CTest label `quarantine`) states the behaviour expected
where the code does something else. These problems are reported, not fixed; CI runs them
without blocking. When one is fixed, rename its suite so that it joins the others.
