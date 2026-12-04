# qvdw_table_generator

Writes the hadron-gas table the sampler reads with `hrg_model qvdw`. It runs
Thermal-FIST over a (T, muB) grid and stores, for every grid node, the state
(T, muB, muQ, muS), the gas's e and nB, and the density of every species. The
sampler only reads the table; it never links Thermal-FIST.

## Build

Needs a built Thermal-FIST (>= 1.6), compiled with the same compiler. The paths
default to `/u/kpala/git_repos/fist-sampler` (set `THERMALFIST_SOURCE_DIR` and
`THERMALFIST_BUILD_DIR` otherwise); the compiler must be GCC 14:

    cmake -S qvdw_table_generator -B build_qvdw -DCMAKE_CXX_COMPILER=/opt/rh/gcc-toolset-14/root/usr/bin/g++
    cmake --build build_qvdw

## Run

    cd <output dir> && <path>/build_qvdw/qvdw_table_generator config.dat 2>&1 | grep -v QuantumNumerical

The `grep` drops millions of harmless "Bose-Einstein condensation" warnings that
Thermal-FIST prints during its constraint solve. The 60 x 210 grid with BSQ
constraints takes about 2 minutes on 8 threads; run it on a compute node.

Output, in the current directory:

- `qvdw_hrg_<label>.dat`: text; description lines, the grid, the species, one row per node
- `qvdw_hrg_<label>.bin`: the species densities
- `particle_list.iss.dat`: the particle list in the form Thermal-FIST reads

The format is described at the top of `include/qvdw_table.h`. Keep the `.dat` and
`.bin` files together.

## Config keys

| key | default | meaning |
|---|---|---|
| `tables_path` | required | where `pdg.dat` is |
| `particle_list` | `<tables_path>/pdg.dat` | must be the sampler's list (species are matched by pid) |
| `label` | `default` | output name |
| `model` | `qvdw` | or `ideal` |
| `vdw_a`, `vdw_b` | 0.329 GeV fm^3, 3.42 fm^3 | between baryons and between antibaryons |
| `widths` | `zero` | `zero`, `bw` or `ebw` |
| `quantum_statistics` | `true` | |
| `bsq_constraints` | `false` | solve muS, muQ for nS = 0 and nQ = `charge_to_baryon` nB |
| `charge_to_baryon` | 0.401 | |
| `bsq_muB_max` | 1.05 GeV | above it the constraints are not solved (packing limit); nodes keep their row's last muQ, muS |
| `T_min T_max T_pts` | 0.070 0.200 60 | GeV |
| `muB_min muB_max muB_pts` | -0.5 1.3 210 | GeV |

`muB_max` also sets the densest gas the sampler can match: cells with more nB
than the gas has at `muB_max` (for their e) count as outside the gas's domain.

## Sampler keys

| key | default | meaning |
|---|---|---|
| `hrg_model` | `ideal` | `qvdw` reads this table |
| `qvdw_table` | `<tables_path>/qvdw_hrg.dat` | the `.dat` file |
| `qvdw_match_tmu` | `false` | `true`: read each cell at the gas state with the cell's own e and nB; `false`: at the hydro's T, muB |
| `qvdw_outside_policy` | `edge` | cells the gas cannot reach: `edge` (closest gas state) or `hydro` (the hydro's T, muB) |
| `qvdw_inverse_ne`, `qvdw_inverse_nn` | 300, 400 | size of the (e, nB) grid used for matching |

Only the unconstrained sampling mode uses the table; the conserved-charge modes
compute their yields with the ideal gas.
