# Pb+Pb 5.02 TeV freeze-out surface with B/S/Q diffusion

`freeze_out.dat.xz`: one freeze-out surface written by CCAKE (`freeze_out.dat`, 2+1D, 40 columns:
the 39 of a 2D surface and the EoS type), 13,974 elements. SHA-256 of the decompressed file:
`1df4343dcc81c20233a42193947034c5a83b95b21d94e808496d3bb3ea333d8f`.

It is the event of CCAKE's own physics check `tests/physics/pbpb_2d` (TRENTo+ICCING event 0,
B, S and Q densities, Houston EoS from Zenodo record 6829115), evolved with baryon, strangeness
and electric-charge diffusion, so that every column the sampler reads is filled:

- diffusion: `constant_over_T2`, kappa/T^2 = 0.1 on the B, S and Q diagonal, Cattaneo relaxation
  at the local c_s^2 (`tau_q_max_over_T 1000`); shear eta/s = 0.08; bulk zeta/s from c_s^2;
- dt = 0.025 fm/c, constant smoothing length h = 0.3 fm, freeze-out at T = 150 MeV;
- `ccake_config.yaml` is the CCAKE configuration of the run, with local paths replaced by names;
- CCAKE: branch variable-h-sph at 92b26e32 merged with feature/collision-stage at 8e9fac1c, run
  with constant h (the configuration that reproduces the `pbpb_2d` reference of CCAKE), on
  2026-12-02.

What the surface holds (checked when it was added): T from 0.147 to 0.189 GeV and
|mu_B|, |mu_S|, |mu_Q| below 0.21 GeV, inside the delta-f tables; every element has non-zero
diffusion currents for all three charges (the eta components are zero, as in any 2D surface);
45 elements have u.dsigma <= 0 before the sampler normalises dsigma.
