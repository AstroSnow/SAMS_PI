# SAMS_PI to-do list

Open work on the two-fluid (plasma–neutral) model. Details and results are in the coding contract
(`SAMS_PI_coding_contract/main.tex`). Move an item to *Done* (with the commit) when it is finished.

## Performance

- **Profile SAMS, particularly the two-fluid parts.** Places to start:
  - n-level rates: the rate-table lookup (log10/pow10 per cell and source half-step) dominates n-level runs;
    the L = 10000 runs took about 3 s/step on 8 ranks, about 2.5x the empirical ionisation model.
  - `apply_two_fluid_source` with `vertex_frictional_heating` allocates its scratch arrays on every source half-step.
  - With ionisation/recombination on, each source half-step recomputes `get_ac` and all the source terms.
  - The energy diagnostics (`energy_budget`, `source_budget`, `check_source_energy`) are serial host loops that
    roughly double the run time: profile with them off.

## SAMS against PIP: hotter, more ionised SAMS current sheet

- **Rerun the PIP references with the level-energy fixes** (PIP `nlevel-fixes` 92ab4aa: excited-level transitions
  counted once, eV conversion with `tfac`). Every PIP n-level run before it has both errors: the A–C references
  (`runs/overnight_20261207`), the L = 10000 long runs, and the radiative long run on tonkotsu.
- **Early-time gap** (about +15% sheet temperature at t = 2, not changed by the PIP fixes or the friction form). It
  shrinks with resolution, so it is probably the different numerical dissipation of the two codes at the
  under-resolved sheet; shock viscosity is not the cause (more viscosity cools the sheet).
- **Long-time divergence.** The front-speed difference grows to t = 100 (nlrad front +17%); recheck with the
  fixed PIP references and at dx = 0.02.

## Numerics

- **Analytic relaxation of the drift** for the collisional momentum exchange at each vertex (an unconditionally
  stable alternative to the implicit solve for strong coupling).
- **Level remap.** The level remap's neutral density agrees with LARE3DNF's to ~1e-13 but is not bit-identical;
  the cause is not found.
- **Explicit resistivity.** Validated (force-free decay, MPI), but the resistive current sheet is not converged
  in either code at dx = 0.02.

## Done

- **Vertex frictional heating against the cell-centred formula** (2026-12-09, `runs/visc_20261209/vfhbud`, with
  `source_budget`). With `vertex_frictional_heating` off the sheet is cooler and closer to PIP (gap +9% instead of
  +14%), but only because the cell-centred formula (start-of-step rate x dt) returns 0.906 of the 0.977 kinetic
  energy the source step removes by t = 10: about 7% of the frictional energy is lost. With it on, 0.976 is
  returned (energy conserved, as in PIP's total-energy formulation). Keep it on.
