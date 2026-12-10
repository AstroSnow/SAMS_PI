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

- **Rerun the PIP long runs with the level-energy fixes** (PIP `nlevel-fixes` 92ab4aa) on tonkotsu: nl and nlrad,
  L = 10000 (source `runs/pip_src_nlevel5b`, run names `*_lvlfix`). The t <= 100 references are done
  (`runs/pip_ref_92ab4aa`).
- **Early-time gap** (about +15% sheet temperature at t = 2, not changed by the PIP fixes or the friction form). It
  shrinks with resolution, so it is probably the different numerical dissipation of the two codes at the
  under-resolved sheet; shock viscosity is not the cause (more viscosity cools the sheet).
- **Radiative front speed.** Against the fixed PIP references the nl front gap stays at 0.04 to t = 100, but the
  nlrad front gap still grows (0.08 at t = 10 to 0.48 at t = 100, dx = 0.04). The radiative terms are not the
  cause (checked 2026-12-10): PIP's recombination-cooling table equals SAMS's Milne + stimulated formula to 4
  digits (also NEI's derivation on the PIP `nei` branch), the photoionisation excess energies are identical,
  Gamma_rec at the same (T_p, rho_p) agrees to 0.15%, the level populations and Gamma_ion to ~0.5%, and the far
  field (x = 200) stays the same to t = 100. The nlrad sheet gap at t = 10 halves with dx (+21% -> +9%), so the
  next test is nlrad t = 100 at dx = 0.02 in both codes (SAMS ~2 days on 6 ranks).

## Numerics

- **Analytic relaxation of the drift** for the collisional momentum exchange at each vertex (an unconditionally
  stable alternative to the implicit solve for strong coupling).
- **Level remap.** The level remap's neutral density agrees with LARE3DNF's to ~1e-13 but is not bit-identical;
  the cause is not found.
- **Explicit resistivity.** Validated (force-free decay, MPI), but the resistive current sheet is not converged
  in either code at dx = 0.02.

## Done

- **PIP level-energy fixes** (PIP 92ab4aa; references rerun in `runs/pip_ref_92ab4aa`, comparison
  `runs/sams_boltz_20261208/summary_pipfix.txt`). The nl sheet temperature gap at t = 10 is now +14/+11/+7% at
  dx 0.04/0.02/0.01 (was +18/+15/+10%), and the nl long-time divergence is gone: at t = 100 the front gap is 0.04
  (was 0.36) and the temperature gap +18% (was +40%).

- **Vertex frictional heating against the cell-centred formula** (2026-12-09, `runs/visc_20261209/vfhbud`, with
  `source_budget`). With `vertex_frictional_heating` off the sheet is cooler and closer to PIP (gap +9% instead of
  +14%), but only because the cell-centred formula (start-of-step rate x dt) returns 0.906 of the 0.977 kinetic
  energy the source step removes by t = 10: about 7% of the frictional energy is lost. With it on, 0.976 is
  returned (energy conserved, as in PIP's total-energy formulation). Keep it on.
