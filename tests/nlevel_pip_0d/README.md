# 0D comparison of the collisional n-level models: SAMS against PIP

Each code's own collisional rate coefficients for the 5-level hydrogen atom plus continuum (radiation off):
- `pip0d.f90` calls PIP's `get_col_ion_coeff` (PIP_rot.f90; linked against a built PIP tree);
- `sams0d.cpp` calls SAMS's `nlevel::rate_matrix` (src/PhysicsPackages/TWOFLUID/nlevel_rates.h) with the table
  data/hydrogen_atomic_rates.nc.
Both tabulate the coefficients at n_e = 1 m^-3 on log T = 3.6 .. 5.2.

`relax0d.py` then evolves both with the same 0D driver, so only the rates differ. The driver:
- keeps the hydrogen density fixed (isochoric);
- uses one temperature for electrons, ions and atoms;
- conserves energy: thermal energy plus the energy stored in ionisation and excitation, with each code's own
  ionisation energies;
- uses a stiff integrator (LSODA).

Cases, at n_H = 1e22 and 1e18 m^-3:
- neutral at 2e4 K (ionises and cools);
- ionised at 6e3 K (recombines and heats);
- LTE at 1e4 K, then raised to 1.5e4 K.

For each case it prints the ion fraction, the temperature and n2/n1 against time. For the final state it prints
the distance from Saha-Boltzmann (LTE) at the final temperature and the energy drift.

Run: `tests/nlevel_pip_0d/run.sh <built PIP source dir> [work dir]`

## Reference result (relax0d_reference.out)

The reference is for PIP khinvel ad22160, which has the collisional-rate fixes, and SAMS 42c340b.
- During relaxation the ion fractions agree to better than 0.1% for most of the time, and to at most 1.5%
  at the very start of ionisation (x_ion ~ 1e-6).
- Temperatures agree to within 30 K; n2/n1 agrees to 1-4%.
- The final T and x_ion agree to within 6 K and 6e-4.
- SAMS ends within 5e-5 of LTE.
- PIP ends 0.4-1.1% from LTE computed with exact constants. This comes from its rounded constants:
  13.6 eV, 2.18e-18 J, and older CODATA values.

With the PIP rates as they were before ad22160, the comparison fails by orders of magnitude:
- excitation was multiplied by g_l/g_u;
- de-excitation was missing the weights and had the wrong exponent sign;
- ionisation and recombination carried an extra exp(+I/kT).
