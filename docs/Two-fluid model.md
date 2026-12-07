# Two-fluid (partially ionised plasma) model

This branch adds a two-fluid plasma–neutral model to SAMS, built on the LARE scheme:

| package | what |
|---|---|
| `LARE3DST` (`src/PhysicsPackages/LARE3DSingleTemperature`) | the plasma: single-temperature MHD (ions and electrons share one temperature) |
| `LARE3DNF` (`src/PhysicsPackages/LARE3DNeutralFluid`) | the neutrals: hydrodynamics on the same grid |
| `PIP` (`src/PhysicsPackages/TWOFLUID`) | the coupling between the two fluids |
| `TwoFluidTest` (`src/InitialConditions/TwoFluidTests`) | the reconnection-driven slow-mode shock of Snow & Hillier (2021), A&A 645, A81 |

Run with

```
mpirun -np <ranks> ./sams LARE3DST LARE3DNF PIP TwoFluidTest
```

from a directory that contains (or links) `data/` from the repository and an empty `SAMS_testdata/` for
the snapshots. `SAMS_DECOMPOSITION=0,1,1` splits the domain in x only.

## Physics

- **Collisions:** momentum and thermal exchange with `alpha_c = alpha0 sqrt((T_p + T_n)/(2 T_norm))` (Snow & Hillier 2021,
  eq. 11). The frictional heating is the exact kinetic energy each vertex loses in the momentum exchange.
- **Ionisation/recombination**, either
  - the **empirical rates** of Snow & Hillier (2021): the IR model, or the IRIP model with the ionisation potential and
    its balancing heating; or
  - the **n-level hydrogen model** (5 bound levels and the continuum), with collisional and optionally radiative
    rates from `data/hydrogen_atomic_rates.nc`. Needs NetCDF (`-DUSE_NETCDF=ON`, the default). The level populations
    are advanced by one backward-Euler step per cell and source step, and advected with the neutrals.
- The sources are applied in two explicit half-steps around the hydro step (Strang splitting). The ionisation and
  recombination exchange of momentum and thermal energy is backward Euler. The time step is limited by the
  collisional and ionisation rates, and ramps up from 1e-3 of the allowed step at the start.
- **Numerics in LARE3DST/LARE3DNF (options, off by default):** the remap kinetic-energy correction `rke` (both
  fluids; with the 3D share of 1/4 per cell) and the remap magnetic-energy correction `rme` (plasma, x-pass) return
  the energy the remap dissipates as heat. Set them with `sh21.rke` and `sh21.rme`; the TwoFluidWIP production runs
  had both on.
- A NaN/positivity check stops the run at the first bad state. `SAMS_CHECKPOINT_DIR`, `SAMS_CHECKPOINT_DT` and
  `SAMS_RESTART` control checkpoints and restarts (`src/Checkpoint`).

## Setting up a run

The problem is set at compile time in `src/InitialConditions/TwoFluidTests/TwoFluidTest.h` (`snowHillier2021Parameters`):
the run length, snapshot interval, domain half-width `x_half` and number of cells `nx` (half domain `[0, x_half]`, with a
symmetry plane through the current sheet at x = 0), the collisional coefficient `alpha0`, and the ionisation model
(`ionisation_recombination`, `ionisation_potential`, `nlevel`, `nlevel_radiation`, `n0`), and the remap energy
corrections (`rke`, `rme`).

| case | `ionisation_recombination` | `ionisation_potential` | `nlevel` | `nlevel_radiation` |
|---|---|---|---|---|
| collisions only | false | – | – | – |
| IR | true | false | false | – |
| IRIP | true | true | false | – |
| n-level, collisional rates | true | true | true | false |
| n-level with radiative rates | true | true | true | true |

Build with CMake, for example

```
cmake -S . -B build -DMPI=ON -DCMAKE_BUILD_TYPE=Release
make -C build -j8
```
