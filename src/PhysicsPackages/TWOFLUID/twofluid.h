/*
* This is a two-fluid routine for all the multi-fluid physics modules
*/

#ifndef TWOFLUID_H
#define TWOFLUID_H

#include <cstdint>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <string>
#include <vector>
#include "constants.h"
#include "pp/parallelWrapper.h"
#include "nlevel_rates.h"
#include "mpiManager.h"
#include "checkpoint.h"
#include "variableDef.h"
#include "harness.h"
#include "runner.h"
#include "io/writerProto.h"
#include <memory>
#include "petscStiffSolver.h"

#include "shared_data.h"
#include "variableRegistry.h"
#include "axisRegistry.h"

#include "LARECommon/types.h"
#include "LARECommon/eos.h"
#include "LARE/shared_data.h"
#include "LARE3DSingleTemperature/shared_data.h"
#include "LARE3DNeutralFluid/shared_data.h"


namespace TWOFLUID
{
    namespace pw = portableWrapper;


    struct data_two_fluid_source
    {
        LARE::volumeArray source_mass; // mass source term
        LARE::volumeArray source_v_x; // velocity source term
        LARE::volumeArray source_v_y; // velocity source term
        LARE::volumeArray source_v_z; // velocity source term
        LARE::volumeArray source_energy; // energy source term
        LARE::volumeArray source_electron_energy; // energy source term
        LARE::volumeArray source_kinetic_energy; // kinetic energy source term (for diagnostics only)
        
        LARE::volumeArray source_mass_n; // mass source term
        LARE::volumeArray source_v_x_n; // velocity source term
        LARE::volumeArray source_v_y_n; // velocity source term
        LARE::volumeArray source_v_z_n; // velocity source term
        // Collisional part of the velocity sources (before the ionisation/recombination terms are added).
        // vertex_frictional_heating returns the kinetic energy lost in THIS exchange as heat; the
        // ionisation/recombination momentum terms carry their own frictional heating in source_energy*.
        LARE::volumeArray source_v_x_col, source_v_y_col, source_v_z_col;
        LARE::volumeArray source_v_x_n_col, source_v_y_n_col, source_v_z_n_col;
        LARE::volumeArray source_energy_n; // energy source term
        // The backward Euler part of source_energy and source_energy_n (the thermal energy carried by the ionised
        // and recombined mass, get_ion_rec_source_terms): stable for any step, so set_dt_collisional leaves it out
        LARE::volumeArray source_energy_exch, source_energy_n_exch;
        LARE::volumeArray source_kinetic_energy_n; // kinetic energy source term (for diagnostics only)
        
        LARE::volumeArray gm_ion; //ionisation rate
        LARE::volumeArray gm_rec; //recombination rate
        LARE::volumeArray ion_loss; //ionisation loss term
        LARE::volumeArray ion_heating; //heating term
        
        LARE::volumeArray ac; //coupling coeficient
        LARE::T_dataType two_fluid_timestep; //timestep

        LARE::T_dataType alpha0; // Coupling coefficient
        
        SAMS::T_dataType ref_rec; //Reference recombination rate [s^-1 for the n-level model]
        SAMS::T_dataType t_unit = 1.0; // n-level model: simulation time unit in s (t_ir/ref_rec)
        bool nlevel_radiation = true;  // n-level model: include the radiative rates (T_rad field of the tables)
        // n-level level populations. level_populations(.,l) for l = 1..5 is the fraction of the NEUTRAL hydrogen
        // in bound level l (sum 1), a specific quantity carried with the neutral mass; l = 6 holds the ion
        // fraction rho_p/(rho_p + rho_n) for reference (the plasma density is the authority for it).
        // Update in each source step (6-state system: 5 bound levels and the ion, rates frozen over the step):
        //   implicit = true            : in the PETSc implicit solve with the fluids
        //   nlevel_subcycle = false    : one explicit Euler step; the two-fluid time step is limited by the
        //                                fastest population rate (can be very small)
        //   nlevel_subcycle = true     : explicit Euler sub-steps in each cell, h <= nlevel_subcycle_cfl / rate,
        //                                at most nlevel_max_subcycles (then the step is taken with that many)
        // In every case Gamma_ion of the fluids for the step is set so that the plasma mass change equals that
        // of the populations: Gamma_ion = (dN_ion/dt + Gamma_rec rho_p)/rho_n.
        bool nlevel_subcycle = true;
        // nlevel_local_implicit (default, takes precedence over nlevel_subcycle): one backward Euler step of the 6-state
        // system in each cell, stable for any stiffness (see advance_level_populations)
        bool nlevel_local_implicit = true;
        // test of the level remap only: no ionisation/recombination exchange and no population update, so the
        // fractions are only carried with the neutrals (uniform fractions must stay uniform to round-off)
        bool nlevel_test_advection = false;
        // n-level energy (with ionisation_potential): the plasma thermal energy changes by I_j - I_i for every
        // collisional transition i -> j (ionisation and excitation cost, three-body recombination and
        // de-excitation return), plus, with radiation and nlevel_photo_heating, the photon excess of each
        // photoionisation and minus the electron kinetic energy of each radiative recombination. Radiative
        // bound-bound transitions do not change it (their energy leaves or arrives as photons).
        // nlevel_balance_heating: add a constant heating equal to the initial loss in each cell (A_heat), as the
        // IRIP model does; off by default (PIP's n-level model has none).
        bool nlevel_photo_heating = true;
        bool nlevel_balance_heating = false;
        SAMS::T_dataType nlevel_subcycle_cfl = 0.5;
        int nlevel_max_subcycles = 100000;
        SAMS::T_dataType nlevel_advance_dt = 0.0;   // internal: > 0 while a source application advances the populations
        double nlevel_subcycles_max = 0.0;           // most sub-steps used in a cell so far (diagnostic)
        bool nlevel_cap_warned = false;
        // Remap of the populations (levelRemap.cpp): check that the remapped neutral density of the level remap
        // equals that of LARE3DNF (to round-off; warns above 1e-10), and record the largest difference
        bool nlevel_remap_check = true;
        SAMS::T_dataType nlevel_remap_maxdiff = 0.0;   // largest |rho_n(level remap)/rho_n(LARE) - 1| so far
        SAMS::T_dataType nlevel_norm_maxdefect = 0.0;  // largest |sum of the remapped fractions - 1| so far
        LARE::volumeArray level_rho_n, level_dm;       // level remap work arrays (registered, with boundary conditions)
        LARE::volumeArray level_f[6];                  // [1..5] neutral level fractions during the remap
        
        LARE::volumeArray4D level_populations; //4D array of level populations per cell
        LARE::volumeArray5D level_rates; //5D array of all the rates per cell
        
        std::string data_path = "./data/hydrogen_atomic_rates.nc";
        LARE::hostLineArray grid_logT;
        LARE::hostVolumeArray hydrogen_excitation_rate;
        
        //pw::portableArrayManager rate_manager; //Rate manager
        int level_offset = 1;                               // atomic level number at array index 0
        std::vector<int> lower_level_map;                   // host: array_index -> level number
        std::vector<int> upper_level_map;                   // host: array_index -> level number
        LARE::hostVolumeArray collisional_excitation_rates; // [n_tsample][n_lower][n_upper]
        LARE::hostPlaneArray collisional_ionisation_rates;  // [n_tsample][n_lower]
        LARE::hostPlaneArray radiative_recombination_rates; // [n_tsample][n_lower]
        LARE::hostPlaneArray radiative_excitation_rates;    // [n_lower][n_upper]
        LARE::hostPlaneArray radiative_de_excitation_rates; // [n_lower][n_upper]
        LARE::hostLineArray radiative_ionisation_rates;     // [n_lower]
        // n-level energy terms (computed from the tables' assumptions at start-up, see nlevel_rates.h):
        LARE::hostPlaneArray recombination_energy;          // [n_tsample][n_lower] mean electron KE per radiative recombination [eV]
        double photoionisation_excess[7] = {0};             // [level] mean photon energy above threshold [eV]
        LARE::volumeArray4D level_heat;                     // per cell: thermal energy gain rate per unit N_i (simulation units)
        
        //Physical parameters
        SAMS::T_dataType  T0=10000.0;//data.T_reference; //Reference temperature
        SAMS::T_dataType  n0=1.0e16;//data.ne_reference; //Reference electron number density
        SAMS::T_dataType  t_ir=1.0e-5; //Reference recombination timescale (relative to collisional timescale)
        SAMS::T_dataType kb_ev=8.617333e-5; //Kb in eV/K
       
        // Normalisation (Snow & Hillier 2021, eq. 11 and Appendix A). The simulation temperature
        // T_norm is the one that corresponds to T0 Kelvin, i.e. the temperature of the initial
        // equilibrium state. It is computed ONCE, in setNormalisation() at initialisation, and used
        // everywhere a dimensional conversion is needed: the empirical rates (T_f in the paper), the
        // ionisation potential phi_hat and the collisional coefficient alpha_c.
        //   P_ref, rho_ref : total (plasma + neutral) pressure and density of the initial equilibrium
        //                    state in simulation units. The TwoFluidTest problems use 1 and 1.
        //                    (A sound-speed normalisation gamma*P/rho = 1 would be P_ref = 1/gamma;
        //                    the paper's Alfven normalisation is P_ref = beta/2.)
        //   alpha_T_normalised : alpha_c = alpha0*sqrt((T_p+T_n)/(2*T_norm)) as in eq. 11, so that
        //                    alpha_c(t=0) = alpha0. false restores the old alpha0*sqrt((T_p+T_n)/2),
        //                    for comparison with runs made before this change.
        SAMS::T_dataType P_ref=1.0;
        SAMS::T_dataType rho_ref=1.0;
        bool alpha_T_normalised=true;
        // Derived in setNormalisation(); do not set by hand
        SAMS::T_dataType xi_n0=0.0;   // equilibrium neutral fraction at T0
        SAMS::T_dataType xi_p0=0.0;   // equilibrium ion fraction at T0
        SAMS::T_dataType T_norm=0.0;  // simulation temperature corresponding to T0
        SAMS::T_dataType phi_hat=0.0; // normalised ionisation potential, 13.6 eV in simulation units

        //Coupling physics
        bool collisions=true;
        bool ion_rec_empirical=true;
        // Ionisation potential phi_I and the constant heating A_heat that balances it at t = 0
        // (Snow & Hillier 2021, eqs. 7, 17, 18). With ion_rec_empirical: false gives the paper's IR
        // model, true its IRIP model. Only implemented for the empirical rates.
        bool ionisation_potential=false;
        bool ion_rec_nlevel=false;

        
        bool vertex_rates=false;
        LARE::volumeArray rho_p_ac_vertex; // velocity source at vertex
        LARE::volumeArray rho_n_ac_vertex; // velocity source at vertex
        LARE::volumeArray gm_ion_vertex; //
        LARE::volumeArray gm_rec_vertex; // 
        
        bool check_conservation=false;
        bool check_source=false;
        // Energy-conserving frictional heating (explicit sources; off by default). The momentum exchange acts
        // on the vertex velocities, but the frictional heating (1/2) alpha rho_n rho_p |v_n - v_p|^2 was computed
        // at cell centres from vertex-averaged velocities. Averaging reduces |v_n - v_p|^2, so less heat was
        // added than the kinetic energy removed (3.8% of it at alpha0 = 1, mostly at the symmetry plane where
        // the drift peaks). With this flag the cell heating keeps only the thermal exchange, and the kinetic
        // energy each vertex loses in the momentum exchange (exact, from the old and new velocities and the
        // vertex masses m_v = 1/8 sum rho cv) is returned as heat to the 8 cells around it, half to each fluid.
        // Only the COLLISIONAL velocity change counts (source_v_*_col): the ionisation/recombination momentum
        // terms move momentum with the mass that changes species, and their frictional heating
        // (Gamma_ion rho_n |v_D|^2/2 to the plasma, Gamma_rec rho_p |v_D|^2/2 to the neutrals) is already in
        // the IR energy sources. Counting them here too doubled that heating and made it frame-dependent.
        bool vertex_frictional_heating=false;
        // Diagnostic (off by default): total energy of both fluids (cell internal rho e V + vertex kinetic
        // m_v |v|^2 / 2, m_v = 1/8 of the mass of the 8 cells around the vertex, half weight on the x
        // boundaries) measured just before and after every explicit source half-step. Collisions change
        // neither density nor B, so any change is energy the source step creates or destroys. Printed
        // every check_source_energy_every steps with its split (heat added, kinetic energy removed) and
        // where in x it happens. Serial runs only (no MPI reduction). Host loops: OpenMP builds only.
        bool check_source_energy=false;
        int check_source_energy_every=500;
        // Diagnostic (off by default): the explicit source half-steps' energy changes split by term and fluid,
        // accumulated per x index and printed every source_budget_dt (sheet 0 < x < 0.2, 0 < x < 2, whole domain):
        // collisional thermal exchange, frictional heating (collisional and ionisation/recombination parts),
        // thermal energy carried by the ionised/recombined mass, the ionisation-potential / n-level level-energy
        // term, the kinetic-energy change of each fluid, and the closure of each fluid's internal energy.
        // Serial runs only (no MPI reduction). Host loops: OpenMP builds only.
        bool source_budget=false;
        double source_budget_dt=1.0;
        
	bool implicit=false; // flag for using the implicit solvers from PETSc
        // Start-up time step: the first step is startup_dt_fraction times the step the CFL and source
        // limits would allow (relative, so it adapts to the grid and the problem), and afterwards dt may
        // grow by at most a factor dt_max_growth per step until those limits are reached. This ramps up
        // to the CFL step instead of starting with it, which would hit an unresolved initial
        // discontinuity (e.g. the current sheet) with a violent first large step. With x1.1 per step
        // the ramp takes about ln(1/startup_dt_fraction)/ln(1.1) steps (~73 for 1e-3).
        // startup_dt_fraction >= 1 or dt_max_growth <= 0 switch the respective part off.
        SAMS::T_dataType startup_dt_fraction=1.0e-3;
        SAMS::T_dataType dt_max_growth=1.1;
        SAMS::T_dataType implicit_rtol=1.0e-6;  // relative tolerance of the PETSc time stepper (command line -ts_rtol overrides)
        SAMS::T_dataType implicit_atol=1.0e-9;  // absolute tolerance of the PETSc time stepper (command line -ts_atol overrides)
        bool implicit_limit_dt=false;           // if false the explicit collisional dt limit is not applied when implicit=true
        // Mirror-symmetry check for problems symmetric about x = 0 (e.g. snow_hillier_2021). Every stage
        // of every step is checked. For the first symmetry_check_steps steps each check is printed;
        // after that, only the first time the largest relative mismatch crosses each new power of ten
        // (1e-15, 1e-14, ..., 1), with its step, stage, field and cell. Set symmetry_check_until (a
        // simulation time) to stop checking; the default checks the whole run.
        // Debugging aid: host-side loops, only for x-symmetric set-ups uniform in y and z.
        bool symmetry_check=false;
        // Grid-noise check: after every stage, the amplitude of the odd-even (checkerboard) mode of the
        // vertex velocities (v_x, v_y of both fluids), in velocity units, with its sign and location
        // (see noiseCheck). Every stage is printed while noise_check_from <= t <= noise_check_to;
        // outside that window only each new power of ten of the amplitude (from 1e-12) is. A sign that
        // flips from stage to stage shows a mode that one operator creates and the next one reverses.
        // Debugging aid: host-side loops, 1D problems (uses iy = iz = 1).
        bool noise_check=true;
        // nan_check: at every stage of every step, stop the run (all ranks) as soon as a density, specific
        // energy or velocity of either fluid is not finite, or a density or specific energy is not positive,
        // reporting the stage and the first bad cell.
        // Without it a NaN state ran on silently (the time step is then not limited) to the end time.
        bool nan_check=true;
        double noise_check_from=0.0;
        double noise_check_to=0.0;
        bool symmetry_by_odd=false;   // set by the problem: true = current sheet (B_y odd, v_y even); false =
                                     // uniform oblique field (B_y even, v_y odd), see symmetryCheck
        int symmetry_check_steps=20;
        double symmetry_check_until=1.0e300;
        bool watch_state=false;                  // scan the whole state for NaN/Inf at several points of each step (cheap debugging aid)
        int watch_interval=100;                 // print a one-line trend summary every this many timesteps (needs watch_state)

        bool substepping=false;
        int substep_iter=0;
        int substep_max_nsteps=50; // set a maximum number of step. Not done yet
        SAMS::T_dataType  substep_dt=0.0; // set before every source update; 0 until then (start-up sources use the current mass)
        SAMS::T_dataType  substep_max_speedup=1000.0; //Maximum substeps. The excess decreases the timestep
        SAMS::T_dataType  substep_time=0.0; //to make sure that the tiem is correct after the substeps
        
        bool debug_twofluid_steps=false; //print statements for where the code has gotten to
    };
    
    struct oldData
    {
        LARE::volumeArray rho; // mass source term
        LARE::volumeArray vx; // velocity source term
        LARE::volumeArray vy; // velocity source term
        LARE::volumeArray vz; // velocity source term
        LARE::volumeArray energy; // energy source term
        LARE::volumeArray rho_n; // mass source term
        LARE::volumeArray vx_n; // velocity source term
        LARE::volumeArray vy_n; // velocity source term
        LARE::volumeArray vz_n; // velocity source term
        LARE::volumeArray energy_n; // energy source term
    };
 
    using idealGas = LARE::idealGas;
    using T_indexType = SAMS::T_indexType;
    using T_dataType = SAMS::T_dataType;

    template<typename T_EOS=idealGas>
    class PIP
    {
	private:
	    // ---- PETSc implicit source-term solver -------------------------------------------------
	    // All PETSc code lives in petscStiffSolver.cpp; here we only exchange plain host arrays with it.
	    // State layout (10 variables per cell, over Range(-1,n) in each direction):
	    //   +0 rho  +1 rho_n  +2..4 plasma v  +5..7 neutral v  +8 energy_ion  +9 energy_n

	    // Context handed to the right hand side callback. Refreshed before every solve.
	    struct PETScCtx {
	        PIP *pip = nullptr;
	        typename LARE::LARE3DST<T_EOS>::simulationData *data = nullptr;
	        typename LARE::LARE3DNF<T_EOS>::simulationData *dataNeutral = nullptr;
	        data_two_fluid_source *plasma_source = nullptr;
	    };

	    // unknowns per cell in the implicit solve: 10 fluid components, plus the 5 bound-level densities
	    // N_l = rho_n f_l of the n-level model (components 10..14); set in ensureStiffSolver
	    static constexpr int petsc_nfluid = 10;
	    int petsc_stride = petsc_nfluid;

	    // Set in getVariables. Used to re-apply the boundary conditions of the fields the two-fluid
	    // sources change, so ghost cells always match the interior they mirror.
	    SAMS::harness *harness_ptr = nullptr;
	    SAMS::T_dataType dt_previous = 0.0;  // last time step, for dt_max_growth
            portableWrapper::portableArrayManager conservedManager; // check_conservation's oldData (allocated in copyState)
            bool conserved_allocated = false;
            // check_source_energy state: per x index, cumulative change of internal energy (cells) and kinetic
            // energy (vertices) over all source half-steps; snapshot of the per-index energies before a half-step
            std::vector<double> se_dint, se_dkin, se_int0, se_kin0;
            long long se_halfsteps = 0;
            void sourceEnergyMeasure(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dn,
                                     std::vector<double> &eint, std::vector<double> &ekin) {
                const T_indexType nx = data.nx, ny = data.ny, nz = data.nz;
                eint.assign(static_cast<size_t>(nx + 2), 0.0); ekin.assign(static_cast<size_t>(nx + 2), 0.0);
                for (T_indexType iz = 1; iz <= nz; ++iz) for (T_indexType iy = 1; iy <= ny; ++iy) for (T_indexType ix = 1; ix <= nx; ++ix)
                    eint[ix] += data.rho(ix, iy, iz) * data.energy_ion(ix, iy, iz) * data.cv(ix, iy, iz)
                              + dn.rho(ix, iy, iz) * dn.energy(ix, iy, iz) * data.cv(ix, iy, iz);   // same grid: plasma cv
                // n-level with its energy terms: include the energy stored in ionisation and excitation (relative to
                // the ground state), which the level transitions exchange with the thermal energy
                if (se_ps && se_ps->ion_rec_nlevel && se_ps->ionisation_potential) {
                    const double ev_to_sim = se_ps->phi_hat/13.6;
                    for (T_indexType iz = 1; iz <= nz; ++iz) for (T_indexType iy = 1; iy <= ny; ++iy) for (T_indexType ix = 1; ix <= nx; ++ix) {
                        double e = data.rho(ix, iy, iz) * nlevel::E_ION_EV[1];
                        for (int l = 1; l <= nlevel::N_BOUND; ++l)
                            e += dn.rho(ix, iy, iz) * se_ps->level_populations(ix, iy, iz, l) * (nlevel::E_ION_EV[1] - nlevel::E_ION_EV[l]);
                        eint[ix] += e * ev_to_sim * data.cv(ix, iy, iz);
                    }
                }
                for (T_indexType iz = 1; iz <= nz; ++iz) for (T_indexType iy = 1; iy <= ny; ++iy) for (T_indexType ix = 0; ix <= nx; ++ix) {
                    double mp = 0.0, mn = 0.0;
                    for (int a = 0; a <= 1; ++a) for (int b = 0; b <= 1; ++b) for (int c = 0; c <= 1; ++c) {
                        mp += data.rho(ix + a, iy + b, iz + c) * data.cv(ix + a, iy + b, iz + c);
                        mn += dn.rho(ix + a, iy + b, iz + c) * data.cv(ix + a, iy + b, iz + c);
                    }
                    const double w = (ix == 0 || ix == nx) ? 0.5 : 1.0;
                    const double v2p = data.vx(ix, iy, iz) * data.vx(ix, iy, iz) + data.vy(ix, iy, iz) * data.vy(ix, iy, iz) + data.vz(ix, iy, iz) * data.vz(ix, iy, iz);
                    const double v2n = dn.vx(ix, iy, iz) * dn.vx(ix, iy, iz) + dn.vy(ix, iy, iz) * dn.vy(ix, iy, iz) + dn.vz(ix, iy, iz) * dn.vz(ix, iy, iz);
                    ekin[ix] += w * 0.0625 * (mp * v2p + mn * v2n);   // (1/8 of the 8-cell mass) * |v|^2 / 2
                }
            }
            // source_budget state: per x index (cells 1..nx; vertex i is booked to index i), cumulative over all
            // explicit source half-steps
            enum { SB_TE, SB_FCOL_P, SB_FCOL_N, SB_FIR_P, SB_FIR_N, SB_IRX_P, SB_IRX_N, SB_POT,
                   SB_KIN_P, SB_KIN_N, SB_INT_P, SB_INT_N,
                   SB_CC, SB_CIR_P, SB_CIR_N,   // the cell-centred friction formula's heat (per fluid; IR part per fluid)
                   SB_N };
            std::vector<double> sb[SB_N];
            std::vector<double> sb_kin0p, sb_kin0n, sb_int0p, sb_int0n;
            double sb_next = -1.0; long long sb_halfsteps = 0;
            void sourceBudgetVertexKE(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dn,
                                      std::vector<double> &kp, std::vector<double> &kn) {
                const T_indexType nx = data.nx, ny = data.ny, nz = data.nz;
                kp.assign(static_cast<size_t>(nx + 2), 0.0); kn.assign(static_cast<size_t>(nx + 2), 0.0);
                for (T_indexType iz = 1; iz <= nz; ++iz) for (T_indexType iy = 1; iy <= ny; ++iy) for (T_indexType ix = 0; ix <= nx; ++ix) {
                    double mp = 0.0, mn = 0.0;
                    for (int a = 0; a <= 1; ++a) for (int b = 0; b <= 1; ++b) for (int c = 0; c <= 1; ++c) {
                        mp += data.rho(ix + a, iy + b, iz + c) * data.cv(ix + a, iy + b, iz + c);
                        mn += dn.rho(ix + a, iy + b, iz + c) * data.cv(ix + a, iy + b, iz + c);
                    }
                    const double w = (ix == 0 || ix == nx) ? 0.5 : 1.0;
                    kp[ix] += w * 0.0625 * mp * (data.vx(ix, iy, iz) * data.vx(ix, iy, iz) + data.vy(ix, iy, iz) * data.vy(ix, iy, iz) + data.vz(ix, iy, iz) * data.vz(ix, iy, iz));
                    kn[ix] += w * 0.0625 * mn * (dn.vx(ix, iy, iz) * dn.vx(ix, iy, iz) + dn.vy(ix, iy, iz) * dn.vy(ix, iy, iz) + dn.vz(ix, iy, iz) * dn.vz(ix, iy, iz));
                }
            }
            void sourceBudgetInternal(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dn,
                                      std::vector<double> &ep, std::vector<double> &en) {
                const T_indexType nx = data.nx, ny = data.ny, nz = data.nz;
                ep.assign(static_cast<size_t>(nx + 2), 0.0); en.assign(static_cast<size_t>(nx + 2), 0.0);
                for (T_indexType iz = 1; iz <= nz; ++iz) for (T_indexType iy = 1; iy <= ny; ++iy) for (T_indexType ix = 1; ix <= nx; ++ix) {
                    ep[ix] += data.rho(ix, iy, iz) * data.energy_ion(ix, iy, iz) * data.cv(ix, iy, iz);
                    en[ix] += dn.rho(ix, iy, iz) * dn.energy(ix, iy, iz) * data.cv(ix, iy, iz);
                }
            }
            // Before the update (the sources of this half-step are set): book the cell terms, measure the state
            void sourceBudgetBefore(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dn,
                                    const data_two_fluid_source &ps) {
                const T_indexType nx = data.nx, ny = data.ny, nz = data.nz;
                for (int k = 0; k < SB_N; ++k) if (sb[k].empty()) sb[k].assign(static_cast<size_t>(nx + 2), 0.0);
                const double sdt = ps.substep_dt;
                const bool ir_on = ps.ion_rec_empirical || ps.ion_rec_nlevel;
                const bool pot_on = ps.ionisation_potential && ir_on;
                for (T_indexType iz = 1; iz <= nz; ++iz) for (T_indexType iy = 1; iy <= ny; ++iy) for (T_indexType ix = 1; ix <= nx; ++ix) {
                    const double cv = data.cv(ix, iy, iz), rp = data.rho(ix, iy, iz), rn = dn.rho(ix, iy, iz);
                    const double ep = data.energy_ion(ix, iy, iz), en = dn.energy(ix, iy, iz);
                    const double rp1 = rp + sdt * ps.source_mass(ix, iy, iz), rn1 = rn + sdt * ps.source_mass_n(ix, iy, iz);
                    // collisional thermal exchange (energy density), as get_collisional_source_terms
                    const double Tp = data.gas_gamma * ep * (data.gas_gamma - 1.0) / 2.0, Tn = dn.gas_gamma * en * (dn.gas_gamma - 1.0);
                    const double te = sdt * ps.ac(ix, iy, iz) * rp * rn * (Tn / dn.gas_gamma - Tp / data.gas_gamma) / (data.gas_gamma - 1.0);
                    const double pot = pot_on ? sdt * (ps.ion_heating(ix, iy, iz) + ps.ion_loss(ix, iy, iz)) : 0.0;
                    // thermal energy carried by the exchanged mass: the exchange source plus the mass change at the old eps
                    const double xp = ir_on ? rp1 * sdt * ps.source_energy_exch(ix, iy, iz) + (rp1 - rp) * ep : 0.0;
                    const double xn = ir_on ? rn1 * sdt * ps.source_energy_n_exch(ix, iy, iz) + (rn1 - rn) * en : 0.0;
                    // whole cell update of each fluid's internal energy density; the remainder is cell-centred friction
                    const double dp = rp1 * (ep + sdt * ps.source_energy(ix, iy, iz)) - rp * ep;
                    const double dnn = rn1 * (en + sdt * ps.source_energy_n(ix, iy, iz)) - rn * en;
                    sb[SB_TE][ix] += cv * te; sb[SB_POT][ix] += cv * pot;
                    sb[SB_IRX_P][ix] += cv * xp; sb[SB_IRX_N][ix] += cv * xn;
                    // cell-centred friction (vertex_frictional_heating off); its collisional and IR parts are not separated
                    sb[SB_FCOL_P][ix] += cv * (dp - te - pot - xp);
                    sb[SB_FCOL_N][ix] += cv * (dnn + te - xn);
                    // what the cell-centred formula gives (get_collisional_source_terms and get_ion_rec_source_terms
                    // with vertex_frictional_heating off): |v_D|^2 from the 8-vertex averages of each velocity
                    double vd2 = 0.0;
                    {
                        double ap[3] = {0, 0, 0}, an[3] = {0, 0, 0};
                        for (int a = 0; a <= 1; ++a) for (int b = 0; b <= 1; ++b) for (int c = 0; c <= 1; ++c) {
                            ap[0] += data.vx(ix - a, iy - b, iz - c); ap[1] += data.vy(ix - a, iy - b, iz - c); ap[2] += data.vz(ix - a, iy - b, iz - c);
                            an[0] += dn.vx(ix - a, iy - b, iz - c);   an[1] += dn.vy(ix - a, iy - b, iz - c);   an[2] += dn.vz(ix - a, iy - b, iz - c);
                        }
                        for (int d = 0; d < 3; ++d) { const double dv = 0.125 * (an[d] - ap[d]); vd2 += dv * dv; }
                    }
                    sb[SB_CC][ix] += cv * sdt * ps.ac(ix, iy, iz) * rp * rn * 0.5 * vd2;
                    if (ir_on) {
                        sb[SB_CIR_P][ix] += cv * sdt * ps.gm_ion(ix, iy, iz) * rn * 0.5 * vd2;
                        sb[SB_CIR_N][ix] += cv * sdt * ps.gm_rec(ix, iy, iz) * rp * 0.5 * vd2;
                    }
                }
                sourceBudgetVertexKE(data, dn, sb_kin0p, sb_kin0n);
                sourceBudgetInternal(data, dn, sb_int0p, sb_int0n);
            }
            // After the update: vertex friction heat (fcol: collisional share per fluid; fhp, fhn: whole heat per
            // fluid; null without vertex_frictional_heating), kinetic and internal changes
            void sourceBudgetAfter(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dn,
                                   const LARE::volumeArray *fcol, const LARE::volumeArray *fhp, const LARE::volumeArray *fhn) {
                const T_indexType nx = data.nx, ny = data.ny, nz = data.nz;
                if (fcol) for (T_indexType iz = 1; iz <= nz; ++iz) for (T_indexType iy = 1; iy <= ny; ++iy) for (T_indexType ix = 1; ix <= nx; ++ix) {
                    const double c = (*fcol)(ix, iy, iz);
                    sb[SB_FCOL_P][ix] += c; sb[SB_FCOL_N][ix] += c;
                    sb[SB_FIR_P][ix] += (*fhp)(ix, iy, iz) - c; sb[SB_FIR_N][ix] += (*fhn)(ix, iy, iz) - c;
                }
                std::vector<double> kp, kn, ep, en;
                sourceBudgetVertexKE(data, dn, kp, kn); sourceBudgetInternal(data, dn, ep, en);
                for (size_t i = 0; i < kp.size(); ++i) {
                    sb[SB_KIN_P][i] += kp[i] - sb_kin0p[i]; sb[SB_KIN_N][i] += kn[i] - sb_kin0n[i];
                    sb[SB_INT_P][i] += ep[i] - sb_int0p[i]; sb[SB_INT_N][i] += en[i] - sb_int0n[i];
                }
                ++sb_halfsteps;
            }
            void sourceBudgetPrint(LARE::LARE3DST<T_EOS>::simulationData &data, const data_two_fluid_source &ps, double time) {
                if (sb[0].empty()) return;
                if (sb_next < 0.0) sb_next = ps.source_budget_dt;
                if (time < sb_next * (1.0 - 1e-12)) return;
                while (sb_next <= time * (1.0 + 1e-12)) sb_next += ps.source_budget_dt;
                const double xr[4] = {0.2, 0.6, 2.0, 1e300};
                const char *nm[4] = {"sheet 0<x<0.2", "0<x<0.6", "0<x<2", "whole domain"};
                const double area = static_cast<double>((data.yb(data.ny) - data.yb(0)) * (data.zb(data.nz) - data.zb(0)));
                printf("\nSOURCE BUDGET t = %.6e after %lld half-steps (energy per unit y-z area, cumulative)\n", time, sb_halfsteps);
                for (int r = 0; r < 4; ++r) {
                    double s[SB_N] = {0};
                    for (T_indexType ix = 0; ix <= data.nx; ++ix)
                        if (ix == 0 || static_cast<double>(data.xc(ix)) < xr[r]) for (int k = 0; k < SB_N; ++k) s[k] += sb[k][ix] / area;
                    const double cp = s[SB_INT_P] - (s[SB_TE] + s[SB_FCOL_P] + s[SB_FIR_P] + s[SB_IRX_P] + s[SB_POT]);
                    const double cn = s[SB_INT_N] - (-s[SB_TE] + s[SB_FCOL_N] + s[SB_FIR_N] + s[SB_IRX_N]);
                    printf("  %-14s plasma : thermal exch %+.5e friction col %+.5e IR %+.5e  IR mass heat %+.5e  potential %+.5e | dEint %+.5e (closure %+.2e)  dEkin %+.5e\n",
                           nm[r], s[SB_TE], s[SB_FCOL_P], s[SB_FIR_P], s[SB_IRX_P], s[SB_POT], s[SB_INT_P], cp, s[SB_KIN_P]);
                    printf("  %-14s neutral: thermal exch %+.5e friction col %+.5e IR %+.5e  IR mass heat %+.5e                     | dEint %+.5e (closure %+.2e)  dEkin %+.5e\n",
                           "", -s[SB_TE], s[SB_FCOL_N], s[SB_FIR_N], s[SB_IRX_N], s[SB_INT_N], cn, s[SB_KIN_N]);
                    printf("  %-14s cell-centred friction formula: col %+.5e per fluid, IR plasma %+.5e neutral %+.5e"
                           "  (applied friction - formula: plasma %+.5e neutral %+.5e)\n", "", s[SB_CC], s[SB_CIR_P], s[SB_CIR_N],
                           s[SB_FCOL_P] + s[SB_FIR_P] - s[SB_CC] - s[SB_CIR_P], s[SB_FCOL_N] + s[SB_FIR_N] - s[SB_CC] - s[SB_CIR_N]);
                }
            }
            const data_two_fluid_source *se_ps = nullptr;   // for the n-level potential energy in sourceEnergyMeasure
            void sourceEnergyBefore(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dn,
                                    const data_two_fluid_source &ps) {
                se_ps = &ps;
                sourceEnergyMeasure(data, dn, se_int0, se_kin0);
            }
            void sourceEnergyAfter(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dn,
                                   data_two_fluid_source &ps, const SAMS::timeState &ts) {
                std::vector<double> ei, ek; sourceEnergyMeasure(data, dn, ei, ek);
                if (se_dint.empty()) { se_dint.assign(ei.size(), 0.0); se_dkin.assign(ei.size(), 0.0); }
                for (size_t i = 0; i < ei.size(); ++i) { se_dint[i] += ei[i] - se_int0[i]; se_dkin[i] += ek[i] - se_kin0[i]; }
                ++se_halfsteps;
                if (se_halfsteps % (2 * static_cast<long long>(ps.check_source_energy_every)) != 0) return;
                double di = 0.0, dk = 0.0, etot = 0.0;
                for (size_t i = 0; i < ei.size(); ++i) { di += se_dint[i]; dk += se_dkin[i]; etot += ei[i] + ek[i]; }
                printf("SOURCE ENERGY t = %.6e after %lld half-steps: heat added %+.6e, kinetic change %+.6e, "
                       "error (sum) %+.6e = %+.3f%% of the kinetic energy removed (total energy now %.6e)\n",
                       static_cast<double>(ts.time), se_halfsteps, di, dk, di + dk, dk != 0.0 ? -100.0 * (di + dk) / dk : 0.0, etot);
                // where: the 6 x indices with the largest |error| (cell i + vertex i)
                std::vector<size_t> idx; for (size_t i = 0; i + 1 < ei.size(); ++i) idx.push_back(i);
                std::partial_sort(idx.begin(), idx.begin() + 6, idx.end(), [&](size_t a, size_t b) {
                    return std::abs(se_dint[a] + se_dkin[a]) > std::abs(se_dint[b] + se_dkin[b]); });
                std::sort(idx.begin(), idx.begin() + 6);
                for (int n = 0; n < 6; ++n) { size_t i = idx[n];
                    printf("  SOURCE ENERGY x index %zu (x = %+.4f): error %+.4e (heat %+.4e, kinetic %+.4e)\n", i,
                           static_cast<double>(data.xc(static_cast<T_indexType>(i))), se_dint[i] + se_dkin[i], se_dint[i], se_dkin[i]); }
                // and binned in x: cumulative error from x = 0 outwards, by the x range of a run of indices
                const size_t nb = 8, per = (ei.size() + nb - 1) / nb;
                printf("  SOURCE ENERGY by x range:");
                for (size_t b = 0; b < nb; ++b) { double e = 0.0; for (size_t i = b * per; i < std::min(ei.size(), (b + 1) * per); ++i) e += se_dint[i] + se_dkin[i];
                    printf(" [%zu-%zu] %+.3e", b * per, std::min(ei.size(), (b + 1) * per) - 1, e); }
                printf("\n");
            }

	    // The source terms are applied to INTERIOR points only (cells 1..n, vertices 0..n in each
	    // direction, the same on both sides of the domain) and the ghost cells are then refreshed from
	    // the boundary conditions. Updating ghost layers directly, as before, touched the low-side
	    // ghosts but not the high-side ones, and left them inconsistent with the cells they mirror.
	    // local = true (inside the implicit solve): no communication with other MPI ranks. Each rank's PETSc
	    // solve takes its own adaptive steps, so a halo exchange there pairs different evaluations on the ranks
	    // and deadlocks once their numbers differ; the ghosts shared with another rank keep their values from
	    // the start of the solve (the full refresh after the solve updates them).
	    void refreshSourceGhosts(bool local = false) {
	        if (!harness_ptr) return;
	        auto &reg = harness_ptr->variableRegistry;
	        for (const char *name : {"rho", "energy_ion", "vx", "vy", "vz",
	                                 "LARENF/rho", "LARENF/energy", "LARENF/vx", "LARENF/vy", "LARENF/vz"}) {
	            if (local) reg.applyBoundaryConditionsLocal(name); else reg.applyBoundaryConditions(name);
	        }
	        portableWrapper::fence();
	    }

	    std::shared_ptr<SAMS_PETSC::StiffSolver> stiff_solver; // created on first use
	    std::vector<double> u_buf;       // state handed to / returned from the solver
	    std::vector<double> u_start_buf; // copy of the state at the start of a solve, for rollback
	    PETScCtx petsc_ctx;

	    void ensureStiffSolver(LARE::LARE3DST<T_EOS>::simulationData &data, data_two_fluid_source &plasma_source);
	    void implicitSourceSolve(LARE::LARE3DST<T_EOS>::simulationData &data,
	                             LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
	                             data_two_fluid_source &plasma_source,
	                             SAMS::T_dataType dt_solve);

	    // Host-array packing in the layout above
	    void PackViewsToArray(LARE::LARE3DST<T_EOS>::simulationData &data,
	                          LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
	                          double *u);
	    void UnpackArrayToViews(const double *u,
	                            LARE::LARE3DST<T_EOS>::simulationData &data,
	                            LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral);
	    void PackSourcesToArray(data_two_fluid_source &plasma_source,
	                            LARE::LARE3DST<T_EOS>::simulationData &data,
	                            double *f);

	    // f = F(u): exact two-fluid sources of the trial state u
	    static void RHSAdapter(const double *u, double *f, void *user);

	    // Debugging aid: scan the whole state (ghost layer included) for NaN/Inf and keep a trend line.
	    // `time` < 0 means "not available at this hook". Defined in TwoFluid.cpp.
	    // See data_two_fluid_source::symmetry_check. Defined in TwoFluid.cpp.
	    void symmetryCheck(LARE::LARE3DST<T_EOS>::simulationData &data,
	                       LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
	                       data_two_fluid_source &plasma_source, long long step, double time,
	                       const char *stage, bool prepared);
	    bool symmetry_broken_reported = false;
	    // See data_two_fluid_source::noise_check. Defined in TwoFluid.cpp.
	    void noiseCheck(LARE::LARE3DST<T_EOS>::simulationData &data,
	                    LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
	                    data_two_fluid_source &plasma_source, long long step, double time, const char *stage);
	    int noise_decade_reported = -13;
	    // See data_two_fluid_source::nan_check. Defined in TwoFluid.cpp.
	    void nanCheck(LARE::LARE3DST<T_EOS>::simulationData &data,
	                  LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
	                  data_two_fluid_source &plasma_source, long long step, double time, const char *stage);
	    int symmetry_decade_reported = -17;   // highest power of ten already reported

	    void watchState(LARE::LARE3DST<T_EOS>::simulationData &data,
	                    LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
	                    data_two_fluid_source &plasma_source,
	                    const char *label, double time, bool trail);

	    // Compute xi_n0, xi_p0, T_norm and phi_hat from T0, P_ref and rho_ref, print them, and check
	    // them against the actual initial state. Called once from initialiseSource. Defined in TwoFluid.cpp.
	    void setNormalisation(LARE::LARE3DST<T_EOS>::simulationData &data,
	                          LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
	                          data_two_fluid_source &plasma_source);

	    // Print the build and run configuration (all two-fluid flags and parameters) once at start-up,
	    // so every log records exactly which physics and solver settings produced it. Defined in TwoFluid.cpp.
	    void printConfiguration(LARE::LARE3DST<T_EOS>::simulationData &data,
	                            LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
	                            data_two_fluid_source &plasma_source);

	public:
	    // Called by the runner at the end of the run; releases the PETSc objects
	    void finalize();

	    // Blocks compilation if the Equation Of State is not idealGas
            static_assert(std::is_same_v<T_EOS, idealGas>);
        
            static constexpr std::string_view name = "PIP";
            
            using dataPack = SAMS::dataPacks::multiPack<data_two_fluid_source,oldData>;
            
            using T_dataType = SAMS::T_dataType;

            // (the n-level rate tables are read in initialiseSource: initialize runs before the problem's
            // controlVariables, so ion_rec_nlevel is not yet known here)
            void initialize(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source){};
            void defaultValues(data_two_fluid_source & plasma_source);
            void allocate(data_two_fluid_source &plasma_source,SAMS::harness &harness);
            void registerVariables(SAMS::harness &harness,data_two_fluid_source &plasma_source);
            
            void registerAxes(SAMS::harness &harness,data_two_fluid_source &plasma_source)
            {
                auto &axisReg = harness.axisRegistry;
                axisReg.registerLogicalAxis("species"); // always: see the n-level arrays in registerVariables
            }

            // Size the "species" axis of the n-level arrays. Runs in setDomain, after the problem's
            // controlVariables (so ion_rec_nlevel is known) and before getVariables. With ion_rec_nlevel the
            // axis has 7 entries with indices 1..7 (the arrays are 1-based); the model uses 1..5 for the bound
            // levels and 6 for the ion (nlevel_rates.h), 7 is unused; otherwise one
            // entry, so the always-registered level arrays cost about one grid-sized array each.
            // The n-level rate tables are read here too, so that the problem's initialConditions can use
            // get_equilibrium (initialize runs before controlVariables, so ion_rec_nlevel is not known there).
            void setDomain(SAMS::harness &harness, data_two_fluid_source &plasma_source)
            {
                harness.axisRegistry.setDomainValues("species", plasma_source.ion_rec_nlevel ? 7 : 1,
                                                     [](COUNT_TYPE i){ return i; });
                if (plasma_source.ion_rec_nlevel && plasma_source.grid_logT.data() == nullptr) {
                    two_fluid_read_rates(plasma_source);
                    if (plasma_source.grid_logT.data() == nullptr) {
                        printf("PIP: ion_rec_nlevel needs the rate tables (%s, a build with USE_NETCDF=ON); stopping\n",
                               plasma_source.data_path.c_str());
                        std::abort();
                    }
                    two_fluid_test_rates(plasma_source);
                }
                if (plasma_source.ion_rec_nlevel) {
                    // work arrays of the level remap, registered here (only for the n-level model) so that the
                    // problem can attach boundary conditions; same layout as LARENF/rho and LARENF/dm
                    auto &varRegistry = harness.variableRegistry;
                    const int ghosts = 2;
                    for (const auto &name : levelRemapVariables()) {
                        if (name == "PIPLevels/dm")
                            varRegistry.registerVariable<T_dataType>(name, pw::arrayTags::accelerated,
                                SAMS::dimension("X", ghosts, SAMS::staggerType::CENTRED),
                                SAMS::dimension("Y", ghosts, SAMS::staggerType::CENTRED),
                                SAMS::dimension("Z", ghosts, SAMS::staggerType::CENTRED));
                        else
                            varRegistry.registerVariable<T_dataType>(name, pw::arrayTags::accelerated,
                                SAMS::dimension("X", ghosts), SAMS::dimension("Y", ghosts), SAMS::dimension("Z", ghosts));
                    }
                }
            }
            
            void initialiseSource(LARE::LARE3DST<T_EOS>::simulationData &data,LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source){
                printConfiguration(data,dataNeutral,plasma_source);
                setNormalisation(data,dataNeutral,plasma_source); // must precede get_ac and the rates
                printf("Getting IC for two_fluid rates \n");
                get_ac(data,dataNeutral,plasma_source);
                if (plasma_source.ion_rec_nlevel) {
                    set_reference_recombination(data,plasma_source);
                    initialise_level_populations(data,dataNeutral,plasma_source);
                    if (plasma_source.ionisation_potential && plasma_source.nlevel_balance_heating) {
                        // A_heat = the initial net loss in each cell (ion_loss of the initial state)
                        ion_rec_rates_nlevel(data,dataNeutral,plasma_source);
                        set_bc_heating(data,plasma_source);
                    }
                }
                if (plasma_source.ion_rec_empirical) {
                    // A_heat = phi_I at t = 0 (eq. 18): the rates (and hence ion_loss) must exist first
                    ion_rec_rates_empirical(data,dataNeutral,plasma_source);
                    set_bc_heating(data,plasma_source);
                }
                get_two_fluid_source(data,dataNeutral,plasma_source);
                if (plasma_source.symmetry_check) { symmetryCheck(data,dataNeutral,plasma_source,0,0.0,"initial condition",false); }
                if (plasma_source.noise_check) { noiseCheck(data,dataNeutral,plasma_source,0,0.0,"initial condition"); } if (plasma_source.nan_check) { nanCheck(data,dataNeutral,plasma_source,0,0.0,"initial condition"); }
            }
            
            void getVariables(data_two_fluid_source &plasma_source,oldData &oldData, SAMS::harness &harness){
                harness_ptr = &harness; // for refreshSourceGhosts()
                source_ptr = &plasma_source; // for the checkpoint (substep_dt)
                allocate(plasma_source, harness);
                if (plasma_source.ion_rec_nlevel) {
                    auto &varRegistry = harness.variableRegistry;
                    varRegistry.fillPPArray("PIPLevels/rho_n", plasma_source.level_rho_n);
                    varRegistry.fillPPArray("PIPLevels/dm", plasma_source.level_dm);
                    for (int l = 1; l <= 5; ++l)
                        varRegistry.fillPPArray("PIPLevels/f" + std::to_string(l), plasma_source.level_f[l]);
                }
            }
            void beforeStartOfTimestep(LARE::LARE3DST<T_EOS>::simulationData &data,LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source){
                if (plasma_source.debug_twofluid_steps) {printf("beforeStartofTimestep start \n");}
                if (plasma_source.watch_state) { watchState(data,dataNeutral,plasma_source,"start of step (after the previous step's hooks)",-1.0,false); }
                get_ac(data,dataNeutral,plasma_source); //These might not be needed
                get_two_fluid_source(data,dataNeutral,plasma_source);
                if (plasma_source.debug_twofluid_steps) {printf("beforeStartofTimestep end \n");}
                //apply_two_fluid_source(data,dataNeutral,plasma_source);
            };
            
            void applySourceTermsStart(LARE::LARE3DST<T_EOS>::simulationData &data,LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source,oldData &oldData,SAMS::timeState &timeData){
                if (plasma_source.debug_twofluid_steps) {printf("applySourceTermsStart start \n");}
                if (plasma_source.symmetry_check) { symmetryCheck(data,dataNeutral,plasma_source,timeData.step,timeData.time,"start of step",true); }
                if (plasma_source.noise_check) { noiseCheck(data,dataNeutral,plasma_source,timeData.step,timeData.time,"start of step"); } if (plasma_source.nan_check) { nanCheck(data,dataNeutral,plasma_source,timeData.step,timeData.time,"start of step"); }
                if (plasma_source.watch_state) { watchState(data,dataNeutral,plasma_source,"before the first source half-step",timeData.time,false); }
                if (plasma_source.check_conservation) {copyState(data, dataNeutral, oldData);};
                if (plasma_source.check_source) {checkSourceConservation(data,dataNeutral,plasma_source);};
                if (plasma_source.implicit) {
                    // Implicit PETSc solve of the first Strang half step
                    plasma_source.substep_dt = 0.5 * timeData.dt; // Strang splitting factor
                    implicitSourceSolve(data, dataNeutral, plasma_source, plasma_source.substep_dt);
                } else if ((plasma_source.substepping) && (plasma_source.two_fluid_timestep<timeData.dt)){
                    //set up the substepping for the two-fluid routines
                    int n_substeps=std::ceil(0.5*timeData.dt/plasma_source.two_fluid_timestep);
                    plasma_source.substep_dt=0.5*timeData.dt/n_substeps; //0.5 from strang split. Not sure if needed elsewhere
                    printf("Beginning subcycle, n, dt, dt_plasma, dt_sub %i, %.12e, %.12e, %.12e \n",n_substeps,timeData.dt, plasma_source.two_fluid_timestep,plasma_source.substep_dt);
                    for (int i = 0; i < n_substeps; i++) {
                        get_ac(data,dataNeutral,plasma_source);
                        plasma_source.nlevel_advance_dt = plasma_source.substep_dt;   // n-level populations
                        get_two_fluid_source(data,dataNeutral,plasma_source);
                        plasma_source.nlevel_advance_dt = 0.0;
                        apply_two_fluid_source(data,dataNeutral,plasma_source);
                    }
                } else {
                    //Explicit time integration
                    plasma_source.substep_dt=0.5*data.dt;//0.5 from strang split.
                    // (measured before the sources are evaluated: with the n-level model that evaluation already
                    // advances the level populations)
                    if (plasma_source.check_source_energy) sourceEnergyBefore(data, dataNeutral, plasma_source);
                    if (plasma_source.ion_rec_empirical || plasma_source.ion_rec_nlevel) {
                        // With ionisation/recombination the sources are recomputed here instead of reusing those of
                        // the previous half-step: the IR updates divide by the mass AFTER the update, which the
                        // reused sources computed for the mass before that half-step (energy then not conserved
                        // where ionisation is fast). Collisions alone exchange no mass and keep the reuse.
                        get_ac(data,dataNeutral,plasma_source);
                        plasma_source.nlevel_advance_dt = plasma_source.substep_dt;   // n-level populations
                        get_two_fluid_source(data,dataNeutral,plasma_source);
                        plasma_source.nlevel_advance_dt = 0.0;
                    }
                    apply_two_fluid_source(data,dataNeutral,plasma_source);
                    if (plasma_source.check_source_energy) sourceEnergyAfter(data, dataNeutral, plasma_source, timeData);
                }
                if (plasma_source.debug_twofluid_steps) {printf("applySourceTermsStart end \n");}
            };

            // Symmetry-check hooks. PIP is registered after both LARE packages, so each of these runs
            // after the corresponding LARE stage has been done for both fluids.
            void afterSourceTermsStart(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source, SAMS::timeState &timeData){
                if (plasma_source.symmetry_check) { symmetryCheck(data,dataNeutral,plasma_source,timeData.step,timeData.time,"after source half-step 1 and re-prepare",true); }
                if (plasma_source.noise_check) { noiseCheck(data,dataNeutral,plasma_source,timeData.step,timeData.time,"after source half-step 1 and re-prepare"); } if (plasma_source.nan_check) { nanCheck(data,dataNeutral,plasma_source,timeData.step,timeData.time,"after source half-step 1 and re-prepare"); }
            }
            void startOfTimestep(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source, SAMS::timeState &timeData){
                if (plasma_source.symmetry_check) { symmetryCheck(data,dataNeutral,plasma_source,timeData.step,timeData.time,"after predictor",false); }
                if (plasma_source.noise_check) { noiseCheck(data,dataNeutral,plasma_source,timeData.step,timeData.time,"after predictor"); } if (plasma_source.nan_check) { nanCheck(data,dataNeutral,plasma_source,timeData.step,timeData.time,"after predictor"); }
            }
            void halfTimestep(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source, SAMS::timeState &timeData){
                // after the Lagrangian step of both fluids, before their remap
                if (plasma_source.ion_rec_nlevel) level_remap(data, dataNeutral, plasma_source, timeData);
                if (plasma_source.symmetry_check) { symmetryCheck(data,dataNeutral,plasma_source,timeData.step,timeData.time,"after corrector",false); }
                if (plasma_source.noise_check) { noiseCheck(data,dataNeutral,plasma_source,timeData.step,timeData.time,"after corrector"); } if (plasma_source.nan_check) { nanCheck(data,dataNeutral,plasma_source,timeData.step,timeData.time,"after corrector"); }
            }
            void endOfTimestep(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source, SAMS::timeState &timeData){
                if (plasma_source.ion_rec_nlevel && plasma_source.nlevel_remap_check) level_remap_check(data, dataNeutral, plasma_source, timeData);
                if (plasma_source.symmetry_check) { symmetryCheck(data,dataNeutral,plasma_source,timeData.step,timeData.time,"after remap",false); }
                if (plasma_source.noise_check) { noiseCheck(data,dataNeutral,plasma_source,timeData.step,timeData.time,"after remap"); } if (plasma_source.nan_check) { nanCheck(data,dataNeutral,plasma_source,timeData.step,timeData.time,"after remap"); }
            }
            void afterEndOfTimestep(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source,oldData &oldData,SAMS::timeState &timeData){
                if (plasma_source.watch_state) { watchState(data,dataNeutral,plasma_source,"after the hydro step, before the second source half-step",timeData.time,false); }
                if (plasma_source.implicit) {
                    // Implicit PETSc solve of the second Strang half step
                    plasma_source.substep_dt = 0.5 * timeData.dt; // Strang splitting factor
                    implicitSourceSolve(data, dataNeutral, plasma_source, plasma_source.substep_dt);
                } else if ((plasma_source.substepping) && (plasma_source.two_fluid_timestep<timeData.dt)){
                    //set up the substepping for the two-fluid routines
                    int n_substeps=std::ceil(0.5*timeData.dt/plasma_source.two_fluid_timestep);
                    plasma_source.substep_dt=0.5*timeData.dt/n_substeps; //0.5 from strang split. Not sure if needed elsewhere
                    printf("Second subcycle, n, dt, dt_plasma, dt_sub %i, %.12e, %.12e, %.12e \n",n_substeps,timeData.dt, plasma_source.two_fluid_timestep,plasma_source.substep_dt);
                    for (int i = 0; i < n_substeps; i++) {
                        get_ac(data,dataNeutral,plasma_source);
                        plasma_source.nlevel_advance_dt = plasma_source.substep_dt;   // n-level populations
                        get_two_fluid_source(data,dataNeutral,plasma_source);
                        plasma_source.nlevel_advance_dt = 0.0;
                        apply_two_fluid_source(data,dataNeutral,plasma_source);
                    }
                } else {
                    //Explicit time integration
                    plasma_source.substep_dt=0.5*data.dt;//0.5 from strang split.
                    if (plasma_source.check_source_energy) sourceEnergyBefore(data, dataNeutral, plasma_source);
                    get_ac(data,dataNeutral,plasma_source);
                    plasma_source.nlevel_advance_dt = plasma_source.substep_dt;   // n-level populations
                    get_two_fluid_source(data,dataNeutral,plasma_source);
                    plasma_source.nlevel_advance_dt = 0.0;
                    apply_two_fluid_source(data,dataNeutral,plasma_source);
                    if (plasma_source.check_source_energy) sourceEnergyAfter(data, dataNeutral, plasma_source, timeData);
                }
                if (plasma_source.source_budget) sourceBudgetPrint(data, plasma_source, timeData.time);
                if (plasma_source.check_conservation) {checkConservation(data,dataNeutral,oldData);};
                if (plasma_source.watch_state) { watchState(data,dataNeutral,plasma_source,"after the second source half-step",timeData.time,true); }
                if (plasma_source.symmetry_check) { symmetryCheck(data,dataNeutral,plasma_source,timeData.step,timeData.time,"after source half-step 2",false); }
                if (plasma_source.noise_check) { noiseCheck(data,dataNeutral,plasma_source,timeData.step,timeData.time,"after source half-step 2"); } if (plasma_source.nan_check) { nanCheck(data,dataNeutral,plasma_source,timeData.step,timeData.time,"after source half-step 2"); }
            };

            // Restart files: the state PIP keeps between steps outside registered variables is the previous time
            // step (dt_max_growth limiter) and the last source half-step (substep_dt). The sources evaluated at the
            // start of a step, which set its time step, use substep_dt (the backward Euler ionisation/recombination
            // exchange, which the time step limit leaves out, needs it > 0): without it a restart re-evaluated them
            // as at t = 0 and its time step dropped to the stiff exchange rate. The implicit solver's internal step
            // is not saved.
            data_two_fluid_source *source_ptr = nullptr;
            void saveCheckpoint(SAMS::checkpointState &cs){
                cs.setReal("PIP/dt_previous", static_cast<double>(dt_previous));
                if (source_ptr) cs.setReal("PIP/substep_dt", static_cast<double>(source_ptr->substep_dt));
            }
            void loadCheckpoint(const SAMS::checkpointState &cs){
                dt_previous = static_cast<SAMS::T_dataType>(cs.getReal("PIP/dt_previous"));
                // (absent in checkpoints written before it was saved)
                if (source_ptr && cs.hasReal("PIP/substep_dt"))
                    source_ptr->substep_dt = static_cast<SAMS::T_dataType>(cs.getReal("PIP/substep_dt"));
            }

            void calculateTimestep(SAMS::timeState &timeData,LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source){
                //get_ac(data,dataNeutral,plasma_source);
                //get_two_fluid_source(data,dataNeutral,plasma_source);
                if (plasma_source.debug_twofluid_steps) {printf("calculateTimestep start \n");}
                if (plasma_source.implicit && !plasma_source.implicit_limit_dt) {
                    // The implicit solver is not limited by the stiff exchange timescales;
                    // the accuracy of the source step is controlled by the PETSc adaptive time stepper.
                } else {
                set_dt_collisional(data,dataNeutral,plasma_source);
                //printf("two_fluid timestep = %f \n",plasma_source.two_fluid_timestep);
                //set_dt(data);
                if ((plasma_source.substepping) && (plasma_source.two_fluid_timestep<timeData.dt)){
                    //set up the substepping for the two-fluid routines
                    timeData.dt = plasma_source.two_fluid_timestep*plasma_source.substep_max_speedup<timeData.dt ? plasma_source.two_fluid_timestep*plasma_source.substep_max_speedup : timeData.dt;
                    //int n_substeps=std::ceil(timeData.dt/plasma_source.two_fluid_timestep);
                    //plasma_source.substep_dt=timeData.dt/n_substeps;
                    //IS THIS ALWAYS CALCULATED AFTER THE FLUID TIMESTEP?
                } else {
                    timeData.dt = plasma_source.two_fluid_timestep<timeData.dt ? plasma_source.two_fluid_timestep : timeData.dt;
                }
                } // end explicit dt limit
                if (dt_previous <= 0.0 && plasma_source.startup_dt_fraction < 1.0) {
                    // First step only: a fraction of the allowed step; the growth limit then ramps up
                    timeData.dt *= plasma_source.startup_dt_fraction;
                    printf("Start-up: first time step %g (%g x the CFL/source-limited step), then growth <= x%g per step\n",
                           static_cast<double>(timeData.dt), static_cast<double>(plasma_source.startup_dt_fraction),
                           static_cast<double>(plasma_source.dt_max_growth));
                }
                if (plasma_source.dt_max_growth > 0.0 && dt_previous > 0.0) {
                    const SAMS::T_dataType cap = plasma_source.dt_max_growth * dt_previous;
                    if (timeData.dt > cap) timeData.dt = cap;
                }
                dt_previous = timeData.dt;
                if (plasma_source.debug_twofluid_steps) {printf("calculateTimestep end \n");}
            };
            void getTimestep(SAMS::timeState &timeData, LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral){
                //data.dt = timeData.dt;
            };
            void get_two_fluid_source(LARE::LARE3DST<T_EOS>::simulationData &data,LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source);
            
            void apply_two_fluid_source(LARE::LARE3DST<T_EOS>::simulationData &data,LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source);

            void get_ac(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source);
            
            void set_dt_collisional(LARE::LARE3DST<T_EOS>::simulationData &data,LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source);
            
            void plasma_source_allocate(LARE::LARE3DST<T_EOS>::simulationData &data,LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source);
            
            // Equilibrium neutral fraction at temperature T0 [K] from the empirical rates (eq. A.5).
            // Static so that initial conditions can build an equilibrium state with the same formula.
            static void get_equilibrium_ion_fraction(T_dataType T0,T_dataType &xi_n);

            // Ionisation equilibrium of the model selected in ps, for use in initial conditions (and by
            // setNormalisation for the reference state). T [K], n_e: electron number density in the units of
            // ps.n0 (cm^-3). With ps.ion_rec_nlevel: the statistical equilibrium of the n-level model (tables
            // read in PIP::setDomain, i.e. before initialConditions), and pop[0..6], if given, receives the
            // level populations as fractions of all hydrogen (pop[1..5] bound levels, pop[6] = 1 - xi_n).
            // Otherwise the empirical equilibrium, which does not depend on n_e (pop[1] = xi_n, pop[6] = 1 - xi_n).
            static void get_equilibrium(const data_two_fluid_source &ps, T_dataType T, T_dataType n_e,
                                        T_dataType &xi_n, T_dataType *pop = nullptr);
            // The same for a given total hydrogen number density n_H (bound + ion, cm^-3), with n_e = (1 - xi_n) n_H.
            static void get_equilibrium_total_density(const data_two_fluid_source &ps, T_dataType T, T_dataType n_H,
                                                      T_dataType &xi_n, T_dataType *pop = nullptr);
            // n-level: level_populations of each cell from the local equilibrium excitation (bound levels in the
            // ratios of the equilibrium at the cell's T and n_e) and the cell's actual ion fraction. Only when the
            // initial conditions have not set them (all zero).
            void initialise_level_populations(LARE::LARE3DST<T_EOS>::simulationData &data,
                                              LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
                                              data_two_fluid_source &ps);
            // n-level: advance the level populations over dt with the rates of the last ion_rec_rates_nlevel, and
            // set gm_ion so that the fluids exchange the same mass (explicit or sub-cycled; see nlevel_subcycle)
            void advance_level_populations(LARE::LARE3DST<T_EOS>::simulationData &data,
                                           LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
                                           data_two_fluid_source &ps, SAMS::T_dataType dt);
            // n-level: advection of the neutral level fractions with the neutral mass flux (levelRemap.cpp). Runs
            // after the Lagrangian step of LARE3DNF and before its remap, and repeats that remap (same passes,
            // order and limiter) on its own copy of the neutral density, carrying the fractions as specific
            // quantities. Separate from the LARE code.
            void level_remap(LARE::LARE3DST<T_EOS>::simulationData &data,
                             LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
                             data_two_fluid_source &ps, const SAMS::timeState &ts);
            void level_remap_pass(int dir, LARE::LARE3DST<T_EOS>::simulationData &data,
                                  LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
                                  data_two_fluid_source &ps, SAMS::T_dataType xpass, SAMS::T_dataType ypass,
                                  SAMS::T_dataType zpass);
            void level_remap_check(LARE::LARE3DST<T_EOS>::simulationData &data,
                                   LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &ps,
                                   const SAMS::timeState &ts);
        public:
            // Names of the registered work variables of the level remap, which the problem must give the same
            // boundary conditions as the neutral density (level_dm: as LARENF/dm, the x-face mass flux)
            static std::vector<std::string> levelRemapVariables() {
                return {"PIPLevels/rho_n", "PIPLevels/dm", "PIPLevels/f1", "PIPLevels/f2", "PIPLevels/f3",
                        "PIPLevels/f4", "PIPLevels/f5"};
            }
            
            template<typename T_writer>
            void writeOutputMeshes(writer<T_writer> &writer, LARE::LARE3DST<T_EOS>::simulationData &data);
        
            template<typename T_writer>
            void registerOutputMeshes(writer<T_writer> &writer, LARE::LARE3DST<T_EOS>::simulationData &lare);
            
            template<typename T>
            void registerOutputVariables(writer<T> &writer, data_two_fluid_source &plasma_source);

            template<typename T>
            void writeOutputVariables(writer<T> &writer, data_two_fluid_source &plasma_source, LARE::LARE3DST<T_EOS>::simulationData &lare);

            //void allocate_neutral(SAMS::harness &harness, LARE::LARE3DST<T_EOS>::simulationData &data);
        void ion_rec_rates_empirical(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source);
        void ion_rec_rates_nlevel(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source);
        void get_collisional_source_terms(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source);
        void get_ion_rec_source_terms(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source);
        void two_fluid_read_rates(data_two_fluid_source &plasma_source);
        void two_fluid_test_rates(const data_two_fluid_source &plasma_source);
        void set_bc_heating(LARE::LARE3DST<T_EOS>::simulationData &data,data_two_fluid_source &plasma_source);
        void set_reference_recombination(LARE::LARE3DST<T_EOS>::simulationData &data,data_two_fluid_source &plasma_source);

        void checkSourceConservation(
                LARE::LARE3DST<T_EOS>::simulationData &data,
                LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
                data_two_fluid_source &plasma_source);
        void checkConservation(
                LARE::LARE3DST<T_EOS>::simulationData &data,
                LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
                oldData &oldData);
        void copyState(
            LARE::LARE3DST<T_EOS>::simulationData &data,
            LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
            oldData &oldData);
            
        void debug_rates(data_two_fluid_source& ps, const char* name)
{

printf("DEBUG: %s\n", name);
    printf("first  = %.16e\n",
           ps.collisional_ionisation_rates(0,0));

    printf("mid1   = %.16e\n",
           ps.collisional_ionisation_rates(50,0));

    printf("mid2   = %.16e\n",
           ps.collisional_ionisation_rates(50,4));

    printf("last   = %.16e\n",
           ps.collisional_ionisation_rates(100,4));
           
   
printf("data ptr = %p\n",
       ps.collisional_ionisation_rates.data());

printf("%p\n",
       &ps.collisional_ionisation_rates(50,4));
       
    }
    };
}

//template class TWOFLUID::PIP<LARE::idealGas>;

#define EOS_DEF(value) template class TWOFLUID::PIP<value>;
EOS_DENSITY_ENERGY
#undef EOS_DEF

#endif // TWOFLUID_H
