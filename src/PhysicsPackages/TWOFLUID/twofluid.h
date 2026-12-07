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
        // Energy-conserving frictional heating: the momentum exchange acts on the vertex velocities, so the heat it
        // releases is the kinetic energy each vertex loses (exact, from its old and new velocities and the vertex
        // masses m_v = 1/8 sum rho cv), returned to the 8 cells around it, half to each fluid (apply_two_fluid_source).
        // (A cell-centred heating from vertex-averaged velocities underestimates it, as averaging reduces
        // |v_n - v_p|^2: 3.8% of it at alpha0 = 1.) Only the COLLISIONAL velocity change counts here; the
        // ionisation/recombination part is split by the share of each fluid in the exchanged mass.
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
        // Updated in each source application by one backward Euler step of the 6-state system in each cell (5 bound
        // levels and the ion, rates frozen over the step; advance_level_populations), stable for any stiffness.
        // Gamma_ion of the fluids for the step is then set so that the plasma mass change equals that of the
        // populations: Gamma_ion = (dN_ion/dt + Gamma_rec rho_p)/rho_n.
        // n-level energy (with ionisation_potential): the plasma thermal energy changes by I_j - I_i for every
        // collisional transition i -> j (ionisation and excitation cost, three-body recombination and
        // de-excitation return), plus, with radiation, the photon excess of each photoionisation and minus the
        // electron kinetic energy of each radiative recombination. Radiative bound-bound transitions do not change
        // it (their energy leaves or arrives as photons). There is no balancing heating (as in PIP's n-level model).
        SAMS::T_dataType nlevel_advance_dt = 0.0;   // internal: > 0 while a source application advances the populations
        // Remap of the populations: levelRemap.cpp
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
        // The collisional coefficient is alpha_c = alpha0*sqrt((T_p+T_n)/(2*T_norm)) as in eq. 11, so that
        // alpha_c(t=0) = alpha0.
        SAMS::T_dataType P_ref=1.0;
        SAMS::T_dataType rho_ref=1.0;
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

        
        // Start-up time step: the first step is startup_dt_fraction times the step the CFL and source
        // limits would allow (relative, so it adapts to the grid and the problem), and afterwards dt may
        // grow by at most a factor dt_max_growth per step until those limits are reached. This ramps up
        // to the CFL step instead of starting with it, which would hit an unresolved initial
        // discontinuity (e.g. the current sheet) with a violent first large step. With x1.1 per step
        // the ramp takes about ln(1/startup_dt_fraction)/ln(1.1) steps (~73 for 1e-3).
        // startup_dt_fraction >= 1 or dt_max_growth <= 0 switch the respective part off.
        SAMS::T_dataType startup_dt_fraction=1.0e-3;
        SAMS::T_dataType dt_max_growth=1.1;
        // nan_check: at every stage of every step, stop the run (all ranks) as soon as a density, specific
        // energy or velocity of either fluid is not finite, or a density or specific energy is not positive,
        // reporting the stage and the first bad cell.
        // Without it a NaN state ran on silently (the time step is then not limited) to the end time.
        bool nan_check=true;
        // Length of the current source half-step (half the time step, Strang splitting): set before every source
        // update; 0 until then (the start-up sources, which set the first time step, use the current mass)
        SAMS::T_dataType  substep_dt=0.0;
    };
    
    using idealGas = LARE::idealGas;
    using T_indexType = SAMS::T_indexType;
    using T_dataType = SAMS::T_dataType;

    template<typename T_EOS=idealGas>
    class PIP
    {
	private:
	    // Set in getVariables. Used to re-apply the boundary conditions of the fields the two-fluid
	    // sources change, so ghost cells always match the interior they mirror.
	    SAMS::harness *harness_ptr = nullptr;
	    SAMS::T_dataType dt_previous = 0.0;  // last time step, for dt_max_growth
	    // The source terms are applied to INTERIOR points only (cells 1..n, vertices 0..n in each
	    // direction, the same on both sides of the domain) and the ghost cells are then refreshed from
	    // the boundary conditions. Updating ghost layers directly, as before, touched the low-side
	    // ghosts but not the high-side ones, and left them inconsistent with the cells they mirror.
	    void refreshSourceGhosts() {
	        if (!harness_ptr) return;
	        auto &reg = harness_ptr->variableRegistry;
	        for (const char *name : {"rho", "energy_ion", "vx", "vy", "vz",
	                                 "LARENF/rho", "LARENF/energy", "LARENF/vx", "LARENF/vy", "LARENF/vz"})
	            reg.applyBoundaryConditions(name);
	        portableWrapper::fence();
	    }

	    // See data_two_fluid_source::nan_check. Defined in TwoFluid.cpp.
	    void nanCheck(LARE::LARE3DST<T_EOS>::simulationData &data,
	                  LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
	                  data_two_fluid_source &plasma_source, long long step, double time, const char *stage);
	    // Compute xi_n0, xi_p0, T_norm and phi_hat from T0, P_ref and rho_ref, print them, and check
	    // them against the actual initial state. Called once from initialiseSource. Defined in TwoFluid.cpp.
	    void setNormalisation(LARE::LARE3DST<T_EOS>::simulationData &data,
	                          LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
	                          data_two_fluid_source &plasma_source);

	    // Print the build and run configuration (the two-fluid physics and parameters) once at start-up,
	    // so every log records exactly which physics and solver settings produced it. Defined in TwoFluid.cpp.
	    void printConfiguration(LARE::LARE3DST<T_EOS>::simulationData &data,
	                            LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
	                            data_two_fluid_source &plasma_source);

	public:
	    // Blocks compilation if the Equation Of State is not idealGas
            static_assert(std::is_same_v<T_EOS, idealGas>);
        
            static constexpr std::string_view name = "PIP";
            
            using dataPack = SAMS::dataPacks::multiPack<data_two_fluid_source>;
            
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
                }
                if (plasma_source.ion_rec_empirical) {
                    // A_heat = phi_I at t = 0 (eq. 18): the rates (and hence ion_loss) must exist first
                    ion_rec_rates_empirical(data,dataNeutral,plasma_source);
                    set_bc_heating(data,plasma_source);
                }
                get_two_fluid_source(data,dataNeutral,plasma_source);
                if (plasma_source.nan_check) { nanCheck(data,dataNeutral,plasma_source,0,0.0,"initial condition"); }
            }
            
            void getVariables(data_two_fluid_source &plasma_source, SAMS::harness &harness){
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
                get_ac(data,dataNeutral,plasma_source);
                get_two_fluid_source(data,dataNeutral,plasma_source);
            };

            // One explicit source half-step (Strang splitting), before and after the hydro step
            void sourceHalfStep(LARE::LARE3DST<T_EOS>::simulationData &data,LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source, bool recompute){
                plasma_source.substep_dt=0.5*data.dt;//0.5 from strang split.
                if (recompute) {
                    get_ac(data,dataNeutral,plasma_source);
                    plasma_source.nlevel_advance_dt = plasma_source.substep_dt;   // n-level populations
                    get_two_fluid_source(data,dataNeutral,plasma_source);
                    plasma_source.nlevel_advance_dt = 0.0;
                }
                apply_two_fluid_source(data,dataNeutral,plasma_source);
            }

            void applySourceTermsStart(LARE::LARE3DST<T_EOS>::simulationData &data,LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source,SAMS::timeState &timeData){
                if (plasma_source.nan_check) { nanCheck(data,dataNeutral,plasma_source,timeData.step,timeData.time,"start of step"); }
                // With ionisation/recombination the sources are recomputed here instead of reusing those evaluated
                // for the time step (beforeStartOfTimestep): the IR updates divide by the mass AFTER the update,
                // which those sources computed for the mass before that half-step (energy then not conserved where
                // ionisation is fast). Collisions alone exchange no mass and keep the reuse.
                sourceHalfStep(data,dataNeutral,plasma_source, plasma_source.ion_rec_empirical || plasma_source.ion_rec_nlevel);
            };

            // NaN-check hooks. PIP is registered after both LARE packages, so each of these runs after the
            // corresponding LARE stage has been done for both fluids.
            void afterSourceTermsStart(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source, SAMS::timeState &timeData){
                if (plasma_source.nan_check) { nanCheck(data,dataNeutral,plasma_source,timeData.step,timeData.time,"after source half-step 1 and re-prepare"); }
            }
            void startOfTimestep(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source, SAMS::timeState &timeData){
                if (plasma_source.nan_check) { nanCheck(data,dataNeutral,plasma_source,timeData.step,timeData.time,"after predictor"); }
            }
            void halfTimestep(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source, SAMS::timeState &timeData){
                // after the Lagrangian step of both fluids, before their remap
                if (plasma_source.ion_rec_nlevel) level_remap(data, dataNeutral, plasma_source, timeData);
                if (plasma_source.nan_check) { nanCheck(data,dataNeutral,plasma_source,timeData.step,timeData.time,"after corrector"); }
            }
            void endOfTimestep(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source, SAMS::timeState &timeData){
                if (plasma_source.nan_check) { nanCheck(data,dataNeutral,plasma_source,timeData.step,timeData.time,"after remap"); }
            }
            void afterEndOfTimestep(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source,SAMS::timeState &timeData){
                sourceHalfStep(data,dataNeutral,plasma_source,true);
                if (plasma_source.nan_check) { nanCheck(data,dataNeutral,plasma_source,timeData.step,timeData.time,"after source half-step 2"); }
            };

            // Restart files: the state PIP keeps between steps outside registered variables is the previous time
            // step (dt_max_growth limiter) and the last source half-step (substep_dt). The sources evaluated at the
            // start of a step, which set its time step, use substep_dt (the backward Euler ionisation/recombination
            // exchange, which the time step limit leaves out, needs it > 0): without it a restart re-evaluated them
            // as at t = 0 and its time step dropped to the stiff exchange rate.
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
                set_dt_collisional(data,dataNeutral,plasma_source);
                timeData.dt = plasma_source.two_fluid_timestep<timeData.dt ? plasma_source.two_fluid_timestep : timeData.dt;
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
            // set gm_ion so that the fluids exchange the same mass (backward Euler in each cell)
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
        void set_bc_heating(LARE::LARE3DST<T_EOS>::simulationData &data,data_two_fluid_source &plasma_source);
        void set_reference_recombination(LARE::LARE3DST<T_EOS>::simulationData &data,data_two_fluid_source &plasma_source);

    };
}

//template class TWOFLUID::PIP<LARE::idealGas>;

#define EOS_DEF(value) template class TWOFLUID::PIP<value>;
EOS_DENSITY_ENERGY
#undef EOS_DEF

#endif // TWOFLUID_H
