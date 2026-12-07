#ifndef TWOFLUIDTEST_H
#define TWOFLUIDTEST_H

#include "harness.h"
#include "runner.h"
#include "builtInBoundaryConditions.h"
#include "TWOFLUID/twofluid.h"
//#include "../PhysicsPackages/TWOFLUID/twofluid.h"


namespace examples
{

    namespace pw = portableWrapper;

    /**
     * The reconnection-driven slow-mode shock of Snow & Hillier (2021), A&A 645, A81 (Sect. 4, and Sect. 5 for
     * the reference case): a current sheet at x = 0 in a uniform partially ionised plasma in thermal and
     * ionisation equilibrium at T0. Half domain x in [0, x_half] with a symmetry plane at x = 0 (the sheet),
     * as PIP's shock_tube_ion set-up with flag_bnd(1) = 3, and an open boundary at x = x_half.
     * Run with: sams LARE3DST LARE3DNF PIP TwoFluidTest
     */
    class TwoFluidTest
    {
    private:

        /**
         * Internal function to attach boundary conditions to a variable
         * @param varName Name of the variable to attach boundary conditions to
         * @param harness SAMS harness
         */
        void attachBoundaryConditions(const std::string& varName, SAMS::harness &harness);
        // Parity (+1 even, -1 odd) of a variable under the reflection x -> -x about the current sheet
        // (B is an axial vector), for the symmetry plane. faceDim returns 0 for data holding fluxes
        // through x faces although registered cell-centred (LARE's remap mass flux dm).
        static SAMS::T_dataType sheetMirrorParity(const std::string &varName, int &faceDim);

    public:

        using T_EOS = LARE::idealGas;
        /**
         * Name of the simulation. Must be unique across all simulations in the executable.
         */
        constexpr static std::string_view name = "TwoFluidTest";

        /**
         * Parameters of the problem. Units are the paper's: Alfven speed B0/sqrt(rho_t) = 1, rho_t = 1, and
         * alpha0 = 1 so that the unit of time is the collision time.
         */
        struct snowHillier2021Parameters {
            SAMS::T_dataType T0 = 1.0e4;     // reference temperature [K]: xi_n = 0.99734 (empirical rates)
            SAMS::T_dataType beta = 0.1;     // plasma beta, P_t = beta * B0^2 / 2
            SAMS::T_dataType B0 = 1.0;       // |B_y| either side of the current sheet
            SAMS::T_dataType Bx = 0.1;       // guide (normal) field component, eq. 79
            SAMS::T_dataType rho_t = 1.0;    // total density
            SAMS::T_dataType tau_IR = 1.0e-3;// recombination rate relative to the collision rate
            SAMS::T_dataType alpha0 = 1.0;   // collisional coefficient at t = 0
            // false: collisional coupling only (momentum and thermal exchange, alpha_c = alpha0 sqrt((T_p + T_n)/2T0));
            // no ionisation, recombination or ionisation potential (PIP: flag_IR = 0).
            bool ionisation_recombination = false;
            // with ionisation_recombination: true the IRIP model (empirical rates with the ionisation potential and
            // its balancing heating; PIP flag_IR = 3, flag_IR_type = 0), false the IR model (flag_IR_type = 1).
            // With nlevel: the energy terms of the level transitions.
            bool ionisation_potential = true;
            // with ionisation_recombination: the n-level hydrogen model (5 levels and the continuum; rate tables,
            // USE_NETCDF build) instead of the empirical rates. The initial state is then the n-level equilibrium
            // at T0 and the reference electron density n0.
            bool nlevel = false;
            bool nlevel_radiation = true;    // n-level: radiative rates of the T_rad field (false: collisions only)
            SAMS::T_dataType n0 = 1.0e16;    // reference electron number density [cm^-3] (rates only)
            // Run length, domain and grid: x in [0, x_half] with nx cells (dx = x_half/nx). Fast-mode signals travel
            // at ~1.05 in these units, so scale x_half with t_end.
            SAMS::T_dataType t_end = 100.0;
            SAMS::T_dataType dt_snapshots = 10.0;
            SAMS::T_dataType x_half = 2000.0;
            SAMS::T_indexType nx = 100000;   // dx = 0.02
            // Remap energy corrections (LARE numerics, off by default): rke returns the kinetic energy the remap
            // dissipates as heat (both fluids), rme the magnetic energy (plasma, x-pass). The TwoFluidWIP
            // production runs (collisions-only, IR, IRIP and n-level long runs) had both on.
            bool rke = false;
            bool rme = false;
        } sh21;

        /**
         * Initial conditions should not be timed
         */
        constexpr static bool timeSimulation = false;

        /**
         * Set up the LARE style simulation control variables
         * @note This should later be moved to a more general approach
         * when we have multiple core solvers.
         * @param data LARE3D simulation data
         */
        void controlVariables(LARE::LARE3DST<T_EOS>::simulationData &data,LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
                              TWOFLUID::data_two_fluid_source &plasma_source);

        /**
         * Set up the simulation domain
         * @param harness SAMS harness
         * @param data LARE3D simulation data
         */
        void setDomain(SAMS::harness &harness, LARE::LARE3DST<T_EOS>::simulationData &data,LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral);

        /**
         * Set boundary conditions for the simulation
         * @param harness SAMS harness
         */
        void setBoundaryConditions(SAMS::harness &harness);

        /**
         * Initial conditions: the current sheet (eqs. 79-84)
         * @param harnessRef SAMS harness
         * @param data LARE3D simulation data
         */
        void initialConditions(SAMS::harness &harnessRef, LARE::LARE3DST<T_EOS>::simulationData &data,LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral);

       /**
         * Check whether to terminate the simulation
         * @param terminate Boolean flag to set to true to terminate the simulation
         * @param data LARE3D simulation data
         * @param tData SAMS time state data
         * This function checks whether the simulation should terminate based on LARE3D data.
         * It sets the terminate flag to true if the simulation should end.
         */
        void queryTerminate(bool &terminate, LARE::LARE3DST<T_EOS>::simulationData &data,LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, SAMS::timeState &tData);

        /**
         * Check whether to output data to disk
         * @param shouldOutput Boolean flag to set to true to output data
         * @param data LARE3D simulation data
        * @param tData SAMS time state data
         * This function checks whether data should be output to disk based on LARE3D data.
         * It returns true if data should be output.
         */
        void queryOutput(bool &shouldOutput, LARE::LARE3DST<T_EOS>::simulationData &data,LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, SAMS::timeState &tData);
        // Time of the next snapshot (negative: not set yet, first snapshot at dt_snapshots). Saved in restart files.
        double nextOutputTime = -1.0;
        // the PIP source data (set in controlVariables), for PIP::get_equilibrium in initialConditions
        const TWOFLUID::data_two_fluid_source *plasma_source_ptr = nullptr;
        void saveCheckpoint(SAMS::checkpointState &cs){ cs.setReal("TwoFluidTest/nextOutputTime", nextOutputTime); }
        void loadCheckpoint(const SAMS::checkpointState &cs){ nextOutputTime = cs.getReal("TwoFluidTest/nextOutputTime"); }

    };
}
#endif // TWOFLUIDTEST_H
