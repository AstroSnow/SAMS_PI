
#include "TwoFluidTest.h"

namespace examples
{

        /**
         * Internal function to attach boundary conditions to a variable
         * @param varName Name of the variable to attach boundary conditions to
         * @param harness SAMS harness
         */
        void TwoFluidTest::attachBoundaryConditions(const std::string& varName, SAMS::harness &harness)
        {
            SAMS::variableDef &varDef = harness.variableRegistry.getVariable(varName);
            //Periodic boundaries in Y and Z
            std::shared_ptr<SAMS::boundaryConditions> periodicBC = std::make_shared<SAMS::simplePeriodicBC<SAMS::T_dataType, 3>>(varDef);
            varDef.addBoundaryCondition(1, periodicBC);
            varDef.addBoundaryCondition(2, periodicBC);

            std::shared_ptr<SAMS::boundaryConditions> freeBC = std::make_shared<SAMS::simpleZeroGradientBC<SAMS::T_dataType, 3>>(varDef);
            // Lower x edge: symmetry plane through the current sheet; upper x edge: open
            int faceDim = -1;
            const SAMS::T_dataType parity = sheetMirrorParity(varName, faceDim);
            std::shared_ptr<SAMS::boundaryConditions> symBC =
                std::make_shared<SAMS::reflectionBC<SAMS::T_dataType, 3>>(varDef, parity, faceDim);
            varDef.addBoundaryCondition(0, SAMS::domain::edges::lower, symBC);
            varDef.addBoundaryCondition(0, SAMS::domain::edges::upper, freeBC);
        }

        SAMS::T_dataType TwoFluidTest::sheetMirrorParity(const std::string &varName, int &faceDim)
        {
            // Plain reflection x -> -x: v_x is odd (polar vector); B_y and B_z are odd (axial vector);
            // densities, energies, v_y, v_z and B_x are even. dm is the x mass flux during the x remap
            // (odd, face-centred in x). PIP's flag_bnd = 3 flips v_x, B_y and v_z instead of B_z: the two
            // differ only in the z components, which are identically zero in this problem.
            faceDim = -1;
            if (varName == "LARE/dm" || varName == "LARENF/dm" || varName == "PIPLevels/dm") { faceDim = 0; return -1.0; }
            for (const char *odd : {"vx", "LARE/vx1", "LARENF/vx", "LARENF/vx1", "by", "bz"}) {
                if (varName == odd) return -1.0;
            }
            return 1.0;
        }

        /**
         * Set up the LARE style simulation control variables
         * @note This should later be moved to a more general approach
         * when we have multiple core solvers.
         * @param data LARE3D simulation data
         */
        void TwoFluidTest::controlVariables(LARE::LARE3DST<T_EOS>::simulationData &data,LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
                                            TWOFLUID::data_two_fluid_source &plasma_source)
        {
            // Run length and grid: half domain x in [0, x_half] (1D: two cells in y and z)
            data.t_end = sh21.t_end;
            data.dt_snapshots = sh21.dt_snapshots;
            data.nx = sh21.nx;
            data.ny = 2;
            data.nz = 2;
            data.x_min = 0.0;
            data.x_max = sh21.x_half;
            data.y_min = 0.0;
            data.y_max = (data.x_max - data.x_min) * data.ny / data.nx;
            data.z_min = 0.0;
            data.z_max = (data.x_max - data.x_min) * data.nz / data.nx;
            printf("snow_hillier_2021: half domain x in [0, %g], %lld cells, symmetry plane at x = 0\n",
                   static_cast<double>(sh21.x_half), static_cast<long long>(data.nx));

            data.dt_multiplier = 0.8; // Default multiplier for time step
            data.geometry = LARE::geometryType::Cartesian;
            // Shock viscosity coefficients (visc1 was 0.8: with dt_multiplier 0.8 the linear term drives an
            // odd-even velocity mode)
            data.visc1 = 0.1;
            data.visc2 = 1.0;
            dataNeutral.visc1 = data.visc1;
            dataNeutral.visc2 = data.visc2;

            // Ratio of specific heat capacities
            data.gas_gamma = 5.0/3.0;
            dataNeutral.gas_gamma = data.gas_gamma;

            // Average mass of an ion in proton masses
            data.mf = 1.0;
            //Run with normalised mu0
            data.mu0 = 1.0;

            // Resistive MHD options
            data.resistiveMHD = false;
            data.eta_background = 1.e-10;
            data.j_max = 1.0;
            data.eta0 = 2.e-10;

            // Remap energy corrections: kinetic (both fluids) and magnetic (plasma)
            data.rke = sh21.rke;
            dataNeutral.rke = sh21.rke;
            data.rme = sh21.rme;

            // The two-fluid parameters that define this problem. They are set here, rather than in
            // twofluid.h, so that the initial state and the source terms cannot disagree: the
            // equilibrium in initialConditions is built from the same T0, and setNormalisation()
            // derives T_norm and phi_hat from the same reference state.
            plasma_source.T0 = sh21.T0;
            plasma_source.t_ir = sh21.tau_IR;
            plasma_source.alpha0 = sh21.alpha0;
            plasma_source.rho_ref = sh21.rho_t;
            plasma_source.P_ref = 0.5 * sh21.beta * sh21.B0 * sh21.B0;
            plasma_source.collisions = true;
            plasma_source.ion_rec_empirical = sh21.ionisation_recombination && !sh21.nlevel;
            plasma_source.ion_rec_nlevel = sh21.ionisation_recombination && sh21.nlevel;
            // n-level: the energy exchange of the level transitions (collisional, and photo terms with radiation)
            plasma_source.ionisation_potential = (plasma_source.ion_rec_empirical || plasma_source.ion_rec_nlevel) && sh21.ionisation_potential;
            plasma_source.n0 = sh21.n0;
            plasma_source.nlevel_radiation = sh21.nlevel_radiation;
            plasma_source_ptr = &plasma_source;

            printf("Snow & Hillier (2021) slow-mode shock: setting T0 = %g K, t_ir = %g, alpha0 = %g,\n"
                   "  rho_ref = %g, P_ref = %g, empirical rates %s, n-level rates %s (n0 = %g cm^-3), %s model\n",
                   static_cast<double>(plasma_source.T0), static_cast<double>(plasma_source.t_ir),
                   static_cast<double>(plasma_source.alpha0), static_cast<double>(plasma_source.rho_ref),
                   static_cast<double>(plasma_source.P_ref),
                   plasma_source.ion_rec_empirical ? "on" : "off",
                   plasma_source.ion_rec_nlevel ? "on" : "off", static_cast<double>(plasma_source.n0),
                   plasma_source.ion_rec_nlevel ? "n-level IR" : !plasma_source.ion_rec_empirical ? "collisions-only"
                                                : plasma_source.ionisation_potential ? "IRIP" : "IR");
        }

        /**
         * Set up the simulation domain
         * @param harness SAMS harness
         * @param data LARE3D simulation data
         */
        void TwoFluidTest::setDomain(SAMS::harness &harness, LARE::LARE3DST<T_EOS>::simulationData &data,LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral) 
        {
            auto &axisReg = harness.axisRegistry;
            axisReg.setDomain("X", data.nx, data.x_min, data.x_max);
            axisReg.setDomain("Y", data.ny, data.y_min, data.y_max);
            axisReg.setDomain("Z", data.nz, data.z_min, data.z_max);
        }

        /**
         * Set boundary conditions for the simulation
         * @param harness SAMS harness
         */
        void TwoFluidTest::setBoundaryConditions(SAMS::harness &harness)
        {
            //Grab variables and set boundary condition functions
            attachBoundaryConditions("bx", harness);
            attachBoundaryConditions("by", harness);
            attachBoundaryConditions("bz", harness);
            attachBoundaryConditions("energy_ion", harness);
            attachBoundaryConditions("rho", harness);
            attachBoundaryConditions("vx", harness);
            attachBoundaryConditions("vy", harness);
            attachBoundaryConditions("vz", harness);
            attachBoundaryConditions("LARE/vx1", harness);
            attachBoundaryConditions("LARE/vy1", harness);
            attachBoundaryConditions("LARE/vz1", harness);
            attachBoundaryConditions("LARE/dm", harness);
        
            attachBoundaryConditions("LARENF/energy", harness);
            attachBoundaryConditions("LARENF/rho", harness);
            attachBoundaryConditions("LARENF/vx", harness);
            attachBoundaryConditions("LARENF/vy", harness);
            attachBoundaryConditions("LARENF/vz", harness);
            attachBoundaryConditions("LARENF/vx1", harness);
            attachBoundaryConditions("LARENF/vy1", harness);
            attachBoundaryConditions("LARENF/vz1", harness);
            attachBoundaryConditions("LARENF/dm", harness);

            // n-level: the work variables of the level remap take the neutral density's conditions
            // (PIPLevels/dm: those of LARENF/dm)
            if (plasma_source_ptr && plasma_source_ptr->ion_rec_nlevel)
                for (const auto &name : TWOFLUID::PIP<T_EOS>::levelRemapVariables()) attachBoundaryConditions(name, harness);
        }

        /**
         * Initial conditions: Snow & Hillier (2021), A&A 645, A81, eqs. 79-84
         * @param harnessRef SAMS harness
         * @param data LARE3D simulation data
         */
        void TwoFluidTest::initialConditions(SAMS::harness &harnessRef, LARE::LARE3DST<T_EOS>::simulationData &data,LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral)
        {
            printf("Snow & Hillier (2021) reconnection-driven slow-mode shock\n");

            pw::portableArray<SAMS::T_dataType, 3> rho;
            pw::portableArray<SAMS::T_dataType, 3> bx,by,bz;
            pw::portableArray<SAMS::T_dataType, 3> energy;
            pw::portableArray<SAMS::T_dataType, 3> rho_n;
            pw::portableArray<SAMS::T_dataType, 3> energy_neutral;
            pw::portableArray<SAMS::T_dataType, 1> xc, yc, zc;

            auto &axisRegistry = harnessRef.axisRegistry;
            axisRegistry.fillPPLocalAxis("X", xc, SAMS::staggerType::CENTRED);
            axisRegistry.fillPPLocalAxis("Y", yc, SAMS::staggerType::CENTRED);
            axisRegistry.fillPPLocalAxis("Z", zc, SAMS::staggerType::CENTRED);

            auto &varRegistry = harnessRef.variableRegistry;
            varRegistry.fillPPArray("rho", rho);
            varRegistry.fillPPArray("bx", bx);
            varRegistry.fillPPArray("by", by);
            varRegistry.fillPPArray("bz", bz);
            varRegistry.fillPPArray("energy_ion", energy);
            varRegistry.fillPPArray("LARENF/rho", rho_n);
            varRegistry.fillPPArray("LARENF/energy", energy_neutral);

            // Equilibrium composition at T0 (and n0 for the n-level model), from the same routine setNormalisation() uses
            SAMS::T_dataType xi_n;
            TWOFLUID::PIP<T_EOS>::get_equilibrium(*plasma_source_ptr, sh21.T0, sh21.n0, xi_n);
            const SAMS::T_dataType xi_i = 1.0 - xi_n;
            const SAMS::T_dataType P_t = 0.5 * sh21.beta * sh21.B0 * sh21.B0;   // eqs. 83-84
            const SAMS::T_dataType P_p = 2.0*xi_i/(xi_n + 2.0*xi_i) * P_t;
            const SAMS::T_dataType P_n = xi_n/(xi_n + 2.0*xi_i) * P_t;
            const SAMS::T_dataType rho_p0 = xi_i * sh21.rho_t;                  // eq. 82
            const SAMS::T_dataType rho_n0 = xi_n * sh21.rho_t;                  // eq. 81
            const SAMS::T_dataType e_p = P_p / ((data.gas_gamma - 1.0) * rho_p0);        // specific energies
            const SAMS::T_dataType e_n = P_n / ((dataNeutral.gas_gamma - 1.0) * rho_n0);
            const SAMS::T_dataType Bx = sh21.Bx, B0 = sh21.B0;
            printf("  current sheet: sharp step at x = 0 (as PIP with sharp_interface = .true.)\n");
            printf("  xi_n = %.6f, P_t = %g, T = %.6f, plasma beta = %g, B_x = %g, B_y = -/+%g for x >/< 0\n",
                   static_cast<double>(xi_n), static_cast<double>(P_t),
                   static_cast<double>(dataNeutral.gas_gamma*P_n/rho_n0),
                   static_cast<double>(sh21.beta), static_cast<double>(Bx), static_cast<double>(B0));

            pw::applyKernel(
                LAMBDA(SAMS::T_indexType ix, SAMS::T_indexType iy, SAMS::T_indexType iz)
                {
                    rho(ix, iy, iz) = rho_p0;
                    rho_n(ix, iy, iz) = rho_n0;
                    energy(ix, iy, iz) = e_p;
                    energy_neutral(ix, iy, iz) = e_n;
                    bx(ix, iy, iz) = Bx;
                    by(ix, iy, iz) = (xc(ix) > 0.0) ? -B0 : B0;           // eq. 80
                },
                rho.getRange(0), rho.getRange(1), rho.getRange(2));
        }

       /**
         * Check whether to terminate the simulation
         * @param terminate Boolean flag to set to true to terminate the simulation
         * @param data LARE3D simulation data
         * @param tData SAMS time state data
         * This function checks whether the simulation should terminate based on LARE3D data.
         * It sets the terminate flag to true if the simulation should end.
         */
        void TwoFluidTest::queryTerminate(bool &terminate, LARE::LARE3DST<T_EOS>::simulationData &data,LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, SAMS::timeState &tData){
            if (tData.time >= data.t_end){
                terminate |= true;
            }
        }

        /**
         * Check whether to output data to disk
         * @param shouldOutput Boolean flag to set to true to output data
         * @param data LARE3D simulation data
        * @param tData SAMS time state data
         * This function checks whether data should be output to disk based on LARE3D data.
         * It returns true if data should be output.
         */
        void TwoFluidTest::queryOutput(bool &shouldOutput, LARE::LARE3DST<T_EOS>::simulationData &data,LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, SAMS::timeState &tData){
            if (nextOutputTime < 0.0) nextOutputTime = data.dt_snapshots;
            if (tData.time >= (nextOutputTime) || (tData.time == 0.0)){
                shouldOutput |= true;
                nextOutputTime += data.dt_snapshots;
            }
        }
}
