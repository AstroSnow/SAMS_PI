/*
* This is a two-fluid routine for all the multi-fluid physics modules
*/

//////////////////////No idea which ones of these are needed
#include <iostream>
#include <algorithm>
#include <cfloat>
#include <climits>
#include <cmath>
#include <vector>
#include <cstdlib>
#include <cstdio>
#include <cstdint>
#include <cassert>
#include <string>
#include "pp/parallelWrapper.h"
#include "mpiManager.h"
#include "variableDef.h"
#include "harness.h"
#include "runner.h"
#include "io/writerProto.h"

#include "twofluid.h"
#include "nlevel_rates.h"

#include "variableRegistry.h"
#include "axisRegistry.h"

#ifdef SAMS_HAVE_NETCDF
#include <netcdf.h>   // only for the ion_rec_nlevel rate tables (CMake USE_NETCDF)
#endif
#include <functional>
#include <cstring>
#include <string>

// Generated at build time by cmake/gitInfo.cmake (git commit, branch, uncommitted changes).
// Falls back to "unknown" if the header is absent, e.g. when built outside CMake.
#if __has_include("sams_git_info.h")
#include "sams_git_info.h"
#endif
#ifndef SAMS_GIT_HASH
#define SAMS_GIT_HASH "unknown"
#endif
#ifndef SAMS_GIT_BRANCH
#define SAMS_GIT_BRANCH "unknown"
#endif
#ifndef SAMS_GIT_DIRTY
#define SAMS_GIT_DIRTY "unknown"
#endif

namespace TWOFLUID
{
    namespace pw = portableWrapper;
 
    DEVICEPREFIX INLINE LARE::T_dataType interpolate_collisional_excitation(const data_two_fluid_source &ps, LARE::T_dataType temperature, LARE::T_indexType lower_level_num, LARE::T_indexType upper_level_num);
    DEVICEPREFIX INLINE LARE::T_dataType interpolate_collisional_ionisation(const data_two_fluid_source &ps, LARE::T_dataType temperature, LARE::T_indexType level_num);
    DEVICEPREFIX INLINE LARE::T_dataType interpolate_radiative_recombination(const data_two_fluid_source &ps, LARE::T_dataType temperature, LARE::T_indexType level_num);
    DEVICEPREFIX INLINE LARE::T_dataType get_radiative_excitation(const data_two_fluid_source &ps, LARE::T_indexType lower_level_num, LARE::T_indexType upper_level_num);
    DEVICEPREFIX INLINE LARE::T_dataType get_radiative_de_excitation(const data_two_fluid_source &ps, LARE::T_indexType lower_level_num, LARE::T_indexType upper_level_num);
    DEVICEPREFIX INLINE LARE::T_dataType get_radiative_ionisation(const data_two_fluid_source &ps, LARE::T_indexType level_num);
    
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    /*
    * Default values
    */
    template<typename T_EOS>
    void PIP<T_EOS>::defaultValues(data_two_fluid_source & data){
        data.alpha0=1.0;
    }

//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    /**
     * Register variables with the portable array manager.
     */
    template<typename T_EOS> 
    void PIP<T_EOS>::registerVariables(SAMS::harness &harness,data_two_fluid_source &plasma_source)
    {
        auto &varRegistry = harness.variableRegistry;

        const int ghosts = 2; // 2 Ghost cells at top and bottom of each dimension

        
        varRegistry.registerVariable<T_dataType>("PIPSource/ac", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts), SAMS::dimension("Y", ghosts), SAMS::dimension("Z", ghosts));

        
        varRegistry.registerVariable<T_dataType>("PIPSource/mass", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts), SAMS::dimension("Y", ghosts), SAMS::dimension("Z", ghosts));
        
        varRegistry.registerVariable<T_dataType>("PIPSource/mass_n", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts), SAMS::dimension("Y", ghosts), SAMS::dimension("Z", ghosts));
 
               
        varRegistry.registerVariable<T_dataType>("PIPSource/energy", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts), SAMS::dimension("Y", ghosts), SAMS::dimension("Z", ghosts));


        varRegistry.registerVariable<T_dataType>("PIPSource/energy_n", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts), SAMS::dimension("Y", ghosts), SAMS::dimension("Z", ghosts));
        // backward Euler part of the energy sources (registered: the time step after a restart uses it)
        varRegistry.registerVariable<T_dataType>("PIPSource/energy_exch", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts), SAMS::dimension("Y", ghosts), SAMS::dimension("Z", ghosts));
        varRegistry.registerVariable<T_dataType>("PIPSource/energy_n_exch", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts), SAMS::dimension("Y", ghosts), SAMS::dimension("Z", ghosts));

        varRegistry.registerVariable<T_dataType>("PIPSource/vx", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts, SAMS::staggerType::HALF_CELL), SAMS::dimension("Y", ghosts, SAMS::staggerType::HALF_CELL), SAMS::dimension("Z", ghosts, SAMS::staggerType::HALF_CELL));
        
        varRegistry.registerVariable<T_dataType>("PIPSource/vx_n", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts, SAMS::staggerType::HALF_CELL), SAMS::dimension("Y", ghosts, SAMS::staggerType::HALF_CELL), SAMS::dimension("Z", ghosts, SAMS::staggerType::HALF_CELL));

        varRegistry.registerVariable<T_dataType>("PIPSource/vy", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts, SAMS::staggerType::HALF_CELL), SAMS::dimension("Y", ghosts, SAMS::staggerType::HALF_CELL), SAMS::dimension("Z", ghosts, SAMS::staggerType::HALF_CELL));
        
        varRegistry.registerVariable<T_dataType>("PIPSource/vy_n", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts, SAMS::staggerType::HALF_CELL), SAMS::dimension("Y", ghosts, SAMS::staggerType::HALF_CELL), SAMS::dimension("Z", ghosts, SAMS::staggerType::HALF_CELL));

        varRegistry.registerVariable<T_dataType>("PIPSource/vz", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts, SAMS::staggerType::HALF_CELL), SAMS::dimension("Y", ghosts, SAMS::staggerType::HALF_CELL), SAMS::dimension("Z", ghosts, SAMS::staggerType::HALF_CELL));
        
        varRegistry.registerVariable<T_dataType>("PIPSource/vz_n", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts, SAMS::staggerType::HALF_CELL), SAMS::dimension("Y", ghosts, SAMS::staggerType::HALF_CELL), SAMS::dimension("Z", ghosts, SAMS::staggerType::HALF_CELL));
        // Collisional part of the velocity sources, for the frictional heating (registered: the first
        // source half-step of a step reuses the sources of the previous step, so restarts need them)
        varRegistry.registerVariable<T_dataType>("PIPSource/vx_col", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts, SAMS::staggerType::HALF_CELL), SAMS::dimension("Y", ghosts, SAMS::staggerType::HALF_CELL), SAMS::dimension("Z", ghosts, SAMS::staggerType::HALF_CELL));
        varRegistry.registerVariable<T_dataType>("PIPSource/vy_col", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts, SAMS::staggerType::HALF_CELL), SAMS::dimension("Y", ghosts, SAMS::staggerType::HALF_CELL), SAMS::dimension("Z", ghosts, SAMS::staggerType::HALF_CELL));
        varRegistry.registerVariable<T_dataType>("PIPSource/vz_col", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts, SAMS::staggerType::HALF_CELL), SAMS::dimension("Y", ghosts, SAMS::staggerType::HALF_CELL), SAMS::dimension("Z", ghosts, SAMS::staggerType::HALF_CELL));
        varRegistry.registerVariable<T_dataType>("PIPSource/vx_n_col", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts, SAMS::staggerType::HALF_CELL), SAMS::dimension("Y", ghosts, SAMS::staggerType::HALF_CELL), SAMS::dimension("Z", ghosts, SAMS::staggerType::HALF_CELL));
        varRegistry.registerVariable<T_dataType>("PIPSource/vy_n_col", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts, SAMS::staggerType::HALF_CELL), SAMS::dimension("Y", ghosts, SAMS::staggerType::HALF_CELL), SAMS::dimension("Z", ghosts, SAMS::staggerType::HALF_CELL));
        varRegistry.registerVariable<T_dataType>("PIPSource/vz_n_col", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts, SAMS::staggerType::HALF_CELL), SAMS::dimension("Y", ghosts, SAMS::staggerType::HALF_CELL), SAMS::dimension("Z", ghosts, SAMS::staggerType::HALF_CELL));
        
        varRegistry.registerVariable<T_dataType>("PIPSource/gm_ion", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts), SAMS::dimension("Y", ghosts), SAMS::dimension("Z", ghosts));
        
        varRegistry.registerVariable<T_dataType>("PIPSource/gm_rec", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts), SAMS::dimension("Y", ghosts), SAMS::dimension("Z", ghosts));
        
        varRegistry.registerVariable<T_dataType>("PIPSource/ion_loss", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts), SAMS::dimension("Y", ghosts), SAMS::dimension("Z", ghosts));

        varRegistry.registerVariable<T_dataType>("PIPSource/ion_heating", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts), SAMS::dimension("Y", ghosts), SAMS::dimension("Z", ghosts));
        
        //////////////////////////////////////////////////////////////
        //if (plasma_source.

// n-level arrays: registered unconditionally (registration precedes defaultValues/controlVariables, so an
// ion_rec_nlevel set in a problem's controlVariables is not yet known here). Their "species" axis has no
// elements unless the problem sets it (axisRegistry.setDomainValues("species", N, ...) in setDomain), so
// they take no memory with ion_rec_nlevel off; they are fetched only with ion_rec_nlevel.
{

        varRegistry.registerVariable<LARE::T_dataType>("level_populations", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts), SAMS::dimension("Y", ghosts), SAMS::dimension("Z", ghosts), SAMS::dimension("species",0));

        
        varRegistry.registerVariable<LARE::T_dataType>("level_heat", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts), SAMS::dimension("Y", ghosts), SAMS::dimension("Z", ghosts), SAMS::dimension("species",0));
        varRegistry.registerVariable<LARE::T_dataType>("level_rates", pw::arrayTags::accelerated, SAMS::dimension("X", ghosts), SAMS::dimension("Y", ghosts), SAMS::dimension("Z", ghosts), SAMS::dimension("species",0), SAMS::dimension("species",0));

}
        //////////////////////////////////////////////////////////////
    }
/////////////////////////////////////////////////////////////////////////////////
    template<typename T_EOS>
    void PIP<T_EOS>::allocate(data_two_fluid_source &plasma_source,SAMS::harness &harness){
        //data_two_fluid_source plasma_source;
        //data_two_fluid_source neutral_source;
       
        auto &axRegistry = harness.axisRegistry;
        auto &varRegistry = harness.variableRegistry;
        
        using Range = pw::Range;
        varRegistry.fillPPArray("PIPSource/ac", plasma_source.ac);
        pw::assign(plasma_source.ac, 0.0);
        varRegistry.fillPPArray("PIPSource/mass", plasma_source.source_mass);
        pw::assign(plasma_source.source_mass, 0.0);
        varRegistry.fillPPArray("PIPSource/mass_n", plasma_source.source_mass_n);
        pw::assign(plasma_source.source_mass_n, 0.0);
        varRegistry.fillPPArray("PIPSource/energy", plasma_source.source_energy);
        pw::assign(plasma_source.source_energy, 0.0);
        varRegistry.fillPPArray("PIPSource/energy_n", plasma_source.source_energy_n);
        pw::assign(plasma_source.source_energy_n, 0.0);
        varRegistry.fillPPArray("PIPSource/energy_exch", plasma_source.source_energy_exch);
        pw::assign(plasma_source.source_energy_exch, 0.0);
        varRegistry.fillPPArray("PIPSource/energy_n_exch", plasma_source.source_energy_n_exch);
        pw::assign(plasma_source.source_energy_n_exch, 0.0);
        varRegistry.fillPPArray("PIPSource/vx", plasma_source.source_v_x);
        pw::assign(plasma_source.source_v_x, 0.0);
        varRegistry.fillPPArray("PIPSource/vx_n", plasma_source.source_v_x_n);
        pw::assign(plasma_source.source_v_x_n, 0.0);
        varRegistry.fillPPArray("PIPSource/vy", plasma_source.source_v_y);
        pw::assign(plasma_source.source_v_y, 0.0);
        varRegistry.fillPPArray("PIPSource/vy_n", plasma_source.source_v_y_n);
        pw::assign(plasma_source.source_v_y_n, 0.0);
        varRegistry.fillPPArray("PIPSource/vz", plasma_source.source_v_z);
        pw::assign(plasma_source.source_v_z, 0.0);
        varRegistry.fillPPArray("PIPSource/vz_n", plasma_source.source_v_z_n);
        pw::assign(plasma_source.source_v_z_n, 0.0);
        varRegistry.fillPPArray("PIPSource/vx_col", plasma_source.source_v_x_col);
        pw::assign(plasma_source.source_v_x_col, 0.0);
        varRegistry.fillPPArray("PIPSource/vy_col", plasma_source.source_v_y_col);
        pw::assign(plasma_source.source_v_y_col, 0.0);
        varRegistry.fillPPArray("PIPSource/vz_col", plasma_source.source_v_z_col);
        pw::assign(plasma_source.source_v_z_col, 0.0);
        varRegistry.fillPPArray("PIPSource/vx_n_col", plasma_source.source_v_x_n_col);
        pw::assign(plasma_source.source_v_x_n_col, 0.0);
        varRegistry.fillPPArray("PIPSource/vy_n_col", plasma_source.source_v_y_n_col);
        pw::assign(plasma_source.source_v_y_n_col, 0.0);
        varRegistry.fillPPArray("PIPSource/vz_n_col", plasma_source.source_v_z_n_col);
        pw::assign(plasma_source.source_v_z_n_col, 0.0);
        
        varRegistry.fillPPArray("PIPSource/gm_ion", plasma_source.gm_ion);
        pw::assign(plasma_source.gm_ion, 0.0);
        varRegistry.fillPPArray("PIPSource/gm_rec", plasma_source.gm_rec);
        pw::assign(plasma_source.gm_rec, 0.0);
        varRegistry.fillPPArray("PIPSource/ion_loss", plasma_source.ion_loss);
        pw::assign(plasma_source.ion_loss, 0.0);
        varRegistry.fillPPArray("PIPSource/ion_heating", plasma_source.ion_heating);
        pw::assign(plasma_source.ion_heating, 0.0);
        
        if (plasma_source.ion_rec_nlevel) {
            varRegistry.fillPPArray("level_populations", plasma_source.level_populations);
            pw::assign(plasma_source.level_populations, 0.0);
            varRegistry.fillPPArray("level_rates", plasma_source.level_rates);
            pw::assign(plasma_source.level_rates, 0.0);
            varRegistry.fillPPArray("level_heat", plasma_source.level_heat);
            pw::assign(plasma_source.level_heat, 0.0);
        }
        
    }
    
    
/////////////////////////////////////////////////////////////////////////////////

////////////////////////////////////////////////////////////////////////////////////////
     template<typename T_EOS>
    void PIP<T_EOS>::get_two_fluid_source(LARE::LARE3DST<T_EOS>::simulationData &data,LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source){

        //two_fluid_properties two_fluid_flags; //Move to source structure
        
        //if (two_fluid_flags.ion_rec_nlevel){        
        ////    ion_rec_rates_nlevel(data,dataNeutral);
        //}
        
        pw::assign(plasma_source.source_mass, 0.0);
        pw::assign(plasma_source.source_mass_n, 0.0);
        pw::assign(plasma_source.source_energy, 0.0);
        pw::assign(plasma_source.source_energy_n, 0.0);
        pw::assign(plasma_source.source_energy_exch, 0.0);
        pw::assign(plasma_source.source_energy_n_exch, 0.0);
        pw::assign(plasma_source.source_v_x, 0.0);
        pw::assign(plasma_source.source_v_x_n, 0.0);
        pw::assign(plasma_source.source_v_y, 0.0);
        pw::assign(plasma_source.source_v_y_n, 0.0);
        pw::assign(plasma_source.source_v_z, 0.0);
        pw::assign(plasma_source.source_v_z_n, 0.0);
        
        //Calculate the source terms for the two-fluid interactions
        get_collisional_source_terms(data,dataNeutral,plasma_source);
        // Keep the collisional velocity sources: the frictional heating is the kinetic energy lost in this
        // exchange only (the ionisation/recombination terms added below carry their own heating)
        pw::assign(plasma_source.source_v_x_col, plasma_source.source_v_x);
        pw::assign(plasma_source.source_v_y_col, plasma_source.source_v_y);
        pw::assign(plasma_source.source_v_z_col, plasma_source.source_v_z);
        pw::assign(plasma_source.source_v_x_n_col, plasma_source.source_v_x_n);
        pw::assign(plasma_source.source_v_y_n_col, plasma_source.source_v_y_n);
        pw::assign(plasma_source.source_v_z_n_col, plasma_source.source_v_z_n);
        
        //Calculate the source terms for Ionisation/recombination
        if (plasma_source.ion_rec_empirical) {
            ion_rec_rates_empirical(data,dataNeutral, plasma_source);
            get_ion_rec_source_terms(data,dataNeutral,plasma_source);
        };
        if (plasma_source.ion_rec_nlevel) {
            ion_rec_rates_nlevel(data,dataNeutral, plasma_source);
            // in a source application (not when the sources are only evaluated, e.g. for the time step):
            // advance the level populations over the step and set Gamma_ion to the matching mass exchange
            if (plasma_source.nlevel_advance_dt > 0.0)
                advance_level_populations(data, dataNeutral, plasma_source, plasma_source.nlevel_advance_dt);
            get_ion_rec_source_terms(data,dataNeutral,plasma_source);
        };

    };
////////////////////////////////////////////////////////////////////////////////////////
     template<typename T_EOS>
    void PIP<T_EOS>::apply_two_fluid_source(LARE::LARE3DST<T_EOS>::simulationData &data,LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source){

        //two_fluid_properties two_fluid_flags; //Move to source structure
        
        //Get the ionisation rates
        //if (two_fluid_flags.ion_rec_empirical){        
        //    ion_rec_rates_empirical(data,dataNeutral);
        //}
        //if (two_fluid_flags.ion_rec_nlevel){        
        ////    ion_rec_rates_nlevel(data,dataNeutral);
        //}
        
        //Calculate the source terms for the two-fluid interactions
        //get_collisional_source_terms(data,dataNeutral,plasma_source);
        
        //Calculate the source terms for Ionisation/recombination
        //if (two_fluid_flags.ion_rec_empirical) get_ion_rec_source_terms(data,dataNeutral,plasma_source);
        
        if (plasma_source.collisions){
            using Range = portableWrapper::Range;
            const bool ir_on = plasma_source.ion_rec_empirical || plasma_source.ion_rec_nlevel;
            const SAMS::T_dataType sdt = plasma_source.substep_dt;
            // Energy-conserving frictional heating (see source_v_x_col in twofluid.h), part 1: vertex masses m_v = 1/8 sum rho cv
            // BEFORE this half-step, and (with ionisation/recombination) the plasma share of the IR heating,
            // Gamma_ion rho_n / (Gamma_ion rho_n + Gamma_rec rho_p) at the vertex
            portableWrapper::portableArrayManager fhManager;
            LARE::volumeArray m0p, m0n, fp_ir;
            {
                fhManager.allocate(m0p, Range(0, data.nx), Range(0, data.ny), Range(0, data.nz));
                fhManager.allocate(m0n, Range(0, data.nx), Range(0, data.ny), Range(0, data.nz));
                fhManager.allocate(fp_ir, Range(0, data.nx), Range(0, data.ny), Range(0, data.nz));
                portableWrapper::applyKernel(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
                    SAMS::T_dataType mp = 0.0, mn = 0.0, fion = 0.0, frec = 0.0;
                    for (int a = 0; a <= 1; ++a) for (int b = 0; b <= 1; ++b) for (int c = 0; c <= 1; ++c) {
                        mp += data.rho(ix + a, iy + b, iz + c) * data.cv(ix + a, iy + b, iz + c);
                        mn += dataNeutral.rho(ix + a, iy + b, iz + c) * data.cv(ix + a, iy + b, iz + c);   // same grid
                        if (ir_on) {
                            fion += plasma_source.gm_ion(ix + a, iy + b, iz + c) * dataNeutral.rho(ix + a, iy + b, iz + c);
                            frec += plasma_source.gm_rec(ix + a, iy + b, iz + c) * data.rho(ix + a, iy + b, iz + c);
                        }
                    }
                    m0p(ix,iy,iz) = 0.125*mp; m0n(ix,iy,iz) = 0.125*mn;
                    fp_ir(ix,iy,iz) = (fion + frec) > 0.0 ? fion/(fion + frec) : 0.5;
                }, Range(0,data.nx), Range(0,data.ny), Range(0,data.nz));
                portableWrapper::fence();
            }
            // Cell-centred quantities (densities, specific energies): interior cells 1..n
            portableWrapper::applyKernel(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
                //Mass exchange terms
                data.rho(ix,iy,iz)+=plasma_source.substep_dt*plasma_source.source_mass(ix,iy,iz);
                dataNeutral.rho(ix,iy,iz)+=plasma_source.substep_dt*plasma_source.source_mass_n(ix,iy,iz);
                //Energy source terms
                data.energy_ion(ix,iy,iz)+=plasma_source.substep_dt*plasma_source.source_energy(ix,iy,iz);
                dataNeutral.energy(ix,iy,iz)+=plasma_source.substep_dt*plasma_source.source_energy_n(ix,iy,iz);
            }, Range(1,data.nx), Range(1,data.ny), Range(1,data.nz));
            {
                // Part 2: with ionisation/recombination the densities changed: refresh their ghost cells (as is done
                // after the source step anyway) so that the new vertex masses are exactly those the next step sees
                if (ir_on && harness_ptr) {
                    portableWrapper::fence();
                    harness_ptr->variableRegistry.applyBoundaryConditions("rho");
                    harness_ptr->variableRegistry.applyBoundaryConditions("LARENF/rho");
                    portableWrapper::fence();
                }
                // Part 3: the kinetic energy each vertex loses in this half-step, from its old and new masses and
                // velocities, goes back as heat, 1/8 to each of the 8 cells around it: the collisional part half to
                // each fluid, the ionisation/recombination part by fp_ir (the model's 1/2 Gamma_ion rho_n |v_D|^2 to the
                // plasma and 1/2 Gamma_rec rho_p |v_D|^2 to the neutrals). On a domain boundary the ghost cells' share
                // matches the half weight of the boundary vertices.
                LARE::volumeArray fheat_p, fheat_n;
                fhManager.allocate(fheat_p, Range(-1, data.nx + 2), Range(-1, data.ny + 2), Range(-1, data.nz + 2));
                fhManager.allocate(fheat_n, Range(-1, data.nx + 2), Range(-1, data.ny + 2), Range(-1, data.nz + 2));
                portableWrapper::assign(fheat_p, 0.0);
                portableWrapper::assign(fheat_n, 0.0);
                portableWrapper::applyKernel(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
                    const SAMS::T_dataType mp0 = m0p(ix,iy,iz), mn0 = m0n(ix,iy,iz);
                    SAMS::T_dataType mp1 = mp0, mn1 = mn0;
                    if (ir_on) {
                        mp1 = 0.0; mn1 = 0.0;
                        for (int a = 0; a <= 1; ++a) for (int b = 0; b <= 1; ++b) for (int c = 0; c <= 1; ++c) {
                            mp1 += data.rho(ix + a, iy + b, iz + c) * data.cv(ix + a, iy + b, iz + c);
                            mn1 += dataNeutral.rho(ix + a, iy + b, iz + c) * data.cv(ix + a, iy + b, iz + c);
                        }
                        mp1 *= 0.125; mn1 *= 0.125;
                    }
                    const SAMS::T_dataType vx = data.vx(ix,iy,iz), vy = data.vy(ix,iy,iz), vz = data.vz(ix,iy,iz);
                    const SAMS::T_dataType nx_ = dataNeutral.vx(ix,iy,iz), ny_ = dataNeutral.vy(ix,iy,iz), nz_ = dataNeutral.vz(ix,iy,iz);
                    const SAMS::T_dataType v2p0 = vx*vx + vy*vy + vz*vz, v2n0 = nx_*nx_ + ny_*ny_ + nz_*nz_;
                    // Collisional part: velocity change from the collisional exchange only (source_v_*_col), old masses
                    const SAMS::T_dataType cx = vx + sdt*plasma_source.source_v_x_col(ix,iy,iz), cy = vy + sdt*plasma_source.source_v_y_col(ix,iy,iz),
                                           cz = vz + sdt*plasma_source.source_v_z_col(ix,iy,iz);
                    const SAMS::T_dataType cnx = nx_ + sdt*plasma_source.source_v_x_n_col(ix,iy,iz), cny = ny_ + sdt*plasma_source.source_v_y_n_col(ix,iy,iz),
                                           cnz = nz_ + sdt*plasma_source.source_v_z_n_col(ix,iy,iz);
                    const SAMS::T_dataType dke_col = 0.5*mp0*((cx*cx + cy*cy + cz*cz) - v2p0) + 0.5*mn0*((cnx*cnx + cny*cny + cnz*cnz) - v2n0);
                    // Whole half-step: all velocity sources and the change of mass
                    const SAMS::T_dataType px = vx + sdt*plasma_source.source_v_x(ix,iy,iz), py = vy + sdt*plasma_source.source_v_y(ix,iy,iz),
                                           pz = vz + sdt*plasma_source.source_v_z(ix,iy,iz);
                    const SAMS::T_dataType qx = nx_ + sdt*plasma_source.source_v_x_n(ix,iy,iz), qy = ny_ + sdt*plasma_source.source_v_y_n(ix,iy,iz),
                                           qz = nz_ + sdt*plasma_source.source_v_z_n(ix,iy,iz);
                    const SAMS::T_dataType dke_all = 0.5*mp1*(px*px + py*py + pz*pz) + 0.5*mn1*(qx*qx + qy*qy + qz*qz)
                                                   - 0.5*mp0*v2p0 - 0.5*mn0*v2n0;
                    const SAMS::T_dataType q_col = -dke_col, q_ir = ir_on ? -(dke_all - dke_col) : 0.0;   // collisions only: no IR part
                    const SAMS::T_dataType f = fp_ir(ix,iy,iz);
                    const SAMS::T_dataType qp = 0.125*(0.5*q_col + f*q_ir), qn = 0.125*(0.5*q_col + (1.0 - f)*q_ir);
                    for (int a = 0; a <= 1; ++a) for (int b = 0; b <= 1; ++b) for (int c = 0; c <= 1; ++c) {
                        portableWrapper::atomic::accelerated::Add(fheat_p(ix + a, iy + b, iz + c), qp);
                        portableWrapper::atomic::accelerated::Add(fheat_n(ix + a, iy + b, iz + c), qn);
                    }
                }, Range(0,data.nx), Range(0,data.ny), Range(0,data.nz));
                portableWrapper::fence();
                portableWrapper::applyKernel(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
                    data.energy_ion(ix,iy,iz)    += fheat_p(ix,iy,iz)/data.cv(ix,iy,iz)/data.rho(ix,iy,iz);
                    dataNeutral.energy(ix,iy,iz) += fheat_n(ix,iy,iz)/data.cv(ix,iy,iz)/dataNeutral.rho(ix,iy,iz);
                }, Range(1,data.nx), Range(1,data.ny), Range(1,data.nz));
                portableWrapper::fence();
            }
            // Vertex-centred velocities: vertices 0..n (LARE's own update range)
            portableWrapper::applyKernel(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
                data.vx(ix,iy,iz)       +=plasma_source.substep_dt*plasma_source.source_v_x(ix,iy,iz);
                dataNeutral.vx(ix,iy,iz)+=plasma_source.substep_dt*plasma_source.source_v_x_n(ix,iy,iz);
                data.vy(ix,iy,iz)       +=plasma_source.substep_dt*plasma_source.source_v_y(ix,iy,iz);
                dataNeutral.vy(ix,iy,iz)+=plasma_source.substep_dt*plasma_source.source_v_y_n(ix,iy,iz);
                data.vz(ix,iy,iz)       +=plasma_source.substep_dt*plasma_source.source_v_z(ix,iy,iz);
                dataNeutral.vz(ix,iy,iz)+=plasma_source.substep_dt*plasma_source.source_v_z_n(ix,iy,iz);
            }, Range(0,data.nx), Range(0,data.ny), Range(0,data.nz));
            portableWrapper::fence();
            // Ghost cells follow the interior (also between explicit sub-steps, whose sources use them)
            refreshSourceGhosts();
        }
        
    };

//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        //Get the collisional coupling coefficient
     template<typename T_EOS>
        void PIP<T_EOS>::get_ac(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source){

            // alpha_c = alpha0*sqrt((T_p+T_n)/(2*T_norm)) (Snow & Hillier 2021, eq. 11), so alpha_c(t=0) = alpha0
            const SAMS::T_dataType inv_T_norm = 1.0/plasma_source.T_norm;

            using Range = portableWrapper::Range;
            portableWrapper::applyKernel(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
                //Get Temperatures
                SAMS::T_dataType  temperature_ion = data.gas_gamma*data.energy_ion(ix,iy,iz)*(data.gas_gamma-1.0)*0.5;
                SAMS::T_dataType  temperature_neutral = dataNeutral.gas_gamma*dataNeutral.energy(ix,iy,iz)*(dataNeutral.gas_gamma-1.0);
                plasma_source.ac(ix,iy,iz)=plasma_source.alpha0*std::sqrt(0.5*(temperature_neutral+temperature_ion)*inv_T_norm);
            	}, Range(-1,data.nx+1), Range(-1,data.ny+1), Range(-1,data.nz+1));
        };
        
////////////////////////////////////////////////////////////////////////////////////////
        //Formulation from Snow+2021 paper
        //Empirical estimates for the rates
        //Controlled using the data.ion_rec_empirical in control.cpp
     template<typename T_EOS>
        void PIP<T_EOS>::ion_rec_rates_empirical(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source){

            //Much of this should go elsewhere
            SAMS::T_dataType T0=plasma_source.T0; //Reference temperature
            SAMS::T_dataType n0=plasma_source.n0;//data.ne_reference; //Reference electron number density
            SAMS::T_dataType t_ir=plasma_source.t_ir; //Reference recombination timescale (relative to collisional timescale)
            SAMS::T_dataType  Te_0=T0/1.1604e4; //Calculate electron temperature in eV
            SAMS::T_dataType  rec_fac=2.6e-19*(n0*1.0e6)/std::sqrt(Te_0);  //reference recombination rate (n0 converted to m^-3)

            // Normalisation, computed once in setNormalisation(): equilibrium ion fraction at T0 (xi_p0 in
            // the paper) and the simulation temperature that corresponds to T0 (T_f in the paper)
            const SAMS::T_dataType  f_p=plasma_source.xi_p0;
            const SAMS::T_dataType  tfac=plasma_source.T_norm;
            const SAMS::T_dataType  phi_hat=plasma_source.phi_hat; // 13.6 eV in simulation units


            using Range = portableWrapper::Range;
            portableWrapper::applyKernel(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
                //Get Temperatures
                //SAMS::T_dataType  temperature_electron = 2.0*data.gas_gamma*data.energy_electron(ix,iy,iz)*(data.gas_gamma-1.0);
                SAMS::T_dataType  temperature_electron = 0.5*data.gas_gamma*data.energy_ion(ix,iy,iz)*(data.gas_gamma-1.0);
                SAMS::T_dataType  numberDensity_electron=data.rho(ix,iy,iz); 

                //Get ionisation and recomination rates
            	plasma_source.gm_rec(ix,iy,iz)=numberDensity_electron/std::sqrt(temperature_electron)*t_ir/f_p*std::sqrt(tfac);
            	plasma_source.gm_ion(ix,iy,iz)=2.91e-14*(n0*1.0e6)*numberDensity_electron*std::exp(-13.6/Te_0/temperature_electron*tfac)*std::pow(13.6/Te_0/temperature_electron*tfac,0.39);
            	plasma_source.gm_ion(ix,iy,iz)=plasma_source.gm_ion(ix,iy,iz)/(0.232+13.6/Te_0/temperature_electron*tfac)/rec_fac/f_p *t_ir;    
                // Ionisation potential loss phi_I = Gamma_ion rho_n phi_hat (eq. 17), energy density rate
                plasma_source.ion_loss(ix,iy,iz)=-plasma_source.gm_ion(ix,iy,iz)*dataNeutral.rho(ix,iy,iz)*phi_hat;
            	//printf("%f %f %f %f %f \n",f_p,data.energy_ion(ix,iy,iz)*(data.gas_gamma-1.0)*data.rho(ix,iy,iz), temperature_electron,plasma_source.gm_rec(ix,iy,iz),plasma_source.gm_ion(ix,iy,iz));    
            }, Range(-1,data.nx+1), Range(-1,data.ny+1), Range(-1,data.nz+1));
        };
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        template<typename T_EOS>
        void PIP<T_EOS>::set_bc_heating(LARE::LARE3DST<T_EOS>::simulationData &data,data_two_fluid_source &plasma_source){
            using Range = portableWrapper::Range;
            portableWrapper::applyKernel(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
                plasma_source.ion_heating(ix,iy,iz)=-plasma_source.ion_loss(ix,iy,iz);
            }, Range(-1,data.nx+1), Range(-1,data.ny+1), Range(-1,data.nz+1));        

            if (plasma_source.ionisation_potential && plasma_source.ion_rec_empirical) {
                // In the uniform equilibrium state Gamma_ion = t_ir*xi_p0/xi_n0 and rho_n = xi_n0*rho_ref,
                // so A_heat = t_ir*xi_p0*rho_ref*phi_hat
                auto minOp = LAMBDA(SAMS::T_dataType &a, const SAMS::T_dataType &b) { a = portableWrapper::min(a, b); };
                auto maxOp = LAMBDA(SAMS::T_dataType &a, const SAMS::T_dataType &b) { a = portableWrapper::max(a, b); };
                auto heat = LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) { return plasma_source.ion_heating(ix,iy,iz); };
                const SAMS::T_dataType hmin = portableWrapper::applyReduction(heat, minOp,  data.largest_number,
                                                  Range(1,data.nx), Range(1,data.ny), Range(1,data.nz));
                const SAMS::T_dataType hmax = portableWrapper::applyReduction(heat, maxOp, -data.largest_number,
                                                  Range(1,data.nx), Range(1,data.ny), Range(1,data.nz));
                printf("Ionisation potential on: A_heat in [%.6e, %.6e], expected %.6e for the uniform equilibrium state\n",
                       static_cast<double>(hmin), static_cast<double>(hmax),
                       static_cast<double>(plasma_source.t_ir*plasma_source.xi_p0*plasma_source.rho_ref*plasma_source.phi_hat));
                std::fflush(stdout);
            }
        }
        
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        template<typename T_EOS>
        void PIP<T_EOS>::set_reference_recombination(LARE::LARE3DST<T_EOS>::simulationData &data,data_two_fluid_source &plasma_source){  
            if (plasma_source.ion_rec_empirical){
                //Note that this isn't actually used at the moment.
                LARE::T_dataType Te_0=plasma_source.T0/1.1604e4; //Calculate electron temperature in eV
                plasma_source.ref_rec=2.6e-19*(plasma_source.n0*1.0e6)/std::sqrt(Te_0);  //reference recombination rate (n0 converted to m^-3)
            };
            if (plasma_source.ion_rec_nlevel) {
                // Time unit of the n-level model, by the convention of the empirical model: the total
                // recombination frequency per ion at the reference state (T0, n_e0 = n0) is t_ir in
                // simulation units. ref_rec = Gamma_rec,ref [s^-1]; t_unit = t_ir/ref_rec [s] is the
                // simulation time unit, and a rate R [s^-1] is R*t_unit in simulation units.
                double R[nlevel::N_STATES][nlevel::N_STATES];
                const double ne0 = plasma_source.n0*1.0e6;   // n0: reference electron number density in cm^-3
                nlevel::rate_matrix(plasma_source, plasma_source.T0, ne0, plasma_source.nlevel_radiation, R);
                plasma_source.ref_rec = 0.0;
                for (int l = 1; l <= nlevel::N_BOUND; ++l) plasma_source.ref_rec += R[nlevel::ION][l];
                plasma_source.t_unit = plasma_source.t_ir/plasma_source.ref_rec;
                printf("n-level model: reference state T0 = %g K, n_e0 = %g m^-3 (n0), radiation %s\n",
                       static_cast<double>(plasma_source.T0), ne0, plasma_source.nlevel_radiation ? "on" : "off");
                printf("  Gamma_rec,ref = %e s^-1, time unit t_ir/Gamma_rec,ref = %e s\n",
                       static_cast<double>(plasma_source.ref_rec), static_cast<double>(plasma_source.t_unit));
            };
        }

//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//multi-level hydrogen rates (see nlevel_rates.h for the rates and their sources)
    template<typename T_EOS>
        void PIP<T_EOS>::ion_rec_rates_nlevel(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source){
            // Conversions, as in ion_rec_rates_empirical: T[K] = T0 T_sim/T_norm with the plasma (ion)
            // temperature T_sim = gamma (gamma-1) energy_ion/2. n0 [cm^-3] is the electron number density of
            // the reference state, whose plasma density is xi_p0 rho_ref, so n_e [m^-3] = n0 1e6 rho_p/(xi_p0 rho_ref)
            const double T0 = plasma_source.T0, T_norm = plasma_source.T_norm;
            const double n0_m3 = plasma_source.n0*1.0e6/(plasma_source.xi_p0*plasma_source.rho_ref);
            const double t_unit = plasma_source.t_unit;
            const bool radiation = plasma_source.nlevel_radiation;
            const bool energy = plasma_source.ionisation_potential;
            const bool photo = radiation;   // photoionisation heating with the radiative rates
            const double ev_to_sim = plasma_source.phi_hat/13.6;   // eV per hydrogen mass -> simulation units
            using Range = portableWrapper::Range;
            portableWrapper::applyKernel(LAMBDA(LARE::T_indexType ix, LARE::T_indexType iy, LARE::T_indexType iz) {
                const double T_sim = 0.5*data.gas_gamma*data.energy_ion(ix,iy,iz)*(data.gas_gamma-1.0);
                const double T_K = T0*T_sim/T_norm;
                const double n_e = data.rho(ix,iy,iz)*n0_m3;
                double R[nlevel::N_STATES][nlevel::N_STATES], Rc[nlevel::N_STATES][nlevel::N_STATES], rr[nlevel::N_STATES];
                nlevel::rate_matrix(plasma_source, T_K, n_e, radiation, R, Rc, rr);
                // thermal energy gain rate per unit N_i [simulation units]: q_i = sum_j Rc_ij (I_j - I_i) + photo terms
                if (energy) {
                    const double logT = std::log10(T_K);
                    for (int i = 1; i <= nlevel::ION; ++i) {
                        double q = 0.0;
                        for (int j = 1; j <= nlevel::ION; ++j)
                            if (j != i) q += Rc[i][j]*(nlevel::E_ION_EV[j] - nlevel::E_ION_EV[i]);
                        if (photo && i <= nlevel::N_BOUND)
                            q += plasma_source.radiative_ionisation_rates(i - plasma_source.level_offset)*plasma_source.photoionisation_excess[i];
                        if (photo && i == nlevel::ION)
                            for (int l = 1; l <= nlevel::N_BOUND; ++l)
                                q -= rr[l]*nlevel::pow10_safe(nlevel::log10_table(plasma_source.grid_logT, logT,
                                        [&](auto it) { return plasma_source.recombination_energy(it, l - plasma_source.level_offset); }));
                        plasma_source.level_heat(ix,iy,iz,i) = q*t_unit*ev_to_sim;
                    }
                }
                // rates per particle in simulation units, kept for the population update
                for (int i = 1; i <= nlevel::ION; ++i)
                    for (int j = 1; j <= nlevel::ION; ++j)
                        plasma_source.level_rates(ix,iy,iz,i,j) = R[i][j]*t_unit;

                // Fractions of the neutrals in each bound level. Until the populations are initialised and
                // evolved (later steps), use the statistical equilibrium of the rate matrix in this cell.
                double f[nlevel::N_STATES], nb = 0.0;
                for (int l = 1; l <= nlevel::N_BOUND; ++l) nb += plasma_source.level_populations(ix,iy,iz,l);
                if (nb > 0.0) {
                    for (int l = 1; l <= nlevel::N_BOUND; ++l) f[l] = plasma_source.level_populations(ix,iy,iz,l)/nb;
                } else {
                    nlevel::steady_state(R, f);
                    nb = 0.0;
                    for (int l = 1; l <= nlevel::N_BOUND; ++l) nb += f[l];
                    for (int l = 1; l <= nlevel::N_BOUND; ++l) f[l] = nb > 0.0 ? f[l]/nb : (l == 1 ? 1.0 : 0.0);
                }
                // Gamma_rec: recombinations per ion; Gamma_ion: ionisations per neutral
                double grec = 0.0, gion = 0.0;
                for (int l = 1; l <= nlevel::N_BOUND; ++l) {
                    grec += R[nlevel::ION][l];
                    gion += f[l]*R[l][nlevel::ION];
                }
                plasma_source.gm_rec(ix,iy,iz) = grec*t_unit;
                plasma_source.gm_ion(ix,iy,iz) = gion*t_unit;
                plasma_source.level_populations(ix,iy,iz,nlevel::ION) =
                    data.rho(ix,iy,iz)/(data.rho(ix,iy,iz) + dataNeutral.rho(ix,iy,iz));
                // energy exchange (energy density rate, simulation units): sum_i q_i N_i with the current populations
                // (a source application that advances the populations replaces it with the average over the step)
                double gain = 0.0;
                if (energy) {
                    const double rn = dataNeutral.rho(ix,iy,iz);
                    for (int l = 1; l <= nlevel::N_BOUND; ++l) gain += plasma_source.level_heat(ix,iy,iz,l)*rn*f[l];
                    gain += plasma_source.level_heat(ix,iy,iz,nlevel::ION)*data.rho(ix,iy,iz);
                }
                plasma_source.ion_loss(ix,iy,iz) = gain;
            }, Range(-1,data.nx+1), Range(-1,data.ny+1), Range(-1,data.nz+1));
            portableWrapper::fence();
            /*
fprintf(stdout, "  radiative_excitation     (%d->%d) : %e\n",
            static_cast<int>(lower_level), static_cast<int>(upper_level),
            get_radiative_excitation(plasma_source, lower_level, upper_level));
    fprintf(stdout, "  radiative_de_excitation  (%d->%d) : %e\n",
            static_cast<int>(upper_level), static_cast<int>(lower_level),
            get_radiative_de_excitation(plasma_source, lower_level, upper_level));
    fprintf(stdout, "  collisional_ionisation   (level=%d) : %e\n",
            static_cast<int>(lower_level),
            interpolate_collisional_ionisation(plasma_source, T_test, lower_level));
    fprintf(stdout, "  collisional_ionisation   (level=%d) : %e\n",
            static_cast<int>(upper_level),
            interpolate_collisional_ionisation(plasma_source, T_test, upper_level));
    fprintf(stdout, "  radiative_recombination  (level=%d) : %e\n",
            static_cast<int>(lower_level),
            interpolate_radiative_recombination(plasma_source, T_test, lower_level));
    fprintf(stdout, "  radiative_recombination  (level=%d) : %e\n",
            static_cast<int>(upper_level),
            interpolate_radiative_recombination(plasma_source, T_test, upper_level));
    fprintf(stdout, "  radiative_ionisation     (level=%d) : %e\n",
            static_cast<int>(lower_level),
            get_radiative_ionisation(plasma_source, lower_level));
    fprintf(stdout, "  radiative_ionisation     (level=%d) : %e\n",
            static_cast<int>(upper_level),
            get_radiative_ionisation(plasma_source, upper_level));
            	printf("%f %f %f %f %f \n",f_p,data.energy_electron(ix,iy,iz)*(data.gas_gamma-1.0)*data.rho(ix,iy,iz), temperature_electron,plasma_source.gm_rec(ix,iy,iz),plasma_source.gm_ion(ix,iy,iz));    
            
            */
        };
////////////////////////////////////////////////////////////////////////////////////////
//Get the source terms for the IR rates
    template<typename T_EOS>
 void PIP<T_EOS>::get_collisional_source_terms(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source){	

    {
        //This part of the loop interpolates the ac and rho to the vertex for the momentum source terms
        using Range = portableWrapper::Range;
        portableWrapper::applyKernel(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
            //Get ac and rho at the location of v (vertex)
            SAMS::T_dataType  ac_vertex=(plasma_source.ac(ix  , iy  , iz  ) + 
                                            plasma_source.ac(ix+1, iy  , iz  ) + 
                                            plasma_source.ac(ix  , iy+1, iz  ) + 
                                            plasma_source.ac(ix+1, iy+1, iz  ) + 
                                            plasma_source.ac(ix  , iy  , iz+1) + 
                                            plasma_source.ac(ix+1, iy  , iz+1) + 
                                            plasma_source.ac(ix  , iy+1, iz+1) + 
                                            plasma_source.ac(ix+1, iy+1, iz+1))* 
                                            0.125;
            SAMS::T_dataType  rho_plasma_vertex=  (data.rho(ix  , iy  , iz  ) + 
                                            data.rho(ix+1, iy  , iz  ) + 
                                            data.rho(ix  , iy+1, iz  ) + 
                                            data.rho(ix+1, iy+1, iz  ) + 
                                            data.rho(ix  , iy  , iz+1) + 
                                            data.rho(ix+1, iy  , iz+1) + 
                                            data.rho(ix  , iy+1, iz+1) + 
                                            data.rho(ix+1, iy+1, iz+1))* 
                                            0.125;
            SAMS::T_dataType  rho_neutral_vertex=  (dataNeutral.rho(ix  , iy  , iz  ) + 
                                             dataNeutral.rho(ix+1, iy  , iz  ) + 
                                             dataNeutral.rho(ix  , iy+1, iz  ) + 
                                             dataNeutral.rho(ix+1, iy+1, iz  ) + 
                                             dataNeutral.rho(ix  , iy  , iz+1) + 
                                             dataNeutral.rho(ix+1, iy  , iz+1) + 
                                             dataNeutral.rho(ix  , iy+1, iz+1) + 
                                             dataNeutral.rho(ix+1, iy+1, iz+1))* 
                                             0.125;
            
                    
            //Apply the velocity exchange terms
            plasma_source.source_v_x(ix,iy,iz)=ac_vertex*rho_neutral_vertex*(dataNeutral.vx(ix,iy,iz)-data.vx(ix,iy,iz));
            plasma_source.source_v_x_n(ix,iy,iz)=-ac_vertex*rho_plasma_vertex*(dataNeutral.vx(ix,iy,iz)-data.vx(ix,iy,iz));

            plasma_source.source_v_y(ix,iy,iz)=ac_vertex*rho_neutral_vertex*(dataNeutral.vy(ix,iy,iz)-data.vy(ix,iy,iz));
            plasma_source.source_v_y_n(ix,iy,iz)=-ac_vertex*rho_plasma_vertex*(dataNeutral.vy(ix,iy,iz)-data.vy(ix,iy,iz));
            
            plasma_source.source_v_z(ix,iy,iz)=ac_vertex*rho_neutral_vertex*(dataNeutral.vz(ix,iy,iz)-data.vz(ix,iy,iz));
            plasma_source.source_v_z_n(ix,iy,iz)=-ac_vertex*rho_plasma_vertex*(dataNeutral.vz(ix,iy,iz)-data.vz(ix,iy,iz));
        }, Range(-1,data.nx), Range(-1,data.ny), Range(-1,data.nz));
    }
        
        using Range = portableWrapper::Range;
    portableWrapper::applyKernel(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
    
        //Get Temperatures
        SAMS::T_dataType  temperature_ion = data.gas_gamma*data.energy_ion(ix,iy,iz)*(data.gas_gamma-1.0)/2.0;
        //SAMS::T_dataType  temperature_electron = data.gas_gamma*data.energy_electron(ix,iy,iz)*(data.gas_gamma-1.0);
        SAMS::T_dataType  temperature_neutral = dataNeutral.gas_gamma*dataNeutral.energy(ix,iy,iz)*(dataNeutral.gas_gamma-1.0);
        // Energy source terms. Thermal exchange per unit mass: k (T_n - T_p) / m times the heat capacity per
       // particle 1 / (gamma_ex - 1) (= 3/2 for gamma = 5/3). Each fluid's code temperature is T_s = gamma_s k T / m
       // (T_p = gamma_p P / (2 rho), T_n = gamma_n P / rho, as PIP's te = gm pr mu_p / de), so k T / m = T_s / gamma_s
       // with the fluid's own gamma. The heat capacity must be the same for both fluids (the energy one gains is
       // what the other loses); it is taken from the plasma gamma. For gamma_p = gamma_n = gamma this is
       // (T_n - T_p) / (gamma (gamma - 1)), PIP's 3 / (2 gamma) (nte - te) (PIP_rot.f90) at gamma = 5/3.
       const SAMS::T_dataType gamma_ex = data.gas_gamma;
       const SAMS::T_dataType thermal_exchange = (temperature_neutral/dataNeutral.gas_gamma - temperature_ion/data.gas_gamma)
                                               / (gamma_ex - 1.0);
       // Thermal exchange only: the frictional heating is the exact kinetic energy each vertex loses in the
       // momentum exchange, returned in apply_two_fluid_source
       plasma_source.source_energy(ix,iy,iz)=plasma_source.ac(ix,iy,iz)*dataNeutral.rho(ix,iy,iz)*thermal_exchange;
       plasma_source.source_energy_n(ix,iy,iz)=plasma_source.ac(ix,iy,iz)*data.rho(ix,iy,iz)*(-thermal_exchange);
                                   
        //printf("%i,%i,%i \n",ix,iy,iz);
    }, Range(0,data.nx), Range(0,data.ny), Range(0,data.nz));

//printf("FINISHED LOOP \n");
  }

//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////
//Get the source terms for the IR rates
    template<typename T_EOS>
 void PIP<T_EOS>::get_ion_rec_source_terms(LARE::LARE3DST<T_EOS>::simulationData &data, LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source){	
    const bool ion_potential_on = plasma_source.ionisation_potential && (plasma_source.ion_rec_empirical || plasma_source.ion_rec_nlevel);
    // Explicit update: velocities and specific energies change by (exchanged amount)/(NEW mass), which is the
    // exact conservative update (m' v' = m v + transfers, with m' = m + dt (ionisation - recombination)) and
    // cannot overshoot when a step ionises a large fraction of the plasma (e.g. the tenuous plasma at the
    // start of a run). With the old mass the update overshoots once dt*Gamma_ion*rho_n/rho_p nears 1.
    // The exchange of momentum and thermal energy carried by the ionised and recombined mass is backward Euler
    // (below), which stays stable when the gross fluxes exceed a fluid's mass in one step.
    // Before the first source half-step (substep_dt = 0, the sources that set the first time step) the
    // continuous equations with the instantaneous masses are used.
    const SAMS::T_dataType sdt = plasma_source.substep_dt;
    using Range = portableWrapper::Range;
    portableWrapper::applyKernel(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
        //Mass source terms
        plasma_source.source_mass(ix,iy,iz)  += plasma_source.gm_ion(ix,iy,iz)*dataNeutral.rho(ix,iy,iz)-plasma_source.gm_rec(ix,iy,iz)*data.rho(ix,iy,iz);
        plasma_source.source_mass_n(ix,iy,iz) +=-plasma_source.gm_ion(ix,iy,iz)*dataNeutral.rho(ix,iy,iz)+plasma_source.gm_rec(ix,iy,iz)*data.rho(ix,iy,iz);
        // Vertex values: densities, and the ionisation and recombination MASS FLUXES Gamma_ion rho_n and
        // Gamma_rec rho_p as the average of the 8 cell fluxes. The vertex momentum change must use the same
        // mass flux as the cells (the vertex mass is the average of the cell masses); the product of the
        // averaged rate and the averaged density differs from it where they vary, by a factor 2 next to the
        // ionised current sheet, which removed kinetic energy that no heating term returned.
        SAMS::T_dataType rho_plasma_vertex = 0.0, rho_neutral_vertex = 0.0, ion_flux_vertex = 0.0, rec_flux_vertex = 0.0;
        for (int a = 0; a <= 1; ++a) for (int b = 0; b <= 1; ++b) for (int c = 0; c <= 1; ++c) {
            rho_plasma_vertex  += data.rho(ix + a, iy + b, iz + c);
            rho_neutral_vertex += dataNeutral.rho(ix + a, iy + b, iz + c);
            ion_flux_vertex    += plasma_source.gm_ion(ix + a, iy + b, iz + c) * dataNeutral.rho(ix + a, iy + b, iz + c);
            rec_flux_vertex    += plasma_source.gm_rec(ix + a, iy + b, iz + c) * data.rho(ix + a, iy + b, iz + c);
        }
        rho_plasma_vertex *= 0.125; rho_neutral_vertex *= 0.125; ion_flux_vertex *= 0.125; rec_flux_vertex *= 0.125;
        //Velocity source terms
        SAMS::T_dataType  v_D_x  =  data.vx(ix,iy,iz) - dataNeutral.vx(ix,iy,iz); //Drift velocity in the x-direction
        SAMS::T_dataType  v_D_y  =  data.vy(ix,iy,iz) - dataNeutral.vy(ix,iy,iz); //Drift velocity in the y-direction
        SAMS::T_dataType  v_D_z  =  data.vz(ix,iy,iz) - dataNeutral.vz(ix,iy,iz); //Drift velocity in the z-direction
        if (sdt > 0.0) {
            // Explicit source step: backward Euler for the exchanged momentum. Each fluid loses mass at its NEW
            // velocity and gains the other's at the other's new velocity:
            //     (m_p + dt I) v_p' - dt I v_n' = m_p v_p,    -dt R v_p' + (m_n + dt R) v_n' = m_n v_n
            // (I, R the ionisation and recombination mass fluxes, m the masses before the update). Momentum is
            // conserved exactly, and the drift relaxes as v_D' = v_D / (1 + dt R/m_n + dt I/m_p), so the kinetic
            // energy cannot rise. The explicit form (outflow at the OLD velocity) overshoots once dt I > m_n or
            // dt R > m_p: near ionisation equilibrium in a near-vacuum neutral cell (dt Gamma_ion ~ 2 with a
            // small NET mass change, which the time step limit does not see) it reversed the neutral drift and
            // gave a negative frictional heat, which drove the neutral energy negative.
            const SAMS::T_dataType mp = rho_plasma_vertex, mn = rho_neutral_vertex;
            const SAMS::T_dataType dI = sdt*ion_flux_vertex, dR = sdt*rec_flux_vertex;
            const SAMS::T_dataType det = mp*mn + mp*dR + mn*dI;
            const SAMS::T_dataType vpx = data.vx(ix,iy,iz), vpy = data.vy(ix,iy,iz), vpz = data.vz(ix,iy,iz);
            const SAMS::T_dataType vnx = dataNeutral.vx(ix,iy,iz), vny = dataNeutral.vy(ix,iy,iz), vnz = dataNeutral.vz(ix,iy,iz);
            auto vp_new = [&](SAMS::T_dataType vp, SAMS::T_dataType vn) { return ((mn + dR)*mp*vp + dI*mn*vn)/det; };
            auto vn_new = [&](SAMS::T_dataType vp, SAMS::T_dataType vn) { return ((mp + dI)*mn*vn + dR*mp*vp)/det; };
            plasma_source.source_v_x(ix,iy,iz)   += (vp_new(vpx, vnx) - vpx)/sdt;
            plasma_source.source_v_y(ix,iy,iz)   += (vp_new(vpy, vny) - vpy)/sdt;
            plasma_source.source_v_z(ix,iy,iz)   += (vp_new(vpz, vnz) - vpz)/sdt;
            plasma_source.source_v_x_n(ix,iy,iz) += (vn_new(vpx, vnx) - vnx)/sdt;
            plasma_source.source_v_y_n(ix,iy,iz) += (vn_new(vpy, vny) - vny)/sdt;
            plasma_source.source_v_z_n(ix,iy,iz) += (vn_new(vpz, vnz) - vnz)/sdt;
        } else {
            // no step yet (sdt = 0): the continuous equations with the instantaneous masses
            plasma_source.source_v_x(ix,iy,iz) -= ion_flux_vertex*v_D_x/rho_plasma_vertex;
            plasma_source.source_v_y(ix,iy,iz) -= ion_flux_vertex*v_D_y/rho_plasma_vertex;
            plasma_source.source_v_z(ix,iy,iz) -= ion_flux_vertex*v_D_z/rho_plasma_vertex;
            plasma_source.source_v_x_n(ix,iy,iz) += rec_flux_vertex*v_D_x/rho_neutral_vertex;
            plasma_source.source_v_y_n(ix,iy,iz) += rec_flux_vertex*v_D_y/rho_neutral_vertex;
            plasma_source.source_v_z_n(ix,iy,iz) += rec_flux_vertex*v_D_z/rho_neutral_vertex;
        }

        // The energy sources so far (the collisional thermal exchange and friction, get_collisional_source_terms)
        // are energy DENSITY rates divided by the masses BEFORE this update, but the update applies the specific
        // energy change to the masses AFTER it. Where ionisation/recombination changes the masses, the plasma then
        // gained rho_p' alpha rho_n X while the neutrals lost rho_n' alpha rho_p X: not equal and opposite, an
        // energy error alpha X dt (Gamma_ion rho_n - Gamma_rec rho_p)(rho_p + rho_n) (0.3% of the kinetic energy
        // removed at the n-level sheet). Divide them by the masses after the update instead (exact).
        {
            const SAMS::T_dataType ionf = plasma_source.gm_ion(ix,iy,iz)*dataNeutral.rho(ix,iy,iz);
            const SAMS::T_dataType recf = plasma_source.gm_rec(ix,iy,iz)*data.rho(ix,iy,iz);
            plasma_source.source_energy(ix,iy,iz)   *= data.rho(ix,iy,iz)/(data.rho(ix,iy,iz) + sdt*(ionf - recf));
            plasma_source.source_energy_n(ix,iy,iz) *= dataNeutral.rho(ix,iy,iz)/(dataNeutral.rho(ix,iy,iz) + sdt*(recf - ionf));
        }

        // Thermal energy exchanged by ionisation/recombination (Snow & Hillier 2021, eqs. 3 and 7),
        // written for the SPECIFIC internal energy eps that SAMS evolves (P = (gamma-1) rho eps).
        //
        // The paper's terms are rates of change of internal energy DENSITY rho*eps. Since
        //     d(rho eps)/dt = rho deps/dt + eps drho/dt,
        // the specific energy changes by  deps/dt = [d(rho eps)/dt - eps drho/dt] / rho.
        // The second ("dilution") term accounts for the mass gained or lost by each species:
        //   - ionisation moves mass from neutrals to plasma carrying the neutral specific energy eps_n,
        //     so the plasma relaxes towards eps_n and the neutral specific energy is unchanged;
        //   - recombination removes plasma mass but only the proton half of its thermal energy (the
        //     electron's thermal energy stays in the plasma), so the plasma specific energy rises and
        //     the neutrals relax towards eps_p/2.
        // The two terms sum to zero in internal energy density (a pure transfer between species), and
        // both vanish in ionisation equilibrium (Gamma_ion rho_n = Gamma_rec rho_p with T_n = T_p).
        //
        // This replaces the earlier TeIR form, which added (Gamma_ion P_n - Gamma_rec P_p/2)/(gamma-1)
        // with the same sign to both species and omitted the dilution terms, so total energy was not
        // conserved away from ionisation equilibrium.
        const SAMS::T_dataType eps_p = data.energy_ion(ix,iy,iz);
        const SAMS::T_dataType eps_n = dataNeutral.energy(ix,iy,iz);
        const SAMS::T_dataType ion_flux = plasma_source.gm_ion(ix,iy,iz)*dataNeutral.rho(ix,iy,iz); // mass rate neutral -> plasma
        const SAMS::T_dataType rec_flux = plasma_source.gm_rec(ix,iy,iz)*data.rho(ix,iy,iz);        // mass rate plasma -> neutral
        const SAMS::T_dataType rho_p_new = data.rho(ix,iy,iz) + sdt*(ion_flux - rec_flux);           // masses after this update
        const SAMS::T_dataType rho_n_new = dataNeutral.rho(ix,iy,iz) + sdt*(rec_flux - ion_flux);
        if (sdt > 0.0) {
            // Explicit source step: backward Euler, as for the velocities. In energy density, with the exchanged
            // mass carrying the NEW specific energies,
            //     rho_p' eps_p' = rho_p eps_p + dt I eps_n' - dt R eps_p'/2,  rho_n' eps_n' = rho_n eps_n - dt I eps_n' + dt R eps_p'/2,
            // i.e. (rho_p' + dt R/2) eps_p' - dt I eps_n' = rho_p eps_p and -dt R/2 eps_p' + (rho_n' + dt I) eps_n' = rho_n eps_n.
            // The matrix has positive diagonal, non-positive off-diagonal entries and column sums rho_p', rho_n' > 0,
            // so eps' >= 0 for any dt, and the thermal energy is conserved exactly. The explicit form overshoots
            // the relaxation of eps_n towards eps_p/2 once dt R > rho_n'.
            // It acts on the state AFTER the explicit sources so far (collisional thermal exchange and friction,
            // source_energy*, as energy densities rho' dt S): the right-hand sides are rho eps + rho' dt S. Both
            // computed from the same state and added, they overshot in a near-vacuum neutral cell (the exchange
            // alone brought eps_n to eps_p/2, the collisional exchange then took as much again: eps_n < 0).
            // The explicit part keeps rho eps + rho' dt S >= 0 under the time step limit, so eps' >= 0; the
            // collisional parts cancel between the fluids, so the energy is still conserved exactly.
            const SAMS::T_dataType dI = sdt*ion_flux, dR = sdt*rec_flux;
            const SAMS::T_dataType a11 = rho_p_new + 0.5*dR, a22 = rho_n_new + dI;
            const SAMS::T_dataType det = a11*a22 - 0.5*dI*dR;
            const SAMS::T_dataType sp = plasma_source.source_energy(ix,iy,iz), sn = plasma_source.source_energy_n(ix,iy,iz);
            const SAMS::T_dataType bp = data.rho(ix,iy,iz)*eps_p + rho_p_new*sdt*sp, bn = dataNeutral.rho(ix,iy,iz)*eps_n + rho_n_new*sdt*sn;
            const SAMS::T_dataType eps_p_new = (a22*bp + dI*bn)/det;
            const SAMS::T_dataType eps_n_new = (a11*bn + 0.5*dR*bp)/det;
            plasma_source.source_energy_exch(ix,iy,iz)   = (eps_p_new - eps_p)/sdt - sp;
            plasma_source.source_energy_n_exch(ix,iy,iz) = (eps_n_new - eps_n)/sdt - sn;
            plasma_source.source_energy(ix,iy,iz)   += plasma_source.source_energy_exch(ix,iy,iz);
            plasma_source.source_energy_n(ix,iy,iz) += plasma_source.source_energy_n_exch(ix,iy,iz);
        } else {
            plasma_source.source_energy(ix,iy,iz)   += (ion_flux*(eps_n - eps_p) + 0.5*rec_flux*eps_p)/rho_p_new;
            plasma_source.source_energy_n(ix,iy,iz) += rec_flux*(0.5*eps_p - eps_n)/rho_n_new;
        }

        // Ionisation potential and arbitrary heating (eq. 7: -phi_I + A_heat in the plasma energy
        // equation). ion_loss = -phi_I and ion_heating = A_heat are energy DENSITY rates and do not
        // change the plasma mass, so the specific energy changes by their sum divided by rho_p.
        if (ion_potential_on) {
            // energy density rates: divided by the plasma mass after this update, like the terms above
            plasma_source.source_energy(ix,iy,iz) +=
                (plasma_source.ion_heating(ix,iy,iz) + plasma_source.ion_loss(ix,iy,iz))/rho_p_new;
        }
        
    }, Range(0,data.nx), Range(0,data.ny), Range(0,data.nz));

 }

//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////
//Collisional timestep calculation
//Assuming normalisation to the sound speed
    template<typename T_EOS> 
void PIP<T_EOS>::set_dt_collisional(LARE::LARE3DST<T_EOS>::simulationData &data,LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &plasma_source) {
    // Explicit-source time step limit: dt <= dt_multiplier / (fastest rate), with every rate relative to what
    // it changes (the explicit momentum exchange is stable for dt a (rho_n + rho_p) < 2):
    //   momentum_rate (vertices)  the momentum exchange dv_p/dt = a rho_n (v_n - v_p), dv_n/dt = -a rho_p (v_n - v_p)
    //                             leaves the centre-of-mass velocity fixed and relaxes the drift v_n - v_p at
    //                             a (rho_n + rho_p): the stiffness of the exchange (explicit update stable for
    //                             dt a (rho_n + rho_p) < 2). Evaluated with the same vertex values the exchange
    //                             uses (the 8-cell averages of a and rho), over the vertices it updates. |dv/dt| / |v| is
    //                             not used: v can be zero (symmetry plane, gas at rest) and it is not
    //                             Galilean invariant.
    //   mass_rate (cells)         |dm/dt| / rho, each fluid (ionisation / recombination)
    //   energy_rate (cells)       |de/dt| / e, each fluid (thermal exchange, friction, ionisation potential);
    //                             this also covers the thermal relaxation, ~ a (rho_p + rho_n / 2).
    // The earlier limit used absolute rates (1/|source| for every source array, including ghost cell 0),
    // which mixes units (specific energies ~100 against velocities ~1) and limited dt to well below the CFL
    // step (3.5e-4 against 1.6e-3 at alpha0 = 1). With the exchange terms off
    // (collisions = false) nothing is applied, so there is no limit.
    using Range = portableWrapper::Range;
    if (!plasma_source.collisions) {
        plasma_source.two_fluid_timestep = data.largest_number;
        return;
    }
    auto maxOp = LAMBDA(SAMS::T_dataType &a, const SAMS::T_dataType &b) { a = portableWrapper::max(a, b); };

    // Momentum exchange, at the vertices it updates (0..n, as apply_two_fluid_source)
    // (the reductions capture only the arrays they read: capturing the whole structs copies them per index)
    SAMS::T_dataType momentum_rate;
    {
        auto ac = plasma_source.ac, rp = data.rho, rn = dataNeutral.rho;
        momentum_rate = portableWrapper::applyReduction(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
            SAMS::T_dataType ac_v = 0.0, rho_v = 0.0;   // 8-cell averages, as get_collisional_source_terms
            for (int a = 0; a <= 1; ++a) for (int b = 0; b <= 1; ++b) for (int c = 0; c <= 1; ++c) {
                ac_v  += ac(ix + a, iy + b, iz + c);
                rho_v += rp(ix + a, iy + b, iz + c) + rn(ix + a, iy + b, iz + c);
            }
            return 0.125*ac_v * 0.125*rho_v;
        }, maxOp, SAMS::T_dataType(0.0), Range(0, data.nx), Range(0, data.ny), Range(0, data.nz));
    }

    // Mass and energy exchange, at the interior cells. Left out, as stable for any step:
    //   - the mass exchange of the n-level model: the masses after the step are the
    //     backward Euler populations (rho_p' = N_ion, rho_n' = sum of the bound N >= 0; advance_level_populations);
    //   - the thermal energy carried by the ionised and recombined mass (backward Euler, source_energy*_exch).
    // These rates grow as Gamma_ion (exponentially with the temperature) where the last neutrals of a hot,
    // ionised region go: limiting by them held dt at ~1/Gamma_ion in the low-density sheet.
    const bool mass_implicit = plasma_source.ion_rec_nlevel;
    auto sm = plasma_source.source_mass, smn = plasma_source.source_mass_n, se = plasma_source.source_energy, sen = plasma_source.source_energy_n;
    auto sx = plasma_source.source_energy_exch, sxn = plasma_source.source_energy_n_exch;
    auto rp = data.rho, rn = dataNeutral.rho, ep = data.energy_ion, en = dataNeutral.energy;
    const SAMS::T_dataType cell_rate = portableWrapper::applyReduction(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
        const SAMS::T_dataType mass_rate = mass_implicit ? 0.0 : std::max(std::abs(sm(ix,iy,iz))/rp(ix,iy,iz), std::abs(smn(ix,iy,iz))/rn(ix,iy,iz));
        const SAMS::T_dataType energy_rate = std::max(std::abs(se(ix,iy,iz) - sx(ix,iy,iz))/ep(ix,iy,iz),
                                                      std::abs(sen(ix,iy,iz) - sxn(ix,iy,iz))/en(ix,iy,iz));
        return std::max(mass_rate, energy_rate);
    }, maxOp, SAMS::T_dataType(0.0), Range(1, data.nx), Range(1, data.ny), Range(1, data.nz));

    plasma_source.two_fluid_timestep = data.dt_multiplier / std::max({momentum_rate, cell_rate, SAMS::T_dataType(1.0e-30)});
}
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
template<typename T_EOS> 
void PIP<T_EOS>::get_equilibrium_ion_fraction(SAMS::T_dataType  T0,SAMS::T_dataType  &xi_n) {
    SAMS::T_dataType  Te_0=T0/1.1604e4;
    SAMS::T_dataType  ioneq=(2.6e-19/std::sqrt(Te_0))/(2.91e-14/(0.232+13.6/Te_0)*std::pow(13.6/Te_0,0.39)*std::exp(-13.6/Te_0));
    xi_n=ioneq/(ioneq+1.0);
  }

template<typename T_EOS>
void PIP<T_EOS>::get_equilibrium(const data_two_fluid_source &ps, SAMS::T_dataType T, SAMS::T_dataType n_e,
                                 SAMS::T_dataType &xi_n, SAMS::T_dataType *pop) {
    if (ps.ion_rec_nlevel) {
        double p[nlevel::N_STATES];
        nlevel::equilibrium_at_ne(ps, T, n_e*1.0e6, ps.nlevel_radiation, p);
        xi_n = 1.0 - p[nlevel::ION];
        if (pop) for (int l = 0; l < nlevel::N_STATES; ++l) pop[l] = p[l];
    } else {
        get_equilibrium_ion_fraction(T, xi_n);
        if (pop) { for (int l = 0; l < nlevel::N_STATES; ++l) pop[l] = 0.0; pop[1] = xi_n; pop[nlevel::ION] = 1.0 - xi_n; }
    }
}

template<typename T_EOS>
void PIP<T_EOS>::get_equilibrium_total_density(const data_two_fluid_source &ps, SAMS::T_dataType T, SAMS::T_dataType n_H,
                                               SAMS::T_dataType &xi_n, SAMS::T_dataType *pop) {
    if (ps.ion_rec_nlevel) {
        double p[nlevel::N_STATES];
        nlevel::equilibrium_at_nH(ps, T, n_H*1.0e6, ps.nlevel_radiation, p);
        xi_n = 1.0 - p[nlevel::ION];
        if (pop) for (int l = 0; l < nlevel::N_STATES; ++l) pop[l] = p[l];
    } else {
        get_equilibrium(ps, T, n_H, xi_n, pop);
    }
}

template<typename T_EOS>
void PIP<T_EOS>::initialise_level_populations(LARE::LARE3DST<T_EOS>::simulationData &data,
                                              LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
                                              data_two_fluid_source &ps) {
    using Range = portableWrapper::Range;
    auto sumOp = LAMBDA(SAMS::T_dataType &a, const SAMS::T_dataType &b) { a += b; };
    const SAMS::T_dataType set = portableWrapper::applyReduction(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
        SAMS::T_dataType s = 0.0;
        for (int l = 1; l <= nlevel::ION; ++l) s += std::abs(ps.level_populations(ix,iy,iz,l));
        return s;
    }, sumOp, SAMS::T_dataType(0.0), Range(1, data.nx), Range(1, data.ny), Range(1, data.nz));
    // (per rank: the initial conditions set every rank the same way)
    if (set > 0.0) { printf("n-level model: level populations set by the initial conditions\n"); return; }
    // T[K] and n_e as in ion_rec_rates_nlevel
    const double T0 = ps.T0, T_norm = ps.T_norm;
    const double n0_m3 = ps.n0*1.0e6/(ps.xi_p0*ps.rho_ref);
    const bool radiation = ps.nlevel_radiation;
    portableWrapper::applyKernel(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
        const double T_K = T0*0.5*data.gas_gamma*data.energy_ion(ix,iy,iz)*(data.gas_gamma-1.0)/T_norm;
        double p[nlevel::N_STATES];
        nlevel::equilibrium_at_ne(ps, T_K, data.rho(ix,iy,iz)*n0_m3, radiation, p);
        double nb = 0.0;
        for (int l = 1; l <= nlevel::N_BOUND; ++l) nb += p[l];
        const double rho_t = data.rho(ix,iy,iz) + dataNeutral.rho(ix,iy,iz);
        for (int l = 1; l <= nlevel::N_BOUND; ++l) ps.level_populations(ix,iy,iz,l) = p[l]/nb;   // of the neutrals
        ps.level_populations(ix,iy,iz,nlevel::ION) = data.rho(ix,iy,iz)/rho_t;
    }, Range(-1,data.nx+1), Range(-1,data.ny+1), Range(-1,data.nz+1));
    portableWrapper::fence();
    printf("n-level model: level populations initialised from the local equilibrium excitation\n");
}

/*
* n-level: advance the populations of the 6-state system (bound levels 1..5 with N_l = rho_n f_l, the ion with
* N_6 = rho_p; mass densities, as all levels have the hydrogen mass) over dt with the rates of the last
* ion_rec_rates_nlevel (level_rates, simulation units, frozen over the step):
*     dN_j/dt = sum_i N_i R_ij - N_j sum_k R_jk.
* One backward Euler step in each cell, (I - dt M) N_new = N_old (6 x 6, Gaussian elimination with partial
* pivoting): stable for any stiffness (the exchanges between excited levels are up to ~1e7 times faster than
* recombination at low density), positive (I - dt M is an M-matrix), conserving sum N; the energy over the step is
* dt sum q_i N_i,new, which with the populations' change conserves thermal plus stored energy exactly.
* The fluids then exchange the same plasma mass: Gamma_ion = (dN_6/dt + Gamma_rec rho_p)/rho_n. The new fractions
* are f_l = N_l / sum_bound N.
*/
template<typename T_EOS>
void PIP<T_EOS>::advance_level_populations(LARE::LARE3DST<T_EOS>::simulationData &data,
                                           LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
                                           data_two_fluid_source &ps, SAMS::T_dataType dt) {
    using Range = portableWrapper::Range;
    auto pops = ps.level_populations;
    auto rates = ps.level_rates;
    auto gm_ion = ps.gm_ion, gm_rec = ps.gm_rec;
    auto rho_p = data.rho, rho_n = dataNeutral.rho;
    auto heat = ps.level_heat;
    auto ion_loss = ps.ion_loss;
    const bool energy = ps.ionisation_potential;
    constexpr int NS = nlevel::N_STATES, ION = nlevel::ION, NB = nlevel::N_BOUND;
    portableWrapper::applyKernel(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
        double R[NS][NS], out[NS], N[NS];
        for (int i = 1; i <= ION; ++i) {
            out[i] = 0.0;
            for (int j = 1; j <= ION; ++j) { R[i][j] = rates(ix,iy,iz,i,j); if (j != i) out[i] += R[i][j]; }
        }
        const double rn = rho_n(ix,iy,iz), rp = rho_p(ix,iy,iz);
        for (int l = 1; l <= NB; ++l) N[l] = rn*pops(ix,iy,iz,l);
        N[ION] = rp;
        // backward Euler: sum_i [delta_ji (1 + dt out_j) - dt R_ij] N_i,new = N_j,old
        double A[NS][NS + 1];
        for (int j = 1; j <= ION; ++j) {
            for (int i = 1; i <= ION; ++i) A[j][i] = (i == j) ? 1.0 + dt*out[j] : -dt*R[i][j];
            A[j][NS] = N[j];
        }
        for (int c = 1; c <= ION; ++c) {
            int p = c;
            for (int r = c + 1; r <= ION; ++r) if (std::fabs(A[r][c]) > std::fabs(A[p][c])) p = r;
            if (p != c) for (int k = 1; k <= NS; ++k) { const double t = A[c][k]; A[c][k] = A[p][k]; A[p][k] = t; }
            for (int r = c + 1; r <= ION; ++r) {
                const double f = A[r][c]/A[c][c];
                for (int k = c; k <= NS; ++k) A[r][k] -= f*A[c][k];
            }
        }
        for (int r = ION; r >= 1; --r) {
            double s = A[r][NS];
            for (int k = r + 1; k <= ION; ++k) s -= A[r][k]*N[k];
            N[r] = std::max(s/A[r][r], 0.0);
        }
        // thermal energy gained over the step (the level energy terms, with ionisation_potential)
        double energy_sum = 0.0;
        if (energy) for (int i = 1; i <= ION; ++i) energy_sum += dt*heat(ix,iy,iz,i)*N[i];
        double nb = 0.0;
        for (int l = 1; l <= NB; ++l) nb += N[l];
        if (nb > 0.0) for (int l = 1; l <= NB; ++l) pops(ix,iy,iz,l) = N[l]/nb;
        // net = Gamma_ion rho_n - Gamma_rec rho_p, so that the cell masses after the step are exactly rho_p' = N_ion
        // and rho_n' = sum of the bound N (>= 0). Where the step recombines more than the frozen Gamma_rec rho_p dt,
        // Gamma_ion is raised; where less (Gamma_ion would be negative), Gamma_ion = 0 and Gamma_rec is lowered.
        const double net = (N[ION] - rp)/dt;
        if (rn > 0.0 && net + gm_rec(ix,iy,iz)*rp >= 0.0) gm_ion(ix,iy,iz) = (net + gm_rec(ix,iy,iz)*rp)/rn;
        else { gm_ion(ix,iy,iz) = 0.0; if (rp > 0.0) gm_rec(ix,iy,iz) = std::max(-net, 0.0)/rp; }
        if (energy) ion_loss(ix,iy,iz) = energy_sum/dt;   // average energy density rate over the step
    }, Range(-1, data.nx + 1), Range(-1, data.ny + 1), Range(-1, data.nz + 1));
    portableWrapper::fence();
}
  
////////////////////////////////////////////////////////////////////////////////////////
static LARE::T_indexType find_logT_bracket(const data_two_fluid_source &ps, LARE::T_dataType logT)
{
    const LARE::T_indexType lb = ps.grid_logT.getLowerBound(0);
    const LARE::T_indexType ub = ps.grid_logT.getUpperBound(0);
    if (logT <= ps.grid_logT(lb)) return lb;
    if (logT >= ps.grid_logT(ub)) return ub - 1;
    LARE::T_indexType i0 = lb;
    for (LARE::T_indexType i = lb; i < ub; ++i) {
        if (ps.grid_logT(i) <= logT && logT < ps.grid_logT(i + 1)) { i0 = i; break; }
    }
    return i0;
}

static LARE::T_dataType loglinear_interp(LARE::T_dataType v0, LARE::T_dataType v1, LARE::T_dataType t)
{
    if (v0 <= 0.0 && v1 <= 0.0) return 0.0;
    if (v0 <= 0.0) return v1;
    if (v1 <= 0.0) return v0;
    return std::pow(10.0, std::log10(v0) + (std::log10(v1) - std::log10(v0)) * t);
}
/////////////////////////////////////////////////////////////////////////////////////
// Interpolation and lookup functions for the rates ...                            //
//                                                                                 //
// These functions are marked DEVICEPREFIX INLINE because they are called          //
// from inside LAMBDA kernels that execute on the GPU (via applyKernel).           //
// DEVICEPREFIX (expands to __device__ __host__ for CUDA/HIP, KOKKOS_FUNCTION      //
// for Kokkos, or empty for CPU-only) instructs the compiler to generate both      //
// a host and a device version of each function so they can be called from         //
// device code. INLINE (expands to always_inline or KOKKOS_FORCEINLINE_FUNCTION)   //
// forces the compiler to inline the function body at every call site, which       //
// avoids GPU function-call overhead inside kernels and enables the compiler       //
// to optimise across the call boundary (e.g. eliminating redundant log10/bracket  //
// evaluations when multiple rate functions are called with the same temperature). //
/////////////////////////////////////////////////////////////////////////////////////
DEVICEPREFIX INLINE LARE::T_dataType interpolate_collisional_excitation(
    const data_two_fluid_source &ps, LARE::T_dataType temperature,
    LARE::T_indexType lower_level_num, LARE::T_indexType upper_level_num)
{
    const LARE::T_indexType li = lower_level_num - static_cast<LARE::T_indexType>(ps.level_offset);
    const LARE::T_indexType ui = upper_level_num - static_cast<LARE::T_indexType>(ps.level_offset);
    if (li < 0 || ui < 0 || li >= ps.collisional_excitation_rates.getSize(1) ||
        ui >= ps.collisional_excitation_rates.getSize(2)) return 0.0;
    const LARE::T_dataType logT = std::log10(temperature);
    const LARE::T_indexType i0 = find_logT_bracket(ps, logT);
    const LARE::T_indexType i1 = i0 + 1;
    const LARE::T_dataType t = (logT - ps.grid_logT(i0)) / (ps.grid_logT(i1) - ps.grid_logT(i0));
    return loglinear_interp(ps.collisional_excitation_rates(i0, li, ui),
                            ps.collisional_excitation_rates(i1, li, ui), t);
}

DEVICEPREFIX INLINE LARE::T_dataType interpolate_collisional_ionisation(
    const data_two_fluid_source &ps, LARE::T_dataType temperature,
    LARE::T_indexType level_num)
{
//if (temperature==10000.0){printf("ION DEBUG: lower=%d offset=%d li=%d size=%d\n",
//       level_num,
//       ps.level_offset,
//       level_num - ps.level_offset,
//       ps.collisional_ionisation_rates.getSize(1));}
       
    const LARE::T_indexType li = level_num - static_cast<LARE::T_indexType>(ps.level_offset);
    if (li < 0 || li >= ps.collisional_ionisation_rates.getSize(1)) return 0.0;
    const LARE::T_dataType logT = std::log10(temperature);
    const LARE::T_indexType i0 = find_logT_bracket(ps, logT);
    const LARE::T_indexType i1 = i0 + 1;
    const LARE::T_dataType t = (logT - ps.grid_logT(i0)) / (ps.grid_logT(i1) - ps.grid_logT(i0));
    return loglinear_interp(ps.collisional_ionisation_rates(i0, li),
                            ps.collisional_ionisation_rates(i1, li), t);
}

DEVICEPREFIX INLINE LARE::T_dataType interpolate_radiative_recombination(
    const data_two_fluid_source &ps, LARE::T_dataType temperature,
    LARE::T_indexType level_num)
{
    const LARE::T_indexType li = level_num - static_cast<LARE::T_indexType>(ps.level_offset);
    if (li < 0 || li >= ps.radiative_recombination_rates.getSize(1)) return 0.0;
    const LARE::T_dataType logT = std::log10(temperature);
    const LARE::T_indexType i0 = find_logT_bracket(ps, logT);
    const LARE::T_indexType i1 = i0 + 1;
    const LARE::T_dataType t = (logT - ps.grid_logT(i0)) / (ps.grid_logT(i1) - ps.grid_logT(i0));
    return loglinear_interp(ps.radiative_recombination_rates(i0, li),
                            ps.radiative_recombination_rates(i1, li), t);
}

DEVICEPREFIX INLINE LARE::T_dataType get_radiative_excitation(
    const data_two_fluid_source &ps,
    LARE::T_indexType lower_level_num, LARE::T_indexType upper_level_num)
{
    const LARE::T_indexType li = lower_level_num - static_cast<LARE::T_indexType>(ps.level_offset);
    const LARE::T_indexType ui = upper_level_num - static_cast<LARE::T_indexType>(ps.level_offset);
    if (li < 0 || ui < 0 || li >= ps.radiative_excitation_rates.getSize(0) ||
        ui >= ps.radiative_excitation_rates.getSize(1)) return 0.0;
    return ps.radiative_excitation_rates(li, ui);
}

DEVICEPREFIX INLINE LARE::T_dataType get_radiative_de_excitation(
    const data_two_fluid_source &ps,
    LARE::T_indexType lower_level_num, LARE::T_indexType upper_level_num)
{
    const LARE::T_indexType li = lower_level_num - static_cast<LARE::T_indexType>(ps.level_offset);
    const LARE::T_indexType ui = upper_level_num - static_cast<LARE::T_indexType>(ps.level_offset);
    if (li < 0 || ui < 0 || li >= ps.radiative_de_excitation_rates.getSize(0) ||
        ui >= ps.radiative_de_excitation_rates.getSize(1)) return 0.0;
    return ps.radiative_de_excitation_rates(li, ui);
}

DEVICEPREFIX INLINE LARE::T_dataType get_radiative_ionisation(
    const data_two_fluid_source &ps,
    LARE::T_indexType level_num)
{
    const LARE::T_indexType li = level_num - static_cast<LARE::T_indexType>(ps.level_offset);
    if (li < 0 || li >= ps.radiative_ionisation_rates.getSize(0)) return 0.0;
    return ps.radiative_ionisation_rates(li);
}
////////////////////////////////////////////////////////////////////////////
// Code below relates to handling and reading of offline atomic rate data //
////////////////////////////////////////////////////////////////////////////
///////////////////////////////////////
// Routine for the reading the rates //
///////////////////////////////////////
template<typename T_EOS> 
void PIP<T_EOS>::two_fluid_read_rates(data_two_fluid_source &plasma_source){
#ifndef SAMS_HAVE_NETCDF
    // Built without NetCDF (CMake USE_NETCDF=OFF): the rate tables are only needed by ion_rec_nlevel
    std::fprintf(stderr, "ion_rec_nlevel needs the atomic rate tables (%s), but this build has no NetCDF "
                         "(CMake USE_NETCDF=OFF). Rebuild with -DUSE_NETCDF=ON.\n", plasma_source.data_path.c_str());
    std::abort();
#else

    int ncid = -1;
    std::string data_path=plasma_source.data_path;
    int nc_status = nc_open(data_path.c_str(), NC_NOWRITE, &ncid);
    if (nc_status != NC_NOERR) {
        fprintf(stderr, "two_fluid_read_rates: nc_open failed for '%s': %s\n",
                data_path.c_str(), nc_strerror(nc_status));
        return;
    }
    fprintf(stdout, "two_fluid_read_rates: using file '%s'\n", data_path.c_str());

    // Read dimensions
    int dim_tsamp = -1, dim_lower = -1, dim_upper = -1;
    size_t n_tsamp = 0, n_lower = 0, n_upper = 0;

    auto check = [&](int status, const char *msg) -> bool {
        if (status != NC_NOERR) {
            fprintf(stderr, "two_fluid_read_rates: %s: %s\n", msg, nc_strerror(status));
            return false;
        }
        return true;
    };

    if (!check(nc_inq_dimid(ncid, "n_tsample",     &dim_tsamp), "missing dim 'n_tsample'"))    { nc_close(ncid); return; }
    if (!check(nc_inq_dimid(ncid, "n_lower_level", &dim_lower), "missing dim 'n_lower_level'")) { nc_close(ncid); return; }
    if (!check(nc_inq_dimid(ncid, "n_upper_level", &dim_upper), "missing dim 'n_upper_level'")) { nc_close(ncid); return; }

    if (!check(nc_inq_dimlen(ncid, dim_tsamp, &n_tsamp), "dimlen 'n_tsample'"))     { nc_close(ncid); return; }
    if (!check(nc_inq_dimlen(ncid, dim_lower, &n_lower), "dimlen 'n_lower_level'")) { nc_close(ncid); return; }
    if (!check(nc_inq_dimlen(ncid, dim_upper, &n_upper), "dimlen 'n_upper_level'")) { nc_close(ncid); return; }

    if (n_tsamp == 0 || n_lower == 0 || n_upper == 0) {
        fprintf(stderr, "two_fluid_read_rates: invalid dimensions (%zu, %zu, %zu)\n", n_tsamp, n_lower, n_upper);
        nc_close(ncid); return;
    }

    // Read level mapping arrays
    int var_lower_lvl = -1, var_upper_lvl = -1;
    if (!check(nc_inq_varid(ncid, "lower_level", &var_lower_lvl), "missing var 'lower_level'")) { nc_close(ncid); return; }
    if (!check(nc_inq_varid(ncid, "upper_level", &var_upper_lvl), "missing var 'upper_level'")) { nc_close(ncid); return; }

    plasma_source.lower_level_map.resize(n_lower);
    plasma_source.upper_level_map.resize(n_upper);
    if (!check(nc_get_var_int(ncid, var_lower_lvl, plasma_source.lower_level_map.data()), "read 'lower_level'")) { nc_close(ncid); return; }
    if (!check(nc_get_var_int(ncid, var_upper_lvl, plasma_source.upper_level_map.data()), "read 'upper_level'")) { nc_close(ncid); return; }
    plasma_source.level_offset = plasma_source.lower_level_map[0];

    // Allocate portable arrays 
    using Range = pw::Range;
    Range T_range (0, static_cast<LARE::T_indexType>(n_tsamp - 1));
    Range lo_range(0, static_cast<LARE::T_indexType>(n_lower - 1));
    Range up_range(0, static_cast<LARE::T_indexType>(n_upper - 1));

    static pw::portableArrayManager svManager;
    
    svManager.allocate(plasma_source.grid_logT,                     T_range);
    svManager.allocate(plasma_source.collisional_excitation_rates,  T_range, lo_range, up_range);
    svManager.allocate(plasma_source.collisional_ionisation_rates,  T_range, lo_range);
    svManager.allocate(plasma_source.radiative_recombination_rates, T_range, lo_range);
    svManager.allocate(plasma_source.radiative_excitation_rates,    lo_range, up_range);
    svManager.allocate(plasma_source.radiative_de_excitation_rates, lo_range, up_range);
    svManager.allocate(plasma_source.radiative_ionisation_rates,    lo_range);
//printf("manager address = %p\n", &svManager);

    // Read logT
    int var_logT = -1;
    if (!check(nc_inq_varid(ncid, "logT", &var_logT), "missing var 'logT'")) { nc_close(ncid); return; }
    if (!check(nc_get_var_double(ncid, var_logT, plasma_source.grid_logT.data()), "read 'logT'")) { nc_close(ncid); return; }

    // Helpers to read variables into flat buffers then copy into arrays
    auto read3D = [&](const char *name, LARE::hostVolumeArray &arr,
                      size_t s0, size_t s1, size_t s2) -> bool {
        int varid = -1;
        if (!check(nc_inq_varid(ncid, name, &varid), name)) return false;
        std::vector<double> flat(s0 * s1 * s2);
        if (!check(nc_get_var_double(ncid, varid, flat.data()), name)) return false;
        for (size_t i = 0; i < s0; ++i)
            for (size_t j = 0; j < s1; ++j)
                for (size_t k = 0; k < s2; ++k)
                    arr(i, j, k) = flat[(i * s1 + j) * s2 + k];
        return true;
    };
    auto read2D = [&](const char *name, LARE::hostPlaneArray &arr,
                      size_t s0, size_t s1) -> bool {
        int varid = -1;
        if (!check(nc_inq_varid(ncid, name, &varid), name)) return false;
        std::vector<double> flat(s0 * s1);
        if (!check(nc_get_var_double(ncid, varid, flat.data()), name)) return false;
        for (size_t i = 0; i < s0; ++i)
            for (size_t j = 0; j < s1; ++j)
                arr(i, j) = flat[i * s1 + j];
        return true;
    };
    auto read1D = [&](const char *name, LARE::hostLineArray &arr, size_t s0) -> bool {
        int varid = -1;
        if (!check(nc_inq_varid(ncid, name, &varid), name)) return false;
        std::vector<double> flat(s0);
        if (!check(nc_get_var_double(ncid, varid, flat.data()), name)) return false;
        for (size_t i = 0; i < s0; ++i)
            arr(i) = flat[i];
        return true;
    };

    if (!read3D("collisional_excitation_rates",  plasma_source.collisional_excitation_rates,  n_tsamp, n_lower, n_upper)) { nc_close(ncid); return; }
    if (!read2D("collisional_ionisation_rates",  plasma_source.collisional_ionisation_rates,  n_tsamp, n_lower)) { nc_close(ncid); return; }
    if (!read2D("radiative_recombination_rates", plasma_source.radiative_recombination_rates, n_tsamp, n_lower)) { nc_close(ncid); return; }
    if (!read2D("radiative_excitation_rates",    plasma_source.radiative_excitation_rates,    n_lower, n_upper)) { nc_close(ncid); return; }
    if (!read2D("radiative_de_excitation_rates", plasma_source.radiative_de_excitation_rates, n_lower, n_upper)) { nc_close(ncid); return; }
    if (!read1D("radiative_ionisation_rates",    plasma_source.radiative_ionisation_rates,    n_lower)) { nc_close(ncid); return; }

    nc_close(ncid);

    // Energy terms with the tables' assumptions (Kramers cross-section, Planck field at nlevel::T_RAD)
    svManager.allocate(plasma_source.recombination_energy, T_range, lo_range);
    for (size_t it = 0; it < n_tsamp; ++it)
        for (size_t l = 0; l < n_lower; ++l)
            plasma_source.recombination_energy(static_cast<LARE::T_indexType>(it), static_cast<LARE::T_indexType>(l)) =
                nlevel::recombination_energy_eV(static_cast<int>(l) + plasma_source.level_offset,
                                                std::pow(10.0, plasma_source.grid_logT(static_cast<LARE::T_indexType>(it))));
    for (int l = 1; l <= nlevel::N_BOUND; ++l) plasma_source.photoionisation_excess[l] = nlevel::photoionisation_excess_eV(l);

    fprintf(stdout, "Rates read successfully. n_tsample=%zu, n_lower=%zu, n_upper=%zu, level_offset=%i\n",
            n_tsamp, n_lower, n_upper, plasma_source.level_offset);

    return;
#endif // SAMS_HAVE_NETCDF
}

/*
* Normalisation shared by the rates, the ionisation potential and the collisional coefficient
* (Snow & Hillier 2021, eq. 11 and Appendix A). See the notes on P_ref / rho_ref in twofluid.h.
*
*   xi_n0, xi_p0 : equilibrium neutral and ion fractions at T0 (eq. A.5)
*   T_norm       : simulation temperature of that equilibrium state, with T_p = gamma P_p/(2 rho_p) and
*                  T_n = gamma P_n/rho_n:  T_norm = gamma P_ref / ((xi_n0 + 2 xi_p0) rho_ref).
*                  This is T_f in eqs. 12-14 (the paper's eq. A.4 has an extra factor xi_p0, which
*                  would contradict its statement that T_p/T_f = 1 at t = 0, and is not used here).
*   phi_hat      : 13.6 eV in simulation units. One particle at T0 has k_B T0 / m = T_norm/gamma in
*                  simulation units, so phi_hat = 13.6 T_norm / (gamma k_B T0), with k_B in eV/K. This
*                  reduces to the paper's 13.6/(gamma k_B T0) (sound-speed units) and 13.6 beta/(2 k_B T0)
*                  (Alfven units) up to the factor (xi_n0 + 2 xi_p0) that the paper drops.
*
* The values are then checked against the actual initial state, so a mismatch between this
* normalisation and the initial conditions (different P/rho, or an IC built with a different T0)
* is reported at start-up rather than showing up as a run that does not start in equilibrium.
*/
template<typename T_EOS>
void PIP<T_EOS>::setNormalisation(typename LARE::LARE3DST<T_EOS>::simulationData &data,
                                  typename LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
                                  data_two_fluid_source &ps) {
    using Range = portableWrapper::Range;
    const SAMS::T_dataType g = data.gas_gamma;

    // Equilibrium ionisation at T0 (and, for the n-level model, the reference electron density n0):
    // empirical rates (Voronov 1997, Smirnov 2003) or the n-level statistical equilibrium
    get_equilibrium(ps, ps.T0, ps.n0, ps.xi_n0);
    ps.xi_p0 = 1.0 - ps.xi_n0;
    ps.T_norm = g*ps.P_ref/((ps.xi_n0 + 2.0*ps.xi_p0)*ps.rho_ref);
    ps.phi_hat = 13.6*ps.T_norm/(g*ps.kb_ev*ps.T0);

    // Initial state over the interior cells: temperature range of each species and the mean ion fraction
    auto minOp = LAMBDA(SAMS::T_dataType &a, const SAMS::T_dataType &b) { a = portableWrapper::min(a, b); };
    auto maxOp = LAMBDA(SAMS::T_dataType &a, const SAMS::T_dataType &b) { a = portableWrapper::max(a, b); };
    auto sumOp = LAMBDA(SAMS::T_dataType &a, const SAMS::T_dataType &b) { a += b; };
    const Range rx(1, data.nx), ry(1, data.ny), rz(1, data.nz);
    auto Tp = LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
        return 0.5*g*(g-1.0)*data.energy_ion(ix,iy,iz);
    };
    auto Tn = LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
        return dataNeutral.gas_gamma*(dataNeutral.gas_gamma-1.0)*dataNeutral.energy(ix,iy,iz);   // neutral's own gamma
    };
    const SAMS::T_dataType big = data.largest_number;
    const SAMS::T_dataType Tp_min = portableWrapper::applyReduction(Tp, minOp,  big, rx, ry, rz);
    const SAMS::T_dataType Tp_max = portableWrapper::applyReduction(Tp, maxOp, -big, rx, ry, rz);
    const SAMS::T_dataType Tn_min = portableWrapper::applyReduction(Tn, minOp,  big, rx, ry, rz);
    const SAMS::T_dataType Tn_max = portableWrapper::applyReduction(Tn, maxOp, -big, rx, ry, rz);
    const SAMS::T_dataType m_p = portableWrapper::applyReduction(
        LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) { return data.rho(ix,iy,iz); }, sumOp, 0.0, rx, ry, rz);
    const SAMS::T_dataType m_n = portableWrapper::applyReduction(
        LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) { return dataNeutral.rho(ix,iy,iz); }, sumOp, 0.0, rx, ry, rz);
    const SAMS::T_dataType xi_p_ic = m_p/(m_p + m_n);

    printf("Normalisation (set once at initialisation)\n");
    printf("  T0                     : %g K, equilibrium xi_n0 = %.6f, xi_p0 = %.6e\n",
           static_cast<double>(ps.T0), static_cast<double>(ps.xi_n0), static_cast<double>(ps.xi_p0));
    printf("  reference state        : P_ref = %g, rho_ref = %g\n",
           static_cast<double>(ps.P_ref), static_cast<double>(ps.rho_ref));
    printf("  T_norm (T at T0)       : %.6f\n", static_cast<double>(ps.T_norm));
    printf("  phi_hat (13.6 eV)      : %.6f\n", static_cast<double>(ps.phi_hat));
    printf("  alpha_c                : alpha0*sqrt((T_p+T_n)/(2 T_norm))  (eq. 11, alpha_c(t=0) = alpha0)\n");
    printf("  initial state          : T_p in [%.6f, %.6f], T_n in [%.6f, %.6f], mean xi_p = %.6e\n",
           static_cast<double>(Tp_min), static_cast<double>(Tp_max),
           static_cast<double>(Tn_min), static_cast<double>(Tn_max), static_cast<double>(xi_p_ic));

    // Consistency checks against the initial state
    const SAMS::T_dataType tol = 1.0e-3;
    auto rel = [](SAMS::T_dataType a, SAMS::T_dataType b) { return std::abs(a - b)/std::abs(b); };
    const bool uniform_T = rel(Tp_max, Tp_min) < tol && rel(Tn_max, Tn_min) < tol;
    if (uniform_T && (rel(Tp_min, ps.T_norm) > tol || rel(Tn_min, ps.T_norm) > tol)) {
        printf("  WARNING: the initial temperature is uniform but differs from T_norm by %.2f%% (plasma) and %.2f%%\n"
               "           (neutrals). The rates, phi_hat and alpha_c assume T = T_norm corresponds to T0, so check\n"
               "           P_ref and rho_ref against the initial conditions.\n",
               100.0*rel(Tp_min, ps.T_norm), 100.0*rel(Tn_min, ps.T_norm));
    } else if (!uniform_T) {
        printf("  note: the initial temperature is not uniform; T_norm is taken from P_ref and rho_ref, so make sure\n"
               "        they describe the state that T0 refers to.\n");
    }
    if ((ps.ion_rec_empirical || ps.ion_rec_nlevel) && rel(xi_p_ic, ps.xi_p0) > tol) {
        printf("  WARNING: the initial ion fraction (%.6e) differs from the equilibrium value at T0 = %g K (%.6e)\n"
               "           by %.1f%%. The run will not start in ionisation equilibrium. Check that the initial\n"
               "           conditions were built with the same T0 as plasma_source.T0.\n",
               static_cast<double>(xi_p_ic), static_cast<double>(ps.T0), static_cast<double>(ps.xi_p0),
               100.0*rel(xi_p_ic, ps.xi_p0));
    }
    printf("=====================================================\n");
    std::fflush(stdout);
}

/*
* NaN check (data_two_fluid_source::nan_check): count the non-finite or non-positive densities and specific energies of both fluids
* (cells 1..n) and velocities (vertices 0..n); if any rank has one, report the first on each such rank and stop.
*/
template<typename T_EOS>
void PIP<T_EOS>::nanCheck(typename LARE::LARE3DST<T_EOS>::simulationData &data,
                          typename LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
                          data_two_fluid_source &plasma_source, long long step, double time, const char *stage) {
    using Range = portableWrapper::Range;
    auto sumOp = LAMBDA(SAMS::T_dataType &a, const SAMS::T_dataType &b) { a += b; };
    auto bad = LAMBDA(SAMS::T_dataType v) -> SAMS::T_dataType { return std::isfinite(v) ? 0.0 : 1.0; };
    auto badpos = LAMBDA(SAMS::T_dataType v) -> SAMS::T_dataType { return (std::isfinite(v) && v > 0.0) ? 0.0 : 1.0; };   // must be > 0
    // The kernels capture only the arrays they read: the reductions copy their functor for every index of the
    // outer loops, and a functor holding data, dataNeutral and plasma_source copies those whole structs each time
    // (this check, run 7 times a step, then cost more than the step).
    auto rp = data.rho, ep = data.energy_ion, rn = dataNeutral.rho, en = dataNeutral.energy;
    auto vxp = data.vx, vyp = data.vy, vzp = data.vz, vxn = dataNeutral.vx, vyn = dataNeutral.vy, vzn = dataNeutral.vz;
    const SAMS::T_dataType nc = portableWrapper::applyReduction(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
        return badpos(rp(ix,iy,iz)) + badpos(ep(ix,iy,iz)) + badpos(rn(ix,iy,iz)) + badpos(en(ix,iy,iz));
    }, sumOp, SAMS::T_dataType(0.0), Range(1, data.nx), Range(1, data.ny), Range(1, data.nz));
    const SAMS::T_dataType nv = portableWrapper::applyReduction(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
        return bad(vxp(ix,iy,iz)) + bad(vyp(ix,iy,iz)) + bad(vzp(ix,iy,iz))
             + bad(vxn(ix,iy,iz)) + bad(vyn(ix,iy,iz)) + bad(vzn(ix,iy,iz));
    }, sumOp, SAMS::T_dataType(0.0), Range(0, data.nx), Range(0, data.ny), Range(0, data.nz));
    double local = static_cast<double>(nc + nv), total = local;
#ifdef USE_MPI
    if (harness_ptr) MPI_Allreduce(&local, &total, 1, MPI_DOUBLE, MPI_SUM, harness_ptr->MPIManager.getComm());
#endif
    if (total == 0.0) return;
    if (local > 0.0) {   // host loop over this rank's cells: the first bad one
        for (T_indexType iz = 1; iz <= data.nz; ++iz) for (T_indexType iy = 1; iy <= data.ny; ++iy) for (T_indexType ix = 0; ix <= data.nx; ++ix) {
            const bool cbad = ix >= 1 && !(data.rho(ix,iy,iz) > 0.0 && data.energy_ion(ix,iy,iz) > 0.0 && dataNeutral.rho(ix,iy,iz) > 0.0
                                           && dataNeutral.energy(ix,iy,iz) > 0.0 && std::isfinite(data.rho(ix,iy,iz)) && std::isfinite(data.energy_ion(ix,iy,iz))
                                           && std::isfinite(dataNeutral.rho(ix,iy,iz)) && std::isfinite(dataNeutral.energy(ix,iy,iz)));
            const bool vbad = !(std::isfinite(data.vx(ix,iy,iz)) && std::isfinite(dataNeutral.vx(ix,iy,iz)) && std::isfinite(data.vy(ix,iy,iz))
                                && std::isfinite(dataNeutral.vy(ix,iy,iz)) && std::isfinite(data.vz(ix,iy,iz)) && std::isfinite(dataNeutral.vz(ix,iy,iz)));
            if (!cbad && !vbad) continue;
            const T_indexType c = ix >= 1 ? ix : 1;
            std::fprintf(stderr, "NaN CHECK: non-finite (or non-positive density/energy) state %s, step %lld, t = %.9e: %.0f bad values on this rank (%.0f on all ranks)\n"
                                 "  first at local index ix = %lld (x = %.6e): rho_p %.6e rho_n %.6e eps_p %.6e eps_n %.6e vx_p %.6e vx_n %.6e vy_p %.6e vy_n %.6e\n"
                                 "  neighbours rho_p %.6e %.6e, rho_n %.6e %.6e, eps_p %.6e %.6e, eps_n %.6e %.6e\n",
                         stage, step, time, local, total, static_cast<long long>(ix), static_cast<double>(data.xc(c)),
                         static_cast<double>(data.rho(c,iy,iz)), static_cast<double>(dataNeutral.rho(c,iy,iz)),
                         static_cast<double>(data.energy_ion(c,iy,iz)), static_cast<double>(dataNeutral.energy(c,iy,iz)),
                         static_cast<double>(data.vx(ix,iy,iz)), static_cast<double>(dataNeutral.vx(ix,iy,iz)),
                         static_cast<double>(data.vy(ix,iy,iz)), static_cast<double>(dataNeutral.vy(ix,iy,iz)),
                         static_cast<double>(data.rho(c-1,iy,iz)), static_cast<double>(data.rho(c+1,iy,iz)),
                         static_cast<double>(dataNeutral.rho(c-1,iy,iz)), static_cast<double>(dataNeutral.rho(c+1,iy,iz)),
                         static_cast<double>(data.energy_ion(c-1,iy,iz)), static_cast<double>(data.energy_ion(c+1,iy,iz)),
                         static_cast<double>(dataNeutral.energy(c-1,iy,iz)), static_cast<double>(dataNeutral.energy(c+1,iy,iz)));
            iz = data.nz + 1; iy = data.ny + 1; break;
        }
        std::fflush(stderr);
    }
#ifdef USE_MPI
    if (harness_ptr) MPI_Barrier(harness_ptr->MPIManager.getComm());
    if (harness_ptr) harness_ptr->MPIManager.abort("NaN check: non-finite state (see the NaN CHECK lines)", false);
#endif
    std::abort();
}

/*
* Start-up record of the run configuration: everything that selects the physics, so a log file alone
* identifies the run that produced it.
*/
template<typename T_EOS>
void PIP<T_EOS>::printConfiguration(typename LARE::LARE3DST<T_EOS>::simulationData &data,
                                    typename LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
                                    data_two_fluid_source &ps) {
    auto onoff = [](bool b) { return b ? "on" : "off"; };

    printf("=====================================================\n");
    printf("Two-fluid (PIP) run configuration\n");
    printf("=====================================================\n");
    printf("Build\n");
    printf("  git commit             : %s (branch %s)%s\n", SAMS_GIT_HASH, SAMS_GIT_BRANCH,
           std::string(SAMS_GIT_DIRTY) == "yes" ? "  ** UNCOMMITTED CHANGES **" : "");
    printf("Grid and time\n");
    printf("  cells (local)          : nx = %lld, ny = %lld, nz = %lld\n",
           static_cast<long long>(data.nx), static_cast<long long>(data.ny), static_cast<long long>(data.nz));
    printf("  domain                 : x [%g, %g], y [%g, %g], z [%g, %g]\n",
           static_cast<double>(data.x_min), static_cast<double>(data.x_max),
           static_cast<double>(data.y_min), static_cast<double>(data.y_max),
           static_cast<double>(data.z_min), static_cast<double>(data.z_max));
    printf("  t_end                  : %g (snapshots every %g)\n",
           static_cast<double>(data.t_end), static_cast<double>(data.dt_snapshots));
    printf("  dt_multiplier          : %g\n", static_cast<double>(data.dt_multiplier));
    printf("Fluids\n");
    printf("  gas_gamma              : plasma %g, neutral %g\n",
           static_cast<double>(data.gas_gamma), static_cast<double>(dataNeutral.gas_gamma));
    printf("  shock viscosity        : visc1 = %g, visc2 = %g\n",
           static_cast<double>(data.visc1), static_cast<double>(data.visc2));
    printf("  rke (remap KE fix)     : plasma %s, neutral %s\n", onoff(data.rke), onoff(dataNeutral.rke));
    printf("  rme (remap mag. energy): plasma %s\n", onoff(data.rme));
    printf("Two-fluid coupling\n");
    printf("  collisions             : %s (alpha0 = %g)\n", onoff(ps.collisions), static_cast<double>(ps.alpha0));
    printf("  ion_rec_empirical      : %s\n", onoff(ps.ion_rec_empirical));
    printf("  ionisation_potential   : %s%s\n", onoff(ps.ionisation_potential),
           ps.ion_rec_empirical ? (ps.ionisation_potential ? "  (IRIP model)" : "  (IR model)") : "");
    printf("  ion_rec_nlevel         : %s\n", onoff(ps.ion_rec_nlevel));
    if (ps.ion_rec_nlevel) {
        printf("  atomic rates file      : %s\n", ps.data_path.c_str());
        printf("  n-level radiation      : %s\n", onoff(ps.nlevel_radiation));
        printf("  n-level energy         : %s\n", !ps.ionisation_potential ? "off (ionisation_potential = false)"
                                              : ps.nlevel_radiation ? "collisional + photoionisation heating + radiative recombination cooling"
                                              : "collisional (ionisation, excitation, three-body recombination, de-excitation)");
    }
    printf("  T0 = %g K, n0 = %g, t_ir = %g\n",
           static_cast<double>(ps.T0), static_cast<double>(ps.n0), static_cast<double>(ps.t_ir));
    printf("Source-term time integration\n");
    printf("  method                 : explicit, Strang split, dt limited by the collisional timescale\n");
    printf("  start-up time step     : first step %g x the allowed step, then growth limited to x%g per step%s\n",
           static_cast<double>(ps.startup_dt_fraction), static_cast<double>(ps.dt_max_growth),
           ps.dt_max_growth > 0.0 ? "" : " (limit OFF)");

    // Combinations that are legal to compile but almost certainly not what was intended
    int n_warn = 0;
    auto warn = [&](const char *msg) {
        if (n_warn++ == 0) printf("Configuration warnings\n");
        printf("  WARNING: %s\n", msg);
    };
    if (ps.ion_rec_empirical && ps.ion_rec_nlevel)
        warn("ion_rec_empirical and ion_rec_nlevel are both on; both sets of ionisation/recombination sources are computed.");
    if (ps.ionisation_potential && !ps.ion_rec_empirical && !ps.ion_rec_nlevel)
        warn("ionisation_potential=true has no effect without ionisation/recombination.");
    if (std::string(SAMS_GIT_DIRTY) == "yes")
        warn("the build contains uncommitted changes; the git commit above does not fully identify the code.");
    printf("=====================================================\n");
    std::fflush(stdout);
}

// Explicit instantiation of PIP<idealGas> is done once, in twofluid.h (EOS_DEF). A second
// instantiation here is a "duplicate explicit instantiation" error.


}
