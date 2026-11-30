/*
 * Remap (advection) of the n-level neutral level populations.
 *
 * The level populations are the fractions f_l (l = 1..5) of the neutral hydrogen in each bound level: specific
 * quantities that move with the neutral fluid. In LARE's Lagrangian step they do not change; in the Eulerian
 * remap they must be carried with the neutral mass flux of each directional pass, exactly as LARE3DNF carries
 * its specific internal energy.
 *
 * This routine is separate from the LARE code. It runs in PIP::halfTimestep, after the Lagrangian step of both
 * fluids and before their remap, and repeats the remap of LARE3DNF (LARE3DNeutralFluid/{remap,x,y,z}remap.cpp)
 * on its own copy of the neutral density: the same Strang ordering of the passes (step % 6), the same control
 * volumes, the same limited mass flux, and the same boundary conditions between passes (on its registered work
 * variables PIPLevels/*). Each fraction is then remapped with the energy-type flux
 *     flux = (f_u + D (1 - |dm|/(dxb_u rho_u))) dm,
 *     f_new = (f rho1 cv1 + flux(i-1) - flux(i)) / (rho_new cv2).
 * Because the density remap is the same arithmetic in the same order, its result equals LARE3DNF's new neutral
 * density to round-off (level_remap_check, endOfTimestep; a few ulp where the flow is, not yet bit for bit). The expressions below are
 * copied from the LARE3DNF remap, including their order of evaluation, for that reason: do not "tidy" them
 * without changing both.
 *
 * The limiter is nonlinear, so the remapped fractions need not sum exactly to one; they are renormalised and
 * the largest defect is recorded (nlevel_norm_maxdefect).
 */
#include "twofluid.h"
#include "mpiManager.h"
#ifdef USE_MPI
#include <mpi.h>
#endif

namespace TWOFLUID
{
    namespace pw = portableWrapper;

    template<typename T_EOS>
    void PIP<T_EOS>::level_remap(LARE::LARE3DST<T_EOS>::simulationData &data,
                                 LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
                                 data_two_fluid_source &ps, const SAMS::timeState &ts)
    {
        using Range = pw::Range;
        auto &reg = harness_ptr->variableRegistry;
        const T_indexType nx = data.nx, ny = data.ny, nz = data.nz;

        // Post-Lagrangian neutral density (all cells, ghosts included, as LARE3DNF's rho1 = rho) and fractions
        pw::assign(ps.level_rho_n, dataNeutral.rho);
        auto pops = ps.level_populations;
        for (int l = 1; l <= 5; ++l) {
            auto f = ps.level_f[l];
            pw::applyKernel(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
                f(ix, iy, iz) = pops(ix, iy, iz, l);
            }, Range(1, nx), Range(1, ny), Range(1, nz));
            pw::fence();
            reg.applyBoundaryConditions("PIPLevels/f" + std::to_string(l));
        }
        pw::fence();

        // Passes in LARE3DNF's order; each pass switches off the divergence of its own direction afterwards
        T_dataType pass[3] = {1.0, 1.0, 1.0};
        static constexpr int order[6][3] = {{0, 1, 2}, {1, 2, 0}, {2, 0, 1}, {0, 2, 1}, {2, 1, 0}, {1, 0, 2}};
        const int c = static_cast<int>(ts.step % 6);
        for (int k = 0; k < 3; ++k) {
            const int dir = order[c][k];
            level_remap_pass(dir, data, dataNeutral, ps, pass[0], pass[1], pass[2]);
            pass[dir] = 0.0;
        }

        // Back to the populations, renormalised; record the largest defect of the sum
        auto f1 = ps.level_f[1], f2 = ps.level_f[2], f3 = ps.level_f[3], f4 = ps.level_f[4], f5 = ps.level_f[5];
        auto defect = pw::applyReduction(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
            const T_dataType v[6] = {0.0, std::max(f1(ix, iy, iz), T_dataType(0.0)), std::max(f2(ix, iy, iz), T_dataType(0.0)),
                                     std::max(f3(ix, iy, iz), T_dataType(0.0)), std::max(f4(ix, iy, iz), T_dataType(0.0)),
                                     std::max(f5(ix, iy, iz), T_dataType(0.0))};
            const T_dataType s = v[1] + v[2] + v[3] + v[4] + v[5];
            for (int l = 1; l <= 5; ++l) pops(ix, iy, iz, l) = s > 0.0 ? v[l] / s : (l == 1 ? 1.0 : 0.0);
            return std::abs(s - 1.0);
        }, LAMBDA(T_dataType &a, const T_dataType &b) { a = std::max(a, b); }, T_dataType(0.0),
           Range(1, nx), Range(1, ny), Range(1, nz));
        ps.nlevel_norm_maxdefect = std::max(ps.nlevel_norm_maxdefect, static_cast<T_dataType>(defect));

        // Ghost cells of the populations: from the boundary conditions (and halo exchange) of the work arrays,
        // so that they mirror the interior like the fluid variables. Stale ghost populations would give ghost
        // cells a different Gamma_ion from the cells they mirror (an inconsistent exchange at the boundary).
        for (int l = 1; l <= 5; ++l) {
            auto f = ps.level_f[l];
            pw::applyKernel(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
                f(ix, iy, iz) = pops(ix, iy, iz, l);
            }, Range(1, nx), Range(1, ny), Range(1, nz));
            pw::fence();
            reg.applyBoundaryConditions("PIPLevels/f" + std::to_string(l));
            pw::fence();
            pw::applyKernel(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
                pops(ix, iy, iz, l) = f(ix, iy, iz);
            }, Range(-1, nx + 2), Range(-1, ny + 2), Range(-1, nz + 2));
            pw::fence();
        }
    }

    template<typename T_EOS>
    void PIP<T_EOS>::level_remap_pass(int dir, LARE::LARE3DST<T_EOS>::simulationData &data,
                                      LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral,
                                      data_two_fluid_source &ps, T_dataType xpass, T_dataType ypass, T_dataType zpass)
    {
        using Range = pw::Range;
        auto &reg = harness_ptr->variableRegistry;
        const T_indexType nx = data.nx, ny = data.ny, nz = data.nz;
        constexpr T_dataType sixth = 1.0 / 6.0;
        const T_dataType dt = dataNeutral.dt;
        auto vx1 = dataNeutral.vx1, vy1 = dataNeutral.vy1, vz1 = dataNeutral.vz1;
        auto cv = data.cv, dxab = data.dxab, dyab = data.dyab, dzab = data.dzab;
        auto rho = ps.level_rho_n, dm = ps.level_dm;

        pw::portableArrayManager manager;
        LARE::volumeArray rho1, cv1, cv2, cvc1, flux;
        manager.allocate(rho1, Range(-1, nx + 2), Range(-1, ny + 2), Range(-1, nz + 2));
        manager.allocate(cv1, Range(-1, nx + 2), Range(-1, ny + 2), Range(-1, nz + 2));
        manager.allocate(cv2, Range(-1, nx + 2), Range(-1, ny + 2), Range(-1, nz + 2));
        manager.allocate(cvc1, Range(-1, nx + 2), Range(-1, ny + 2), Range(-1, nz + 2));
        if (dir == 0) manager.allocate(flux, Range(-2, nx + 2), Range(-1, ny + 2), Range(-1, nz + 2));
        else if (dir == 1) manager.allocate(flux, Range(-1, nx + 2), Range(-2, ny + 2), Range(-1, nz + 2));
        else manager.allocate(flux, Range(-1, nx + 2), Range(-1, ny + 2), Range(-2, nz + 2));

        pw::assign(dm, 0.0);
        pw::assign(rho1, rho);

        // Control volumes before (cv1) and after (cv2) this pass
        pw::applyKernel(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
            T_indexType ixm = ix - 1, iym = iy - 1, izm = iz - 1;
            T_dataType vxb = (vx1(ix, iy, iz) + vx1(ix, iym, iz) + vx1(ix, iy, izm) + vx1(ix, iym, izm)) * 0.25;
            T_dataType vxbm = (vx1(ixm, iy, iz) + vx1(ixm, iym, iz) + vx1(ixm, iy, izm) + vx1(ixm, iym, izm)) * 0.25;
            T_dataType vyb = (vy1(ix, iy, iz) + vy1(ixm, iy, iz) + vy1(ix, iy, izm) + vy1(ixm, iy, izm)) * 0.25;
            T_dataType vybm = (vy1(ix, iym, iz) + vy1(ixm, iym, iz) + vy1(ix, iym, izm) + vy1(ixm, iym, izm)) * 0.25;
            T_dataType vzb = (vz1(ix, iy, iz) + vz1(ixm, iy, iz) + vz1(ix, iym, iz) + vz1(ixm, iym, iz)) * 0.25;
            T_dataType vzbm = (vz1(ix, iy, izm) + vz1(ixm, iy, izm) + vz1(ix, iym, izm) + vz1(ixm, iym, izm)) * 0.25;
            T_dataType vol = cv(ix, iy, iz);
            T_dataType dv;
            if (dir == 0) {
                T_dataType dvxdx = (vxb * dxab(ix, iy, iz) - vxbm * dxab(ixm, iy, iz)) / vol;
                T_dataType dvydy = ypass * (vyb * dyab(ix, iy, iz) - vybm * dyab(ix, iym, iz)) / vol;
                T_dataType dvzdz = zpass * (vzb * dzab(ix, iy, iz) - vzbm * dzab(ix, iy, izm)) / vol;
                dv = (dvydy + dvzdz) * dt;
                cv2(ix, iy, iz) = vol * (1.0 + dv);
                dv = dv + dvxdx * dt;
            } else if (dir == 1) {
                T_dataType dvxdx = xpass * (vxb * dxab(ix, iy, iz) - vxbm * dxab(ixm, iy, iz)) / vol;
                T_dataType dvydy = (vyb * dyab(ix, iy, iz) - vybm * dyab(ix, iym, iz)) / vol;
                T_dataType dvzdz = zpass * (vzb * dzab(ix, iy, iz) - vzbm * dzab(ix, iy, izm)) / vol;
                dv = (dvxdx + dvzdz) * dt;
                cv2(ix, iy, iz) = vol * (1.0 + dv);
                dv = dv + dvydy * dt;
            } else {
                T_dataType dvxdx = xpass * (vxb * dxab(ix, iy, iz) - vxbm * dxab(ixm, iy, iz)) / vol;
                T_dataType dvydy = ypass * (vyb * dyab(ix, iy, iz) - vybm * dyab(ix, iym, iz)) / vol;
                T_dataType dvzdz = (vzb * dzab(ix, iy, iz) - vzbm * dzab(ix, iy, izm)) / vol;
                dv = (dvxdx + dvydy) * dt;
                cv2(ix, iy, iz) = vol * (1.0 + dv);
                dv = dv + dvzdz * dt;
            }
            cv1(ix, iy, iz) = vol * (1.0 + dv);
        }, Range(-1, nx + 2), Range(-1, ny + 2), Range(-1, nz + 2));
        pw::fence();

        pw::applyKernel(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
            T_indexType ixp = ix + 1, iyp = iy + 1, izp = iz + 1;
            cvc1(ix, iy, iz) = 0.125 * (cv1(ix, iy, iz) + cv1(ixp, iy, iz) + cv1(ix, iyp, iz) + cv1(ixp, iyp, iz) + cv1(ix, iy, izp) + cv1(ixp, iy, izp) + cv1(ix, iyp, izp) + cv1(ixp, iyp, izp));
        }, Range(-1, nx + 1), Range(-1, ny + 1), Range(-1, nz + 1));
        pw::fence();

        // Neighbours along the pass direction, the advection velocity and face area (as LARE3DNF's x/y/z_mass_flux)
        auto stencil = LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz, T_indexType o, T_indexType &jx, T_indexType &jy, T_indexType &jz) {
            jx = ix + (dir == 0 ? o : 0); jy = iy + (dir == 1 ? o : 0); jz = iz + (dir == 2 ? o : 0);
        };
        auto v_advect_of = LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) -> T_dataType {
            T_indexType ixm = ix - 1, iym = iy - 1, izm = iz - 1;
            if (dir == 0) return (vx1(ix, iy, iz) + vx1(ix, iym, iz) + vx1(ix, iy, izm) + vx1(ix, iym, izm)) * 0.25;
            if (dir == 1) return (vy1(ixm, iy, iz) + vy1(ix, iy, iz) + vy1(ixm, iy, izm) + vy1(ix, iy, izm)) * 0.25;
            return (vz1(ixm, iy, iz) + vz1(ix, iy, iz) + vz1(ixm, iym, iz) + vz1(ix, iym, iz)) * 0.25;
        };
        auto area_of = LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) -> T_dataType {
            return dir == 0 ? dxab(ix, iy, iz) : (dir == 1 ? dyab(ix, iy, iz) : dzab(ix, iy, iz));
        };

        // Mass flux through the upper face of each cell
        pw::applyKernel(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
            T_indexType mx, my, mz, px, py, pz, p2x, p2y, p2z;
            stencil(ix, iy, iz, -1, mx, my, mz); stencil(ix, iy, iz, 1, px, py, pz); stencil(ix, iy, iz, 2, p2x, p2y, p2z);
            T_dataType area = area_of(ix, iy, iz);
            T_dataType v_advect = v_advect_of(ix, iy, iz);
            T_dataType o_v = v_advect * dt * area;
            T_dataType fm = rho(mx, my, mz);
            T_dataType fi = rho(ix, iy, iz);
            T_dataType fp = rho(px, py, pz);
            T_dataType fp2 = rho(p2x, p2y, p2z);
            T_dataType dfm = fi - fm;
            T_dataType dfi = fp - fi;
            T_dataType dfp = fp2 - fp;
            T_dataType sign_v = (v_advect >= 0.0) ? 1.0 : -1.0;
            T_dataType vad_p = (sign_v + 1.0) * 0.5;
            T_dataType vad_m = 1.0 - vad_p;
            T_dataType fu = fi * vad_p + fp * vad_m;
            T_dataType dfu = dfm * vad_p + dfp * vad_m;
            T_dataType dxci = cvc1(ix, iy, iz);
            T_dataType dxcu = cvc1(mx, my, mz) * vad_p + cvc1(px, py, pz) * vad_m;
            T_dataType dxbu = cv1(ix, iy, iz) * vad_p + cv1(px, py, pz) * vad_m;
            T_dataType phi = std::abs(o_v) / dxbu;
            T_dataType Da = (2.0 - phi) * std::abs(dfi) / dxci + (1.0 + phi) * std::abs(dfu) / dxcu;
            Da = Da * sixth;
            T_dataType ss = 0.5 * ((dfi >= 0.0 ? 1.0 : -1.0) + (dfu >= 0.0 ? 1.0 : -1.0));
            T_dataType Di = sign_v * ss * pw::min({std::abs(Da) * dxbu, std::abs(dfi), std::abs(dfu)});
            dm(ix, iy, iz) = (fu + Di * (1.0 - phi)) * o_v;
        }, Range(0, dir == 0 ? nx : nx + 1), Range(0, dir == 1 ? ny : ny + 1), Range(0, dir == 2 ? nz : nz + 1));
        pw::fence();
        reg.applyBoundaryConditions("PIPLevels/dm", dir);
        pw::fence();

        pw::applyKernel(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
            T_indexType mx, my, mz;
            stencil(ix, iy, iz, -1, mx, my, mz);
            rho(ix, iy, iz) = (rho1(ix, iy, iz) * cv1(ix, iy, iz) + dm(mx, my, mz) - dm(ix, iy, iz)) / cv2(ix, iy, iz);
        }, Range(1, nx), Range(1, ny), Range(1, nz));
        pw::fence();

        // Each fraction, as LARE3DNF's specific energy (x/y/z_energy_flux)
        for (int l = 1; l <= 5; ++l) {
            auto f = ps.level_f[l];
            pw::applyKernel(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
                T_indexType mx, my, mz, px, py, pz, p2x, p2y, p2z;
                stencil(ix, iy, iz, -1, mx, my, mz); stencil(ix, iy, iz, 1, px, py, pz); stencil(ix, iy, iz, 2, p2x, p2y, p2z);
                T_dataType v_advect = v_advect_of(ix, iy, iz);
                T_dataType fm = f(mx, my, mz);
                T_dataType fi = f(ix, iy, iz);
                T_dataType fp = f(px, py, pz);
                T_dataType fp2 = f(p2x, p2y, p2z);
                T_dataType dfm = fi - fm;
                T_dataType dfi = fp - fi;
                T_dataType dfp = fp2 - fp;
                T_dataType sign_v = (v_advect >= 0.0) ? 1.0 : -1.0;
                T_dataType vad_p = (sign_v + 1.0) * 0.5;
                T_dataType vad_m = 1.0 - vad_p;
                T_dataType fu = fi * vad_p + fp * vad_m;
                T_dataType dfu = dfm * vad_p + dfp * vad_m;
                T_dataType dxci = cvc1(ix, iy, iz);
                T_dataType dxcu = cvc1(mx, my, mz) * vad_p + cvc1(px, py, pz) * vad_m;
                T_dataType dxbu = cv1(ix, iy, iz) * vad_p + cv1(px, py, pz) * vad_m;
                T_dataType o_v = v_advect * dt * area_of(ix, iy, iz);
                T_dataType phi = std::abs(o_v) / dxbu;
                T_dataType Da = (2.0 - phi) * std::abs(dfi) / dxci + (1.0 + phi) * std::abs(dfu) / dxcu;
                Da = Da * sixth;
                T_dataType ss = 0.5 * ((dfi >= 0.0 ? 1.0 : -1.0) + (dfu >= 0.0 ? 1.0 : -1.0));
                T_dataType Di = sign_v * ss * pw::min({std::abs(Da) * dxbu, std::abs(dfi), std::abs(dfu)});
                T_dataType rhou = rho1(ix, iy, iz) * vad_p + rho1(px, py, pz) * vad_m;
                T_dataType dmu = std::abs(dm(ix, iy, iz)) / dxbu / rhou;
                flux(ix, iy, iz) = (fu + Di * (1.0 - dmu)) * dm(ix, iy, iz);
            }, Range(0, nx), Range(0, ny), Range(0, nz));
            pw::fence();
            pw::applyKernel(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
                T_indexType mx, my, mz;
                stencil(ix, iy, iz, -1, mx, my, mz);
                f(ix, iy, iz) = (f(ix, iy, iz) * cv1(ix, iy, iz) * rho1(ix, iy, iz) + flux(mx, my, mz) - flux(ix, iy, iz))
                              / (cv2(ix, iy, iz) * rho(ix, iy, iz));
            }, Range(1, nx), Range(1, ny), Range(1, nz));
            pw::fence();
        }

        // Boundary conditions (and halo exchange) between passes, as LARE3DNF's boundary_conditions()
        reg.applyBoundaryConditions("PIPLevels/rho_n");
        for (int l = 1; l <= 5; ++l) reg.applyBoundaryConditions("PIPLevels/f" + std::to_string(l));
        pw::fence();
    }

    // After LARE3DNF's remap: the level remap's neutral density should equal LARE3DNF's
    template<typename T_EOS>
    void PIP<T_EOS>::level_remap_check(LARE::LARE3DST<T_EOS>::simulationData &data,
                                       LARE::LARE3DNF<T_EOS>::simulationData &dataNeutral, data_two_fluid_source &ps,
                                       const SAMS::timeState &ts)
    {
        using Range = pw::Range;
        auto rho_l = ps.level_rho_n;
        auto rho_n = dataNeutral.rho;
        double diff = pw::applyReduction(LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
            return std::abs(rho_l(ix, iy, iz) / rho_n(ix, iy, iz) - 1.0);
        }, LAMBDA(T_dataType &a, const T_dataType &b) { a = std::max(a, b); }, T_dataType(0.0),
           Range(1, data.nx), Range(1, data.ny), Range(1, data.nz));
        double defect = ps.nlevel_norm_maxdefect;
        int rank = 0;
#ifdef USE_MPI
        MPI_Allreduce(MPI_IN_PLACE, &diff, 1, MPI_DOUBLE, MPI_MAX, harness_ptr->MPIManager.getComm());
        MPI_Allreduce(MPI_IN_PLACE, &defect, 1, MPI_DOUBLE, MPI_MAX, harness_ptr->MPIManager.getComm());
        rank = harness_ptr->MPIManager.getRank();
#endif
        ps.nlevel_norm_maxdefect = defect;
        // The two agree to round-off (a few ulp where the flow is, ~1e-13 seen; not yet bit for bit, cause not
        // found). Report a new largest difference only above 1e-10, which would mean the remaps have diverged.
        if (diff > ps.nlevel_remap_maxdiff) {
            ps.nlevel_remap_maxdiff = diff;
            if (rank == 0 && diff > 1.0e-10)
                printf("WARNING: level remap: step %lld, the remapped neutral density differs from LARE3DNF's by up "
                       "to %.3e (relative): the level remap no longer follows LARE3DNF's remap\n",
                       static_cast<long long>(ts.step), diff);
        }
    }
} // namespace TWOFLUID
