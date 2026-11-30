// 0D checks of the n-level rate matrix (src/PhysicsPackages/TWOFLUID/nlevel_rates.h) with the real table.
//   1. collisions only: steady state of the matrix == Saha-Boltzmann LTE (detailed balance), over T, n_e
//   2. pairwise detailed balance: N_i* R_ij == N_j* R_ji in LTE for every collisional pair
//   3. time relaxation (implicit Euler) from a far-from-equilibrium start converges to the steady state
//   4. with radiation: steady state, total ionisation/recombination frequencies, and the time unit
//      t0 = tau_IR / Gamma_rec,ref at the reference state
// Build: g++ -std=c++20 -O2 -I../src/PhysicsPackages/TWOFLUID nlevel_rates_test.cpp -lnetcdf
#include <netcdf.h>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <cmath>
#include <utility>
#include "nlevel_rates.h"

using namespace TWOFLUID::nlevel;

// Minimal stand-in for the LARE host arrays: 0-based, inclusive upper bound
struct Arr {
    std::vector<double> v; std::vector<long> dims;
    long getLowerBound(int) const { return 0; }
    long getUpperBound(int d) const { return dims[d] - 1; }
    double operator()(long i) const { return v[i]; }
    double operator()(long i, long j) const { return v[i * dims[1] + j]; }
    double operator()(long i, long j, long k) const { return v[(i * dims[1] + j) * dims[2] + k]; }
};
struct Tables {
    int level_offset = 1;
    Arr grid_logT, collisional_excitation_rates, collisional_ionisation_rates, radiative_recombination_rates,
        radiative_excitation_rates, radiative_de_excitation_rates, radiative_ionisation_rates;
};

static void load(int nc, const char *name, Arr &a)
{
    int id, nd, dimids[4];
    if (nc_inq_varid(nc, name, &id) || nc_inq_varndims(nc, id, &nd) || nc_inq_vardimid(nc, id, dimids)) { std::printf("missing %s\n", name); std::exit(1); }
    size_t n = 1;
    for (int d = 0; d < nd; ++d) { size_t len; nc_inq_dimlen(nc, dimids[d], &len); a.dims.push_back(len); n *= len; }
    a.v.resize(n);
    nc_get_var_double(nc, id, a.v.data());
}

// implicit Euler step of dN/dt = M N, by solving (I - dt M) N_new = N_old
static void implicit_step(const double R[N_STATES][N_STATES], double dt, double N[N_STATES])
{
    constexpr int n = ION;
    double A[n][n + 1];
    for (int j = 0; j < n; ++j) {
        double out = 0.0;
        for (int k = 1; k <= ION; ++k) out += R[j + 1][k];
        for (int i = 0; i < n; ++i) A[j][i] = -dt * R[i + 1][j + 1];
        A[j][j] += 1.0 + dt * out;
        A[j][n] = N[j + 1];
    }
    for (int c = 0; c < n; ++c) {
        int p = c;
        for (int r = c + 1; r < n; ++r) if (std::fabs(A[r][c]) > std::fabs(A[p][c])) p = r;
        for (int k = 0; k <= n; ++k) std::swap(A[c][k], A[p][k]);
        for (int r = 0; r < n; ++r) {
            if (r == c) continue;
            const double f = A[r][c] / A[c][c];
            for (int k = c; k <= n; ++k) A[r][k] -= f * A[c][k];
        }
    }
    for (int i = 0; i < n; ++i) N[i + 1] = A[i][n] / A[i][i];
}

int main(int argc, char **argv)
{
    const char *path = argc > 1 ? argv[1] : "../data/hydrogen_atomic_rates.nc";
    Tables t;
    int nc;
    if (nc_open(path, NC_NOWRITE, &nc)) { std::printf("cannot open %s\n", path); return 1; }
    load(nc, "logT", t.grid_logT);
    load(nc, "collisional_excitation_rates", t.collisional_excitation_rates);
    load(nc, "collisional_ionisation_rates", t.collisional_ionisation_rates);
    load(nc, "radiative_recombination_rates", t.radiative_recombination_rates);
    load(nc, "radiative_excitation_rates", t.radiative_excitation_rates);
    load(nc, "radiative_de_excitation_rates", t.radiative_de_excitation_rates);
    load(nc, "radiative_ionisation_rates", t.radiative_ionisation_rates);
    nc_close(nc);

    int fails = 0;
    double R[N_STATES][N_STATES], ss[N_STATES], lte[N_STATES];

    std::printf("1+2. collisions only: steady state vs Saha-Boltzmann, and pairwise detailed balance\n");
    std::printf("%9s %9s %11s %11s %11s %11s\n", "T [K]", "n_e[m-3]", "x_ion LTE", "x_ion ss", "max relerr", "max DB err");
    for (double T : {4000.0, 6000.0, 8000.0, 1.0e4, 1.5e4, 2.0e4, 5.0e4})
        for (double ne : {1.0e16, 1.0e18, 1.0e20}) {
            rate_matrix(t, T, ne, false, R);
            steady_state(R, ss);
            lte_populations(T, ne, lte);
            double err = 0.0, db = 0.0;
            // levels whose population is above 1e-30 (smaller ones are lost in round-off relative to the total)
            for (int l = 1; l <= ION; ++l) if (lte[l] > 1e-30) err = std::fmax(err, std::fabs(ss[l] / lte[l] - 1.0));
            for (int i = 1; i <= ION; ++i) for (int j = i + 1; j <= ION; ++j) {
                const double a = lte[i] * R[i][j], b = lte[j] * R[j][i];
                if (a > 1e-250 || b > 1e-250) db = std::fmax(db, std::fabs(a - b) / std::fmax(a, b));
            }
            const bool ok = err < 1e-6 && db < 1e-10;
            fails += !ok;
            std::printf("%9.0f %9.1e %11.4e %11.4e %11.2e %11.2e %s\n", T, ne, lte[ION], ss[ION], err, db, ok ? "" : "FAIL");
        }

    std::printf("\n3. relaxation (collisions only, T = 1e4 K, n_e = 1e18 m^-3) from all neutral ground state\n");
    {
        const double T = 1.0e4, ne = 1.0e18;
        rate_matrix(t, T, ne, false, R);
        steady_state(R, ss);
        double N[N_STATES] = {0, 1, 0, 0, 0, 0, 0}, time = 0.0, dt = 1e-12;
        for (int s = 0; s < 400; ++s) {
            implicit_step(R, dt, N); time += dt; dt *= 1.1;
            if (s % 50 == 49) {
                double e = 0.0, sum = 0.0;
                for (int l = 1; l <= ION; ++l) { e = std::fmax(e, std::fabs(N[l] / ss[l] - 1.0)); sum += N[l]; }
                std::printf("  t = %9.3e s  x_ion = %10.4e  max rel. diff from steady state = %9.2e  sum N - 1 = %8.1e\n", time, N[ION], e, sum - 1.0);
            }
        }
        double e = 0.0;
        for (int l = 1; l <= ION; ++l) e = std::fmax(e, std::fabs(N[l] / ss[l] - 1.0));
        if (e > 1e-6) { ++fails; std::printf("  FAIL\n"); }
    }

    std::printf("\n4. with radiation (T_rad = 5777 K field): steady state and total frequencies per particle\n");
    std::printf("%9s %9s %11s %11s %13s %13s\n", "T [K]", "n_e[m-3]", "x_ion LTE", "x_ion ss", "Gm_ion [1/s]", "Gm_rec [1/s]");
    for (double T : {6000.0, 1.0e4, 2.0e4})
        for (double ne : {1.0e16, 1.0e18}) {
            rate_matrix(t, T, ne, true, R);
            steady_state(R, ss);
            lte_populations(T, ne, lte);
            double gion = 0.0, gn = 0.0, grec = 0.0;
            for (int l = 1; l <= N_BOUND; ++l) { gion += ss[l] * R[l][ION]; gn += ss[l]; grec += R[ION][l]; }
            gion /= gn;
            const double x = ss[ION];
            const bool ok = std::fabs(gion * (1.0 - x) / (grec * x) - 1.0) < 1e-6;   // steady state: ionisation = recombination
            fails += !ok;
            std::printf("%9.0f %9.1e %11.4e %11.4e %13.4e %13.4e %s\n", T, ne, lte[ION], x, gion, grec, ok ? "" : "FAIL");
        }

    // time unit: the empirical model has Gamma_rec = tau_IR (simulation units) at the reference state
    // T0 = 1e4 K, n_e0 = n0 (the reference electron density); the n-level model uses t0 [s] = tau_IR / Gamma_rec,ref
    {
        const double T0 = 1.0e4, ne0 = 1.0e16 * 1.0e6, tau = 1.0;
        rate_matrix(t, T0, ne0, true, R);
        double grec = 0.0;
        for (int l = 1; l <= N_BOUND; ++l) grec += R[ION][l];
        const double emp = 2.6e-19 / std::sqrt(T0 / 1.0e4) * ne0;   // SH21 empirical Gamma_rec [1/s] (n_e in m^-3)
        std::printf("\nreference state T0 = %.0f K, n_e0 = %.1e m^-3: Gamma_rec n-level = %.4e s^-1, empirical = %.4e s^-1\n",
                    T0, ne0, grec, emp);
        std::printf("time unit t0 = tau_IR/Gamma_rec,ref = %.4e s (tau_IR = %g)\n", tau / grec, tau);
    }

    std::printf("\n5. equilibrium for a given total density n_H: x_ion such that x = x_eq(T, n_e = x n_H)\n");
    std::printf("%9s %9s %5s %11s %11s\n", "T [K]", "n_H[m-3]", "rad", "x_ion", "|x_eq/x-1|");
    for (bool rad : {false, true})
        for (double T : {5000.0, 1.0e4, 2.0e4})
            for (double nH : {1.0e16, 1.0e20, 1.0e24}) {
                double p[N_STATES], q[N_STATES];
                equilibrium_at_nH(t, T, nH, rad, p);
                equilibrium_at_ne(t, T, p[ION]*nH, rad, q);
                double sum = 0.0;
                for (int l = 1; l <= ION; ++l) sum += p[l];
                const double e = std::fabs(q[ION]/p[ION] - 1.0);
                const bool ok = e < 1e-8 && std::fabs(sum - 1.0) < 1e-12;
                fails += !ok;
                std::printf("%9.0f %9.1e %5s %11.4e %11.2e %s\n", T, nH, rad ? "on" : "off", p[ION], e, ok ? "" : "FAIL");
            }

    std::printf("\n6. energy helpers: e^x E1(x) against std::expint; mean photoionisation excess (T_rad = 5777 K)\n"
                "   against PIP's fixed values; mean recombination electron energy\n");
    {
        double worst = 0.0;
        for (double x : {1e-4, 0.1, 0.5, 0.999, 1.0, 2.0, 10.0, 50.0, 300.0}) {
            // std::expint loses accuracy for large x (it returns 1/x at x = 300): asymptotic series there
            const double ref = x < 100.0 ? -std::expint(-x) * std::exp(x)
                                        : (1.0 - 1.0/x + 2.0/(x*x) - 6.0/(x*x*x) + 24.0/(x*x*x*x) - 120.0/(x*x*x*x*x)) / x;
            worst = std::fmax(worst, std::fabs(e1_scaled(x) / ref - 1.0));
        }
        const bool ok = worst < 1e-9;   // the reference series is truncated at 120/x^5
        fails += !ok;
        std::printf("   e1_scaled: max rel. error %.2e %s\n", worst, ok ? "" : "FAIL");
        const double pip[6] = {0, 14.08 - 13.6, 3.84 - 3.4, 1.91 - 1.51, 1.20 - 0.85, 0.85 - 0.54};
        std::printf("   level  excess [eV]  PIP [eV]   recombination KE [eV] at 5e3, 1e4, 2e4, 1e5 K (kT = 0.43, 0.86, 1.72, 8.6)\n");
        for (int l = 1; l <= N_BOUND; ++l)
            std::printf("   %5d  %10.4f  %8.2f   %8.4f %8.4f %8.4f %8.4f\n", l, photoionisation_excess_eV(l), pip[l],
                        recombination_energy_eV(l, 5e3), recombination_energy_eV(l, 1e4), recombination_energy_eV(l, 2e4),
                        recombination_energy_eV(l, 1e5));
        // cold limit: KE -> kT (1 - 1/x0 ...) ; check it is between 0 and kT at 1e4 K
        const double kT = K_B * 1e4 / EV;
        bool okk = true;
        for (int l = 1; l <= N_BOUND; ++l) okk = okk && recombination_energy_eV(l, 1e4) > 0.0 && recombination_energy_eV(l, 1e4) < kT;
        fails += !okk;
        std::printf("   0 < KE < kT at 1e4 K: %s\n", okk ? "yes" : "NO (FAIL)");
    }

    std::printf("\n%s (%d failures)\n", fails ? "FAILED" : "ALL PASSED", fails);
    return fails != 0;
}
