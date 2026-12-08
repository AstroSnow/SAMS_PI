#ifndef TWOFLUID_NLEVEL_RATES_H
#define TWOFLUID_NLEVEL_RATES_H

/*
 * n-level hydrogen model: transition rates between the 5 bound levels and the continuum.
 *
 * States are numbered 1..5 (bound levels n = 1..5) and 6 (the ion, H+); index 0 is unused, matching
 * the level_populations / level_rates arrays. rates[i][j] is the rate of i -> j PER PARTICLE in state i,
 * in s^-1, so that dN_j/dt = sum_i N_i rates[i][j] - N_j sum_k rates[j][k].
 *
 * From the tables of sams_atomic_rates (data/hydrogen_atomic_rates.nc, SI units):
 *   q_lu(T)   collisional excitation rate coefficient l -> u               [m^3 s^-1]
 *   S_l(T)    collisional ionisation rate coefficient l -> ion (Johnson)  [m^3 s^-1]
 *   RR_l(T)   radiative recombination integral 4 pi int a/(h nu) (2 h nu^3/c^2 + J) e^{-h nu/kT} dnu
 *             (without the LTE ratio, which depends on n_e)                [s^-1]
 *   P_l       photoionisation rate in the radiation field T_rad             [s^-1]
 *   B_lu J, (A + B J)_ul  radiative excitation / de-excitation in T_rad     [s^-1]
 * Rates per particle:
 *   l -> u (collisional)   n_e q_lu
 *   u -> l (collisional)   n_e q_lu (g_l/g_u) exp(+dE_lu/kT)              (detailed balance)
 *   l -> ion               n_e S_l  (+ P_l with radiation)
 *   ion -> l               n_e Phi_l n_e S_l (three-body)  (+ n_e Phi_l RR_l, radiative, with radiation)
 *   with the Saha factor Phi_l = (n_l/(n_e n_ion))_LTE = g_l/(2 g_ion) (h^2/(2 pi m_e k T))^{3/2} exp(I_l/kT).
 * With collisions only, the steady state of these rates is the Saha-Boltzmann (LTE) distribution.
 * Products of large and small exponentials (Phi_l contains e^{+I/kT}, S_l and RR_l about e^{-I/kT}) are
 * formed from logarithms, so they neither overflow nor underflow at low temperature.
 */

#include <cmath>

namespace TWOFLUID
{
namespace nlevel
{
    constexpr int N_BOUND = 5;          // bound levels n = 1..5
    constexpr int ION = N_BOUND + 1;    // index of the ion (continuum) state
    constexpr int N_STATES = ION + 1;   // array size (index 0 unused)

    // Ionisation energies of the bound levels [eV] (NIST, as in sams_atomic_rates) and statistical weights
    constexpr double E_ION_EV[N_STATES] = {0.0, 13.598433, 3.399608, 1.510937, 0.849902, 0.543937, 0.0};
    constexpr double G_LEVEL[N_STATES] = {0.0, 2.0, 8.0, 18.0, 32.0, 50.0, 1.0};

    // SI constants
    constexpr double K_B = 1.380649e-23;       // J K^-1
    constexpr double H_PL = 6.62607015e-34;    // J s
    constexpr double M_ELEC = 9.1093837015e-31;   // kg
    constexpr double EV = 1.602176634e-19;     // J
    constexpr double PI_C = 3.14159265358979323846;
    constexpr double LN10 = 2.302585092994046;
    // Temperature of the radiation field of the radiative tables (sams_atomic_rates T_RAD); must match the table
    constexpr double T_RAD = 5777.0;

    // log10 of a tabulated rate at log10(T), linear in log10 between table points (the tables are
    // smooth in log space). Returns -HUGE for a zero entry.
    template<typename T_grid, typename T_get>
    inline double log10_table(const T_grid &grid_logT, double logT, T_get value)
    {
        const auto lb = grid_logT.getLowerBound(0), ub = grid_logT.getUpperBound(0);
        auto i0 = lb;
        if (logT <= grid_logT(lb)) i0 = lb;
        else if (logT >= grid_logT(ub)) i0 = ub - 1;
        else { for (auto i = lb; i < ub; ++i) if (grid_logT(i) <= logT && logT < grid_logT(i + 1)) { i0 = i; break; } }
        double t = (logT - grid_logT(i0)) / (grid_logT(i0 + 1) - grid_logT(i0));
        t = std::fmin(std::fmax(t, 0.0), 1.0);   // no extrapolation beyond the table
        const double v0 = value(i0), v1 = value(i0 + 1);
        if (v0 <= 0.0 || v1 <= 0.0) return -HUGE_VAL;
        return std::log10(v0) + (std::log10(v1) - std::log10(v0)) * t;
    }

    // As log10_table, for a coefficient that contains the Boltzmann factor exp(-E/kT) (E [J]): collisional excitation
    // (E = I_l - I_u), collisional ionisation and radiative recombination (E = I_l). log10 of such a rate is about
    // -E/(kT ln 10), which is not linear in log T, so plain interpolation in log T undershoots between the table
    // points: by up to ~4% for ground-state ionisation on the 0.06-dex grid (3.3% for its radiative recombination at
    // 1e4 K). Here log10(value) + E/(kT ln 10), which varies slowly, is interpolated and the factor applied exactly.
    template<typename T_grid, typename T_get>
    inline double log10_table_boltz(const T_grid &grid_logT, double logT, double E, T_get value)
    {
        const auto lb = grid_logT.getLowerBound(0), ub = grid_logT.getUpperBound(0);
        auto i0 = lb;
        if (logT <= grid_logT(lb)) i0 = lb;
        else if (logT >= grid_logT(ub)) i0 = ub - 1;
        else { for (auto i = lb; i < ub; ++i) if (grid_logT(i) <= logT && logT < grid_logT(i + 1)) { i0 = i; break; } }
        double t = (logT - grid_logT(i0)) / (grid_logT(i0 + 1) - grid_logT(i0));
        t = std::fmin(std::fmax(t, 0.0), 1.0);   // the slowly varying part is not extrapolated beyond the table
        const double v0 = value(i0), v1 = value(i0 + 1);
        if (v0 <= 0.0 || v1 <= 0.0) return -HUGE_VAL;
        const double b = E / (K_B * LN10);    // log10 of the Boltzmann factor is -b / T
        const double f0 = std::log10(v0) + b / std::pow(10.0, grid_logT(i0));
        const double f1 = std::log10(v1) + b / std::pow(10.0, grid_logT(i0 + 1));
        return f0 + (f1 - f0) * t - b / std::pow(10.0, logT);
    }

    inline double pow10_safe(double x) { return x < -300.0 ? 0.0 : (x > 300.0 ? 1.0e300 : std::pow(10.0, x)); }

    // log10 of the Saha factor Phi_l [m^3] at temperature T [K]
    inline double log10_saha(int l, double T)
    {
        const double kT = K_B * T;
        return std::log10(G_LEVEL[l] / (2.0 * G_LEVEL[ION]))
             + 1.5 * std::log10(H_PL * H_PL / (2.0 * PI_C * M_ELEC * kT))
             + E_ION_EV[l] * EV / kT / LN10;
    }

    /*
     * Fill rates[i][j] (s^-1 per particle in state i) at electron temperature T [K] and electron density
     * n_e [m^-3]. ps: data_two_fluid_source with the tables loaded (level_offset: level number of index 0).
     * radiation: include the radiative rates (photo-excitation, -de-excitation, -ionisation, radiative
     * recombination) of the T_rad radiation field of the tables.
     */
    // Optional outputs: Rcol, the collisional part of rates (the transitions that exchange energy with the
    // electrons); rr[l], the radiative recombination rate per ion into level l (included in rates[ION][l]).
    template<typename T_ps>
    inline void rate_matrix(const T_ps &ps, double T, double n_e, bool radiation, double rates[N_STATES][N_STATES],
                            double (*Rcol)[N_STATES] = nullptr, double *rr = nullptr)
    {
        for (int i = 0; i < N_STATES; ++i) for (int j = 0; j < N_STATES; ++j) rates[i][j] = 0.0;
        const double logT = std::log10(T), kT = K_B * T, log_ne = std::log10(n_e);
        const int off = ps.level_offset;
        for (int l = 1; l <= N_BOUND; ++l) {
            for (int u = l + 1; u <= N_BOUND; ++u) {
                const double dE = (E_ION_EV[l] - E_ION_EV[u]) * EV;
                const double lq = log10_table_boltz(ps.grid_logT, logT, dE, [&](auto it) { return ps.collisional_excitation_rates(it, l - off, u - off); });
                rates[l][u] = pow10_safe(log_ne + lq);
                rates[u][l] = pow10_safe(log_ne + lq + std::log10(G_LEVEL[l] / G_LEVEL[u]) + dE / kT / LN10);
                if (Rcol) { Rcol[l][u] = rates[l][u]; Rcol[u][l] = rates[u][l]; }
                if (radiation) {
                    rates[l][u] += ps.radiative_excitation_rates(l - off, u - off);
                    rates[u][l] += ps.radiative_de_excitation_rates(l - off, u - off);
                }
            }
            const double lS = log10_table_boltz(ps.grid_logT, logT, E_ION_EV[l] * EV, [&](auto it) { return ps.collisional_ionisation_rates(it, l - off); });
            const double lphi = log10_saha(l, T);
            rates[l][ION] = pow10_safe(log_ne + lS);
            rates[ION][l] = pow10_safe(2.0 * log_ne + lphi + lS);                 // three-body
            if (Rcol) { Rcol[l][ION] = rates[l][ION]; Rcol[ION][l] = rates[ION][l]; }
            if (rr) rr[l] = 0.0;
            if (radiation) {
                const double lRR = log10_table_boltz(ps.grid_logT, logT, E_ION_EV[l] * EV, [&](auto it) { return ps.radiative_recombination_rates(it, l - off); });
                rates[l][ION] += ps.radiative_ionisation_rates(l - off);
                const double r = pow10_safe(log_ne + lphi + lRR);                   // radiative
                rates[ION][l] += r;
                if (rr) rr[l] = r;
            }
        }
        if (Rcol) {   // zero the rest (the caller's array)
            for (int i = 0; i < N_STATES; ++i) for (int j = 0; j < N_STATES; ++j)
                if (i == 0 || j == 0 || i == j) Rcol[i][j] = 0.0;
        }
    }

    // e^x E_1(x) for x > 0 (E_1 the exponential integral): series for x < 1, continued fraction (modified Lentz)
    // otherwise. Scaled so that it neither under- nor overflows for the large arguments of cold plasma.
    inline double e1_scaled(double x)
    {
        if (x < 1.0) {
            double sum = 0.0, term = 1.0;
            for (int k = 1; k < 100; ++k) {
                term *= -x / k;
                const double add = -term / k;
                sum += add;
                if (std::fabs(add) < 1e-17 * std::fabs(sum)) break;
            }
            return std::exp(x) * (-0.57721566490153286 - std::log(x) + sum);
        }
        // E_1(x) = e^{-x} / (x + 1/(1 + 1/(x + 2/(1 + 2/(x + ...))))) : standard continued fraction
        const double tiny = 1e-300;
        double b = x + 1.0, c = 1.0 / tiny, d = 1.0 / b, h = d;
        for (int i = 1; i < 1000; ++i) {
            const double a = -static_cast<double>(i) * i;
            b += 2.0;
            d = 1.0 / (a * d + b);
            c = b + a / c;
            const double del = c * d;
            h *= del;
            if (std::fabs(del - 1.0) < 1e-16) break;
        }
        return h;
    }

    // Mean energy [eV] given to the electrons per photoionisation from level l in the Planck field T_RAD: the
    // photon energy above the threshold, <h nu - I_l>, with the Kramers cross-section (a ~ nu^-3) of the tables:
    //     P_l ~ sum_{k>=1} E1(k x),  heating ~ sum_{k>=1} [ (kT_rad/k) e^{-k x} - I_l E1(k x) ],  x = I_l / kT_rad.
    // (The cross-section scale cancels in the ratio.)
    inline double photoionisation_excess_eV(int l, double T_rad = T_RAD)
    {
        const double kTr = K_B * T_rad / EV, I = E_ION_EV[l], x = I / kTr;
        double num = 0.0, den = 0.0;
        for (int k = 1; k < 10000; ++k) {
            const double w = std::exp(-(k - 1) * x);   // relative to the k = 1 factor e^{-x}
            const double e1s = e1_scaled(k * x);
            const double dnum = w * (kTr / k - I * e1s), dden = w * e1s;
            num += dnum; den += dden;
            if (dden < 1e-16 * den) break;
        }
        return num / den;
    }

    // Mean kinetic energy [eV] of the electron captured in a radiative recombination into level l at electron
    // temperature T [K], with the stimulated recombination of the field T_RAD (as the radiative_recombination table):
    //     rate ~ sum_{k>=0} E1(a_k x0),  energy ~ sum_{k>=0} [ (kT/a_k) e^{-a_k x0} - I_l E1(a_k x0) ],
    //     a_k = 1 + k T/T_rad,  x0 = I_l / kT.  This is the energy the electrons lose (the photon also carries I_l,
    //     which was taken from them at ionisation).
    inline double recombination_energy_eV(int l, double T, double T_rad = T_RAD)
    {
        const double kT = K_B * T / EV, I = E_ION_EV[l], x0 = I / kT, xr = I / (K_B * T_rad / EV);
        double num = 0.0, den = 0.0;
        for (int k = 0; k < 100000; ++k) {
            const double a = 1.0 + k * T / T_rad;
            const double w = std::exp(-k * xr);          // e^{-(a_k - 1) x0}, relative to the k = 0 factor e^{-x0}
            const double e1s = e1_scaled(a * x0);
            const double dnum = w * (kT / a - I * e1s), dden = w * e1s;
            num += dnum; den += dden;
            if (dden < 1e-16 * den) break;
        }
        return num / den;
    }

    // Saha-Boltzmann (LTE) populations at T [K], n_e [m^-3], as fractions of all hydrogen (bound + ion)
    inline void lte_populations(double T, double n_e, double pop[N_STATES])
    {
        double sum = 0.0;
        pop[0] = 0.0;
        pop[ION] = 1.0;
        for (int l = 1; l <= N_BOUND; ++l) pop[l] = pow10_safe(std::log10(n_e) + log10_saha(l, T));   // n_l / n_ion
        for (int l = 1; l <= ION; ++l) sum += pop[l];
        for (int l = 1; l <= ION; ++l) pop[l] /= sum;
    }

    // Steady state of the rate matrix (fractions summing to 1), by Gaussian elimination with partial pivoting
    // of sum_i N_i (rates[i][j] - delta_ij sum_k rates[j][k]) = 0 with one equation replaced by sum N = 1.
    inline void steady_state(const double rates[N_STATES][N_STATES], double pop[N_STATES])
    {
        constexpr int n = ION;
        double A[n][n + 1];
        for (int j = 0; j < n; ++j) {
            for (int i = 0; i < n; ++i) A[j][i] = rates[i + 1][j + 1];
            double out = 0.0;
            for (int k = 1; k <= ION; ++k) out += rates[j + 1][k];
            A[j][j] -= out;
            A[j][n] = 0.0;
        }
        for (int i = 0; i < n; ++i) A[n - 1][i] = 1.0;
        A[n - 1][n] = 1.0;
        for (int c = 0; c < n; ++c) {
            int p = c;
            for (int r = c + 1; r < n; ++r) if (std::fabs(A[r][c]) > std::fabs(A[p][c])) p = r;
            for (int k = 0; k <= n; ++k) std::swap(A[c][k], A[p][k]);
            for (int r = 0; r < n; ++r) {
                if (r == c || A[c][c] == 0.0) continue;
                const double f = A[r][c] / A[c][c];
                for (int k = c; k <= n; ++k) A[r][k] -= f * A[c][k];
            }
        }
        pop[0] = 0.0;
        for (int i = 0; i < n; ++i) pop[i + 1] = A[i][i] != 0.0 ? A[i][n] / A[i][i] : 0.0;
    }

    // Statistical (ionisation and excitation) equilibrium at T [K] and electron density n_e [m^-3]: the steady
    // state of the rate matrix, as fractions of all hydrogen (pop[1..5] bound levels, pop[ION] the ion fraction)
    template<typename T_ps>
    inline void equilibrium_at_ne(const T_ps &ps, double T, double n_e, bool radiation, double pop[N_STATES])
    {
        double R[N_STATES][N_STATES];
        rate_matrix(ps, T, n_e, radiation, R);
        steady_state(R, pop);
    }

    // The same equilibrium for a given total hydrogen density n_H [m^-3] (bound + ion), with n_e = x n_H
    // self-consistent: bisection in log x on f(x) = x_eq(T, x n_H) - x, which is positive as x -> 0 (every
    // rate into the ion is ~n_e, every rate out ~n_e^2 or n_e) and negative at x = 1
    template<typename T_ps>
    inline void equilibrium_at_nH(const T_ps &ps, double T, double n_H, bool radiation, double pop[N_STATES])
    {
        double lo = -40.0, hi = 0.0;   // log10 x
        for (int it = 0; it < 200 && hi - lo > 1e-14; ++it) {
            const double mid = 0.5*(lo + hi);
            equilibrium_at_ne(ps, T, n_H*std::pow(10.0, mid), radiation, pop);
            if (pop[ION] > std::pow(10.0, mid)) lo = mid; else hi = mid;
        }
        equilibrium_at_ne(ps, T, n_H*std::pow(10.0, 0.5*(lo + hi)), radiation, pop);
    }
} // namespace nlevel
} // namespace TWOFLUID

#endif // TWOFLUID_NLEVEL_RATES_H
