// SAMS's collisional n-level rate coefficients (nlevel::rate_matrix with radiation off) on a temperature grid
// log T = 3.6 .. 5.2 (step 0.002), at n_e = 1 m^-3: excitation, de-excitation and ionisation scale as n_e,
// three-body recombination as n_e^2, so these are the coefficients. Output sams_colrat.txt: log T, then R[a][b]
// (a -> b), a, b = 1..6, row by row. Usage: sams0d <hydrogen_atomic_rates.nc>   (see run.sh)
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


int main(int argc, char **argv)
{
    Tables t; int nc;
    if (nc_open(argv[1], NC_NOWRITE, &nc)) return 1;
    load(nc, "logT", t.grid_logT); load(nc, "collisional_excitation_rates", t.collisional_excitation_rates);
    load(nc, "collisional_ionisation_rates", t.collisional_ionisation_rates); load(nc, "radiative_recombination_rates", t.radiative_recombination_rates);
    load(nc, "radiative_excitation_rates", t.radiative_excitation_rates); load(nc, "radiative_de_excitation_rates", t.radiative_de_excitation_rates);
    load(nc, "radiative_ionisation_rates", t.radiative_ionisation_rates); nc_close(nc);
    FILE *o = std::fopen("sams_colrat.txt", "w");
    for (int it = 0; it <= 800; ++it) {
        const double lt = 3.6 + 0.002 * it; double R[N_STATES][N_STATES];
        rate_matrix(t, std::pow(10.0, lt), 1.0, false, R);   // collisional only, n_e = 1 m^-3
        std::fprintf(o, "%10.5f", lt);
        for (int a = 1; a <= ION; ++a) for (int b = 1; b <= ION; ++b) std::fprintf(o, " %.15e", R[a][b]);
        std::fprintf(o, "\n");
    }
    std::fclose(o); return 0;
}
