#!/usr/bin/env python3
"""0D relaxation of the collisional n-level model (5 levels + ion, no radiation) with each code's own rate
coefficients (pip_colrat.txt from PIP's get_col_ion_coeff, sams_colrat.txt from SAMS's nlevel::rate_matrix, both
at n_e = 1 m^-3 on log T = 3.6..5.2). Isochoric box of hydrogen density n_H; one temperature T for electrons, ions
and atoms; energy conserved: 3/2 k T n_H (1 + x_ion) + n_H sum_l x_l E_pot,l, E_pot = energy above the ground
state (ion: I_1, level l: I_1 - I_l), with each code's own ionisation energies."""
import numpy as np, sys
from scipy.integrate import solve_ivp
kB, h, me, eV = 1.380649e-23, 6.62607015e-34, 9.1093837015e-31, 1.602176634e-19
g = np.array([2, 8, 18, 32, 50, 1.0])
IONE = {"PIP": np.array([13.6, 3.4, 1.51, 0.85, 0.54, 0.0]),
        "SAMS": np.array([13.598433, 3.399608, 1.510937, 0.849902, 0.543937, 0.0])}
def load(fn):
    a = np.loadtxt(fn); K = a[:, 1:].reshape(-1, 6, 6)
    return a[:, 0], np.log(np.where(K > 0, K, 1e-300)), K > 0
TAB = {"PIP": load("pip_colrat.txt"), "SAMS": load("sams_colrat.txt")}
def coeff(code, T):
    lt, L, pos = TAB[code]; x = np.log10(T)
    i = min(max(int((x - lt[0]) / (lt[1] - lt[0])), 0), len(lt) - 2); w = (x - lt[i]) / (lt[i+1] - lt[i])
    return np.where(pos[i] & pos[i+1], np.exp(L[i]*(1-w) + L[i+1]*w), 0.0)
def rates(code, T, ne):
    R = coeff(code, T) * ne
    R[5, :5] *= ne                         # three-body recombination ~ n_e^2
    return R
def temperature(code, x, nH, E):
    Ep = np.r_[IONE[code][0] - IONE[code][:5], IONE[code][0]] * eV
    return (E/nH - x @ Ep) / (1.5 * kB * (1.0 + x[5]))
def energy(code, x, nH, T):
    Ep = np.r_[IONE[code][0] - IONE[code][:5], IONE[code][0]] * eV
    return nH * (1.5 * kB * T * (1.0 + x[5]) + x @ Ep)
def lte(code, T, nH):
    I = IONE[code]; phi = lambda l: g[l]/2.0 * (h*h/(2*np.pi*me*kB*T))**1.5 * np.exp(I[l]*eV/(kB*T))
    S = sum(phi(l) for l in range(5))      # x_n / (n_e x_ion) summed over levels; n_e = x_ion n_H
    xi = (-1 + np.sqrt(1 + 4*nH*S)) / (2*nH*S)      # x_ion + n_H S x_ion^2 = 1
    return np.array([nH*xi*xi*phi(l) for l in range(5)] + [xi])
def run(code, x0, T0, nH, tmax):
    E = energy(code, x0, nH, T0)
    def f(t, x):
        T = temperature(code, x, nH, E); R = rates(code, T, max(x[5], 1e-30)*nH)
        return R.T @ x - x * R.sum(axis=1)
    s = solve_ivp(f, (0, tmax), x0, method="LSODA", rtol=1e-7, atol=1e-14, dense_output=True)
    return s, E
cases = [("neutral ground (ion seed 1e-6), T = 2e4 K", np.array([1-1e-6, 0, 0, 0, 0, 1e-6]), 2.0e4),
         ("ionised (neutral seed 1e-6), T = 6e3 K", np.array([1e-6, 0, 0, 0, 0, 1-1e-6]), 6.0e3),
         ("LTE at 1e4 K, then T = 1.5e4 K", None, 1.5e4)]
for nH in [1e22, 1e18]:
    for name, x0, T0 in cases:
        if x0 is None: x0 = lte("SAMS", 1e4, nH)
        tmax = 1e3 * 1e22/nH
        print(f"\n=== n_H = {nH:.0e} m^-3, {name}")
        print(f"{'t [s]':>10} | {'x_ion SAMS':>11} {'x_ion PIP':>11} {'rel':>8} | {'T SAMS':>9} {'T PIP':>9} | {'n2/n1 SAMS':>11} {'n2/n1 PIP':>11}")
        sol = {c: run(c, x0, T0, nH, tmax) for c in ("SAMS", "PIP")}
        for t in np.r_[0, np.logspace(np.log10(tmax)-12, np.log10(tmax), 25)]:
            row = {}
            for c, (s, E) in sol.items():
                x = s.sol(t); row[c] = (x[5], temperature(c, x, nH, E), x[1]/max(x[0], 1e-300))
            print(f"{t:10.2e} | {row['SAMS'][0]:11.4e} {row['PIP'][0]:11.4e} {row['PIP'][0]/max(row['SAMS'][0],1e-300)-1:+8.1e} | "
                  f"{row['SAMS'][1]:9.1f} {row['PIP'][1]:9.1f} | {row['SAMS'][2]:11.3e} {row['PIP'][2]:11.3e}")
        for c, (s, E) in sol.items():
            x = s.y[:, -1]; T = temperature(c, x, nH, E); L = lte(c, T, nH)
            print(f"  {c:4s} final: T {T:.1f} K, x_ion {x[5]:.5e} (LTE at that T {L[5]:.5e}), "
                  f"max |x_l/LTE - 1| {np.max(np.abs(x/L - 1)):.1e}, energy drift {energy(c, x, nH, T)/E - 1:+.1e}")
