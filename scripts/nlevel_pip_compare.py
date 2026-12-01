#!/usr/bin/env python3
"""Compare a SAMS and a PIP n-level run of the Snow & Hillier (2021) current sheet.

Usage: scripts/nlevel_pip_compare.py <PIP run dir> <SAMS run dir> <snapshots, e.g. 1,5,10>

Paths are relative to runs/. For each snapshot it prints two kinds of output.

Sheet and far-field averages, for each code:
  - the plasma sub-shock front;
  - the ion fraction;
  - the plasma and neutral temperatures;
  - the neutral fraction in n = 2.

Relative L1 differences between the codes over x <= 20 for rho_p, rho_n, T_p, T_n, B_y, the ion fraction and f2.

PIP's level populations are nexcite1..6, in simulation densities. SAMS's are level_1..5, as fractions of the
neutrals.
"""
import sys, glob, numpy as np, h5py
sys.path.insert(0, "/home/snow/Documents/SAMS/TwoFluidWIP/scripts")
from collonly_compare import load_pip, load_sams
R = "/home/snow/Documents/SAMS/TwoFluidWIP/runs"
pipd, samsd = sys.argv[1], sys.argv[2]
snaps = [int(a) for a in sys.argv[3].split(",")]

def pip_f2(path):
    f = h5py.File(path, "r"); g = lambda k: np.array(f[k]).ravel()[1:-1]
    N = np.array([g(f"nexcite{i}") for i in range(1, 7)])
    return N[1] / N[:5].sum(axis=0)

def sams_f2(path):
    fs = sorted((h5py.File(p) for p in glob.glob(path.replace("_rank0.h5", "_rank*.h5"))),
                key=lambda f: float(np.array(f["MeshCC/x"])[0]))
    return np.concatenate([np.array(f["level_2"]).mean(axis=(1, 2)) for f in fs])

def rel(a, b, xa, xb, xmax=20.0):
    m = xa <= xmax; bi = np.interp(xa[m], xb, b)
    return np.abs(a[m] - bi).sum() / np.abs(bi).sum()

def front(D):   # plasma sub-shock: steepest drop of rho_p beyond x = 0.05
    g = np.gradient(D["rho_p"], D["x"]); g[D["x"] < 0.05] = 0
    return D["x"][np.argmin(g)]

for k in snaps:
    pp = f"{R}/{pipd}/out/t{k:04d}.h5"; sp = f"{R}/{samsd}/SAMS_testdata/diagnostics_{k:05d}_rank0.h5"
    P, S = load_pip(pp), load_sams(sp)
    P["f2"], S["f2"] = pip_f2(pp), sams_f2(sp)
    for D in (P, S): D["xi"] = D["rho_p"] / (D["rho_p"] + D["rho_n"])
    print(f"t = {S['time']:.2f} (PIP {P['time']:.2f})")
    for lab, D in (("SAMS", S), ("PIP ", P)):
        sh, far = D["x"] < 0.2, D["x"] > 100
        print(f"  {lab} front {front(D):6.3f}  x<0.2: xi {D['xi'][sh].mean():.4f} T_p {D['T_p'][sh].mean():.4f} "
              f"T_n {D['T_n'][sh].mean():.4f} f2 {D['f2'][sh].mean():.3e} | far: xi {D['xi'][far].mean():.5f} "
              f"T_p {D['T_p'][far].mean():.6f} f2 {D['f2'][far].mean():.3e}")
    print("  L1 (x<=20) SAMS vs PIP: " + "  ".join(
        f"{f} {rel(S[f], P[f], S['x'], P['x']):.1e}" for f in ["rho_p", "rho_n", "T_p", "T_n", "by", "xi", "f2"]))
