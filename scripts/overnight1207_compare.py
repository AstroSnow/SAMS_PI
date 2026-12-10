#!/usr/bin/env python3
"""
Summary of the overnight runs of 7-8 Dec 2026 (runs/overnight_20261207): SAMS against PIP for the n-level current
sheet (nl: collisional rates, nlrad: with radiative rates), and SAMS nlrad with the new against the old Gaunt factors.
Sheet values are means over 0 < x < 0.2; the front is the steepest drop of the plasma density beyond x = 0.05.
usage: python3 scripts/overnight1207_compare.py [SAMS run directory]
  (default: runs/overnight_20261207; e.g. runs/sams_boltz_20261208 for the rerun after the interpolation fix.
  PIP and test D are read from runs/overnight_20261207; set PIP_DIR to read PIP from elsewhere, e.g.
  PIP_DIR=runs/pip_ref_92ab4aa for the references with the level-energy fixes.)
"""
import os, sys, glob
import numpy as np
from collonly_compare import load_pip, load_sams

Q = "/home/snow/Documents/SAMS/TwoFluidWIP/runs/overnight_20261207"
QS = sys.argv[1] if len(sys.argv) > 1 else Q
QP = os.environ.get("PIP_DIR", Q)


def sams(name, k, d=None):
    p = f"{d or QS}/sams_{name}/SAMS_testdata/diagnostics_{k:05d}_rank0.h5"
    return load_sams(p) if os.path.exists(p) else None


def pip(name, k):
    p = f"{QP}/pip_{name}/out/t{k:04d}.h5"
    return load_pip(p) if os.path.exists(p) else None


def front(D):
    g = np.gradient(D["rho_p"], D["x"]); g[D["x"] < 0.05] = 0.0
    return D["x"][np.argmin(g)]


def sheet(D):
    m = (D["x"] > 0) & (D["x"] < 0.2); xi = D["rho_p"] / (D["rho_p"] + D["rho_n"])
    return D["T_p"][m].mean(), D["rho_n"][m].mean(), xi[m].mean(), front(D)


def row(label, D):
    if D is None:
        print(f"  {label:34s} (missing)"); return None
    v = sheet(D)
    print(f"  {label:34s} t={D['time']:7.2f}  T_p {v[0]:.4f}  rho_n {v[1]:.5f}  xi {v[2]:.4f}  front {v[3]:.3f}")
    return v


def pair(case, k, label):
    print(f"== {case}, {label}")
    s = row("SAMS", sams(case, k)); p = row("PIP", pip(case, k))
    if s and p:
        print(f"  {'SAMS/PIP - 1':34s}            T_p {s[0]/p[0]-1:+.3f}  rho_n {s[1]/p[1]-1:+.3f}  xi {s[2]/p[2]-1:+.4f}  front {s[3]-p[3]:+.3f}")


print("A  n-level, collisional rates, t = 10: resolution")
for dx in ("004", "002", "001"):
    pair(f"nl_t10_dx{dx}", 10, f"dx 0.{dx[1:]}")
print("\nB  n-level with radiative rates, t = 10")
for dx in ("004", "002"):
    pair(f"nlrad_t10_dx{dx}", 10, f"dx 0.{dx[1:]}")
print("\nC  t = 100, dx 0.04: evolution")
for case in ("nl_t100_dx004", "nlrad_t100_dx004"):
    for k in range(1, 11):
        pair(case, k, f"snapshot {k}")
print("\nD  SAMS nlrad, t = 10, dx 0.02: new against old Gaunt factors")
row("new Gaunt factors", sams("nlrad_t10_dx002", 10, Q))
row("old Gaunt factors", sams("nlrad_t10_dx002_oldgaunt", 10, Q))
if QS != Q:
    row("new Gaunt, new interpolation", sams("nlrad_t10_dx002", 10))
