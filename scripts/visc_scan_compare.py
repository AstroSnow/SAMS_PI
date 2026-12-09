#!/usr/bin/env python3
"""
Shock-viscosity sensitivity of the SAMS n-level current sheet (runs/visc_20261209): nl, t = 10, dx = 0.04,
SAMS at several (visc1, visc2) against PIP (no explicit viscosity). Baseline SAMS (0.1, 1.0) is
runs/sams_boltz_20261208/sams_nl_t10_dx004, PIP is runs/overnight_20261207/pip_nl_t10_dx004.
Sheet values are means over 0 < x < 0.2 (as overnight1207_compare.py); the front is the steepest drop of the plasma
density beyond x = 0.05. E_th is the thermal energy p/(gamma-1) integrated over 0 < x < 2 (per unit area), for
plasma and neutrals, and the total over both fluids.
usage: python3 scripts/visc_scan_compare.py [--plot out.png]
"""
import os, sys
import numpy as np
from collonly_compare import load_pip, load_sams, G

R = "/home/snow/Documents/SAMS/TwoFluidWIP/runs"
CASES = [("PIP", None, f"{R}/overnight_20261207/pip_nl_t10_dx004"),
         ("SAMS 0.1 / 1.0 (default)", "", f"{R}/sams_boltz_20261208/sams_nl_t10_dx004"),
         ("SAMS 0.05 / 0.5", "", f"{R}/visc_20261209/sams_v005_05"),
         ("SAMS 0.1 / 0.5", "", f"{R}/visc_20261209/sams_v01_05"),
         ("SAMS 0.0 / 1.0", "", f"{R}/visc_20261209/sams_v0_1"),
         ("SAMS 0.2 / 2.0", "", f"{R}/visc_20261209/sams_v02_2")]


def load(kind, d, k):
    p = f"{d}/out/t{k:04d}.h5" if kind is None else f"{d}/SAMS_testdata/diagnostics_{k:05d}_rank0.h5"
    return (load_pip(p) if kind is None else load_sams(p)) if os.path.exists(p) else None


def values(D):
    x = D["x"]; m = (x > 0) & (x < 0.2); w = (x > 0) & (x < 2.0); dx = x[1] - x[0]
    g = np.gradient(D["rho_p"], x); g[x < 0.05] = 0.0
    eth = [np.sum(D["pr_" + s][w]) * dx / (G - 1) for s in ("p", "n")]
    return dict(T_p=D["T_p"][m].mean(), T_n=D["T_n"][m].mean(), rho_n=D["rho_n"][m].mean(),
                front=x[np.argmin(g)], Ep=eth[0], En=eth[1], E=eth[0] + eth[1])


for k in (2, 5, 10):
    print(f"== snapshot {k}")
    ref = None
    for label, kind, d in CASES:
        D = load(kind, d, k)
        if D is None:
            print(f"  {label:26s} (missing)"); continue
        v = values(D); ref = ref or v
        rel = "" if v is ref else (f"   vs PIP: T_p {v['T_p']/ref['T_p']-1:+.3f} rho_n {v['rho_n']/ref['rho_n']-1:+.3f}"
                                   f" front {v['front']-ref['front']:+.3f} E_th {v['E']/ref['E']-1:+.4f}")
        print(f"  {label:26s} t={D['time']:6.2f} T_p {v['T_p']:.4f} T_n {v['T_n']:.4f} rho_n {v['rho_n']:.5f}"
              f" front {v['front']:.3f} E_th p {v['Ep']:.4f} n {v['En']:.4f}{rel}")

if "--plot" in sys.argv:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    for label, kind, d in CASES:
        D = load(kind, d, 10)
        if D is None: continue
        st = dict(color="k", lw=2) if kind is None else dict(lw=1.2)
        for a, key in zip(ax, ("T_p", "T_n", "rho_n")):
            a.plot(D["x"], D[key], label=label, **st)
    for a, key in zip(ax, ("T_p", "T_n", "rho_n")):
        a.set_xlim(0, 1.2); a.set_xlabel("x"); a.set_title(f"{key}, t = 10")
    ax[0].legend(fontsize=8); fig.tight_layout(); fig.savefig(sys.argv[sys.argv.index("--plot") + 1], dpi=120)
