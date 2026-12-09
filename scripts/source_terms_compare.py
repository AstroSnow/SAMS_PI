#!/usr/bin/env python3
"""
Two-fluid source terms of the n-level current sheet (nl, dx = 0.04), SAMS against PIP, evaluated from snapshots.
Rates (energy per unit volume and time, simulation units), per cell:
  drift       v_D = v_p - v_n (x and y components; SAMS vertex velocities averaged to the cells)
  friction    Q_col = ac rho_p rho_n |v_D|^2            (collisional frictional heating, both fluids together)
  IR friction Q_ir  = (Gamma_ion rho_n + Gamma_rec rho_p) |v_D|^2 / 2
  exchange    Q_te  = ac rho_p rho_n (T_n/gamma - T_p/gamma)/(gamma - 1)   (to the plasma)
  ion_loss    the codes' own output (SAMS: energy gain rate of the level transitions; PIP: its ion_loss array)
Integrals over the sheet 0 < x < 0.2 and over 0 < x < 2 (per unit area) at t = 2, 5, 10.
usage: python3 scripts/source_terms_compare.py [SAMS run dir] [--plot out.png]
  (default SAMS run: runs/sams_boltz_20261208/sams_nl_t10_dx004; PIP: runs/overnight_20261207/pip_nl_t10_dx004)
"""
import os, sys, glob, re
import numpy as np, h5py
from collonly_compare import G

R = "/home/snow/Documents/SAMS/TwoFluidWIP/runs"
args = [a for a in sys.argv[1:] if not a.startswith("--") and not a.endswith(".png")]
SD = args[0] if args else f"{R}/sams_boltz_20261208/sams_nl_t10_dx004"
PD = f"{R}/overnight_20261207/pip_nl_t10_dx004"


def pip(k):
    f = h5py.File(f"{PD}/out/t{k:04d}.h5", "r"); g = lambda n: np.array(f[n]).ravel()[1:-1]
    o = {"time": float(np.array(f["time"]).ravel()[0]), "x": g("xgrid")}
    for s in ("p", "n"):
        rho = g("ro_" + s); v = [g(m + "_" + s) / rho for m in ("mx", "my", "mz")]
        mag = 0.5 * (g("bx") ** 2 + g("by") ** 2 + g("bz") ** 2) if s == "p" else 0.0
        pr = (G - 1) * (g("en_" + s) - 0.5 * rho * sum(c ** 2 for c in v) - mag)
        o.update({"rho_" + s: rho, "v_" + s: v, "T_" + s: (0.5 if s == "p" else 1.0) * G * pr / rho})
    o.update(ac=g("ac"), gion=g("ion"), grec=g("rec"), ion_loss=g("ion_loss"))
    return o


def sams(k):
    fs = sorted(glob.glob(f"{SD}/SAMS_testdata/diagnostics_{k:05d}_rank*.h5"))
    fs = [h5py.File(p, "r") for p in fs]; fs.sort(key=lambda f: float(np.array(f["MeshCC/x"])[0]))
    m = lambda n: np.concatenate([np.array(f[n]).mean(axis=(1, 2)) for f in fs])
    o = {"time": float(fs[0].attrs["time"]), "x": np.concatenate([np.array(f["MeshCC/x"]) for f in fs])}
    for s, sfx in (("p", ""), ("n", "_n")):
        rho = m("rho" + sfx); e = m("energy_ion" if s == "p" else "energy_n")
        v = []
        for c in ("vx", "vy", "vz"):
            vv = m(c + sfx)                                   # vertices 1..nx (x = x_c + dx/2)
            v0 = 0.0 if c == "vx" else vv[0]                  # vertex at x = 0: v_x = 0, v_y/v_z even
            v.append(0.5 * (np.concatenate([[v0], vv[:-1]]) + vv))
        o.update({"rho_" + s: rho, "v_" + s: v, "T_" + s: (0.5 if s == "p" else 1.0) * G * (G - 1) * e})
    o.update(ac=m("ac"), gion=m("gm_ion"), grec=m("gm_rec"), ion_loss=m("ion_loss"))
    return o


def rates(D):
    vd = [a - b for a, b in zip(D["v_p"], D["v_n"])]; vd2 = sum(c ** 2 for c in vd)
    rp, rn = D["rho_p"], D["rho_n"]
    return dict(vdx=vd[0], vdy=vd[1], Qcol=D["ac"] * rp * rn * vd2,
                Qir=0.5 * (D["gion"] * rn + D["grec"] * rp) * vd2,
                Qte=D["ac"] * rp * rn * (D["T_n"] / G - D["T_p"] / G) / (G - 1), ion_loss=D["ion_loss"], ac=D["ac"],
                ion=D["gion"] * rn, rec=D["grec"] * rp)


for k in (2, 5, 10):
    print(f"== t = {k}")
    for lo, hi in ((0.0, 0.2), (0.0, 2.0)):
        print(f"  {lo} < x < {hi}:  {'':6s} {'Q_col':>11s} {'Q_ir':>11s} {'Q_te':>11s} {'ion_loss':>11s} {'ion flux':>11s} {'rec flux':>11s}"
              f" {'mean ac':>9s} {'max|vDx|':>9s} {'max|vDy|':>9s}")
        res = {}
        for name, f in (("SAMS", sams), ("PIP", pip)):
            D = f(k); r = rates(D); x = D["x"]; w = (x > lo) & (x < hi); dx = x[1] - x[0]
            I = lambda q: np.sum(q[w]) * dx
            res[name] = [I(r["Qcol"]), I(r["Qir"]), I(r["Qte"]), I(r["ion_loss"]), I(r["ion"]), I(r["rec"])]
            print(f"  {'':16s}{name:6s} " + " ".join(f"{v:+11.4e}" for v in res[name])
                  + f" {r['ac'][w].mean():9.4f} {np.abs(r['vdx'][w]).max():9.4f} {np.abs(r['vdy'][w]).max():9.4f}")
        print(f"  {'':16s}{'S/P-1':6s} " + " ".join(f"{a/b-1:+11.3f}" if b != 0 else f"{'':11s}" for a, b in zip(res['SAMS'], res['PIP'])))

if any(a.endswith(".png") for a in sys.argv):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    out = [a for a in sys.argv if a.endswith(".png")][0]
    fig, ax = plt.subplots(2, 3, figsize=(15, 8)); ax = ax.ravel()
    for name, f, st in (("PIP", pip, dict(color="k", lw=2)), ("SAMS", sams, dict(color="C1", lw=1.2))):
        D = f(10); r = rates(D); x = D["x"]
        for a, key in zip(ax, ("vdx", "vdy", "Qcol", "Qir", "Qte", "ion_loss")):
            a.plot(x, r[key], label=name, **st); a.set_title(f"{key}, t = 10"); a.set_xlim(0, 1.2)
    ax[0].legend(); fig.tight_layout(); fig.savefig(out, dpi=120); print("wrote", out)
