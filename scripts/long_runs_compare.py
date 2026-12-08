#!/usr/bin/env python3
"""
SAMS vs PIP for the t = 10000 long runs of the Snow & Hillier (2021) current sheet: alpha0 = 1, half domain
[0, 10000], dx = 0.2, second-order PIP. Cases:
  coll  collisions only                        SAMS runs/long_coll_a1_L10000_dx02   PIP runs/pip_long_L10000_dx02_o2
  ir    + empirical ionisation/recombination   SAMS runs/long_ir_a1_L10000_dx02     PIP runs/pip_long_ir_L10000_dx02_o2
  irip  + ionisation potential loss            SAMS runs/long_irip_a1_L10000_dx02   PIP runs/pip_long_irip_L10000_dx02_o2
(SAMS on tonkotsu, built from 99e2e84; snapshots every 100.)

Usage: python3 scripts/long_runs_compare.py <output dir> [--recompute]
Writes, for each case, the profiles at t = 1000 and 10000 (log x over the whole domain), then the evolution
of the front positions and sheet values for all three cases, and a summary table (summary.txt). The time
series are cached in <output dir>/evolution.npz (use --recompute after new data).
"""
import sys, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from collonly_compare import load_pip, load_sams

R = "/home/snow/Documents/SAMS/TwoFluidWIP/runs"
OUT = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("--") else "."
RECOMPUTE = "--recompute" in sys.argv
os.makedirs(OUT, exist_ok=True)
CASES = {"coll": ("long_coll_a1_L10000_dx02", "pip_long_L10000_dx02_o2", "collisions only"),
         "ir":   ("long_ir_a1_L10000_dx02",   "pip_long_ir_L10000_dx02_o2", "ionisation/recombination (IR)"),
         "irip": ("long_irip_a1_L10000_dx02", "pip_long_irip_L10000_dx02_o2", "IR + ionisation potential (IRIP)"),
         # n-level (5 levels + continuum, n0 = 1e16 cm^-3), SAMS 10d86aa. PIP nl stopped at t = 2200 (a reboot) and
         # was continued from t0022 in a second directory (runs/pip_nlevel_restart.patch).
         "nl":    ("long_nl_a1_L10000_dx02", ("pip_long_nl_L10000_dx02_o2", "pip_long_nl_L10000_dx02_o2_from22"),
                   "n-level, collisional rates (nl)"),
         # no PIP counterpart: compared with SAMS nl, to show what the radiative rates change
         "nlrad": ("long_nlrad_a1_L10000_dx02", None, "n-level with radiative rates (nlrad) vs nl")}
CASE_SETS = {"": ["coll", "ir", "irip"], "_nlevel": ["nl", "nlrad"]}
REF_LABEL = {"nlrad": "SAMS nl"}   # the reference shown dashed; PIP otherwise
SNAPS = range(0, 101)

SAMS_C, PIP_C = "#257de0", "#f47230"
CASE_C = {"coll": "#257de0", "ir": "#00b894", "irip": "#8e44ad", "nl": "#d6336c", "nlrad": "#b8860b"}
INK, INK2, GRID = "#1f1f1f", "#5c5c5c", "#e4e4e4"
plt.rcParams.update({
    "font.size": 11, "axes.titlesize": 12, "axes.labelsize": 11, "axes.edgecolor": INK2, "axes.labelcolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8, "lines.linewidth": 2.0, "legend.frameon": False,
    "figure.dpi": 150, "savefig.bbox": "tight",
})

def sams(case, k):
    D = load_sams(f"{R}/{CASES[case][0]}/SAMS_testdata/diagnostics_{k:05d}_rank0.h5"); return add(D)
def pip(case, k):   # the reference run: PIP, or SAMS nl for nlrad
    ref = CASES[case][1]
    if ref is None: return sams("nl", k)
    if isinstance(ref, tuple): ref = ref[0] if k <= 22 else ref[1]
    D = load_pip(f"{R}/{ref}/out/t{k:04d}.h5"); return add(D)
def add(D):
    D["xi"] = D["rho_p"]/(D["rho_p"]+D["rho_n"]); return D

def on_cells(D, k):   # vertex fields (SAMS velocities) interpolated to the cell centres
    x = D["xv"] if (k.startswith("v") and len(D[k]) == len(D["x"])+1) else D["x"]
    v = D[k]; ok = np.isfinite(v); return np.interp(D["x"], x[ok], v[ok])

def slow_shock(D):    # steepest increase of the neutral density outward, beyond x = 1
    g = np.gradient(D["rho_n"], D["x"]); g[D["x"] < 1.0] = 0.0; return D["x"][np.argmax(g)]
def plasma_front(D):  # steepest drop of the plasma density, beyond x = 0.5
    g = np.gradient(D["rho_p"], D["x"]); g[D["x"] < 0.5] = 0.0; return D["x"][np.argmin(g)]
def reach(D, D0, thr=1e-3):   # outermost x where B_y differs from t = 0 by more than thr
    d = np.abs(D["by"]-D0["by"]); big = np.where(d > thr)[0]; return D["x"][big.max()] if len(big) else 0.0
def sheet(D, f, xmax=1.0): return D[f][D["x"] < xmax].mean()
def L1(S, P, f, xmax):        # relative L1 difference of SAMS against PIP on [0, xmax]
    s = on_cells(S, f); p = np.interp(S["x"], P["x"], on_cells(P, f)); m = S["x"] <= xmax
    return np.abs(s[m]-p[m]).sum()/np.abs(p[m]).sum()

def save(fig, name):
    fig.savefig(f"{OUT}/{name}.png"); fig.savefig(f"{OUT}/{name}.pdf"); plt.close(fig); print("wrote", name)

# (the slow-shock detector, max d rho_n/dx, is kept in the cache but not used: it locks onto noise in irip)
# ------------------------------------------------------------------ profiles (log x, whole domain)
PANELS = [("rho_p", r"$\rho_p$"), ("rho_n", r"$\rho_n$"), ("T_p", r"$T_p$"), ("T_n", r"$T_n$"),
          ("vx_p", r"$v_{x,p}$"), ("vx_n", r"$v_{x,n}$"), ("by", r"$B_y$"), ("xi", r"ionisation fraction $\xi_p$")]

def profiles(case, k):
    S, P = sams(case, k), pip(case, k)
    fig, axs = plt.subplots(4, 2, figsize=(11, 11), sharex=True)
    for ax, (f, lab) in zip(axs.flat, PANELS):
        xs = S["xv"] if len(S[f]) == len(S["x"])+1 else S["x"]
        ax.plot(P["xv"] if len(P[f]) == len(P["x"])+1 else P["x"], P[f], color=PIP_C, ls="--", label=REF_LABEL.get(case, "PIP"))
        ax.plot(xs[xs > 0], S[f][xs > 0], color=SAMS_C, lw=1.6, label="SAMS")
        ax.set_ylabel(lab); ax.set_xscale("log"); ax.set_xlim(0.1, 1e4)
        if f in ("rho_p", "T_p", "T_n", "rho_n") and np.nanmax(P[f])/np.nanmin(P[f][P[f] > 0]) > 30: ax.set_yscale("log")
    for ax in axs[-1]: ax.set_xlabel("x")
    axs[0, 0].legend(loc="best")
    fig.suptitle(f"{CASES[case][2]}: SAMS vs {REF_LABEL.get(case, 'PIP')} at t = {S['time']:.0f}  (dx = 0.2)", y=1.0)
    fig.tight_layout(); save(fig, f"profiles_{case}_t{int(round(S['time'])):05d}")

for case in CASES:
    for k in (10, 100): profiles(case, k)

# ------------------------------------------------------------------ evolution
cache = f"{OUT}/evolution.npz"
KEYS = ["t", "shock", "front", "reach", "rho_n0", "rho_p0", "T_n0", "T_p0", "xi0", "L1_rho_n", "L1_T_n", "L1_by"]
if os.path.exists(cache) and not RECOMPUTE:
    E = {k: v.item() for k, v in np.load(cache, allow_pickle=True).items()}
else:
    E = {}
if any(c not in E for c in CASES):
    for case in CASES:
        if case in E: continue
        S0, P0 = sams(case, 0), pip(case, 0)
        e = {c: {k: [] for k in KEYS} for c in ("S", "P")}
        for k in SNAPS:
            S, P = sams(case, k), pip(case, k)
            xmax = max(reach(P, P0), 10.0)
            for c, D, D0 in (("S", S, S0), ("P", P, P0)):
                e[c]["t"].append(D["time"]); e[c]["shock"].append(slow_shock(D)); e[c]["front"].append(plasma_front(D))
                e[c]["reach"].append(reach(D, D0))
                for f in ("rho_n", "rho_p", "T_n", "T_p", "xi"): e[c][f+"0"].append(sheet(D, f))
                for f in ("rho_n", "T_n", "by"): e[c]["L1_"+f].append(L1(S, P, f, xmax) if c == "S" else 0.0)
            print(case, k, f"t={S['time']:.0f} shock S {e['S']['shock'][-1]:.1f} P {e['P']['shock'][-1]:.1f}", flush=True)
        E[case] = {c: {k: np.array(v) for k, v in e[c].items()} for c in e}
    np.savez(cache, **{k: np.array(v, dtype=object) for k, v in E.items()})

def evo_fig(cases, fields, name, title, logy=()):
    fig, axs = plt.subplots(len(fields), 1, figsize=(8, 2.6*len(fields)), sharex=True)
    for ax, (f, lab) in zip(np.atleast_1d(axs), fields):
        for case in cases:
            if CASES[case][1] is not None:   # nlrad's reference is SAMS nl, already drawn as nl
                ax.plot(E[case]["P"]["t"], E[case]["P"][f], color=CASE_C[case], ls="--", lw=1.6)
            ax.plot(E[case]["S"]["t"], E[case]["S"][f], color=CASE_C[case], lw=1.6, label=case)
        ax.set_ylabel(lab)
        if f in logy: ax.set_yscale("log")
    axs[0].legend(loc="best", title="solid SAMS, dashed PIP", title_fontsize=9)
    axs[-1].set_xlabel("t"); fig.suptitle(title, y=1.0); fig.tight_layout(); save(fig, name)

for sfx, cases in CASE_SETS.items():
    evo_fig(cases, [("front", "plasma front x (min dρp/dx)"), ("reach", "B_y disturbance reach x")],
            "evolution_fronts"+sfx, "Front positions, SAMS vs PIP", logy=("reach",))
    evo_fig(cases, [("rho_n0", r"sheet $\rho_n$ (x<1)"), ("rho_p0", r"sheet $\rho_p$"), ("T_n0", r"sheet $T_n$"),
                    ("T_p0", r"sheet $T_p$"), ("xi0", r"sheet $\xi_p$")],
            "evolution_sheet"+sfx, "Current-sheet values (mean over x < 1), SAMS vs PIP", logy=("rho_p0", "xi0"))
    fig, axs = plt.subplots(3, 1, figsize=(8, 7.5), sharex=True)
    for ax, (f, lab) in zip(axs, [("L1_rho_n", r"$\rho_n$"), ("L1_T_n", r"$T_n$"), ("L1_by", r"$B_y$")]):
        for case in cases:
            ax.plot(E[case]["S"]["t"][1:], 100*E[case]["S"][f][1:], color=CASE_C[case], lw=1.6,
                    label=case if CASES[case][1] is not None else f"{case} vs SAMS nl")
        ax.set_ylabel(f"L1 diff of {lab} (%)")
    axs[0].legend(); axs[-1].set_xlabel("t")
    fig.suptitle("SAMS vs PIP: relative L1 difference over the disturbed region", y=1.0); fig.tight_layout()
    save(fig, "evolution_L1"+sfx)

with open(f"{OUT}/summary.txt", "w") as fh:
    for case in CASES:
        fh.write(f"== {case}: {CASES[case][2]}   (S = SAMS, P = {REF_LABEL.get(case, 'PIP')})\n")
        fh.write("     t   front S/P (ratio)      reach S/P        sheet rho_n S/P      sheet T_n S/P      sheet T_p S/P      L1 rho_n  T_n  B_y (%)\n")
        S, P = E[case]["S"], E[case]["P"]
        for i in list(range(10, 101, 10)):
            fh.write(f"{S['t'][i]:6.0f}  {S['front'][i]:8.1f} {P['front'][i]:8.1f} ({S['front'][i]/P['front'][i]:.3f})"
                     f"  {S['reach'][i]:7.0f} {P['reach'][i]:7.0f}"
                     f"  {S['rho_n0'][i]:8.4f} {P['rho_n0'][i]:8.4f}  {S['T_n0'][i]:8.4f} {P['T_n0'][i]:8.4f}"
                     f"  {S['T_p0'][i]:8.4f} {P['T_p0'][i]:8.4f}"
                     f"   {100*S['L1_rho_n'][i]:5.2f} {100*S['L1_T_n'][i]:5.2f} {100*S['L1_by'][i]:5.2f}\n")
print(open(f"{OUT}/summary.txt").read())
