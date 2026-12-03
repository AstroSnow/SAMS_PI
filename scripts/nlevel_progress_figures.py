#!/usr/bin/env python3
"""Progress figures for the n-level hydrogen model (SAMS against PIP, and the low-density robustness fixes).

Usage: scripts/nlevel_progress_figures.py <output dir>

All cases: Snow & Hillier (2021) current sheet, half domain [0, 250], alpha0 = 1, collisional-only n-level rates
(5 levels + continuum) with the level energy terms. Normal density n0 = 1e16 cm^-3; low density 1e10 cm^-3.
"""
import sys, os, re, glob
import numpy as np, h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, "/home/snow/Documents/SAMS/TwoFluidWIP/scripts")
from collonly_compare import load_pip, load_sams

R = "/home/snow/Documents/SAMS/TwoFluidWIP/runs"
OUT = sys.argv[1] if len(sys.argv) > 1 else "."
os.makedirs(OUT, exist_ok=True)

# Colours: identity (categorical slots 1-2), resolution (ordinal ramp of slot 1). Line style doubles the identity.
SAMS_C, PIP_C = "#257de0", "#f47230"
RES_C = {0.04: "#84b9f3", 0.02: "#257de0", 0.01: "#0e3d7e"}
INK, INK2, GRID = "#1f1f1f", "#5c5c5c", "#e4e4e4"
plt.rcParams.update({
    "font.size": 11, "axes.titlesize": 12, "axes.labelsize": 11, "axes.edgecolor": INK2, "axes.labelcolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8, "lines.linewidth": 2.0, "legend.frameon": False,
    "figure.dpi": 150, "savefig.bbox": "tight",
})

def pip_f2(path):
    f = h5py.File(path, "r"); g = lambda k: np.array(f[k]).ravel()[1:-1]
    N = np.array([g(f"nexcite{i}") for i in range(1, 7)])
    return N[1] / N[:5].sum(axis=0)

def sams_f2(path):
    fs = sorted((h5py.File(p) for p in glob.glob(path.replace("_rank0.h5", "_rank*.h5"))),
                key=lambda f: float(np.array(f["MeshCC/x"])[0]))
    return np.concatenate([np.array(f["level_2"]).mean(axis=(1, 2)) for f in fs])

def sams(d, k, f2=False):
    p = f"{R}/{d}/SAMS_testdata/diagnostics_{k:05d}_rank0.h5"; D = load_sams(p)
    if f2: D["f2"] = sams_f2(p)
    D["xi"] = D["rho_p"] / (D["rho_p"] + D["rho_n"]); return D

def pip(d, k, f2=False):
    p = f"{R}/{d}/out/t{k:04d}.h5"; D = load_pip(p)
    if f2: D["f2"] = pip_f2(p)
    D["xi"] = D["rho_p"] / (D["rho_p"] + D["rho_n"]); return D

def front(D):   # plasma sub-shock: steepest drop of rho_p beyond x = 0.05
    g = np.gradient(D["rho_p"], D["x"]); g[D["x"] < 0.05] = 0
    return D["x"][np.argmin(g)]

def sheet(D, f): return D[f][D["x"] < 0.2].mean()

def L1(a, b, f, xmax=20.0):
    m = a["x"] <= xmax; bi = np.interp(a["x"][m], b["x"], b[f])
    return np.abs(a[f][m] - bi).sum() / np.abs(bi).sum()

def save(fig, name):
    fig.savefig(f"{OUT}/{name}.png"); fig.savefig(f"{OUT}/{name}.pdf"); plt.close(fig); print("wrote", name)

# ---------------------------------------------------------------- 1: profiles at t = 10, dx = 0.01
S = sams("overnight_20261201/sams_dx001", 10, f2=True); P = pip("overnight_20261201/pip_dx001", 10, f2=True)
panels = [("rho_p", r"Plasma density $\rho_p$", False), ("rho_n", r"Neutral density $\rho_n$", False),
          ("by", r"Magnetic field $B_y$", False), ("T_p", r"Plasma temperature $T_p$", False),
          ("xi", r"Ion fraction $\rho_p/(\rho_p+\rho_n)$", False), ("f2", r"Neutral fraction in $n=2$", True)]
fig, axs = plt.subplots(2, 3, figsize=(13, 6.6), sharex=True)
for ax, (f, title, logy) in zip(axs.ravel(), panels):
    ax.plot(S["x"], S[f], color=SAMS_C, label="SAMS")
    ax.plot(P["x"], P[f], color=PIP_C, ls="--", label="PIP")
    ax.set_title(title, loc="left"); ax.set_xlim(0, 3)
    if logy: ax.set_yscale("log")
for ax in axs[1]: ax.set_xlabel("x")
axs[0, 0].legend(loc="upper right")
fig.suptitle(f"n-level current sheet at t = 10, dx = 0.01: SAMS and PIP agree "
             f"(L1 over x ≤ 20: ρ_p {100*L1(S,P,'rho_p'):.1f}%, B_y {100*L1(S,P,'by'):.1f}%, ion fraction {100*L1(S,P,'xi'):.1f}%)",
             x=0.01, ha="left", fontsize=12.5)
fig.tight_layout(); save(fig, "fig1_sams_pip_profiles_t10")

# ---------------------------------------------------------------- 2: resolution convergence at t = 10
pairs = {0.04: ("sams_nl_t10_dx004", "pip_nl5_t10_o2_dx004"),
         0.02: ("overnight_20261130/nl_norad_ipot_dx002", "pip_nl5_t10_o2_dx002"),
         0.01: ("overnight_20261201/sams_dx001", "overnight_20261201/pip_dx001")}
dxs = sorted(pairs, reverse=True); rows = []
for dx in dxs:
    s, p = sams(pairs[dx][0], 10), pip(pairs[dx][1], 10)
    rows.append(dict(dx=dx, **{f"L1_{f}": L1(s, p, f) for f in ("rho_p", "T_p", "xi", "by")},
                     Ts=sheet(s, "T_p"), Tp=sheet(p, "T_p"), fs=front(s), fp=front(p)))
fig, axs = plt.subplots(1, 3, figsize=(13, 4.2))
ax = axs[0]
for f, lab, mk in (("rho_p", r"$\rho_p$", "o"), ("T_p", r"$T_p$", "s"), ("xi", "ion fraction", "^"), ("by", r"$B_y$", "D")):
    ax.plot(dxs, [100*r[f"L1_{f}"] for r in rows], marker=mk, ms=7, color=INK2 if f != "rho_p" else SAMS_C,
            lw=1.6 if f != "rho_p" else 2.2, label=lab)
ax.set_xscale("log"); ax.set_xticks(dxs, [str(d) for d in dxs]); ax.minorticks_off(); ax.invert_xaxis()
ax.set_xlabel("dx"); ax.set_ylabel("SAMS–PIP difference, L1 (%)"); ax.set_ylim(0, 10)
ax.set_title("Difference between the codes falls with dx", loc="left"); ax.legend(loc="upper right", ncol=2)
for i, (key_s, key_p, title, ylab) in enumerate((("Ts", "Tp", r"Sheet plasma temperature (x < 0.2)", r"$T_p$"),
                                                  ("fs", "fp", "Plasma sub-shock position", "x"))):
    ax = axs[i + 1]
    ax.plot(dxs, [r[key_s] for r in rows], marker="o", ms=7, color=SAMS_C, label="SAMS")
    ax.plot(dxs, [r[key_p] for r in rows], marker="s", ms=7, color=PIP_C, ls="--", label="PIP")
    ax.set_xscale("log"); ax.set_xticks(dxs, [str(d) for d in dxs]); ax.minorticks_off(); ax.invert_xaxis()
    ax.set_xlabel("dx"); ax.set_ylabel(ylab); ax.set_title(title, loc="left"); ax.legend(loc="best")
fig.suptitle("Convergence of the SAMS–PIP comparison at t = 10", x=0.01, ha="left", fontsize=12.5)
fig.tight_layout(); save(fig, "fig2_convergence_t10")
for r in rows: print("  dx %.2f: L1 rho_p %.3f T_p %.3f xi %.3f by %.4f | sheet T_p SAMS %.3f PIP %.3f (%.1f%%) | front %.3f %.3f"
                     % (r["dx"], r["L1_rho_p"], r["L1_T_p"], r["L1_xi"], r["L1_by"], r["Ts"], r["Tp"], 100*(r["Ts"]/r["Tp"]-1), r["fs"], r["fp"]))

# ---------------------------------------------------------------- 3: evolution to t = 100 (dx = 0.04)
ts, ev = [], {k: [] for k in ("fs", "fp", "xs", "xp", "Ts", "Tp")}
for k in range(1, 11):
    s, p = sams("overnight_20261201/sams_t100", k), pip("overnight_20261201/pip_t100", k)
    ts.append(s["time"]); ev["fs"].append(front(s)); ev["fp"].append(front(p))
    ev["xs"].append(sheet(s, "xi")); ev["xp"].append(sheet(p, "xi")); ev["Ts"].append(sheet(s, "T_p")); ev["Tp"].append(sheet(p, "T_p"))
fig, axs = plt.subplots(1, 3, figsize=(13, 4.2))
for ax, (a, b, title, ylab) in zip(axs, (("fs", "fp", "Plasma sub-shock position", "x"),
                                         ("xs", "xp", "Sheet ion fraction (x < 0.2)", "ion fraction"),
                                         ("Ts", "Tp", "Sheet plasma temperature (x < 0.2)", r"$T_p$"))):
    ax.plot(ts, ev[a], marker="o", ms=6, color=SAMS_C, label="SAMS")
    ax.plot(ts, ev[b], marker="s", ms=6, color=PIP_C, ls="--", label="PIP")
    ax.set_xlabel("t"); ax.set_ylabel(ylab); ax.set_title(title, loc="left"); ax.set_xlim(0, 102)
axs[0].legend(loc="upper left")
s, p = sams("overnight_20261201/sams_t100", 10), pip("overnight_20261201/pip_t100", 10)
fig.suptitle(f"Long run to t = 100 (dx = 0.04): at t = 100 the fronts differ by {100*(front(s)/front(p)-1):+.1f}%, "
             f"L1 ρ_p {100*L1(s,p,'rho_p'):.1f}%", x=0.01, ha="left", fontsize=12.5)
fig.tight_layout(); save(fig, "fig3_evolution_t100")

# ---------------------------------------------------------------- 4: low density (n0 = 1e10 cm^-3): robustness
def dt_history(log):
    t, dt = [], []
    for line in open(log, errors="replace"):
        m = re.match(r"Starting timestep \d+ at time ([0-9.eE+-]+), dt = ([0-9.eE+-]+)", line)
        if m and float(m.group(2)) > 0: t.append(float(m.group(1))); dt.append(float(m.group(2)))
    return np.array(t), np.array(dt)
fig, axs = plt.subplots(1, 3, figsize=(13, 4.2))
ax = axs[0]
t0, d0 = dt_history(f"{R}/overnight_20261201/sams_lowden_fix/run.log")
t1, d1 = dt_history(f"{R}/overnight_20261202/lowden_dx002/run.log")
ax.plot(t1, d1, color=SAMS_C, lw=1.4, label="now: implicit exchange, relaxed dt limit")
ax.plot(t0, d0, color=PIP_C, ls="--", label="dt limited by the stiff rates (stopped)")
tf = 0.233   # explicit exchange (dx 0.04): eps_n < 0 at step 94
ax.axvline(tf, color=INK2, lw=1, ls=":"); ax.text(tf*1.15, 1.3e-4, "explicit exchange:\nnegative neutral\nenergy at t = 0.23", fontsize=9, color=INK2, va="bottom")
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(1e-3, 12); ax.set_ylim(3e-5, 1e-1); ax.set_xlabel("t"); ax.set_ylabel("time step dt")
ax.set_title("Time step, dx = 0.02", loc="left"); ax.legend(loc="upper left", fontsize=9)
LD = {0.04: sams("fix3_lowden_t10_dx004", 10), 0.02: sams("overnight_20261202/lowden_dx002", 10),
      0.01: sams("overnight_20261202/lowden_dx001", 10)}
for ax, (f, title, logy) in zip(axs[1:], (("T_p", r"Plasma temperature $T_p$, t = 10", False),
                                          ("rho_n", r"Neutral density $\rho_n$, t = 10", True))):
    for dx, D in LD.items(): ax.plot(D["x"], D[f], color=RES_C[dx], label=f"dx = {dx}")
    ax.set_xlim(0, 1.5); ax.set_xlabel("x"); ax.set_title(title, loc="left")
    if logy: ax.set_yscale("log")
axs[1].legend(loc="upper right")
fig.suptitle("Low density (n0 = 1e10 cm⁻³, Γ_ion up to ~3e4): previously failed at t = 0.23; "
             "now runs to t = 100 and converges with dx", x=0.01, ha="left", fontsize=12.5)
fig.tight_layout(); save(fig, "fig4_low_density")

NEU_C = "#00b894"   # neutral fluid (categorical slot 3; slot 2 is PIP)

def velocity_figures(S, P, tlab, dxlab):
    # ---------------------------------------------------------------- 5: drift velocity through the shock (t = 10, dx = 0.01)
    fS, fP = front(S), front(P)
    XLOG = (5e-3, 250.0)   # full half domain on a log axis (first cell centre at dx/2 = 0.005)
    fig, ax = plt.subplots(figsize=(13, 4.6))
    ax.axhline(0, color=INK2, lw=0.8)
    ax.plot(S["xv"][1:], (S["vx_p"] - S["vx_n"])[1:], color=SAMS_C, label="SAMS")
    ax.plot(P["xv"], P["vx_p"] - P["vx_n"], color=PIP_C, ls="--", label="PIP")
    for xf, c in ((fS, SAMS_C), (fP, PIP_C)): ax.axvline(xf, color=c, lw=1, ls=":")
    ax.set_xscale("log"); ax.set_xlim(*XLOG); ax.set_xlabel("x"); ax.set_ylabel("drift velocity $v_{x,p} - v_{x,n}$")
    ax.set_title("Drift velocity $v_{x,p} - v_{x,n}$, full domain", loc="left"); ax.legend(loc="lower left")
    ax.text(fS*1.08, ax.get_ylim()[1]*0.9, "plasma sub-shock", fontsize=9, color=INK2, va="top")
    i = np.argmax(np.abs(S["vx_p"] - S["vx_n"])); j = np.argmax(np.abs(P["vx_p"] - P["vx_n"]))
    fig.suptitle(f"Plasma–neutral drift across the shock at t = {tlab} (dx = {dxlab}): peak |drift| SAMS "
                 f"{abs((S['vx_p']-S['vx_n'])[i]):.3f} at x = {S['xv'][i]:.2f}, PIP {abs((P['vx_p']-P['vx_n'])[j]):.3f} at x = {P['xv'][j]:.2f}",
                 x=0.01, ha="left", fontsize=12.5)
    fig.tight_layout(); save(fig, f"fig5_drift_velocity_t{tlab}")

    # ---------------------------------------------------------------- 6: plasma and neutral vx overlaid (t = 10, dx = 0.01)
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.4), sharey=True)
    for ax, D, code, xf, ls in ((axs[0], S, "SAMS", fS, "-"), (axs[1], P, "PIP", fP, "--")):
        ax.axhline(0, color=INK2, lw=0.8)
        m = D["xv"] > 0
        ax.plot(D["xv"][m], D["vx_p"][m], color=SAMS_C, ls=ls, label="plasma $v_{x,p}$")
        ax.plot(D["xv"][m], D["vx_n"][m], color=NEU_C, ls=ls, label="neutral $v_{x,n}$")
        ax.axvline(xf, color=INK2, lw=1, ls=":")
        ax.set_xscale("log"); ax.set_xlim(*XLOG); ax.set_xlabel("x"); ax.set_title(f"{code}", loc="left")
    axs[0].set_ylabel("$v_x$ (inflow < 0)"); axs[0].legend(loc="lower left")
    fig.suptitle(f"Plasma and neutral $v_x$ at t = {tlab} (dx = {dxlab}); dotted line: plasma sub-shock", x=0.01, ha="left", fontsize=12.5)
    fig.tight_layout(); save(fig, f"fig6_vx_plasma_neutral_t{tlab}")

velocity_figures(sams("overnight_20261201/sams_dx001", 10), pip("overnight_20261201/pip_dx001", 10), 10, 0.01)
velocity_figures(sams("overnight_20261201/sams_t100", 10), pip("overnight_20261201/pip_t100", 10), 100, 0.04)
