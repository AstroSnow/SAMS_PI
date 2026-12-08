#!/usr/bin/env python3
"""
Check of the explicit resistivity (LARE3DST resistiveMHD) with the force-free decay test (TwoFluidTest problem
ff_resistive): B = B0 (0, cos kx, sin kx), periodic, plasma at rest. |B| is uniform, so there is no force; the field
decays as exp(-eta k^2 t) (exactly), or exp(-eta k_d^2 t) with k_d^2 = (2 - 2 cos k dx)/dx^2 for the second-order
discrete Laplacian, and the Ohmic heat raises the plasma internal energy by the magnetic energy lost.
usage: python3 scripts/resistive_ff_check.py <run dir> [<run dir> ...]
       (each run dir holds sams.config (the build's .config), run.log and SAMS_testdata/)
"""
import sys, glob, re, math
import numpy as np, h5py


def snapshots(d):
    out = []
    for p0 in sorted(glob.glob(f"{d}/SAMS_testdata/diagnostics_*_rank0.h5")):
        fs = sorted((h5py.File(p) for p in glob.glob(p0.replace("_rank0.h5", "_rank*.h5"))),
                    key=lambda f: float(np.array(f["MeshCC/x"])[0]))
        m = lambda k: np.concatenate([np.array(f[k]).mean(axis=(1, 2)) for f in fs])
        x = np.concatenate([np.array(f["MeshCC/x"]) for f in fs])
        out.append(dict(t=float(fs[0].attrs["time"]), x=x, by=m("by"), bz=m("bz"), rho=m("rho"),
                        e=m("energy_ion"), vx=m("vx"), vy=m("vy"), vz=m("vz")))
    return out


def config(d):
    c = dict(l.strip().split("=", 1) for l in open(f"{d}/sams.config") if "=" in l)
    val = lambda k, dflt: c.get(k, "default") if c.get(k, "default") != "default" else dflt
    return float(val("FF_ETA", "1.0e-2")), int(val("FF_NX", "128")), int(val("FF_NWAVE", "1"))


for d in sys.argv[1:]:
    eta, nx, nwave = config(d)
    S = snapshots(d)
    L = 1.0; dx = L / nx; k = 2 * math.pi * nwave / L
    kd2 = (2 - 2 * math.cos(k * dx)) / dx**2
    t = np.array([s["t"] for s in S])
    amp = np.array([np.sqrt(np.mean(s["by"]**2 + s["bz"]**2)) for s in S])
    # fit of ln(amp) against t (after the first snapshot: the start-up ramp of the time step is short anyway)
    rate = -np.polyfit(t, np.log(amp), 1)[0]
    emag = np.array([0.5 * np.mean(s["by"]**2 + s["bz"]**2) for s in S])
    eint = np.array([np.mean(s["rho"] * s["e"]) for s in S])
    etot = emag + eint
    vmax = max(np.max(np.abs(np.concatenate([s["vx"], s["vy"], s["vz"]]))) for s in S)
    nonuni = max(np.std(s["by"]**2 + s["bz"]**2) / np.mean(s["by"]**2 + s["bz"]**2) for s in S)
    print(f"{d.split('/')[-1]}: eta {eta:g}, nx {nx}, t_end {t[-1]:.3f}")
    print(f"  decay rate {rate:.6f}; exact eta k^2 {eta*k*k:.6f} ({rate/(eta*k*k)-1:+.2e}); "
          f"discrete eta k_d^2 {eta*kd2:.6f} ({rate/(eta*kd2)-1:+.2e})")
    print(f"  amplitude at t_end {amp[-1]/amp[0]:.6f}, exact {math.exp(-eta*k*k*t[-1]):.6f}")
    print(f"  energy: magnetic {emag[0]:.6f} -> {emag[-1]:.6f}, internal {eint[0]:.6f} -> {eint[-1]:.6f}, "
          f"total change {(etot[-1]-etot[0])/emag[0]:+.2e} of the initial magnetic energy")
    print(f"  max |v| {vmax:.2e}, largest spread of |B|^2 {nonuni:.2e}")
