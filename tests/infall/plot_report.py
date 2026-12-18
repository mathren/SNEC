#!/usr/bin/env python3
"""Figures for Readme.org and report_7d50.org. Run after run_tests.py."""
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, NullFormatter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run_tests import CASES, HERE, RUNS, load, at_times, bound_mass

plt.style.use(os.path.join(HERE, "../../scripts/matplotlibrc"))
plt.rcParams["legend.fontsize"] = 20
# cmr10 (TeX encoding) draws "|" as a dash: use its Unicode version if available
CMU = "/usr/share/texlive/texmf-dist/fonts/opentype/public/cm-unicode/cmunrm.otf"
if os.path.exists(CMU):
    fm.fontManager.addfont(CMU)
    plt.rcParams["font.serif"] = ["CMU Serif"]
OUT = os.environ.get("INFALL_FIGS", os.path.join(HERE, "figures_7d50"))
os.makedirs(OUT, exist_ok=True)
MSUN = 1.98892e33


def save(fig, name):
    fig.savefig(os.path.join(OUT, name), dpi=100)
    plt.close(fig)


def mach(d):
    with np.errstate(all="ignore"):
        return -d["vel"]/np.sqrt(np.abs(d["cs2"]))


def mach_b(d):
    k = np.arange(len(d["time"]))
    i = d["inner_boundary"]  # 0-based index of face iBC+1
    return -d["vel"][i, k]/np.sqrt(d["cs2"][i, k])


def setup(c):
    """reference run, index of t0, r/r0 at t0, shock zone at t0"""
    ref = load(f"{c}_ref")
    k0 = np.argmin(np.abs(ref["time"]-CASES[c]["t0"]))
    i0 = ref["inner_boundary"][k0]-1
    x = ref["radius"][:, k0]/ref["radius"][0, 0]
    shock = i0+np.argmin(np.diff(ref["vel"][i0:-1, k0]))
    return ref, k0, i0, x, shock


def dP(c, name, ref, k0, shock, pad=5):
    """signed dP/P outside the (moved) boundary, NaN elsewhere"""
    d = at_times(load(f"{c}_{name}"), ref["time"])
    z = np.arange(len(ref["vel"]))[:, None]
    ib = np.maximum(ref["inner_boundary"], d["inner_boundary"])[None, :]
    sel = (z >= ib+2) & (z < shock-10) & (ref["time"][None, :] > ref["time"][k0])
    # fence: first zone outside the moved boundary at t0, as in run_tests.py
    f = 1 if name == "noise" else float(name.split("_f")[1].split("_")[0])
    x = ref["radius"][:, k0]/ref["radius"][0, 0]
    first = np.argmax((np.arange(len(x)) >= ref["inner_boundary"][k0]-1) & (x >= f))
    sel &= z >= first+pad
    with np.errstate(all="ignore"):
        return np.where(sel, d["press"]/ref["press"]-1, np.nan)


def peak(a, axis):
    b = np.max(np.nan_to_num(np.abs(a)), axis=axis)
    return np.where(b > 0, b, np.nan)


# 1. Mach number at the boundary, boundary condition as coded
g, f = load("E7.0_ghost_ref"), load("E7.0_full")
fig, ax = plt.subplots(figsize=(10, 8))
s = f["time"] > g["time"][-1]
t = np.concatenate([g["time"], f["time"][s]])
M = np.concatenate([mach_b(g), mach_b(f)[s]])
ax.plot(t, M, c="C0")
ax.axhline(1, c="k", ls="--", lw=2)
ax.axhspan(-1, 0, color="C3", alpha=0.2, lw=0)
ax.axhspan(0, 1, color="C1", alpha=0.2, lw=0)
ax.text(40, -0.75, "wall / outflow", fontsize=22)
ax.text(40, 0.2, "subsonic infall", fontsize=22)
ax.text(1.5, 0.6*M.max(), "supersonic infall", fontsize=22)
ax.set(xscale="log", xlim=(1, t[-1]), ylim=(-1, 1.1*M.max()), xlabel=r"$t\ [\mathrm{s}]$",
       ylabel=r"$-v/c_\mathrm{s}$ at iBC+1")
save(fig, "mach_boundary.png")
k = np.argmin(np.where(t > 20, M, np.inf))
print("Mach after 20 s: min %.3f at %.1f s; at %.0f s: %.2f" % (M[k], t[k], t[-1], M[-1]))
trap = -f["vel"]*f["tau"]/2.99792458e10
kk = np.arange(len(f["time"]))
tr = trap[f["inner_boundary"], kk]
print("-v tau/c at iBC+1: min after 20 s %.1e" % tr[f["time"] > 20].min())
print("last wall/outflow dump %.2f s, last subsonic %.2f s, min Mach after 40 s %.2f"
      % (t[M <= 0][-1], t[M < 1][-1], M[t > 40].min()))

# 2. where the test boundaries sit in the flow at t0
fig, axs = plt.subplots(1, 2, figsize=(17, 8))
for ax, c, xl, yl in ((axs[0], "E7.0early", (1, 20), (-0.6, 1.2)),
                      (axs[1], "E7.0", (3, 400), (-1.5, 5))):
    ref, k0, i0, x, shock = setup(c)
    ax.plot(x[i0:-1], mach(ref)[i0:-1, k0], c="k")
    ax.axhline(1, c="0.5", ls="--", lw=2); ax.axhline(0, c="0.5", ls=":", lw=2)
    for j, fac in enumerate(CASES[c]["sup"]):
        ax.axvline(fac, c=f"C{j}", label=f"supersonic, {fac}"+r"$\,r_0$")
    ax.axvline(CASES[c]["sub"], c="C3", label=f"subsonic, {CASES[c]['sub']}"+r"$\,r_0$")
    ax.set(xscale="log", xlim=xl, ylim=yl, xlabel=r"$r/r_0$", ylabel=r"$-v/c_\mathrm{s}$")
    ax.set_title(r"$t_0=%g\,\mathrm{s}$" % CASES[c]["t0"], fontsize=26)
    ax.legend(loc="lower left" if c == "E7.0" else "upper left")
save(fig, "test_boundaries.png")

# 3. size of the response, per shell and in time
for c in ("E7.0", "E7.0early"):
    p = CASES[c]
    ref, k0, i0, x, shock = setup(c)
    fig, axs = plt.subplots(1, 2, figsize=(18, 8))
    runs = [("noise", "0.5", r"noise ($\Delta t/2$)")]
    runs += [(f"super_f{f}", f"C{j}", f"supersonic, {f}"+r"$\,r_0$")
             for j, f in enumerate(p["sup"])]
    runs += [(f"sub_f{p['sub']}", "C3", f"subsonic, {p['sub']}"+r"$\,r_0$")]
    for name, col, lab in runs:
        if not os.path.exists(os.path.join(RUNS, f"{c}_{name}", "done")):
            print(f"{c}_{name}: not run, not plotted")
            continue
        a = dP(c, name, ref, k0, shock)
        axs[0].plot(x, peak(a, 1), c=col, label=lab, lw=2)
        axs[1].plot(ref["time"], peak(a, 0), c=col, lw=2)
        print(f"{c:10s} {name:14s} dP/P min {np.nanmin(a):+.2e} max {np.nanmax(a):+.2e}")
    axs[0].set(xscale="log", yscale="log", ylim=(1e-12, 30), xlim=(x[i0+5], x[shock-10]),
               xlabel=r"$r/r_0$ of the shell at $t_0$", ylabel=r"max $|\Delta P/P|$ over time")
    axs[1].set(yscale="log", ylim=(1e-12, 30), xlim=(p["t0"], p["tend"]), xlabel=r"$t\ [\mathrm{s}]$",
               ylabel=r"max $|\Delta P/P|$ over shells")
    axs[0].xaxis.set_minor_formatter(NullFormatter())
    for ax in axs:
        ax.yaxis.set_major_locator(LogLocator(numticks=8))
    axs[0].legend(loc="lower left" if c == "E7.0early" else "lower right")
    save(fig, f"response_{c}.png")

# 4. the subsonic response is a rarefaction moving outward in mass
fig, axs = plt.subplots(1, 2, figsize=(17, 8))
for ax, c, times, width in ((axs[0], "E7.0early", (9, 10, 12, 16, 24), 0.6),
                            (axs[1], "E7.0", (312, 360, 408, 504, 696), 1.5)):
    ref, k0, i0, x, shock = setup(c)
    # mass range: from the new boundary (first zone at or above the requested radius) outward
    m0 = ref["mass"][np.argmax((np.arange(len(x)) >= i0) & (x >= CASES[c]["sub"])), 0]/MSUN
    xl = (m0-0.05, m0+width)
    a = dP(c, f"sub_f{CASES[c]['sub']}", ref, k0, shock, pad=0)
    for j, tt in enumerate(times):
        k = np.argmin(np.abs(ref["time"]-tt))
        ax.plot(ref["mass"][:, 0]/MSUN, a[:, k], c=plt.cm.viridis(j/len(times)),
                label=r"$%.0f\,\mathrm{s}$" % ref["time"][k])
    ax.axhline(0, c="k", lw=1)
    ax.set(xlim=xl, xlabel=r"$m\ [M_\odot]$", ylabel=r"$\Delta P/P$")
    ax.set_title(r"$t_0=%g\,\mathrm{s}$, boundary at $%g\,r_0$"
                 % (CASES[c]["t0"], CASES[c]["sub"]), fontsize=26)
    ax.legend(loc="lower right")
save(fig, "rarefaction.png")

# 5. BH mass left behind: mass inside the boundary plus all gas with v < v_esc
fig, ax = plt.subplots(figsize=(10, 8))
d = load("E7.0_full")
m = d["mass"][d["inner_boundary"]-1, 0]/MSUN
mb = bound_mass(d)
s = d["time"] > 200  # after shock breakout
ax.plot(d["time"][s], mb[s], c="C3", label=r"inside + gas with $v<v_\mathrm{esc}$")
ax.plot(d["time"][s], m[s], c="C3", lw=1.2, ls="--", label="inside the boundary")
print(f"E7.0 at {d['time'][-1]:.0f} s: bound {mb[-1]:.3f}, inside boundary {m[-1]:.3f}")
ax.set(xscale="log", xlim=(200, 86400), ylim=(0, 13), xlabel=r"$t\ [\mathrm{s}]$",
       ylabel=r"$M\ [M_\odot]$")
ax.set_title(r"final_energy = $7\times10^{50}\,\mathrm{erg}$", fontsize=26)
ax.legend(loc="lower right")
save(fig, "central_mass.png")

# 6. energy budget of the active grid (conservation.dat)
from run_tests import read_cons
c0 = read_cons(os.path.join(RUNS, "E7.0_full", "out", "conservation.dat"))
eb = c0[-1, 16]
fig, axs = plt.subplots(1, 2, figsize=(18, 8))
axs[0].plot(c0[1:, 0], 100*c0[1:, 19]/eb, c="C3")
axs[0].axhline(0, c="k", lw=1)
axs[0].set(xscale="log", xlim=(1, 86400), ylim=(-4, 4), xlabel=r"$t\ [\mathrm{s}]$",
           ylabel=r"energy residual / $E_\mathrm{bomb}$ [%]")
for y, col, lab in ((c0[:, 11], "C2", r"accreted $E_\mathrm{kin}$"), (-c0[:, 12], "C4", r"$-$ accreted $E_\mathrm{grav}$"),
                    (c0[:, 10], "C1", r"accreted $E_\mathrm{int}$"), (np.abs(c0[:, 19]), "C3", r"$|$residual$|$")):
    axs[1].plot(c0[1:, 0], np.maximum(y[1:]/eb, 1e-6), c=col, label=lab)
axs[1].set(xscale="log", yscale="log", xlim=(1, 86400), ylim=(1e-3, 30), xlabel=r"$t\ [\mathrm{s}]$",
           ylabel=r"$/E_\mathrm{bomb}$")
axs[1].legend(loc="lower right")
save(fig, "energy_budget.png")
print("residual/E_bomb: max %+.4f, min %+.4f, end %+.4f" % (c0[:, 19].max()/eb, c0[:, 19].min()/eb, c0[-1, 19]/eb))
