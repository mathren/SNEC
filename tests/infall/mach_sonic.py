#!/usr/bin/env python3
"""Mach number at the inner boundary, and boundary versus sonic point, for one
SNEC run (any output.h5 with the standard "fields" and "scalars" groups).

usage: mach_sonic.py DATA_DIR_OR_H5 [--out DIR] [--tag NAME]

Definitions (same as plot_report.py):
  Mach       -v/c_s, v at face iBC+1 and c_s of the zone above it. <= 0: wall or
             outflow, 0-1: subsonic infall, >= 1: supersonic infall.
  sonic zone first zone above the boundary with Mach < 1 (counting outflow).
             n_sup = number of supersonic zones between boundary and sonic zone.
             n_sup = 0 means the boundary zone itself is subsonic: the boundary
             is "above the sonic point".
  turnaround first face at or above the boundary with v > 0.
"""
import argparse
import os
import sys
import numpy as np
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from run_tests import bound_mass  # same BH-mass estimator as the test suite

plt.style.use(os.path.join(HERE, "../../scripts/matplotlibrc"))
plt.rcParams["legend.fontsize"] = 20
CMU = "/usr/share/texlive/texmf-dist/fonts/opentype/public/cm-unicode/cmunrm.otf"
if os.path.exists(CMU):
    fm.fontManager.addfont(CMU)
    plt.rcParams["font.serif"] = ["CMU Serif"]
R0 = 1.595e8  # rBC_initial [cm]; r/r0 uses this value


def read(path):
    h5 = path if path.endswith(".h5") else os.path.join(path, "output.h5")
    with h5py.File(h5, "r") as f:
        d = {k: f["fields"][k][:] for k in ("radius", "vel", "cs2", "mass")}
        for k in ("time", "inner_boundary"):
            d[k] = f["scalars"][k][:].astype(float if k == "time" else int)
    return d


def analyse(d):
    n, nt = d["vel"].shape
    k = np.arange(nt)
    ib = d["inner_boundary"]-1  # 0-based lowest active face
    with np.errstate(all="ignore"):
        M = -d["vel"]/np.sqrt(np.abs(d["cs2"]))
    z = np.arange(n)[:, None]
    a = {"Mb": M[ib+1, k], "ib": ib}
    sub = (z > ib[None, :]) & (z < n-1) & ~(M >= 1)
    a["zson"] = np.argmax(sub, axis=0)
    out = (z >= ib[None, :]) & (z < n-1) & (d["vel"] > 0)
    a["zturn"] = np.argmax(out, axis=0)
    a["nsup"] = a["zson"]-(ib+1)
    r = d["radius"]
    for name, idx in (("rb", ib), ("rson", a["zson"]), ("rturn", a["zturn"])):
        a[name] = r[idx, k]/R0
    return a


def runs_of(mask):
    """(first, last) index of each run of consecutive True values"""
    i = np.flatnonzero(mask)
    if not len(i):
        return []
    g = np.split(i, np.flatnonzero(np.diff(i) > 1)+1)
    return [(x[0], x[-1]) for x in g]


def shade(ax, t, mask, **kw):
    ax.fill_between(t, 0, 1, where=mask, transform=ax.get_xaxis_transform(), lw=0, **kw)


def report(d, a):
    t, Mb, ib = d["time"], a["Mb"], a["ib"]
    k = np.arange(len(t))
    wall, sub, sup = Mb <= 0, (Mb > 0) & (Mb < 1), Mb >= 1
    print("dumps %d, t = %.3g .. %.3g s | wall/outflow %d, subsonic infall %d, supersonic %d"
          % (len(t), t[0], t[-1], wall.sum(), sub.sum(), sup.sum()))
    vb, vb1 = d["vel"][ib, k], d["vel"][ib+1, k]
    c = np.sum(vb == np.minimum(0, vb1))
    print("v(iBC) == min(0, v(iBC+1)) in %d of %d dumps%s" % (c, len(t),
          "  -> boundary velocity re-clamped every step (build with the re-clamp)"
          if c > 0.99*len(t) else ""))
    s0 = np.argmax(sup)
    print("last wall/outflow dump t=%.1f s; first supersonic dump t=%.1f s (iBC=%d)"
          % (t[wall][-1] if wall.any() else np.nan, t[s0], ib[s0]+1))
    print("regime before the first supersonic dump (iBC range %d-%d): subsonic or wall"
          % (ib[:s0].min()+1, ib[:s0].max()+1))
    ex = runs_of((np.arange(len(t)) > s0) & (Mb < 1))
    print("excursions of Mach < 1 after the first supersonic dump: %d" % len(ex))
    for i, j in ex:
        print("  t = %.1f .. %.1f s (%d dumps), min Mach %.3f, iBC %d -> %d, boundary zone just before: Mach %.1f, "
              "supersonic zones above boundary before/after: %d / %d"
              % (t[i], t[j], j-i+1, Mb[i:j+1].min(), ib[i-1]+1, ib[j]+1, Mb[i-1], a["nsup"][i-1], a["nsup"][i]))
    m = (np.arange(len(t)) > s0) & (a["nsup"] > 0)
    print("after the first supersonic dump, supersonic zones between boundary and sonic point: "
          "min %d, median %d, max %d" % (a["nsup"][s0:].min(), np.median(a["nsup"][s0:]), a["nsup"][s0:].max()))
    dib = np.diff(ib)
    big = np.argsort(dib)[::-1][:4]
    print("largest boundary jumps between dumps: " + "; ".join(
        "%d zones between t=%.1f and %.1f s" % (dib[j], t[j], t[j+1]) for j in sorted(big)))
    mb = bound_mass(d)
    m_in = d["mass"][ib, 0]/1.98892e33
    for tt in (700, 1e3, 1e4, 1e5, t[-1]):
        j = np.argmin(abs(t-tt))
        print("t=%9.1f s: mass inside boundary %.3f, BH estimate (inside + gas with v<v_esc) %.3f Msun"
              % (t[j], m_in[j], mb[j]))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("path")
    p.add_argument("--out", default=os.path.join(HERE, "figures_data"))
    p.add_argument("--tag", default=None)
    o = p.parse_args()
    path = os.path.abspath(o.path)
    tag = o.tag or os.path.basename(os.path.dirname(path) if os.path.basename(path) in ("Data", "output.h5")
                                    or os.path.basename(path).startswith("Data") else path)
    os.makedirs(o.out, exist_ok=True)
    d = read(path)
    a = analyse(d)
    report(d, a)
    t, Mb = d["time"], a["Mb"]
    s = t >= 1
    s0 = np.argmax(Mb >= 1)
    k = np.arange(len(t))
    above = a["nsup"] == 0  # boundary zone subsonic or wall: boundary above the sonic point
    late = runs_of((k > s0) & above)  # excursions after the first supersonic dump

    # 1. Mach number at the boundary vs log t: full range, zoom around Mach 1, and
    # (if any) linear-time zoom on the first excursion below Mach 1
    nrow = 3 if late else 2
    fig, axs = plt.subplots(nrow, 1, figsize=(10, 7*nrow))
    for ax, yl in zip(axs[:2], ((-1, 1.5*Mb.max()), (-0.4, 3))):
        ax.plot(t[s], Mb[s], c="C0")
        ax.axhline(1, c="k", ls="--", lw=2)
        ax.axhspan(-1, 0, color="C3", alpha=0.2, lw=0)
        ax.axhspan(0, 1, color="C1", alpha=0.2, lw=0)
        ax.axvline(t[s0], c="0.4", ls=":", lw=2)
        ax.set(xscale="log", xlim=(1, t[-1]), ylim=yl, ylabel=r"$-v/c_\mathrm{s}$ at iBC+1")
    axs[0].set_yscale("symlog", linthresh=1)
    axs[0].text(2, 6, "supersonic infall", fontsize=22)
    axs[1].text(1.3, -0.3, "wall / outflow", fontsize=22)
    axs[1].text(1.3, 0.55, "subsonic infall", fontsize=22)
    axs[1].text(0.85*t[s0], 1.6, "first Mach$\\,\\geq\\,1$", fontsize=18, rotation=90, ha="right", va="bottom")
    axs[1].set_xlabel(r"$t\ [\mathrm{s}]$")
    if late:
        i, j = late[0]
        w = max(t[j]-t[i], 1.0)
        ax = axs[2]
        m = (t > t[i]-2*w) & (t < t[j]+2*w)
        ax.plot(t[m], Mb[m], "o-", c="C0", ms=5)
        ax.axhline(1, c="k", ls="--", lw=2)
        ax.axhspan(0, 1, color="C1", alpha=0.2, lw=0)
        ib = d["inner_boundary"]
        ax.set(xlabel=r"$t\ [\mathrm{s}]$", ylabel=r"$-v/c_\mathrm{s}$ at iBC+1",
               ylim=(0, 1.15*Mb[m].max()))
        ax.text(0.03, 0.55, "iBC = %d, then %d" % (ib[i-1], ib[j]), transform=ax.transAxes, fontsize=20)
    fig.tight_layout()
    f1 = os.path.join(o.out, "mach_boundary_%s.png" % tag)
    fig.savefig(f1, dpi=100)
    plt.close(fig)

    # 2. boundary against sonic point and turnaround
    fig, axs = plt.subplots(2, 1, figsize=(10, 14), sharex=True)
    ax = axs[0]
    ax.plot(t[s], a["zturn"][s]+1, c="C2", label="turnaround ($v=0$)")
    ax.plot(t[s], a["zson"][s]+1, c="C1", label="sonic zone")
    ax.plot(t[s], a["ib"][s]+1, c="C0", label="inner boundary")
    ax.set(xscale="log", xlim=(1, t[-1]), ylabel="zone index")
    ax.fill_between([], [], [], color="k", alpha=0.15, label="boundary above sonic point")
    ax.legend(loc="upper left")
    if late:
        i, j = late[0]
        e = int(np.floor(np.log10(t[i])))
        ax.annotate(r"$%.2f$–$%.2f\times10^{%d}$ s" % (t[i]/10**e, t[j]/10**e, e), xy=(t[i], a["ib"][i]+1),
                    xytext=(t[i]/80, 120), fontsize=20,
                    arrowprops=dict(arrowstyle="->", lw=2))
    ax = axs[1]
    ax.plot(t[s], a["rturn"][s], c="C2")
    ax.plot(t[s], a["rson"][s], c="C1")
    ax.plot(t[s], a["rb"][s], c="C0")
    ax.set(xscale="log", yscale="log", xlim=(1, t[-1]), xlabel=r"$t\ [\mathrm{s}]$",
           ylabel=r"$r/r_0$")
    for ax in axs:
        shade(ax, t, above, color="k", alpha=0.15)
    fig.tight_layout()
    f2 = os.path.join(o.out, "boundary_sonic_%s.png" % tag)
    fig.savefig(f2, dpi=100)
    plt.close(fig)
    print("wrote", f1, f2)


if __name__ == "__main__":
    main()
