#!/usr/bin/env python3
"""Inner-boundary backreaction tests (radiation on). See Readme.org here.

usage: run_tests.py SNEC_BINARY [--analyze-only]
Needs SNEC_DIR set, and uses ../../parameters as template.
"""
import os, re, shutil, subprocess, sys, tempfile, time
from concurrent.futures import ThreadPoolExecutor
import h5py
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.abspath(os.environ.get("INFALL_RUNS", os.path.join(HERE, "runs")))
C = 2.99792458e10

# t0: switch time; factors are in units of rBC_initial.
CASES = {
    # (the 0.7d50 case was dropped: not needed for the grid, too slow and too weak an explosion)
    # 104 r0 lands on the zone with Ma = 1.06 at t0, one zone below the sonic point
    "E7.0": dict(E="7.0d50", t0=300.0, tend=900.0, dt=0.03, sup=(30, 70, 104), sub=170),
    # naturally subsonic infall near rBC_initial, before any sonic point exists
    "E7.0early": dict(E="7.0d50", t0=8.0, tend=24.0, dt=0.003, sup=(), sub=5),
}
# optional comma-separated subset, e.g. INFALL_CASES=E7.0,E7.0early
if os.environ.get("INFALL_CASES"):
    CASES = {k: CASES[k] for k in os.environ["INFALL_CASES"].split(",")}
FULL = dict(tend=86400.0, every=5.0)  # each BC used from t=0; every 1000 s after 4000 s
GHOST = dict(t0=1.0, tend=40.0, every=0.05, rho=10.0, temp=2.0)


def runs():
    """name -> (energy, tend, dump spacing, namelist)"""
    out = {}
    for c, p in CASES.items():
        def add(name, f=1, dt=p["dt"], p=p, c=c):
            out[f"{c}_{name}"] = (p["E"], p["tend"], p["t0"]/25, dict(
                t_switch=p["t0"], rbc_factor=f, dt_cap=dt))
        add("ref")
        add("noise", dt=p["dt"]/2)
        for f in p["sup"]:
            add(f"super_f{f}", f)
        add(f"sub_f{p['sub']}", p["sub"])
        if not p["sup"]:
            continue
        out[f"{c}_full"] = (p["E"], FULL["tend"], FULL["every"], dict(t_switch=0.0))
        for g in (False, True):
            nml = dict(t_switch=GHOST["t0"])
            if g:
                nml.update(ghost_rho=GHOST["rho"], ghost_temp=GHOST["temp"])
            out[f"{c}_ghost_{'bad' if g else 'ref'}"] = (
                p["E"], GHOST["tend"], GHOST["every"], nml)
    only = os.environ.get("INFALL_ONLY")  # regex on run names, e.g. "_(ref|noise|super|sub)"
    return {k: v for k, v in out.items() if re.search(only, k)} if only else out


def launch(binary, name, spec, cache):
    E, tend, every, nml = spec
    d = os.path.join(RUNS, name)
    if os.path.exists(os.path.join(d, "done")):
        return name, "cached"
    if os.path.exists(os.path.join(d, "out", "output.h5")):
        os.remove(os.path.join(d, "out", "output.h5"))  # SNEC appends
    os.makedirs(os.path.join(d, "out"), exist_ok=True)
    if cache and not os.path.exists(os.path.join(d, "out", "cache")):
        os.symlink(cache, os.path.join(d, "out", "cache"))
    s = open(os.path.join(HERE, "../../parameters")).read()
    for k, v in dict(outdir='"./out/"', final_energy=E, tend=f"{tend}d0",
                     dtout=f"{every*200}d0", dtout_scalar=f"{every*200}d0",
                     dtout_check=f"{every*200}d0").items():
        s, n = re.subn(rf"(?m)^{k}\s*=.*$", lambda m: f"{k} = {v}", s)
        assert n == 1, k
    # extra/overriding parameters, e.g. INFALL_PARAMS="ib_wall_tend=-1.0d0;ib_dt_eta=3.0d-3"
    for kv in filter(None, os.environ.get("INFALL_PARAMS", "").split(";")):
        k, v = (x.strip() for x in kv.split("=", 1))
        s, n = re.subn(rf"(?m)^{k}\s*=.*$", lambda m: f"{k} = {v}", s)
        if n == 0:
            s = s.rstrip("\n") + f"\n{k} = {v}\n"
    open(os.path.join(d, "parameters"), "w").write(s)
    with open(os.path.join(d, "bc_test.nml"), "w") as f:
        f.write("&bctest\n" + "".join(f" {k} = {v}\n" for k, v in nml.items()) + "/\n")
    t_start = time.time()
    with open(os.path.join(d, "log"), "w") as f:
        subprocess.run([binary], cwd=d, stdout=f, stderr=subprocess.STDOUT)
    open(os.path.join(d, "walltime"), "w").write(f"{time.time()-t_start:.1f}\n")
    ok = "tend reached" in open(os.path.join(d, "log")).read()
    if ok:
        open(os.path.join(d, "done"), "w").close()
    return name, "ok" if ok else "FAILED (see log)"


def load(name):
    """Fields and scalars of a run, as (n_zones, n_times) arrays. A run that has
    not finished (no 'done' file) is read from a copy: SNEC closes the file after
    every dump, so a copy made between dumps is consistent; retry if not."""
    src = os.path.join(RUNS, name, "out", "output.h5")
    live = not os.path.exists(os.path.join(RUNS, name, "done"))
    for attempt in range(10):
        try:
            with tempfile.TemporaryDirectory() as tmp:
                path = src
                if live:
                    path = os.path.join(tmp, "output.h5")
                    shutil.copy(src, path)
                with h5py.File(path, "r") as f:
                    d = {k: f["fields"][k][:] for k in
                         ("radius", "vel", "rho", "temp", "press", "lum", "cs2", "mass",
                          "tau", "eps")}
                    for k in ("time", "dtime", "inner_boundary"):
                        d[k] = f["scalars"][k][:]
            break
        except OSError:
            if attempt == 9:
                raise
            time.sleep(3)
    n = min(len(d["time"]), len(d["inner_boundary"]), *(v.shape[-1] for k, v in d.items()
            if v.ndim == 2))  # fields and scalars are appended separately
    d = {k: v[..., :n] for k, v in d.items()}
    _, keep = np.unique(d["time"], return_index=True)
    return {k: v[..., keep] for k, v in d.items()}


def at_times(d, t):
    if len(t) == len(d["time"]) and np.allclose(t, d["time"], rtol=0, atol=1e-9):
        return d
    out = {}
    for k in ("radius", "vel", "rho", "temp", "press", "lum"):
        out[k] = np.array([np.interp(t, d["time"], y) for y in d[k]])
    i = np.clip(np.searchsorted(d["time"], t), 0, len(d["time"])-1)
    out["inner_boundary"] = d["inner_boundary"][i]
    return out


def diff(a, b, Q):
    """Fractional difference; velocity in units of the reference sound speed."""
    with np.errstate(all="ignore"):
        if Q == "vel":
            return np.abs(a["vel"]-b["vel"])/np.sqrt(np.abs(a["cs2"]))
        return np.abs(a[Q]/b[Q]-1)


def bound_mass(d):
    """Estimated BH mass [Msun] vs time: mass inside the boundary plus all gas
    outside it with v(r) < v_esc(r) = sqrt(2Gm/r). Only meaningful after shock
    breakout: before that, gas not yet shocked counts as bound."""
    m = d["mass"][:, 0]
    dm = np.append(np.diff(m), 0.0)
    i = d["inner_boundary"]-1
    live = np.arange(len(m))[:, None] >= i[None, :]
    bound = live & (d["vel"] < np.sqrt(2*6.6742e-8*m[:, None]/d["radius"]))
    return (m[i]+(dm[:, None]*bound).sum(axis=0))/1.98892e33


def unbound(d):
    """Mass [Msun] and energy [erg] (kinetic + internal + gravitational) of the
    gas outside the boundary whose specific energy is positive, vs time."""
    m = d["mass"][:, 0]
    dm = np.diff(m)
    r, v = d["radius"], d["vel"]
    cr = ((r[:-1]**3+r[1:]**3)/2)**(1/3)
    e = 0.5*(0.5*(v[:-1]+v[1:]))**2 + d["eps"][:-1] - 6.6742e-8*(0.5*(m[:-1]+m[1:]))[:, None]/cr
    live = np.arange(len(dm))[:, None] >= (d["inner_boundary"]-1)[None, :]
    u = live & (e > 0)
    return (dm[:, None]*u).sum(axis=0)/1.98892e33, (dm[:, None]*e*u).sum(axis=0)


QS = ("radius", "vel", "rho", "temp", "press")


def read_cons(path):
    """conservation.dat as an array (20 columns); skips a partially written last line"""
    rows = []
    for l in open(path):
        x = l.split()
        if len(x) == 20:
            try:
                rows.append([float(y) for y in x])
            except ValueError:
                pass
    return np.array(rows)


def budget():
    """Wall time, steps and energy budget (conservation.dat, 20-column format)
    of every run; residual in units of the deposited bomb energy."""
    print(f"\n{'run':24s} {'wall [s]':>9s} {'steps':>9s} {'t_end [s]':>9s} {'M_acc':>7s} "
          f"{'E_bomb':>9s} {'res/Eb end':>10s} {'max|res|/Eb':>11s}")
    for name in runs():
        d = os.path.join(RUNS, name)
        cons = os.path.join(d, "out", "conservation.dat")
        if not os.path.exists(cons):
            print(f"{name:24s} no output"); continue
        done = os.path.exists(os.path.join(d, "done"))
        w = os.path.join(d, "walltime")
        wall = "running" if not done else (f"{float(open(w).read()):.0f}" if os.path.exists(w) else
            f"{os.path.getmtime(os.path.join(d, 'done'))-os.path.getmtime(os.path.join(d, 'parameters')):.0f}")
        L = [l for l in open(os.path.join(d, "log"))
             if re.match(r"\s+\d+\s+[0-9.E+-]+\s+[0-9.E+-]+\s+[0-9.E+-]+", l)]
        steps = int(L[-1].split()[0]) if L else -1
        c = read_cons(cons)
        if len(c) == 0:
            print(f"{name:24s} {wall:>9s} {steps:9d}   (no 20-column rows: old format?)"); continue
        eb = c[-1, 16]
        print(f"{name:24s} {wall:>9s} {steps:9d} {c[-1,0]:9.0f} {c[-1,9]/1.98892e33:7.3f} {eb:9.3e} "
              f"{c[-1,19]/eb:+10.4f} {np.abs(c[:,19]).max()/eb:11.4f}")


def analyze():
    budget()
    for c, p in CASES.items():
        if p["sup"]:
            analyze_ghost(c)
            analyze_full(c)
        analyze_moved(c, p)


def analyze_full(c):
    """mass bound to the remnant and unbound gas of the run from t = 0"""
    name = f"{c}_full"
    if not os.path.exists(os.path.join(RUNS, name, "out", "output.h5")):
        print(f"[{c}] full run: no output")
        return
    running = not os.path.exists(os.path.join(RUNS, name, "done"))
    d = load(name)
    mi = d["mass"][d["inner_boundary"]-1, 0]/1.98892e33
    mb = bound_mass(d)
    mu, eu = unbound(d)
    ts = [x for x in (200, 500, 1500, 4000, 2e4, 86400) if x <= d["time"][-1]*1.001]
    ks = [np.argmin(abs(d["time"]-x)) for x in ts]
    print(f"[{c}] full run from t=0{' (STILL RUNNING)' if running else ''}: "
          f"bound mass (mass inside boundary) "
          + ", ".join(f"{d['time'][k]:.0f} s: {mb[k]:.3f} ({mi[k]:.3f})" for k in ks) + " Msun")
    print(f"[{c}]   unbound gas, mass [Msun] / energy [1e50 erg]: "
          + ", ".join(f"{d['time'][k]:.0f} s: {mu[k]:.3f} / {eu[k]/1e50:.3f}" for k in ks))


def analyze_ghost(c):
    a, b = load(f"{c}_ghost_ref"), load(f"{c}_ghost_bad")
    bad = 0
    act = np.arange(a["vel"].shape[0])[:, None] >= a["inner_boundary"][None, :]-1
    same_t = np.array_equal(a["time"], b["time"]) and np.array_equal(
        a["inner_boundary"], b["inner_boundary"])
    n = min(len(a["time"]), len(b["time"]))
    for q in QS + ("lum",):
        bad += np.sum((a[q][:, :n] != b[q][:, :n]) & act[:, :n])
    k = (a["time"] > GHOST["t0"]) & (a["inner_boundary"] > 1)
    i = a["inner_boundary"]
    M = -a["vel"][i, np.arange(len(i))]/np.sqrt(a["cs2"][i, np.arange(len(i))])
    # confirm that the excised zones really were corrupted
    kk = np.where(k)[0]
    ratio = b["rho"][0, kk]/b["rho"][i[kk]-1, kk]
    print(f"\n[{c}] GHOST TEST: same times/iBC: {same_t}; differing active "
          f"values: {bad}; dumps wall/outflow {np.sum(M[k]<=0)}, subsonic "
          f"{np.sum((M[k]>0)&(M[k]<1))}, supersonic {np.sum(M[k]>=1)}; "
          f"ghost/active density in corrupted run {ratio.min():.3g}-{ratio.max():.3g}")


def analyze_moved(c, p):
    ref = load(f"{c}_ref")
    t = ref["time"]
    k0 = np.argmin(np.abs(t-p["t0"]))
    r0 = ref["radius"][0, 0]
    z = np.arange(ref["vel"].shape[0])
    with np.errstate(all="ignore"):
        M0 = -ref["vel"][:, k0]/np.sqrt(np.abs(ref["cs2"][:, k0]))
    # skip the outermost zone, where cs2 = 0
    live = (z >= ref["inner_boundary"][k0]-1) & (z < len(z)-1)
    stag = z[live & (ref["vel"][:, k0] > 0)][0]
    sup0 = z[live & (M0 > 1) & (z < stag)]
    sonic = sup0[-1]+1 if len(sup0) else ref["inner_boundary"][k0]
    # only zones the shock crossed before t0: avoids comparing a moving jump
    shock = z[live][:-1][np.argmin(np.diff(ref["vel"][live, k0]))]
    fsub = z[live & (ref["radius"][:, k0] >= p["sub"]*r0)][0]
    stag = z[live & (ref["vel"][:, k0] > 0)][0]
    trap = (-ref["vel"]*ref["tau"]/C)[fsub, k0]
    print(f"[{c}] t0={t[k0]:.1f} s: sonic r/r0={ref['radius'][sonic,k0]/r0:.0f} "
          f"(zone {sonic}), stagnation {ref['radius'][stag,k0]/r0:.0f} (zone {stag}), "
          f"subsonic boundary zone {fsub}: Mach {M0[fsub]:.2f}, -v tau/c {trap:.1e}")
    for f in list(p["sup"])+[p["sub"]]:
        fz = z[live & (ref["radius"][:, k0] >= f*r0)][0]
        print(f"[{c}]   boundary requested at {f} r0 lands on zone {fz}, r/r0 = "
              f"{ref['radius'][fz, k0]/r0:.1f}, Mach there {M0[fz]:.2f}")
    cs = np.sqrt(np.abs(ref["cs2"]))
    print(f"{'run':16s} {'dt match':8s} | max, zones outside fence and inside shock(t0):"
          + " ".join(f"{q:>8s}" for q in QS) + f" {'dv/cs':>8s} | signed dP/P at max, r/r0 and t there")
    names = ["noise"]+[f"super_f{f}" for f in p["sup"]]+[f"sub_f{p['sub']}"]
    for nme in names:
        if not os.path.exists(os.path.join(RUNS, f"{c}_{nme}", "done")):
            print(nme, "did not finish"); continue
        raw = load(f"{c}_{nme}")
        dtm = len(raw["time"]) == len(t) and np.allclose(raw["time"], t, rtol=0, atol=1e-9)
        x = at_times(raw, t)
        issub = nme.startswith("sub")
        fence = max(sonic, fsub)+5 if issub else sonic+5
        # a shell counts until it reaches the boundary in either run
        ib = np.maximum(ref["inner_boundary"], x["inner_boundary"])
        sel = (z[:, None] >= np.maximum(fence, ib[None, :]+2)) & (t[None, :] > t[k0]) \
            & (z[:, None] < shock-10)
        E = {q: np.where(sel, diff(ref, x, q), 0) for q in QS}
        w = np.unravel_index(np.argmax(E['press']), E['press'].shape)
        dvc = np.where(sel & (cs > 0), np.abs(x["vel"]-ref["vel"])/np.where(cs > 0, cs, 1), 0).max()
        print(f"{nme:16s} {str(dtm):8s} | {'':44s}"
              + " ".join(f"{E[q].max():8.1e}" for q in QS) + f" {dvc:8.1e}"
              + f" | {x['press'][w]/ref['press'][w]-1:+.1e}, {ref['radius'][w]/r0:.0f}, {t[w[1]]:.0f} s")


if __name__ == "__main__":
    if "--analyze-only" not in sys.argv:
        binary = os.path.abspath(sys.argv[1])
        cache = os.environ.get("SNEC_OPACITY_CACHE")
        with ThreadPoolExecutor(int(os.environ.get("NPROC", 8))) as ex:
            for r in ex.map(lambda kv: launch(binary, *kv, cache), runs().items()):
                print(*r, flush=True)
    analyze()
