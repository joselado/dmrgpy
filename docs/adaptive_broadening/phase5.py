"""Phase 5 of docs/adaptive_broadening_plan.md: the measurement that
decides the default of adaptive broadening in nrgspectral.impurity_didv
and nrgspectral.stm_spectrum.

One run computes one case, a model at one point with one kernel, in its
own process, so that the peak memory is that of the case:

    python phase5.py run <case> [--out DIR]     # one case, writes DIR/<case>.npz
    python phase5.py list [--small|--full]      # the names of the cases
    python phase5.py task <k> <ntasks> [--full] [--out DIR]
                                                # the cases of task k, each
                                                # in a new process
    python phase5.py table [--out DIR]          # the numbers of every case

A case is model:point:kind. kind "fixed" and "adaptive" call the public
function at nz of the point and at b of alpha = 1, 1.44, 1.73 (the
default b) and 2, with keep_check; "ref32" and "ref64" are the fixed
kernel at nz = 32 and 64 with b nz of the default. The poles of one
process are computed once (a cache on impurity_poles and chain_poles),
so the b values after the first cost only the kernel. Run with BLAS
pinned to one thread.
"""
import functools
import os
import resource
import subprocess
import sys
import time
import warnings

import numpy as np

from dmrgpy import capabilities
from dmrgpy import nrgspectral as ns
from dmrgpy import ysr

warnings.simplefilter("ignore", capabilities.ExperimentalWarning)

HERE = os.path.dirname(os.path.abspath(__file__))
ALPHAS = (1.0, 1.44, 1.73, 2.0)


# ---------------------------------------------------------------- models
def modes(m):
    a, Z, I = np.array([[0.0, 1.0], [0.0, 0.0]]), np.diag([1.0, -1.0]), np.eye(2)
    out = []
    for k in range(m):
        M = np.ones((1, 1))
        for o in [Z]*k + [a] + [I]*(m - k - 1):
            M = np.kron(M, o)
        out.append(M)
    return out


def orbital(ed, U, B=0.0):
    """One Anderson orbital, a Zeeman field B on it (both spin tips)."""
    cu, cd = modes(2)
    nu, nd = cu.T @ cu, cd.T @ cd
    H = ed*(nu + nd) + U*nu @ nd - 0.5*B*(nu - nd)
    E, F, ops = ns.dense_cluster_blocks(H, [cu], [cd])
    if B == 0.0:
        return ns.fermion_impurity_shell(E, F, ops)
    ops = {"d_up": (1, F[1], 1.0), "d_dn": (-1, F[-1], 1.0)}
    return ns.fermion_impurity_shell(E, F, ops, flip=False)


def spin_pair(ed, U, Js, U0=1.0):
    """The Anderson orbital (orbital 1, the one on the metal) with an
    exchange Js S0.S1 to a spin 1/2, orbital 0 at half filling with U0."""
    c = modes(4)
    cu, cd = [c[0], c[2]], [c[1], c[3]]
    n = [(a.T @ a, b.T @ b) for a, b in zip(cu, cd)]
    H = -0.5*U0*(n[0][0] + n[0][1]) + U0*n[0][0] @ n[0][1]
    H = H + ed*(n[1][0] + n[1][1]) + U*n[1][0] @ n[1][1]
    sz = [0.5*(u - d) for u, d in n]
    sp = [a.T @ b for a, b in zip(cu, cd)]
    H = H + Js*(sz[0] @ sz[1] + 0.5*(sp[0] @ sp[1].T + sp[0].T @ sp[1]))
    return ns.fermion_impurity_shell(*ns.dense_cluster_blocks(H, cu, cd))


def continuum(w, ed, G, D=1.0):
    """A(w) per spin of the resonant level on the flat band [-D, D]."""
    shift = G/np.pi*np.log(np.abs((D + w)/(D - w)))
    return G/np.pi/((w - ed - shift)**2 + G**2)


def thermal_continuum(V, ed, G, T):
    """dI/dV of the resonant level with the Fermi function of the tip."""
    out = np.zeros(len(V))
    x = (np.arange(-40*64, 40*64) + 0.5)*T/64
    k = 1.0/(4.0*T*np.cosh(x/(2.0*T))**2)
    for i, v in enumerate(V):
        out[i] = np.sum(continuum(v + x, ed, G)*k)*T/64
    return out


def haldane_tk(U, G):
    return np.sqrt(U*G/2)*np.exp(-np.pi*U/(8*G) + np.pi*G/(2*U))


def loggrid(lo, hi, per=200):
    w = np.geomspace(lo, hi, int(per*np.log10(hi/lo)) + 1)
    return np.concatenate([-w[::-1], w])


U_K, G_K = 0.1, 0.1/16 # the Kondo orbital, U/Gamma = 16
TK_K = haldane_tk(U_K, G_K) # 3.7e-5 (Haldane), the unit of B and Js
JC = 0.3 # the Kondo spin of stm_spectrum, J of the continuum (rho = 1/2)


def stm_tk():
    """Wilson's T_K of the Kondo spin, J = JC A_Lambda on the mean mesh
    at Lambda 4 (it does not depend on Lambda)."""
    from dmrgpy import nrgthermo
    J = JC*ysr.lambda_factor(4.0)
    return nrgthermo.kondo_temperature(nrgthermo.kondo_nrg(
        70, J=J, Lambda=4.0, mesh="mean", keep=400))["T_K"]


# ------------------------------------------------------------- the points
# impurity_didv: its defaults (Lambda 2, nz 8, b 0.15, keep 2000, zp), D=1
DIDV = dict(Lambda=2.0, nz=8, b=0.15, D=1.0)
# stm_spectrum: its defaults (Lambda 4, nz 4, b 0.6, keep 400, mean) and
# the production point of the plan (Lambda 2, nz 8, b 0.15)
STM = {"s": dict(Lambda=4.0, nz=4, b=0.6),
       "p": dict(Lambda=2.0, nz=8, b=0.15)}


def didv_model(model):
    """(start, Gamma, T, spin_factor, es, extra keywords, meta) of an
    impurity_didv model."""
    if model.startswith("level"):
        # level<r>: eps_d = -r Gamma, Gamma = 1e-3; levelT: T = Gamma/2
        G = 1e-3
        if model == "levelT":
            ed, T = -0.05, 5e-4
            es = np.concatenate([-np.geomspace(0.9, 1e-4, 400),
                                 np.linspace(-1e-4, 1e-4, 41)[1:-1],
                                 np.geomspace(1e-4, 0.9, 400),
                                 np.linspace(ed - 8*G, ed + 8*G, 321)])
        else:
            ed, T = -float(model[5:])*G, 0.0
            es = np.concatenate([loggrid(1e-6, 0.9),
                                 np.linspace(ed - 8*G, ed + 8*G, 321)])
        es = np.unique(es)
        return (orbital(ed, 0.0), G, T, 1.0, es, dict(n=40),
                dict(ed=ed, G=G))
    if model == "kondo":
        es = loggrid(1e-8, 0.9)
        return (orbital(-U_K/2, U_K), G_K, 0.0, 2.0, es, dict(n=60),
                dict(TK=TK_K))
    if model.startswith("zeeman"):
        B = float(model[6:])*TK_K
        es = loggrid(B/100, 0.9)
        n = int(np.ceil(2*np.log(1.0/(B/1e3))/np.log(2.0))) + 2
        return (orbital(-U_K/2, U_K, B), G_K, 0.0, 1.0, es,
                dict(n=n, su2=False), dict(TK=TK_K, B=B))
    if model == "pair":
        Js = 30*TK_K
        es = loggrid(Js/300, 0.9)
        n = int(np.ceil(2*np.log(1.0/(Js/1e4))/np.log(2.0))) + 2
        return (spin_pair(-U_K/2, U_K, Js), G_K, 0.0, 2.0, es, dict(n=n),
                dict(TK=TK_K, Js=Js))
    raise ValueError(model)


def stm_model(model, Lam):
    """(keywords of stm_spectrum, es, meta) of a model of stm_spectrum."""
    TK = float(os.environ.get("PHASE5_STM_TK", "nan"))
    if not np.isfinite(TK):
        TK = stm_tk()
    J = JC*ysr.lambda_factor(Lam)
    if model.startswith("szee"):
        B = float(model[4:])*TK
        es = loggrid(B/50, 1.0)
        n = int(np.ceil(2*np.log(1.0/(B/1e3))/np.log(Lam))) + 2
        return (dict(ns=1, n=n, JK=J, B=B), es, dict(TK=TK, B=B))
    if model == "spair":
        Js = 30*TK
        es = loggrid(Js/300, 1.0)
        n = int(np.ceil(2*np.log(1.0/(Js/1e4))/np.log(Lam))) + 2
        return (dict(ns=2, n=n, JK=J, Js=Js), es, dict(TK=TK, Js=Js))
    raise ValueError(model)


# ------------------------------------------------------------ the runner
def _freeze(x):
    if x is None or isinstance(x, (bool, int, float, str, np.integer,
                                   np.floating)):
        return x
    if isinstance(x, (tuple, list)):
        return tuple(_freeze(y) for y in x)
    if isinstance(x, dict):
        return tuple(sorted((k, _freeze(v)) for k, v in x.items()))
    if isinstance(x, np.ndarray):
        return (x.shape, hash(x.tobytes()))
    return type(x).__name__ # the start shell, a conversion to multiplets


def memo(f):
    """The poles of one process, computed once for every b (the
    signature stays that of f, which impurity_didv reads)."""
    cache = {}

    @functools.wraps(f)
    def g(*a, **kw):
        key = (_freeze(a), _freeze(kw))
        if key not in cache:
            cache[key] = f(*a, **kw)
            g.computed += 1
        return cache[key]
    g.computed = 0
    return g


ns.impurity_poles = memo(ns.impurity_poles)
ns.chain_poles = memo(ns.chain_poles)


def peak_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024.0


def _call(f, *a, **kw):
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        t0 = time.time()
        out = f(*a, **kw)
        dt = time.time() - t0
    msg = sorted(set(str(w.message)[:160] for w in rec
                     if issubclass(w.category, RuntimeWarning)))
    return out, dt, msg


def _certs(info, adaptive):
    """The scalar certificates of an info dict."""
    def first(x):
        if isinstance(x, dict):
            v = [y for y in x.values() if y is not None]
            return max(v) if v else np.nan
        return np.nan if x is None else x
    c = dict(comb=first(info.get("comb")), alpha=info.get("alpha", np.nan),
             keep_change=first(info.get("keep_change")))
    if adaptive:
        nar = info.get("narrowest") or {}
        c.update(narrow_ratio=nar.get("ratio", np.nan),
                 narrow_b=nar.get("b", np.nan),
                 b_min_share=nar.get("b_min_share", np.nan),
                 negative=first(info.get("negative")),
                 ambiguity=first(info.get("slope_ambiguity")))
    return c


def narrow_pinned(es, info, b, b_min, T, frac):
    """The narrowest of _adaptive_checks among the poles narrowed below
    frac b only: their smallest width over the spacing of es (inf when
    there is none that carries NARROW_SHARE of the |W| in the range)."""
    a = np.abs(es[es != 0.0])
    lo, hi = np.min(a), np.max(a)
    best = np.inf
    for r in info["results"]:
        for name in r.by_operator:
            om, wt = r.by_operator[name]
            sn = r.sens_by_operator[name]
            inside = (np.abs(om) >= lo) & (np.abs(om) <= hi) & (om != 0.0)
            om, wt, sn = om[inside], wt[inside], sn[inside]
            if not len(om):
                continue
            w0 = ns._curve_omega0(om, T, r.omega_n[-1], None, True)
            bk = ns.adaptive_widths(b, sn, om, w0, b_min)
            aW = np.abs(wt)
            share = (aW >= ns.NARROW_SHARE*np.sum(aW)) & (bk < frac*b)
            if not np.any(share):
                continue
            width = bk*np.abs(om)
            if T > 0.0:
                width = np.maximum(width, T)
            ratio = width/ns._es_spacing(es, om)
            best = min(best, float(np.min(ratio[share])))
    return best


def run_case(case, out):
    model, point, kind = case.split(":")
    adaptive = kind.startswith("adaptive")
    rec = dict(case=case)
    t_all = time.time()
    if point.startswith("d"): # impurity_didv
        p = dict(DIDV)
        keep = int(point[1:])
        start, G, T, sf, es, extra, meta = didv_model(model)
        nz0, b0, Lam = p["nz"], p["b"], p["Lambda"]
        base = dict(Lambda=Lam, D=p["D"], keep=keep, spin_factor=sf, **extra)

        def call(es, nz, b, **kw):
            e, A, info = ns.impurity_didv(es, start, G, T, nz=nz, b=b,
                                          **dict(base, **kw))
            return sum(A.values()), info
    else: # stm_spectrum
        p = dict(STM[point[0]])
        keep = int(point[1:])
        Lam, nz0, b0 = p["Lambda"], p["nz"], p["b"]
        kw0, es, meta = stm_model(model, Lam)
        T = 0.0
        base = dict(Lambda=Lam, keep=keep, **kw0)

        def call(es, nz, b, **kw):
            e, A, info = ns.stm_spectrum(es, nz=nz, b=b, **dict(base, **kw))
            return A, info
    if kind.endswith("x2"): # twice the twists at the default b
        nz0 = 2*nz0
    rec.update(meta, keep=keep, Lambda=Lam, nz=nz0, b0=b0, T=T)
    rec["es"] = es
    if kind.startswith("ref"):
        nz = int(kind[3:])
        (A, info), dt, msg = _call(call, es, nz, b0*nz0/nz)
        rec.update(A=A, time=dt, peak_mb=peak_mb(), warnings=msg,
                   comb=_certs(info, False)["comb"])
    else:
        alphas = ALPHAS if not kind.endswith("x2") else (b0*nz0/np.log(Lam),)
        bs = [a*np.log(Lam)/nz0 for a in alphas]
        if not kind.endswith("x2"):
            bs[ALPHAS.index(1.73)] = b0 # the default b exactly
        else:
            bs = [b0]
        (A, info), dt, msg = _call(call, es, nz0, b0, adaptive=adaptive)
        rec.update(time=dt, peak_mb=peak_mb(), warnings_default=msg)
        t0 = time.time()
        for i, b in enumerate(bs):
            (A, info), _, msg = _call(call, es, nz0, b, adaptive=adaptive,
                                      keep_check=True)
            rec["A_%d" % i] = A
            rec["warnings_%d" % i] = msg
            for k, v in _certs(info, adaptive).items():
                rec.setdefault(k, []).append(v)
        rec["time_keep_check"] = time.time() - t0
        rec["b"] = np.array(bs)
        rec["alphas"] = np.array(alphas)
        if kind == "adaptive": # the warnings of a default call on grids people use
            scale = meta.get("B", meta.get("Js", meta.get("TK", 1e-3)))
            grids = dict(log60=np.concatenate([-np.logspace(0, -8, 60),
                                               np.logspace(-8, 0, 60)]),
                         lin201=np.linspace(-5*scale, 5*scale, 201))
            if "ed" in meta:
                grids["lin201"] = np.linspace(-2*abs(meta["ed"]) - 0.01,
                                              2*abs(meta["ed"]) + 0.01, 201)
            for g, eg in grids.items():
                (A, info), _, msg = _call(call, eg, nz0, b0, adaptive=True)
                rec["grid_%s_warnings" % g] = msg
                rec["grid_%s_narrow" % g] = _certs(info, True)["narrow_ratio"]
                for frac in (0.5, 0.25):
                    rec["grid_%s_pinned_%g" % (g, frac)] = narrow_pinned(
                        eg, info, b0, ns.B_MIN, T, frac)
    rec["poles_computed"] = ns.impurity_poles.computed + ns.chain_poles.computed
    rec["wall"] = time.time() - t_all
    rec["peak_mb_end"] = peak_mb()
    np.savez_compressed(os.path.join(out, case.replace(":", "_") + ".npz"),
                        **{k: np.asarray(v, dtype=object)
                           if isinstance(v, list) and v
                           and isinstance(v[0], str) else np.asarray(v)
                           for k, v in rec.items()})
    print("%s: %.0f s for the default call, %.0f MB, wall %.0f s"
          % (case, rec["time"], rec["peak_mb"], rec["wall"]), flush=True)


# ------------------------------------------------------------- the cases
def cases(size):
    """The cases of a size, heaviest first within each group."""
    out = []
    if size == "small":
        dpts, spts, refs = ["d1000"], ["s400", "p1000"], ["ref32"]
    else:
        dpts, spts = ["d2000", "d4000"], ["s400", "s2000", "p2000"]
        refs = ["ref32", "ref64"]
    dmodels = ["level50", "level10", "level3", "level0", "kondo",
               "zeeman10", "zeeman100", "pair", "levelT"]
    x2 = ("level50", "levelT", "kondo", "zeeman100", "pair", "szee100",
          "spair") # twice the twists at the default b
    for m in dmodels:
        for pt in dpts:
            kinds = ["fixed", "adaptive"]
            if not m.startswith("level") or m == "level50":
                kinds += refs # the reference of the models without one
            if m in x2 and (m != "levelT" or pt == dpts[0]):
                kinds += ["fixedx2", "adaptivex2"]
            out += ["%s:%s:%s" % (m, pt, k) for k in kinds]
    for m in ["szee10", "szee100", "spair"]:
        for pt in spts:
            kinds = ["fixed", "adaptive"] + refs
            if m in x2:
                kinds += ["fixedx2", "adaptivex2"]
            out += ["%s:%s:%s" % (m, pt, k) for k in kinds]
    return out


# ------------------------------------------------------------ the table
def _load(out):
    d = {}
    for f in sorted(os.listdir(out)):
        if f.endswith(".npz") and f.count("_") >= 2:
            z = np.load(os.path.join(out, f), allow_pickle=True)
            d[str(z["case"])] = {k: z[k] for k in z.files}
    return d


def _window(model, r):
    """The biases of the feature of a model, and its name."""
    es = r["es"]
    a = np.abs(es)
    if model.startswith("level"):
        ed, G = float(r["ed"]), float(r["G"])
        return np.abs(es - ed) < 6*G
    if model == "kondo":
        TK = float(r["TK"])
        return (a > TK/30) & (a < 30*TK)
    if "zee" in model:
        B = float(r["B"])
        return (a > B/4) & (a < 4*B)
    Js = float(r["Js"])
    return (a > Js/4) & (a < 4*Js)


def _reference(model, r, refs):
    if model.startswith("level"):
        ed, G, T = float(r["ed"]), float(r["G"]), float(r["T"])
        if T > 0.0:
            return thermal_continuum(r["es"], ed, G, T), "exact"
        return continuum(r["es"], ed, G), "exact"
    for k in ("ref64", "ref32"):
        if k in refs:
            return refs[k]["A"], k
    return None, None


def _err(A, ref, sel):
    return (np.linalg.norm(A[sel] - ref[sel])/np.linalg.norm(ref[sel]),
            np.max(np.abs(A[sel] - ref[sel]))/np.max(np.abs(ref[sel])))


def _peaks(es, A, sel):
    out = []
    for side in (es > 0, es < 0):
        m = sel & side
        k = np.argmax(A[m])
        out.append((abs(es[m][k]), A[m][k]))
    return out


def table(out):
    d = _load(out)
    groups = {}
    for c in d:
        m, pt, kind = c.split(":")
        groups.setdefault((m, pt), {})[kind] = d[c]
    for (m, pt), g in sorted(groups.items()):
        r0 = g.get("fixed", g.get("adaptive"))
        if r0 is None:
            continue
        refs = {k: v for k, v in g.items() if k.startswith("ref")}
        ref, rname = _reference(m, r0, refs)
        sel = _window(m, r0)
        print("== %s at %s (keep %d, Lambda %g, nz %d), reference %s"
              % (m, pt, int(r0["keep"]), float(r0["Lambda"]), int(r0["nz"]),
                 rname))
        if "ref32" in refs and "ref64" in refs:
            e = _err(refs["ref32"]["A"], refs["ref64"]["A"], sel)
            print("   ref32 against ref64: rms %.3g, max %.3g" % e)
        for k, v in sorted(refs.items()):
            line = "   %s: %.0f s, %.0f MB, comb %.3g" % (
                k, float(v["time"]), float(v["peak_mb"]), float(v["comb"]))
            if rname == "exact": # the reference against the continuum
                line += ", against the exact curve rms %.3f max %.3f" % _err(
                    v["A"], ref, sel)
            print(line)
        if ref is None:
            continue
        for kind in ("fixed", "adaptive", "fixedx2", "adaptivex2"):
            if kind not in g:
                continue
            r = g[kind]
            if kind.endswith("x2"):
                print("   %s (nz %d):" % (kind, int(r["nz"])))
            print("   %s: default call %.1f s, %.0f MB; keep checks %.0f s; "
                  "warnings of the default call: %d" % (
                      kind, float(r["time"]), float(r["peak_mb"]),
                      float(r["time_keep_check"]),
                      len(r["warnings_default"])))
            for i, al in enumerate(r["alphas"]):
                A = r["A_%d" % i]
                rms, mx = _err(A, ref, sel)
                line = ("     alpha %.2f b %.3f: rms %.3f max %.3f comb %.3f "
                        "keep_change %.3f" % (al, r["b"][i], rms, mx,
                                              r["comb"][i],
                                              r["keep_change"][i]))
                if m.startswith("level"):
                    line += " peak %.3f" % (np.max(A[sel])/np.max(ref[sel]))
                if "zee" in m:
                    B = float(r["B"])
                    pa, pr = _peaks(r["es"], A, sel), _peaks(r["es"], ref,
                                                              sel)
                    line += " peaks/B %.3f %.3f (ref %.3f %.3f) heights/ref " \
                            "%.3f %.3f" % (pa[0][0]/B, pa[1][0]/B, pr[0][0]/B,
                                           pr[1][0]/B, pa[0][1]/pr[0][1],
                                           pa[1][1]/pr[1][1])
                if m == "kondo":
                    G = G_K
                    lo = np.argmin(np.abs(np.abs(r["es"]) - float(r["TK"])/100))
                    line += " pi G A(T_K/100)/2 %.3f (ref %.3f)" % (
                        np.pi*G*A[lo]/2, np.pi*G*ref[lo]/2)
                    hub = (np.abs(r["es"]) > U_K/8) & (np.abs(r["es"]) < U_K)
                    line += "; Hubbard bands rms %.3f max %.3f" % _err(
                        A, ref, hub)
                if kind.startswith("adaptive"):
                    line += " narrow %.2f b_min share %.2f negative %.1e" % (
                        r["narrow_ratio"][i], r["b_min_share"][i],
                        r["negative"][i])
                print(line)
            if kind == "adaptive":
                for gname in ("log60", "lin201"):
                    k = "grid_%s_warnings" % gname
                    if k in r:
                        pin = [float(r.get("grid_%s_pinned_%g" % (gname, f),
                                           np.nan)) for f in (0.5, 0.25)]
                        print("     default call on %s: narrow %.2f (r < 1/2 "
                              "%.2f, r < 1/4 %.2f), warnings %s"
                              % (gname, float(r["grid_%s_narrow" % gname]),
                                 pin[0], pin[1], [w[:60] for w in r[k]]))


def main(argv):
    out = HERE
    if "--out" in argv:
        out = argv[argv.index("--out") + 1]
    os.makedirs(out, exist_ok=True)
    size = "full" if "--full" in argv else "small"
    if argv[1] == "run":
        run_case(argv[2], out)
    elif argv[1] == "list":
        print("\n".join(cases(size)))
    elif argv[1] == "table":
        table(out)
    elif argv[1] == "task": # task k of ntasks: every ntasks-th case
        k, nt = int(argv[2]), int(argv[3])
        todo = [c for i, c in enumerate(cases(size)) if i % nt == k]
        for c in todo:
            if os.path.exists(os.path.join(out, c.replace(":", "_")
                                           + ".npz")):
                continue
            subprocess.call([sys.executable, os.path.abspath(__file__),
                             "run", c, "--out", out])
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv)
