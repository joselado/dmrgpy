"""The route of nrgspectral.impurity_didv on the six-orbital hub cluster
of bench_hub6.py: su2="auto" (the NRG on multiplets) against su2=False
(the abelian route), and the keep error of one twist against a converged
reference.

usage:
    python bench_didv.py didv ROUTE KEEP T [NZ]   ROUTE auto or abelian
    python bench_didv.py poles ROUTE KEEP T [Z]   one twist (impurity_poles)
    python bench_didv.py compare A.npz B.npz [REF.npz]

didv times one impurity_didv (nz twists, default 8, b = 0.15) and writes
didv_<route>_k<KEEP>_T<T>.npz: the curve of each tip on ES of ladder.py,
the binned poles and omega_N of every twist, comb, share, the kept states
and multiplets per shell, the time and the peak resident memory. poles
writes poles_<route>_k<KEEP>_T<T>_z<Z>.npz with the binned poles of one
twist. compare reads two such files (didv or poles) and prints, for the
twist they share (z = 0 unless all files are didv runs, then the
average), the largest difference of their curves in units of the peak;
with REF it prints the difference of each to the reference, the keep
error. Every
curve is recomputed from the poles with one floor, that of the
didv run, as impurity_didv reads it. Run with BLAS on one thread."""

import numpy as np

import json
import os
import resource
import sys
import time
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import bench_hub6 # noqa: E402
from bench_hub6 import ladder # noqa: E402
from dmrgpy import nrgspectral # noqa: E402

B_DIDV = 0.15 # the default b of impurity_didv


def start_shell():
    """The hub cluster of six orbitals with the total S^+ between its
    eigenstates (bench_hub6.build), one tip on orbital 0."""
    ns, kind = 6, "hub"
    model = ladder.synthetic(kind, ns, ladder.MODELS[kind]["seed"])
    E, F, ops, Sp, mu = bench_hub6.build(model, ladder.tip_dict(ns, 1))
    return nrgspectral.fermion_impurity_shell(E, F, ops, Sp=Sp, mu=mu)


def chain_kw(keep):
    return dict(n=ladder.NWILSON, Lambda=ladder.LAMBDA, D=ladder.D,
                mesh="zp", keep=keep, keep0=None)


def save(tag, row, res, extra):
    arrays = dict(extra)
    for k, r in enumerate(res):
        for name, (om, wt) in r.by_operator.items():
            arrays["om_%d_%s" % (k, name)] = om
            arrays["w_%d_%s" % (k, name)] = wt
        arrays["omegaN_%d" % k] = np.array(r.omega_n[-1])
        arrays["nkept_%d" % k] = r.nkept
        if getattr(r, "nkept_multiplets", None) is not None:
            arrays["nmult_%d" % k] = r.nkept_multiplets
    np.savez(os.path.join(os.getcwd(), tag + ".npz"),
             meta=np.array(json.dumps(row)), es=ladder.ES, **arrays)
    print(json.dumps(row), flush=True)


def run_didv(route, keep, T, nz):
    st = start_shell()
    su2 = "auto" if route == "auto" else False
    t0 = time.time()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        es, A, info = nrgspectral.impurity_didv(
            ladder.ES, st, ladder.MODELS["hub"]["Gamma"], T, nz=nz, b=B_DIDV,
            su2=su2, **chain_kw(keep))
    dt = time.time() - t0
    res = info["results"]
    row = dict(kind="didv", route=route, keep=keep, T=T, nz=nz, time=dt,
               maxrss_gb=resource.getrusage(
                   resource.RUSAGE_SELF).ru_maxrss/1e6,
               su2=bool(info["su2"]), comb=info["comb"], share=info["share"],
               z=[float(z) for z in info["z"]],
               nshells=[int(r.nshells) for r in res],
               nkept_max=int(max(np.max(r.nkept) for r in res)))
    extra = {"A_" + k: v for k, v in A.items()}
    extra["z"] = np.asarray(info["z"])
    save("didv_%s_k%d_T%g" % (route, keep, T), row, res, extra)


def run_poles(route, keep, T, z):
    st = start_shell()
    su2 = "auto" if route == "auto" else False
    t0 = time.time()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = nrgspectral.impurity_poles(st, ladder.MODELS["hub"]["Gamma"],
                                       z=z, T=T, su2=su2, **chain_kw(keep))
    dt = time.time() - t0
    row = dict(kind="poles", route=route, keep=keep, T=T, z=z, time=dt,
               maxrss_gb=resource.getrusage(
                   resource.RUSAGE_SELF).ru_maxrss/1e6,
               su2=bool(r.su2), nshells=int(r.nshells),
               nkept_max=int(np.max(r.nkept)),
               nmult_max=int(np.max(getattr(r, "nkept_multiplets",
                                            r.nkept))))
    save("poles_%s_k%d_T%g_z%g" % (route, keep, T, z), row, [r],
         {"z": np.array([z])})


def twist_curves(f, floor):
    """{name: [curve of each twist]} of a file, on ES with one floor."""
    meta = json.loads(str(f["meta"]))
    T = meta["T"]
    out = {}
    k = 0
    while "omegaN_%d" % k in f.files:
        for key in f.files:
            pre = "om_%d_" % k
            if key.startswith(pre):
                name = key[len(pre):]
                out.setdefault(name, []).append(2.0*nrgspectral.curve(
                    ladder.ES, f[key], f["w_%d_%s" % (k, name)], T=T,
                    omega_N=float(f["omegaN_%d" % k]), b=B_DIDV,
                    floor=floor))
        k += 1
    return out


def compare(fa, fb, fref=None):
    files = [np.load(x) for x in (fa, fb) + ((fref,) if fref else ())]
    metas = [json.loads(str(f["meta"])) for f in files]
    didv = [m for m in metas if m["kind"] == "didv"]
    # one floor for all: that of the didv run (the largest omega_N over
    # its twists), else that of the first file
    oms = [float(f[k]) for f, m in zip(files, metas) if m["kind"] == "didv"
           for k in f.files if k.startswith("omegaN_")]
    if not oms:
        oms = [float(files[0]["omegaN_0"])]
    floor = nrgspectral.FLOOR*max(oms)
    both_didv = len(didv) == len(files) # every file a twist average
    curves = []
    for f, m in zip(files, metas):
        c = twist_curves(f, floor)
        if both_didv:
            curves.append({k: np.mean(v, axis=0) for k, v in c.items()})
        else: # the twist z = 0, the first of a didv run
            zs = list(f["z"])
            curves.append({k: v[zs.index(0.0)] for k, v in c.items()})
    T = metas[0]["T"]
    sel = np.abs(ladder.ES) > floor if T == 0.0 else np.ones(len(ladder.ES),
                                                            bool)
    out = dict(T=T, floor=floor, what="average" if both_didv else "z=0")
    for name in curves[0]:
        a, b = curves[0][name][sel], curves[1][name][sel]
        top = np.max(np.abs(b))
        out["a-b " + name] = float(np.max(np.abs(a - b))/top)
        if fref:
            r = curves[2][name][sel]
            top = np.max(np.abs(r))
            out["a-ref " + name] = float(np.max(np.abs(a - r))/top)
            out["b-ref " + name] = float(np.max(np.abs(b - r))/top)
    out["routes"] = [(m["route"], m["keep"], round(m["time"], 1),
                      round(m["maxrss_gb"], 2)) for m in metas]
    print(json.dumps(out))


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "compare":
        compare(*sys.argv[2:])
    elif what == "didv":
        run_didv(sys.argv[2], int(sys.argv[3]), float(sys.argv[4]),
                 int(sys.argv[5]) if len(sys.argv) > 5 else 8)
    else:
        run_poles(sys.argv[2], int(sys.argv[3]), float(sys.argv[4]),
                  float(sys.argv[5]) if len(sys.argv) > 5 else 0.0)
