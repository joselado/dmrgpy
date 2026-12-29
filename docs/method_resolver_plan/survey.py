"""Every case of get_dynamical_correlator, run once on a chain of 4 spins.

A case is a solver (ED, "python", v3), a submode, T=0 or T>0, a Hermitian H
or not, and a chain with no sector, or in a sector of Sz with a pair that
keeps Sz or one that changes it. For each case it records the functions the
call goes through, what it warns, what it raises, whether info=True is taken,
and the curve. One run is one part, a solver with H or NH and a temperature,
so that the parts run side by side. From the repository root:

    export MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
    for s in ED python v3; do for h in H NH; do for T in 0 0.5; do
    echo $s $h $T; done; done; done | xargs -P 3 -L 1 \\
        python3 docs/method_resolver_plan/survey.py OUTPUT_FOLDER
"""
import json
import os
import signal
import sys
import time
import warnings

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "src"))
import numpy as np
from dmrgpy import dynamics, spinchain

SUBMODES = (None,) + dynamics.SUBMODES + ("ED", "INV")
ES = np.array([-0.6, 0.2, 0.7, 1.3, 2.1])
DELTA = 0.3
SKIP = ("algebra/", "pyitensor/", "mpscpp")


def watched(code):
    """file:function of a frame that is a step of the route, or None"""
    f = code.co_filename
    if "/dmrgpy/" not in f:
        return None
    f = f.rsplit("/dmrgpy/", 1)[1]
    if f.startswith(SKIP):
        return None
    n = code.co_name
    if "correlator" in n or n in ("without_sector", "lowest_states", "_nh_ex",
            "_lehmann_ed", "thermal_ed", "_kpm", "_td", "_rootn"):
        if n.startswith(("check", "_check", "is_", "applies", "several")):
            return None
        return f[:-3] + ":" + n
    return None


def chain(solver, hermitian, sector):
    version = {"v3": 3, "v2": 2}.get(solver, "python")
    sc = spinchain.Spin_Chain([2]*4, itensor_version=version)
    h = 0
    for i in range(3):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
        h = h + 0.7*sc.Sz[i]*sc.Sz[i+1]
    for i in range(4):
        h = h + 0.3*(1 + 0.1*i)*sc.Sz[i]
    if not hermitian:
        h = h + 0.2j*sc.Sz[0]
    if sector:
        sc.set_conserved_sector(Sz=0)
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = 30, 12
    return sc


def one(solver, submode, T, hermitian, sector, info=False):
    np.random.seed(1)
    sc = chain(solver, hermitian, sector != "none")
    pair = (sc.Sz[0], sc.Sz[1])
    if sector == "changes":
        pair = (sc.Sx[0] - 1j*sc.Sy[0], sc.Sx[1] + 1j*sc.Sy[1])
    if submode == "maxent": # it takes an adjoint pair only
        pair = (pair[0], pair[0].get_dagger())
    kw = dict(name=pair, es=ES, delta=DELTA)
    if submode == "ROOTN": # the route does not depend on its steps
        kw.update(N=2, nkry=6)
    if submode == "KPM" and not hermitian: # nor on the moments
        kw["n"] = 40
    if submode in ("TD", "TDZ"): # nor on the time step
        kw["dt"] = 0.2
    if submode is not None:
        kw["submode"] = submode
    if submode == "maxent":
        kw.pop("delta")
    if T:
        kw["T"] = T
    if info:
        kw["info"] = True
    kw["mode"] = "ED" if solver == "ED" else "DMRG"
    route, seen = [], set()

    def prof(frame, event, arg):
        if event == "call" and frame.f_code not in seen:
            seen.add(frame.f_code) # the first call of each function only
            w = watched(frame.f_code)
            if w is not None and w not in route:
                route.append(w)
    rec = dict(solver=solver, submode=submode, T=T, hermitian=hermitian,
               sector=sector)
    t0 = time.time()
    with warnings.catch_warnings(record=True) as ws:
        warnings.simplefilter("always")
        signal.alarm(150)
        if not info: sys.setprofile(prof)
        try:
            out = sc.get_dynamical_correlator(**kw)
            y = np.asarray(out[1], dtype=complex)
            rec.update(status="ok", y=[[v.real, v.imag] for v in y],
                       returned=len(out))
        except Exception as e:
            rec.update(status=type(e).__name__, message=str(e)[:400])
        finally:
            sys.setprofile(None)
            signal.alarm(0)
    rec["warnings"] = sorted({type(w.message).__name__ + ": "
                              + str(w.message)[:300] for w in ws
                              if "dmrgpy" in str(w.filename)
                              or "dmrgpy" in str(w.message)
                              or issubclass(w.category, RuntimeWarning)})
    rec["route"], rec["seconds"] = route, round(time.time() - t0, 2)
    return rec


class Slow(Exception):
    pass


def _alarm(*a):
    raise Slow("no answer in 150 s")


def main(folder, solver, h, T):
    signal.signal(signal.SIGALRM, _alarm)
    recs, hermitian, T = [], h == "H", float(T)
    path = os.path.join(folder, "%s_%s_%g.json" % (solver, h, T))
    # v2 has no conserved sector
    for sector in ("none", "keeps", "changes")[:1 if solver == "v2" else 3]:
        for submode in SUBMODES:
            case = (solver, submode, T, hermitian, sector)
            r = one(*case)
            if r["status"] == "ok":
                i = one(*case, info=True)
                r["info"] = i["status"] if i["status"] != "ok" else (
                    "dict" if i["returned"] > r["returned"] else "ignored")
                r["info_message"] = i.get("message", "")
            recs.append(r)
            with open(path + ".part", "w") as f:
                json.dump(recs, f)
    os.replace(path + ".part", path)


if __name__ == "__main__":
    main(*sys.argv[1:5])
