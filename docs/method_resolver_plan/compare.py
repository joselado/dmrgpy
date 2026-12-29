"""The route of resolver.py next to the functions that the code runs, for the
cases that cases.md does not hold. From the root of the repository:

    python3 docs/method_resolver_plan/compare.py given|loss|average DMRG|ED
    python3 docs/method_resolver_plan/compare.py keywords none|changes H|NH T

given: the state of the chain was set by hand. loss: a two-magnon loss, which is
zero in the sector of the chain and acts in the one that the pair reaches.
average: manifold= and dex= of a non-Hermitian H. keywords: one more keyword on
every submode of ED, where only the differences are printed.
"""
import os
import sys
import warnings

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path[:0] = [os.path.join(ROOT, "src"), os.path.join(ROOT, "tests")]

import survey
import test_resolver as cases
from dmrgpy import resolver, spinchain


def trace(sc, **kw):
    """(status, functions of the methods that ran, warnings) of the call"""
    route, seen = [], set()

    def watch(frame, event, arg):
        if event == "call" and frame.f_code not in seen:
            seen.add(frame.f_code)
            name = survey.watched(frame.f_code)
            if name:
                route.append(name)
    with warnings.catch_warnings(record=True) as ws:
        warnings.simplefilter("always")
        sys.setprofile(watch)
        try:
            sc.get_dynamical_correlator(es=survey.ES, **kw)
            status = "ok"
        except Exception as e:
            status = type(e).__name__
        finally:
            sys.setprofile(None)
    return status, route[1:], [str(w.message)[:60] for w in ws]


def both(label, sc, **kw):
    try:
        route = str(resolver.resolve(resolver.describe(sc, **kw)))
    except Exception as e:
        route = type(e).__name__
    print(label, "| table:", route, "| code:", *trace(sc, **kw), flush=True)


def given(mode):
    for hermitian in (True, False):
        for sector in cases.SECTORS:
            for submode in ("KPM", "CVM", "TASK", "EX", "SECTOR", "ED"):
                sc = cases.chain(hermitian, sector)
                sc.maxm = 20
                if mode == "ED":
                    sc.mode = "ED"
                sc.set_gs(sc.get_gs())
                both((hermitian, sector, submode), sc, submode=submode,
                     name=cases.pair(sc, sector), delta=0.3,
                     **(dict(nex=6) if submode == "EX" else {}))


def loss(mode):
    for sector in ("keeps", "changes"):
        for submode in ("KPM", "TD", "CVM", "CVMimag", "EX", "SECTOR", "ED"):
            for T in (0., 0.5):
                sc = spinchain.Spin_Chain([2]*4, itensor_version="python")
                h = -0.3j*(0.5 + sc.Sz[0])*(0.5 + sc.Sz[1])
                for i in range(4):
                    h = h + 0.1*(i + 1)*sc.Sz[i]
                for i in range(3):
                    h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                sc.set_conserved_sector(Sz=-2)
                sc.set_hamiltonian(h)
                sc.maxm = 20
                both((sector, submode, T), sc, submode=submode, mode=mode,
                     name=cases.pair(sc, sector), delta=0.3, T=T,
                     **(dict(dt=0.2) if submode == "TD" else {}))


def average(mode):
    for sector in ("none", "changes"):
        for submode in ("KPM", "CVM", "TASK", "EX", "SECTOR", "ED"):
            for kw in (dict(manifold=True), dict(dex=1e-3)):
                sc = cases.chain(False, sector)
                sc.maxm = 20
                both((sector, submode, *kw), sc, submode=submode, mode=mode,
                     name=cases.pair(sc, sector), delta=0.3, **kw,
                     **(dict(nex=6) if submode == "EX" else {}))


def keywords(sector, hermitian, T):
    sc = cases.chain(hermitian == "H", sector)
    sc.mode, n = "ED", 0
    more = dict(wf0=sc.get_gs(), manifold=True, dex=1e-3, return_poles=True,
                kernel="jackson", n=30, E_max=9., nex=4, nkry=6, rtol=1e-8,
                alpha0=0.1, info=True, weight_tol=0.5, purify=True, scale=9.,
                detla=0.1)
    for submode in survey.dynamics.SUBMODES + ("ED", "INV"):
        base = dict(name=cases.pair(sc, sector), submode=submode, T=float(T))
        if submode != "maxent":
            base["delta"] = 0.3
        if submode in ("TD", "TDZ"):
            base["dt"] = 0.2
        if submode == "ROOTN":
            base.update(N=2, nkry=6)
        for key, value in more.items():
            kw, n = dict(base, **{key: value}), n + 1
            try:
                resolver.resolve(resolver.describe(sc, **kw))
                table = "ok"
            except Exception as e:
                table = type(e).__name__
            code = trace(sc, **kw)[0]
            if code != table:
                print(submode, key, "| table:", table, "| code:", code)
    print(n, "compared")


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
