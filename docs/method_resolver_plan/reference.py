"""The answers of get_dynamical_correlator on ED for the calls that cases.md
does not hold, written to a file: the curve, or the type of the error, and the
warnings in full. Run it in two checkouts and compare the files:

    python3 docs/method_resolver_plan/reference.py run PART FILE
    python3 docs/method_resolver_plan/reference.py compare FILE FILE

The parts are cells, states, average, loss, operators, models, settings,
keywords and names, and each one takes about a minute."""
import itertools
import os
import pickle
import sys
import warnings

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path[:0] = [os.path.join(ROOT, "src"), os.path.join(ROOT, "tests")]

import numpy as np

import survey
import test_resolver as cases
from dmrgpy import fermionchain, spinchain

SUBMODES = survey.SUBMODES
SECTORS = cases.SECTORS


def answer(sc, **kw):
    np.random.seed(1)
    kw = dict(dict(es=survey.ES, delta=0.3, mode="ED"), **kw)
    if kw.get("submode") == "maxent":
        kw.pop("delta")
        kw["name"] = (kw["name"][0], kw["name"][0].get_dagger())
    if kw.get("submode") in ("TD", "TDZ"):
        kw.setdefault("dt", 0.2)
    if kw.get("submode") == "ROOTN":
        kw.setdefault("N", 2)
    with warnings.catch_warnings(record=True) as ws:
        warnings.simplefilter("always")
        try:
            out = sc.get_dynamical_correlator(**kw)
            out = [np.asarray(x) for x in out[:2]] + [len(out)]
        except Exception as e:
            out = [type(e).__name__, str(e)]
    return out, sorted({str(w.message) for w in ws})


def chains(hermitians=(True, False), sectors=SECTORS):
    for h, s in itertools.product(hermitians, sectors):
        sc = cases.chain(h, s)
        yield (h, s), sc, cases.pair(sc, s)


def cells():
    for key, sc, name in chains():
        for sub, T in itertools.product(SUBMODES, (0., 0.5)):
            kw = {} if sub is None else dict(submode=sub)
            yield key + (sub, T), sc, dict(name=name, T=T, **kw)


def states():
    for key, sc, name in chains():
        ws = sc.get_excited_states(n=3, mode="ED")[1]
        for sub in SUBMODES[1:]:
            yield key + (sub, "wf0"), sc, dict(name=name, submode=sub, wf0=ws[1])
        given = sc.clone()
        given.set_gs(ws[1])
        for sub in SUBMODES[1:]:
            for more in ({}, dict(dex=1e-3), dict(T=0.5), dict(manifold=True)):
                yield key + (sub, "set", *more), given, dict(
                    name=name, submode=sub, **more)


def average():
    for key, sc, name in chains():
        for sub in SUBMODES:
            kw = {} if sub is None else dict(submode=sub)
            for more in (dict(manifold=True), dict(dex=1e-3), dict(dex=2.),
                         dict(dex=None), dict(dex=None, T=0.5),
                         dict(dex=1e-3, T=0.5), dict(manifold=True, T=0.5),
                         dict(manifold=False, wf0=None, T=0.5)):
                yield key + (sub, repr(more)), sc, dict(name=name, **kw, **more)


def loss():
    for sector, T in itertools.product(("keeps", "changes"), (0., 0.5)):
        sc = spinchain.Spin_Chain([2]*4, itensor_version="python")
        h = -0.3j*(0.5 + sc.Sz[0])*(0.5 + sc.Sz[1])
        for i in range(4):
            h = h + 0.1*(i + 1)*sc.Sz[i]
        for i in range(3):
            h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
        sc.set_conserved_sector(Sz=-2)
        sc.set_hamiltonian(h)
        for sub in SUBMODES:
            kw = {} if sub is None else dict(submode=sub)
            yield (sector, T, sub), sc, dict(name=cases.pair(sc, sector), T=T,
                                             **kw)


def operators():
    """Operators of toMPO(), a list of pairs, names, a delta per frequency"""
    for key, sc, name in chains():
        mpo = name # toMPO() refuses one that leaves the sector
        if key[1] != "changes":
            mpo = tuple(sc.toMPO(x, mode="ED") for x in name)
        for sub, T in itertools.product(SUBMODES, (0., 0.5)):
            kw = dict(T=T, **({} if sub is None else dict(submode=sub)))
            if sub != "maxent":
                yield key + (sub, T, "mpo"), sc, dict(name=mpo, **kw)
                yield key + (sub, T, "list"), sc, dict(name=[name, name], **kw)
                yield key + (sub, T, "delta"), sc, dict(
                    name=name, delta=np.linspace(.2, .4, 5), **kw)
                yield key + (sub, T, "ZZ"), sc, dict(name="ZZ", i=1, j=2, **kw)


def models():
    """An H with a weak loss, fermions, spinons and a degenerate level"""
    for tiny in (1e-5, 1e-8, 1e-11):
        sc = cases.chain(True, "none")
        sc.set_hamiltonian(sc.hamiltonian + 1j*tiny*sc.Sz[0])
        for sub, T in itertools.product(SUBMODES, (0., 0.5)):
            kw = {} if sub is None else dict(submode=sub)
            yield (tiny, sub, T), sc, dict(name=(sc.Sz[0], sc.Sz[1]), T=T, **kw)
    for cls, inside, loss in itertools.product(
            (fermionchain.Spinful_Fermionic_Chain, fermionchain.Spinon_Chain),
            (True, False), (0., 0.2)):
        f = cls(2, itensor_version="python")
        f.set_hamiltonian(f.Cdagup[0]*f.Cup[1] + f.Cdagdn[0]*f.Cdn[1]
                          + f.Cdagup[1]*f.Cup[0] + f.Cdagdn[1]*f.Cdn[0]
                          + f.Sx[0]*f.Sx[1] + f.Sz[0]*f.Sz[1]
                          + (0.2 + 1j*loss)*f.Sz[0])
        name = (f.Sz[0], f.Sz[1]) if inside else (f.Cup[0], f.Cdagup[1])
        for sub, T in itertools.product(SUBMODES, (0., 0.5)):
            kw = {} if sub is None else dict(submode=sub)
            yield (cls.__name__, inside, loss, sub, T), f, dict(
                name=name, T=T, **kw)
            for more in (dict(manifold=True), dict(dex=.5)) if T == 0. else ():
                yield (cls.__name__, inside, loss, sub, repr(more)), f, dict(
                    name=name, **kw, **more)
        given = f.clone()
        given.set_gs(f.get_excited_states(n=3, mode="ED")[1][2])
        for sub in SUBMODES[1:]:
            yield (cls.__name__, inside, loss, sub, "set"), given, dict(
                name=name, submode=sub)
    sc = spinchain.Spin_Chain([2]*3, itensor_version="python")
    sc.set_hamiltonian(sum(a[i]*a[i+1] for a in (sc.Sx, sc.Sy, sc.Sz)
                           for i in range(2)))
    for sub in SUBMODES:
        kw = {} if sub is None else dict(submode=sub)
        for more in ({}, dict(manifold=True), dict(dex=.1)):
            yield ("level", sub, repr(more)), sc, dict(
                name=(sc.Sz[0], sc.Sz[1]), **kw, **more)


def settings():
    """The settings of the KPM on the chain, a wrong delta or T, the default
    delta and es, and calls with something missing"""
    for key, sc, name in chains():
        for k, v in (("kpm_energy_truncate", True), ("kpm_n_scale", 0.5),
                     ("kpm_n_scale", 3), ("kpm_scale", 0.6),
                     ("kpm_extrapolate", True)):
            c = sc.clone()
            setattr(c, k, v)
            for sub, T in itertools.product((None, "KPM", "CVM"), (0., 0.5)):
                kw = {} if sub is None else dict(submode=sub)
                yield key + (k, v, sub, T), c, dict(name=name, T=T, **kw)
        for sub, T in itertools.product(SUBMODES[1:], (0., 0.5)):
            for bad in (0., -.1, float("nan")):
                yield key + (sub, T, "delta", repr(bad)), sc, dict(
                    name=name, submode=sub, T=T, delta=bad)
        for sub in ("KPM", "ED"):
            yield key + (sub, "T"), sc, dict(name=name, submode=sub, T=-1.)
            yield key + (sub, "ij"), sc, dict(name=name, submode=sub, i=1)
            yield key + (sub, "None"), sc, dict(name=None, submode=sub)
            yield key + (sub, "one"), sc, dict(name=name, submode=sub, es=.3)


def keywords():
    more = dict(kernel="jackson", n=30, E_max=9., nex=4, nkry=6, rtol=1e-8,
                alpha0=0.1, info=True, weight_tol=0.5, purify=True, scale=9.,
                return_poles=True, detla=0.1, tmax=5., predict=True, nt=20,
                hodc_order=4)
    for key, sc, name in chains():
        for sub, T in itertools.product(SUBMODES, (0., 0.5)):
            kw = {} if sub is None else dict(submode=sub)
            for k, v in more.items():
                yield key + (sub, T, k), sc, dict(name=name, T=T, **kw,
                                                  **{k: v})


def names():
    """Every keyword name that a function behind a method of ED or DMRG knows,
    on every submode, with a value that is harmless where it is read"""
    values = dict(
        split=False, restart=True, window=None, factor=1, damping=True,
        damping_periods=5, lp_order=4, lp_extend_factor=2,
        lp_fit_start_fraction=.5, lp_max_pole_radius=1., n_max=2, N=2, bnds=(0., 9.),
        hodc_eta=.3, sector=None, conserve=("Sz",), quiet=True, method="penalty",
        noise=0., nguard=2, maxde=None, recursive=False, ncv=20, gram_tol=1e-12,
        gram_schmidt=False, nsweeps=4, maxm=20, cutoff=1e-9, reconverge=False,
        solver=None, emu=None, vs=None, blocks=None, level=None, chain=None,
        h=None, e0=0., state=None, integrator=None, variance=False,
        pad_bonds=False, expand_bonds=2, expand_rounds=1, tevol_method=None,
        cvm_solver=None, tol=1e-8, maxdepth=3, i=0, j=0, x=None, n=30, nex=4)
    for key, sc, name in chains():
        for sub, T in itertools.product(SUBMODES[1:], (0., 0.5)):
            for k, v in values.items():
                yield key + (sub, T, k), sc, dict(name=name, T=T, submode=sub,
                                                  **{k: v})


def run(part, path):
    out = {key: answer(sc, **kw) for key, sc, kw in globals()[part]()}
    with open(path, "wb") as f:
        pickle.dump(out, f)
    print(part, len(out), "calls,", sum(isinstance(x[0][0], str)
                                        for x in out.values()), "raise")


def compare(old, new):
    a, b = (pickle.load(open(p, "rb")) for p in (old, new))
    assert a.keys() == b.keys()
    n = {}
    for k in a:
        (x, wx), (y, wy) = a[k], b[k]
        if isinstance(x[0], str) or isinstance(y[0], str):
            what = None if str(x[0]) == str(y[0]) else "error"
            show = (x[0] if isinstance(x[0], str) else "curve",
                    y[:2] if isinstance(y[0], str) else "curve")
        else:
            same = x[2] == y[2] and all(np.array_equal(u, v, equal_nan=True)
                                        for u, v in zip(x[:2], y[:2]))
            what = None if same else "curve"
            show = (x[2], y[2]) if same or x[1].shape != y[1].shape else \
                np.max(np.abs(x[1] - y[1]))/np.max(np.abs(x[1]))
        if what is None and wx != wy and not isinstance(x[0], str):
            what, show = "warning", (wx, wy)
        if what:
            n[what] = n.get(what, 0) + 1
            print(what, k, show)
    print(len(a), "compared, different:", n or "none")


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
