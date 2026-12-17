"""The numbers of section 5 of README.md: the largest difference between
nrgsu2 and nrgspectral (and dense ED) on the cases of
tests/test_nrgsu2.py, in units of the peak.

usage: python checks.py   (BLAS on one thread; about 5 s)"""

import os
import sys
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..", "..")
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "tests"))
warnings.simplefilter("ignore")

import test_nrgsu2 as t # noqa: E402
from dmrgpy import nrgspectral, nrgsu2, wilsonchain # noqa: E402


def diffs(ra, rs, names):
    """(resolvent, curve, |total - sum rule|) of nrgsu2 against nrgspectral."""
    d1 = d2 = 0.0
    for name in names:
        wa, Wa = ra.by_operator[name]
        ws, Ws = rs.by_operator[name]
        scale = np.max(np.abs(t.resolvent(wa, np.abs(Wa))))
        d1 = max(d1, np.max(np.abs(t.resolvent(wa, Wa)
                                   - t.resolvent(ws, Ws)))/scale)
        kw = dict(T=ra.T, omega_N=ra.omega_n[-1], b=0.5, tip_fermi=False)
        ca = nrgspectral.curve(t.ES, wa, Wa, **kw)
        cs = nrgspectral.curve(t.ES, ws, Ws, **kw)
        d2 = max(d2, np.max(np.abs(ca - cs))/np.max(np.abs(ca)))
    return d1, d2, abs(rs.total - rs.sum_rule)


def show(label, x):
    print("%-40s resolvent %.1e  curve %.1e  sum rule %.1e" % ((label,) + x))


for T, keep in [(0.0, None), (0.0, 40), (0.02, 40)]:
    start = t.anderson_shell()
    n = 5 if keep is None else 12
    eps, tt = wilsonchain.wilson_chain(n, Lambda=2.0, band=(-1.0, 1.0),
                                       z=0.3, mesh="zp")
    kw = dict(n=n, D=1.0, keep=keep, T=T, wilson=(eps, tt),
              bins_per_decade=None)
    ra = nrgspectral.impurity_poles(start, 0.04, **kw)
    rs = nrgsu2.impurity_poles(start, 0.04, **kw)
    show("Anderson T=%g keep=%s" % (T, keep), diffs(ra, rs, ["d_up"]))

for name, v, T, keep in [("dimer", [0.6, 0.8], 0.0, 120),
                         ("dimer", [0.0, 1.0], 0.03, 120),
                         ("trimer", [0.0, 0.6, 0.8], 0.0, 150)]:
    model = t.CLUSTERS[name]
    tips = {"o%d" % i: i for i in range(len(model["e"]))}
    start = t.hubbard_shell(model, v, tips, mu=0.12)
    eps, tt = wilsonchain.wilson_chain(6, Lambda=2.0, band=(-1.0, 1.0),
                                       z=0.4, mesh="zp")
    kw = dict(n=6, D=1.0, keep=keep, T=T, wilson=(eps, tt),
              bins_per_decade=None)
    ra = nrgspectral.impurity_poles(start, 0.05, **kw)
    rs = nrgsu2.impurity_poles(start, 0.05, **kw)
    show("%s v=%s T=%g keep=%d" % (name, v, T, keep),
         diffs(ra, rs, sorted(k + "_up" for k in tips)))

for T, op in [(0.0, "tip"), (0.05, "tip"), (0.0, "ldos")]:
    eps, tt = wilsonchain.wilson_chain(7, Lambda=4.0, band=(-1.0, 1.0), z=0.3)
    start = nrgsu2.spin_cluster_shell(ns=2, Js=0.3, JK=0.4, U=0.2,
                                      eps0=eps[0], omega=2.0*abs(tt[0]),
                                      operators=op)
    kw = dict(keep=60, T=T, bins_per_decade=None)
    ra = nrgspectral.spectral_poles(start, eps[1:], tt, **kw)
    rs = nrgsu2.spectral_poles(start, eps[1:], tt, **kw)
    show("Kondo spins %s T=%g" % (op, T), diffs(ra, rs, ["up", "dn"]))

for T in (0.0, 0.03):
    start = t.hubbard_shell(t.CLUSTERS["dimer"], [0.0, 1.0],
                            {"o0": 0, "o1": 1}, mu=0.05)
    kw = dict(n=10, D=1.0, keep=150, T=T, z=0.2, mesh="zp", Lambda=2.0)
    ra = nrgspectral.impurity_poles(start, 0.05, **kw)
    rs = nrgsu2.impurity_poles(start, 0.05, **kw)
    d = 0.0
    for name in ("o0_up", "o1_up"):
        ca = nrgspectral.curve(t.ES, *ra.by_operator[name], T=T,
                               omega_N=ra.omega_n[-1], b=0.5)
        cs = nrgspectral.curve(t.ES, *rs.by_operator[name], T=T,
                               omega_N=rs.omega_n[-1], b=0.5)
        d = max(d, np.max(np.abs(ca - cs))/np.max(np.abs(ca)))
    print("%-40s curve %.1e  sum rule %.1e"
          % ("binned dimer T=%g" % T, d, abs(rs.total - rs.sum_rule)))

for T in (0.0, 0.04):
    model = t.CLUSTERS["dimer"]
    eps, tt = wilsonchain.wilson_chain(2, Lambda=2.0, band=(-1.0, 1.0),
                                       z=0.4, mesh="zp")
    tips = {"o0": 0, "o1": 1}
    start = t.hubbard_shell(model, [0.6, 0.8], tips, mu=0.12)
    r = nrgsu2.impurity_poles(start, 0.05, n=2, D=1.0, keep=None, T=T,
                              wilson=(eps, tt), bins_per_decade=None)
    ref = t.dense_reference(model, [0.6, 0.8], tips, eps, r.tD, tt, 0.12, T,
                            nrgspectral.DEG_TOL*abs(tt[-1]))
    d = s = 0.0
    for key, (w, W) in ref.items():
        om, wt = r.by_operator[key]
        x = t.resolvent(w, W)
        d = max(d, np.max(np.abs(t.resolvent(om, wt) - x))/np.max(np.abs(x)))
        s = max(s, abs(np.sum(wt) - 1.0))
    print("%-40s resolvent %.1e  sum rule %.1e"
          % ("dense ED, dimer and 2 sites, T=%g" % T, d, s))
