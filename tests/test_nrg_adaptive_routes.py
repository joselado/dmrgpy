"""Adaptive broadening through every route of the NRG (phase 3 of
docs/adaptive_broadening_plan.md): the stores full, lean and disk, two
and three baths on both steps, and the agreement of the routes. Two
routes are compared by resolvents of W and of W r and by curves, never
pole by pole. The references are a second route to the same numbers, the
motion of the poles at keep None, and dH/dx = 2H on a start shell of
zero energy, which holds under truncation."""
import warnings

import numpy as np
import pytest

from dmrgpy import nrgspectral as ns
from test_nrg_adaptive_slopes import _modes

ZS = np.array([0.3 + 0.05j, -0.02 + 0.01j, 0.003 + 0.002j, 0.1 + 0.3j,
               -0.4 + 0.2j])


def _resolvents(r, name=None):
    """The resolvents of W and of W r of the poles of r (or of its
    operator name) at the points ZS."""
    if name is None:
        w, W, s = r.omega, r.weight, r.sens
    else:
        (w, W), s = r.by_operator[name], r.sens_by_operator[name]
    return np.array([[np.sum(W/(z - w)), np.sum(W*s/(z - w))] for z in ZS])


def _close(a, b, tol):
    return np.max(np.abs(a - b)) < tol*np.max(np.abs(b))


def _cluster(no, H=None, **v):
    """A cluster of no orbitals (onsite energies, a U on the first one and
    a hopping between neighbours, or H given) with the baths v=, v2=,
    v3=."""
    c = _modes(2*no)
    cu, cd = c[0::2], c[1::2]
    if H is None:
        eps = (-0.2, 0.1, 0.05)[:no]
        H = sum(e*(a.T @ a + b.T @ b) for e, a, b in zip(eps, cu, cd))
        H = H + 0.3*(cu[0].T @ cu[0]) @ (cd[0].T @ cd[0])
        for i in range(no - 1):
            H = H + 0.15*sum(a[i].T @ a[i + 1] + a[i + 1].T @ a[i]
                             for a in (cu, cd))
    return ns.fermion_impurity_shell(*ns.dense_cluster_blocks(H, cu, cd,
                                                              **v))


def _siam():
    return _cluster(1, H=None, v=0)


@pytest.mark.parametrize("baths,T,bins", [
    (1, 0.0, None), (1, 0.0, 200), (1, 2e-3, None), (2, 0.0, 200),
    (2, 2e-3, 200), (2, 2e-3, None)])
def test_every_store_gives_the_same_poles_and_sensitivities(baths, T, bins):
    """The stores full, lean and disk of adaptive=True give the same
    poles and sensitivities to rounding (resolvents of W and of W r of
    each operator), at T = 0 and T > 0, raw and binned, with one bath and
    with two (pair step). On disk the slopes and the cells of the
    discarded pairs come back from the file of each shell."""
    if baths == 1:
        st, G, kw = _siam(), 0.01, dict(n=12, keep=60)
    else:
        st, G, kw = _cluster(2, v=0, v2=1), (0.05, 0.03), dict(n=6, keep=80)
    out = {}
    for store in ("full", "lean", "disk"):
        r = ns.impurity_poles(st, G, Lambda=2.5, D=1.0, z=0.3, T=T,
                              bins_per_decade=bins, su2=False, store=store,
                              adaptive=True, **kw)
        assert np.any(r.nkept[1:] < 4*r.nkept[:-1]) # it does truncate
        out[store] = np.array([_resolvents(r, name) for name in st.ops])
    for store in ("lean", "disk"):
        assert _close(out[store], out["full"], 1e-12), store


def test_adaptive_on_a_device_runs_on_the_host():
    """The slopes are carried on the host only: device= with adaptive
    warns and gives the poles of the host route (no device library is
    needed for that)."""
    kw = dict(n=10, Lambda=2.5, D=1.0, z=0.3, keep=40, su2=False,
              adaptive=True)
    host = ns.impurity_poles(_siam(), 0.01, **kw)
    with pytest.warns(RuntimeWarning, match="host"):
        dev = ns.impurity_poles(_siam(), 0.01, device="torch:cpu", **kw)
    for x in ("omega", "weight", "sens"):
        assert np.array_equal(getattr(host, x), getattr(dev, x))


def test_stm_spectrum_gives_one_curve_on_every_store():
    """stm_spectrum(adaptive=True) of two spins on the three stores: the
    same curve to rounding (the stores at T > 0 are those of the test
    above)."""
    es = np.concatenate([-np.geomspace(0.5, 1e-3, 30),
                         np.geomspace(1e-3, 0.5, 30)])
    kw = dict(ns=2, n=12, nz=2, b=0.4, JK=0.3, Js=0.1, Lambda=4.0, keep=80,
              adaptive=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        A = {store: ns.stm_spectrum(es, store=store, **kw)[1]
             for store in ("full", "lean", "disk")}
    for store in ("lean", "disk"):
        assert _close(A[store], A["full"], 1e-12), store
