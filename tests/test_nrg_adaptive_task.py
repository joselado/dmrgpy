"""Phase 4 of docs/adaptive_broadening_plan.md: adaptive broadening on the
TASK side. The slope of a Ritz state, <alpha|dH/dx|alpha> - <GS|dH/dx|GS>
(task.ritz_slopes), against the Ritz energies themselves when dH/dx is H,
against the BdG levels of a chain at zero coupling and against dense ED
when TASK is exhausted; the sensitivity in xi above a gap against that of
the normal chain; the seed of a hand-over shell against the exact route
on a complete basis, on spin heads and on cluster heads; the head-tail
route against the exact one on three spins, and two backends bounded by
their distance to it; the deferred TASK of the cluster route with and
without the derivative arrays. Every reference is computed here."""

import pickle
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, nrgclustermps, nrgmps, nrgspectral, wilsonchain
from dmrgpy import ysr
from dmrgpy.pyitensor import task
from dmrgpy.ysrtk import zaverage as za

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

ZS = np.array([0.3+0.05j, -0.2+0.01j, 0.01+0.003j, 1.5+0.2j, -0.05+0.02j,
               0.002+0.001j])
VERSIONS = ["python"] + ([3] if cppext.available(3) else [])


def resolvent(w, W):
    return np.array([np.sum(W/(z - w)) for z in ZS])


def _spin_head(maxm=24):
    np.random.seed(1)
    fc = ysr.spin_chain_on_metal(1, 7, JK=0.4, Lambda=4.0,
                                 itensor_version="python")
    fc.maxm, fc.nsweeps = maxm, 12
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return nrgmps.head_state(fc)[0]


def test_the_slopes_of_h_itself_are_the_ritz_energies(monkeypatch):
    """dH/dx = H gives <alpha|H|alpha> - <GS|H|GS> = w_alpha for every
    Ritz state of P(H - E0)P, on a block Krylov space and on a Lanczos run
    that are not exhausted, with the Ritz vectors applied one by one
    (BATCH_BYTES of one vector): measured 2.5e-15 of the largest Ritz
    energy (2.6)."""
    c = _spin_head()
    inp = nrgmps.task_inputs(c, ysr.tunneling_operators(c, site=1))
    monkeypatch.setattr(task, "BATCH_BYTES", 1)
    ts = task.TangentSpace(inp["Ms"], inp["Ws"])
    starts = [ts.project_operator(W) for W in inp["Wo"]]
    store, n, Hq = task.block_krylov(ts, starts, 6)
    assert n < ts.dimension()
    ws, V = np.linalg.eigh(Hq)
    sl, d0 = task.ritz_slopes(ts, store, n, V, inp["Ws"])
    assert d0 == pytest.approx(ts.e0, abs=1e-12)
    assert np.max(np.abs(sl - ws)) < 1e-12*np.max(np.abs(ws))
    info = {}
    w2 = task.correlator_poles(inp["Ms"], inp["Ws"], inp["Wo"][0], None,
                               nkry=12, Wd=inp["Ws"], slope_info=info)[0]
    assert np.max(np.abs(info["slope"] - w2)) < 1e-12*np.max(np.abs(w2))
    assert np.min(info["residual"]) > 0.0 # not exhausted


def _bdg_slopes(n, Delta, z):
    """The BdG levels of the chain of kondo_chain and their exact slopes
    in x = z ln(Lambda), <v|dH_BdG/dx|v>, the pairing not moving with z."""
    eps, t = wilsonchain.wilson_chain(n, Lambda=4.0, z=z)
    de, dt = wilsonchain.wilson_chain_dz(n, Lambda=4.0, z=z)
    h = np.diag(eps) + np.diag(t, 1) + np.diag(t, -1)
    dh = np.diag(de) + np.diag(dt, 1) + np.diag(dt, -1)
    P = Delta*np.eye(n)
    E, V = np.linalg.eigh(np.block([[h, P], [P, -h]]))
    D = np.block([[dh, 0*P], [0*P, -dh]])
    return E, np.einsum("ik,ij,jk->k", V, D, V), (eps, t, de, dt)


@pytest.mark.parametrize("itensor_version", VERSIONS)
def test_task_slopes_at_zero_coupling_are_the_bdg_slopes(itensor_version):
    """At J = 0 the vertex U f^dag/2 of the first chain site sees the BdG
    levels of the chain, and TASK is exhausted (12 levels, nkry 100): the
    slope of every pole with weight is the Hellmann-Feynman slope of its
    BdG level, measured 8.7e-9 off (the slopes are up to 0.31, the Ritz
    residuals up to 6e-7)."""
    n, Delta, U, z = 6, 0.05, 0.7, 0.5
    fc = ysr.kondo_chain(n, J=0.0, Delta=Delta, Lambda=4.0, z=z,
                         itensor_version=itensor_version)
    fc.maxm, fc.nsweeps = 64, 20
    p = za.stm_poles(fc, operators=[0.5*U*fc.Cdagup[1], 0.5*U*fc.Cdagdn[1]],
                     nkry=100, slopes=True)
    E, S, _ = _bdg_slopes(n, Delta, z)
    big = p["weight"] > 1e-8
    assert np.sum(big) >= n
    k = np.argmin(np.abs(p["omega"][big][:, None] - E[None, :]), axis=1)
    assert np.max(np.abs(p["omega"][big] - E[k])) < 1e-6
    assert np.max(np.abs(p["slope"][big] - S[k])) < 1e-7


@pytest.mark.parametrize("itensor_version", VERSIONS)
def test_task_slopes_against_dense_ed_at_saturation(itensor_version):
    """A Kondo spin on three Wilson sites at J = 0.3, the tangent space
    padded to the whole Hilbert space: the Krylov space of each correlator
    holds one vector of every level it reaches, P X|GS>, and the slope of
    its pole is <X GS|P dH/dx P|X GS>/<X GS|P|X GS> - <GS|dH/dx|GS> of the
    dense matrices, weighted by the pole weight (1e-8 of the largest
    weight times slope)."""
    fc = ysr.kondo_chain(3, J=0.3, Lambda=4.0, z=0.25,
                         itensor_version=itensor_version)
    fc.maxm, fc.nsweeps = 64, 20
    ops = ysr.tunneling_operators(fc)
    p = za.stm_poles(fc, nkry=300, pad_bonds="full", slopes=True,
                     parity=False)
    dz = nrgmps.chain_dz(fc)
    dH = nrgmps.chain_derivative(fc, fc.channels[0], *dz)
    ed = fc.get_ED_obj()
    dense = lambda op: np.asarray(ed.MO2matrix(op).todense()) \
        if hasattr(ed.MO2matrix(op), "todense") else np.asarray(
            ed.MO2matrix(op))
    H, D = dense(fc.hamiltonian), dense(dH)
    E, V = np.linalg.eigh(H)
    g = V[:, 0]
    assert E[1] - E[0] > 1e-6 # one ground state
    d0 = np.real(g.conj() @ D @ g)
    lev = np.round(E - E[0], 8)
    ref = {} # signed level: sum over the operators of W s
    for X in ops:
        for A, sign in ((X.get_dagger(), 1.0), (X, -1.0)):
            v = dense(A) @ g
            for w in np.unique(lev[1:]):
                Vl = V[:, lev == w]
                pv = Vl @ (Vl.conj().T @ v)
                W = float(np.real(v.conj() @ pv))
                if W > 1e-10:
                    s = float(np.real(pv.conj() @ D @ pv))/W - d0
                    ref[sign*w] = ref.get(sign*w, 0.0) + W*sign*s
    levels = np.array(sorted(ref))
    want = np.array([ref[w] for w in levels])
    got = np.zeros(len(levels))
    for om, wt, sl in zip(p["omega"], p["weight"], p["slope"]):
        if wt > 1e-10:
            k = np.argmin(np.abs(levels - om))
            assert abs(levels[k] - om) < 1e-8
            got[k] += wt*sl
    assert np.max(np.abs(got - want)) < 1e-8*np.max(np.abs(want))


def test_the_xi_sensitivity_of_a_bdg_level_is_that_of_its_normal_level():
    """A BdG level sqrt(e^2 + Delta^2) moves with the mesh in xi = |e|
    exactly, so r = |w dw/dx|/(w^2 - Delta^2) equals |de/dx|/|e| of the
    normal level, to the rounding of w^2 - Delta^2 (measured 5.4e-7 here
    and 8.8e-7 on a chain of 24 sites). The six levels deepest in a
    chain of 30 sites have an xi^2 below what the energy of a pole
    resolves (zaverage.POLE_ROUNDING): they take r = 1, which their
    normal levels follow to 3e-9, since they sit on the mesh."""
    n, Delta, z = 30, 1e-3, 0.5
    E, S, (eps, t, de, dt) = _bdg_slopes(n, Delta, z)
    h = np.diag(eps) + np.diag(t, 1) + np.diag(t, -1)
    dh = np.diag(de) + np.diag(dt, 1) + np.diag(dt, -1)
    e, U = np.linalg.eigh(h)
    rn = np.abs(np.einsum("ik,ij,jk->k", U, dh, U))/np.abs(e)
    up = E > Delta
    r, unresolved = za.pole_sensitivity(E[up], S[up], gap=Delta)
    xi = np.sqrt((E[up] - Delta)*(E[up] + Delta))
    k = np.argmin(np.abs(np.abs(e)[None, :] - xi[:, None]), axis=1)
    cut = r == 1.0
    assert unresolved == np.sum(cut) and unresolved >= 1
    assert np.max(np.abs(r - rn[k])[~cut]) < 1e-5
    assert np.max(np.abs(rn[k][cut] - 1.0)) < 1e-6


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("ns,k0,site", [(1, 1, None), (2, 0, 0)])
def test_the_seed_of_a_complete_hand_over_is_the_exact_route(ns, k0, site,
                                                              version):
    """pad_bonds="full" completes the hand-over basis to the whole block,
    so the tail of the DMRG head with its seed (the block matrix of dH/dx,
    handover_shell dH) is the exact route of chain_poles with adaptive:
    the resolvent of W r agrees to 1.6e-12 of its scale 4 (one spin) and
    2e-14 (two spins, the bath on the first)."""
    n = 5 if ns == 1 else 4
    eps, t = wilsonchain.wilson_chain(n, Lambda=4.0, z=0.25)
    de, dt = wilsonchain.wilson_chain_dz(n, Lambda=4.0, z=0.25)
    np.random.seed(0)
    fc = ysr.spin_chain_on_metal(ns, n, site=site, JK=0.4, Js=0.3,
                                 Lambda=4.0, wilson=(eps, t),
                                 itensor_version=version)
    fc.maxm, fc.nsweeps = 64, 20
    c, _ = nrgmps.head_state(fc)
    wil = nrgmps._layout(c)[1]
    dblock = nrgmps.chain_derivative(c, wil[:k0 + 1], de[:k0 + 1], dt[:k0])
    sh, _ = nrgmps.handover_shell(c, k0, U=0.2, pad_bonds="full", Lambda=4.0,
                                  dH=dblock, symmetric=True)
    r = nrgspectral.spectral_poles(sh, eps[k0 + 1:], t[k0:], keep=None,
                                   bins_per_decade=None, adaptive=True,
                                   dz=(de[k0 + 1:], dt[k0:]))
    rr = nrgspectral.chain_poles(ns=ns, n=n, site=site, JK=0.4, Js=0.3,
                                 U=0.2, wilson=(eps, t), keep=None,
                                 bins_per_decade=None, Lambda=4.0,
                                 adaptive=True, wilson_dz=(de, dt))
    a = resolvent(rr.omega, rr.weight*rr.sens)
    assert np.max(np.abs(resolvent(r.omega, r.weight*r.sens) - a)) < \
        1e-10*np.max(np.abs(a))


def test_the_seed_of_a_whole_block_cluster_hand_over_is_the_exact_route():
    """The cluster route on identity isometries (the whole block): the
    tail with the seed of handover_shell is the exact-shell route with
    the slopes of the same chain, the hybridization tD not moving with z
    (measured 4.3e-14 at T = 0, k0 = 0 and 6.3e-12 at T = 0.03, k0 = 1)."""
    from test_impurity_cluster_nrg import CLUSTERS
    from test_nrgclustermps import (hcluster, wilson, whole_block,
                                    exact_route)
    model, v, tips = CLUSTERS["dimer"], [0.6, 0.8], {"o0": 0, "o1": 1}
    eps, t = wilson(3)
    de, dt = wilsonchain.wilson_chain_dz(3, Lambda=2.0, band=(-0.5, 0.5),
                                         z=0.3, mesh="zp")
    fc = nrgclustermps.cluster_head_chain(hcluster(model), v, 0.17, eps, t,
                                          mu=0.12, itensor_version="python",
                                          maxm=64)
    c, _ = nrgclustermps.sector_state(fc, 5)
    for T, k0 in ((0.0, 0), (0.03, 1)):
        rr = exact_route(model, v, tips, eps, t, 0.12, T,
                         bins_per_decade=None, adaptive=True,
                         dz=(de, np.concatenate([[0.0], dt])))
        r = nrgclustermps.tail_poles(c, k0, tips, keep=None, T=T,
                                     basis="plain", export=whole_block(c, k0),
                                     states=None, bins_per_decade=None,
                                     adaptive=True, wilson_dz=(de, dt))
        for k in rr.by_operator:
            a = resolvent(rr.by_operator[k][0],
                          rr.by_operator[k][1]*rr.sens_by_operator[k])
            b = resolvent(r.by_operator[k][0],
                          r.by_operator[k][1]*r.sens_by_operator[k])
            assert np.max(np.abs(a - b)) < 1e-10*np.max(np.abs(a))


ES3 = np.concatenate([-np.geomspace(1.0, 1e-4, 80), np.geomspace(1e-4, 1.0,
                                                                  80)])
_ROUTES = {}


def _three_spins(version):
    """Three spins on a metal (Js = 0.1, rho JK = 0.15 on the zp mesh,
    the metal under the end spin, a head of 7 Wilson sites), one twist:
    the adaptive curves of the DMRG head with its NRG tail and of the
    exact route, and the fixed curve of the exact route, at b = 0.4 and
    keep 200, cached."""
    if version not in _ROUTES:
        np.random.seed(2)
        fc = ysr.spin_chain_on_metal(3, 7, Js=0.1, JK=0.3, Lambda=4.0,
                                     mesh="zp", itensor_version=version)
        fc.maxm, fc.nsweeps = 64, 16
        kw = dict(nz=1, b=0.4, keep=200)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            Ad = nrgmps.get_stm_spectrum(fc, ES3, head="dmrg", nkry=60, m=3,
                                         adaptive=True, **kw)[1]
            Ae = nrgmps.get_stm_spectrum(fc, ES3, head="exact",
                                         adaptive=True, **kw)[1]
            Fe = nrgmps.get_stm_spectrum(fc, ES3, head="exact", **kw)[1]
        _ROUTES[version] = (Ad, Ae, Fe)
    return _ROUTES[version]


def _off(A, B):
    return float(np.max(np.abs(A - B))/np.max(np.abs(B)))


@pytest.mark.parametrize("version", ["python"])
def test_the_head_tail_route_against_the_exact_route_on_three_spins(version):
    """The DMRG head and its NRG tail with adaptive broadening (the seed
    of the hand-over, the slopes of TASK through the gate) against the
    exact route of the same chain with adaptive broadening: 1.65e-2 to
    1.82e-2 of the peak over six solves on both backends, where the fixed
    kernel of both routes is 8e-3 apart. Adaptive broadening narrows the steps of the spins at Js,
    which the head holds: the exact curve moves by 0.20 of its peak."""
    Ad, Ae, Fe = _three_spins(version)
    assert _off(Ad, Ae) < 0.04
    assert _off(Ae, Fe) > 0.1


@pytest.mark.skipif(3 not in VERSIONS, reason="needs the v3 extension")
def test_a_v3_head_and_a_python_head_are_bounded_by_the_exact_route():
    """Two backends on the head of the same chain, adaptive: each is
    within its bound of the exact route, and they agree to that bound,
    never to a tighter one (kondo.md: the curve of "python" moves with the
    start near the join, so the agreement of two backends is not bounded
    below their distance to the exact route)."""
    a3, e3, _ = _three_spins(3)
    ap, ep, _ = _three_spins("python")
    bound = 0.04 # that of test_the_head_tail_route_against_the_exact_...
    assert _off(a3, e3) < bound and _off(ap, ep) < bound
    assert _off(a3, ap) < bound # measured 3.9e-3


def _cluster_kw():
    return dict(nh=5, k0=1, n=16, Lambda=2.0, D=0.5, mesh="zp", mu=0.3,
                maxm=24, keep=150, nkry=20, nsweeps=8,
                itensor_version="python")


def test_a_deferred_task_with_and_without_the_derivative_arrays():
    """cluster_poles(adaptive=True, task="defer") saves the derivative
    arrays of the head with its TASK inputs, and finish_task gives the
    inline result to the bit, the sensitivities and residuals included
    (one seed, "python"). A head given with its chain by hand and no
    wilson_dz has no derivatives: the deferred call warns, its inputs
    carry no arrays, and the finish warns again and gives every pole
    r = 1, the fixed kernel."""
    from test_impurity_cluster_nrg import CLUSTERS
    from test_nrgclustermps import hcluster
    args = (hcluster(CLUSTERS["dimer"]), [1.0, 0.0], 0.09, {"o0": 0})
    kw = dict(_cluster_kw(), z=0.25, adaptive=True, b=0.4)
    np.random.seed(7)
    r = nrgclustermps.cluster_poles(*args, **kw)
    np.random.seed(7)
    pend = nrgclustermps.cluster_poles(*args, task="defer", **kw)
    assert pend.inputs["head"].get("Wd") is not None
    f = nrgclustermps.finish_task(pickle.loads(pickle.dumps(pend)))
    for name in ("by_operator", "sens_by_operator", "residual_by_operator"):
        a, b = getattr(r, name)["o0_up"], getattr(f, name)["o0_up"]
        for x, y in zip(np.atleast_2d(a), np.atleast_2d(b)):
            assert np.array_equal(x, y)
    assert np.any(r.sens_by_operator["o0_up"] < 0.9) # pinned lines
    # the head of the same twist on a chain given by hand
    eps, t = r.wilson
    np.random.seed(7)
    fc = nrgclustermps.cluster_head_chain(args[0], args[1], r.tD, eps[:5],
                                          t[:4], mu=0.3, maxm=24, nsweeps=8,
                                          itensor_version="python")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        c, _ = nrgclustermps.sector_state(fc, r.sector["Nf"],
                                          r.sector["Sz"])
    with pytest.warns(RuntimeWarning, match="without the derivatives"):
        pend = nrgclustermps.head_tail_poles(c, 1, {"o0": 0},
                                             wilson=(eps, t), keep=150,
                                             nkry=20, Lambda=2.0,
                                             adaptive=True, b=0.4,
                                             task="defer")
    assert pend.inputs["head"].get("Wd") is None
    with pytest.warns(RuntimeWarning, match="without the derivative arrays"):
        f = nrgclustermps.finish_task(pend)
    assert np.all(f.sens_by_operator["o0_up"] == 1.0)
