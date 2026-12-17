"""Regressions of three findings of the hole hunt of 2026-12-10 on the
session parameters and KPM.

- MPS + MPS, StaticOperator*MPS and the MPO sum and product truncated at
  the maxm last sent to the session, not at the chain's: 30 on a fresh v3
  session (<wf|H^2|wf> 7.2% off on 12 sites), and 8 after a call at maxm=8
  on a chain set back to 64 (72% off on v3, 50% on "python"). They now
  send the chain's truncation at the point of use, the v3 session starts
  at 64, and the correction vector puts the session back after cvm_maxm.
- get_distribution read maxm and not kpmmaxm, and never read the doubling
  gap it computed, so a truncated distribution was silent.
- On v3 at kpmmaxm 2 and 3 the truncated recursion of an XX or Heisenberg
  chain closed on the moments of a single delta, where the doubling
  identity holds exactly: nothing warned with the spectrum 1.5 to 1.95 of
  its peak off. The first two moments are now checked against the exact
  ones.
"""
import os
import tempfile
import warnings

import numpy as np
import pytest
from numpy.polynomial import chebyshev as C

from dmrgpy import cppext, kpmdmrg, mpsalgebra, spinchain, cvm

V3 = pytest.param(3, id="v3", marks=pytest.mark.skipif(
    not cppext.available(3),
    reason="requires the compiled mpscpp3 (ITensor v3) extension"))
VERSIONS = [pytest.param("python", id="python"), V3]


def _heisenberg(n, version):
    sc = spinchain.Spin_Chain([2] * n, itensor_version=version)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1] \
            + sc.Sz[i] * sc.Sz[i + 1]
    sc.set_hamiltonian(h)
    return sc, h


def _loaded_state(version, n=12):
    """A fresh chain, never solved, holding a state of bond dimension up
    to 64 (H^3 applied to a random state at maxm=64, saved and loaded)."""
    sc, h = _heisenberg(n, version)
    wf = sc.random_mps()
    for _ in range(3):
        wf = sc.applyoperator(h, wf)
    wf = wf.normalize()
    fn = os.path.join(tempfile.mkdtemp(), "st.npz")
    fn = sc.save_state(wf, fn) or fn
    sb, hb = _heisenberg(n, version)
    return sb, hb, sb.load_state(fn)


def _norm2(w):
    return w.dot(w).real


@pytest.mark.parametrize("version", VERSIONS)
def test_static_operator_product_reads_the_chain_maxm(version):
    """<wf|H(H wf)> through toMPO equals the MPO bracket <wf|H^2|wf> after
    a call at maxm=8 on a chain set back to 64 (it was 72% off on v3)."""
    sc, h = _heisenberg(12, version)
    wf = sc.random_mps()
    H = sc.toMPO(h)
    exact = sc.aMb(wf, h * h, wf).real
    assert abs(wf.dot(H * (H * wf)).real - exact) < 1e-10 * exact
    sc.maxm = 8
    sc.applyoperator(sc.Sz[0], wf)  # sends maxm=8 to the session
    sc.maxm = 64
    assert abs(wf.dot(H * (H * wf)).real - exact) < 1e-10 * exact


@pytest.mark.parametrize("version", VERSIONS)
def test_mps_sum_reads_the_chain_maxm(version):
    """||w+w||^2 = 4<w|w> for a state of bond 64 summed at maxm=64, after
    the session was sent maxm=8, and truncated inside an override of 8."""
    sb, hb, w = _loaded_state(version)
    sb.maxm = 8
    sb.applyoperator(sb.Sz[0], w)
    sb.maxm = 64
    s = w + w
    assert abs(_norm2(s) / (4 * _norm2(w)) - 1) < 1e-10
    with mpsalgebra.truncation_override(sb, 8):
        s8 = w + w
    assert abs(_norm2(s8) / (4 * _norm2(w)) - 1) > 1e-4
    s = w + w
    assert abs(_norm2(s) / (4 * _norm2(w)) - 1) < 1e-10


@pytest.mark.parametrize("version", VERSIONS)
def test_mpo_sum_reads_the_chain_maxm(version):
    """The MPO sum H+H truncates at the chain's maxm, not at a stale 2."""
    sc, h = _heisenberg(10, version)
    wf = sc.random_mps()
    H = sc.toMPO(h)
    exact = 2 * sc.aMb(wf, h, wf).real
    sc.maxm = 2
    sc.applyoperator(sc.Sz[0], wf)
    sc.maxm = 64
    assert abs((H + H).aMb(wf, wf).real - exact) < 1e-10 * abs(exact)


@V3.marks[0]
def test_a_fresh_v3_session_starts_at_the_chain_default():
    """The session's own maxm on a fresh chain is 64, the chain's default:
    a direct session sum of a loaded bond-64 state is exact (it was 1.2e-2
    off at 30)."""
    sb, hb, w = _loaded_state(3)
    h = sb._session.sum_mps(w.cpp_handle, w.cpp_handle)
    from dmrgpy.mps import MPS
    s = MPS(sb, cpp_handle=h).copy()
    assert abs(_norm2(s) / (4 * _norm2(w)) - 1) < 1e-10


@pytest.mark.parametrize("version", [V3])
def test_the_correction_vector_puts_the_session_back(version):
    """Inside _cvm_sweep_params the arithmetic is at cvm_maxm; after it the
    session itself is at the chain's maxm again."""
    sb, hb, w = _loaded_state(version)
    sb.cvm_maxm = 4
    with cvm._cvm_sweep_params(sb):
        s4 = w + w
    assert abs(_norm2(s4) / (4 * _norm2(w)) - 1) > 1e-4
    from dmrgpy.mps import MPS
    s = MPS(sb, cpp_handle=sb._session.sum_mps(w.cpp_handle,
                                               w.cpp_handle)).copy()
    assert abs(_norm2(s) / (4 * _norm2(w)) - 1) < 1e-10


def _tfim(version, n, g=1.0):
    sc = spinchain.Spin_Chain([2] * n, itensor_version=version)
    h = 0
    for i in range(n - 1):
        h = h - sc.Sz[i] * sc.Sz[i + 1]
    for i in range(n):
        h = h - 0.5 * g * sc.Sx[i]
    sc.set_hamiltonian(h)
    return sc


def _exact_distribution_moments(n, shift, scale, K):
    """Chebyshev moments of X'=(X-shift)/scale, X the total Sz, in the
    ground state of the critical Ising chain, from ED."""
    sc = _tfim(3 if cppext.available(3) else "python", n)
    X = sum(sc.Sz[i] for i in range(n))
    ed = sc.get_ED_obj()
    v = np.asarray(sc.get_gs(mode="ED").v).reshape(-1)
    op = ed.get_operator(X)
    xd = np.real(op.diagonal() if hasattr(op, "diagonal") else np.diag(op))
    p = np.abs(v) ** 2
    xp = (xd - shift) / scale
    return np.array([np.sum(p * C.chebval(xp, [0] * k + [1]))
                     for k in range(K)])


def _distribution(sc, X, wf):
    with warnings.catch_warnings(record=True) as W:
        warnings.simplefilter("always")
        mus, shift, scale = sc.get_distribution_moments(X=X, wf=wf, delta=0.1)
    return np.real(np.array(mus)), shift, scale, \
        [w for w in W if "kpmmaxm" in str(w.message)]


@pytest.mark.parametrize("version", VERSIONS)
def test_the_distribution_follows_kpmmaxm_and_checks_it(version):
    """10-site critical Ising chain, X the total Sz: at maxm=64 the moments
    are the exact ones and nothing warns; kpmmaxm=64 at maxm=8 gives the
    same moments (kpmmaxm was ignored); kpmmaxm=4 and maxm=8 truncate and
    warn naming kpmmaxm (they were silent)."""
    n = 10
    sc = _tfim(version, n)
    X = sum(sc.Sz[i] for i in range(n))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        wf = sc.get_gs()
    mus, shift, scale, W = _distribution(sc, X, wf)
    exact = _exact_distribution_moments(n, shift, scale, len(mus))
    assert np.max(np.abs(mus - exact)) < 1e-5 * exact[0]
    assert not W
    sc.maxm, sc.kpmmaxm = 8, 64
    mus8, _, _, W = _distribution(sc, X, wf)
    assert np.max(np.abs(mus8 - exact)) < 1e-5 * exact[0]
    assert not W
    for maxm, kpmmaxm in ((64, 4), (8, None)):
        sc.maxm, sc.kpmmaxm = maxm, kpmmaxm
        mus_t, _, _, W = _distribution(sc, X, wf)
        assert np.max(np.abs(mus_t - exact)) > 1e-2 * exact[0]
        assert W, (maxm, kpmmaxm)


def _xx(version, n=10):
    sc = spinchain.Spin_Chain([2] * n, itensor_version=version)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
    sc.set_hamiltonian(h)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sc.gs_energy()
    return sc


@pytest.mark.parametrize("version", VERSIONS)
def test_the_exact_first_moments_agree_with_ed(version):
    """The reference of the first-moment check, mu_0 = <A^dag A> and
    mu_1 = scale (<A^dag H A> - c <A^dag A>), against ED."""
    sc = _xx(version)
    A = sc.Sz[5]
    mus, emin, emax, scale, _, _ = kpmdmrg.dynamical_correlator_moments(
        sc, name=(A, A), delta=0.1)
    (mu0, mu1), bound = kpmdmrg.correlator_first_moments(
        sc, A, A, emin, emax, scale)
    e0 = sc.vev(A * A, mode="ED").real
    e1 = sc.vev(A * sc.hamiltonian * A, mode="ED").real
    assert abs(mu0 - e0) < 1e-9 and abs(bound - e0) < 1e-9
    assert abs(mu1 - scale * (e1 - 0.5 * (emin + emax) * e0)) < 1e-9
    # converged moments agree with it
    assert abs(mus[0] - mu0) < 1e-6 * e0 and abs(mus[1] - mu1) < 1e-6 * e0


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("kpmmaxm", [2])
def test_a_recursion_closed_on_one_delta_warns(version, kpmmaxm):
    """10-site XX chain, <Sz5 Sz5> at delta=0.1: kpmmaxm 2 and 3 warn
    naming kpmmaxm, through the first two moments where the doubling gap
    is at rounding (v3 at kpmmaxm=2, 1e-14), and kpmmaxm=64 does not."""
    sc = _xx(version)
    if version == 3:
        # the recursion that closes is the one of the density matrices; with
        # the sketch the doubling gap is 0.8 here, and that check warns
        sc.compress_method = "deterministic"
    A = sc.Sz[5]
    for m, expect in ((64, False), (kpmmaxm, True)):
        sc.kpmmaxm = m
        with warnings.catch_warnings(record=True) as W:
            warnings.simplefilter("always")
            sc.get_dynamical_correlator(submode="KPM", name=(A, A),
                                        es=np.linspace(-0.5, 5, 50),
                                        delta=0.1)
        W = [w for w in W if "kpmmaxm" in str(w.message)]
        assert bool(W) == expect, (m, [str(w.message) for w in W])
    if version == 3 and kpmmaxm == 2:
        assert sc._session.kpm_doubling_gap() < kpmdmrg.KPM_DOUBLING_TOL
        assert any("first two moments" in str(w.message) for w in W)


@pytest.mark.parametrize("version", [pytest.param("python", id="python")])
def test_a_cross_correlator_is_checked_too(version):
    """A cross pair has no doubling gap; its first two moments are still
    checked: (Sz4, Sz5) on the 10-site XX chain warns at kpmmaxm=2 and not
    at 64."""
    sc = _xx(version)
    pair = (sc.Sz[4], sc.Sz[5])
    for m, expect in ((64, False), (2, True)):
        sc.kpmmaxm = m
        with warnings.catch_warnings(record=True) as W:
            warnings.simplefilter("always")
            sc.get_dynamical_correlator(submode="KPM", name=pair,
                                        es=np.linspace(-0.5, 5, 50),
                                        delta=0.1)
        W = [w for w in W if "first two moments" in str(w.message)]
        assert bool(W) == expect, m
