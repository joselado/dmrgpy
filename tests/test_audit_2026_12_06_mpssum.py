"""Regressions of the mpssum cluster of the 2026-12-06 hole hunt
(mpssum.MPSSum, chain.mps_sum).

1. The fallback of a quadratic quantity to the exact sum truncated the
   contracted state to maxm without checking what it lost: on 10 spins at
   maxm=8 the norm was 3e-2 to 2e-1 off, against 1e-8 for the pair value
   it replaced. It now forms the exact sum with nothing truncated, and the
   session keeps its maxm afterwards.
2. The rounding estimate ROUNDOFF was calibrated on 8 to 12 sites and
   understated the pair-route error of the norm of a cancelling sum on
   "python" at 20 sites by up to 1.7 times, and on v3 at 50 to 100 sites
   by up to 2.2 times. It now grows as sqrt(L).
3. contract(method=...) had one vocabulary per backend: "pairwise" raised
   ValueError on "python" and worked on v3, "densitymatrix" the reverse,
   and a typo raised NotImplementedError on v2 and julia_live. Now an
   unknown name is a ValueError everywhere and a known name a backend has
   no route for is capabilities.REFUSAL.
Every DMRG check runs over several random starts."""
import warnings

import numpy as np
import pytest

from dmrgpy import capabilities, cppext, mpssum, spinchain
from dmrgpy.mps import MPS

SEEDS = [1, 2, 3]
BACKENDS = ["python"] + ([3] if cppext.available(3) else [])


def _unit_random(sc):
    w = MPS(sc, cpp_handle=sc._session.random_mps()).copy()
    return w*(1./np.sqrt(abs(sc.overlap(w, w))))


def _bond(sc, w):
    return max(np.shape(A)[2] for A in sc._session.mps_site_arrays(w.cpp_handle))


def _truncating_case(iv, seed, n=10, m=8, eps=1e-4):
    """x = (b - a)/eps with b = a + eps (c1 + c2) formed exactly, so that
    x = c1 + c2; every operand at bond m = maxm, b at bond 3m"""
    np.random.seed(seed)
    sc = spinchain.Spin_Chain([2]*n, itensor_version=iv)
    h = sum(sc.Sz) + 0.7*sum(sc.Sx)
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps, sc.cutoff = m, 4, 1e-14
    s = sc._session
    s.set_sweep_params(m, 4, 1e-14, 0.)
    a, c1, c2 = _unit_random(sc), _unit_random(sc), _unit_random(sc)
    s.set_sweep_params(4*m, 4, 1e-16, 0.)
    b = MPS(sc, cpp_handle=s.sum_mps_weighted(
        [a.cpp_handle, c1.cpp_handle, c2.cpp_handle], [1., eps, eps],
        method="exact")).copy()
    s.set_sweep_params(m, 4, 1e-14, 0.)
    x = sc.mps_sum([b, a], [1./eps, -1./eps])
    return sc, h, x, (c1, c2)


@pytest.mark.parametrize("iv", BACKENDS)
@pytest.mark.parametrize("seed", SEEDS)
def test_fallback_truncates_nothing(iv, seed):
    """Finding 1: the norm and the expectation value of a cancelling sum
    whose exact sum needs a bond above maxm agree with the anchor from the
    exact pair elements of c1 and c2, which involve no cancellation; the
    fallback reports truncation_error 0, and contract() still truncates
    to maxm after it (the session's maxm is restored)"""
    sc, h, x, (c1, c2) = _truncating_case(iv, seed)
    assert _bond(sc, x.states[0]) > sc.maxm # the sum needs more than maxm
    ov, amb = sc.overlap, sc.aMb
    ref = np.real(ov(c1, c1) + ov(c2, c2) + 2*np.real(ov(c1, c2)))
    num = np.real(amb(c1, h, c1) + amb(c2, h, c2) + 2*np.real(amb(c1, h, c2)))
    with pytest.warns(RuntimeWarning, match="nothing truncated"):
        v, info = x.norm2(info=True)
    assert info["fallback"] == "exact sum"
    assert info["truncation_error"] == 0.
    assert info["relative_error"] > mpssum.TOL
    # The bound is the construction of b, not the fallback: b = a + eps(c1+c2)
    # is formed by a summed and canonicalized MPS, whose rounding the 1/eps
    # of x amplifies, 6e-12 to 8e-11 with the OpenBLAS build of d22 and
    # 1e-9 to 3e-9 with the MKL build of the workstation on v3. The old
    # fallback was 3e-2 to 2e-1 off, so 1e-7 still separates them.
    assert abs(v - ref)/ref < 1e-7
    with pytest.warns(RuntimeWarning, match="nothing truncated"):
        e, info = x.expectation(h, info=True)
    assert info["fallback"] == "exact sum"
    assert abs(e - num/ref) < 1e-7
    y = x.contract(method="exact")
    assert _bond(sc, y) <= sc.maxm


def test_info_has_the_same_keys_on_every_path():
    """Finding 1: info carries truncation_error on the pair route, the
    fallback and the bilinear quantities alike"""
    sc, h, x, (c1, _) = _truncating_case("python", 1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, i1 = x.norm2(info=True)
    _, i2 = x.norm2(info=True, tol=1.)
    _, i3 = x.overlap(c1, info=True)
    assert set(i1) == set(i2) == set(i3)
    assert i2["truncation_error"] is None and i3["truncation_error"] is None


def _dense(sc, w):
    As = [np.asarray(A) for A in sc._session.mps_site_arrays(w.cpp_handle)]
    v = As[0][0]
    for A in As[1:]:
        v = np.tensordot(v, A, axes=(1, 0)).reshape(-1, A.shape[2])
    return v[:, 0]


def test_estimate_bounds_the_error_at_20_sites():
    """Finding 2: on "python" at 20 sites and bond 32 the error of the
    pair-route norm of x = (b - a)/eps, b = a + 1e-5 c formed exactly, is
    below the estimate on every seed (it was 1.10 to 1.71 times the
    estimate with ROUNDOFF = 8 eps); the anchor is the dense vector of b
    and a, which loses the digits once"""
    L, chi, eps = 20, 32, 1e-5
    ratios = []
    for seed in (1, 2, 3, 4, 5):
        np.random.seed(seed)
        sc = spinchain.Spin_Chain([2]*L, itensor_version="python")
        sc.set_hamiltonian(sum(sc.Sz))
        sc.maxm, sc.nsweeps, sc.cutoff = chi, 4, 0.
        s = sc._session
        s.set_sweep_params(chi, 4, 0., 0.)
        a, c = _unit_random(sc), _unit_random(sc)
        s.set_sweep_params(4*chi, 4, 0., 0.)
        b = MPS(sc, cpp_handle=s.sum_mps_weighted(
            [a.cpp_handle, c.cpp_handle], [1., eps], method="exact")).copy()
        s.set_sweep_params(chi, 4, 0., 0.)
        xd = (_dense(sc, b) - _dense(sc, a))/eps
        ref = np.real(np.vdot(xd, xd))
        v, info = sc.mps_sum([b, a], [1/eps, -1/eps]).norm2(info=True,
                                                            tol=1.)
        ratios.append(abs(v - ref)/ref/info["relative_error"])
    assert max(ratios) <= 1.


def _ldov(Aa, Ab):
    """<a|b> from the site arrays, contracted in long double"""
    e = np.ones((1, 1), dtype=np.clongdouble)
    for A, B in zip(Aa, Ab):
        X = np.tensordot(e, B.astype(np.clongdouble), axes=(1, 0))
        e = np.tensordot(A.astype(np.clongdouble).conj(), X,
                         axes=([0, 1], [0, 1]))
    return e[0, 0]


@pytest.mark.parametrize("iv,L,chi", [("python", 100, 32), (3, 50, 64)])
def test_estimate_bounds_the_error_on_long_chains(iv, L, chi):
    """Finding 2: the same bound on longer chains, against an anchor from
    the Gram entries of the same site arrays in long double (with
    ROUNDOFF = 8 eps the error was up to 3.9 times the estimate on
    "python" at 100 sites and 1.9 times on v3 at 50)"""
    if iv not in BACKENDS:
        pytest.skip("no v3 extension")
    for seed in SEEDS:
        np.random.seed(seed)
        sc = spinchain.Spin_Chain([2]*L, itensor_version=iv)
        sc.set_hamiltonian(sum(sc.Sz))
        sc.maxm, sc.nsweeps, sc.cutoff = chi, 4, 0.
        s = sc._session
        s.set_sweep_params(chi, 4, 0., 0.)
        a, c = _unit_random(sc), _unit_random(sc)
        Aa = [np.asarray(A) for A in s.mps_site_arrays(a.cpp_handle)]
        for eps in (1e-4, 1e-5):
            s.set_sweep_params(4*chi, 4, 0., 0.)
            b = MPS(sc, cpp_handle=s.sum_mps_weighted(
                [a.cpp_handle, c.cpp_handle], [1., eps],
                method="exact")).copy()
            s.set_sweep_params(chi, 4, 0., 0.)
            Ab = [np.asarray(A) for A in s.mps_site_arrays(b.cpp_handle)]
            ref = float(np.real(_ldov(Ab, Ab) - 2*np.real(_ldov(Aa, Ab))
                                + _ldov(Aa, Aa)))/eps**2
            v, info = sc.mps_sum([b, a], [1/eps, -1/eps]).norm2(info=True,
                                                                tol=1.)
            assert abs(v - ref) <= info["error"]


def _ops_chain(iv):
    sc = spinchain.Spin_Chain([2]*6, itensor_version=iv)
    sc.set_hamiltonian(sum(sc.Sx[i]*sc.Sx[i + 1] + sc.Sz[i]*sc.Sz[i + 1]
                           for i in range(5)) + 0.1*sc.Sx[0])
    sc.maxm, sc.nsweeps = 16, 6
    return sc


# what contract(method=...) does per backend: True works, False refuses
_HAVE = {
    "python": {None: True, "exact": True, "pairwise": False,
               "densitymatrix": True},
    3: {None: True, "exact": True, "pairwise": True,
        "densitymatrix": False},
    "ED": {None: True, "exact": True, "pairwise": True,
           "densitymatrix": True},
}


@pytest.mark.parametrize("iv", BACKENDS + ["ED"])
def test_contract_has_one_vocabulary(iv):
    """Finding 3: every known name either sums or raises
    capabilities.REFUSAL, every result has the norm of the pair route, and
    a typo raises ValueError, on every backend"""
    sc = _ops_chain("python" if iv == "ED" else iv)
    if iv == "ED":
        sc.mode = "ED"
    gs = sc.get_gs()
    x = sc.mps_sum([gs, sc.applyoperator(sc.Sz[1], gs)], [1., 0.5])
    assert x.basis.contract_methods() == {m for m, ok in _HAVE[iv].items()
                                          if ok}
    for m, ok in _HAVE[iv].items():
        if ok:
            y = x.contract(method=m)
            assert abs(np.real(sc.overlap(y, y)) - x.norm2()) < 1e-10
        else:
            with pytest.raises(capabilities.REFUSAL, match=repr(m)):
                x.contract(method=m)
    for bad in ("exct", "Exact", 1):
        with pytest.raises(ValueError, match="unknown method"):
            x.contract(method=bad)


@pytest.mark.parametrize("iv", BACKENDS)
def test_contract_exact_refused_in_a_sector(iv):
    """Finding 3: in a conserved sector "exact" is refused as well, the
    session's own sums still work, the other known name is refused, and a
    typo is still a ValueError"""
    sc = spinchain.Spin_Chain([2]*6, itensor_version=iv)
    sc.set_hamiltonian(sum(sc.Sx[i]*sc.Sx[i + 1] + sc.Sy[i]*sc.Sy[i + 1]
                           + sc.Sz[i]*sc.Sz[i + 1] for i in range(5))
                       + 0.1*sc.Sz[0])
    sc.maxm, sc.nsweeps = 16, 6
    sc.set_conserved_sector(Sz=0)
    gs = sc.get_gs()
    x = sc.mps_sum([gs, sc.applyoperator(sc.Sz[1], gs)], [1., 0.5])
    with pytest.raises(capabilities.REFUSAL, match="conserved sector"):
        x.contract(method="exact")
    have = {m for m, ok in _HAVE[iv].items() if ok and m != "exact"}
    assert x.basis.contract_methods() == have
    for m in ("pairwise", "densitymatrix"):
        if m in have:
            x.contract(method=m)
        else:
            with pytest.raises(capabilities.REFUSAL, match=repr(m)):
                x.contract(method=m)
    x.contract()
    with pytest.raises(ValueError, match="unknown method"):
        x.contract(method="exct")


class _StubJuliaState():
    jlmps = None


class _StubChain():
    itensor_version = "julia_live"


def test_contract_vocabulary_on_the_pairwise_backends():
    """Finding 3: on julia_live (and v2), which sum pairwise, a typo is a
    ValueError as on the other backends, and "exact" and "densitymatrix"
    are refused; nothing reaches Julia, since the name is checked first"""
    basis = mpssum.MPSBasis(_StubChain(), [_StubJuliaState()])
    assert basis.contract_methods() == {None, "pairwise"}
    with pytest.raises(ValueError, match="unknown method"):
        basis.contract([1.], method="exct")
    for m in ("exact", "densitymatrix"):
        with pytest.raises(capabilities.REFUSAL, match="julia_live"):
            basis.contract([1.], method=m)
