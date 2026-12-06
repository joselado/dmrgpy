"""Regressions for the faster real-time evolution of `itensor_version=
"python"` (2026-12-06), each comparing the new path to the old one.

1. A TDVP step reuses the left environments of its left-to-right
   half-sweep in the right-to-left one, and the chain loops hand the right
   environments of one step to the next (`tdvp.REUSE_ENVIRONMENTS`).
2. The host Lanczos loop of the Krylov exponential works in place
   (`tdvp.HOST_IN_PLACE`).
3. The two-site split of a Hermitian sweep takes the thin SVD at once
   (`tdvp.SPLIT_GRAM_HERMITIAN = False`).
4. The local matvecs of a Hermitian sweep take the plan in which the
   vector is never transposed (`tdvp.IN_PLACE_HERMITIAN`).

The first two do the same operations on the same numbers, so the results
are the same bit for bit. The third and the fourth move them by rounding,
and leave the non-Hermitian sweeps of a Lindbladian bit for bit.
"""

import numpy as np
import pytest

from dmrgpy import spinchain, timedependent
from dmrgpy.pyitensor import tdvp


def _neel_quench(n, maxm, method="TDVP"):
    """A Heisenberg chain and the Neel state, the exact ground state of a
    staggered field, as its start."""
    sc = spinchain.Spin_Chain(["S=1/2"] * n, itensor_version="python")
    h0 = sum((-1) ** i * sc.Sz[i] for i in range(n))
    h1 = sum(sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
             + sc.Sz[i] * sc.Sz[i + 1] for i in range(n - 1))
    sc.maxm, sc.cutoff, sc.tevol_method = maxm, 1e-12, method
    sc.set_hamiltonian(h0)
    wf = sc.get_gs()
    sc.set_hamiltonian(h1)
    return sc, wf


def _set_new(monkeypatch, on):
    monkeypatch.setattr(tdvp, "REUSE_ENVIRONMENTS", on)
    monkeypatch.setattr(tdvp, "HOST_IN_PLACE", on)


@pytest.mark.parametrize("method", ["TDVP", "TDVP_GSE"])
def test_reused_environments_give_the_same_trajectory(monkeypatch, method):
    """evolve_and_measure, two-site and one-site TDVP: the same numbers
    with the environments reused and the Krylov loop in place."""
    sc, wf = _neel_quench(10, 16, method)
    out = {}
    for on in (False, True):
        _set_new(monkeypatch, on)
        _ts, out[on] = timedependent.evolve_and_measure(
                sc, operator=sc.Sz[4] + sc.Sx[2] * sc.Sx[3], nt=12, dt=0.05,
                wf=wf)
    assert np.array_equal(out[False], out[True])


def test_reused_environments_give_the_same_td_correlator(monkeypatch):
    """quench_tdvp, the loop of submode="TD": the same spectrum."""
    n = 10
    sc = spinchain.Spin_Chain(["S=1/2"] * n, itensor_version="python")
    sc.set_hamiltonian(sum(sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
                           + sc.Sz[i] * sc.Sz[i + 1] for i in range(n - 1)))
    sc.maxm = 16
    sc.get_gs()
    es = np.linspace(-0.5, 4, 30)
    out = {}
    for on in (False, True):
        _set_new(monkeypatch, on)
        out[on] = sc.get_dynamical_correlator(
                submode="TD", name=(sc.Sz[4], sc.Sz[4]), es=es, delta=0.4,
                nt=15, dt=0.05)[1]
    assert np.array_equal(out[False], out[True])


def test_a_trajectory_builds_its_environments_once(monkeypatch):
    """With reuse on, a trajectory of nt steps builds the full right and
    left environments once, at its first step, instead of once per half
    sweep."""
    sc, wf = _neel_quench(8, 16)
    calls = []
    for name in ("_all_right_environments", "_all_left_environments"):
        real = getattr(tdvp, name)

        def spy(*a, _real=real, _name=name, **k):
            calls.append(_name)
            return _real(*a, **k)

        monkeypatch.setattr(tdvp, name, spy)
    timedependent.evolve_and_measure(sc, operator=sc.Sz[3], nt=6, dt=0.05,
                                     wf=wf)
    assert calls == ["_all_right_environments"]


def test_stored_environments_of_another_state_are_not_used():
    """A cache filled by one state does not serve another: the step of the
    second state is the step without a cache."""
    sc, wf = _neel_quench(8, 16)
    H = sc._session.build_operator(sc.hamiltonian.to_terms())
    a = wf.cpp_handle.copy()
    b = wf.cpp_handle.copy()
    tdvp.tdvp_step(b, H, 0.3, cutoff=1e-12, maxdim=16)  # b differs from a
    cache = {}
    tdvp.tdvp_step(a, H, 0.05, cutoff=1e-12, maxdim=16, env_cache=cache)
    ref = tdvp.tdvp_step(b.copy(), H, 0.05, cutoff=1e-12, maxdim=16)
    got = tdvp.tdvp_step(b.copy(), H, 0.05, cutoff=1e-12, maxdim=16,
                         env_cache=cache)
    for k in range(1, ref.length() + 1):
        assert np.array_equal(ref.A(k).array, got.A(k).array)


@pytest.mark.parametrize("kind", ["identity", "readonly", "real"])
def test_in_place_krylov_loop_takes_any_matvec(monkeypatch, kind):
    """A matvec that hands back its input, a read-only array or a real
    one leaves the in-place loop on the numbers of the old one."""
    rng = np.random.default_rng(5)
    X = rng.standard_normal((60, 60))
    A = (X + X.T) / 20
    v0 = rng.standard_normal(60) + 1j * rng.standard_normal(60)

    def matvec(x):
        if kind == "identity":
            return x
        y = A @ x
        if kind == "readonly":
            y.flags.writeable = False
        if kind == "real":
            return A @ x.real
        return y

    out = {}
    for on in (False, True):
        monkeypatch.setattr(tdvp, "HOST_IN_PLACE", on)
        out[on] = tdvp._lanczos_expm_multiply(matvec, v0.copy(), -0.3j,
                                              niter=30)
    assert np.array_equal(out[False], out[True])


def test_thin_svd_split_moves_a_trajectory_by_rounding(monkeypatch):
    """The Hermitian split without the Gram route: the same trajectory to
    rounding, at a bond dimension where the Gram route is taken."""
    sc, wf = _neel_quench(12, 32)
    out = {}
    for gram in (True, False):
        monkeypatch.setattr(tdvp, "SPLIT_GRAM_HERMITIAN", gram)
        _ts, out[gram] = timedependent.evolve_and_measure(
                sc, operator=sc.Sz[5], nt=30, dt=0.05, wf=wf)
    assert np.max(np.abs(out[True] - out[False])) < 1e-9


def test_in_place_matvec_moves_a_trajectory_by_rounding(monkeypatch):
    """The Hermitian sweeps with the in-place matvec: the same trajectory
    to rounding, in two-site and in one-site TDVP."""
    for method in ("TDVP", "TDVP_GSE"):
        sc, wf = _neel_quench(12, 32, method)
        out = {}
        for on in (False, True):
            monkeypatch.setattr(tdvp, "IN_PLACE_HERMITIAN", on)
            _ts, out[on] = timedependent.evolve_and_measure(
                    sc, operator=sc.Sz[5], nt=30, dt=0.05, wf=wf)
        assert np.max(np.abs(out[True] - out[False])) < 1e-9


def test_stiff_lindbladian_does_not_move(monkeypatch):
    """The stiff Bose-Hubbard Lindbladian of test_lindblad.py, which
    amplifies the rounding of its sweeps: the same spectrum and
    occupations bit for bit with every change of this file on and off,
    since its sweeps are non-Hermitian and keep the Gram split and the
    transposing matvec."""
    from dmrgpy import bosonchain
    from dmrgpy.lindblad import Lindblad_Chain
    out = {}
    for on in (False, True):
        _set_new(monkeypatch, on)
        monkeypatch.setattr(tdvp, "SPLIT_GRAM_HERMITIAN", not on)
        monkeypatch.setattr(tdvp, "IN_PLACE_HERMITIAN", on)
        L, N = 3, 2
        bc = bosonchain.Bosonic_Chain(L, maxnb=[N + 1] * L,
                                      itensor_version="python")
        bc.set_hamiltonian(
                sum(-(bc.Adag[j + 1] * bc.A[j] + bc.Adag[j] * bc.A[j + 1])
                    for j in range(L - 1))
                + 0.5 * sum(bc.N[j] * (bc.N[j] - 1) for j in range(L)))
        bc.maxm = 64
        jumps = [np.sqrt(10.0) * (bc.Adag[j + 1] + bc.Adag[j])
                 * (bc.A[j + 1] - bc.A[j]) for j in range(L - 1)]
        lc = Lindblad_Chain(bc, jumps)
        lam, res, obs = lc.get_spectrum(nk=20, dt=0.5, alpha=0.2,
                                        start=([1, 1, 0], [0, 1, 1]))
        out[on] = (np.asarray(lam), np.asarray(res),
                   np.array([obs(bc.N[j], 0) for j in range(L)]))
    for a, b in zip(out[False], out[True]):
        assert np.array_equal(a, b)
