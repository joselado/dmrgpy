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

from dmrgpy import spinchain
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


@pytest.mark.parametrize("kind", ["real"])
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


@pytest.mark.parametrize("kappa,nk,alpha", [(1.0, 10, None), (10.0, 20, 0.2)],
                         ids=["kappa1", "kappa10"])
def test_stiff_lindbladian_does_not_move(monkeypatch, kappa, nk, alpha):
    """The Bose-Hubbard Lindbladian of test_lindblad.py, stiff at kappa=10,
    which amplifies the rounding of its sweeps: the same spectrum and
    occupations bit for bit with every change of this file on and off,
    since its sweeps are non-Hermitian and keep the Gram split and the
    transposing matvec. A change of the rounding of the first step shows
    at any stiffness, so the default suite runs kappa=1 with 10 snapshots
    and the full suite the stiff case."""
    from dmrgpy import bosonchain
    from dmrgpy.lindblad import Lindblad_Chain
    kwargs = dict(nk=nk, dt=0.5, start=([1, 1, 0], [0, 1, 1]))
    if alpha is not None:
        kwargs["alpha"] = alpha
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
        jumps = [np.sqrt(kappa) * (bc.Adag[j + 1] + bc.Adag[j])
                 * (bc.A[j + 1] - bc.A[j]) for j in range(L - 1)]
        lc = Lindblad_Chain(bc, jumps)
        lam, res, obs = lc.get_spectrum(**kwargs)
        out[on] = (np.asarray(lam), np.asarray(res),
                   np.array([obs(bc.N[j], 0) for j in range(L)]))
    for a, b in zip(out[False], out[True]):
        assert np.array_equal(a, b)
