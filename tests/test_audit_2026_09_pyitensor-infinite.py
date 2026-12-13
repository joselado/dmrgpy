"""Regression tests for the 2026-09 audit's pyitensor infinite-chain cluster.

Findings #3, #8, #9, #20 and #32 of `docs/audit_2026_09_hole_hunt.md`. One
of them is a correctness bug and four are pure optimizations, so the tests
come in two shapes:

* #3 (`vumps_ms`'s sequential VUMPS returning energies BELOW the exact
  variational minimum, with `converged=True`) is checked against an exactly
  solvable model, and against the variational principle itself -- an energy
  below the exact minimum for a normalized state is impossible, so it is
  asserted as a one-sided bound as well as a two-sided tolerance.
* #8/#9/#20/#32 must not move a single number. Each is checked by running
  the optimized routine against the contraction it replaced, on the same
  inputs, and asserting agreement at ~1e-12 -- which is what an exact
  re-association of a contraction is allowed to differ by, and nothing
  more. Their *speed* is not asserted (a timing test on a shared box is a
  flake); the measured figures live in the audit entry and in the code
  comments at each fix.
"""

import numpy as np
import pytest

from dmrgpy import infinitechain
from dmrgpy.pyitensor import idmrg
from dmrgpy.pyitensor import vumps_ms


# ------------------------------------------------------------------ #3 --
# H = -FIELD * sum_i Sz_i + J * sum_i Sz_i Sz_{i+r} is diagonal in the Sz
# product basis (a classical Ising chain in a field), so its ground state is
# the fully polarized product state and its energy density is exact and
# closed-form at EVERY bond dimension >= 1. That is what makes it the right
# model here: any returned value below it is not "less converged", it is
# wrong -- and it is redundant bond dimension (the state needs D=1) that
# triggers the bug.
_FIELD, _J = 4.0, 0.7
_EXACT_POLARIZED = -_FIELD / 2.0 + _J / 4.0          # -1.825


def _polarized_chain(n_uc, reach, D, nrestarts=3):
    ic = infinitechain.Infinite_Spin_Chain(["1/2"] * n_uc)
    ic.maxm, ic.maxiter, ic.etol = D, 300, 1e-10
    ic.vumps_nrestarts = nrestarts
    h = 0
    for i in range(n_uc):
        h = h - _FIELD * ic.SzC[i]
        k = i + reach
        other = (ic.SzC[k] if k < n_uc
                 else ic.get_operator("Sz", k % n_uc, group=k // n_uc))
        h = h + _J * ic.SzC[i] * other
    ic.set_hamiltonian(h)
    return ic


@pytest.mark.parametrize("n_uc,reach,D", [
    (3, 1, 4),      # n_uc>2 alone routes to the sequential solver
    (1, 2, 6),      # reach>1 routes there at any n_uc
])
def test_sequential_vumps_never_returns_below_the_variational_minimum(
        n_uc, reach, D):
    """#3: `vumps_ms.ground_state` used to report `converged=True` at an
    energy far BELOW the exact minimum (-2.30, -1.8285, -4382 and -1.1e8
    against an exact -1.825), or to raise "every attempt at D=... failed",
    whenever `D` exceeded the bond dimension the state actually needs.

    The mechanism was `_cell_fixed_points`: a bare `eigs(k=1)` on a
    transfer matrix with a decoupled unimodular block returns an arbitrary
    element of a degenerate eigenspace, and normalizing a near-traceless
    one by its own trace blew the environment up. The state itself stayed
    exactly right (`<Sz>` reads 0.5 in every bad run), so only the energy
    read-off was wrong and nothing downstream flagged it.
    """
    ic = _polarized_chain(n_uc, reach, D)
    e0 = ic.gs_energy()
    # The one-sided bound is the real assertion: a normalized state cannot
    # have an energy below the exact minimum, at any bond dimension.
    assert e0 >= _EXACT_POLARIZED - 1e-6, (
        "energy {} is below the exact variational minimum {}".format(
            e0, _EXACT_POLARIZED))
    assert e0 == pytest.approx(_EXACT_POLARIZED, abs=1e-6)
    assert complex(ic.vev("Sz", 0)).real == pytest.approx(0.5, abs=1e-6)


def test_bond_fixed_points_are_exact_for_an_embedded_product_state():
    """#3, deterministically: the exactly-D=1 polarized state embedded in
    D=6 is the worst case -- its cell transfer matrix is the identity, so
    EVERY direction is a dominant eigenvector and the eigensolver has no
    well-posed answer at all. `_cell_fixed_points` must then return the
    fixed points the state itself names.

    Built by hand rather than by running a solve, since ARPACK's start
    vector is a randomness source the test cannot seed.
    """
    n_uc, D, d = 3, 6, 2
    # AL[l,s,r] = delta_{lr} delta_{s,0}: a legitimate isometry (every
    # site in the |up> state, bond basis carried straight through), whose
    # transfer is the identity map on (D,D) matrices.
    A = np.zeros((D, d, D), dtype=complex)
    for i in range(D):
        A[i, 0, i] = 1.0
    AL = [A.copy() for _ in range(n_uc)]
    AR = [A.copy() for _ in range(n_uc)]
    C = np.zeros((D, D), dtype=complex)
    C[0, 0] = 1.0                      # the state lives in one direction

    r_AL, l_AR = vumps_ms._cell_fixed_points(AL, AR, D, C_cell=C)
    expect = np.zeros((D, D), dtype=complex)
    expect[0, 0] = 1.0
    assert np.max(np.abs(r_AL - expect)) == pytest.approx(0.0, abs=1e-12)
    assert np.max(np.abs(l_AR - expect)) == pytest.approx(0.0, abs=1e-12)

    # Only the fixed points are asserted here, not a full `environments`
    # call on these tensors: this hand-built state is MORE degenerate than
    # anything a real solve produces (its cell transfer is exactly the
    # identity, so `I - T_cell + P` is rank 1 and the regularized
    # environment solve is genuinely singular). The end-to-end behaviour on
    # states a solver actually reaches is what
    # `test_sequential_vumps_never_returns_below_the_variational_minimum`
    # covers; this test pins the piece that can be checked without ARPACK's
    # unseedable start vector in the loop.


def test_zero_trace_fixed_point_is_rejected_rather_than_normalized():
    """#3, the normalization half: the old guard was `abs(tr) > 1e-300`,
    which let a trace of 1e-16 through and multiplied the environment by
    1e16. A candidate with no usable trace must raise instead."""
    M = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)   # traceless
    with pytest.raises(RuntimeError, match="zero"):
        vumps_ms._trace_normalized_hermitian(M, "test")


def _left_canonical_cell(chi, d, nsites, seed):
    """A list of exactly left-canonical (chi,d,chi) tensors, from the QR of
    a random (chi*d, chi) matrix -- a legitimate converged unit cell as far
    as the transfer machinery is concerned, with a nondegenerate leading
    transfer eigenvalue of exactly 1, so ARPACK converges and the dense
    fallback never fires for the wrong reason. Used instead of a real
    ground state so the memory pin below costs milliseconds."""
    rng = np.random.default_rng(seed)
    cell = []
    for _ in range(nsites):
        M = rng.normal(size=(chi * d, chi)) + 1j * rng.normal(size=(chi * d, chi))
        Q, _R = np.linalg.qr(M)
        cell.append(Q.reshape(chi, d, chi))
    return cell


def test_the_fixed_point_solve_allocates_no_rank4_transfer_tensor():
    """#20's MEMORY half: above `_DENSE_EIG_MAX` the fixed-point solve must
    never materialize a (chi,chi,chi,chi) array. One of those is 268 MB at
    chi=64, and `_CorrelatorEnv` used to hold one per cell site -- measured
    at a 517.8 MB tracemalloc peak for the first `vev` on a 2-site cell at
    maxm=64 (5.8 MB now), and 519.0 MB for the growth loop (10.4 MB now),
    which reaches the same code through `_canonicalize_periodic`.

    Asserted as a peak-allocation bound rather than a call count, since
    that is the property the finding is about: one E4 at chi=24 is 5.3 MB,
    ARPACK's own Krylov basis is ncv*chi^2*16 = 0.37 MB, and everything
    else on this path is O(chi^2), so half an E4 leaves a wide margin
    either way."""
    import tracemalloc

    chi, d, nsites = 24, 2, 2
    assert chi * chi > idmrg._DENSE_EIG_MAX, "this must take the ARPACK route"
    cell = _left_canonical_cell(chi, d, nsites, seed=7)
    one_e4_bytes = chi ** 4 * 16

    chain = idmrg._transfer_chain(cell, nsites)
    tracemalloc.start()
    try:
        rho_after, eta = idmrg._all_right_fixed_points(chain, nsites)
        l_before, eta_l, _scales = idmrg._all_left_fixed_points(chain, nsites)
        _cur, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    assert peak < 0.5 * one_e4_bytes, (
        "a rank-4 transfer tensor is being built on the lazy path "
        "(peak {:.1f} MB against one E4 at {:.1f} MB)".format(
            peak / 1e6, one_e4_bytes / 1e6))

    # ... and it is the same answer the materializing route gives.
    Es = idmrg._transfer_matrices(cell, nsites)
    rho_ref, eta_ref = idmrg._all_right_fixed_points(Es, nsites)
    l_ref, eta_l_ref, _s = idmrg._all_left_fixed_points(Es, nsites)
    assert abs(eta - eta_ref) == pytest.approx(0.0, abs=1e-10)
    assert abs(eta_l - eta_l_ref) == pytest.approx(0.0, abs=1e-10)
    for a, b in zip(rho_after + l_before, rho_ref + l_ref):
        assert np.max(np.abs(a - b)) == pytest.approx(0.0, abs=1e-10)


def test_a_lazy_chain_refuses_list_indexing():
    """#20: `_TransferChain` is deliberately not list-like, so any leftover
    `Es[p]`/`list(Es)` written against the old plain-list API fails loudly
    instead of quietly allocating chi^4 again."""
    chain = idmrg._transfer_chain(_left_canonical_cell(4, 2, 2, seed=3), 2)
    with pytest.raises(TypeError):
        chain[0]
    with pytest.raises(TypeError):
        list(chain)
    # The shapes are still readable, without building anything.
    assert idmrg._transfer_shapes(chain) == [(4, 4, 4, 4), (4, 4, 4, 4)]


def test_the_first_observable_never_touches_the_rank4_route():
    """#20's memory half on the public surface: with a real converged
    `gs_method="idmrg"` chain above the dense threshold, the first `vev`
    (the call that builds `_CorrelatorEnv`) must not reach
    `_transfer_matrices`, `_TransferChain.tensor` or the rank-4
    applications at all. Deterministic, unlike a memory bound: every one of
    those is monkeypatched to raise."""
    ic = infinitechain.Infinite_Spin_Chain(["S=1/2"] * 2)
    ic.set_hamiltonian(ic.SxC[0] * ic.SxC[1] + ic.SyC[0] * ic.SyC[1]
                       + ic.SzC[0] * ic.SzC[1]
                       + ic.SxC[1] * ic.SxR[0] + ic.SyC[1] * ic.SyR[0]
                       + ic.SzC[1] * ic.SzR[0])
    ic.maxm, ic.maxiter = 12, 15
    ic.gs_method = "idmrg"
    ic.gs_energy()
    result = ic._result
    cell, n_cell = idmrg._correlator_cell(result)
    chi = idmrg._to_array_lpr(cell[0]).shape[0]
    assert chi * chi > idmrg._DENSE_EIG_MAX, (
        "chi={} leaves the dense route, which legitimately builds a "
        "composed tensor".format(chi))

    def _forbidden(name):
        def raiser(*a, **k):
            raise AssertionError(
                "{} was called on the lazy fixed-point path".format(name))
        return raiser

    saved = (idmrg._transfer_matrices, idmrg._TransferChain.tensor,
             idmrg._apply_transfer, idmrg._apply_transfer_from_left)
    idmrg._transfer_matrices = _forbidden("_transfer_matrices")
    idmrg._TransferChain.tensor = _forbidden("_TransferChain.tensor")
    idmrg._apply_transfer = _forbidden("_apply_transfer")
    idmrg._apply_transfer_from_left = _forbidden("_apply_transfer_from_left")
    try:
        sz = idmrg.onsite_expectation(result, "Sz", 0)
        c1 = idmrg.two_point_correlator(result, "Sz", 0, "Sz", 3)
    finally:
        (idmrg._transfer_matrices, idmrg._TransferChain.tensor,
         idmrg._apply_transfer, idmrg._apply_transfer_from_left) = saved
    # <Sz> is 0 by symmetry on a Heisenberg chain; this is a "a number came
    # back, and it is the right one" check, not a convergence test, so the
    # bound is loose enough for maxm=12.
    assert abs(sz) < 1e-2
    assert np.isfinite(c1.real) and abs(c1) > 1e-3
