"""Phase 4 of docs/nh_eigensolver_plan.md: the left states of the block
Davidson solver and their pairing with the right states (the author's
choice 6 of 2026-11-30, with the two-sided Rayleigh-Ritz inside a group
picked the same day). Most tests use the non-reciprocal chain, since on a
complex-symmetric H the conjugate of the right state is its left state and
a wrong left state passes every check. The gate itself ran on 10 sites
(docs/nh_eigensolver_plan/phase4_gate_*.out).
"""
import warnings

import numpy as np
import pytest
import scipy.linalg as dlg

from dmrgpy import cppext
from dmrgpy.algebra import algebra, blockdavidson as bd

from test_block_davidson import pt_chain, nonreciprocal_chain, hatano_nelson, dense


def _dense_pairs(make, n=8):
    ch, h = make(n)
    A = dense(ch, h)
    w, VL, VR = dlg.eig(A, left=True, right=True)
    VL, VR = VL / np.linalg.norm(VL, axis=0), VR / np.linalg.norm(VR, axis=0)
    kappa = 1. / np.abs(np.einsum("ik,ik->k", VL.conj(), VR))
    return ch, h, A, w, VL, VR, kappa


def _level(w, e, depth=12):
    """The indices of the exact eigenvalues of the level nearest e (its
    copies equal to 1e-8)."""
    o = algebra.eigen_order(w)[:depth]
    k = o[int(np.argmin(np.abs(w[o] - e)))]
    return [j for j in o if abs(w[j] - w[k]) < 1e-8]


def _sine_to_left_space(VL, idx, l):
    """The sine of the angle between l and the span of the left
    eigenvectors idx: the norm of the part of the unit l outside it."""
    Q, _ = np.linalg.qr(VL[:, idx])
    l = l / np.linalg.norm(l)
    return np.linalg.norm(l - Q @ (Q.conj().T @ l))


@pytest.mark.parametrize("make", [nonreciprocal_chain, pt_chain])
def test_pairing_of_perturbed_dense_eigenvectors(make):
    """pair_left_right on the four lowest pairs of dense eig, each vector
    perturbed by 1e-8, the left states given in the reverse order: every
    right state gets the left state of its own level, the rotated left
    states are biorthogonal, and kappa is the dense one. The groups are
    the exactly degenerate levels: on the PT chain the four levels share
    one real part, and only the two real ones are one level."""
    ch, h, A, w, VL, VR, kex = _dense_pairs(make)
    o = algebra.eigen_order(w)[:4]
    rng = np.random.default_rng(3)
    def pert(v):
        d = rng.normal(size=v.size) + 1j * rng.normal(size=v.size)
        v = v + 1e-8 * d / np.linalg.norm(d)
        return v / np.linalg.norm(v)
    R = np.array([pert(VR[:, k]) for k in o]).T
    L = np.array([pert(VL[:, k]) for k in o[::-1]]).T
    er = np.array([np.vdot(r, A @ r) for r in R.T])
    el = np.array([np.vdot(l, A.conj().T @ l) for l in L.T])
    ra = np.linalg.norm(A @ R - R * er, axis=0)
    rl = np.linalg.norm(A.conj().T @ L - L * el, axis=0)
    groups, X, kappa, assigned = bd.pair_left_right(er, ra, el, rl,
            L.conj().T @ R, L.conj().T @ L)
    for rights, lefts in groups:
        Lp = L[:, lefts] @ X[groups.index((rights, lefts))]
        assert np.allclose(Lp.conj().T @ R[:, rights], np.eye(len(rights)),
                atol=1e-10)
    if make is nonreciprocal_chain:
        # levels 3 and 4 are one degenerate level at 8 sites: one group,
        # where the left state and kappa depend on the basis of the copies
        assert sorted(sorted(g[0]) for g in groups) == [[0], [1], [2, 3]]
        assert list(assigned[:2]) == [3, 2]
        # measured: equal to 3 digits; 1% leaves room for the perturbation
        assert np.allclose(kappa[:2], kex[o[:2]], rtol=1e-2)
    else:
        # the four levels are 0.24 apart in the imaginary part; before the
        # groups started from the sum of the residuals, one accidental
        # kappa of a copy joined all four
        assert sorted(sorted(g[0]) for g in groups) == [[0], [1, 2], [3]]
        assert np.allclose(kappa[[0, 3]], kex[o[[0, 3]]], rtol=1e-2)


def test_pairing_with_more_left_than_right_states():
    """A degenerate level whose right set holds one copy and whose left set
    holds both (a tied set cut by nwant): the rotated left state is the
    projection of r on the left eigenspace, a left eigenvector of the
    level with <l|r> = 1."""
    ch, h, A, w, VL, VR, kex = _dense_pairs(pt_chain)
    o = algebra.eigen_order(w)[:4]
    k1, k2 = o[1], o[2] # the two real copies of one level
    assert abs(w[k1] - w[k2]) < 1e-10
    r = VR[:, k1] + 0.3 * VR[:, k2]
    r = r / np.linalg.norm(r)
    L = VL[:, [k1, k2]]
    er = np.array([np.vdot(r, A @ r)])
    el = np.array([np.vdot(l, A.conj().T @ l) for l in L.T])
    groups, X, kappa, assigned = bd.pair_left_right(er, [1e-14], el,
            [1e-14, 1e-14], L.conj().T @ r[:, None], L.conj().T @ L)
    assert groups == [([0], [int(assigned[0]), 1 - int(assigned[0])])]
    lefts = groups[0][1]
    l = L[:, lefts] @ X[0][:, 0]
    assert abs(np.vdot(l, r) - 1.) < 1e-12
    assert np.linalg.norm(A.conj().T @ l - np.conj(w[k1]) * l) < 1e-10 * np.linalg.norm(l)
    assert _sine_to_left_space(VL, [k1, k2], l) < 1e-10


def test_pairing_refuses_orthogonal_and_missing_left_states():
    er = np.array([1., 2.])
    with pytest.raises(ValueError, match="left values"):
        bd.pair_left_right(er, [0., 0.], er[:1], [0.], np.ones((1, 2)), np.eye(1))
    with pytest.raises(ValueError, match="orthogonal"):
        bd.pair_left_right(er, [0., 0.], er, [0., 0.], np.zeros((2, 2)), np.eye(2))


def test_target_order_takes_one_value_per_target():
    """Two equal targets (the conjugates of two copies of one level) take
    two different Ritz values, not one value twice, and the nearest value
    to a target is not taken by a farther one."""
    theta = np.array([5., 1.0 + 1e-9, 1.0 - 1e-9, 3., 1.2])
    o, nw, cut = bd._target_order(theta, [1., 1.], None, None, 6, 1., 0.)
    assert sorted(o[:2]) == [1, 2]
    assert o[2] == 4 # the next nearest to a target
    res = np.zeros(5)
    o, nw, cut = bd._target_order(theta, [1., 1.], res, [0., 0.], 4, 1., 0.)
    assert nw == 2 and not cut # 1.2 is not within the residuals or the tie window
    # grown over a value as close to a target as the two residuals
    o, nw, cut = bd._target_order(theta, [1., 1.], res, [0.25, 0.25], 4, 1., 0.)
    assert nw == 3 and o[2] == 4 and not cut
    # and cut at cap when the next one would grow the set too
    o, nw, cut = bd._target_order(theta, [1., 1.], res, [2.5, 2.5], 3, 1., 0.)
    assert nw == 3 and cut
    # a value whose residual was never formed stops the growth
    res[4] = np.inf
    o, nw, cut = bd._target_order(theta, [1., 1.], res, [0.25, 0.25], 4, 1., 0.)
    assert nw == 2 and not cut


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_ed_pairs_of_the_nonreciprocal_chain(seed):
    """The gate of Phase 4 on ED vectors, on 8 sites: the certificate of
    every pair below 3 times the tolerance (each run converges its
    residual at its own Rayleigh quotient, and the certificate takes both
    at the biorthogonal energy: measured up to 1.7 times the tolerance at
    10 sites), the pairs biorthogonal, kappa the dense one to 1% (measured
    to 4 digits), the left state inside the left eigenspace of its level
    to a sine of 1e-6 (measured 7e-8 at most), and the biorthogonal energy
    1e-12 or closer to the level (measured 2.5e-14 at most, against 3e-10
    to 4e-8 for the one-sided one)."""
    ch, h, A, w, VL, VR, kex = _dense_pairs(nonreciprocal_chain)
    o = algebra.eigen_order(w)
    tol = 1e-8
    with warnings.catch_warnings():
        warnings.simplefilter("error") # a converged run is silent
        es, R, L, info = bd.block_davidson_pairs(ch, h, 4, mps=False,
                tol=tol, seed=seed)
    assert len(es) >= 4
    assert np.all(info["residuals"] <= 3 * tol)
    assert info["tol"] == tol
    assert list(info["converged"]) == list(info["residuals"] <= tol)
    # off the groups too: the pairs of distinct levels are biorthogonal
    # to the accuracy of the states
    B = info["biorthogonality"]
    assert np.allclose(B, np.eye(len(es)), atol=1e-6)
    for i, e in enumerate(es):
        idx = _level(w, e)
        k = idx[0]
        assert abs(w[k] - e) < 1e-12, (e, abs(w[k] - e))
        if len(idx) == 1:
            assert info["kappa"][i] == pytest.approx(kex[k], rel=1e-2)
        assert _sine_to_left_space(VL, idx, L[i].v) < 1e-6


def test_one_level_asked_on_a_conjugate_pair():
    """nwant=1 on the non-reciprocal chain, whose lowest level is a
    complex-conjugate pair: the right run grows over the tie to both
    members, and each one gets the left state of its own value, which the
    order of H^dagger by real part would swap."""
    ch, h, A, w, VL, VR, kex = _dense_pairs(nonreciprocal_chain)
    o = algebra.eigen_order(w)
    assert abs(w[o[0]] - np.conj(w[o[1]])) < 1e-10 and abs(w[o[0]].imag) > 0.1
    es, R, L, info = bd.block_davidson_pairs(ch, h, 1, mps=False, seed=0)
    assert len(es) == 2
    # ordered by the imaginary part inside the pair
    assert es[0].imag < 0 < es[1].imag
    for i, e in enumerate(es):
        k = o[int(np.argmin(np.abs(w[o[:2]] - e)))]
        other = o[1] if k == o[0] else o[0]
        assert _sine_to_left_space(VL, [k], L[i].v) < 1e-6
        # biorthogonal to the right eigenvector of the other member; the
        # left eigenvectors of the two are not orthogonal (overlap 0.28)
        l = L[i].v / np.linalg.norm(L[i].v)
        assert abs(np.vdot(l, VR[:, other])) < 1e-6


def test_ill_conditioned_levels_pair_and_improve():
    """The Hatano-Nelson chain with open ends at t_r/t_l = 0.05 (kappa 1e4
    here at 8 sites, 1e5 to 1e7 at 10) at the MPS tolerance 1e-6: the
    pairing does not raise, the pairs of a group are biorthogonal, and in
    the median over the pairs the biorthogonal energy of the two-sided
    Rayleigh-Ritz is closer to its level than the one-sided one (measured
    at 10 sites, three seeds, in 11 of 12 pairs). Each value is matched to
    a distinct level. The pairs recombined in the group warn."""
    ch, h = hatano_nelson(8)
    A = dense(ch, h)
    w = dlg.eigvals(A)
    o = algebra.eigen_order(w)
    # the group of three is recombined, and its certificates (1e-4 to 8e-4
    # measured) are far above 10 times the tolerance: the warning picked by
    # the Fable read of 2026-11-30
    with pytest.warns(RuntimeWarning, match="recombined"):
        es, R, L, info = bd.block_davidson_pairs(ch, h, 4, mps=False,
                tol=1e-6)
    assert len(es) >= 4
    B = info["biorthogonality"]
    for rights, lefts in info["groups"]:
        assert np.allclose(B[np.ix_(rights, rights)], np.eye(len(rights)),
                atol=1e-8)
    from scipy.optimize import linear_sum_assignment
    ref = w[o[:8]]
    def dist(vals):
        D = np.abs(np.asarray(vals)[:, None] - ref[None, :])
        a, b = linear_sum_assignment(D)
        return D[a, b]
    assert np.median(dist(es)) < np.median(dist(info["one_sided"]))


MPS_BACKENDS = ["python"] + ([3] if cppext.available(3) else [])


@pytest.mark.parametrize("backend", MPS_BACKENDS)
def test_mps_pairs_of_the_nonreciprocal_chain(backend):
    """The same on MPS at 6 sites and maxm=64, where nothing truncates:
    the certificate, which holds the left residual measured untruncated,
    below 3 times the tolerance, the left state biorthogonal to the right
    state of the other member of the pair (a swapped one is not), kappa
    the dense one, and the biorthogonal energy closer to the level than
    the one-sided one by at least 100."""
    ed, h, A, w, VL, VR, kex = _dense_pairs(nonreciprocal_chain, 6)
    o = algebra.eigen_order(w)
    ch, h = nonreciprocal_chain(6)
    if backend == "python": ch.setup_python()
    else: ch.setup_cpp(version=backend)
    ch.maxm, ch.cutoff = 64, 1e-12
    ch.set_hamiltonian(h)
    es, R, L, info = bd.block_davidson_pairs(ch, h, 2, mps=True)
    tol = max(bd.MPS_TOL_MIN, bd.MPS_CUTOFF_FACTOR * np.sqrt(ch.cutoff))
    assert np.all(info["residuals"] <= 3 * tol)
    assert np.allclose(info["biorthogonality"], np.eye(len(es)), atol=1e-4)
    for i, e in enumerate(es):
        idx = _level(w, e)
        k = idx[0]
        d_bi, d_one = abs(w[k] - e), abs(w[k] - info["one_sided"][i])
        assert d_bi < 1e-2 * d_one + 1e-12, (d_bi, d_one)
        if len(idx) == 1:
            assert info["kappa"][i] == pytest.approx(kex[k], rel=1e-2)


def test_mps_group_of_degenerate_copies_python():
    """The PT chain on MPS, four levels: its two real levels are one
    degenerate level, so one group of two goes through the two-sided
    Rayleigh-Ritz on MPS, with the left states summed and compressed. The
    pairs come back biorthogonal and below the tolerance, at the levels."""
    ed, h, A, w, VL, VR, kex = _dense_pairs(pt_chain, 6)
    ch, h = pt_chain(6)
    ch.setup_python()
    ch.maxm, ch.cutoff = 64, 1e-12
    ch.set_hamiltonian(h)
    es, R, L, info = bd.block_davidson_pairs(ch, h, 4, mps=True, seed=1)
    assert any(len(g[0]) == 2 for g in info["groups"])
    tol = max(bd.MPS_TOL_MIN, bd.MPS_CUTOFF_FACTOR * np.sqrt(ch.cutoff))
    assert np.all(info["residuals"] <= 3 * tol)
    assert np.allclose(info["biorthogonality"], np.eye(len(es)), atol=1e-4)
    for e in es:
        assert np.min(np.abs(w - e)) < 1e-6
