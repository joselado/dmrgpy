"""algebra/blockdavidson.py on ED vectors: the gate of Phase 2 of
docs/nh_eigensolver_plan.md. On the PT-symmetric XX chain, the
non-reciprocal fermion chain and a boundary-driven Lindbladian, three seeds
each: the returned levels are the lowest of dense eig as a set, degenerate
copies counted, every residual below the tolerance, and at most five times
the products of scipy eigs on the same matrix.
"""
import warnings

import numpy as np
import pytest
import scipy.linalg as dlg
import scipy.sparse.linalg as slg

from dmrgpy import spinchain, fermionchain
from dmrgpy.algebra import algebra, blockdavidson
from dmrgpy.lindblad import Lindblad_Chain


def pt_chain(n=10, g=0.3):
    sc = spinchain.Spin_Chain(["S=1/2"] * n)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
    for i in range(n):
        h = h + 1j * g * (-1)**i * sc.Sz[i]
    sc.set_hamiltonian(h)
    return sc, h


def nonreciprocal_chain(n=10, tr=1.0, tl=0.6, gamma=0.7, v=0.5):
    fc = fermionchain.Fermionic_Chain(n)
    h = 0
    for i in range(n - 1):
        h = h + tr * fc.Cdag[i] * fc.C[i + 1] + tl * fc.Cdag[i + 1] * fc.C[i]
    for i in range(n):
        h = h + 1j * gamma * (-1)**i * fc.N[i]
    for i in range(n - 1):
        h = h + v * (fc.N[i] - 0.5) * (fc.N[i + 1] - 0.5)
    fc.set_hamiltonian(h)
    return fc, h


def hatano_nelson(n=10, tr=0.05, tl=1.0, v=0.5):
    fc = fermionchain.Fermionic_Chain(n)
    h = 0
    for i in range(n - 1):
        h = h + tr * fc.Cdag[i] * fc.C[i + 1] + tl * fc.Cdag[i + 1] * fc.C[i]
    for i in range(n - 1):
        h = h + v * (fc.N[i] - 0.5) * (fc.N[i + 1] - 0.5)
    fc.set_hamiltonian(h)
    return fc, h


def driven_xxz(n=4, delta=0.5, g=0.5):
    """-L of an XXZ chain with spin injected at one end and removed at the
    other, on the doubled chain: its smallest real parts are the slowest
    modes, the steady state at 0."""
    sc = spinchain.Spin_Chain(["S=1/2"] * n)
    H = sum(sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
            + delta * sc.Sz[i] * sc.Sz[i + 1] for i in range(n - 1))
    sp = sc.Sx[0] + 1j * sc.Sy[0]
    sm = sc.Sx[n - 1] - 1j * sc.Sy[n - 1]
    lc = Lindblad_Chain(sc, [np.sqrt(g) * sp, np.sqrt(g) * sm], H=H)
    ch = lc.doubled
    op = -1 * lc.L
    ch.set_hamiltonian(op)
    return ch, op


def dense(ch, h):
    m = ch.get_ED_obj().MO2matrix(h)
    return m.toarray() if hasattr(m, "toarray") else np.array(m)


def matched(es, ref, tol):
    left, count = list(ref), 0
    for e in es:
        d = [abs(e - x) for x in left]
        if d and min(d) < tol:
            left.pop(int(np.argmin(d)))
            count += 1
    return count


def eigs_products(hm, k, seed):
    cnt = [0]
    def mv(x):
        cnt[0] += 1
        return hm @ x
    op = slg.LinearOperator(hm.shape, matvec=mv, dtype=complex)
    v0 = np.random.default_rng(seed).normal(size=hm.shape[0]) + 0j
    slg.eigs(op, k=k, which="SR", tol=0, v0=v0)
    return cnt[0]


@pytest.mark.parametrize("make", [pt_chain, nonreciprocal_chain, driven_xxz])
@pytest.mark.parametrize("seed", [0, 1, 2])
def test_gate_on_ed_vectors(make, seed):
    ch, h = make()
    hm = dense(ch, h)
    w = dlg.eigvals(hm)
    th, vecs, res, info = blockdavidson.block_davidson(ch, h, 4, mode="ED",
            seed=seed)
    assert info["converged"]
    assert np.all(res <= 1e-8)
    ref = w[algebra.eigen_order(w)][:len(th)]
    assert matched(th, ref, 1e-6) == len(th)
    X = np.array([x.v / np.linalg.norm(x.v) for x in vecs]).T
    for k in range(len(th)):
        assert np.linalg.norm(hm @ X[:, k] - th[k] * X[:, k]) < 1e-6
    assert np.sum(np.linalg.svd(X, compute_uv=False) > 1e-6) == len(th)
    assert info["nmv"] <= 5 * eigs_products(hm, 4, seed)


def test_tied_set_at_the_edge_grows():
    """nwant=2 on the PT chain cuts the four levels of one real part: the
    wanted set grows to all four, the copies of the degenerate one
    included."""
    ch, h = pt_chain()
    hm = dense(ch, h)
    w = dlg.eigvals(hm)
    th, vecs, res, info = blockdavidson.block_davidson(ch, h, 2, mode="ED")
    assert len(th) == 4
    assert matched(th, w[algebra.eigen_order(w)][:4], 1e-6) == 4


def test_ritz_values_below_the_spectrum_appear_and_go(monkeypatch):
    """Item 7 of Phase 2: on the Hatano-Nelson chain with open ends at
    t_r/t_l = 0.05 the numerical range reaches 1.76 below the spectrum,
    and Ritz values below it persist for most iterations. The test first
    asserts that they appear; the solver still returns levels, each within
    kappa*r of the spectrum, kappa the condition number of the level (1e5
    to 1e7 here), so the distance is checked with the residual bound and
    not at 1e-6."""
    ch, h = hatano_nelson()
    hm = dense(ch, h)
    herm, _ = hatano_nelson(tr=np.sqrt(0.05), tl=np.sqrt(0.05))
    exact = np.sort(np.linalg.eigvalsh(dense(herm, herm.hamiltonian)))
    trace = []
    ritz = blockdavidson._Basis.ritz
    def spy(self):
        th, C = ritz(self)
        trace.append(np.min(th.real))
        return th, C
    monkeypatch.setattr(blockdavidson._Basis, "ritz", spy)
    th, vecs, res, info = blockdavidson.block_davidson(ch, h, 4, mode="ED")
    assert np.min(trace) < exact[0] - 0.5
    assert info["converged"]
    assert matched(th, exact[:4], 1e-3) == 4


def test_refuses_mps():
    """MPS go to block_davidson_mps, which measures what it reports."""
    ch, h = pt_chain(4)
    ch.setup_python()
    with pytest.raises(NotImplementedError, match="block_davidson_mps"):
        blockdavidson.block_davidson(ch, h, 2, mode="DMRG")


def test_basis_too_small_for_a_restart():
    ch, h = pt_chain(4)
    with pytest.raises(ValueError, match="mmax"):
        blockdavidson.block_davidson(ch, h, 4, mode="ED", mmax=12)


def test_space_smaller_than_the_block():
    """A 2-site chain has 4 states, fewer than nwant+2 = 5: the start
    raises instead of drawing random vectors forever."""
    ch, h = pt_chain(2)
    with pytest.raises(ValueError, match="fewer than"):
        blockdavidson.block_davidson(ch, h, 3, mode="ED", mmax=15)


def test_tolerance_zero_stops_when_the_basis_spans_the_space():
    """With tol=0 nothing converges; on a 16-state chain the basis spans
    the space, no direction can be added, and the solver returns with a
    warning instead of looping without a product."""
    ch, h = pt_chain(4)
    hm = dense(ch, h)
    w = dlg.eigvals(hm)
    with pytest.warns(RuntimeWarning, match="spans the space"):
        th, vecs, res, info = blockdavidson.block_davidson(ch, h, 2,
                mode="ED", tol=0.)
    assert not info["converged"]
    assert matched(th, w[algebra.eigen_order(w)][:len(th)], 1e-10) == len(th)


def test_matrix_residual_matches_the_formed_one():
    """The residual from S, A and K alone, which the MPS version stops on,
    against the residual vector formed explicitly."""
    ch, h = nonreciprocal_chain(6)
    M = ch.toMPO(h, mode="ED")
    basis = blockdavidson._Basis(lambda x: M * x)
    rng = np.random.default_rng(0)
    for _ in range(8):
        v, ratio = basis.orthogonalize(blockdavidson._random_vector(ch, rng, "ED"))
        basis.add(v)
    theta, C = basis.ritz()
    for k in range(len(theta)):
        x = blockdavidson._combine(ch, basis.Z, C[:, k])
        hx = blockdavidson._combine(ch, basis.HZ, C[:, k])
        r = hx - theta[k] * x
        assert abs(basis.matrix_residual(theta[k], C[:, k])
                   - np.sqrt(abs(r.dot(r)))) < 1e-10
