"""The deflated ED eigensolver solves a Hermitian matrix with real entries
in real arithmetic (algebra.real_arpack). These tests hold it against the
complex route it replaced: the same levels, every copy of a degenerate
multiplet, the same space of states, complex128 vectors, and the complex
route kept for a matrix with any imaginary entry."""
import numpy as np
import pytest
import scipy.linalg as dlg

from dmrgpy import spinchain
from dmrgpy.algebra import algebra


def _heisenberg(n, j=1.0, field=0.0, sy=0.0):
    sc = spinchain.Spin_Chain(["S=1/2"] * n, mode="ED")
    h = j * sum(sc.SS(i, i + 1) for i in range(n - 1)) + field * sc.Sz[0]
    if sy: h = h + sy * sc.Sy[0]
    sc.set_hamiltonian(h)
    return sc.get_ED_obj().get_hamiltonian()


def _solve(h, n, real):
    old = algebra.real_arpack
    algebra.real_arpack = real
    try:
        return algebra.lowest_states(h, n=n)
    finally:
        algebra.real_arpack = old


@pytest.mark.parametrize("j,n", [(-1.0, 8), (-1.0, 16), (1.0, 8)])
def test_real_route_gives_the_levels_of_the_complex_one(j, n):
    """11 sites, dimension 2048 (above algebra.maxsize, so ARPACK). The
    ferromagnet has a 12-fold ground level, so n=8 asks for copies of one
    level and n=16 crosses into the next one."""
    h = _heisenberg(11, j=j, field=0.0 if j < 0 else 0.3)
    assert algebra._real_matrix(h) is not None
    es_c, vs_c = _solve(h, n, real=False)
    es_r, vs_r = _solve(h, n, real=True)
    exact = dlg.eigvalsh(h.toarray().real)[:n] # h is real
    assert len(es_r) == n
    assert np.max(np.abs(es_r - exact)) < 1e-12
    assert np.max(np.abs(es_r - es_c)) < 1e-12
    V = np.array(vs_r).T
    assert V.dtype == np.complex128
    assert np.max(np.abs(V.conj().T @ V - np.eye(n))) < 1e-12
    for e, v in zip(es_r, vs_r):
        assert np.linalg.norm(h @ v - e * v) < 1e-10
    if j > 0: # no degeneracy cut at n: the two spaces are the same
        sv = np.linalg.svd(np.array(vs_c).conj() @ V, compute_uv=False)
        assert np.min(sv) == pytest.approx(1.0, abs=1e-10)


def test_ground_state_is_the_same_ray():
    h = _heisenberg(11, field=0.3)
    (e_c,), (v_c,) = _solve(h, 1, real=False)
    (e_r,), (v_r,) = _solve(h, 1, real=True)
    assert e_r == pytest.approx(e_c, abs=1e-12)
    assert abs(np.vdot(v_c, v_r)) == pytest.approx(1.0, abs=1e-12)
    assert v_r.dtype == np.complex128


def test_a_matrix_with_an_imaginary_entry_stays_complex():
    h = _heisenberg(11, field=0.3, sy=0.3)
    assert algebra._real_matrix(h) is None
    tiny = _heisenberg(11, field=0.3, sy=1e-9) # a small entry is not zero
    assert algebra._real_matrix(tiny) is None
    es, vs = _solve(h, 2, real=True)
    exact = dlg.eigvalsh(h.toarray())[:2]
    assert np.max(np.abs(es - exact)) < 1e-12


def test_real_matrix_of_the_dense_and_sparse_kinds():
    h = _heisenberg(4, field=0.3)
    for m in (h, h.tocsc(), h.tocoo(), h.toarray(), np.asmatrix(h.toarray())):
        r = algebra._real_matrix(m)
        assert r is not None and r.dtype == np.float64
        d = r.toarray() if hasattr(r, "toarray") else np.asarray(r)
        assert np.array_equal(d, h.toarray().real)
        data = r.data if hasattr(r, "toarray") else np.asarray(r)
        src = m.data if hasattr(m, "toarray") else np.asarray(m)
        assert not np.shares_memory(data, src) # not a view of the cache
        assert data.flags.c_contiguous
