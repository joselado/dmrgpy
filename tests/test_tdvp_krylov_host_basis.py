"""The host Krylov basis of the Hermitian Lanczos exponentiator of
"python" real-time evolution (pyitensor/tdvp.py's _KrylovBasis and
_krylov_run_host) keeps one contiguous row per vector and
reorthogonalizes without a conjugated copy of the basis. These tests
check its layout, and that it gives the vector of the old column layout,
kept here as the reference, to rounding.
"""

import numpy as np
import scipy.linalg as sla

from dmrgpy.pyitensor import tdvp


class _ColumnBasis(tdvp._KrylovBasis):
    """the old host layout: one (n, m) buffer, one column per vector"""

    def __init__(self, q0, m):
        self._on_device, self._k, self._stacked = False, 1, None
        self._cols = None
        self._buf = np.empty((q0.size, m), dtype=complex)
        self._buf[:, 0] = q0

    def append(self, q):
        self._buf[:, self._k] = q
        self._k += 1

    def column(self, i):
        return self._buf[:, i]

    def matrix(self):
        return self._buf[:, :self._k]


def _problem(n=300, seed=7):
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    H = (X + X.conj().T) / (2 * np.sqrt(n))
    v = rng.normal(size=n) + 1j * rng.normal(size=n)
    return H, v


def test_host_basis_is_rows_handed_out_as_columns():
    q0 = np.arange(6.0) + 1j
    b = tdvp._KrylovBasis(q0, 4)
    b.append(2 * q0)
    Q = b.matrix()
    assert Q.shape == (6, 2) and Q.dtype == complex
    assert Q.flags["F_CONTIGUOUS"]
    assert np.array_equal(b.column(1), 2 * q0)
    assert b.column(1).flags["C_CONTIGUOUS"]


def test_rows_match_the_column_layout_and_the_exact_exponential(monkeypatch):
    H, v = _problem()
    coeff = -0.7j
    mv = lambda x: H @ x
    new = tdvp._lanczos_expm_multiply(mv, v, coeff, niter=30)
    monkeypatch.setattr(tdvp, "_KrylovBasis", _ColumnBasis)
    monkeypatch.setattr(tdvp, "_host_reorthogonalize",
                        tdvp._block_reorthogonalize)
    old = tdvp._lanczos_expm_multiply(mv, v, coeff, niter=30)
    exact = sla.expm(coeff * H) @ v
    assert np.max(np.abs(new - old)) <= 1e-12 * np.max(np.abs(old))
    assert np.max(np.abs(new - exact)) <= 1e-8 * np.max(np.abs(exact))


def test_tridiagonal_eigensolver_and_its_fallback(monkeypatch):
    """stevd called directly gives the eigenpairs of eigh_tridiagonal; a
    failed stevd (info != 0) falls back to it"""
    rng = np.random.default_rng(1)
    a, b = rng.normal(size=8), np.abs(rng.normal(size=7))
    ref_w, ref_v = sla.eigh_tridiagonal(a, b)
    w, v = tdvp._eigh_tridiagonal_robust(a.copy(), b.copy())
    assert np.allclose(w, ref_w, rtol=0, atol=1e-13)
    assert np.allclose(np.abs(v), np.abs(ref_v), rtol=0, atol=1e-12)
    T = np.diag(a) + np.diag(b, 1) + np.diag(b, -1)
    assert np.allclose(T @ v, v * w, atol=1e-12)
    monkeypatch.setattr(tdvp, "_STEVD",
                        lambda d, e, compute_v=True: (d, None, 1))
    w2, v2 = tdvp._eigh_tridiagonal_robust(a.copy(), b.copy())
    assert np.array_equal(w2, ref_w) and np.array_equal(v2, ref_v)
