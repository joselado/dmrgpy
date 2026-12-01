"""pyitensor's thin SVD falls back to LAPACK's gesvd when gesdd does not
converge on a finite matrix, and still raises on NaN entries (Phase 5 of
docs/nh_eigensolver_plan.md)."""
import numpy as np
import pytest

import importlib
psvd = importlib.import_module("dmrgpy.pyitensor.svd")


def _failing_gesdd(monkeypatch):
    calls = []
    def svd(a, full_matrices=True, **kw):
        calls.append(a.shape)
        raise np.linalg.LinAlgError("SVD did not converge")
    monkeypatch.setattr(np.linalg, "svd", svd)
    return calls


def test_gesvd_takes_over_when_gesdd_fails(monkeypatch):
    rng = np.random.default_rng(0)
    m = rng.normal(size=(40, 25)) + 1j * rng.normal(size=(40, 25))
    U0, S0, Vh0 = np.linalg.svd(m, full_matrices=False)
    calls = _failing_gesdd(monkeypatch)
    U, S, Vh = psvd.thin_svd(m)
    assert calls == [(40, 25)]
    assert np.allclose(S, S0, atol=1e-12)
    assert np.allclose((U * S) @ Vh, m, atol=1e-12)


def test_the_truncated_svd_survives_a_gesdd_failure(monkeypatch):
    """The exact-SVD branch of _svd_truncated, below the Gram size."""
    rng = np.random.default_rng(1)
    m = rng.normal(size=(8, 12))
    ref = psvd._svd_truncated(m, 0., None, 1)
    _failing_gesdd(monkeypatch)
    U, S, S_host, Vh, keep, disc = psvd._svd_truncated(m, 0., None, 1)
    assert keep == ref[4]
    assert np.allclose(S, ref[1], atol=1e-12)
    assert np.allclose((U * S[:keep]) @ Vh, m, atol=1e-12)


def test_nan_entries_still_raise(monkeypatch):
    m = np.ones((5, 4))
    m[2, 1] = np.nan
    _failing_gesdd(monkeypatch)
    with pytest.raises(np.linalg.LinAlgError, match="NaN or inf"):
        psvd.thin_svd(m)


def test_the_gram_route_survives_a_gesdd_failure(monkeypatch):
    """Above _GRAM_MIN_DIM the kept block is factorized by thin_svd too."""
    rng = np.random.default_rng(2)
    m = rng.normal(size=(40, 30)) @ np.diag(np.logspace(0, -3, 30))
    ref = psvd._svd_truncated(m, 0., 10, 1)
    calls = _failing_gesdd(monkeypatch)
    U, S, S_host, Vh, keep, disc = psvd._svd_truncated(m, 0., 10, 1)
    assert calls == [(40, 10)] # the kept block M W, so the Gram branch ran
    assert keep == ref[4] == 10
    assert np.allclose((U * S[:keep]) @ Vh, (ref[0] * ref[1][:10]) @ ref[3],
                       atol=1e-12)


def test_a_failed_gram_eigh_takes_the_exact_svd(monkeypatch):
    rng = np.random.default_rng(3)
    m = rng.normal(size=(30, 40))
    def eigh(a, *args, **kw):
        raise np.linalg.LinAlgError("Eigenvalues did not converge")
    monkeypatch.setattr(np.linalg, "eigh", eigh)
    U, S, S_host, Vh, keep, disc = psvd._svd_truncated(m, 0., None, 1)
    assert keep == 30
    assert np.allclose((U * S[:keep]) @ Vh, m, atol=1e-12)


def test_non_finite_singular_values_raise(monkeypatch):
    """An SVD that returns inf or NaN without raising (numpy for some inf
    entries, a device SVD for NaN) is caught by the check of the spectrum."""
    _svd = np.linalg.svd
    def svd(a, full_matrices=True, **kw):
        U, S, Vh = _svd(a, full_matrices=full_matrices)
        S = S.copy()
        S[0] = np.inf
        return U, S, Vh
    monkeypatch.setattr(np.linalg, "svd", svd)
    with pytest.raises(np.linalg.LinAlgError, match="NaN or inf singular"):
        psvd._svd_truncated(np.ones((6, 5)), 0., None, 1)
