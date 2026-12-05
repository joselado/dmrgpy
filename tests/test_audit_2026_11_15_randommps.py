"""Regression of docs/audit_2026_11_15_hole_hunt.md, finding 4: the random
start MPS of "python" piled the norm up on the moving center, about
sqrt(d*m) per site, and overflowed the double range near 300 sites at
maxm=128, so every solve without a sector raised LinAlgError before its
first sweep. The center is now brought back to unit norm at every step of
the canonicalizing sweep, which leaves the state unchanged."""

import numpy as np

from dmrgpy import spinchain
from dmrgpy.pyitensor.mpsalgebra import inner, randomMPS


def _sites(n):
    sc = spinchain.Spin_Chain([2] * n, itensor_version="python")
    sc.set_hamiltonian(sum(sc.Sz[i] * sc.Sz[i + 1] for i in range(n - 1)))
    return sc._session.sites


def test_random_mps_is_finite_and_normalized_at_330_sites():
    np.random.seed(1234)
    psi = randomMPS(_sites(330), 128)
    for i in range(1, 331):
        assert np.all(np.isfinite(np.asarray(psi.A(i).array)))
    assert abs(inner(psi, psi) - 1.0) < 1e-10


def test_random_mps_is_left_canonical():
    # The center sits on the last site, so every other tensor is a left
    # isometry; the per-step rescaling must not break that.
    np.random.seed(7)
    psi = randomMPS(_sites(12), 8)
    for i in range(1, 12):
        a = np.asarray(psi.A(i).array)
        a = a.reshape(-1, a.shape[-1])
        assert np.allclose(a.conj().T @ a, np.eye(a.shape[1]), atol=1e-12)
