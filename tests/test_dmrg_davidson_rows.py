"""The Davidson solve of pyitensor/dmrg.py keeps its basis in preallocated
row stores and grows its Rayleigh matrix by one column per step. A real
solve stays real, and a complex one complex."""

import numpy as np

from dmrgpy.pyitensor import backend as bk
from dmrgpy.pyitensor import dmrg as dm


def _problem(n, real, seed):
    rng = np.random.default_rng(seed)
    A = rng.standard_normal((n, n))
    if not real:
        A = A + 1j * rng.standard_normal((n, n))
    H = (A + A.conj().T) / 2 + np.diag(np.linspace(-3, 3, n))
    x0 = rng.standard_normal(n) + (0 if real else 1j * rng.standard_normal(n))
    return H, x0


def test_a_real_solve_stays_real_and_a_complex_one_complex():
    H, x0 = _problem(60, True, 7)
    diag = np.diag(H).copy()
    with bk.real_arithmetic():
        _, u = dm._davidson_ground_state(lambda v: H @ v, x0, diag, 8, 1e-12)
    assert u.dtype == np.float64
    Hc = H + 0j
    with bk.real_arithmetic():
        _, uc = dm._davidson_ground_state(lambda v: Hc @ v, x0, diag, 8, 1e-12)
    assert uc.dtype == np.complex128
    # outside real arithmetic the stores are complex, as the engine is
    _, u2 = dm._davidson_ground_state(lambda v: H @ v, x0 + 0j, diag, 8,
                                      1e-12)
    assert u2.dtype == np.complex128
