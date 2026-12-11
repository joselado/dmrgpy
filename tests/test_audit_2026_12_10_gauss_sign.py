"""The circuit of a Gaussian basis does not depend on the LAPACK build.

On a bipartite chain at half filling a block of the reference has an exact
0 and an exact 1 together, and the old argmin took whichever came out
closer, which is roundoff. The two picks are two different exact circuits,
so V changed between builds (1.24 on Triton for
test_gaussian_basis_anderson.py::test_measured_correlation_matrix_is_the_reference_at_U0).
The tests below set the roundoff by hand, so they do not depend on the
build they run on."""

import numpy as np
import pytest

from dmrgpy import fermionchain
from dmrgpy.gaussianmpstk import circuit


def _complex_chain(n):
    """The bipartite chain of test_gaussian_basis_anderson.py."""
    h = np.zeros((n, n), dtype=complex)
    for i in range(n-1):
        h[i, i+1] = -np.exp(0.3j*i)
        h[i+1, i] = np.conj(h[i, i+1])
    h[2, 5], h[5, 2] = 0.4j, -0.4j
    fc = fermionchain.Fermionic_Chain(n)
    H = sum(h[i, j]*fc.Cdag[i]*fc.C[j] for i in range(n) for j in range(n)
            if h[i, j] != 0)
    return fc, h, H


class _Linalg:
    """np.linalg with eigh returning the exact occupations 0 and 1 moved
    by roundoff: the 0 closer (sign=+1) or the 1 closer (sign=-1)."""

    def __init__(self, sign):
        self.sign = sign

    def __getattr__(self, name):
        return getattr(np.linalg, name)

    def eigh(self, A):
        n, u = np.linalg.eigh(A)
        n = n.copy()
        lo, hi = np.abs(n) < 1e-12, np.abs(1.0-n) < 1e-12
        if self.sign > 0:
            n[lo], n[hi] = 1e-16, 1.0-3e-16
        else:
            n[lo], n[hi] = 3e-16, 1.0-1e-16
        return n, u


class _Np:
    def __init__(self, sign):
        self.linalg = _Linalg(sign)

    def __getattr__(self, name):
        return getattr(np, name)


@pytest.mark.parametrize("n0, n1", [
    ([-1e-16, 0.3, 1.0-5e-16], [-5e-16, 0.3, 1.0-1e-16]),
    ([1e-16, 0.5, 1.0-3e-16], [3e-16, 0.5, 1.0-1e-16]),
    ([0.3, 0.7-1e-15], [0.3+1e-15, 0.7]),  # a block that reached the end
])
def test_a_tie_takes_the_empty_mode_whatever_the_roundoff(n0, n1):
    assert circuit.pick_occupation(n0)[0] == circuit.pick_occupation(n1)[0]
    assert circuit.pick_occupation(n0)[0] == 0


def test_a_clear_pick_is_the_argmin():
    assert circuit.pick_occupation([0.2, 0.5, 1.0-1e-9])[0] == 2
    p, err = circuit.pick_occupation([1e-9, 0.5, 1.0-1e-14])
    assert p == 2 and err == pytest.approx(1e-14, rel=1e-2)


def _basis(sign):
    fc, h, H = _complex_chain(8)
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(circuit, "np", _Np(sign))
        b = fc.get_gaussian_basis(h=h, nf=4, fixed=[0])
    return fc, H, b


def test_the_basis_is_the_same_for_either_roundoff():
    _, _, bp = _basis(+1)
    _, _, bm = _basis(-1)
    assert np.max(np.abs(bp.V-bm.V)) < 1e-12
    assert np.allclose(bp.occupations, bm.occupations, atol=1e-12)


def test_natural_basis_at_U0_is_the_basis_across_builds():
    """What failed on Triton: the reference resolved its ties one way and
    the measured matrix the other."""
    fc, H, b = _basis(+1)
    fc.set_gaussian_basis(b, H)
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(circuit, "np", _Np(-1))
        b2 = b.natural_basis(mode="ED")
    assert np.max(np.abs(b2.V-b.V)) < 1e-10
