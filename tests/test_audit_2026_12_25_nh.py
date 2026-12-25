"""Open quantum systems and imaginary time, 2026-12-25: the sparse
Lindbladian of mode="ED" against single spins and against the dense one, and
the imaginary-time evolution of a state in another sector than the ground
state with fine steps."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, lindblad, spinchain
from dmrgpy.algebra import algebra
from dmrgpy.lindblad import Lindblad_Chain

BACKENDS = [pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the itensor_version=3 extension")),
    "python"]


def _spins(n, backend="python"):
    return spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=backend)


def _lower(sc, i):
    return sc.Sx[i] - 1j*sc.Sy[i]


def _single_spin(bx, bz, g):
    """The levels of a spin in a field with a decay g, and its <Sz>"""
    sz = np.diag([0.5, -0.5]).astype(complex)
    sm = np.array([[0, 0], [1, 0]], dtype=complex)
    H = bx*(sm + sm.T)/2 + bz*sz
    I, n = np.eye(2), sm.T@sm
    L = -1j*(np.kron(H, I) - np.kron(I, H.T)) + g*(
        np.kron(sm, sm) - 0.5*np.kron(n, I) - 0.5*np.kron(I, n))
    lam, V = np.linalg.eig(L)
    rho = V[:, np.argmin(abs(lam))].reshape(2, 2)
    return lam, np.trace(sz@rho).real/np.trace(rho).real


def test_ed_spectrum_of_six_spins_in_a_field():
    """Six spins without a coupling: the levels of L are the sums of those of
    each spin. rho has 4096 entries, in one block"""
    n = 6
    sc = _spins(n)
    b = [(0.8 + 0.1*i, 0.3 - 0.2*i, 0.4 + 0.1*i) for i in range(n)]
    sc.set_hamiltonian(sum(x*sc.Sx[i] + z*sc.Sz[i]
                           for i, (x, z, _) in enumerate(b)))
    lc = Lindblad_Chain(sc, [np.sqrt(g)*_lower(sc, i)
                             for i, (_, _, g) in enumerate(b)])
    lam, res, obs = lc.get_spectrum(mode="ED", nk=8)
    single = [_single_spin(*x) for x in b]
    exact = np.zeros(1)
    for l, _ in single:
        exact = np.add.outer(exact, l).reshape(-1)
    slow = np.sort(-exact.real)[:len(lam)]
    assert -lam.real == pytest.approx(slow, abs=1e-8)
    assert np.max(res) < 1e-8
    for i in range(n):
        assert obs(sc.Sz[i], 0).real == pytest.approx(single[i][1], abs=1e-8)


@pytest.mark.parametrize("symmetric", [False, True])
def test_sparse_lindbladian_is_the_dense_one(monkeypatch, symmetric):
    """Four spins, with a drive at the ends, or with jumps that conserve the
    total spin, whose steady state is not unique"""
    n = 4
    sc = _spins(n)

    def bond(i):
        return (sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                + sc.Sz[i]*sc.Sz[i+1])
    sc.set_hamiltonian(bond(0) + bond(1) + 0.7*bond(2))
    if symmetric:
        jumps = [0.5*bond(i) for i in range(n-1)]
    else:
        jumps = [0.6*_lower(sc, 0), 0.5*_lower(sc, n-1).get_dagger(),
                 0.4*sc.Sz[1]]
    out = []
    for size in (algebra.maxsize, 10):
        monkeypatch.setattr(algebra, "maxsize", size)
        monkeypatch.setattr(lindblad, "ED_BLOCK", 30 if size == 10 else 500)
        sc.get_ED_obj()
        lc = Lindblad_Chain(sc, jumps)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            lam, _, obs = lc.get_spectrum(mode="ED", nk=10)
        assert any("not unique" in str(x.message) for x in w) == symmetric
        out.append((lam, obs(sc.Sz[1], 0)))
    (dense, m0), (lam, m1) = out
    assert max(np.min(abs(dense - x)) for x in lam) < 1e-8
    if not symmetric:
        assert lam.real == pytest.approx(dense[:10].real, abs=1e-8)
        assert m1 == pytest.approx(m0, abs=1e-8)
