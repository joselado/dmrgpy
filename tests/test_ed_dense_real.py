"""Dense ED in real arithmetic for a real Hamiltonian
(edchain.real_dense_eigh, and algebra.real_arpack in the dense branch of
lowest_eigenvalues), and the thermal Lehmann sum with its kernel in
closed form (dynamics.thermal_closed_kernel). Each is held against the
route it replaced."""
import numpy as np
import pytest

from dmrgpy import spinchain, fermionchain
from dmrgpy.algebra import algebra
from dmrgpy.edtk import edchain, dynamics


def _heisenberg(n, j=1.0, field=0.3, sy=0.0):
    sc = spinchain.Spin_Chain(["S=1/2"] * n, mode="ED")
    h = j * sum(sc.SS(i, i + 1) for i in range(n - 1)) + field * sc.Sz[0]
    if sy: h = h + sy * sc.Sy[1]
    sc.set_hamiltonian(h)
    return sc


def _both(f, *switches):
    out = []
    for value in (False, True):
        old = [getattr(m, k) for m, k in switches]
        for m, k in switches: setattr(m, k, value)
        try: out.append(f())
        finally:
            for (m, k), o in zip(switches, old): setattr(m, k, o)
    return out


@pytest.mark.parametrize("j,T", [(1.0, 0.0), (-1.0, 0.0), (1.0, 0.7)])
def test_dense_correlator_matches_the_complex_route(j, T):
    """j=-1 is the ferromagnet, whose ground level is 7-fold: the real
    eigh picks another basis inside it, and the sum over the level does
    not see it"""
    def run():
        sc = _heisenberg(6, j=j, field=0.0 if j < 0 else 0.3)
        return sc.get_dynamical_correlator(mode="ED", submode="ED",
                name=(sc.Sx[0], sc.Sx[2]), delta=0.1, T=T,
                es=np.linspace(-1, 4, 200))[1]
    old, new = _both(run, (edchain, "real_dense_eigh"),
                     (dynamics, "thermal_closed_kernel"))
    assert np.max(np.abs(new - old)) < 1e-12 * np.max(np.abs(old))


def test_diagonalized_hamiltonian_is_complex_and_exact():
    sc = _heisenberg(6)
    ed = sc.get_ED_obj()
    emu, vs = ed.get_diagonalized_hamiltonian()
    assert vs.dtype == np.complex128
    h = ed.get_hamiltonian().toarray()
    assert np.max(np.abs(h @ vs - vs * emu)) < 1e-12
    assert np.max(np.abs(vs.conj().T @ vs - np.eye(len(emu)))) < 1e-12


def test_complex_hamiltonian_keeps_the_complex_route():
    sc = _heisenberg(6, sy=0.2)
    ed = sc.get_ED_obj()
    assert algebra._real_matrix(ed.get_hamiltonian()) is None
    old, new = _both(lambda: sc.get_dynamical_correlator(mode="ED",
            submode="ED", name=(sc.Sz[0], sc.Sz[0]), delta=0.1)[1],
            (edchain, "real_dense_eigh"))
    assert np.array_equal(old, new)


def test_dense_excited_levels_match_the_complex_route():
    fc = fermionchain.Fermionic_Chain(8, mode="ED")
    h = 0
    for i in range(7): h = h + fc.Cdag[i] * fc.C[i + 1] + 0.5 * fc.N[i] * fc.N[i + 1]
    fc.set_hamiltonian(h + h.get_dagger())
    old, new = _both(lambda: fc.get_excited(mode="ED", n=6),
                     (algebra, "real_arpack"))
    assert np.max(np.abs(np.array(new) - np.array(old))) < 1e-12


def test_closed_kernel_matches_the_pair_of_divisions():
    rng = np.random.default_rng(2)
    n = 40
    ex = np.sort(rng.uniform(0, 5, n)); ex -= ex[0]
    A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    B = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    w = np.exp(-ex); w /= w.sum()
    es = np.linspace(-1, 6, 300)
    old = dynamics.dynamical_sum_thermal(ex, ex, es, 0.05, A, B, w)
    new = dynamics.dynamical_sum_thermal_closed(ex, ex, es, 0.05, A, B, w)
    assert np.max(np.abs(new - old)) < 1e-13 * np.max(np.abs(old))
