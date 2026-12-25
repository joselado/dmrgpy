"""Open quantum systems and imaginary time, 2026-12-25: the sparse
Lindbladian of mode="ED" against single spins and against the dense one, and
the gap from product starts against ED, and the imaginary-time evolution of
a state in another sector than the ground state with fine steps."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, lindblad, spinchain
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


@pytest.mark.parametrize("model", ["drive", "symmetric", "weak"])
def test_sparse_lindbladian_is_the_dense_one(monkeypatch, model):
    """Four spins, with a drive at the ends, or with jumps that conserve the
    total spin, whose steady state is not unique, or with decays of 1e-3 in a
    field, where all the modes are slow"""
    symmetric = model == "symmetric"
    n = 4
    sc = _spins(n)

    def bond(i):
        return (sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                + sc.Sz[i]*sc.Sz[i+1])
    sc.set_hamiltonian(bond(0) + bond(1) + 0.7*bond(2))
    if symmetric:
        jumps = [0.5*bond(i) for i in range(n-1)]
    elif model == "weak":
        sc.set_hamiltonian(sc.hamiltonian + sum((0.3 + 0.2*i)*sc.Sx[i]
                                                for i in range(n)))
        jumps = [0.03*_lower(sc, i) for i in range(n)]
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


@pytest.mark.parametrize("backend", BACKENDS)
def test_fine_steps_do_not_leave_the_sector_of_the_start(backend):
    """Two flipped spins of eight, Sz = 2, at nsteps=16: the rounding on the
    levels of the other sectors, down to 1.54 below, stays small. It ended in
    the ground state"""
    n = 8
    sc = _spins(n, backend)
    sc.set_hamiltonian(sum((1. if i in (1, 6) else -1.)*sc.Sz[i]
                           for i in range(n)))
    wf = sc.get_gs()
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
            for i in range(n-1))
    sc.set_hamiltonian(h)
    _, vals = sc.evolve_imaginary_time_and_measure([h, sum(sc.Sz)], wf, 100.,
                                                   nsteps=16)
    # the sector of two flipped spins, from bit strings
    pairs = [(i, j) for i in range(n) for j in range(i+1, n)]
    H = np.zeros((len(pairs),)*2)
    for a, p in enumerate(pairs):
        up = [-0.5 if i in p else 0.5 for i in range(n)]
        for i in range(n-1):
            H[a, a] += up[i]*up[i+1]
            if (i in p) != (i+1 in p):
                q = tuple(sorted({i, i+1}.symmetric_difference(p)))
                H[pairs.index(q), a] += 0.5
    assert vals[-1, 1].real == pytest.approx(2., abs=1e-5)
    assert vals[-1, 0].real == pytest.approx(np.linalg.eigvalsh(H)[0],
                                             abs=1e-5)


@pytest.mark.parametrize("backend", BACKENDS)
def test_gap_of_a_seeded_lindbladian_in_a_staggered_field(backend):
    """Two fermions on four sites with dephasing, from product states, against
    ED in the sector. The levels +-8i of the staggered field are far larger
    than the gap 0.038, and at the angle that a product start passed without
    the subspace expansion they filled the complex branch"""
    def lindbladian():
        fc = fermionchain.Fermionic_Chain(4, itensor_version=backend)
        fc.maxm = 100
        h = sum(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i] for i in range(3))
        fc.set_hamiltonian(h + sum(4*(-1)**i*fc.N[i] for i in range(4)))
        return fc, Lindblad_Chain(fc, [0.7*n for n in fc.N])
    fc, lc = lindbladian()
    fc.set_conserved_sector(Nf=2)
    exact = lc.get_spectrum(mode="ED")[0]
    _, lc = lindbladian()
    lam = lc.get_spectrum(start=([0, 0, 1, 1], [1, 0, 0, 1]))[0]
    assert -lam[1].real == pytest.approx(-exact[1].real, rel=1e-3)


@pytest.mark.parametrize("backend", BACKENDS)
def test_seeded_lindbladian_with_hopping_jumps(backend):
    """One fermion that hops one way around four sites, from product states,
    against ED in the sector. The first snapshot is longer than what one
    subspace expansion reaches, and no number of sub-steps repaired it: the
    call raised"""
    n = 4

    def lindbladian():
        fc = fermionchain.Fermionic_Chain(n, itensor_version=backend)
        fc.maxm = 100
        fc.set_hamiltonian(sum(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]
                               for i in range(n-1)))
        return fc, Lindblad_Chain(fc, [1.2*fc.Cdag[(i+1) % n]*fc.C[i]
                                       for i in range(n)])
    fc, lc = lindbladian()
    fc.set_conserved_sector(Nf=1)
    exact, _, obs = lc.get_spectrum(mode="ED")
    density = [obs(x, 0).real for x in fc.N]
    fc, lc = lindbladian()
    lam, _, obs = lc.get_spectrum(start=([1, 0, 0, 0], [0, 0, 0, 1]))
    assert -lam[1].real == pytest.approx(-exact[1].real, rel=1e-4)
    assert [obs(x, 0).real for x in fc.N] == pytest.approx(density, abs=1e-5)
