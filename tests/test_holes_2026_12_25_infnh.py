"""Global quenches and thermal averages of an infinite chain, and the time
evolution of a density matrix, against exact solutions, ED and a finite chain
on a second backend."""
import numpy as np
import pytest
import scipy.linalg as sla

from dmrgpy import cppext, fermionchain, infinitechain, spinchain
from dmrgpy import timedependent
from dmrgpy.lindblad import Lindblad_Chain
from dmrgpy.infinitechain import _wrap_terms

VERSIONS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="requires mpscpp3"))]

# A model is a list of terms (coefficient, [(name, site), ...]) that is
# repeated in every cell, the site counted along the chain from the cell.
XYZ = ("Sx", "Sy", "Sz")


def _chain(kinds, terms, version="python", maxm=40, gs_method="vumps"):
    ic = infinitechain.Infinite_Many_Body_Chain(kinds, itensor_version=version)
    ic.maxm, ic.gs_method = maxm, gs_method
    ic.set_hamiltonian(_cell(ic, terms))
    return ic


def _cell(ic, terms):
    out = 0
    for c, factors in terms:
        for name, site in factors:
            c = c * ic.get_operator(name, site % ic.n_uc,
                                    group=site // ic.n_uc)
        out = out + c
    return out


def _tiled(terms, n, cells):
    """The same model on an open chain of `cells` cells of n sites."""
    return _wrap_terms([[c] + [[name, s + k * n] for name, s in factors]
                        for c, factors in terms for k in range(cells)
                        if max(s for _, s in factors) + k * n < n * cells], "h")


def _at(terms, n, cell):
    return _wrap_terms([[c] + [[name, s + cell * n] for name, s in factors]
                        for c, factors in terms], "op")


def _tfim(g):
    return [(-4.0, [("Sx", 0), ("Sx", 1)]), (-2.0 * g, [("Sz", 0)])]


def _modes(g, L=2000):
    """(energy, angle) of the free-fermion modes of the Ising chain."""
    k = np.pi * (np.arange(L) + 0.5) / L
    return (2 * np.sqrt(1 + g**2 - 2 * g * np.cos(k)),
            np.arctan2(np.sin(k), g - np.cos(k)))


@pytest.mark.parametrize("gs_method", ["vumps", "idmrg"])
@pytest.mark.parametrize("version", VERSIONS)
def test_ising_quench_is_that_of_free_fermions(version, gs_method):
    """The transverse magnetization and the return rate, whose first kink is
    a dynamical quantum phase transition, after a quench through the critical
    point."""
    ic = _chain([2], _tfim(2.5), version, 16, gs_method)
    ts, mz, info = ic.evolve_and_measure(
        2 * ic.get_operator("Sz", 0), nt=15, dt=0.1, h=_cell(ic, _tfim(0.5)),
        maxdim=40, info=True)
    _, a0 = _modes(2.5)
    e, a1 = _modes(0.5)
    d = a0 - a1
    phase = np.cos(2 * np.outer(ts, e))
    exact = np.mean(np.cos(d) * np.cos(a1) - np.sin(d) * np.sin(a1) * phase,
                    axis=1)
    rate = -np.mean(np.log(1 - np.sin(d)**2 * (1 - phase) / 2), axis=1) / 2
    assert mz == pytest.approx(exact, abs=1e-6)
    assert info["loschmidt"] == pytest.approx(rate, abs=1e-4)
    assert np.ptp(info["energy"]) < 1e-8
    assert info["converged"]


def _spins(rng, reach):
    """A field, and couplings S^a S^b of all kinds up to `reach` sites."""
    h0 = [(1.5 * rng.normal(), [(a, 0)]) for a in XYZ]
    h1 = [(0.5 * rng.normal(), [(a, 0)]) for a in XYZ]
    h1 += [(0.5 * rng.normal(), [(a, 0), (b, r)])
           for r in range(1, reach + 1) for a in XYZ for b in XYZ]
    ops = [[(1.0, [("Sy", 0)])], [(1.0, [("Sx", 0), ("Sy", 1)])],
           [(1.0, [("Sz", 0), ("Sy", 1), ("Sx", 2)])]]
    return [2], h0, h1, ops, spinchain.Spin_Chain


def _fermions(rng, reach):
    """Two sites per cell, complex hoppings and repulsion up to `reach`."""
    h0 = [(2.0, [("N", 0)]), (-2.0, [("N", 1)])]
    h1 = []
    for i in (0, 1):
        for r in range(1, reach + 1):
            t = 0.7 * complex(rng.normal(), rng.normal())
            h1 += [(t, [("Cdag", i), ("C", i + r)]),
                   (np.conj(t), [("Cdag", i + r), ("C", i)]),
                   (rng.normal(), [("N", i), ("N", i + r)])]
    ops = [[(1.0, [("N", 0)])], [(1.0, [("Cdag", 0), ("C", 1)])],
           [(1.0, [("C", 0), ("Cdag", 2)])]]
    return ([0, 0], h0, h1, ops,
            lambda sites: fermionchain.Fermionic_Chain(len(sites)))


@pytest.mark.parametrize("model,reach,T", [
    (_spins, 1, 0.0), (_spins, 2, 0.0), (_fermions, 1, 0.0),
    (_fermions, 2, 0.0), (_spins, 1, 3.0)])
def test_quench_of_a_random_model_is_that_of_a_long_chain(model, reach, T):
    """At short times the centre of an open chain does not see its ends. The
    values are complex and break time reversal, which fixes every sign."""
    kinds, h0, h1, ops, make = model(np.random.default_rng(reach), reach)
    n, cells = len(kinds), 10 // len(kinds)
    if T:                               # a coupling in the thermal state
        h0 = h0 + [(0.4, [("Sz", 0), ("Sz", 1)])]
    fc = make(kinds * cells)
    fc.set_hamiltonian(_tiled(h0, n, cells))
    start = dict(T=T) if T else dict(wf=fc.get_gs(mode="ED"))
    exact = [timedependent.evolve_and_measure(
        fc, mode="ED", operator=_at(o, n, (cells - 1) // 2), nt=4, dt=0.1,
        h=_tiled(h1, n, cells), **start)[1] for o in ops]
    ic = _chain(kinds, h0, maxm=4)      # the ground state is a product
    _, values = ic.evolve_and_measure(
        [_cell(ic, o) for o in ops], nt=4, dt=0.1, h=_cell(ic, h1), T=T,
        maxdim=40)
    assert values == pytest.approx(np.array(exact), abs=2e-4)


def test_non_hermitian_quench():
    """The normalized average under a chain with loss and gain."""
    h0 = [(1.0, [("Sz", 0)]), (0.7, [("Sx", 0)])]
    h1 = [(1.0, [(a, 0), (a, 1)]) for a in XYZ]
    h1 += [(0.3j, [("Sz", 0)]), (0.25j, [("Sx", 0), ("Sx", 1)]),
           (0.5, [("Sx", 0)])]
    fc = spinchain.Spin_Chain([2] * 10)
    fc.set_hamiltonian(_tiled(h0, 1, 10))
    ic = _chain([2], h0, maxm=4)
    for name in XYZ:
        exact = timedependent.evolve_and_measure(
            fc, mode="ED", operator=fc.get_operator(name, 5), nt=5, dt=0.1,
            h=_tiled(h1, 1, 10), wf=fc.get_gs(mode="ED"))[1]
        _, values = ic.evolve_and_measure(
            ic.get_operator(name, 0), nt=5, dt=0.1, h=_cell(ic, h1),
            maxdim=40)
        assert values == pytest.approx(exact, abs=1e-4)


@pytest.mark.skipif(not cppext.available(3), reason="requires mpscpp3")
def test_neel_quench_is_that_of_a_long_chain_on_v3():
    """An interacting quench, against TDVP of 24 sites on v3."""
    neel = [(1.0, [("Sz", 0)]), (-1.0, [("Sz", 1)])]
    xxz = [(c, [(a, i), (a, i + 1)]) for i in (0, 1)
           for a, c in zip(XYZ, (1.0, 1.0, 0.5))]
    fc = spinchain.Spin_Chain([2] * 24, itensor_version=3)
    fc.maxm, fc.cutoff = 60, 1e-10
    fc.set_hamiltonian(_tiled(neel, 2, 12))
    wf = fc.get_gs()
    long_chain = timedependent.evolve_and_measure(
        fc, operator=fc.Sz[12], nt=41, dt=0.05, h=_tiled(xxz, 2, 12), wf=wf)[1]
    ic = _chain([2, 2], neel, maxm=4)
    _, sz = ic.evolve_and_measure(ic.get_operator("Sz", 0), nt=5, dt=0.5,
                                  h=_cell(ic, xxz), maxdim=60)
    assert sz == pytest.approx(long_chain[::10], abs=1e-3)
    assert abs(sz[-1] - sz[0]) > 0.3


@pytest.mark.parametrize("version", VERSIONS)
def test_thermal_ising_chain_is_that_of_free_fermions(version):
    """Energy and magnetization of the infinite chain at three temperatures,
    in the ordered phase, at the critical point and in the paramagnet."""
    for g in (0.4, 1.0, 2.0):
        ic = _chain([2], _tfim(g), version)
        e, angle = _modes(g)
        for T in (2.0, 0.5, 0.2):
            occupied = np.tanh(e / (2 * T))
            assert ic.vev(ic.hamiltonian, T=T) == pytest.approx(
                -np.mean(e * occupied) / 2, abs=1e-5)
            assert 2 * ic.vev("Sz", 0, T=T) == pytest.approx(
                np.mean(np.cos(angle) * occupied), abs=2e-5)


@pytest.mark.parametrize("version", VERSIONS)
def test_thermal_correlators_of_free_fermions(version):
    """<c^dag_i c_j> of a dimerized chain with complex hoppings, whose
    Jordan-Wigner strings run over several cells."""
    t1, t2, V, T, L = 0.7 + 0.5j, 0.4 - 0.9j, 0.6, 0.5, 200
    ic = _chain([0, 0], [
        (t1, [("Cdag", 0), ("C", 1)]), (np.conj(t1), [("Cdag", 1), ("C", 0)]),
        (t2, [("Cdag", 1), ("C", 2)]), (np.conj(t2), [("Cdag", 2), ("C", 1)]),
        (V, [("N", 0)])], version)
    H = np.zeros((2 * L, 2 * L), dtype=complex)     # a ring
    H[range(0, 2 * L, 2), range(0, 2 * L, 2)] = V
    for i in range(2 * L):
        j, t = (i + 1) % (2 * L), (t1, t2)[i % 2]
        H[i, j], H[j, i] = t, np.conj(t)
    w, U = np.linalg.eigh(H)
    G = (U.conj() / (np.exp(w / T) + 1)) @ U.T
    for i in (0, 1):
        for r in range(6):
            assert ic.correlator("Cdag", i, "C", r, T=T) == pytest.approx(
                G[i, i + r], abs=1e-5)
    assert ic.get_density(T=T) == pytest.approx(np.diag(G)[:2].real, abs=1e-5)


@pytest.mark.skipif(not cppext.available(3), reason="requires mpscpp3")
def test_thermal_heisenberg_chain_is_that_of_a_long_chain_on_v3():
    """An interacting chain with a chiral coupling, against the purified
    state of 20 sites on v3."""
    h = [(1.0, [(a, 0), (a, 1)]) for a in XYZ] + [
        (0.4, [("Sx", 0), ("Sy", 1)]), (-0.4, [("Sy", 0), ("Sx", 1)]),
        (0.3, [("Sz", 0)])]
    fc = spinchain.Spin_Chain([2] * 20, itensor_version=3)
    fc.maxm = 60
    fc.set_hamiltonian(_tiled(h, 1, 20))
    ic = _chain([2], h, maxm=60)
    for o in ([(1.0, [("Sz", 0)])], [(1.0, [("Sx", 0), ("Sy", 1)])],
              [(1.0, [("Sz", 0), ("Sz", 1)])]):
        assert ic.vev(_cell(ic, o), T=0.8) == pytest.approx(
            fc.vev(_at(o, 1, 10), T=0.8), abs=1e-4)


def _spin_bath(version):
    """A chiral XXZ chain, pumped and dephased, from a product state."""
    c = spinchain.Spin_Chain([2] * 5, itensor_version=version)
    h = sum(c.Sx[i] * c.Sx[i+1] + c.Sy[i] * c.Sy[i+1]
            + 0.5 * c.Sz[i] * c.Sz[i+1]
            + 0.3 * (c.Sx[i] * c.Sy[i+1] - c.Sy[i] * c.Sx[i+1])
            for i in range(4))
    jumps = [0.6 * (c.Sx[0] + 1j * c.Sy[0]), 0.4 * c.Sz[2]]
    ops = [c.Sz[0], c.Sz[3], c.Sx[1] * c.Sy[2]]
    c.maxm = 32                                 # exact on ten sites
    return c, sum((-1)**i * c.Sz[i] for i in range(5)), h, jumps, ops


def _fermion_loss(version):
    """Interacting fermions with complex hopping, gain and loss."""
    c = fermionchain.Fermionic_Chain(5, itensor_version=version)
    h = sum((0.8 + 0.3j) * c.Cdag[i] * c.C[i+1]
            + (0.8 - 0.3j) * c.Cdag[i+1] * c.C[i] + 1.1 * c.N[i] * c.N[i+1]
            for i in range(4))
    jumps = [0.6 * c.C[0], 0.3 * c.C[2], 0.4 * c.Cdag[4]]
    ops = [c.N[0], c.N[3], c.Cdag[1] * c.C[3]]
    c.maxm = 32
    return c, sum(2 * (-1)**i * c.N[i] for i in range(5)), h, jumps, ops


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("model", [_spin_bath, _fermion_loss])
def test_master_equation_from_a_product_state(model, version):
    """rho(t) against the dense evolution. A bond of the chain is a coupling
    of second neighbors on the doubled chain, which two-site TDVP alone does
    not see on a product state."""
    c, h0, h, jumps, ops = model(version)
    c.set_hamiltonian(h0)
    lc = Lindblad_Chain(c, jumps, H=h)
    exact = lc.evolve_and_measure(ops, nt=4, dt=0.5, mode="ED")[1]
    _, values, info = lc.evolve_and_measure(ops, nt=4, dt=0.5, info=True)
    assert values == pytest.approx(exact, abs=1e-4)
    assert info["converged"]


@pytest.mark.parametrize("version", VERSIONS)
def test_free_fermions_with_loss_from_a_density_wave(version):
    """The correlation matrix of six sites, which obeys a closed equation."""
    n = 6
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    c.maxm = 24
    c.set_hamiltonian(sum((-1)**i * c.N[i] for i in range(n)))
    lc = Lindblad_Chain(c, [c.Cdag[0]] + [0.7 * c.C[i] for i in range(1, n)],
                        H=sum(-1 * (c.Cdag[i] * c.C[i+1] + c.Cdag[i+1] * c.C[i])
                              for i in range(n-1)))
    gain, loss = np.zeros(n), np.full(n, 0.49)
    gain[0], loss[0] = 1.0, 0.0
    W = 1j * (np.eye(n, k=1) + np.eye(n, k=-1)) - np.diag(gain + loss) / 2
    one = np.eye(n)
    M = np.zeros((n * n + 1, n * n + 1), dtype=complex)
    M[:-1, :-1] = np.kron(W.conj(), one) + np.kron(one, W)
    M[:-1, -1] = np.diag(gain).ravel()
    G0 = np.append(np.diag(np.arange(n) % 2).ravel(), 1.0)
    ops = [c.N[0], c.N[3], c.Cdag[2] * c.C[3]]
    ts, values = lc.evolve_and_measure(ops, nt=3, dt=0.5)
    exact = [(sla.expm(t * M) @ G0)[:-1].reshape(n, n) for t in ts]
    assert values == pytest.approx(
        np.array([[G[0, 0], G[3, 3], G[2, 3]] for G in exact]).T, abs=2e-3)


def test_long_evolution_ends_in_the_steady_state():
    """From infinite temperature, against the null vector of L."""
    c = spinchain.Spin_Chain([2] * 3, itensor_version="python")
    c.set_hamiltonian(sum(c.Sx[i] * c.Sx[i+1] + c.Sy[i] * c.Sy[i+1]
                          + 0.5 * c.Sz[i] * c.Sz[i+1] for i in range(2)))
    c.maxm = 8                                  # exact on six sites
    lc = Lindblad_Chain(c, [c.Sx[0] + 1j * c.Sy[0], c.Sx[2] - 1j * c.Sy[2],
                            0.8 * (c.Sx[1] - 1j * c.Sy[1])])
    _, sz = lc.evolve_and_measure(c.Sz[1], nt=13, dt=1.0, rho0=c.Id)
    assert abs(sz[0]) < 1e-10
    assert sz[-1] == pytest.approx(lc.steady_state_vev(c.Sz[1], mode="ED"),
                                   abs=1e-3)
    assert abs(sz[-1]) > 1e-2
