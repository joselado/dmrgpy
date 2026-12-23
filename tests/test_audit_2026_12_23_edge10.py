"""States and operators given by the caller: an ED state of another
conserved sector in the real- and imaginary-time evolutions, random states
orthogonal to any list of states, couplings given as a matrix, and numbers
as operators (c times the identity)."""
import itertools

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain, timedependent
from dmrgpy.edtk import timedependent as tded

BACKENDS = ["ED", "python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="ITensor v3 extension not compiled"))]


def _xxz(backend, n=6):
    sc = spinchain.Spin_Chain([2]*n, itensor_version="python"
                              if backend == "ED" else backend)
    if backend == "ED": sc.mode = "ED"
    sc.maxm, sc.nsweeps = 30, 10
    sc.set_hamiltonian(_h(sc))
    return sc


def _h(sc, field=0.3):
    n = len(sc.Sz)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
        h = h + 0.7*sc.Sz[i]*sc.Sz[i+1]
    for i in range(n): h = h + field*(1 + 0.1*i)*sc.Sz[i]
    return h


# -- an ED state of another sector ----------------------------------------

def _evolutions(sc, wf):
    """name -> Sz_tot along each evolution of wf, which conserves it"""
    Sz = sum(sc.Sz)
    return {
        "measure": lambda: timedependent.evolve_and_measure(
            sc, mode="ED", operator=Sz, wf=wf, nt=4, dt=0.1)[1],
        "ABA": lambda: timedependent.evolution_ABA(
            sc, mode="ED", B=Sz, wf=wf, nt=4, dt=0.1)[1],
        "imaginary": lambda: sc.evolve_imaginary_time_and_measure(
            Sz, wf, 0.5, mode="ED")[1],
        # <wf|Sz Sz|wf> = 1 at t = 0
        "DC": lambda: tded.evolution_DC(
            sc.get_ED_obj(), h=sc.hamiltonian, name=(Sz, Sz), nt=4, dt=0.1,
            wf0=wf)[1][:1],
    }


@pytest.mark.parametrize("name", ["measure", "ABA", "imaginary", "DC"])
def test_an_evolution_keeps_the_charge_of_the_state_or_refuses_it(name):
    """The sectors 2Sz = 2 and 2Sz = -2 have the same dimension. A state of
    the first has Sz_tot = 1 at every time, also after the Hamiltonian is
    set again, and it has no meaning in the basis of the second."""
    sc = _xxz("ED")
    sc.set_conserved_sector(Sz=2)
    wf = sc.get_gs(mode="ED")
    sc.set_hamiltonian(_h(sc, field=0.1))
    assert np.allclose(_evolutions(sc, wf)[name](), 1., rtol=0, atol=1e-8)
    sc.set_conserved_sector(Sz=-2)
    with pytest.raises(ValueError):
        _evolutions(sc, wf)[name]()


def test_an_operator_of_another_sector_is_refused():
    """vev and applyinverse with the matrix of an operator in 2Sz = 2 and a
    state in 2Sz = -2, and the other way round"""
    sc = _xxz("ED")
    sc.set_conserved_sector(Sz=2)
    wf = sc.get_gs(mode="ED")
    A = sc.toMPO(sc.hamiltonian + 10., mode="ED")
    x = wf.applyinverse(A)
    e = sc.gs_energy(mode="ED")
    assert abs(wf.dot(x)) == pytest.approx(1./(e + 10.), abs=1e-8)
    assert sc.vev(A) == pytest.approx(e + 10., abs=1e-8)
    sc.set_conserved_sector(Sz=-2)
    with pytest.raises(ValueError):
        sc.vev(A)
    B = sc.toMPO(sc.hamiltonian + 10., mode="ED")
    with pytest.raises(ValueError):
        wf.applyinverse(B)
    # a sum, a product and a function of the operator take its matrix too
    now = sc.get_gs(mode="ED")
    for call in (lambda: A + B, lambda: A*B,
                 lambda: sc.exponential(A, now),
                 lambda: timedependent.evolve_and_measure(sc, mode="ED",
                                                operator=A, nt=2, dt=0.1)):
        with pytest.raises(ValueError): call()


# -- random states orthogonal to a list ------------------------------------

def _overlap(a, b):
    return abs(a.dot(b))/np.sqrt(abs(a.dot(a)*b.dot(b)))


@pytest.mark.parametrize("backend", BACKENDS)
def test_random_state_is_orthogonal_to_states_of_any_norm(backend):
    """Sz_0|gs> has norm 1/2, and it is not orthogonal to the second and
    the third state of the list"""
    sc = _xxz(backend)
    gs = sc.get_gs()
    a = sc.Sz[0]*gs
    wfs = [a, a + 0.3*gs, 5.*(sc.Sz[1]*gs)]
    for _ in range(3):
        for given in ([gs], [a], wfs):
            x = sc.random_state(orthogonal=given)
            assert abs(x.dot(x)) == pytest.approx(1., abs=1e-6)
            assert max(_overlap(w, x) for w in given) < 1e-4


@pytest.mark.parametrize("backend", ["ED", "python"])
def test_random_state_with_a_linearly_dependent_list(backend):
    sc = _xxz(backend)
    gs = sc.get_gs()
    a = sc.Sz[0]*gs
    wfs = [gs, a, gs - 2.*a, 3.*gs]
    x = sc.random_state(orthogonal=wfs)
    assert max(_overlap(w, x) for w in wfs) < 1e-4


def test_no_random_state_is_orthogonal_to_the_whole_space():
    """All eigenstates but one leave a single direction, and all of them
    leave none"""
    sc = _xxz("ED", n=4)
    es, wfs = sc.get_excited_states(n=16, mode="ED")
    x = sc.random_state(orthogonal=wfs[:-1])
    assert _overlap(x, wfs[-1]) == pytest.approx(1., abs=1e-8)
    with pytest.raises(RuntimeError):
        sc.random_state(orthogonal=wfs)


# -- couplings given as a matrix -------------------------------------------

def test_ising_couplings_as_a_matrix():
    """H = sum_ij J_ij Sz_i Sz_j is diagonal, and its lowest level is the
    minimum over the Ising configurations"""
    n = 6
    J = np.triu(np.random.default_rng(3).normal(size=(n, n)), 1)
    exact = min(np.dot(s, J@np.array(s))
                for s in itertools.product((-0.5, 0.5), repeat=n))
    sc = spinchain.Spin_Chain([2]*n)
    sc.set_hamiltonian(sc.generate_bilinear(J, sc.Sz, sc.Sz))
    assert sc.gs_energy(mode="ED") == pytest.approx(exact, abs=1e-8)


def test_complex_hoppings_as_a_matrix():
    """Free fermions: the ground-state energy is the sum of the negative
    eigenvalues of the hopping matrix"""
    n = 5
    rng = np.random.default_rng(4)
    t = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
    t = t + t.conj().T
    e = np.linalg.eigvalsh(t)
    fc = fermionchain.Fermionic_Chain(n)
    fc.set_hamiltonian(fc.generate_bilinear(t, fc.Cdag, fc.C))
    assert fc.gs_energy(mode="ED") == pytest.approx(e[e < 0].sum(), abs=1e-8)
    with pytest.raises(ValueError): # it needs one row per operator
        fc.generate_bilinear(t[:-1], fc.Cdag, fc.C)


# -- a number as an operator -----------------------------------------------

@pytest.mark.parametrize("backend", ["ED", "python"])
@pytest.mark.parametrize("c", [sum([]), 0.5, np.float64(-1.5), 0.2 + 0.3j])
def test_a_number_is_that_number_times_the_identity(backend, c):
    sc = _xxz(backend, n=4)
    gs = sc.get_gs()
    a = sc.Sz[0]*gs
    n2 = a.dot(a).real
    assert sc.vev(c) == pytest.approx(c, abs=1e-8)
    assert sc.aMb(a, c, a) == pytest.approx(c*n2, abs=1e-8)
    assert a.dot(sc.applyoperator(c, a)) == pytest.approx(c*n2, abs=1e-8)
    assert a.dot(sc.exponential(c, a)) == pytest.approx(np.exp(c)*n2,
                                                        abs=1e-8)
    assert sc.is_zero_operator(c) == (c == 0)


def test_a_number_in_a_conserved_sector():
    sc = _xxz("ED")
    sc.set_conserved_sector(Sz=2)
    assert sc.vev(0) == pytest.approx(0., abs=1e-12)
    assert sc.vev(0.5) == pytest.approx(0.5, abs=1e-10)


def test_a_constant_hamiltonian_on_ed():
    sc = _xxz("ED", n=4)
    for c in (0.7, sum([])):
        sc.set_hamiltonian(c)
        assert sc.gs_energy(mode="ED") == pytest.approx(c, abs=1e-10)


def test_a_sum_of_ed_states_starts_from_zero():
    sc = _xxz("ED", n=4)
    gs = sc.get_gs()
    a = sc.Sz[0]*gs
    assert np.allclose(sum([gs, a]).v, gs.v + a.v, atol=1e-14)


# -- a zero state in a conserved sector ------------------------------------

@pytest.mark.parametrize("version", [
    pytest.param(3, marks=pytest.mark.skipif(not cppext.available(3),
                                             reason="v3 not compiled")),
    "python"])
def test_a_zero_state_in_a_sector(version):
    """S-S+ on an up spin gives a zero state, and on the polarized state the
    residual of the inverse of an operator is exactly zero after one step.
    On v3 a sum with such a state stopped the process"""
    n = 6
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    sc.set_hamiltonian(sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                           + sc.Sz[i]*sc.Sz[i+1] for i in range(n-1)))
    sc.set_conserved_sector(Sz=n) # 2 Sz: every spin up
    wf = sc.get_gs()
    z = (sc.Sx[2]*sc.Sx[2] + sc.Sy[2]*sc.Sy[2] + sc.Sz[2] - 1.)*wf
    assert abs(z.dot(z)) < 1e-12
    assert (wf + 2.*z).dot(wf) == pytest.approx(1., abs=1e-10)
    y = sc.applyinverse(sc.Sz[0] + 1.5, wf, delta=1e-10)
    assert wf.dot(y) == pytest.approx(0.5, abs=1e-8)
