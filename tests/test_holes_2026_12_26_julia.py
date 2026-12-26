"""What itensor_version="julia_live" answers since 2026-12-26, against ED:
the thermal averages and correlators of the purified state (thermalmps.py),
the levels of a non-Hermitian Hamiltonian by imaginary time (nhlevels.py),
the many-body density of states (manybodydos.py), an H set as an MPO, the
imaginary-time evolution and the Hadamard product in a conserved sector, the
state-averaged excited states, the evolution of a list of operators and of an
electron on an empty chain, the exponential across a weak bond, and the
convergence of a ground state from a random start, with its certificate.

Every test carries the julia_live id, so -k "not julia_live" skips them.
The chains are small, since the cost is the compilation of Julia."""
import warnings

import numpy as np
import pytest

from dmrgpy import fermionchain, spinchain, timedependent
from _helpers import julia_live_param

JL = pytest.mark.parametrize("backend", [julia_live_param()])


def _on(chain, backend):
    if backend == "ED": chain.mode = "ED"
    else: chain.setup_julia()
    chain.maxm, chain.nsweeps, chain.cutoff = 40, 12, 1e-12
    return chain


def fermions(backend, n=4):
    """Interacting spinless fermions with a flux through a triangle"""
    fc = _on(fermionchain.Fermionic_Chain(n), backend)
    h = 0.4*np.exp(0.8j)*fc.Cdag[0]*fc.C[2]
    for i in range(n-1):
        h = h + np.exp(0.3j*(i+1))*fc.Cdag[i]*fc.C[i+1]
        h = h + 0.35*fc.N[i]*fc.N[i+1]
    h = h + h.get_dagger()
    for i in range(n): h = h + (0.13*i - 0.6)*fc.N[i]
    fc.set_hamiltonian(h)
    return fc


def spins(backend, n=4):
    """An XXZ chain with a Dzyaloshinskii-Moriya coupling and a field"""
    sc = _on(spinchain.Spin_Chain(["S=1/2"]*n), backend)
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
        h = h + 0.6*sc.Sz[i]*sc.Sz[i+1]
        h = h + 0.4*(sc.Sx[i]*sc.Sy[i+1] - sc.Sy[i]*sc.Sx[i+1])
    for i in range(n): h = h + (0.2 + 0.07*i)*sc.Sz[i]
    sc.set_hamiltonian(h)
    return sc


def _agree(f, backend, tol):
    a, b = np.array(f(backend)), np.array(f("ED"))
    assert np.max(np.abs(b)) > 1e-3  # the reference is not trivially zero
    assert np.max(np.abs(a - b)) < tol


@JL
@pytest.mark.parametrize("model,sector", [(spins, None),
                                          (fermions, dict(Nf=2))])
def test_thermal_average(backend, model, sector):
    def f(b):
        c = model(b)
        if sector: c.set_conserved_sector(**sector)
        O = c.Sx[0]*c.Sy[1] if model is spins else c.Cdag[0]*c.C[2]
        return [c.vev(O, T=0.6), c.vev(c.hamiltonian, T=0.6)]
    _agree(f, backend, 1e-5)


@JL
def test_thermal_correlator_of_fermions(backend):
    def f(b):
        c = fermions(b)
        return c.get_dynamical_correlator(name=(c.C[0], c.Cdag[1]), T=0.7,
                es=np.array([-1.3, 0.5, 1.4]), delta=0.3,
                submode="ED" if b == "ED" else "CVM_explicit")[1]
    _agree(f, backend, 1e-4)


@JL
@pytest.mark.parametrize("model,sector", [(spins, None),
                                          (fermions, dict(Nf=2))])
def test_non_hermitian_ground_state(backend, model, sector):
    """The levels by imaginary time and gs_energy(), against the dense
    spectrum, also in a sector; the left and right states of gs_energy()
    are a pair"""
    def chain(b):
        c = model(b)
        n = c.Sz if model is spins else c.N
        x = (c.Sx[1]*c.Sz[2] if model is spins else c.Cdag[0]*c.C[1])
        c.set_hamiltonian(c.hamiltonian + 0.3j*n[0] - 0.2j*n[2] + 0.2*x)
        if sector: c.set_conserved_sector(**sector)
        return c
    ed = chain("ED")
    M = ed.get_ED_obj().get_operator(ed.hamiltonian)
    w = np.linalg.eigvals(M.toarray() if hasattr(M, "toarray") else M)
    e0 = w[np.argmin(w.real)]
    c = chain(backend)
    assert abs(c.get_nh_levels()[0][0] - e0) < 1e-6
    assert abs(c.gs_energy() - e0) < 1e-6
    r, l, H = c.wf0, c.nh_left_wf, c.hamiltonian
    assert abs(l.dot(H*r)/l.dot(r) - e0) < 1e-6


@JL
def test_density_of_states(backend):
    def f(b):
        return spins(b).get_dos(es=np.linspace(-2., 1.5, 5), delta=0.5)[1]
    _agree(f, backend, 1e-3)


@JL
def test_hamiltonian_as_an_mpo(backend):
    """H + g S^2 with S^2 from products and sums of MPOs"""
    def f(b):
        c, g = spins(b), 0.35
        S = [sum(c.Sx), sum(c.Sy), sum(c.Sz)]
        if b == "ED": H = c.hamiltonian + g*sum(s*s for s in S)
        else:
            X, Y, Z = [c.toMPO(s) for s in S]
            H = c.toMPO(c.hamiltonian) + g*(X*X + Y*Y + Z*Z)
        c.set_hamiltonian(H)
        return [c.gs_energy(), c.vev(c.Sz[0]*c.Sz[1])]
    _agree(f, backend, 1e-6)
    c = spins(backend) # an operator that cancels term by term
    assert c.is_zero_operator(c.Sz[0] - c.Sz[0])
    assert not c.is_zero_operator(c.Sz[0] - c.Sz[1])


@JL
def test_imaginary_time_in_a_sector(backend):
    """A long evolution ends on the ground state of the sector"""
    c, ed = fermions(backend), fermions("ED")
    for x in (c, ed): x.set_conserved_sector(Nf=2)
    _, v = c.evolve_imaginary_time_and_measure([c.hamiltonian, c.N[0]],
                                               c.random_state(), 60.)
    ref = [ed.gs_energy(), ed.vev(ed.N[0])]
    assert np.max(np.abs(v[-1] - np.array(ref))) < 1e-5


@JL
def test_state_averaged_levels(backend):
    def f(b):
        kw = {} if b == "ED" else dict(method="state_averaged")
        return fermions(b).get_excited(n=4, **kw)
    _agree(f, backend, 1e-6)


@JL
def test_evolution_of_a_list_in_a_sector(backend):
    """<gs|C(t) N_i(t) C^dag|gs> for two sites, and C^dag leaves the
    sector"""
    def f(b):
        c = fermions(b)
        c.set_conserved_sector(Nf=2)
        return timedependent.evolution_ABA(c, A=c.Cdag[1],
                B=[c.N[0], c.N[3]], nt=5, dt=0.1)[1]
    _agree(f, backend, 1e-4)


@JL
def test_hadamard_product_in_a_sector(backend):
    """|psi(s)|^2 as a state: its norm squared is the inverse
    participation ratio"""
    c, ed = fermions(backend), fermions("ED")
    for x in (c, ed): x.set_conserved_sector(Nf=2)
    w = c.get_gs()
    p = c.hadamard_product(w, w, conj=(True, False))
    v = np.abs(np.asarray(ed.get_gs().v))**2
    v = v/np.sum(v)
    assert abs(p.dot(p)/w.dot(w)**2 - np.sum(v**2)) < 1e-6


@JL
def test_electron_on_an_empty_chain(backend):
    """The density of an electron added to the first orbital of an empty
    spinful chain, whose hoppings all skip a site, against the hopping
    matrix. With an expansion before the first two steps only, the electron
    stops after four hoppings and the density is wrong by all of it. The
    error that is left, 4e-3 here and 2e-2 at 8 orbitals, is that of v3."""
    n, nt, dt = 7, 40, 0.1
    fc = _on(fermionchain.Spinful_Fermionic_Chain(n), backend)
    h = sum(np.exp(0.3j)*fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagdn[i]*fc.Cdn[i+1]
            for i in range(n-1))
    h = h + h.get_dagger() + 3.*sum(fc.N)
    fc.set_hamiltonian(h)
    c = timedependent.evolution_ABA(fc, A=fc.Cdagup[0], B=fc.Nup[n-1],
                                    nt=nt, dt=dt)[1]
    t = np.diag([np.exp(0.3j)]*(n-1), 1)
    e, v = np.linalg.eigh(t + t.conj().T)
    ref = [abs(np.sum(v[n-1]*np.exp(-1j*e*k*dt)*v[0].conj()))**2
           for k in range(nt)]
    assert max(ref) > 0.3
    assert np.max(np.abs(c - np.array(ref))) < 1e-2


@JL
def test_exponential_across_a_weak_bond(backend):
    """The magnetization that crosses a weak link, which steps of second
    order cut"""
    def f(b):
        c = _on(spinchain.Spin_Chain(["S=1/2"]*4), b)
        h = sum(j*(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1] + c.Sz[i]*c.Sz[i+1])
                for i, j in enumerate((1., .005, 1.)))
        c.set_hamiltonian(sum(s*c.Sz[i] for i, s in enumerate((1, 1, -1, -1))))
        w = c.exponential(-1j*h, c.get_gs())
        return 1. + w.aMb(c.Sz[0] + c.Sz[1], w).real, w.dot(w).real
    a, b = f(backend), f("ED")
    assert b[0] > 1e-6
    assert abs(a[0] - b[0]) < 1e-3*b[0] and abs(a[1] - b[1]) < 1e-8


@JL
def test_ground_state_from_random_starts(backend):
    """Every start reaches the ground state in 12 sweeps, whatever charge
    sectors it mixes, and one sweep too few warns"""
    def f(b):
        c = _on(fermionchain.Spinful_Fermionic_Chain_Native(3), b)
        h = sum(np.exp(0.2j)*c.Cdagup[i]*c.Cup[i+1]
                + 1.1*c.Cdagdn[i]*c.Cdn[i+1] for i in range(2))
        h = h + h.get_dagger() + 2.*sum(c.Nup[i]*c.Ndn[i] for i in range(3))
        for i in range(3):
            h = h + (0.1*i - 1.)*c.Nup[i] + (0.17*i - 0.93)*c.Ndn[i]
        c.set_hamiltonian(h)
        return c
    e0 = f("ED").gs_energy()
    for _ in range(4):
        c = f(backend)
        assert abs(c.gs_energy() - e0) < 1e-8
        assert c.gs_certificate["converged"]
    c = f(backend)
    c.nsweeps = 2
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        e = c.gs_energy()
    assert abs(e - e0) < 1e-8 or any("nsweeps" in str(x.message) for x in w)
