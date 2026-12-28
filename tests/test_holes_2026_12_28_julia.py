"""What itensor_version="julia_live" answers since 2026-12-28: a gap from the
ground state when the chain holds another state, the Hermiticity of H in a
sector, and the certificate of a time evolution. The references are dense
matrices built here, ED and exact limits.

Every test carries the julia_live id, so -k "not julia_live" skips them.
The systems are small, since the cost is the compilation of Julia."""
import numpy as np
import pytest

from dmrgpy import fermionchain, gap, spinchain, timedependent
from _helpers import julia_live_param

JL = pytest.mark.parametrize("backend", [julia_live_param()])


def heisenberg(backend, n):
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=backend)
    c.set_hamiltonian(sum((1. + 0.1*i)*(
        c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1] + c.Sz[i]*c.Sz[i+1])
        for i in range(n-1)))
    c.maxm, c.nsweeps = 20, 10
    return c


@JL
def test_gap_of_a_charge_after_another_state_was_set(backend):
    """E0(N+1)-E0(N) starts from the ground state of H, whatever state the
    chain holds"""
    c = fermionchain.Fermionic_Chain(4, itensor_version=backend)
    t = sum(np.exp(0.4j*i)*c.Cdag[i]*c.C[i+1] for i in range(3))
    N = sum(c.N)
    c.set_hamiltonian(t + t.get_dagger() + 0.3*c.N[0] - 0.4*N
                      + 0.7*sum(c.N[i]*c.N[i+1] for i in range(3)))
    c.maxm, c.nsweeps = 20, 12
    H, Q = (np.array(c.get_ED_obj().MO2matrix(o).todense())
            for o in (c.hamiltonian, N))
    q = np.real(np.diag(Q)).round().astype(int)
    e = [np.linalg.eigvalsh(H[np.ix_(q == k, q == k)])[0] for k in range(5)]
    n = int(np.argmin(e))
    other = [w for w in c.get_excited_states(n=4)[1]
             if abs(c.vev(N, wf=w).real - n) > 0.5][0]
    c.set_gs(other)
    assert gap.sector_gap(c, N) == pytest.approx(e[n+1] - e[n], abs=1e-6)
    # the chain, and its copy, keep the state
    for x in (c, c.copy()):
        assert abs(x.vev(N).real - n) > 0.5


@JL
def test_levels_when_the_chain_holds_the_highest_state(backend):
    """The levels and the average over the ground doublet of three spins do
    not depend on the state the chain holds"""
    c = heisenberg(backend, 3)
    kw = dict(name=(c.Sz[0], c.Sz[1]), es=np.linspace(0., 3., 7), delta=0.3)
    e = np.linalg.eigvalsh(np.array(
        c.get_ED_obj().MO2matrix(c.hamiltonian).todense()))
    ref = c.get_dynamical_correlator(mode="ED", submode="ED", **kw)[1]
    c.set_gs(c.get_excited_states(n=8)[1][-1])
    assert c.get_excited(n=3) == pytest.approx(e[:3], abs=1e-6)
    y = c.get_dynamical_correlator(submode="TASK", manifold=True, **kw)[1]
    assert np.max(np.abs(y - ref)) < 1e-3*np.max(np.abs(ref))
    c.set_hamiltonian(0.7*c.Id) # a spectrum of width zero
    assert c.get_excited(n=3) == pytest.approx([0.7]*3, abs=1e-10)


@JL
def test_a_loss_on_one_site_in_a_sector(backend):
    """One particle on 100 sites with a loss on one of them. Few product
    states of the sector see it"""
    c = fermionchain.Fermionic_Chain(100, itensor_version=backend)
    t = sum(np.exp(0.2j*i)*c.Cdag[i]*c.C[i+1] for i in range(99))
    h = t + t.get_dagger()
    c.set_conserved_sector(Nf=1)
    for i in (0, 10, 45, 90):
        assert not c.is_hermitian(h + 1e-2j*c.N[i])
    # zero in the sector, which the terms alone do not show
    assert c.is_hermitian(h + 1j*(sum(c.N) - 1))


def quench(c, **kwargs):
    """(max |DMRG - ED|, certificate) of an evolution"""
    y, info = timedependent.evolve_and_measure(c, info=True, **kwargs)[1:]
    ref = timedependent.evolve_and_measure(c, mode="ED", **kwargs)[1]
    assert np.shape(y) == np.shape(ref)
    return np.max(np.abs(y - ref)), info


@JL
def test_certificate_of_an_evolution(backend):
    """The estimates bound the error of an observable at an ample and at a
    small bond dimension, under h and under h(t)"""
    c = heisenberg(backend, 6)
    H = c.hamiltonian
    h = H + 0.8*c.Sx[0] + 0.3*c.Sy[1]*c.Sz[2]
    kw = dict(operator=[c.Sz[0], c.Sx[0]*c.Sx[1], c.Sz[5]], nt=16, dt=0.1)
    err, info = quench(c, h=h, **kw)
    assert info["converged"] and err < info["step_error"] + 1e-6 < 0.1
    err, info = quench(c, h=lambda t: H + np.sin(3*t)*c.Sx[0], **kw)
    assert info["converged"] and err < info["step_error"] < 0.1
    c.maxm = 2
    with pytest.warns(RuntimeWarning, match="maxm"):
        err, info = quench(c, h=h, **kw)
    assert not info["converged"]
    assert 1e-3 < err < info["step_error"] + info["truncation_error"]


@JL
def test_evolution_of_a_state_that_an_operator_annihilates(backend):
    c = heisenberg(backend, 4)
    c.set_hamiltonian(c.hamiltonian - 5*sum(c.Sz)) # all spins up
    up = c.Sx[1] + 1j*c.Sy[1]
    for y in (timedependent.evolution_ABA(c, A=up, B=c.Sz[0], nt=4, dt=0.1),
              timedependent.evolve_and_measure(c, operator=c.Sz[0], nt=4,
                                               dt=0.1, wf=0.*c.get_gs())):
        assert np.max(np.abs(y[1])) < 1e-10
    y = timedependent.evolution_DC(c, name=(up, up.get_dagger()), nt=4,
                                   dt=0.1)[1]
    ref = timedependent.evolution_DC(c, name=(up, up.get_dagger()), nt=4,
                                     dt=0.1, mode="ED")[1]
    assert np.max(np.abs(y - ref)) < 1e-6 and abs(ref[0]) > 0.5
    y = timedependent.evolution_DC(c, name=(up.get_dagger(), up), nt=4,
                                   dt=0.1)[1]
    assert np.max(np.abs(y)) < 1e-10


@JL
def test_tebd_beyond_first_neighbors_takes_tdvp(backend):
    c = heisenberg(backend, 4)
    c.tevol_method = "TEBD"
    h = c.hamiltonian + 0.5*c.Sz[0]*c.Sz[2] + 0.4*c.Sx[1]*c.Sx[3]
    with pytest.warns(RuntimeWarning, match="TDVP"):
        err, info = quench(c, operator=c.Sz[0], h=h + 0.8*c.Sx[0], nt=8,
                           dt=0.05)
    assert err < 1e-6


@JL
def test_thermal_dynamics_of_a_non_hermitian_chain(backend):
    """A quench and a correlator from exp(-H/T), against ED"""
    c = heisenberg(backend, 4)
    h = c.hamiltonian + 0.3j*c.Sz[1] + 0.2*c.Sx[0]*c.Sy[1] + 0.2*c.Sz[0]
    c.set_hamiltonian(h)
    kw = dict(T=0.7, nt=5, dt=0.1)
    q = dict(operator=c.Sz[0], h=h + 0.4*c.Sx[1], **kw)
    p = dict(name=(c.Sx[0], c.Sy[1]), **kw)
    for f, k in ((timedependent.evolve_and_measure, q),
                 (timedependent.evolution_DC, p)):
        y, ref = f(c, **k)[1], f(c, mode="ED", **k)[1]
        assert np.max(np.abs(y - ref)) < 1e-6 < np.max(np.abs(ref))


@JL
def test_steps_of_zero_length_and_a_solve_without_sweeps(backend):
    """No time passes at dt=0. A solve of no sweeps has no energy to give"""
    c = heisenberg(backend, 4)
    c.set_hamiltonian(c.hamiltonian + 0.2*c.Sz[0])
    y = timedependent.evolve_and_measure(c, operator=c.Sz[0], nt=3, dt=0.,
                                         h=c.hamiltonian + c.Sx[1])[1]
    assert abs(c.vev(c.Sz[0], mode="ED")) > 0.05
    assert y == pytest.approx([c.vev(c.Sz[0], mode="ED")]*3, abs=1e-6)
    c.restart()
    c.nsweeps = 0
    with pytest.raises(ValueError):
        c.gs_energy()


@JL
def test_a_sum_of_states_of_a_sector_that_is_zero(backend):
    """w - w has norm zero in a sector of both parities of electrons"""
    c = fermionchain.Spinful_Fermionic_Chain(3, itensor_version=backend)
    t = sum(c.Cdagup[i]*c.Cup[i+1] + c.Cdagdn[i]*c.Cdn[i+1] for i in range(2))
    c.set_hamiltonian(t + t.get_dagger())
    c.maxm, c.nsweeps = 20, 4
    c.set_conserved_sector(Pf=1, Ps=1)
    w = c.get_gs()
    for z in (w - w, (2.*w - w) - w):
        assert abs(z.dot(z)) < 1e-20
