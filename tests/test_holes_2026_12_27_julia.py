"""What itensor_version="julia_live" answers since 2026-12-27: the readers of
an infinite chain on the state of the Julia VUMPS, the sectors of a charge
conserved modulo n, the biorthogonal evolution, the traceless branch of the
Krylov spectrum of a Lindbladian, and the routes that run on a copy of the
chain on "python". The references are ED, dense matrices built here, free
fermions and exact limits.

Every test carries the julia_live id, so -k "not julia_live" skips them.
The systems are small, since the cost is the compilation of Julia."""
import warnings

import numpy as np
import pytest
import scipy.linalg as la

from dmrgpy import bosonchain, correlator, fermionchain, infinitechain
from dmrgpy import parafermionchain, spinchain, timedependent
from _helpers import julia_live_param

JL = pytest.mark.parametrize("backend", [julia_live_param()])


# -- operators that vanish ----------------------------------------------------

def hopping_chain(n, backend, phase=0.):
    """Fermions with a hopping exp(i phase i)/2, the XX chain at phase 0"""
    c = fermionchain.Fermionic_Chain(n, itensor_version=backend)
    h = sum(0.5*np.exp(1j*phase*i)*c.Cdag[i]*c.C[i+1] for i in range(n-1))
    c.set_hamiltonian(h + h.get_dagger())
    return c


@JL
def test_operators_that_vanish(backend):
    """One whose terms cancel is zero and does not change a sum, and H-E is
    zero on the ground state, in a sector"""
    c = hopping_chain(4, backend, phase=0.3)
    c.set_conserved_sector(Nf=2)
    zero = c.N[1] - c.N[1]
    assert abs(c.vev(zero)) < 1e-12
    assert c.vev(c.N[1] + zero) == pytest.approx(c.vev(c.N[1]), abs=1e-12)
    assert c.is_hermitian(c.hamiltonian)
    e = c.gs_energy()
    assert abs(c.vev(c.hamiltonian - e, npow=2)) < 1e-10


# -- infinite chains ---------------------------------------------------------

T1, T2, M = np.exp(0.4j), 0.4, 0.3


def dimers(backend):
    """Free fermions on a cell of two sites with a complex hopping"""
    c = infinitechain.Infinite_Many_Body_Chain([0, 0], itensor_version=backend)
    g = c.get_operator
    h = T1*g("Cdag", 0)*g("C", 1) + T2*g("Cdag", 1)*g("C", 0, group=1)
    h = h + h.get_dagger() + M*(g("N", 0) - g("N", 1))
    c.set_hamiltonian(h)
    c.maxm, c.maxiter, c.etol = 12, 400, 1e-10
    return c


def dimer_bands(nk=2000):
    """The levels and the one-body matrix <Cdag_a C_b> of the cell"""
    k = 2*np.pi*(np.arange(nk) + 0.5)/nk
    hk = np.zeros((nk, 2, 2), complex)
    hk[:, 0, 0], hk[:, 1, 1] = M, -M
    hk[:, 0, 1] = T1 + T2*np.exp(-1j*k)
    hk[:, 1, 0] = np.conj(hk[:, 0, 1])
    e, v = np.linalg.eigh(hk)
    return e, np.einsum("ka,kb->ab", v[:, :, 0].conj(), v[:, :, 0])/nk


@JL
def test_readers_of_an_infinite_chain_of_free_fermions(backend):
    c = dimers(backend)
    e, rho = dimer_bands()
    assert c.gs_energy() == pytest.approx(np.mean(e[:, 0])/2, abs=1e-6)
    assert np.array([c.vev("N", p) for p in (0, 1)]) == pytest.approx(
        np.diag(rho).real, abs=1e-5)
    assert c.correlator("Cdag", 0, "C", 1) == pytest.approx(rho[0, 1],
                                                            abs=1e-5)
    assert c.excitation_gap() == pytest.approx(np.min(e[:, 1]), abs=1e-3)


@JL
def test_solves_outside_the_julia_vumps(backend):
    """iDMRG, a cell of three sites and a coupling to the second cell run
    on "python", with a warning"""
    def chain(n):
        return infinitechain.Infinite_Spin_Chain(["1/2"]*n,
                                                 itensor_version=backend)
    c = chain(1)  # critical transverse-field Ising chain away from g = 1
    c.set_hamiltonian(-4*c.SxC[0]*c.SxR[0] - 3.*c.SzC[0])
    c.maxm, c.gs_method = 16, "idmrg"
    k = np.pi*(np.arange(1000) + 0.5)/1000
    with pytest.warns(RuntimeWarning, match="python"):
        e = c.gs_energy()
    assert e == pytest.approx(
        -np.mean(np.sqrt(1 + 1.5**2 - 3.*np.cos(k))), abs=1e-6)
    c = chain(3)  # independent singlets on two sites and a free spin
    c.set_hamiltonian(sum(c.get_operator(a, 0)*c.get_operator(a, 1)
                          for a in ("Sx", "Sy", "Sz")) - 0.4*c.SzC[2])
    c.maxm = 4
    with pytest.warns(RuntimeWarning, match="python"):
        e = c.gs_energy()
    assert e == pytest.approx((-0.75 - 0.2)/3, abs=1e-7)
    c = chain(1)
    c.set_hamiltonian(-1*c.SzC[0]*c.get_operator("Sz", 0, group=2)
                      - 0.2*c.SzC[0])
    c.maxm = 4
    with pytest.warns(RuntimeWarning, match="python"):
        e = c.gs_energy()
    assert e == pytest.approx(-0.25 - 0.1, abs=1e-7)


# -- sectors of a charge modulo n --------------------------------------------

def _set(chain, backend, maxm=40):
    if backend == "ED": chain.mode = "ED"
    else: chain.setup_julia()
    chain.maxm, chain.nsweeps, chain.cutoff = maxm, 12, 1e-12
    return chain


def paired(backend, n=6):
    """A chain with complex hopping and pairing and an interaction"""
    fc = _set(fermionchain.Fermionic_Chain(n), backend)
    h = sum(np.exp(0.5j*i)*fc.Cdag[i]*fc.C[i+1]
            + 0.6*np.exp(1.1j*i)*fc.C[i]*fc.C[i+1] for i in range(n-1))
    h = h + h.get_dagger()
    h = h + sum(0.8*fc.N[i]*fc.N[i+1] for i in range(n-1))
    fc.set_hamiltonian(h + sum((0.3*i - 0.7)*fc.N[i] for i in range(n)))
    return fc


def clock(backend, n=4):
    """A chiral chain of Z3 parafermions"""
    pc = _set(parafermionchain.Parafermionic_Chain(n, Z=3), backend)
    h = sum(-(1 + 0.1*i)*np.exp(0.3j)*pc.Sig[i].get_dagger()*pc.Sig[i+1]
            for i in range(n-1))
    h = h - 0.8*np.exp(0.2j)*sum(pc.Tau[i] for i in range(n))
    pc.set_hamiltonian(h + h.get_dagger())
    return pc


def rabi(backend, n=3):
    """Coupled bosonic modes with pair creation, which keeps the parity"""
    bc = _set(bosonchain.Bosonic_Chain(n, maxnb=[4]*n), backend)
    h = sum(np.exp(0.7j)*bc.Adag[i]*bc.A[i+1] + 0.3j*bc.A[i]*bc.A[i+1]
            for i in range(n-1))
    h = h + h.get_dagger()
    bc.set_hamiltonian(h + sum((1. + 0.2*i)*bc.N[i] + 0.4*bc.N[i]*bc.N[i]
                               for i in range(n)))
    return bc


@JL
@pytest.mark.parametrize("model,charge,values", [
    (paired, "Pf", (0, 1)), (clock, "T", (0, 1, 2)), (rabi, "Pb", (0, 1))])
def test_levels_of_a_modular_sector(model, charge, values, backend):
    jl, ed = model(backend), model("ED")
    low = set()
    for v in values:
        jl.set_conserved_sector(**{charge: v})
        ed.set_conserved_sector(**{charge: v})
        e = np.sort(jl.get_excited(n=2))
        assert e == pytest.approx(np.sort(ed.get_excited(n=2)), abs=1e-5)
        low.add(round(e[0], 4))
    assert len(low) == len(values)  # the sectors have different levels


@JL
def test_both_parities_of_electrons(backend):
    """No gate of two neighboring modes changes the number of electrons and
    keeps both parities, so the solve compares the numbers of electrons"""
    r = np.random.RandomState(1)
    t = r.normal(size=(2, 2))
    out = []
    for b in (backend, "ED"):
        fc = _set(fermionchain.Spinful_Fermionic_Chain(3), b)
        h = sum(t[0, i]*fc.Cdagup[i]*fc.Cup[i+1]
                + t[1, i]*fc.Cdagdn[i]*fc.Cdn[i+1] for i in range(2))
        h = h + h.get_dagger() + sum(
            2.*(fc.Nup[i]-.5)*(fc.Ndn[i]-.5) + (.6*i-.9)*fc.Ntot[i]
            + .1*(i+1)*fc.Sz[i] for i in range(3))
        fc.set_hamiltonian(h)
        e = []
        for q in (dict(Pf=1, Ps=0), dict(Pf=1, Ps=1)):
            fc.set_conserved_sector(**q)
            e.append(fc.gs_energy())
            e.extend(np.sort(fc.get_excited(n=3)))
        out.append(e)
    assert out[0] == pytest.approx(out[1], abs=1e-5)


# -- non-Hermitian evolution -------------------------------------------------

def lossy(backend, n=5):
    sc = _set(spinchain.Spin_Chain(["S=1/2"]*n), backend)
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + 0.7*sc.Sz[i]*sc.Sz[i+1]
            + 0.4*(sc.Sx[i]*sc.Sy[i+1] - sc.Sy[i]*sc.Sx[i+1])
            for i in range(n-1)) + 0.3*sc.Sz[0]*sc.Sz[2]
    sc.set_hamiltonian(h + sum(0.2*(i+1)*sc.Sx[i] for i in range(n)))
    return sc, h + 0.4j*sc.Sz[0] - 0.3j*sc.Sz[2]


@JL
def test_biorthogonal_evolution(backend):
    out = []
    for b in (backend, "ED"):
        sc, h = lossy(b)
        wf = sc.get_gs()
        sc.set_hamiltonian(h)
        out.append(np.array(sc.evolve_and_measure_biorthogonal(
            sc.Sz[1], wf, nt=8, dt=0.1)[1]))
    assert np.max(np.abs(out[1] - out[1][0])) > 1e-2
    assert np.max(np.abs(out[0] - out[1])) < 1e-4


@JL
def test_correlator_in_time_of_a_non_hermitian_chain(backend):
    out = []
    for b in (backend, "ED"):
        sc, h = lossy(b, n=4)
        sc.set_hamiltonian(h + sum(0.2*(i+1)*sc.Sx[i] for i in range(4)))
        out.append(timedependent.evolution_DC(
            sc, name=(sc.Sz[0], sc.Sz[1]), nt=8, dt=0.1,
            mode="ED" if b == "ED" else "DMRG")[1])
    assert np.max(np.abs(out[1])) > 1e-2
    assert np.max(np.abs(out[0] - out[1])) < 1e-4


# -- averages of a non-Hermitian chain ---------------------------------------

@JL
def test_averages_of_a_non_hermitian_electron_chain(backend):
    """At a temperature, after an imaginary time, the entropy of two sites
    and the energy to add an electron"""
    out = []
    for b in (backend, "ED"):
        c = _set(fermionchain.Spinful_Fermionic_Chain_Native(3), b)
        h = sum(c.Cdagup[i]*c.Cup[i+1] + (0.8+0.3j)*c.Cdagdn[i]*c.Cdn[i+1]
                for i in range(2))
        h = h + h.get_dagger() + 0.2*sum(c.Cdagup[i]*c.Cup[i+1]
                                         for i in range(2))
        h = h + 2.*sum(c.Nup[i]*c.Ndn[i] for i in range(3))
        c.set_hamiltonian(h - (1.+0.2j)*c.Nup[0] - 0.5*c.Ndn[2])
        c.set_conserved_sector(Nf=2, Sz=0)
        wf = c.get_gs()
        psi = c.evolve_imaginary_time(c.Nup[1]*wf + 0.5*wf, 0.7)
        out.append([c.vev(c.Nup[0], T=0.8), c.vev(c.Nup[0], wf=psi),
                    c.get_pair_entropy(wf, 0, 2), c.get_charge_gap()])
    assert np.max(np.abs(np.subtract(*out))) < 1e-5


@JL
def test_thermal_average_of_a_strongly_non_hermitian_chain(backend):
    """The left and the right state have an overlap of 4e-3, so the average
    asks for a truncation below the usual cutoffs"""
    out = []
    for b in (backend, "ED"):
        c = _set(fermionchain.Fermionic_Chain(4), b)
        c.set_hamiltonian(sum(
            8*np.exp(0.3j)*c.Cdag[i]*c.C[i+1] + 0.4*c.Cdag[i+1]*c.C[i]
            + 0.6*c.N[i]*c.N[i+1] for i in range(3)) + 0.3j*c.N[1])
        out.append(c.vev(c.N[1] + c.Cdag[1]*c.C[0], T=0.5))
    assert out[0] == pytest.approx(out[1], abs=1e-3)


# -- the Krylov spectrum of a Lindbladian ------------------------------------

@JL
def test_slowest_decay_of_a_lindbladian(backend):
    """The traceless branch finds the slowest decaying mode, and the first
    one the steady state"""
    from dmrgpy.krylovspectrum import krylov_spectrum_dmrg
    from dmrgpy.lindblad import vectorized_lindbladian
    sx, sy, sz = (np.array([[0, 1], [1, 0]])/2, np.array([[0, -1j], [1j, 0]])/2,
                  np.diag([0.5, -0.5]))
    n = 2
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    H = sc.Sx[0]*sc.Sx[1] + sc.Sy[0]*sc.Sy[1] + 0.5*sc.Sz[0]*sc.Sz[1] \
        + 0.3*sc.Sx[0]
    jumps = [0.7*(sc.Sx[0] + 1j*sc.Sy[0]), 0.6*(sc.Sx[1] - 1j*sc.Sy[1])]
    one = np.eye(2)
    x = [np.kron(sx, one), np.kron(one, sx)]
    y = [np.kron(sy, one), np.kron(one, sy)]
    z = [np.kron(sz, one), np.kron(one, sz)]
    h = x[0]@x[1] + y[0]@y[1] + 0.5*z[0]@z[1] + 0.3*x[0]
    J = [0.7*(x[0] + 1j*y[0]), 0.6*(x[1] - 1j*y[1])]
    I = np.eye(4)
    L = -1j*(np.kron(h, I) - np.kron(I, h.T))
    for j in J:
        jj = j.conj().T@j
        L = L + np.kron(j, j.conj()) - 0.5*(np.kron(jj, I) + np.kron(I, jj.T))
    exact = la.eigvals(L)
    dc = spinchain.Spin_Chain(["S=1/2"]*(2*n))
    dc.setup_julia()
    dc.maxm = 16
    ks = krylov_spectrum_dmrg(dc, vectorized_lindbladian(H, jumps), nk=16,
                              dt=0.5, traceless=True)
    lam = ks.eigenvalues[np.argsort(-ks.eigenvalues.real)]
    exact = exact[np.argsort(-exact.real)]
    assert abs(lam[0]) < 1e-5
    assert np.min(np.abs(exact - lam[1])) < 1e-4
    assert lam[1].real == pytest.approx(exact[1].real, abs=1e-4)


# -- the routes on a copy of the chain on "python" ---------------------------

@JL
def test_filter_of_a_non_hermitian_ground_state(backend):
    """The energy and the state come back to the chain"""
    out = []
    for b in (backend, "ED"):
        sc, h = lossy(b)
        sc.set_hamiltonian(h + 0.3*sc.Sx[0])
        if b != "ED": sc.nh_gs_method = "filter"
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out.append([sc.gs_energy(), sc.vev(sc.Sz[0]), sc.vev(sc.Sx[2])])
    assert np.array(out[0]) == pytest.approx(np.array(out[1]), abs=1e-5)


@JL
def test_filter_solves_again_after_a_state_was_set(backend):
    """gs_energy(reconverge=True) returned <x|H|x> of the state x set before"""
    c = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version=backend)
    h = sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1] + 0.7*c.Sz[i]*c.Sz[i+1]
            for i in range(3))
    h = h + sum(0.2*(i + 1)*c.Sx[i] for i in range(4))
    h = h + 0.4j*c.Sz[0] - 0.3j*c.Sz[2]
    c.set_hamiltonian(sum(c.Sz))
    x = c.get_gs()
    c.set_hamiltonian(h)
    c.nh_gs_method = "filter"
    c.set_gs(x)
    e = np.linalg.eigvals(np.asarray(c.get_ED_obj().MO2matrix(h).todense()))
    exact = e[np.argmin(e.real)]
    assert abs(c.gs_energy() - exact) > 0.1
    assert c.gs_energy(reconverge=True) == pytest.approx(exact, abs=1e-5)


@JL
def test_filtered_kpm_is_that_of_python(backend):
    out = []
    for b in (backend, "python"):
        sc, _ = lossy(backend, n=6)
        sc.kpm_energy_truncate, sc.kpm_scale = True, 0.3
        if b == "python": sc.setup_python()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out.append(sc.get_dynamical_correlator(
                name=(sc.Sz[2], sc.Sz[2]), es=np.linspace(0., 2., 41),
                delta=0.15)[1])
    assert np.max(np.abs(out[1])) > 1e-2
    assert np.max(np.abs(out[0] - out[1])) < 1e-3*np.max(np.abs(out[1]))


# -- the start of a solve in a sector ----------------------------------------

@JL
def test_a_long_chain_in_a_sector_converges_in_a_few_sweeps(backend):
    """The start of the solve has its charge spread along the chain. From a
    domain wall 80 sites needed more than 15 sweeps."""
    n, nf = 80, 40
    c = hopping_chain(n, backend)
    c.maxm, c.nsweeps = 40, 8
    c.set_conserved_sector(Nf=nf)
    exact = np.sum(np.cos(np.pi*np.arange(n-nf+1, n+1)/(n+1)))
    assert c.gs_energy() == pytest.approx(exact, abs=2e-3)
    assert c.vev(sum(c.N)) == pytest.approx(nf, abs=1e-8)


@JL
def test_weak_hopping_between_random_levels(backend):
    """The sweeps stayed in a local minimum 0.047 above the ground state. The
    lowest product state of the sector is below it, and starts a new solve"""
    n, nf = 24, 9
    v = np.random.default_rng(5).normal(size=(3, n))
    for levels in v:
        c = fermionchain.Fermionic_Chain(n, itensor_version=backend)
        h = 0.05*sum(c.Cdag[i]*c.C[i+1] for i in range(n-1))
        c.set_hamiltonian(h + h.get_dagger()
                          + sum(levels[i]*c.N[i] for i in range(n)))
        c.maxm, c.nsweeps, c.cutoff = 40, 8, 1e-9
        c.set_conserved_sector(Nf=nf)
        H = np.diag(levels) + 0.05*(np.eye(n, k=1) + np.eye(n, k=-1))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            e = c.gs_energy()
        assert e == pytest.approx(np.sum(np.linalg.eigvalsh(H)[:nf]),
                                  abs=1e-5)


# -- bond expansion in a sector ----------------------------------------------

@JL
def test_bond_expansion_in_a_sector(backend):
    """One-site DMRG and one-site TDVP with bond expansion at a fixed charge,
    against ED"""
    n = 6
    def chain(b):
        c = hopping_chain(n, b, phase=0.4)
        h = c.hamiltonian + sum(0.7*c.N[i]*c.N[i+1] for i in range(n-1))
        c.set_hamiltonian(h + sum(0.2*i*c.N[i] for i in range(n)))
        c.maxm = 30
        c.set_conserved_sector(Nf=2)
        return c
    c, ed = chain(backend), chain("python")
    ed.mode = "ED"
    c.dmrg_method, c.tevol_method = "CBE", "TDVP_CBE"
    assert c.gs_energy() == pytest.approx(ed.gs_energy(), abs=1e-8)
    h1 = ed.hamiltonian + 1.5*ed.N[1]
    kw = dict(operator=ed.N[1], h=h1, nt=12, dt=0.05)
    assert timedependent.evolve_and_measure(c, **kw)[1] == pytest.approx(
        timedependent.evolve_and_measure(ed, **kw)[1], abs=1e-4)


# -- one sweep for many correlators ------------------------------------------

@JL
@pytest.mark.parametrize("sector", [{}, dict(Nf=3, Sz=1)])
def test_matrices_of_an_electron_chain_from_the_arrays_of_the_state(backend,
                                                                    sector):
    """The one-body matrix, S_i.S_j and the four-point tensor, with a
    complex hopping, against ED"""
    def read(b):
        c = fermionchain.Spinful_Fermionic_Chain_Native(3, itensor_version=b)
        h = sum(np.exp(0.5j*(i+1))*c.Cdagup[i]*c.Cup[i+1]
                + 0.8*c.Cdagdn[i]*c.Cdn[i+1] for i in range(2))
        h = h + h.get_dagger() + sum(
            2.*c.Nup[i]*c.Ndn[i] + (0.13*i-1.)*c.Nup[i]
            + (0.05*i-0.7)*c.Ndn[i] for i in range(3))
        c.set_hamiltonian(h)
        if b == "python": c.mode = "ED"
        c.set_conserved_sector(**sector)
        return (c.get_correlation_matrix(),
                correlator.get_correlator(
                    c, pairs=[(0, 1), (2, 0), (1, 1)], name="SS"),
                c.get_gs().get_four_correlation_tensor())
    for x, y in zip(read(backend), read("python")):
        assert np.max(np.abs(np.array(x) - np.array(y))) < 1e-6
