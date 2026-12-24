"""Combinations of settings and methods that raised, or gave a wrong
number, though the physics allows them (2026-12-24). Every reference is ED
or a dense matrix."""
import pickle
import warnings

import numpy as np
import pytest
import scipy.linalg

from dmrgpy import (bosonchain, cppext, fermionchain, mixedchain,
                    parafermionchain, spinchain)
from dmrgpy import manybodydos, timedependent

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the ITensor v3 extension"))]


def _spins(version, n=6, reach=1, field=0., **sector):
    """XXZ chain with couplings 1/r^2 up to the distance reach"""
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    sc.maxm, sc.nsweeps = 30, 12
    h = field*sum(sc.Sz) + 0.4*sc.Sz[0]
    for i in range(n):
        for j in range(i+1, min(n, i+1+reach)):
            h = h + (sc.Sx[i]*sc.Sx[j] + sc.Sy[i]*sc.Sy[j]
                     + 0.8*sc.Sz[i]*sc.Sz[j])/(j-i)**2
    sc.set_hamiltonian(h)
    if sector: sc.set_conserved_sector(**sector)
    return sc, h, sc.Sz[0], sc.Sz[1]


def _hubbard(version, n=3, **sector):
    fc = fermionchain.Spinful_Fermionic_Chain_Native(n, itensor_version=version)
    fc.maxm, fc.nsweeps = 30, 12
    h = sum(2.*fc.Nup[i]*fc.Ndn[i] + 0.15*i*fc.Ntot[i] for i in range(n))
    for i in range(n-1):
        for c, cd in ((fc.Cup, fc.Cdagup), (fc.Cdn, fc.Cdagdn)):
            h = h + cd[i]*c[i+1] + cd[i+1]*c[i]
    fc.set_hamiltonian(h)
    if sector: fc.set_conserved_sector(**sector)
    return fc, h, fc.Ntot[0], fc.Sz[1]


def _bosons(version, n=4, **sector):
    bc = bosonchain.Bosonic_Chain(n, maxnb=[3]*n, itensor_version=version)
    bc.maxm, bc.nsweeps = 30, 12
    h = sum(bc.N[i]*bc.N[i] - (1.5 + 0.1*i)*bc.N[i] for i in range(n))
    h = h + sum(bc.Adag[i]*bc.A[i+1] + bc.Adag[i+1]*bc.A[i]
                for i in range(n-1))
    bc.set_hamiltonian(h)
    if sector: bc.set_conserved_sector(**sector)
    return bc, h, bc.N[0], bc.N[1]


SECTORS = {"spins": (_spins, dict(reach=5, field=3., Sz=2)),
           "hubbard": (_hubbard, dict(Nf=3, Sz=1)),
           "bosons": (_bosons, dict(Nb=3))}


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("name", sorted(SECTORS))
def test_imaginary_time_in_a_sector(name, version):
    """The energy and two densities along e^{-tau H}, against ED in the
    sector. The spins feel a field that puts the ground state of the chain
    in another sector, 9 units below, so any weight there would take over."""
    make, kw = SECTORS[name]
    mc, h, A, B = make(version, **kw)
    out = []
    for mode in ("ED", "DMRG"):
        wf = (A + 0.6*B + 0.3)*mc.get_gs(mode=mode)
        taus, vals = mc.evolve_imaginary_time_and_measure(
            [h, A, B], wf, 40., mode=mode, nsteps=8)
        out.append(vals.real)
    assert np.abs(out[0]-out[1]).max() < 3e-4
    assert np.abs(out[0]-out[1])[-1].max() < 1e-7


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("name", sorted(SECTORS))
def test_trace_in_a_sector(name, version):
    """Tr H^2 over the states of the sector, from the ED matrix"""
    make, kw = SECTORS[name]
    mc, h, A, B = make(version, **kw)
    M = mc.get_ED_obj().MO2matrix(h).toarray()
    assert mc.trace(h*h) == pytest.approx(np.trace(M@M), rel=1e-7)
    hm = mc.toMPO(h)
    # the product of two MPOs is truncated at the cutoff
    assert (hm*hm).trace() == pytest.approx(np.trace(M@M), rel=1e-6)
    assert mc.trace(1) == pytest.approx(len(M), rel=1e-9)


@pytest.mark.parametrize("version", BACKENDS)
def test_nh_levels_in_a_sector(version):
    """The level of smallest real part of the sector, for hoppings of
    different strength to the left and to the right"""
    n = 5
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    fc.maxm, fc.nsweeps = 32, 12
    h = sum(1.3*fc.Cdag[i]*fc.C[i+1] + 0.8*fc.Cdag[i+1]*fc.C[i]
            + 0.6*fc.N[i]*fc.N[i+1] for i in range(n-1))
    h = h + sum((0.2*i - 2.)*fc.N[i] for i in range(n))
    fc.set_hamiltonian(h)
    fc.set_conserved_sector(Nf=2)
    e = np.linalg.eigvals(fc.get_ED_obj().MO2matrix(h).toarray())
    levels, residuals = fc.get_nh_levels()
    assert levels[0] == pytest.approx(e[np.argmin(e.real)], abs=1e-5)


def _set_as_mpo(mc, h):
    """H = h + 0.2 Sz_tot^2, the square a product of two MPOs"""
    total = sum(mc.Sz[1:], mc.Sz[0])
    t = mc.toMPO(total)
    mc.set_hamiltonian(mc.toMPO(h) + 0.2*(t*t))
    return h + 0.2*total*total


@pytest.mark.parametrize("version", BACKENDS)
def test_hamiltonian_as_an_mpo(version):
    """The routes that read the terms of H, for an H made of MPOs"""
    sc, h, A, B = _spins(version, n=5)
    h = _set_as_mpo(sc, h)
    ref, _, _, _ = _spins("python", n=5)
    ref.set_hamiltonian(h)
    e, U = np.linalg.eigh(ref.get_ED_obj().MO2matrix(h).toarray())
    assert sc.get_nh_levels()[0][0].real == pytest.approx(e[0], abs=1e-5)
    assert sc.nhdmrg()[0].real == pytest.approx(e[0], abs=1e-6)
    P = A + 0.6*B + 0.3
    out = []
    for c, mode, H in ((ref, "ED", h), (sc, "DMRG", sc.hamiltonian)):
        v = P*c.get_gs(mode=mode)
        kw = {} if mode == "ED" else dict(nsteps=16)
        states = [c.evolve_imaginary_time(v, 1., mode=mode, **kw),
                  c.exponential(0.3j*H, v), c.exponential(-0.3*H, v),
                  c.applyinverse(H - (e[0] - 0.7 + 0.3j), v)]
        out.append([w.dot(X*w)/w.dot(w) for w in states for X in (A, B, h)])
    assert np.abs(np.array(out[0]) - np.array(out[1])).max() < 1e-4
    M = sc.hamiltonian
    assert sc.is_zero_operator(M - h) and not sc.is_zero_operator(M - h + A)
    es = np.linspace(-0.5, 3., 9)
    y = [c.get_dynamical_correlator(mode=mode, name=(A, A), es=es, delta=0.3,
                                    submode=sub)[1]
         for c, mode, sub in ((ref, "ED", "ED"), (sc, "DMRG", "SECTOR"))]
    assert np.abs(y[0] - y[1]).max() < 1e-4*np.abs(y[0]).max()
    xs = np.linspace(e[0], e[0] + 3., 7)
    rho = [sc.get_distribution(X=X, wf=v, xs=xs, delta=0.5)[1] for X in (h, M)]
    assert np.abs(rho[0] - rho[1]).max() < 1e-4*np.abs(rho[0]).max()


@pytest.mark.parametrize("version", BACKENDS)
def test_thermal_average_of_a_hamiltonian_as_an_mpo(version):
    """METTS samples the same states for H as an MPO and for its terms"""
    out = []
    for mpo in (False, True):
        sc, h, A, B = _spins(version, n=4)
        if mpo: sc.set_hamiltonian(sc.toMPO(h))
        out.append([x[0] for x in sc.metts_vev([A, h], 0.8, nsamples=4,
                                               nwarmup=1, seed=1)])
    assert np.abs(np.array(out[0]) - np.array(out[1])).max() < 1e-8


def _spinful(version, n=3, **sector):
    fc = fermionchain.Spinful_Fermionic_Chain(n, itensor_version=version)
    fc.maxm, fc.nsweeps = 30, 12
    h = sum(2.*fc.Nup[i]*fc.Ndn[i] + 0.15*i*fc.Ntot[i] + 0.3*fc.Sz[i]
            for i in range(n))
    for i in range(n-1):
        for c, cd in ((fc.Cup, fc.Cdagup), (fc.Cdn, fc.Cdagdn)):
            h = h + cd[i]*c[i+1] + cd[i+1]*c[i]
    fc.set_hamiltonian(h - 0.9*sum(fc.Ntot))
    return fc, h, fc.Ntot[0], fc.Sz[1]


def _parafermions(version):
    pc = parafermionchain.Parafermionic_Chain(3, itensor_version=version)
    h = sum(pc.Sig[i]*pc.Sigd[i+1] for i in range(2)) + 0.7*sum(pc.Tau)
    h = h + 0.2*pc.Sig[0]
    pc.set_hamiltonian(-1*(h + h.get_dagger()))
    return pc, h, None, None


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("make", [_hubbard, _bosons, _parafermions],
                         ids=lambda f: f.__name__[1:])
def test_entropy_of_two_sites_is_that_of_the_rest(make, version):
    """In a pure state of three sites S_02 = S_1 and S_01 is the entropy of
    the cut, for electrons with the Jordan-Wigner string of site 1"""
    mc = make(version, n=3)[0] if make is _bosons else make(version)[0]
    for wf in (mc.get_gs(mode="DMRG"), mc.get_gs(mode="ED")):
        S = [mc.get_site_entropy(wf, i) for i in range(3)]
        assert S[1] > 1e-2
        for (i, j), k in (((0, 2), 1), ((2, 0), 1), ((0, 1), 2)):
            assert mc.get_pair_entropy(wf, i, j) == pytest.approx(S[k], abs=1e-6)
        assert mc.get_mutual_information(wf, 0, 2) == pytest.approx(
            S[0] + S[2] - S[1], abs=1e-6)
    wf = mc.get_gs(mode="DMRG")
    assert wf.get_bond_entropy(0, 1) == pytest.approx(S[0], abs=1e-6)


@pytest.mark.parametrize("version", BACKENDS)
def test_entropy_of_two_modes_of_a_spinful_chain(version):
    """The interleaved Hubbard chain against the same model on a chain of
    spinless modes in ED"""
    fc, _, _, _ = _spinful(version)
    n = 6
    ref = fermionchain.Fermionic_Chain(n, itensor_version="python")
    C, Cd, N = ref.C, ref.Cdag, ref.N
    h = sum(2.*N[2*i]*N[2*i+1] + (0.15*i - 0.9)*(N[2*i] + N[2*i+1])
            + 0.15*(N[2*i] - N[2*i+1]) for i in range(3))
    h = h + sum(Cd[i]*C[i+2] + Cd[i+2]*C[i] for i in range(4))
    ref.set_hamiltonian(h)
    w0 = ref.get_gs(mode="ED")
    # the second state mixes the fermion parities
    w1 = (0.8 + 0.5*Cd[2] + 0.3*C[4])*w0
    wfs = [fc.get_gs(mode=m) for m in ("DMRG", "ED")]
    P = 0.8 + 0.5*fc.Cdagup[1] + 0.3*fc.Cup[2]
    for wf, w in [(x, w0) for x in wfs] + [(P*x, w1) for x in wfs]:
        for i, j in ((0, 2), (0, 5), (4, 1)):
            assert fc.get_mutual_information(wf, i, j) == pytest.approx(
                ref.get_mutual_information(w, i, j), abs=1e-6)


@pytest.mark.parametrize("version", BACKENDS)
def test_entropy_across_a_spin_between_two_electrons(version):
    """A Kondo spin between two electron sites, five sites of the chain in
    all: DMRG against the vector of ED"""
    mc = mixedchain.Mixed_Spin_Fermion_Chain(["F", "S=1/2", "F"],
                                             itensor_version=version)
    mc.maxm, mc.nsweeps = 30, 12
    h = 0.2*mc.Sz[1] + 0.1*mc.Sz[0]
    for c, cd in ((mc.Cup, mc.Cdagup), (mc.Cdn, mc.Cdagdn)):
        h = h + cd[0]*c[2] + cd[2]*c[0]
    for i in (0, 2):
        h = h + 0.8*(mc.Sx[i]*mc.Sx[1] + mc.Sy[i]*mc.Sy[1] + mc.Sz[i]*mc.Sz[1])
        h = h + mc.Nup[i]*mc.Ndn[i] - (0.6 + 0.1*i)*mc.Ntot[i]
    mc.set_hamiltonian(h)
    wfs = [mc.get_gs(mode=m) for m in ("DMRG", "ED")]
    for i, j in ((0, 3), (1, 2), (4, 0)):
        a, b = [mc.get_mutual_information(w, i, j) for w in wfs]
        assert a == pytest.approx(b, abs=1e-6)


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("name", sorted(SECTORS))
def test_elementwise_products_in_a_sector(name, version):
    """The participation entropies of the ground state of the sector, and
    the product of two of its states"""
    make, kw = SECTORS[name]
    mc, h, A, B = make(version, **kw)
    wfs = [mc.get_gs(mode=m) for m in ("ED", "DMRG")]
    for q in (2, 3):
        S = [mc.get_participation_entropy(w, q=q) for w in wfs]
        assert S[0] == pytest.approx(S[1], abs=1e-6)
    P = A + 0.6*B + 0.3
    for method in ("rsi", "direct"):
        x = [mc.hadamard_product(w, P*w, conj=(True, False), method=method)
             for w in wfs]
        vals = [[w.dot(w).real, w.dot(A*w).real] for w in x]
        assert np.abs(np.array(vals[0]) - np.array(vals[1])).max() < 1e-6


def _check_dos(mc, h, **kw):
    """The Chebyshev moments of get_dos against the eigenvalues of ED"""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        es, rho, info = mc.get_dos(delta=0.8, info=True, **kw)
    e = np.linalg.eigvalsh(mc.get_ED_obj().MO2matrix(h).toarray())
    centre, scale = manybodydos._axis(*info["band"], 0.8)
    x = np.arccos((e - centre)/scale)
    mus = [np.mean(np.cos(k*x)) for k in range(len(info["moments"]))]
    assert np.abs(np.array(mus) - info["moments"]).max() < 1e-4
    assert np.trapezoid(rho, es) == pytest.approx(1., abs=1e-2)


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("name", sorted(SECTORS))
def test_density_of_states_in_a_sector(name, version):
    make, kw = SECTORS[name]
    if name == "spins": kw = dict(kw, n=5, Sz=1)
    if name == "bosons": kw = dict(n=3, Nb=2)
    mc, h, _, _ = make(version, **kw)
    mc.kpmmaxm = 64
    _check_dos(mc, h)


@pytest.mark.parametrize("version", BACKENDS)
def test_density_of_states_of_fermions_by_purification(version):
    """The Jordan-Wigner strings act on the physical sites of the doubled
    chain, with a hopping that crosses one"""
    n = 4
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    fc.maxm = fc.kpmmaxm = 64
    h = 0.8*fc.N[0]*fc.N[1] - 0.3*fc.N[2]
    for i, j, t in ((0, 1, 1.), (1, 2, 0.8), (2, 3, 1.1), (0, 2, 0.5)):
        h = h + t*(fc.Cdag[i]*fc.C[j] + fc.Cdag[j]*fc.C[i])
    fc.set_hamiltonian(h)
    _check_dos(fc, h, method="purification")


@pytest.mark.parametrize("version", BACKENDS)
def test_correlation_matrix_of_a_hubbard_sector(version):
    """In a sector of Nf and Sz the up and the down electrons do not mix.
    The reference is the sector of Nf with a field, whose ground state is the
    one of this Sz, and the operators themselves are not in the sector"""
    fc, h, _, _ = _hubbard(version, Nf=3, Sz=1)
    ref = _hubbard("python")[0]
    ref.set_hamiltonian(h - 0.5*sum(fc.Sz))
    ref.set_conserved_sector(Nf=3)
    wfs = [fc.get_gs(mode=m) for m in ("DMRG", "ED")]
    for basis in ("electron", "Nambu"):
        C = ref.get_correlation_matrix(basis=basis, wf=ref.get_gs(mode="ED"),
                                       dmmode="explicit") \
            if basis == "electron" else None
        out = [fc.get_correlation_matrix(basis=basis, wf=w) for w in wfs]
        assert np.abs(out[0] - out[1]).max() < 1e-6
        if C is not None: assert np.abs(out[0] - C).max() < 1e-6
        assert np.trace(out[0]).real == pytest.approx(
            3. if basis == "electron" else 6., abs=1e-6)


@pytest.mark.parametrize("version", BACKENDS)
def test_non_hermitian_hamiltonian_as_an_mpo(version):
    """The ground state, two levels, a generalized level and the evolution
    of a non-Hermitian chain whose H is made of MPOs, against dense matrices"""
    n = 4
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    fc.maxm, fc.nsweeps = 32, 12
    h = sum(1.3*fc.Cdag[i]*fc.C[i+1] + 0.7*fc.Cdag[i+1]*fc.C[i]
            + 0.6*fc.N[i]*fc.N[i+1] for i in range(n-1))
    h = h + sum((0.21*i - 0.9)*fc.N[i] for i in range(n)) + 0.1j*fc.N[0]
    N, G = sum(fc.N), 1. + 0.3*fc.N[1]
    T = fc.toMPO(N)
    fc.set_hamiltonian(fc.toMPO(h) + 0.05*(T*T))
    dense = lambda op: fc.get_ED_obj().MO2matrix(op).toarray()
    M = dense(h + 0.05*N*N)
    e = np.linalg.eigvals(M)
    e = e[np.argsort(e.real)]
    g = scipy.linalg.eigvals(M, dense(G))
    assert fc.gs_energy() == pytest.approx(e[0], abs=1e-6)
    assert np.abs(np.array(fc.get_excited(n=2)) - e[:2]).max() < 1e-5
    y = [fc.evolve_and_measure_biorthogonal(
        fc.N[0], (fc.N[0] + 0.5)*fc.get_gs(mode=m), nt=5, dt=0.1, mode=m)[1]
        for m in ("ED", "DMRG")]
    assert np.abs(y[0] - y[1]).max() < 1e-5
    assert fc.gs_energy_generalized(G) == pytest.approx(
        g[np.argmin(g.real)], abs=1e-6)


@pytest.mark.parametrize("version", BACKENDS)
def test_krylov_and_sector_spectra_of_a_hamiltonian_as_an_mpo(version):
    """The lowest level by CLIK, the density of states, and S+S- in a sector,
    which is solved in the band of another one"""
    sc, h, A, B = _spins(version, n=4)
    h = _set_as_mpo(sc, h)
    e = np.linalg.eigvalsh(sc.get_ED_obj().MO2matrix(h).toarray())
    assert -sc.get_krylov_spectrum(nk=16)[0][0].real == pytest.approx(
        e[0], abs=1e-5)
    _check_dos(sc, h)
    sc.set_conserved_sector(Sz=0)
    ref = _spins("python", n=4)[0]
    ref.set_hamiltonian(h)
    ref.set_conserved_sector(Sz=0)
    es = np.linspace(-0.5, 3., 9)
    y = [c.get_dynamical_correlator(
        name=(c.Sx[1] + 1j*c.Sy[1], c.Sx[1] - 1j*c.Sy[1]), es=es, delta=0.3,
        mode="DMRG", submode="KPM")[1] for c in (sc, ref)]
    assert np.abs(y[0] - y[1]).max() < 1e-6*np.abs(y[1]).max()


@pytest.mark.parametrize("version", BACKENDS)
def test_quench_correlator_refuses_a_non_hermitian_chain(version):
    """The sessions evolve their own Hermitian ground state, so the answer
    was a number of another state"""
    sc, h, A, B = _spins(version, n=4)
    sc.set_hamiltonian(h + 0.2j*(sc.Sz[0] - sc.Sz[1]))
    with pytest.raises(NotImplementedError):
        timedependent.evolution_DC(sc, name=(A, B), nt=3, dt=0.1)
    sc.set_hamiltonian(h)
    y = [timedependent.evolution_DC(sc, name=(A, B), nt=5, dt=0.1, mode=m)[1]
         for m in ("ED", "DMRG")]
    assert np.abs(y[0] - y[1]).max() < 1e-5


@pytest.mark.parametrize("case", ["terms", "mpo", "sector"])
@pytest.mark.parametrize("version", BACKENDS)
def test_pickle_of_a_solved_chain_and_its_states(version, case):
    """A solved chain, an operator and a state of it, which a process of a
    parallel scan returns, keep their expectation values"""
    sc, h, A, B = _spins(version, n=5)
    if case == "mpo":
        h = _set_as_mpo(sc, h)
    if case == "sector":
        sc.set_conserved_sector(Sz=1)
    e = sc.gs_energy()
    wf = (A + 0.4*B)*sc.get_gs()
    O = sc.toMPO(A*B)
    ref = [wf.dot(wf), wf.dot(h*wf), wf.dot(O*wf)]
    sc.stored = wf  # a state that the chain itself holds
    for data in ((sc, wf, O), (wf, sc, O), (O, wf, sc)):
        out = pickle.loads(pickle.dumps(data))
        c = [x for x in out if isinstance(x, type(sc))][0]
        w = [x for x in out if isinstance(x, type(wf))][0]
        P = [x for x in out if isinstance(x, type(O))][0]
        assert w.MBO is c and c.stored is w
        new = [w.dot(w), w.dot(h*w), w.dot(P*w)]
        assert np.abs(np.array(new) - np.array(ref)).max() < 1e-9
        assert c.gs_energy() == pytest.approx(e, abs=1e-8)
        assert abs(sc.overlap(wf, w) - ref[0]) < 1e-9


def test_entropy_of_an_ed_state_of_another_sector():
    """One particle against one hole: two sectors of the same dimension. The
    entropies of the stored state do not follow the sector of the chain"""
    fc, h, _, _ = _hubbard("python")
    fc.set_conserved_sector(Nf=1)
    wf = fc.get_gs(mode="ED")
    S = [fc.get_site_entropy(wf, i) for i in range(3)]
    assert abs(S[0] - S[2]) > 1e-2
    for sector in (dict(Nf=5), dict()):
        fc.set_conserved_sector(**sector)
        assert np.abs(np.array(S) - [fc.get_site_entropy(wf, i)
                                     for i in range(3)]).max() < 1e-12


def test_correlation_matrix_of_an_ed_state_of_mixed_charge():
    """A state of the full space, or of a sector that does not fix Sz, keeps
    the elements between operators of different charge"""
    n = 4
    fc = fermionchain.Fermionic_Chain(n, itensor_version="python")
    fc.set_hamiltonian(sum(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]
                           for i in range(n-1)) + 0.3*fc.N[0])
    wf = (0.8 + 0.6*fc.Cdag[0]*fc.Cdag[1])*fc.get_gs(mode="ED")
    ops = list(fc.C) + list(fc.Cdag)
    ref = np.array([[wf.dot(a.get_dagger()*(b*wf)) for b in ops] for a in ops])
    ref = ref/wf.dot(wf)
    assert np.abs(ref[:n, n:]).max() > 1e-2
    fc.set_conserved_sector(Nf=2)
    M = fc.get_correlation_matrix(basis="Nambu", wf=wf)
    assert np.abs(M - ref).max() < 1e-10


@pytest.mark.parametrize("version", BACKENDS)
def test_vanishing_product_in_a_sector(version):
    """Two product states with no configuration in common"""
    n = 5
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    fc.set_conserved_sector(Nf=2)
    wfs = []
    for occ in ((0, 1), (2, 4)):
        fc.set_hamiltonian(sum((-1. if i in occ else 1.)*fc.N[i]
                               for i in range(n)))
        wfs.append(fc.get_gs())
    for method in ("rsi", "direct"):
        x = fc.hadamard_product(*wfs, method=method)
        assert abs(x.dot(x)) < 1e-20
        assert (x + wfs[0]).dot(wfs[0]) == pytest.approx(1., abs=1e-10)


@pytest.mark.parametrize("version", BACKENDS)
def test_pickle_of_a_chain_that_is_not_solved(version):
    sc, h, _, _ = _spins(version, n=4)
    out = pickle.loads(pickle.dumps(sc))
    assert out.gs_energy() == pytest.approx(sc.gs_energy(mode="ED"), abs=1e-8)
