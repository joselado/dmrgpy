"""Combinations that raised until 2026-12-24: the thermal second-order
dI/dV by correlators, the Green's function of a non-Hermitian chain, the
one-body density matrix of bosons and mixed chains, and the thermal
two-particle density matrix. The references are ED and dense matrices."""
import numpy as np
import pytest

from dmrgpy import bosonchain, cppext, fermionchain, mixedchain, spinchain

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]


@pytest.mark.parametrize("version", BACKENDS)
def test_second_order_didv_of_an_excited_sample(version):
    """dI/dV of a sample whose excited states are occupied, against the sum
    over eigenstates, with a field that splits the two steps"""
    c = spinchain.Spin_Chain(["S=1", "S=1/2", "S=1/2"], itensor_version=version)
    c.maxm = c.cvm_maxm = 40
    h = sum(c.SS(i, i+1) for i in range(2))
    c.set_hamiltonian(h + 0.5*c.Sz[0]*c.Sz[0] + 0.3*c.Sz[0] + 0.1*c.Sx[2])
    T, eV = 0.4, np.linspace(-2.5, 2.5, 7)
    kw = dict(site=0, T=T, kB=1.0, U=0.1, order=2)
    exact = c.get_kondo_spectrum(eV, **kw)[1]
    es = np.arange(-4.8, 7.3, 0.04)
    got = c.get_kondo_spectrum(eV, mode="DMRG", submode="KPM", es=es, **kw)[1]
    assert np.max(np.abs(got - exact)) < 1e-2*np.max(exact)
    assert np.ptp(exact) > 0.2*np.max(exact)


def _lossy(version, U, n=5):
    """Complex hoppings that are not reciprocal, and loss; H^T is not H"""
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    T = np.diag(np.linspace(-0.8, 0.5, n) - 0.25j*np.array(
        [0.1, 0.9, 0.4, 0.7, 0.2]))
    for i in range(n-1):
        T[i, i+1], T[i+1, i] = -1.3*np.exp(0.2j), -0.7
    T[0, 3], T[3, 0] = 0.3, 0.1j
    h = sum(T[a, b]*c.Cdag[a]*c.C[b] for a in range(n) for b in range(n)
            if T[a, b] != 0)
    c.set_hamiltonian(h + U*sum(c.N[i]*c.N[i+1] for i in range(n-1)))
    c.maxm = c.cvm_maxm = 40
    return c, T


ES, DELTA = np.array([-2.0, -0.7, 0.1, 0.9, 2.3]), 0.4


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("mode", ["DMRG", "ED"])
def test_green_function_of_free_fermions_with_loss(version, mode):
    """[(w + i delta - T)^-1]_ij"""
    c, T = _lossy(version, 0.0)
    exact = [np.linalg.inv((w + 1j*DELTA)*np.eye(len(T)) - T)[1, 3]
             for w in ES]
    got = c.get_gr(es=ES, delta=DELTA, i=1, j=3, mode=mode)[1]
    assert np.max(np.abs(got - exact)) < 1e-5


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("j", [1, 3])
def test_green_function_with_loss_and_interactions(version, j):
    """Against the dense resolvents between the left and the right state"""
    c, _ = _lossy(version, 1.1)
    ed = c.get_ED_obj()
    H = ed.get_hamiltonian().toarray()
    A, B = (ed.get_operator(x).toarray() for x in (c.C[1], c.Cdag[j]))
    w, R = np.linalg.eig(H)
    L = np.linalg.inv(R) # the rows are the left states, <L_n|R_n> = 1
    k = np.argmin(w.real)
    E, r, l, one = w[k], R[:, k], L[k], np.eye(len(H))
    exact = np.array([l@A@np.linalg.solve((z + E)*one - H, B@r)
                      + l@B@np.linalg.solve((z - E)*one + H, A@r)
                      for z in ES + 1j*DELTA])
    for mode in ("ED", "DMRG"):
        got = c.get_gr(es=ES, delta=DELTA, i=1, j=j, mode=mode)[1]
        assert np.max(np.abs(got - exact)) < 1e-5
    # the bra <R| in place of <L| is another number
    r = r/np.linalg.norm(r)
    wrong = np.array([r.conj()@A@np.linalg.solve((z + E)*one - H, B@r)
                      + r.conj()@B@np.linalg.solve((z - E)*one + H, A@r)
                      for z in ES + 1j*DELTA])
    assert np.max(np.abs(wrong - exact)) > 1e-2


def _bosons(version):
    c = bosonchain.Bosonic_Chain(4, maxnb=[3]*4, itensor_version=version)
    h = sum(-np.exp(0.3j)*c.Adag[i]*c.A[i+1]
            - np.exp(-0.3j)*c.Adag[i+1]*c.A[i] for i in range(3))
    h = h + sum((0.4*i - 1.0)*c.N[i] + 0.7*c.N[i]*c.N[i] for i in range(4))
    return c, h, c.A, dict(Nb=3)


def _mixed(version):
    c = mixedchain.Mixed_Spin_Fermion_Chain(["fermion", "S=1/2", "fermion"],
                                            itensor_version=version)
    h = sum(-np.exp(0.3j)*d[0]*a[2] - np.exp(-0.3j)*d[2]*a[0]
            for d, a in ((c.Cdagup, c.Cup), (c.Cdagdn, c.Cdn)))
    h = h + 0.6*c.SS(0, 1) + 0.4*c.SS(1, 2) + 0.3*c.Sz[1] + 0.2*c.Nup[0]
    h = h - 0.9*c.Ntot[0] - 0.8*c.Ntot[2] + 1.5*c.Nup[2]*c.Ndn[2]
    return c, h, [c.Cup[0], c.Cdn[0], None, None, c.Cup[2], c.Cdn[2]], \
        dict(Nf=2, Sz=1)


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("model", [_bosons, _mixed])
def test_one_body_density_matrix(model, version):
    """get_dm of 1.3|GS> in a sector, <a_j^dag a_i> one by one, and its
    trace, the number of particles"""
    c, h, a, sector = model(version)
    c.maxm = 60
    c.set_hamiltonian(h)
    c.set_conserved_sector(**sector)
    inds = [k for k in range(len(a)) if a[k] is not None]
    same = [[model is _bosons or (i - j) % 2 == 0 for j in inds] for i in inds]
    exact = np.array([[c.vev(a[j].get_dagger()*a[i], mode="ED") if ok else 0.0
                       for j, ok in zip(inds, row)]
                      for i, row in zip(inds, same)])
    assert np.trace(exact).real == pytest.approx(sector.get("Nb", 2))
    assert np.max(np.abs(exact.imag)) > 1e-2
    for mode in ("ED", "DMRG"):
        got = (1.3*c.get_gs(mode=mode)).get_dm(inds=inds)
        assert np.max(np.abs(got - 1.69*exact)) < 1e-5


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("sector", [None, 2])
def test_thermal_two_particle_density_matrix(version, sector):
    """Against ED, whose trace is <N(N-1)>/2"""
    n, T = 5, 0.6
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h = sum(-np.exp(0.3j)*c.Cdag[i]*c.C[i+1]
            - np.exp(-0.3j)*c.Cdag[i+1]*c.C[i] + 0.8*c.N[i]*c.N[i+1]
            for i in range(n-1))
    c.maxm = 60
    c.set_hamiltonian(h + sum((0.3*i - 1.0)*c.N[i] for i in range(n)))
    if sector:
        c.set_conserved_sector(Nf=sector)
    exact = c.get_two_particle_density_matrix(T=T, mode="ED")
    N = sum(c.N)
    assert np.trace(exact) == pytest.approx(
        c.vev(0.5*(N*N - N), T=T, mode="ED"), abs=1e-9)
    got = c.get_two_particle_density_matrix(T=T)
    assert np.max(np.abs(got - exact)) < 1e-5


@pytest.mark.parametrize("version", BACKENDS)
def test_specific_heat_from_the_energy_fluctuation(version):
    """T^2 dE/dT, from the levels"""
    T = 0.5
    c = spinchain.Spin_Chain(["S=1/2", "S=1", "S=1/2", "S=1/2"],
                             itensor_version=version)
    c.maxm = 60
    c.set_hamiltonian(sum(c.SS(i, i+1) for i in range(3)) + 0.4*c.Sz[1])
    E = np.linalg.eigvalsh(c.get_ED_obj().get_operator(
        c.hamiltonian).toarray())
    p = np.exp(-(E - E[0])/T)
    p = p/np.sum(p)
    exact = np.sum(p*E**2) - np.sum(p*E)**2
    assert exact > 0.1
    for mode in ("ED", "DMRG"):
        assert c.gs_energy_fluctuation(T=T, mode=mode)**2 == pytest.approx(
            exact, abs=1e-5)


def test_full_spin_correlator_in_a_sector():
    """The singlet is the ground state with and without the sector, and the
    three components are equal"""
    c = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version="python")
    c.set_hamiltonian(sum(c.SS(i, i+1) for i in range(3)))
    kw = dict(i=0, j=2, delta=0.2, mode="ED", submode="ED")
    exact = c.get_full_SS_correlator(**kw)[1]
    c.set_conserved_sector(Sz=0)
    es, got = c.get_full_SS_correlator(**kw)
    zz = c.get_dynamical_correlator(name=(c.Sz[0], c.Sz[2]), es=es,
                                    delta=0.2, mode="ED", submode="ED")[1]
    assert np.max(np.abs(exact)) > 1e-2
    assert np.max(np.abs(got - exact)) < 1e-9
    assert np.max(np.abs(got - zz)) < 1e-9
