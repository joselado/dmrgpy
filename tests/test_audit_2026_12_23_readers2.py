"""Readers of a state (hunt of 2026-12-23, second cluster): the two-particle
density matrix read off the four-point tensor, against ED, and the entropy
of every bond of a v3 state from one sweep, against ED and the loop over
the bonds."""
import itertools

import numpy as np
import pytest

from dmrgpy import cppext, entropy, fermionchain, spinchain
from dmrgpy.entropytk import correlationentropy as ce

needs_v3 = pytest.mark.skipif(not cppext.available(3),
                              reason="no compiled mpscpp3 extension")
VERSIONS = ["python", pytest.param(3, marks=needs_v3)]


def _by_sandwiches(we, C):
    """<c+_i c+_j c_l c_k> of the ED state we, every entry on its own"""
    pairs = list(itertools.combinations(range(len(C)), 2))
    return np.array([[we.dot((C[i].get_dagger()*C[j].get_dagger()*C[l]*C[k])
                             * we) for k, l in pairs] for i, j in pairs])


def _spinless(version, n=5, **sector):
    """Complex hoppings to two neighbours, so that an index order shows"""
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    fc.maxm, fc.nsweeps = 40, 12
    h = 0
    for i in range(n-1):
        h = h + np.exp(0.3j*(i+1))*fc.Cdag[i]*fc.C[i+1]
        h = h + 0.7*fc.N[i]*fc.N[i+1]
    for i in range(n-2):
        h = h + 0.4j*fc.Cdag[i]*fc.C[i+2]
    for i in range(n):
        h = h + (0.2*(-1)**i - 0.5)*fc.N[i]
    fc.set_hamiltonian(h + h.get_dagger())
    if sector:
        fc.set_conserved_sector(**sector)
    return fc


@pytest.mark.parametrize("sector", [{}, {"Nf": 3}], ids=["dense", "Nf"])
@pytest.mark.parametrize("version", VERSIONS)
def test_two_particle_density_matrix_is_the_ed_one(version, sector):
    fc = _spinless(version, **sector)
    we = fc.get_gs(mode="ED")
    ref = _by_sandwiches(we, fc.C)
    assert np.max(np.abs(ref - ref.T)) > 1e-2  # complex
    wf = fc.get_gs()
    d2 = fc.get_two_particle_density_matrix()
    assert d2 == pytest.approx(ref, abs=1e-6)
    # the ray of the state, as get_correlation_matrix
    assert fc.get_two_particle_density_matrix(wf=2*wf) == pytest.approx(
        d2, abs=1e-10)
    # the tensor route equals one expectation value per entry
    assert ce._four_point_serves(wf, fc.C)
    assert ce._pairs_explicit(wf, fc.C) == pytest.approx(d2, abs=1e-9)
    # an ED state
    assert fc.get_two_particle_density_matrix(wf=2*we) == pytest.approx(
        ref, abs=1e-10)
    # operators that are not the chain's own C
    ops = [0.6*fc.C[0] + 0.8j*fc.C[2], fc.C[4], fc.C[1]]
    assert fc.get_two_particle_density_matrix(operators=ops) == \
        pytest.approx(_by_sandwiches(we, ops), abs=1e-6)


@pytest.mark.parametrize("version", VERSIONS)
def test_two_particle_density_matrix_of_a_spinful_chain(version):
    """Spin-dependent complex hopping and a pairing field, so that neither
    the number of electrons nor the spin is conserved"""
    fc = fermionchain.Spinful_Fermionic_Chain(3, itensor_version=version)
    fc.maxm, fc.nsweeps = 64, 14
    h = 0
    for i in range(2):
        h = h + np.exp(0.4j*(i+1))*fc.Cdagup[i]*fc.Cup[i+1]
        h = h + fc.Cdagdn[i]*fc.Cdn[i+1] + 0.5*fc.Cup[i]*fc.Cdn[i+1]
    h = h + h.get_dagger()
    for i in range(3):
        h = h + 3*fc.Nup[i]*fc.Ndn[i] - 1.1*(fc.Nup[i] + fc.Ndn[i])
        h = h + 0.2*(i+1)*fc.Nup[i]
    fc.set_hamiltonian(h)
    ref = _by_sandwiches(fc.get_gs(mode="ED"), fc.C)
    assert fc.get_two_particle_density_matrix() == pytest.approx(
        ref, abs=1e-5)


def _native(version, **sector):
    fc = fermionchain.Spinful_Fermionic_Chain_Native(
        3, itensor_version=version)
    fc.maxm, fc.nsweeps = 40, 12
    h = 0
    for i in range(2):
        h = h + (0.9+0.2j)*fc.Cdagup[i]*fc.Cup[i+1]
        h = h + (0.9+0.2j)*fc.Cdagdn[i]*fc.Cdn[i+1]
    h = h + h.get_dagger() + 0.3*(fc.Nup[0] - fc.Ndn[0])
    for i in range(3):
        h = h + 1.3*fc.Nup[i]*fc.Ndn[i]
    fc.set_hamiltonian(h)
    fc.set_conserved_sector(**sector)
    return fc


@pytest.mark.parametrize("version", VERSIONS)
def test_two_particle_density_matrix_in_a_spin_sector(version):
    """On native spinful sites at fixed Nf and Sz, where <c+_up c_dn> is not
    an operator of the sector. The reference is the same state found by ED
    at fixed Nf"""
    nf = _native(version, Nf=4)
    fc = _native(version, Nf=4, Sz=0)
    assert fc.gs_energy() == pytest.approx(nf.gs_energy(mode="ED"), abs=1e-7)
    ref = _by_sandwiches(nf.get_gs(mode="ED"), nf.C)
    assert np.max(np.abs(ref)) > 1e-2
    d2 = ce.get_highorder_correlation_matrix(fc, operators=fc.C)
    assert d2 == pytest.approx(ref, abs=1e-5)


@needs_v3
@pytest.mark.parametrize("theta,sector", [(0., {}), (0.7, {}),
                                          (0.7, {"Sz": 0})])
def test_bond_entropies_of_a_v3_state_from_one_sweep(theta, sector):
    """A twist of the exchange is a rotation of each spin about z, so the
    complex ground state has the entropies of the Heisenberg chain. The
    exchange grows along the chain, so that a reversed bond order shows"""
    n = 8
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=3)
    sc.maxm, sc.nsweeps = 40, 12
    def twisted(t):
        h = 0
        for i in range(n-1):
            J = 1. + 0.2*i
            h = h + J*np.cos(t)*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1])
            h = h + J*sc.Sz[i]*sc.Sz[i+1]
            if t != 0.:
                h = h + J*np.sin(t)*(sc.Sx[i]*sc.Sy[i+1]
                                     - sc.Sy[i]*sc.Sx[i+1])
        return h
    sc.set_hamiltonian(twisted(0.))
    v = np.asarray(sc.get_gs(mode="ED").v).reshape(-1)
    ref = []
    for b in range(1, n):  # the first spin is the fastest index of v
        p = np.linalg.svd(v.reshape(-1, 2**b), compute_uv=False)**2
        p = p[p > 1e-12]
        ref.append(-np.sum(p*np.log(p)))
    assert np.max(np.abs(np.array(ref) - ref[::-1])) > 1e-3
    sc.set_hamiltonian(twisted(theta))
    if sector:
        sc.set_conserved_sector(**sector)
    wf = 3*sc.get_gs()  # the entropy belongs to the ray
    out = entropy.all_bond_entropies(sc, wf)
    assert out == pytest.approx(np.array(ref), abs=1e-6)
    loop = np.array([wf.get_bond_entropy(b-1, b) for b in range(1, n)])
    assert out == pytest.approx(loop, abs=1e-10)
    assert wf.get_entropy() == pytest.approx(np.mean(loop), abs=1e-10)
    old = entropy.ONE_SWEEP
    entropy.ONE_SWEEP = False
    try:
        c_ref = wf.get_CFT_central_charge()
    finally:
        entropy.ONE_SWEEP = old
    assert wf.get_CFT_central_charge() == pytest.approx(c_ref, abs=1e-9)
