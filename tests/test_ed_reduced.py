"""The reduced density matrix of a site and the bond entropy of an ED state,
and the Green's function in a sector, against DMRG and against the chain with
no sector."""
import numpy as np
import pytest

from dmrgpy import bosonchain, cppext, fermionchain, mixedchain, spinchain

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]


def _spins(v):
    c = spinchain.Spin_Chain(["S=1/2", "S=1", "S=1/2", "S=3/2"],
                             itensor_version=v)
    h = sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1] + 0.6*c.Sz[i]*c.Sz[i+1]
            + 0.5*(c.Sx[i]*c.Sy[i+1] - c.Sy[i]*c.Sx[i+1]) for i in range(3))
    return c, h + sum(0.3*c.Sx[i] + (0.2 + 0.1*i)*c.Sy[i] + 0.15*c.Sz[i]
                      for i in range(4))


def _fermions(v):
    c = fermionchain.Fermionic_Chain(5, itensor_version=v)
    h = sum(-1*(c.Cdag[i]*c.C[i+1] + c.Cdag[i+1]*c.C[i])
            + c.N[i]*c.N[i+1] for i in range(4))
    return c, h + sum((0.1*i - 0.9)*c.N[i] for i in range(5))


def _electrons(v, native):
    cls = (fermionchain.Spinful_Fermionic_Chain_Native if native
           else fermionchain.Spinful_Fermionic_Chain)
    c = cls(3, itensor_version=v)
    h = sum(-1*(d[i]*a[i+1] + d[i+1]*a[i]) for i in range(2)
            for d, a in ((c.Cdagup, c.Cup), (c.Cdagdn, c.Cdn)))
    return c, h + sum((2*c.Nup[i]*c.Ndn[i] - (0.8 + 0.1*i)*c.Nup[i]
                       - 0.7*c.Ndn[i]) for i in range(3))


def _bosons(v):
    c = bosonchain.Bosonic_Chain(4, maxnb=[3]*4, itensor_version=v)
    h = sum(-1*(c.Adag[i]*c.A[i+1] + c.Adag[i+1]*c.A[i]) for i in range(3))
    return c, h + sum(c.N[i]*c.N[i] + (0.2*i - 1.3)*c.N[i] for i in range(4))


def _mixed(v):
    c = mixedchain.Mixed_Spin_Fermion_Chain(["F", "1/2", "1/2"],
                                            itensor_version=v)
    return c, (c.SS(0, 1) + c.SS(1, 2) + 2*c.Nup[0]*c.Ndn[0] - 0.7*c.Ntot[0]
               + 0.3*c.Sz[2] + 0.2*c.Sx[0])


def _spins_and_bosons(v):
    """Fields along x and y, and a source of bosons of complex amplitude"""
    c = bosonchain.SpinBoson_Chain(["S=1/2", "B3", "S=1", "B4"],
                                   itensor_version=v)
    h = c.N[1] + 1.2*c.N[3] + 0.4*c.X[1] + 0.3*c.P[1] - 0.5*c.P[3]
    h = h + 0.6*c.Sz[0]*c.X[1] + 0.5*c.Sx[2]*c.X[1] + 0.4*c.Sy[2]*c.P[3]
    return c, h + (0.3*c.Sx[0] + 0.5*c.Sy[0] - 0.4*c.Sz[0] + 0.2*c.Sx[2]
                   - 0.3*c.Sy[2] + 0.7*c.Sz[2] + 0.3*c.Sz[2]*c.Sz[2])


def _majoranas(v):
    """Four fermions; every term is even, so the parity is a good number"""
    c = fermionchain.Majorana_Chain(8, itensor_version=v)
    G = c.G
    h = sum((1.1 - 0.1*i + (0.9 if i % 2 == 0 else 0))*1j*G[i]*G[i+1]
            for i in range(7)) + 0.4j*G[0]*G[3] + 0.3j*G[2]*G[7]
    return c, h + 0.8*G[1]*G[2]*G[3]*G[4] - 0.5*G[4]*G[5]*G[6]*G[7]


MODELS = dict(spins=_spins, fermions=_fermions,
              interleaved=lambda v: _electrons(v, False),
              native=lambda v: _electrons(v, True), bosons=_bosons,
              mixed=_mixed, spins_and_bosons=_spins_and_bosons,
              majoranas=_majoranas)


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("model", list(MODELS))
def test_density_matrix_and_bond_entropy_are_those_of_dmrg(model, version):
    c, h = MODELS[model](version)
    c.maxm, c.nsweeps = 60, 20
    c.set_hamiltonian(h)
    n = len(c.sites)
    wf, ed = c.get_gs(), c.get_gs(mode="ED")
    for i in range(n):
        assert c.get_rdm(i=i, mode="ED") == pytest.approx(c.get_rdm(i=i),
                                                          abs=1e-5)
    for b in range(n - 1):
        s = c.get_bond_entropy(wf, b, b + 1)
        assert c.get_bond_entropy(ed, b, b + 1) == pytest.approx(s, abs=1e-5)


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("model", ["spins_and_bosons", "majoranas"])
def test_pair_entropies_of_an_ed_state(model, version):
    c, h = MODELS[model](version)
    c.maxm, c.nsweeps = 60, 20
    c.set_hamiltonian(h)
    wf, ed = c.get_gs(), c.get_gs(mode="ED")
    for i, j in ((0, 1), (0, 2), (3, 1)):
        s = [c.get_pair_entropy(w, i, j) for w in (wf, ed)]
        assert s[0] > 1e-3
        assert s[1] == pytest.approx(s[0], abs=1e-5)


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("mode", ["DMRG", "ED"])
def test_green_function_in_a_sector(mode, version):
    """Two particles, where the ground state of H has more: against the
    chain whose chemical potential selects that sector."""
    out = []
    for mu, sector in ((0.0, dict(Nf=2)), (0.8, None)):
        c = fermionchain.Fermionic_Chain(6, itensor_version=version)
        c.maxm = c.cvm_maxm = 40
        h = sum(-1*(c.Cdag[i]*c.C[i+1] + c.Cdag[i+1]*c.C[i])
                + 0.8*c.N[i]*c.N[i+1] for i in range(5))
        c.set_hamiltonian(h + mu*sum(c.N))
        if sector:
            c.set_conserved_sector(**sector)
        else:
            assert c.vev(sum(c.N)).real == pytest.approx(2.0, abs=1e-8)
        es = np.array([-2.0, -1.0, 0.5, 1.5])
        out.append(c.get_gr(es=es + mu, delta=0.3, i=1, j=2, mode=mode)[1])
    assert out[0] == pytest.approx(out[1], abs=1e-5)
