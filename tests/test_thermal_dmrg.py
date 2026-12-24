"""vev(O, T=...) on DMRG, the purified state of any chain (thermalmps.py),
against the exact trace on ED, without a sector and in one."""
import numpy as np
import pytest

from dmrgpy import bosonchain, cppext, fermionchain, mixedchain, spinchain
from dmrgpy.thermalmps import ThermalTruncationWarning

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]


def _spins(v):
    c = spinchain.Spin_Chain(["S=1/2"]*4 + ["S=1"], itensor_version=v)
    h = sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1] + 0.7*c.Sz[i]*c.Sz[i+1]
            for i in range(4)) + 0.2*c.Sz[0]
    h = h + 0.4*(c.Sx[0]*c.Sx[2] + c.Sy[0]*c.Sy[2])
    return c, h, [c.Sz[0]*c.Sz[1], c.Sz[0], h], dict(Sz=2)


def _fermions(v):
    c = fermionchain.Fermionic_Chain(6, itensor_version=v)
    h = sum(-1*(c.Cdag[i]*c.C[i+1] + c.Cdag[i+1]*c.C[i])
            + 1.5*c.N[i]*c.N[i+1] for i in range(5))
    h = h + 0.3*(c.Cdag[0]*c.C[3] + c.Cdag[3]*c.C[0]) + 0.1*c.N[0]
    return c, h, [c.Cdag[0]*c.C[2], c.N[1], h], dict(Nf=2)


def _electrons(v, native=False):
    cls = (fermionchain.Spinful_Fermionic_Chain_Native if native
           else fermionchain.Spinful_Fermionic_Chain)
    c = cls(3, itensor_version=v)
    h = sum(-1*(d[i]*a[i+1] + d[i+1]*a[i]) for i in range(2)
            for d, a in ((c.Cdagup, c.Cup), (c.Cdagdn, c.Cdn)))
    h = h + sum(3*c.Nup[i]*c.Ndn[i] for i in range(3)) + 0.2*c.Nup[0]
    return c, h, [c.Cdagup[0]*c.Cup[2], c.Nup[0]*c.Ndn[1], h], dict(Nf=3)


def _bosons(v):
    c = bosonchain.Bosonic_Chain(4, maxnb=[3]*4, itensor_version=v)
    h = sum(-1*(c.Adag[i]*c.A[i+1] + c.Adag[i+1]*c.A[i]) for i in range(3))
    h = h + sum(c.N[i]*c.N[i] for i in range(4))
    return c, h, [c.Adag[0]*c.A[2], c.N[0], h], None


def _mixed(v):
    c = mixedchain.Mixed_Spin_Fermion_Chain(["F", "1/2", "1/2"],
                                            itensor_version=v)
    h = c.SS(0, 1) + c.SS(1, 2) + 2*c.Nup[0]*c.Ndn[0] - 0.7*c.Ntot[0]
    h = h + 0.3*c.Sz[2]
    return c, h, [c.SS(0, 1), c.Ntot[0], h], None


MODELS = dict(spins=_spins, fermions=_fermions, electrons=_electrons,
              native=lambda v: _electrons(v, True), bosons=_bosons,
              mixed=_mixed)


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("model,sector", [(m, s) for m in MODELS
                                          for s in (False, True)
                                          if not s or m not in ("bosons",
                                                                "mixed")])
def test_thermal_average_is_the_exact_trace(model, sector, version):
    c, h, ops, charge = MODELS[model](version)
    c.maxm = 80
    c.set_hamiltonian(h)
    if sector:
        c.set_conserved_sector(**charge)
    for T in (1.5, 0.4):
        for O in ops:
            assert c.vev(O, T=T) == pytest.approx(
                c.vev(O, T=T, mode="ED"), abs=2e-5)


@pytest.mark.parametrize("version", BACKENDS)
def test_sector_that_is_not_the_lowest_at_low_temperature(version):
    """The rounding outside the sector grows as e^{(E_sector - E_0)/T}, 1e30
    here, and is projected out."""
    c = fermionchain.Fermionic_Chain(5, itensor_version=version)
    h = sum(-1*(c.Cdag[i]*c.C[i+1] + c.Cdag[i+1]*c.C[i]) for i in range(4))
    h = h - 2.0*sum(c.N)
    c.set_hamiltonian(h)
    c.set_conserved_sector(Nf=1)
    T = 0.05
    assert c.vev(sum(c.N), T=T) == pytest.approx(1.0, abs=1e-8)
    e = np.array([-2*np.cos(np.pi*k/6) - 2.0 for k in range(1, 6)])
    p = np.exp(-(e - e.min())/T)
    assert c.vev(h, T=T) == pytest.approx(np.sum(e*p)/np.sum(p), abs=1e-6)


def test_heat_capacity_and_the_infinite_temperature():
    c, h, _, _ = _spins("python")
    c.set_hamiltonian(h)
    for npow in (1, 2):
        assert c.vev(h, T=0.7, npow=npow) == pytest.approx(
            c.vev(h, T=0.7, npow=npow, mode="ED"), abs=2e-5)
    D = 2**4*3
    H = c.toMPO(h, mode="ED").SO
    assert c.vev(h, T=np.inf, npow=2) == pytest.approx(
        (H @ H).diagonal().sum()/D, abs=1e-8)


def test_a_state_cut_by_the_bond_dimension_warns():
    n = 10
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    c.set_hamiltonian(sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1]
                          + c.Sz[i]*c.Sz[i+1] for i in range(n-1)))
    c.maxm = 8
    with pytest.warns(ThermalTruncationWarning):
        c.vev(c.Sz[0]*c.Sz[1], T=0.3)


@pytest.mark.parametrize("version", BACKENDS)
def test_free_fermions_at_a_larger_size(version):
    n, T = 16, 0.5
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    c.set_hamiltonian(sum(-1*(c.Cdag[i]*c.C[i+1] + c.Cdag[i+1]*c.C[i])
                          for i in range(n-1)) - 0.4*sum(c.N))
    c.maxm = 60
    h = -np.eye(n, k=1) - np.eye(n, k=-1) - 0.4*np.eye(n)
    e, U = np.linalg.eigh(h)
    G = (U/(np.exp(e/T) + 1.0)) @ U.T
    for i, j in ((0, 0), (7, 8), (3, 8)):
        assert c.vev(c.Cdag[i]*c.C[j], T=T) == pytest.approx(G[i, j],
                                                             abs=1e-5)


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("sector", [False, True])
def test_thermal_correlation_matrix(sector, version):
    c, h, _, charge = _fermions(version)
    c.set_hamiltonian(h)
    c.maxm = 60
    if sector:
        c.set_conserved_sector(**charge)
    kw = dict(T=0.6, basis="electron" if sector else "Nambu")
    got = c.get_correlation_matrix(mode="DMRG", **kw)
    assert got == pytest.approx(c.get_correlation_matrix(**kw), abs=2e-5)
