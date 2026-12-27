"""A sector of a charge that only part of the sites carry: the electron number
alone on a chain of electrons and spins, in a field that mixes S^z, and Nb or
S^z alone on a chain of bosons and spins, against ED restricted to it."""
import numpy as np
import pytest

from dmrgpy import bosonchain, cppext, mixedchain
from _helpers import julia_live_param

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]


def _kondo(version, spin="1/2", cells=2, J=1.2):
    """A Kondo chain with a transverse field on the spins and a spin-orbit
    like hopping"""
    c = mixedchain.Mixed_Spin_Fermion_Chain(["F", spin]*cells,
                                            itensor_version=version)
    h = sum(J*c.SS(2*i, 2*i+1) + 1.5*c.Nup[2*i]*c.Ndn[2*i]
            + (0.3 + 0.1*i)*c.Sx[2*i+1] + 0.2*c.Sz[2*i]
            + 0.1*i*c.Ntot[2*i] for i in range(cells))
    for i in range(cells - 1):
        a, b = 2*i, 2*i + 2
        t = -1*(c.Cdagup[a]*c.Cup[b] + c.Cdagdn[a]*c.Cdn[b]
                ) + 0.3*(c.Cdagup[a]*c.Cdn[b] - c.Cdagdn[a]*c.Cup[b])
        h = h + t + t.get_dagger()
    c.set_hamiltonian(h)
    c.maxm, c.nsweeps = 60, 20
    return c


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("spin,nf", [("1/2", 1), ("1/2", 2), ("1", 3),
                                     ("3/2", 2), ("5/2", 1)])
def test_levels_of_an_electron_number(spin, nf, version):
    c = _kondo(version, spin)
    c.set_conserved_sector(Nf=nf)
    exact = np.sort(np.real(c.get_excited(n=4, mode="ED")))
    assert c.gs_energy() == pytest.approx(exact[0], abs=1e-7)
    assert c.vev(sum(c.Ntot)) == pytest.approx(nf, abs=1e-9)
    assert c.vev(c.Sx[1]) == pytest.approx(c.vev(c.Sx[1], mode="ED"),
                                           abs=1e-5)
    assert np.sort(np.real(c.get_excited(n=4))) == pytest.approx(exact,
                                                                 abs=1e-6)


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("bz", [0.0, 0.7, 2.5])
def test_the_sector_does_not_fix_the_spin(bz, version):
    """H conserves S^z here, and the field moves the ground state through its
    sectors, up to the polarized one"""
    c = mixedchain.Mixed_Spin_Fermion_Chain(["F", "1/2"]*3,
                                            itensor_version=version)
    h = sum(c.SS(2*i, 2*i+1) + bz*(c.Sz[2*i] + c.Sz[2*i+1]) for i in range(3))
    for a in (0, 2):
        t = c.Cdagup[a]*c.Cup[a+2] + c.Cdagdn[a]*c.Cdn[a+2]
        h = h - 0.6*(t + t.get_dagger())
    c.set_hamiltonian(h)
    c.maxm, c.nsweeps = 60, 16
    c.set_conserved_sector(Nf=2)
    exact = c.gs_energy(mode="ED")
    for _ in range(3):
        c.restart()
        assert c.gs_energy() == pytest.approx(exact, abs=1e-6)


@pytest.mark.parametrize("version", BACKENDS + [julia_live_param()])
def test_spectra_of_an_electron_number(version):
    c = _kondo(version, cells=2)
    c.set_conserved_sector(Nf=1)
    es = np.array([0.2, 0.9, 1.7, 3.0])
    for pair in ((c.Sx[1], c.Sx[1]), (c.Cup[0], c.Cdagup[2])):
        kw = dict(name=pair, es=es, delta=0.3)
        got = c.get_dynamical_correlator(submode="CVM_explicit", **kw)[1]
        exact = c.get_dynamical_correlator(mode="ED", submode="ED", **kw)[1]
        assert np.max(np.abs(got - exact)) < 1e-4


@pytest.mark.parametrize("version", BACKENDS + [julia_live_param()])
@pytest.mark.parametrize("sector", [{"Sz": 0}, {"Sz": 2}, {"Nb": 2}])
def test_one_charge_of_a_chain_of_spins_and_bosons(sector, version):
    """Phonons coupled to S^z conserve S^z and not Nb. Bosons that hop in a
    chain with a transverse field on the spins conserve Nb and not S^z."""
    c = bosonchain.SpinBoson_Chain(["1/2", "B4", "1/2", "B3"],
                                   itensor_version=version)
    h = 0.8*c.N[1] + 0.5*c.N[3] + 0.4*c.N[1]*c.Sz[0]
    h = h + c.Sz[0]*c.Sz[2] + 0.3*c.Sz[2]
    if "Sz" in sector:
        h = h + 0.5*c.X[1]*c.Sz[0] - 0.4*c.X[3]*c.Sz[2]
        h = h + c.Sx[0]*c.Sx[2] + c.Sy[0]*c.Sy[2]
    else:
        h = h + 0.7*c.Sx[0] + 0.2*c.Sx[0]*c.Sx[2]
        h = h - 0.6*(c.Adag[1]*c.A[3] + c.Adag[3]*c.A[1])
    c.set_hamiltonian(h)
    c.maxm, c.nsweeps = 40, 16
    c.set_conserved_sector(**sector)
    exact = np.sort(np.real(c.get_excited(n=3, mode="ED")))
    assert np.sort(np.real(c.get_excited(n=3))) == pytest.approx(exact,
                                                                 abs=1e-6)


def test_both_backends_agree_at_a_larger_size():
    if not cppext.available(3):
        pytest.skip("needs the v3 extension")
    e = []
    for version in (3, "python"):
        c = _kondo(version, cells=6, J=0.8)
        c.maxm, c.nsweeps = 80, 16
        c.set_conserved_sector(Nf=5)
        e.append(c.gs_energy())
    assert e[0] == pytest.approx(e[1], abs=1e-5)


@pytest.mark.parametrize("version", ["python", 3])
def test_square_of_sx_in_a_sector(version):
    """S^x S^x on one spin 1/2 is 1/4: the S+S+ of its expansion is zero"""
    from dmrgpy import cppext, spinchain
    if version == 3 and not cppext.available(3):
        pytest.skip("needs the v3 extension")
    c = spinchain.Spin_Chain(["1/2", "1", "1/2", "1"], itensor_version=version)
    c.set_hamiltonian(sum(c.SS(i, i+1) for i in range(3)) + 0.3*c.Sz[1])
    c.set_conserved_sector(Sz=0)
    assert c.vev(c.Sx[0]*c.Sx[0]) == pytest.approx(0.25, abs=1e-9)
    O = c.Sx[0]*c.Sx[2]*c.Sx[0]*c.Sx[2]
    assert c.vev(O) == pytest.approx(1/16, abs=1e-9)


@pytest.mark.parametrize("version", ["python", 3])
def test_order_of_two_operators_of_one_site_in_a_sector(version):
    """n c^dag is c^dag and c^dag n is zero, in H and in an average"""
    from dmrgpy import cppext, fermionchain
    if version == 3 and not cppext.available(3):
        pytest.skip("needs the v3 extension")

    def chain(hop):
        c = fermionchain.Fermionic_Chain(5, itensor_version=version)
        h = sum(hop(c, i) for i in range(4))
        c.set_hamiltonian(h + h.get_dagger()
                          + 0.7*sum(c.N[i]*c.N[i+1] for i in range(4)))
        c.set_conserved_sector(Nf=2)
        return c
    plain = chain(lambda c, i: -1.0*c.Cdag[i]*c.C[i+1])
    c = chain(lambda c, i: -1.0*c.N[i]*c.Cdag[i]*c.C[i+1]
              + 0.4*c.Cdag[i]*c.N[i]*c.C[i+1])
    e = plain.gs_energy(mode="ED")
    assert c.gs_energy(mode="ED") == pytest.approx(e, abs=1e-9)
    assert c.gs_energy() == pytest.approx(e, abs=1e-6)
    hop = plain.vev(plain.Cdag[1]*plain.C[2], mode="ED")
    assert abs(hop) > 0.1
    assert c.vev(c.N[1]*c.Cdag[1]*c.C[2]) == pytest.approx(hop, abs=1e-5)
    assert abs(c.vev(c.Cdag[1]*c.N[1]*c.C[2])) < 1e-9


def test_a_long_hop_with_a_density_is_a_long_hop():
    """n_1 c_1^dag c_4 moves a particle over three bonds, as c_1^dag c_4"""
    from dmrgpy import fermionchain
    from dmrgpy.multioperatortk.charge import chain_sites
    from dmrgpy.pyitensor.blocks import candidate_charges, sweeps_open_charges
    sites = chain_sites(fermionchain.Fermionic_Chain(4,
                                                     itensor_version="python"))
    keys = candidate_charges(sites)["Nf"]
    for factors in ([("Cdag", 1), ("C", 4)],
                    [("N", 1), ("Cdag", 1), ("C", 4)]):
        assert not sweeps_open_charges(sites, [(1.0, factors)], keys,
                                       strict=True)
