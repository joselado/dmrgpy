"""Leads of the readers of 2026-12-25: the units of H in METTS, an electron added
to an empty interleaved chain, and the fermions of a Majorana chain."""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain

needs_v3 = pytest.mark.skipif(not cppext.available(3),
                              reason="v3 extension not compiled")
BACKENDS = ["python", pytest.param(3, marks=needs_v3)]


@pytest.mark.parametrize("version", BACKENDS)
def test_metts_does_not_depend_on_the_units_of_h(version):
    """<H>/J at T/J fixed: the default TDVP step follows the coupling"""
    out = []
    for J in (1., 100.):
        sc = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version=version)
        h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                + sc.Sz[i]*sc.Sz[i+1] for i in range(3))
        sc.set_hamiltonian(J*h)
        out.append(sc.metts_vev(h, 0.5*J, nsamples=8, nwarmup=2, seed=3)[0])
    assert out[1] == pytest.approx(out[0], abs=1e-5)


@pytest.mark.parametrize("submode, kw", [
    ("TD", {}), ("TD", {"split": False}), ("TDZ", {}), ("CVM_explicit", {})])
@pytest.mark.parametrize("version", BACKENDS)
def test_an_added_electron_reaches_the_other_end(version, submode, kw):
    """<c_5 delta(w-H) c_0^dagger> of an empty interleaved chain of 6
    orbitals, against its 6x6 hopping matrix"""
    n, delta = 6, 0.5
    fc = fermionchain.Spinful_Fermionic_Chain(n, itensor_version=version)
    fc.maxm = 30
    h = 3.*sum(fc.Nup) + 3.*sum(fc.Ndn)
    for i in range(n-1):
        for Cd, C in ((fc.Cdagup, fc.Cup), (fc.Cdagdn, fc.Cdn)):
            h = h + Cd[i]*C[i+1] + Cd[i+1]*C[i]
    fc.set_hamiltonian(h)
    es = np.linspace(1., 5., 5)
    e, u = np.linalg.eigh(3.*np.eye(n) + np.eye(n, k=1) + np.eye(n, k=-1))
    exact = np.array([np.sum(u[n-1]*u[0]*delta/np.pi/((w-e)**2 + delta**2))
                      for w in es])
    y = fc.get_dynamical_correlator(name=(fc.Cup[n-1], fc.Cdagup[0]), es=es,
                                    delta=delta, submode=submode, **kw)[1]
    assert np.max(np.abs(y - exact)) < 0.1*np.max(np.abs(exact))


@pytest.mark.parametrize("mode", ["ED", "DMRG"])
def test_correlation_matrix_of_the_fermions_of_a_majorana_chain(mode):
    """<C_i^dagger C_j> of a Kitaev chain written with Majorana operators,
    against the same H on a Fermionic_Chain"""
    out = []
    for cls, n in ((fermionchain.Fermionic_Chain, 4),
                   (fermionchain.Majorana_Chain, 8)):
        c = cls(n, itensor_version="python")
        h = 0.3*c.N[0] - 0.4*c.N[2]
        for i in range(3):
            x = c.Cdag[i]*c.C[i+1] + 0.6*c.C[i]*c.C[i+1]
            h = h + x + x.get_dagger()
        c.set_hamiltonian(h)
        out.append(c.get_correlation_matrix(wf=c.get_gs(mode=mode)))
    assert out[1] == pytest.approx(out[0], abs=1e-6)
