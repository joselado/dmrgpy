"""The spectral functions on ED: every state of the sectors, against the
correlators of the whole spectrum, and DMRG on the same axis"""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, operatornames, spinchain

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]
ES = np.linspace(-6.0, 6.0, 41)


def _electrons(version, n=3):
    c = fermionchain.Spinful_Fermionic_Chain_Native(n, itensor_version=version)
    h = sum(-np.exp(0.3j)*d[i]*a[i+1] - np.exp(-0.3j)*d[i+1]*a[i]
            for i in range(n-1)
            for d, a in ((c.Cdagup, c.Cup), (c.Cdagdn, c.Cdn)))
    h = h + sum(3.0*c.Nup[i]*c.Ndn[i] - (1.2 + 0.2*i)*c.Ntot[i] + 0.3*c.Sz[i]
                for i in range(n))
    c.set_hamiltonian(h)
    return c


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("n", [2, 3])
def test_electron_spectral_function_on_ed(version, n):
    """Two sites run on ED with v3 also without mode="ED"."""
    c = _electrons(version, n)
    kw = dict(i=0, j=1, spin="up", es=ES, delta=0.2)
    _, A, info = c.get_spectral_function(mode="ED", return_poles=True, **kw)
    ed = dict(mode="ED", submode="ED", delta=0.2)
    pair, w = (c.Cup[0], c.Cdagup[1]), ES + info["mu"]
    exact = c.get_dynamical_correlator(name=pair, es=w, **ed)[1] \
        + c.get_dynamical_correlator(name=pair[::-1], es=-w[::-1],
                                     **ed)[1][::-1]
    assert np.max(np.abs(exact)) > 0.1
    assert np.max(np.abs(A - exact)) < 1e-9
    E = []
    N = int(np.round(c.vev(sum(c.Ntot), mode="ED").real))
    for q in (N-1, N+1):
        s = c.clone()
        s.set_conserved_sector(Nf=q)
        E.append(s.gs_energy(mode="ED"))
    assert info["mu"] == pytest.approx(0.5*(E[1] - E[0]), abs=1e-9)
    got = c.get_spectral_function(nex=40, quiet=True, **kw)[1]
    assert np.max(np.abs(got - exact)) < 1e-5


@pytest.mark.parametrize("version", BACKENDS)
def test_spin_spectral_function_on_ed(version):
    """In a sector that is not the one of the ground state, and without the
    elastic line"""
    c = spinchain.Spin_Chain(["S=1/2", "S=1", "S=1/2", "S=1/2"],
                             itensor_version=version)
    c.set_hamiltonian(sum(c.SS(i, i+1) for i in range(3)) + 0.4*c.Sz[1])
    c.set_conserved_sector(Sz=1)
    kw = dict(i=0, j=2, es=ES, delta=0.2)
    got = c.get_spin_spectral_function(mode="ED", **kw)[1]
    Sp, Sm = (operatornames.name2MO(k, c) for k in ("Sp", "Sm"))
    ed = dict(mode="ED", submode="ED", es=ES, delta=0.2)
    zz, pm, mp = (c.get_dynamical_correlator(name=x, **ed)[1] for x in
                  ((c.Sz[0], c.Sz[2]), (Sm[0], Sp[2]), (Sp[0], Sm[2])))
    assert np.max(np.abs(got - zz - 0.5*(pm + mp))) < 1e-9
    line = 0.2/np.pi/(ES**2 + 0.04)
    dropped = c.vev(c.Sz[0], mode="ED")*c.vev(c.Sz[2], mode="ED")
    assert abs(dropped) > 1e-3
    inelastic = c.get_spin_spectral_function(mode="ED", connected=True,
                                             **kw)[1]
    assert np.max(np.abs(got - inelastic - dropped*line)) < 1e-9
