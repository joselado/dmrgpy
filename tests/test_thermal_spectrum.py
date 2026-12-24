"""Dynamical correlators at T>0 on DMRG, by purification, against the exact
thermal sum of ED."""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]
ES = np.array([-2.5, -1.0, -0.3, 0.4, 1.0, 2.2])


def _spins(v):
    c = spinchain.Spin_Chain(["S=1/2", "S=1", "S=1/2", "S=1/2"],
                             itensor_version=v)
    # the last bond is chiral: H is not real
    h = sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1] + 0.6*c.Sz[i]*c.Sz[i+1]
            + 0.4*(c.Sx[i]*c.Sy[i+1] - c.Sy[i]*c.Sx[i+1]) for i in range(3))
    return c, h + 0.3*c.Sx[0] + 0.2*c.Sy[2], (c.Sy[1], c.Sx[2]), None


def _fermions(v):
    c = fermionchain.Fermionic_Chain(5, itensor_version=v)
    h = sum(-1*np.exp(0.3j)*c.Cdag[i]*c.C[i+1]
            - np.exp(-0.3j)*c.Cdag[i+1]*c.C[i] + 0.8*c.N[i]*c.N[i+1]
            for i in range(4))
    h = h + sum((0.15*i - 0.9)*c.N[i] for i in range(5))
    return c, h, (c.C[1], c.Cdag[3]), dict(Nf=2)


def _electrons(v):
    c = fermionchain.Spinful_Fermionic_Chain_Native(3, itensor_version=v)
    h = sum(-1*(d[i]*a[i+1] + d[i+1]*a[i]) for i in range(2)
            for d, a in ((c.Cdagup, c.Cup), (c.Cdagdn, c.Cdn)))
    h = h + sum(2*c.Nup[i]*c.Ndn[i] - (0.8 + 0.1*i)*c.Nup[i] - 0.7*c.Ndn[i]
                for i in range(3))
    return c, h, (c.Cup[0], c.Cdagup[1]), dict(Nf=3, Sz=1)


def _check(c, h, pair, sector, submode, T=0.6, tol=2e-3):
    c.maxm = c.kpmmaxm = c.cvm_maxm = 80
    c.set_hamiltonian(h)
    if sector:
        c.set_conserved_sector(**sector)
    kw = dict(name=pair, T=T, delta=0.3, es=ES)
    exact = c.get_dynamical_correlator(mode="ED", submode="ED", **kw)[1]
    got = c.get_dynamical_correlator(submode=submode, **kw)[1]
    assert np.max(np.abs(got - exact)) < tol
    assert np.max(np.abs(exact)) > 20*tol


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("model,submode", [
    (_spins, "TD"), (_spins, "CVM_explicit"), (_fermions, "CVM_explicit"),
    (_electrons, "CVM_explicit")])
def test_thermal_spectrum(model, submode, version):
    c, h, pair, _ = model(version)
    _check(c, h, pair, None, submode)


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("model", [_fermions, _electrons])
def test_thermal_spectrum_of_a_sector(model, version):
    c, h, pair, sector = model(version)
    _check(c, h, pair, sector, "CVM_explicit")


@pytest.mark.parametrize("version", BACKENDS)
def test_kpm_moments_of_the_thermal_spectrum(version):
    """int S dw = <A B> and int w S dw = <A [H,B]>"""
    c, h, (A, B), _ = _spins(version)
    c.maxm = 80
    c.set_hamiltonian(h)
    es = np.linspace(-7, 7, 2801)
    s = c.get_dynamical_correlator(name=(A, B), T=0.6, delta=0.1, es=es)[1]
    dw = es[1] - es[0]
    ed = dict(mode="ED", T=0.6)
    assert np.sum(s)*dw == pytest.approx(c.vev(A*B, **ed), abs=2e-3)
    assert np.sum(es*s)*dw == pytest.approx(c.vev(A*(h*B - B*h), **ed),
                                            abs=5e-3)


@pytest.mark.parametrize("version", BACKENDS)
def test_weight_of_free_fermions_below_and_above_a_gap(version):
    """S(w) = sum_k |u_k|^2 (1-f(e_k)) delta(w - e_k): the weight below and
    above the gap between two levels, under the chemical potential"""
    n, T, i = 8, 0.5, 3
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    c.set_hamiltonian(sum(-1*(c.Cdag[i]*c.C[i+1] + c.Cdag[i+1]*c.C[i])
                          for i in range(n-1)) - 0.4*sum(c.N))
    c.maxm = 40
    e, U = np.linalg.eigh(-np.eye(n, k=1) - np.eye(n, k=-1) - 0.4*np.eye(n))
    w = U[i]**2/(1 + np.exp(-e/T))
    edge = (e[2] + e[3])/2
    es = np.linspace(-3.5, 3.5, 1401)
    s = c.get_dynamical_correlator(name=(c.C[i], c.Cdag[i]), T=T, delta=0.1,
                                   es=es)[1]
    dw = es[1] - es[0]
    assert np.sum(s[es < edge])*dw == pytest.approx(w[:3].sum(), abs=3e-3)
    assert np.sum(s[es > edge])*dw == pytest.approx(w[3:].sum(), abs=3e-3)


def test_sector_average_on_ed_is_the_lehmann_sum():
    """The initial states are those of the sector. Its trace gives the sum
    rule int S(w) dw = <C Cdag>, and the wrong one (every sector) differs"""
    c, h, (A, B), sector = _fermions("python")
    c.set_hamiltonian(h)
    c.set_conserved_sector(**sector)
    es = np.linspace(-60, 60, 24001)
    s = c.get_dynamical_correlator(mode="ED", submode="ED", name=(A, B), T=0.6,
                                   delta=0.05, es=es)[1]
    total = np.sum(s)*(es[1] - es[0])
    assert total == pytest.approx(c.vev(A*B, mode="ED", T=0.6), abs=1e-3)
