"""Combinations of the impurity methods filled on 2026-12-27: the stop of
the Krylov spaces of the Kondo spectrum at third order, the tip of an NRG
shell given by hand, the Kondo and ESR spectra of a spin-boson chain, and
the leading logs of the Kondo spectrum on DMRG, and spins above 1/2 with
an anisotropy in the chains on a metal."""

import warnings

import numpy as np
import pytest

from dmrgpy import bosonchain, cppext, nrgspectral, nrgsu2, spinchain, ysr
from dmrgpy.ysrtk import metalnrg
from test_holes_2026_12_25_imp import dense_resolvent, resolvent

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

m = 1e-3


def _skip(version):
    if version == 3 and not cppext.available(3):
        pytest.skip("no v3")


def _dot(c, i, j):
    return c.Sx[i]*c.Sx[j] + c.Sy[i]*c.Sy[j] + c.Sz[i]*c.Sz[j]


def _field(c, i, b):
    return b[0]*c.Sx[i] + b[1]*c.Sy[i] + b[2]*c.Sz[i]


def _dm(c, i, j, d):
    return (d[0]*(c.Sy[i]*c.Sz[j] - c.Sz[i]*c.Sy[j])
            + d[1]*(c.Sz[i]*c.Sx[j] - c.Sx[i]*c.Sz[j])
            + d[2]*(c.Sx[i]*c.Sy[j] - c.Sy[i]*c.Sx[j]))


def _spins(version, spins):
    """An open chain with a DM coupling, a uniaxial and a transverse
    anisotropy on site 0 and a tilted field: H is complex"""
    c = spinchain.Spin_Chain(list(spins), itensor_version=version)
    h = 1.5*m*c.Sz[0]*c.Sz[0] + 0.3*m*(c.Sx[0]*c.Sx[0] - c.Sy[0]*c.Sy[0])
    for i in range(len(spins) - 1):
        h = h + (2 + 0.3*i)*m*_dot(c, i, i+1)
        h = h + _dm(c, i, i+1, (0.4*m, 0.2*m, -0.5*m))
    for i in range(len(spins)):
        h = h + _field(c, i, (0.1*m, 0.05*m, 0.2*m))
    c.set_hamiltonian(h)
    return c


def _spin_boson(version):
    """A spin 1 and a spin 1/2 with an exchange, on one boson mode"""
    c = bosonchain.SpinBoson_Chain(["S=1", "B5", "S=1/2"],
                                   itensor_version=version)
    x = c.A[1] + c.Adag[1]
    h = 3*m*c.N[1] + 0.8*m*c.Sx[0]*x + 0.5*m*c.Sz[2]*x + 2*m*_dot(c, 0, 2)
    h = h + _dm(c, 0, 2, (0.3*m, 0.2*m, 0.4*m)) + m*c.Sz[0]*c.Sz[0]
    for i in (0, 2):
        h = h + _field(c, i, (0.1*m, 0.05*m, 0.3*m))
    c.set_hamiltonian(h)
    return c


def test_krylov_stop_holds_the_kondo_logs():
    """tol= of submode="KRYLOV" at order 3 with a window below the lines:
    the stop waited for the final states only, and the intermediate states
    above the window carried an error above tol"""
    n = 9
    c = spinchain.Spin_Chain(["1/2"]*n, itensor_version="python")
    c.set_hamiltonian(sum(2*m*_dot(c, i, i+1) for i in range(n-1))
                      + sum(_field(c, i, (m, 0, 0.5*m)) for i in range(n)))
    for emax in (0.2*m, 2*m):
        eV = np.linspace(-emax, emax, 15)
        kw = dict(order=3, T=0., Jrho_s=-0.1, U=0.3)
        ref = c.get_kondo_spectrum(eV, **kw)[1]
        for tol in (1e-8, 1e-4):
            y = c.get_kondo_spectrum(eV, submode="KRYLOV", nkry=400, tol=tol,
                                     su2=False, **kw)[1]
            assert np.max(np.abs(y - ref)) < tol*np.max(np.abs(ref))


def test_a_tip_given_by_hand_has_both_spins():
    """impurity_didv of the annihilator of a level given through ops=, spin
    up or spin down, is the spectrum of the default tip in a field. It was
    twice the line of the spin given"""
    a = np.array([[0., 1.], [0., 0.]])
    cu, cd = np.kron(a, np.eye(2)), np.kron(np.diag([1., -1.]), a)
    nu, nd = cu.T @ cu, cd.T @ cd
    H = 0.1*(nu - nd) - 0.1*(nu + nd) + 0.3*nu @ nd
    es = np.array([-0.25, -0.1, 0.0, 0.1, 0.25])
    kw = dict(D=1.0, Lambda=4.0, nz=2, b=0.5, keep=300)

    def didv(pick):
        E, F, ops = nrgspectral.dense_cluster_blocks(H, [cu], [cd], v=0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning) # the flip average
            start = nrgspectral.fermion_impurity_shell(E, F, ops=pick(F, ops))
            A = nrgspectral.impurity_didv(es, start, 0.03, 1e-3, **kw)[1]
        (y,), = [list(A.values())]
        return y

    ref = didv(lambda F, ops: ops)
    copies = [{lab: 1.0*M for lab, M in dict(F).items()} for F in
              [nrgspectral.dense_cluster_blocks(H, [cu], [cd], v=0)[1][s]
               for s in (1, -1)]]
    assert didv(lambda F, ops: {"tip": (1, copies[0])}) == (
        pytest.approx(ref, rel=1e-8))
    assert didv(lambda F, ops: {"tip": (-1, copies[1])}) == (
        pytest.approx(ref, rel=1e-8))


@pytest.mark.parametrize("version", ["python", 3])
def test_kondo_spectrum_of_a_spin_boson_chain(version):
    """The third order at both spins of a spin-boson chain by TASK against
    ED, at T=0 and for a warm sample"""
    _skip(version)
    eV = np.linspace(-6*m, 6*m, 25)
    ref, c = _spin_boson("python"), _spin_boson(version)
    c.maxm, c.nsweeps = 60, 20
    for site, T in ((0, 0.), (2, 4.)):
        kw = dict(site=site, T=T, Jrho_s=-0.1, U=0.3)
        a = ref.get_kondo_spectrum(eV, **kw)[1]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning) # a warm sample
            b = c.get_kondo_spectrum(eV, mode="DMRG", **kw)[1]
        assert b == pytest.approx(a, abs=(1e-5 if T == 0. else 5e-3)
                                  * np.max(np.abs(a)))


@pytest.mark.parametrize("version", ["python", 3])
def test_esr_spectrum_of_a_spin_boson_chain(version):
    """The ESR line of the spin 1/2 of a spin-boson chain on DMRG against ED"""
    _skip(version)
    ref, c = _spin_boson("python"), _spin_boson(version)
    c.maxm, c.nsweeps = 60, 20
    e = np.sort(np.real(ref.get_excited(n=4, mode="ED")))
    f0 = (e[1] - e[0])/4.135667696e-6
    f = f0 + np.linspace(-0.5, 0.5, 21)
    kw = dict(tip=(0.3, 0.1, 1.), site=2, T=0.4, f_ref=f0, vrf_over_vdc=0.3)
    a = ref.get_esr_spectrum(f, **kw)[1]
    b = c.get_esr_spectrum(f, mode="DMRG", nstates=8, **kw)[1]
    assert b == pytest.approx(a, abs=1e-3*np.max(np.abs(a)))


@pytest.mark.parametrize("version", ["python", 3])
def test_leading_logs_on_dmrg(version):
    """order="LL" from the lowest DMRG states against the full eigenbasis,
    on a chain with a complex H, and with every state of the space"""
    _skip(version)
    eV = np.linspace(-6*m, 6*m, 25)
    for spins, nstates, T, bound in ((("1", "1/2", "3/2"), 24, 0., 1e-6),
                                     (("1", "1/2", "3/2", "1/2"), 16, 0., 2e-2),
                                     (("1", "1/2", "3/2", "1/2"), 16, 3., 2e-2)):
        kw = dict(T=T, Jrho_s=-0.1, U=0.3, order="LL")
        a = _spins("python", spins).get_kondo_spectrum(eV, **kw)[1]
        c = _spins(version, spins)
        c.maxm, c.nsweeps = 60, 20
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            b = c.get_kondo_spectrum(eV, mode="DMRG", nstates=nstates, **kw)[1]
        assert b == pytest.approx(a, abs=bound*np.nanmax(np.abs(a)))
