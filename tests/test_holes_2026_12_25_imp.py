"""The exact start shell of get_stm_spectrum(submode="NRG") for the chains
of ysr beyond spins 1/2 on one Wilson chain (ysrtk.metalnrg): a spin S >= 1
with its anisotropy, an Anderson level, two spins each on its own metal,
and two spins on one metal."""

import numpy as np
import pytest

from dmrgpy import cppext, ysr
from dmrgpy.ysrtk import metalnrg

ZS = np.array([0.3+0.05j, -0.2+0.02j, 0.05+0.03j, 1.5+0.2j, -0.05+0.02j])
PY = dict(itensor_version="python", Lambda=2.5)


def resolvent(w, W):
    return np.array([np.sum(W/(z - w)) for z in ZS])


def dense_resolvent(fc, imp, T, **vertex):
    """The spectrum of ysr.tunneling_operators from the dense Hamiltonian
    of fc, on the states with one electron on every frozen spin site."""
    ed = fc.get_ED_obj()
    ix = np.arange(ed.get_hamiltonian().shape[0])
    for p in fc.penalized:
        n = np.real(ed.get_operator(fc.Nup[p] + fc.Ndn[p]).diagonal())
        ix = ix[np.abs(n[ix] - 1.0) < 1e-9]

    def dense(o):
        return ed.get_operator(o).tocsr()[ix][:, ix].toarray()
    E, V = np.linalg.eigh(dense(fc.hamiltonian))
    E = E - E[0]
    p = 1.0*(E < 1e-9) if T == 0.0 else np.exp(-E/T)
    p = p/np.sum(p)
    out = 0.0
    for X in ysr.tunneling_operators(fc, imp=imp, **vertex):
        M = np.abs(V.conj().T @ dense(X) @ V)**2 # (out, in)
        for a in np.where(p > 1e-14)[0]:
            out = out + p[a]*(resolvent(E - E[a], M[:, a])
                              + resolvent(E[a] - E, M[a]))
    return out


CASES = {
    "spin 1": (lambda: ysr.kondo_chain(3, J=0.7, S=1, Dz=0.13, B=0.07, z=0.2,
                                       **PY), None, 0.0, dict(U=0.3)),
    "level": (lambda: ysr.anderson_spin_chain(
        3, 2, site=1, ed=-0.3, U=0.8, tD=0.35, Js=0.3, **PY),
        None, 0.06, dict(q=0.4)),
    "two metals": (lambda: ysr.spin_chain_on_metal(
        3, 1, site=[2, 0], JK=[0.6, 0.9], Js=0.2, B=0.02, **PY),
        1, 0.0, dict(U=0.2)),
    "one metal": (lambda: ysr.spin_chain_on_metal(
        2, 2, site=[0, 1], JK=[0.6, 0.9], shared=0.3, **PY),
        1, 0.0, dict(U=0.2)),
}


@pytest.mark.parametrize("case", CASES)
def test_the_start_shell_against_dense_ed(case):
    """With every state kept, the NRG on the Wilson chains of fc is its
    exact spectrum (1e-13 at T = 0, at most 2e-12 at T > 0)."""
    build, tip, T, vertex = CASES[case]
    fc = build()
    imp = None if tip is None else fc.impurities[tip]
    model = metalnrg.Metal(fc)
    model.hand = getattr(fc, "lead_chains", [fc.wilson_chain])
    r = metalnrg.exact_poles(model, 0.0, keep=None, T=T, bins_per_decade=None,
                             tip=metalnrg.tip_contact(fc, model, imp),
                             **vertex)
    ref = dense_resolvent(fc, imp, T, **vertex)
    assert np.max(np.abs(resolvent(r.omega, r.weight) - ref)) < (
        1e-10*np.max(np.abs(ref)))


@pytest.mark.parametrize("version", [3, "python"])
def test_a_longer_chain_against_dmrg(version):
    """A spin 1 on 8 Wilson sites, with states cut: the weight of adding
    and of removing an electron are vevs of the ground state of DMRG."""
    if version == 3 and not cppext.available(3):
        pytest.skip("no v3 extension")
    fc = ysr.kondo_chain(8, J=0.7, S=1, Dz=0.1, Lambda=3.0,
                         itensor_version=version)
    fc.maxm, fc.nsweeps = 60, 16
    model = metalnrg.Metal(fc)
    model.hand = [fc.wilson_chain]
    r = metalnrg.exact_poles(model, 0.0, U=0.3, keep=400)
    for sign in (1, -1):
        ref = 0.0
        for X in ysr.tunneling_operators(fc, U=0.3):
            Y = X.get_dagger()
            ref += fc.vev(Y*X if sign == 1 else X*Y).real
        assert np.sum(r.weight[sign*r.omega > 0.0]) == pytest.approx(
            ref, abs=1e-4)


def test_the_unitary_limit_of_a_level_and_of_a_spin_one():
    """At T = 0 and zero bias the Friedel sum rule gives a symmetric
    Anderson level pi Gamma rho_d = 1, and a spin 1 screened by one channel
    to a spin 1/2 the T-matrix pi^2 rho J^2 A/2 = 1, which it approaches
    only logarithmically in the energy (0.9992 at the end of the chain).
    An easy-plane anisotropy takes the spin 1 out of the resonance."""
    kw = dict(Lambda=4.0, mesh="zp", itensor_version="python")
    run = dict(submode="NRG", head="exact", nz=2, keep=200, adaptive=False)
    tD, J = 0.2, 0.5
    fc = ysr.anderson_spin_chain(1, 8, U=0.3, tD=tD, **kw)
    A = ysr.get_stm_spectrum(fc, [0.0], **run)[1]
    assert np.pi*(np.pi*0.5*tD**2)*A[0]/2 == pytest.approx(1.0, abs=2e-2)
    A = ysr.get_stm_spectrum(ysr.kondo_chain(8, J=J, S=1, **kw), [0.0],
                             **run)[1]
    assert np.pi**2*0.5*J**2*A[0]/2 == pytest.approx(1.0, abs=3e-2)
    A = ysr.get_stm_spectrum(ysr.kondo_chain(8, J=J, S=1, Dz=0.05, **kw),
                             [0.0], **run)[1]
    assert np.pi**2*0.5*J**2*A[0]/2 < 1e-6


@pytest.mark.parametrize("shared", [None, 0.0])
def test_two_metals_against_one(shared):
    """Two spins with no exchange between them, each on its own metal or on
    one metal with F = 0 (their channels are then a rotation of the two
    metals): dI/dV under one of them is that of the spin alone."""
    kw = dict(Lambda=4.0, mesh="zp", itensor_version="python")
    es, T = np.array([0.0, 0.01, -0.05, 0.1]), 0.01
    run = dict(submode="NRG", head="exact", U=0.1, T=T, nz=2, adaptive=False)
    one = ysr.get_stm_spectrum(ysr.spin_chain_on_metal(1, 5, JK=0.5, **kw),
                               es, keep=300, **run)[1]
    fc = ysr.spin_chain_on_metal(2, 5, site=[0, 1], JK=[0.8, 0.5], Js=0.0,
                                 shared=shared, **kw)
    two = ysr.get_stm_spectrum(fc, es, keep=800, imp=fc.impurities[1],
                               **run)[1]
    assert np.max(np.abs(two - one)) < 0.05*np.max(one)
