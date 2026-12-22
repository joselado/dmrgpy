"""The Kondo tunneling spectra and the screening diagnostics:

- submode="TASK" at T=0 and exactly eV=0 on a degenerate ground doublet whose
  bond dimension is truncated: the partner of the state sits off zero by the
  error of the solve, and its spin flip has to be read at Theta(0) = 1/2. A
  doublet split by a field keeps its splitting.
- the sums over |eV| on a grid symmetric about zero, and the leading-log flow
  over its distinct energies, against the sums at every bias.
- every M_n of get_kondo_screening from one sweep, against the vev of each.
"""

import warnings

import numpy as np
import pytest

from dmrgpy import correlator, cppext, spinchain, wilsonchain
from dmrgpy.kondospectrumtk import conductance, leadinglog
from dmrgpy.kondospectrumtk.edkondo import KondoSpectrum
from dmrgpy.kondospectrumtk.taskkondo import TaskKondoSpectrum, energy_spread

VERSIONS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="v3 extension not compiled"))]

G0 = 5e-5
KW = dict(site=0, Jrho_s=-0.1, U=0., T=0., omega0=20e-3, Gamma0=G0, order=3)


def odd_chain(version, delta=1., b=0.):
    """9 spins 1/2, a ground doublet, at a bond dimension of 10 of 16"""
    sc = spinchain.Spin_Chain(["S=1/2"]*9, itensor_version=version)
    h = 0
    for i in range(8):
        h = h + 1e-3*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                      + delta*sc.Sz[i]*sc.Sz[i+1])
    for i in range(9):
        if b: h = h + b*sc.Sz[i]
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = 10, 20
    return sc


# n_gs=1 is enough with SU(2), where each member is the average
@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("delta,n_gs", [(1., 1), (0.8, 2)])
def test_zero_bias_of_a_truncated_doublet(version, delta, n_gs):
    sc = odd_chain(version, delta)
    eV = np.array([-1e-3, -1e-6, 0., 1e-6, 1e-3])
    _, ed = sc.get_kondo_spectrum(eV, mode="ED", **KW)
    _, tk = sc.get_kondo_spectrum(eV, mode="DMRG", submode="TASK", nkry=60,
                                  n_gs=n_gs, **KW)
    assert np.max(np.abs(tk - ed)) < 2e-3*np.max(ed)
    assert tk[2] == pytest.approx(ed[2], rel=5e-3)


def test_a_field_that_the_solve_resolves_keeps_its_splitting():
    """b is below Gamma0 and far above the error of the solve"""
    b = 4e-5
    assert b < G0
    sc = odd_chain("python", b=b)
    eV = np.array([-3*b, -b/2, 0., b/2, 3*b])
    _, ed = sc.get_kondo_spectrum(eV, mode="ED", **KW)
    _, tk = sc.get_kondo_spectrum(eV, mode="DMRG", submode="TASK", nkry=60, **KW)
    assert np.max(np.abs(tk - ed)) < 5e-3*np.max(np.abs(ed))
    e = TaskKondoSpectrum(sc, 0, nkry=60, broadening=G0).e
    assert np.min(np.abs(e[1:])) == pytest.approx(b, rel=1e-2)


@pytest.mark.skipif(not cppext.available(3), reason="v3 extension not compiled")
def test_the_doublet_of_an_mpo_hamiltonian():
    """H set as an MPO has no terms to measure its variance from"""
    sc = odd_chain(3)
    eV = np.array([0., 1e-3])
    _, ed = sc.get_kondo_spectrum(eV, mode="ED", **KW)
    wf, sigma = sc.get_gs(), energy_spread(sc)
    sc.set_hamiltonian(sc.toMPO(sc.hamiltonian))
    sc.set_gs(wf) # the same state, measured by the other route
    assert energy_spread(sc) == pytest.approx(sigma, rel=1e-3)
    _, tk = sc.get_kondo_spectrum(eV, mode="DMRG", submode="TASK", nkry=60, **KW)
    assert np.max(np.abs(tk - ed)) < 5e-3*np.max(ed)


@pytest.mark.parametrize("e1,sigma,n_gs,split,zero,warns", [
    (5e-4, 1e-2, 1, None, True, False),  # below sigma^2/gap: the partner
    (3e-3, 1e-2, 1, None, False, True),  # below sigma only: not decided
    (3e-3, 1e-2, 2, 0., True, False),    # the same, declared degenerate
    (3e-3, 1e-2, 2, 3e-3, False, True),  # its members are split as well
    (3e-3, 1e-4, 2, 0., False, True),    # degenerate members, pole far off
    (3e-3, 1e-4, 2, 3e-3, False, False), # a splitting that both see
    (3e-3, 1e-4, 1, None, False, False)]) # a resolved splitting
def test_which_poles_are_partners(monkeypatch, e1, sigma, n_gs, split, zero,
                                  warns):
    """The decision on a synthetic spectrum with the next level at 1"""
    from dmrgpy import taskdmrg
    M = np.array([[0.5, 0.4, 0.2], [0.4, -0.5, 0.1], [0.2, 0.1, 0.3]],
                 dtype=complex)
    monkeypatch.setattr(taskdmrg, "session_spectrum",
                        lambda chain, ops, nkry, **kw: (
                            np.array([0., e1, 1.]), [M, 0*M, M], 10,
                            np.zeros(3), 0.0))
    sc = spinchain.Spin_Chain(["S=1/2"]*3, itensor_version="python")
    sc.set_hamiltonian(sum(sc.Sz[i]*sc.Sz[i+1] + sc.Sx[i] for i in range(2)))
    monkeypatch.setattr(sc, "gs_energy_fluctuation", lambda **kw: sigma)
    ks = TaskKondoSpectrum(sc, 0, nkry=5, broadening=0.05, n_gs=n_gs,
                           member_split=split)
    assert ks.e[1] == (0. if zero else e1) and ks.e[2] == 1.
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        ks.warn_unresolved(np.array([-0.1, 0., 0.1]))
        assert bool(w) == warns
        del w[:]
        ks.warn_unresolved(np.array([-0.1, 0.1])) # no bias below the pole
        assert not w


def small_chain(n, field):
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = 0
    for i in range(n - 1):
        J = 1e-3*(1. + 0.3*np.cos(i))
        h = h + J*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1])
    for i in range(n):
        h = h + 2e-4*sc.Sz[i]
        if field == "xz": h = h + 1e-4*np.cos(i)*sc.Sx[i]
    sc.set_hamiltonian(h)
    return sc


@pytest.mark.parametrize("field", ["z", "xz"]) # blocks of H, and none
@pytest.mark.parametrize("T", [0., 2.])
def test_sums_over_the_distinct_biases(field, T):
    """Symmetric to rounding only, with repeated, unsorted and unpaired
    biases as well"""
    eV = np.concatenate([np.linspace(-4e-3, 4e-3, 21), [1.1e-3, -4e-3, 2.3e-3]])
    assert len(conductance.distinct_energies(np.abs(eV))[0]) == 13
    ks = KondoSpectrum(small_chain(5, field), 0, T)
    kw = dict(omega0=20e-3, Gamma0=G0)
    second = conductance.second_order_dIdV(ks, eV, U=0.3)
    third = (conductance.third_order_kondo_dIdV(ks, eV, -0.08, **kw)
             + conductance.third_order_potential_dIdV(ks, eV, -0.08, 0.3, **kw))
    for order, ref in ((2, second), (3, second + third)):
        got = conductance.folded_dIdV(ks, eV, -0.08, U=0.3, order=order, **kw)
        assert np.max(np.abs(got - ref)) < 1e-12*np.max(np.abs(ref))


def test_leading_log_flow_over_the_distinct_energies(monkeypatch):
    eV = np.linspace(-4e-3, 4e-3, 21)
    ks = KondoSpectrum(small_chain(4, "z"), 0, 0.)
    kw = dict(U=0.2, omega0=20e-3, Gamma0=G0)
    got = leadinglog.leading_log_dIdV(ks, eV, -0.05, **kw)
    monkeypatch.setattr(leadinglog, "distinct_energies",
                        lambda x: (x, np.arange(len(x)))) # every energy
    ref = leadinglog.leading_log_dIdV(ks, eV, -0.05, **kw)
    assert np.all(np.isfinite(ref))
    assert np.max(np.abs(got - ref)) < 1e-9*np.max(np.abs(ref))


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("levels", [1, 2])
def test_screening_by_one_sweep(version, levels, monkeypatch):
    """M_n in a field, against the vev of every orbital on the same state"""
    ed, tD, n = (-0.4, 0.3, 6) if levels == 1 else ([-0.5, -0.4], [0.3, 0.2], 3)
    fc = wilsonchain.anderson_chain(n, ed=ed, U=1.0, tD=tD, Lambda=3.0, B=0.05,
                                    itensor_version=version)
    fc.maxm, fc.nsweeps = 30, 8
    fc.get_gs()
    flat = lambda r: np.concatenate([np.ravel(m) for m in np.atleast_2d(r["M_n"])])
    got = flat(fc.get_kondo_screening())
    monkeypatch.setattr(correlator, "ONE_SWEEP", False)
    ref = flat(fc.get_kondo_screening())
    assert np.max(np.abs(ref)) > 1e-2
    assert np.max(np.abs(got - ref)) < 1e-10
