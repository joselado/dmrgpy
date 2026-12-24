"""The charge-block routes against the dense ones and ED, on the inputs where
a review of 2026-12-24 found them wrong with no warning."""
import numpy as np
import pytest

from dmrgpy import fermionchain, mixedchain, spinchain
from dmrgpy.timedependent import evolve_and_measure
from dmrgpy.pyitensor import blockresolvent, blocks, qndmrg, qntdvp


def test_correction_vector_of_an_electron_coupled_to_spins():
    """H conserves N_f only, so S^- on a spin moves no charge that is seen,
    and Cdagup Cdn S^- looked like a first-neighbor hopping: 0.71 of the
    peak off."""
    c = mixedchain.Mixed_Spin_Fermion_Chain(["F"] + ["1/2"]*4,
                                            itensor_version="python")
    h = sum(c.SS(i, i + 1) for i in range(4))
    h = h + 2*c.Nup[0]*c.Ndn[0] - 0.7*c.Ntot[0]
    c.set_hamiltonian(h + sum(0.1*(i + 1)*c.Sz[i] for i in range(5)))
    c.maxm = c.cvm_maxm = 40
    B = c.Sx[0] + 1j*c.Sy[0]
    kw = dict(name=(B.get_dagger(), B), es=np.array([0.5, 1.0, 2.0]),
              delta=0.2)
    y = c.get_dynamical_correlator(submode="CVM_explicit", **kw)[1]
    ref = c.get_dynamical_correlator(mode="ED", submode="INV", **kw)[1]
    assert np.max(np.abs(y - ref)) < 1e-6*np.max(np.abs(ref))


def _spins(n=12):
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    c.maxm = 40
    c.set_hamiltonian(sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1]
                          + c.Sz[i]*c.Sz[i+1] for i in range(n-1))
                      + sum(0.4*(-1)**i*c.Sz[i] for i in range(n)))
    return c


def test_response_to_a_weak_kick(monkeypatch):
    """<S^y(t)> after (1 - 2i eps S^x)|GS> is linear in the part of the state
    outside its charge, whose weight is 1e-11: it was cut, and the response
    was exactly zero."""
    monkeypatch.setattr(qntdvp, "ENABLED", "always")
    c = _spins()
    gs = c.get_gs()
    eps = 5e-6
    wf = gs + (-2j*eps)*(c.Sx[4]*gs)
    out = {}
    for on in ("always", False):
        monkeypatch.setattr(qntdvp, "ENABLED", on)
        out[on] = np.real(evolve_and_measure(c, operator=c.Sy[4], wf=wf,
                                             nt=8, dt=0.2)[1])/eps
    assert np.max(np.abs(out[False])) > 0.05
    assert np.max(np.abs(out["always"] - out[False])) < 1e-3


def test_correction_vector_of_a_small_part(monkeypatch):
    """The pair (S^-, S^z + eps S^+) reads the part eps S^+ only."""
    c = _spins()
    eps = 3e-6
    sp = c.Sx[3] + 1j*c.Sy[3]
    kw = dict(name=(sp.get_dagger(), c.Sz[3] + eps*sp), es=np.array([1.0]),
              delta=0.3, submode="CVM_explicit")
    out = []
    for on in ("always", False):
        monkeypatch.setattr(blockresolvent, "ENABLED", on)
        out.append(c.get_dynamical_correlator(**kw)[1][0]/eps)
    assert abs(out[1]) > 0.05
    assert abs(out[0] - out[1]) < 1e-3


def test_a_weak_first_neighbor_term_opens_no_charge():
    """The late sweeps of a ground state run on blocks only when first
    neighbors move the charge with a strength comparable to that of the
    longer terms: with 1e-10 they ended 5e-5 too high at 30 sites."""
    def opened(t1):
        c = fermionchain.Fermionic_Chain(8, itensor_version="python")
        h = 0
        for d, t in ((1, t1), (2, 1.0)):
            for i in range(8 - d):
                h = h + t*(c.Cdag[i]*c.C[i+d] + c.Cdag[i+d]*c.C[i])
        s = c._session.sites
        keys = blocks.candidate_charges(s)["Nf"]
        return blocks.sweeps_open_charges(s, h.to_terms(), keys)
    assert opened(1.0) and not opened(0.1) and not opened(1e-10)
    assert qndmrg.PLAIN
