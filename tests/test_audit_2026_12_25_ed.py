"""submode="ED" at T=0 on ED: a degenerate ground level in a conserved
sector, and a space above the dense limit whose symmetry blocks are small,
against Lehmann sums of dense matrices."""
import numpy as np
import pytest

from dmrgpy import fermionchain, spinchain
from dmrgpy.algebra import algebra

ES, DELTA = np.linspace(-3, 6, 40), 0.1


def _dense(c, op):
    return np.asarray(c.get_ED_obj().MO2matrix(op).todense())


def _average(H, A, B, sel):
    """The average over the ground level of H on the basis states sel, with
    every final state of the whole space"""
    e, v = np.linalg.eigh(H[np.ix_(sel, sel)])
    em, w = np.linalg.eigh(H)
    level = np.flatnonzero(e - e[0] < 1e-8)
    y = 0.
    for k in level:
        u = np.zeros(len(H), dtype=complex)
        u[sel] = v[:, k]
        m = (u.conj()@A@w)*(w.conj().T@(B@u))
        y = y + (DELTA/np.pi/((ES[:, None] - em + e[0])**2 + DELTA**2))@m
    return y/len(level), len(level)


@pytest.mark.parametrize("flux", [0., 0.7])
def test_ground_level_of_a_sector_is_averaged(flux):
    """Two particles on a ring of six sites: k and -k without a flux, one
    state with it. The constant in H leaves the curve, and the sector is not
    the one of the global ground state."""
    n = 6
    c = fermionchain.Fermionic_Chain(n, itensor_version="python")
    t = np.exp(1j*flux/n)
    c.set_hamiltonian(sum(-t*c.Cdag[i]*c.C[(i+1) % n]
                          - np.conj(t)*c.Cdag[(i+1) % n]*c.C[i]
                          + c.N[i]*c.N[(i+1) % n] - 0.8*c.N[i]
                          for i in range(n)) + 7.)
    H = _dense(c, c.hamiltonian)
    N = np.real(np.diag(_dense(c, sum(c.N))))
    sel = np.flatnonzero(abs(N - 2) < 1e-9)
    pairs = [(c.C[0], c.Cdag[0]), (c.C[2], c.Cdag[2]), (c.Cdag[1], c.C[3])]
    exact = [_average(H, _dense(c, A), _dense(c, B), sel) for A, B in pairs]
    c.set_conserved_sector(Nf=2)
    for pair, (y, members) in zip(pairs, exact):
        assert members == (2 if flux == 0. else 1)
        x = c.get_dynamical_correlator(mode="ED", submode="ED", name=pair,
                                       es=ES, delta=DELTA)[1]
        assert np.max(np.abs(x - y)) < 1e-9*np.max(np.abs(y))
        # the same average over the states given one by one
        ws = c.get_excited_states(n=members, mode="ED")[1]
        x = np.mean([c.get_dynamical_correlator(
            mode="ED", submode="ED", name=pair, es=ES, delta=DELTA, wf0=w)[1]
            for w in ws], axis=0)
        assert np.max(np.abs(x - y)) < 1e-9*np.max(np.abs(y))


def test_ground_level_of_a_spinon_chain_is_averaged():
    """Three spins 1/2 written with fermions, whose ground level is a
    doublet, against the same model on spins"""
    y = []
    for c in (fermionchain.Spinon_Chain(3), spinchain.Spin_Chain(["1/2"]*3)):
        c.set_hamiltonian(sum(S[i]*S[i+1] for S in (c.Sx, c.Sy, c.Sz)
                              for i in range(2)))
        pair = (c.Sx[0] - 1j*c.Sy[0], c.Sx[0] + 1j*c.Sy[0])
        y.append(c.get_dynamical_correlator(mode="ED", submode="ED", name=pair,
                                            es=ES, delta=DELTA)[1])
    assert np.max(np.abs(y[0] - y[1])) < 1e-9*np.max(np.abs(y[1]))


def test_the_limit_of_states_is_on_the_symmetry_blocks(monkeypatch):
    """A chain of 8 spins has 256 states and Sz blocks of at most 70"""
    c = spinchain.Spin_Chain(["1/2"]*8, itensor_version="python")
    c.set_hamiltonian(sum(c.SS(i, i+1) for i in range(7)) + 0.1*sum(c.Sz))
    pair = (c.Sx[3] - 1j*c.Sy[3], c.Sx[3] + 1j*c.Sy[3])
    H = _dense(c, c.hamiltonian)
    y, _ = _average(H, _dense(c, pair[0]), _dense(c, pair[1]),
                    np.arange(len(H)))
    monkeypatch.setattr(algebra, "maxsize", 100)
    wf = c.get_gs(mode="ED")
    for state in (None, wf): # the solved level, and one given state
        x = c.get_dynamical_correlator(mode="ED", submode="ED", name=pair,
                                       es=ES, delta=DELTA, wf0=state)[1]
        assert np.max(np.abs(x - y)) < 1e-9*np.max(np.abs(y))


def test_distribution_in_a_sector_with_one_state():
    """The largest total Sz holds one state, where Sz_0 is 1/2"""
    sc = spinchain.Spin_Chain(["S=1/2"]*3)
    sc.set_hamiltonian(sc.Sz[0]*sc.Sz[1] + sc.Sz[1]*sc.Sz[2])
    sc.set_conserved_sector(Sz=3)
    x, y = sc.get_distribution(X=sc.Sz[0], mode="ED", delta=0.05)
    assert np.trapezoid(y.real, x) == pytest.approx(1.0, abs=1e-3)
    assert x[np.argmax(y.real)] == pytest.approx(0.5, abs=0.02)
