"""submode="ED" at T=0 on ED, against Lehmann sums of dense matrices."""
import numpy as np

from dmrgpy import spinchain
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
