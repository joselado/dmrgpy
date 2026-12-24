"""vev of an operator on a few sites on itensor_version="python", read from
the overlap environments of the state (pyitensor/localvev.py), against ED and
against <psi|O|psi> with the MPO of O."""

import numpy as np
import pytest

from dmrgpy import fermionchain, spinchain
from dmrgpy.multioperator import obj2MO


def _spins(n=8):
    """A chain with a complex ground state and no degenerate level"""
    sc = spinchain.Spin_Chain(["1/2"]*n, itensor_version="python")
    h = sum(sc.SS(i, i+1) for i in range(n-1))
    h = h + 0.4*sum(sc.Sx[i]*sc.Sy[i+1] - sc.Sy[i]*sc.Sx[i+1]
                    for i in range(n-1))
    h = h + sum(0.3*np.cos(1.7*i)*sc.Sy[i] + 0.2*np.sin(i)*sc.Sz[i]
                for i in range(n))
    sc.set_hamiltonian(h)
    sc.maxm = 40
    return sc


def _fermions(n=6):
    fc = fermionchain.Spinful_Fermionic_Chain(n, itensor_version="python")
    h = 0
    for i in range(n-1):
        for Cd, C in ((fc.Cdagup, fc.Cup), (fc.Cdagdn, fc.Cdn)):
            h = h + np.exp(0.3j)*Cd[i]*C[i+1] + np.exp(-0.3j)*Cd[i+1]*C[i]
    for i in range(n):
        h = h + 2*(fc.Nup[i]-.5)*(fc.Ndn[i]-.5) + 0.3*(-1)**i*fc.Nup[i]
        h = h + 0.05*i*fc.Ndn[i]
    fc.set_hamiltonian(h)
    fc.maxm = 64
    return fc


def test_spin_operators_against_ed():
    sc = _spins()
    ops = [sc.Sx[0], sc.Sy[3], sc.Sz[7], sc.Sx[1]*sc.Sy[6],
           sc.Sy[2]*sc.Sx[2], sc.Sy[2]*sc.Sy[3],
           sc.Sx[0]*sc.Sz[4]*sc.Sy[7], 0.3 + 1j*sc.Sz[4] - 2*sc.Sx[5],
           sc.SS(6, 1)]
    for O in ops:
        assert sc.vev(O) == pytest.approx(sc.vev(O, mode="ED"), abs=1e-6)


def test_strings_against_ed():
    fc = _fermions()
    for i, j in ((0, 5), (4, 1), (2, 3), (3, 3)):
        for O in (fc.Cdagup[i]*fc.Cup[j], fc.Cdagdn[i]*fc.Cdn[j],
                  fc.Nup[i]*fc.Ndn[j],
                  fc.Cdagup[i]*fc.Cup[j]*fc.Cdagdn[j]*fc.Cdn[i]):
            assert fc.vev(O) == pytest.approx(fc.vev(O, mode="ED"), abs=1e-6)


def test_states_in_turn_and_a_sector():
    """The environments kept from one state are not read for another one,
    also not for a state that shares most of its tensors"""
    sc = _spins()
    gs = sc.get_gs()
    other = sc.random_mps()
    ops = [sc.Sz[4], sc.Sx[2]*sc.Sy[5], sc.Sy[0], sc.Sy[7]]
    ses = sc._session
    for O in ops + ops[::-1]:
        for wf in (gs, other, sc.Sx[3]*gs, gs*(2.0-1.0j)):
            want = ses.overlap_aMb(wf.cpp_handle, obj2MO(O).to_terms(),
                                   wf.cpp_handle)/ses.overlap(
                                       wf.cpp_handle, wf.cpp_handle)
            got = ses.vev(obj2MO(O).to_terms(), wf.cpp_handle)
            assert got == pytest.approx(want, abs=1e-11)
    n = 10
    sc = spinchain.Spin_Chain(["1/2"]*n, itensor_version="python")
    sc.set_hamiltonian(sum(sc.SS(i, i+1) for i in range(n-1)))
    e = sc.gs_energy(mode="ED")
    sc.set_conserved_sector(Sz=0)
    bonds = [sc.vev(sc.Sz[i]*sc.Sz[i+1]) for i in range(n-1)]
    assert 3*sum(bonds) == pytest.approx(e, abs=1e-7)
