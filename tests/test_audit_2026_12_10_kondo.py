"""Regressions of the hole hunt of 2026-12-10 over the Kondo machinery.

- ysr.get_stm_spectrum reads the mark of a set_gs() state only from a
  current ED object, so after restart() or set_hamiltonian() its first ED
  call averages the ground level again.
"""
import copy
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, kondocloud, kondoscreening, wilsonchain, ysr


def _backend(version):
    marks = ()
    if version in (2, 3):
        marks = pytest.mark.skipif(not cppext.available(version),
            reason="needs the compiled itensor_version=%d extension" % version)
    return pytest.param(version, id=str(version), marks=marks)


# --- ysr.get_stm_spectrum after set_gs and then a new Hamiltonian ---------

ES = np.linspace(-1.2, 1.2, 13)
STM = dict(mode="ED", submode="CVM", delta=0.06)


def _two_spins_on_metal():
    """A doubly degenerate ED ground level whose states give STM
    spectra up to 0.67 of the peak apart."""
    return ysr.spin_chain_on_metal(3, 2, site=[0, 2], Js=0.5, JK=2.0,
                                   Delta=0.3, Upen=6.0)


@pytest.fixture(scope="module")
def stm_reference():
    """The average over the level, and the states of the level whose own
    spectrum lies farthest from it. ED returns the level in any basis,
    and a spectrum is linear in the density matrix of the level, so of the
    six poles of its Bloch sphere one is at least 1/sqrt(3) of the largest
    distance away."""
    fc = _two_spins_on_metal()
    imp = fc.impurities[0]
    m0, m1 = ysr._ed_ground_level(fc)
    def alone(wf):
        c = copy.deepcopy(fc)
        c.set_gs(wf)
        return ysr.get_stm_spectrum(c, ES, imp=imp, ground_level=False, **STM)[1]
    avg = 0.5*(alone(m0) + alone(m1))
    peak = np.max(np.abs(avg))
    poles = [m0, m1, m0 + m1, m0 - m1, m0 + 1j*m1, m0 - 1j*m1]
    off = [np.max(np.abs(alone(wf) - avg)) for wf in poles]
    order = np.argsort(off)[::-1]
    assert off[order[0]] > 0.1*peak
    return fc, imp, [poles[order[0]], poles[order[1]]], avg, peak


@pytest.mark.parametrize("how", ["restart", "set_hamiltonian",
                                 "set_hamiltonian_warm"])
def test_stm_spectrum_averages_the_level_after_a_new_hamiltonian(stm_reference, how):
    fc, imp, members, avg, peak = stm_reference
    for wf in members: # the stale mark of either member
        c = copy.deepcopy(fc)
        c.set_gs(wf)
        if how == "restart":
            c.restart()
        elif how == "set_hamiltonian":
            c.set_hamiltonian(c.hamiltonian)
        else:
            c.set_hamiltonian(c.hamiltonian, restart=False)
        first = ysr.get_stm_spectrum(c, ES, imp=imp, **STM)[1]
        assert np.max(np.abs(first - avg)) < 1e-9*peak


def test_stm_spectrum_still_measures_a_state_set_on_the_current_hamiltonian(stm_reference):
    fc, imp, members, avg, peak = stm_reference
    c = copy.deepcopy(fc)
    c.set_gs(members[0])
    got = ysr.get_stm_spectrum(c, ES, imp=imp, **STM)[1]
    alone = ysr.get_stm_spectrum(c, ES, imp=imp, ground_level=False, **STM)[1]
    assert np.max(np.abs(got - alone)) < 1e-9*peak
    assert np.max(np.abs(got - avg)) > 0.1*peak


