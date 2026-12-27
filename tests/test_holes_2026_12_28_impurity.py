"""Impurities on metals and superconductors: the transverse anisotropy and
the Dzyaloshinskii-Moriya coupling of the builders of ysr, and what the exact
NRG answers with them, against dense matrices."""

import warnings

import numpy as np
import pytest

from dmrgpy import cppext, ysr
from dmrgpy.ysrtk import metalnrg

from test_holes_2026_12_25_imp import dense_resolvent, resolvent
from test_holes_2026_12_27_imp import BY_HAND, METAL, _dense_states

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")


def test_the_nrg_does_not_answer_for_another_hamiltonian():
    """A term added by hand is not in the record that the NRG reads"""
    fc = ysr.spin_chain_on_metal(2, 3, JK=0.4, Js=0.05, S=1, Lambda=4.0,
                                 itensor_version="python")
    fc.set_hamiltonian(fc.hamiltonian + 0.2*fc.Sz[0])
    for run in (lambda: ysr.get_spin_spectrum(fc, [0.01], nz=1, keep=100),
                lambda: ysr.get_impurity_thermodynamics(fc, [0.01], nz=1,
                                                        keep=100)):
        with pytest.raises(ValueError):
            run()


def test_the_nrg_of_a_short_chain():
    """The metal of the NRG is continued beyond the sites of fc, so dI/dV of
    a chain too short for a DMRG head is that of a longer one with it"""
    es = np.array([-0.1, 0.01, 0.05])
    kw = dict(J=0.5, Lambda=4.0, mesh="zp", itensor_version="python")
    long = ysr.kondo_chain(8, **kw)
    long.maxm, long.nsweeps = 40, 8
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        a = ysr.get_stm_spectrum(long, es, submode="NRG", keep=150)[1]
        b = ysr.get_stm_spectrum(ysr.kondo_chain(4, **kw), es, submode="NRG",
                                 keep=150)[1]
    assert b == pytest.approx(a, rel=0.05)
