"""Regressions of the review of the dynamics of 2026-12-25: the total time of
the infinite-chain S(k,w) and the window of get_distribution."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, spinchain, timedependent

V3 = pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="v3 extension not built"))


def test_a_map_from_a_short_time_is_warned():
    """S(x,t) of a magnon with the band w(k) = 2 - 0.4 cos k: every line of
    S(k,w) has the height 1/(pi delta), and 1-e^{-delta T} of it when the
    evolution ends at T. delta T = 1 is the default of
    td_dynamical_correlator, and it was silent"""
    q = 2*np.pi*np.arange(12)/12
    xs, dt, delta = np.arange(12), 0.1, 0.05
    es, w = np.linspace(1, 3, 801), 2 - 0.4*np.cos(q)
    for nt, height, warned in ((200, 1 - np.exp(-1), 1), (1200, 1.0, 0)):
        ts = dt*np.arange(nt)
        S = np.exp(-1j*np.outer(ts, w)) @ np.exp(1j*np.outer(q, xs))/12
        with warnings.catch_warnings(record=True) as W:
            warnings.simplefilter("always")
            _, _, y = timedependent.sxt_to_skomega(ts, xs, S, dt, ks=q,
                                                   es=es, delta=delta)
        assert np.max(y.real, axis=1)*np.pi*delta == pytest.approx(
            np.full(12, height), abs=5e-3)
        assert np.sum(["too short" in str(x.message) for x in W]) == warned


@pytest.mark.parametrize("version", [V3, "python"])
def test_the_automatic_window_of_ed_is_known_to_dmrg(version):
    """scale="auto", the default of mode="ED", on DMRG: one line of weight 1
    at the value of X in a state polarized along z"""
    c = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version=version)
    c.set_hamiltonian(-1.0*sum(c.Sz))
    for mode in ("DMRG", "ED"):
        x, y = c.get_distribution(X=sum(c.Sz), mode=mode, scale="auto")
        assert np.trapezoid(y.real, x) == pytest.approx(1.0, abs=1e-2)
        assert x[np.argmax(y.real)] == pytest.approx(2.0, abs=0.05)
