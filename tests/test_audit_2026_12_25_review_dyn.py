"""Regressions of the review of the dynamics of 2026-12-25: the total time of
the window of get_distribution."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, spinchain

V3 = pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="v3 extension not built"))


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
