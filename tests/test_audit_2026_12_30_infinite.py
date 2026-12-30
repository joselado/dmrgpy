"""Infinite chains: the time step of the window follows the energies of H."""
import warnings

import numpy as np
import pytest

from dmrgpy import infinitechain
from test_holes_2026_12_25_infnh import VERSIONS

V3 = VERSIONS[1].marks


# -- the time step of the window --------------------------------------------

def _empty_band(s, version, method):
    """One electron on an empty chain, with the hopping in units of s, and its
    band E(k)."""
    ic = infinitechain.Infinite_Many_Body_Chain([0], itensor_version=version)
    ic.maxm, ic.gs_method = 2, method
    g = ic.get_operator
    h = 3.0 * g("N", 0)
    for r, t in ((1, -0.6), (2, 0.25)):
        h = h + t * (g("Cdag", 0) * g("C", 0, r) + g("Cdag", 0, r) * g("C", 0))
    ic.set_hamiltonian(s * h)
    return ic, lambda k: s * (3 - 1.2 * np.cos(k) + 0.5 * np.cos(2 * k))


@pytest.mark.parametrize("version,method", [("python", "vumps")] + [
    pytest.param(3, "idmrg", marks=V3)])
def test_the_spectrum_does_not_depend_on_the_units(version, method):
    """The added electron is one line at E(k), also where E(k) is far above
    pi/0.1, and at the frequencies far above the line."""
    s = 16.0
    ic, E = _empty_band(s, version, method)
    ks, es, delta = np.array([0.4, 2.0]), s * np.linspace(0, 12, 41), 1.5 * s
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        S = ic.td_dynamical_correlator(
            "C", 0, "Cdag", 22, delta=delta, ks=ks, es=es,
            x_values=range(-10, 11), maxdim=6)[2]
    exact = delta / np.pi / ((es[None] - E(ks)[:, None])**2 + delta**2)
    assert np.abs(S.real - exact).max() < 0.02 * exact.max()
    with pytest.warns(RuntimeWarning, match="dt"): # the lines are folded
        ic.td_dynamical_correlator("C", 0, "Cdag", 22, delta=delta, ks=ks,
                                   es=es, x_values=range(-10, 11), maxdim=6,
                                   dt=0.1)
