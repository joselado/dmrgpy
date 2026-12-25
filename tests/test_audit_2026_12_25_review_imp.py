"""Open systems, 2026-12-25, second look: the steady state when a part of
the system has no decay."""
import warnings

import pytest

from dmrgpy import spinchain
from dmrgpy.algebra import algebra
from dmrgpy.lindblad import Lindblad_Chain


@pytest.mark.parametrize("nk", [2, 5])
def test_steady_state_next_to_spins_without_decay(monkeypatch, nk):
    """A spin that decays, and three coupled spins that no jump reaches,
    whose coherences never decay. The steady state is among the modes that
    the sparse route returns, however few"""
    n = 4
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    sc.set_hamiltonian(0.3*sc.Sz[0] + 0.3*sc.Sx[2] + sum(
        sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + 0.4*sc.Sz[i]*sc.Sz[i+1]
        for i in (1, 2)) + 0.21*sc.Sz[1] + 0.13*sc.Sz[3])
    monkeypatch.setattr(algebra, "maxsize", 10)
    sc.get_ED_obj()
    lc = Lindblad_Chain(sc, [0.6*(sc.Sx[0] - 1j*sc.Sy[0])])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore") # the steady state is not unique
        lam, _, obs = lc.get_spectrum(mode="ED", nk=nk)
    assert abs(lam[0]) < 1e-8
    assert obs(sc.Sz[0], 0) == pytest.approx(-0.5, abs=1e-8)
