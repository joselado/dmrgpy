"""Hole of the night of 2026-12-28 that the sweep of every public method
found (docs/compatibility_holes_2026_12_28.md)."""
import numpy as np
import pytest

from dmrgpy import cppext, spinchain

BACKENDS = [pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="requires mpscpp3")), "python"]


def _chain(version, mode):
    """Random XXZ chain in random fields along z, which conserves Sz"""
    rng = np.random.RandomState(3)
    sc = spinchain.Spin_Chain(["S=1/2"] * 5, itensor_version=version)
    h = 0
    for i in range(4):
        h = h + rng.uniform(.5, 1) * (sc.Sx[i] * sc.Sx[i + 1]
                                      + sc.Sy[i] * sc.Sy[i + 1])
        h = h + .4 * rng.uniform(.5, 1) * sc.Sz[i] * sc.Sz[i + 1]
    for i in range(5):
        h = h - .4 * rng.uniform(.5, 1) * sc.Sz[i]
    sc.set_hamiltonian(h)
    sc.maxm, sc.mode = 40, mode
    return sc


@pytest.mark.parametrize("version", BACKENDS)
def test_dependent_operators_have_no_couplings(version):
    """Two levels of a chain that conserves Sz fix a constant and one
    coupling. Two operators diagonal there are not told apart, so there is
    nothing to return, and one of them has the coupling of ED."""
    sc, ed = _chain(version, "DMRG"), _chain("python", "ED")
    for c in (sc, ed):
        with pytest.raises(ValueError):
            c.get_heff(n=2, operators=[c.Sz[0], c.Sz[4]])
    one = [c.get_heff(n=2, operators=[c.Sz[0]])[0] for c in (sc, ed)]
    assert one[0] == pytest.approx(one[1], abs=1e-6)
    assert abs(one[1]) > 0.1


@pytest.mark.parametrize("version", BACKENDS)
def test_a_solve_without_sweeps_is_refused(version):
    """As on julia_live (test_holes_2026_12_28_julia.py)"""
    sc = _chain(version, "DMRG")
    sc.nsweeps = 0
    with pytest.raises(ValueError):
        sc.gs_energy()
