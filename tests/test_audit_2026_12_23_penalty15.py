"""The charge penalty of a sector on "python" against the range of H."""
import warnings

import numpy as np
import pytest
from dmrgpy import bosonchain, spinchain


def _attractive_bosons():
    # one more boson lowers the energy, by up to 25 for N^2 at five bosons
    bc = bosonchain.Bosonic_Chain(4, maxnb=[5] * 4, itensor_version="python")
    h = 0
    for i in range(3):
        h = h - 0.2 * (bc.Adag[i] * bc.A[i + 1] + bc.Adag[i + 1] * bc.A[i])
    for i in range(4):
        h = h - bc.N[i] * bc.N[i]
    bc.set_hamiltonian(h)
    bc.set_conserved_sector(Nb=2)
    return bc


def _easy_axis_spins():
    sc = spinchain.Spin_Chain(["S=2"] * 4, itensor_version="python")
    h = 0
    for i in range(3):
        h = h - (sc.Sz[i] * sc.Sz[i + 1] + 0.3 * (
            sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]))
    for i in range(4):
        h = h - sc.Sz[i] * sc.Sz[i]
    sc.set_hamiltonian(h)
    sc.set_conserved_sector(Sz=0)
    return sc


@pytest.mark.parametrize("build", [_attractive_bosons, _easy_axis_spins])
def test_levels_of_a_sector_that_h_disfavours(build):
    c = build()
    c.maxm = 30
    exact = np.sort(c.get_excited(n=4, mode="ED").real)
    levels = np.sort(np.real(c.get_excited(n=4, mode="DMRG")))
    assert levels == pytest.approx(exact, abs=1e-4)


@pytest.mark.parametrize("method", ["TWO_SITE", "CBE"])
def test_a_wrong_pattern_of_domains_is_solved_again(method):
    """The product state of two domains is below the state where the sweeps
    stop in many draws."""
    for _ in range(5):
        c = _easy_axis_spins()
        c.maxm = 30
        c.dmrg_method = method
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            e = c.gs_energy(mode="DMRG")
        assert e == pytest.approx(c.gs_energy(mode="ED"), abs=1e-6)


def test_upper_band_edge_of_a_boson_sector():
    """The window of KPM: its edge is a level of the sector, not cut short by
    the penalty."""
    bc = bosonchain.Bosonic_Chain(4, maxnb=[7] * 4, itensor_version="python")
    h = 0
    for i in range(3):
        h = h - (bc.Adag[i] * bc.A[i + 1] + bc.Adag[i + 1] * bc.A[i])
    for i in range(4):
        h = h - 0.5 * bc.N[i] * bc.N[i] + 0.2 * i * bc.N[i]
    bc.set_hamiltonian(h)
    bc.set_conserved_sector(Nb=4)
    e0 = bc.gs_energy(mode="ED")
    bc.gs_energy(mode="DMRG")
    top = bc._session._maximum_energy()
    bc.set_hamiltonian(-1 * h)
    exact = -bc.gs_energy(mode="ED")
    assert abs(top - exact) < 0.02 * (exact - e0)


def test_every_level_of_a_boson_sector():
    r = np.random.default_rng(24)
    bc = bosonchain.Bosonic_Chain(3, maxnb=[3, 5, 3], itensor_version="python")
    h = 0
    for i in range(3):
        h = h + r.normal() * bc.N[i] - bc.N[i] * bc.N[i]
        for j in range(i):
            h = h + r.normal() * (bc.Adag[i] * bc.A[j] + bc.Adag[j] * bc.A[i])
    bc.set_hamiltonian(h)
    bc.maxm = 30
    bc.set_conserved_sector(Nb=2)
    exact = np.sort(bc.get_excited(n=5, mode="ED").real)
    levels = np.sort(np.real(bc.get_excited(n=5, mode="DMRG")))
    assert levels == pytest.approx(exact, abs=1e-4)


def test_upper_band_edge_of_an_easy_axis_antiferromagnet():
    """-H is the ferromagnet, whose sweeps stop with the domains in wrong
    places; the edge was short by more than the margin of the KPM window."""
    top = -_easy_axis_spins().gs_energy(mode="ED")
    for _ in range(4):
        c = _easy_axis_spins()
        h = -1 * c.hamiltonian
        c.set_hamiltonian(h)
        c.maxm = 30
        width = top - c.gs_energy(mode="DMRG")
        assert abs(c._session._maximum_energy() - top) < 0.02 * width
