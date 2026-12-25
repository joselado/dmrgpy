"""Levels of a sector where H conserves one more charge than the sector fixes,
and the charge gap of a ground level that holds N and N+2 electrons."""
import itertools

import numpy as np
import pytest

from dmrgpy import cppext
from dmrgpy.fermionchain import Spinful_Fermionic_Chain
from dmrgpy.mixedchain import Mixed_Spin_Fermion_Chain

V3 = pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))


@pytest.mark.parametrize("version", ["python", V3])
def test_levels_of_moments_with_empty_orbitals_between(version):
    """Three spins 1/2 in fields, at Nf=0: the levels are the sums of
    +-b/2, and the S^z of each spin is conserved."""
    b = [1.5551140679, 0.0072215625, -0.7976142893]
    exact = sorted(np.dot(s, b)/2 for s in itertools.product([1, -1], repeat=3))
    for seed in range(4):
        np.random.seed(seed)
        c = Mixed_Spin_Fermion_Chain(["1/2", "F", "1/2", "F", "1/2"],
                                     itensor_version=version)
        h = sum(x*c.Sz[i] for i, x in zip((0, 2, 4), b))
        for d, a in ((c.Cdagup, c.Cup), (c.Cdagdn, c.Cdn)):
            h = h + 0.5*(d[1]*a[3] + d[3]*a[1])
        c.set_hamiltonian(h + 5.*(c.Nup[1]*c.Ndn[1] + c.Nup[3]*c.Ndn[3]))
        c.set_conserved_sector(Nf=0)
        assert c.get_excited(n=4) == pytest.approx(exact[:4], abs=1e-6)


@pytest.mark.parametrize("n,purify", [(3, True), (6, False)])
def test_levels_of_a_small_sector(n, purify):
    """An orbital, a spin 3/2 and a spin 1 at Sz=0, 6 states. The solves of
    the last states left the sector."""
    for seed in range(5):
        np.random.seed(seed)
        c = Mixed_Spin_Fermion_Chain(["F", "3/2", "1"],
                                     itensor_version="python")
        h = c.Sx[0]*c.Sx[2] + c.Sy[0]*c.Sy[2]
        h = h + 0.6*(c.Sx[1]*c.Sx[2] + c.Sy[1]*c.Sy[2]) + 1.3*c.Sz[1]*c.Sz[2]
        h = h + 0.3*c.Nup[0]*c.Ndn[0] - 0.9*c.Nup[0] + 0.5*c.Ndn[0]
        c.set_hamiltonian(h + 0.9*c.Sz[1] - 2.0*c.Sz[2])
        c.set_conserved_sector(Sz=0)
        exact = c.get_excited(n=n, mode="ED")
        assert np.sort(c.get_excited(n=n, purify=purify)) == pytest.approx(
            exact, abs=1e-6)


def _attractive(version, **sector):
    """Three sites at half filling: E0(2) = E0(4) by the particle-hole
    symmetry, and E0(3) is above."""
    c = Spinful_Fermionic_Chain(3, itensor_version=version)
    h = 0
    for i in range(2):
        for d, a in ((c.Cdagup, c.Cup), (c.Cdagdn, c.Cdn)):
            h = h - (d[i]*a[i + 1] + d[i + 1]*a[i])
    c.set_hamiltonian(h - 3.*sum(
        (c.Nup[i] - 0.5)*(c.Ndn[i] - 0.5) for i in range(3)))
    if sector:
        c.set_conserved_sector(**sector)
    return c


@pytest.mark.parametrize("sector", [{}, {"Sz": 0}], ids=["penalty", "Sz"])
@pytest.mark.parametrize("version", ["python", V3])
def test_charge_gap_of_a_level_with_two_pair_numbers(version, sector):
    """One electron more is E0(3)-E0(2), and one less E0(3)-E0(4)."""
    e = [_attractive(version, Nf=n).gs_energy(mode="ED") for n in (2, 3, 4)]
    assert e[0] == pytest.approx(e[2], abs=1e-8)
    for seed, d in itertools.product(range(3), (1, -1)):
        np.random.seed(seed)
        c = _attractive(version, **sector)
        assert c.get_charge_gap(d=d) == pytest.approx(e[1] - e[0], abs=1e-6)
