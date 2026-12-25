"""Levels of a sector where H conserves one more charge than the sector fixes."""
import itertools

import numpy as np
import pytest

from dmrgpy import cppext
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
