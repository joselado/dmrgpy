"""The excited levels of a sector whose H conserves a further charge."""
import numpy as np
import pytest
from dmrgpy import bosonchain, cppext, fermionchain

VERSIONS = [pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="no v3 extension")), "python"]


def _bosons(version):
    # no term joins the sites 0, 1 with the sites 2, 3, 4
    dims = [2, 5, 2, 4, 4]
    bc = bosonchain.Bosonic_Chain(5, maxnb=dims, itensor_version=version)
    h = 0
    for i, t in ((0, 1.6), (2, 0.5), (3, 0.6)):
        h = h - t * (bc.Adag[i] * bc.A[i + 1] + bc.Adag[i + 1] * bc.A[i])
        h = h + 0.3 * bc.N[i] * bc.N[i + 1]
    for i in range(5):
        h = h + 0.7 * bc.N[i] * bc.N[i] - 0.25 * i * bc.N[i]
    bc.set_hamiltonian(h)
    bc.set_conserved_sector(Nb=8)
    return bc


def _fermions(version):
    fc = fermionchain.Fermionic_Chain(8, itensor_version=version)
    h = 0
    for i in range(7):
        if i != 3:
            h = h - (fc.Cdag[i] * fc.C[i + 1] + fc.Cdag[i + 1] * fc.C[i])
            h = h + 0.5 * fc.N[i] * fc.N[i + 1]
    for i in range(8):
        h = h + 0.13 * i * fc.N[i]
    fc.set_hamiltonian(h)
    fc.set_conserved_sector(Nf=3)
    return fc


@pytest.mark.parametrize("build", [_bosons, _fermions])
@pytest.mark.parametrize("version", VERSIONS)
def test_levels_of_two_unconnected_groups(build, version):
    """The lowest levels have different numbers of particles in the two
    groups, and none of them is skipped."""
    exact = np.sort(np.real(build(version).get_excited(n=4, mode="ED")))
    for _ in range(3):
        c = build(version)
        c.maxm = 40
        levels = np.sort(np.real(c.get_excited(n=4, mode="DMRG")))
        assert levels == pytest.approx(exact, abs=1e-4)


@pytest.mark.parametrize("version", VERSIONS)
def test_non_hermitian_ground_state_of_two_unconnected_groups(version):
    """Open groups with hoppings a and b have the levels of the Hermitian
    chain with sqrt(ab). A pair in a wrong block has a residual of zero."""
    r = np.random.default_rng(3)
    ts, es = r.uniform(0.4, 1.2, 7), 0.5 * r.normal(size=8)

    def build(a, b):
        fc = fermionchain.Fermionic_Chain(8, itensor_version=version)
        h = 0
        for i in range(7):
            if i != 3:
                h = h - ts[i] * (a * fc.Cdag[i] * fc.C[i + 1]
                                 + b * fc.Cdag[i + 1] * fc.C[i])
                h = h + 0.5 * fc.N[i] * fc.N[i + 1]
        for i in range(8):
            h = h + es[i] * fc.N[i]
        fc.set_hamiltonian(h)
        fc.set_conserved_sector(Nf=3)
        fc.maxm = 30
        return fc

    exact = build(1.0, 1.0).gs_energy(mode="ED")
    for _ in range(3):
        e = build(1.25, 0.8).gs_energy(mode="DMRG")
        assert abs(e - exact) < 1e-5
