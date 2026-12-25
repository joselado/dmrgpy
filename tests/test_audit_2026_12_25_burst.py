"""Regressions of the last round of the 2026-12-25 hole hunt
(docs/audit_2026_12_25_hole_hunt.md)."""
import pytest

from dmrgpy import bosonchain


@pytest.mark.parametrize("version", [3, "python"])
@pytest.mark.parametrize("maxnb", [[2, 1, 2], [3, 2, 1]])
def test_boson_site_of_one_level(version, maxnb):
    """A site that holds no boson cuts the hopping, as on ED"""
    bc = bosonchain.Bosonic_Chain(3, maxnb=maxnb, itensor_version=version)
    h = sum((-1.3 - 0.1*i)*bc.N[i] for i in range(3))
    for i in range(2):
        h = h + bc.Adag[i]*bc.A[i+1] + bc.Adag[i+1]*bc.A[i]
    bc.set_hamiltonian(h)
    assert bc.gs_energy() == pytest.approx(bc.gs_energy(mode="ED"), abs=1e-8)
    assert abs(bc.vev(bc.A[maxnb.index(1)])) < 1e-12
