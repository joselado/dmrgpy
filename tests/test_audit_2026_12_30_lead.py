"""Holes of the core filled in the night of 2026-12-30."""
import pytest

from dmrgpy import spinchain


@pytest.mark.parametrize("version", ["python", 3])
def test_squares_of_the_spin_on_every_site(version):
    """Sx2, Sy2 and Sz2 of spins 1/2 to 5/2, in H and as observables"""
    c = spinchain.Spin_Chain(["S=1/2", "S=3/2", "S=5/2"],
                             itensor_version=version)
    op = c.get_operator
    h = sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1] + c.Sz[i]*c.Sz[i+1]
            for i in range(2))
    c.set_hamiltonian(h + 0.3*op("Sz2", 1) - 0.2*op("Sx2", 2)
                      + 0.1*op("Sy2", 0) + 0.4*c.Sz[0])
    c.nsweeps = 100    # the gap is 0.012
    assert c.gs_energy() == pytest.approx(c.gs_energy(mode="ED"), abs=1e-8)
    S = [0.5, 1.5, 2.5]
    for i in range(3):
        total = sum(c.vev(op(n, i)).real for n in ("Sx2", "Sy2", "Sz2"))
        assert total == pytest.approx(S[i]*(S[i] + 1), abs=1e-8)
