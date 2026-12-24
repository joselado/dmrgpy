"""get_krylov_spectrum in a conserved sector against ED restricted to it."""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]


def _spins(v):
    c = spinchain.Spin_Chain(["S=1/2"]*8, itensor_version=v)
    h = sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1] + 0.7*c.Sz[i]*c.Sz[i+1]
            for i in range(7)) + 0.3*c.Sz[2]
    return c, h, dict(Sz=4)


def _fermions(v):
    """At one particle, where the ground state of H holds four: the rounding
    outside of the sector grows in the evolution"""
    c = fermionchain.Fermionic_Chain(8, itensor_version=v)
    h = sum(-1*(c.Cdag[i]*c.C[i+1] + c.Cdag[i+1]*c.C[i])
            + 0.5*c.N[i]*c.N[i+1] for i in range(7)) + 0.2*c.N[1]
    return c, h - 3.0*sum(c.N), dict(Nf=1)


def _nonhermitian(v):
    c = fermionchain.Fermionic_Chain(8, itensor_version=v)
    h = sum(-1.2*c.Cdag[i]*c.C[i+1] - 0.8*c.Cdag[i+1]*c.C[i]
            + c.N[i]*c.N[i+1] for i in range(7))
    return c, h + 0.2j*c.N[3] - 0.5*c.N[0], dict(Nf=3)


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("model", [_spins, _fermions, _nonhermitian])
def test_levels_are_those_of_the_sector(model, version):
    c, h, sector = model(version)
    c.maxm = 40
    c.set_hamiltonian(h)
    c.set_conserved_sector(**sector)
    exact = c.get_krylov_spectrum(mode="ED")[0]
    ev, res, obs = c.get_krylov_spectrum()
    assert ev[:2] == pytest.approx(exact[:2], abs=2e-4)
    (name, q), = sector.items()
    Q = c.get_sector_charge_operators()[name]
    assert obs(Q, 0) == pytest.approx(q, abs=1e-6)


def test_a_generator_that_leaves_the_sector_is_refused():
    c, h, sector = _spins("python")
    c.set_hamiltonian(h)
    c.set_conserved_sector(**sector)
    with pytest.raises(ValueError):
        c.get_krylov_spectrum(-1*(h + c.Sx[0]))
