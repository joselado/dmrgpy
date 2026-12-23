"""A solve in a conserved sector against the other blocks of a charge that
H conserves and the sector does not fix (groundstate.check_sector_blocks)."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain

BACKENDS = [pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="v3 extension not compiled")), "python"]


def _two_groups(iv, ta, tb, mua):
    """One particle on 8 sites: sites 0 to 3 with hopping ta and onsite
    energy mua, sites 4 to 7 with hopping tb, and no term between them."""
    fc = fermionchain.Fermionic_Chain(8, itensor_version=iv)
    h, m = 0, np.zeros((8, 8))
    for i in (0, 1, 2):
        h = h + ta*(fc.Cdag[i]*fc.C[i + 1] + fc.Cdag[i + 1]*fc.C[i])
        m[i, i + 1] = m[i + 1, i] = ta
    for i in (4, 5, 6):
        h = h + tb*(fc.Cdag[i]*fc.C[i + 1] + fc.Cdag[i + 1]*fc.C[i])
        m[i, i + 1] = m[i + 1, i] = tb
    for i in range(4):
        h = h + mua*fc.N[i]
        m[i, i] = mua
    fc.set_hamiltonian(h)
    fc.maxm = 20
    return fc, h, np.linalg.eigvalsh(m)


@pytest.mark.parametrize("iv", BACKENDS)
def test_one_particle_in_two_unconnected_groups(iv):
    """The lowest product state is in the first group and the ground level
    in the second one, below every product state of the sector."""
    for _ in range(3):
        fc, h, e = _two_groups(iv, 0.1, 1.5, -1.0)
        fc.set_conserved_sector(Nf=1)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            e0 = fc.gs_energy(mode="DMRG")
        assert e0 == pytest.approx(e[0], abs=1e-6)


@pytest.mark.parametrize("iv", BACKENDS)
def test_bandwidth_of_one_particle_in_two_unconnected_groups(iv):
    """The top of the spectrum is in the group that the lowest product
    state of -H is not in."""
    fc, h, e = _two_groups(iv, 1.5, 0.1, -1.0)
    fc.set_conserved_sector(Nf=1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        w = fc.bandwidth(h)
    assert np.real(w) == pytest.approx(e[-1] - e[0], abs=1e-6)
