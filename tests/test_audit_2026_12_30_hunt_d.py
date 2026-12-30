"""Regressions of the last hunt of 2026-12-30 (docs/audit_2026_12_30_hole_hunt.md)"""
import numpy as np
import pytest

from dmrgpy import fermionchain


def _hopping(n, seed):
    rng = np.random.default_rng(seed)
    h = rng.normal(size=(n, n))+1j*rng.normal(size=(n, n))
    return h+h.conj().T


@pytest.mark.parametrize("mode", ["DMRG", "ED"])
def test_gutzwiller_projection_that_leaves_nothing(mode):
    """Four electrons on three orbitals, alone or next to an empty one: every
    configuration has a doubly occupied orbital. Two electrons leave a state,
    with its number of electrons."""
    c = fermionchain.Spinful_Fermionic_Chain(3, itensor_version="python")
    c.set_hamiltonian(sum(c.Ntot))
    with pytest.raises(ValueError):
        c.get_gaussian_state(h=_hopping(3, 0), nf=4, gutzwiller=True,
                             mode=mode)
    c = fermionchain.Spinful_Fermionic_Chain(4, itensor_version="python")
    c.set_hamiltonian(sum(c.Ntot))
    h = np.zeros((4, 4), dtype=complex)
    h[:3, :3] = _hopping(3, 1)-30.*np.eye(3)
    with pytest.raises(ValueError):
        c.get_gaussian_state(h=h, nf=4, gutzwiller=True, mode=mode)
    wf = c.get_gaussian_state(h=h, nf=2, gutzwiller=True, mode=mode)
    assert c.vev(sum(c.Ntot), wf=wf, mode=mode) == pytest.approx(2., abs=1e-6)
    assert c.vev(sum(c.Nup[i]*c.Ndn[i] for i in range(4)), wf=wf,
                 mode=mode) == pytest.approx(0., abs=1e-10)
