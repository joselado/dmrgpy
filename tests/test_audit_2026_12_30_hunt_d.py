"""Regressions of the last hunt of 2026-12-30 (docs/audit_2026_12_30_hole_hunt.md)"""
import numpy as np
import pytest

from dmrgpy import fermionchain, spinchain
from dmrgpy.lindblad import Lindblad_Chain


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


@pytest.mark.parametrize("itensor_version", ["python", 3])
def test_gap_of_a_lindbladian_in_a_sector(itensor_version):
    """Random jumps that keep Sz, on spins 1/2, 1 and 1/2 at Sz = 0. Every
    other sector has a steady state too, and the rounding that reached one
    put a second level next to zero."""
    rng = np.random.default_rng(6)

    def z():
        return rng.normal()+1j*rng.normal()
    c = spinchain.Spin_Chain(["1/2", "1", "1/2"],
                             itensor_version=itensor_version)
    up = [c.Sx[i]+1j*c.Sy[i] for i in range(3)]
    dn = [c.Sx[i]-1j*c.Sy[i] for i in range(3)]
    T = [z()*c.Sz[i] for i in range(3)]
    T += [z()*up[i]*dn[j] for i in range(3) for j in range(3) if i != j]
    T += [z()*c.Sz[i]*c.Sz[i+1] for i in range(2)]
    H = sum(T[1:], T[0])
    H = 0.5*(H+H.get_dagger())
    jumps = [0.6*T[int(rng.integers(len(T)))]+0.3*T[int(rng.integers(len(T)))]
             for _ in range(6)]
    c.set_conserved_sector(Sz=0)
    c.set_hamiltonian(H)
    lc = Lindblad_Chain(c, jumps)
    ed = lc.get_spectrum(mode="ED")[0]
    lam = lc.get_spectrum()[0]
    assert ed[1].real < -1.
    assert abs(lam[0]) < 1e-5
    assert lam[1].real == pytest.approx(ed[1].real, abs=5e-3)
