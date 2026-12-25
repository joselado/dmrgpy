"""Regressions of the second review of the fixes merged on 2026-12-25: what
the average over a degenerate ground level, a state set by hand and the
copies of a chain do to one another."""
import numpy as np
import pytest

from dmrgpy import fermionchain, gap, spinchain
from dmrgpy.atomtk import iets


def _spins(n=6, mode="ED"):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    sc.mode = mode
    sc.set_hamiltonian(sum(sc.SS(i, i+1) for i in range(n-1)) + 0.4*sc.Sz[0])
    return sc


@pytest.mark.parametrize("mode,submode", [("ED", "INV"), ("DMRG", "TASK")])
def test_spin_flips_averaged_over_a_doublet(mode, submode):
    """Three electrons on three orbitals, a spin 1/2. The curves were
    averaged over the doublet, and the elastic line that is taken out was
    that of one member: 33% of the peak against the Lehmann sum"""
    fc = fermionchain.Spinful_Fermionic_Chain(3, itensor_version="python")
    hop = sum((1 + 0.2*i)*(fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagdn[i]*fc.Cdn[i+1])
              for i in range(2))
    fc.set_hamiltonian(-1.*(hop + hop.get_dagger()) + sum(
        3.*fc.Nup[i]*fc.Ndn[i] - 1.5*(fc.Nup[i] + fc.Ndn[i])
        for i in range(3)))
    k = dict(es=np.linspace(0.02, 3., 40), delta=0.05)
    ref = iets.get_spinflip(fc, mode="ED", submode="ED", **k)[1]
    y = iets.get_spinflip(fc, mode=mode, submode=submode, manifold=True, **k)[1]
    assert np.abs(y - ref).max() < 1e-5*np.abs(ref).max()


@pytest.mark.parametrize("d", [1, -1])
def test_sector_gap_on_ed_after_a_set_state(d):
    """The gap starts from the ground state, on ED too, where it took E0 from
    the ground state and the charge from the state set by hand (Sz = 1)"""
    sc = _spins()
    N = sum(sc.Sz)
    ref = gap.sector_gap(sc, N, d=d, mode="ED")
    ws = sc.get_excited_states(n=12)[1]
    sc.set_gs([w for w in ws if abs(sc.vev(N, wf=w) - 1.) < 1e-6][0])
    assert gap.sector_gap(sc, N, d=d, mode="ED") == pytest.approx(ref,
                                                                  abs=1e-8)


def test_the_ground_level_of_a_non_hermitian_chain_after_a_set_state():
    """manifold=True measured the state set by hand on ED"""
    sc = _spins(n=4)
    sc.set_hamiltonian(sc.hamiltonian + 0.2j*sc.Sz[1] + 0.1*sc.Sx[0])
    k = dict(name=(sc.Sz[0], sc.Sz[1]), es=np.linspace(-1., 4., 26), delta=0.2,
             submode="INV")
    y = sc.get_dynamical_correlator(**k)[1]
    x = _spins(n=4)
    x.set_hamiltonian(x.hamiltonian + 1.7*sum(x.Sx))
    sc.set_gs(x.get_gs())
    z = sc.get_dynamical_correlator(manifold=True, **k)[1]
    assert np.abs(z - y).max() < 1e-8*np.abs(y).max()
    with pytest.raises(ValueError): # and there is no one state to average
        sc.get_dynamical_correlator(manifold=True, wf0=x.get_gs(), **k)
