"""Regression of the dense-route miss of a "python" sector ground state
(2026-12-11, after the 2026-12-10 hole hunt). A charge H conserves and the
sector does not fix (the occupation of a Kondo impurity, the S^z of each
half of an uncoupled dimer) keeps whatever weight the first sweeps leave
it, since no Krylov local solve enters a block its start has no weight in.
The start has weight on every such block, and the low-maxdim sweeps of the
bond-dimension ramp cut it: kondo_chain(5, J=0.6, Delta=0.1) at Sz=0 came
back at +3.27 above ED with the impurity empty, with converged=True and no
warning, in 8 of 400 draws. A fresh sector solve now runs at the full maxm
from its first sweep, as on v3 (pyitensor.chain.SECTOR_FULL_MAXM)."""

import numpy as np
import pytest

from dmrgpy import groundstate, spinchain, ysr
from dmrgpy.pyitensor import chain as pchain
from dmrgpy.pyitensor import qndmrg
from dmrgpy.pyitensor import sector as sectortk
from dmrgpy.ysrtk import paritystate


def _heisenberg(n, sector=True):
    sc = spinchain.Spin_Chain(["1/2"]*n, itensor_version="python")
    h = 0
    for i in range(n - 1):
        h = h + sc.SS(i, i + 1)
    sc.set_hamiltonian(h)
    if sector:
        sc.set_conserved_sector(Sz=0)
    sc.maxm, sc.nsweeps = 32, 6
    return sc


def _maxdims(session):
    return [r["maxdim"] for r in session.gs_sweep_record()]


def test_a_fresh_sector_solve_runs_at_full_maxm():
    """A fresh solve in a sector runs every sweep at maxm; a fresh solve
    outside a sector and a warm start in a sector keep the ramp."""
    np.random.seed(0)
    sc = _heisenberg(12)
    sc.gs_energy()
    assert _maxdims(sc._session) == [32]*6
    sc = _heisenberg(12, sector=False)
    sc.gs_energy()
    dims = _maxdims(sc._session)
    assert dims[0] < 32 and dims[-1] == 32
    sc = _heisenberg(12)
    groundstate.send_hamiltonian(sc)
    s = sc._session
    s.set_wavefunction(sectortk.sector_product_mps(
        s.sites, [1 + (i % 2) for i in range(12)]))
    s.gs_energy()
    dims = _maxdims(s)
    assert dims[0] < s.maxm and dims[-1] == s.maxm


def _kondo():
    fc = ysr.kondo_chain(5, J=0.6, Delta=0.1, itensor_version="python")
    fc.maxm, fc.nsweeps = 60, 15
    fc.set_conserved_sector(Sz=0)
    return fc


def test_kondo_chain_reaches_ed_over_several_draws():
    """Four of the draws that missed under the ramp on Triton (two of them also
    miss on a workstation), against ED in the sector."""
    # the dense route: "auto" sends this chain there, since H keeps the
    # impurity occupation (qndmrg.extra_charge)
    assert qndmrg.ENABLED in (False, "auto")
    ref = _kondo().gs_energy(mode="ED")
    for seed in (19, 26, 49, 144):
        np.random.seed(seed) # the base of the sector starts of the chain
        e = _kondo().gs_energy()
        assert e == pytest.approx(ref, abs=1e-8), seed


def test_parity_solve_checks_one_impurity_electron(monkeypatch):
    """paritystate._solve_sector checks the charge of a single impurity
    too: a solve that ends with the impurity empty (here a stand-in that
    returns such a state) raises instead of returning the energy of the
    wrong charge."""
    fc = ysr.kondo_chain(3, J=0.6, Delta=0.1, itensor_version="python")
    fc.maxm, fc.nsweeps = 30, 6

    def empty_impurity(self, skip_dmrg=False):
        states = [1, 2, 3, 2] # Emp, Up, Dn, Up: 2Sz = 1
        self.wf0 = sectortk.sector_product_mps(self.sites, states)
        self._wf0_energy = 0.0
        return 0.0
    monkeypatch.setattr(pchain.Chain, "gs_energy", empty_impurity)
    with pytest.raises(RuntimeError, match="empty or doubly occupied"):
        paritystate._solve_sector(fc, 1, "DMRG")
