"""Regression of the sector leak of the 2026-12-10 hole hunt: a "python"
ground-state solve in a conserved sector stopped a little outside its
sector (<(Q-q)^2> of 1e-6 to 5e-5) and Chain._check_in_sector raised. The
sweep holds the sector by a charge penalty, and every split that truncates
puts weight outside the sector again (the dense SVD mixes charges inside a
group of equal singular values, and the truncation cuts through it). It hit
the seed solve of nrgmps.head_state at maxm 16 in 3 of 200 draws, and a
80-site Heisenberg chain at maxm 4 and one sweep in 2 of 20. The solved
state is now projected into the sector exactly by the grading of its bond
bases (Chain._settle_in_sector), and only a state with most of its weight
in another sector raises."""

import warnings

import numpy as np
import pytest

from dmrgpy import fermionchain, groundstate, spinchain
from dmrgpy.pyitensor import chain as pchain
from dmrgpy.pyitensor import sector as sectortk
from dmrgpy.pyitensor.mpsalgebra import inner, sum as mps_sum


def _heisenberg(n, seed):
    np.random.seed(seed) # the base of the sector starts of the chain
    sc = spinchain.Spin_Chain(["1/2"]*n, itensor_version="python")
    h = 0
    for i in range(n - 1):
        h = h + sc.SS(i, i + 1)
    sc.set_hamiltonian(h)
    sc.set_conserved_sector(Sz=0)
    return sc


def test_a_truncated_solve_ends_exactly_in_its_sector(monkeypatch):
    """80 sites at maxm 4 and one sweep, several draws: the deviation
    before the projection is above 1e-6 for at least one draw (the path the
    old check raised on), and every returned state is graded, in the
    sector to rounding, with the energy <H> of that state."""
    before = []
    settle = pchain.Chain._settle_in_sector

    def spy(self, wf, where, record=None):
        before.append(self._sector_deviation(wf))
        return settle(self, wf, where, record)
    monkeypatch.setattr(pchain.Chain, "_settle_in_sector", spy)
    for seed in range(8):
        sc = _heisenberg(80, seed)
        sc.maxm, sc.nsweeps = 4, 1
        with warnings.catch_warnings():
            warnings.simplefilter("ignore") # one sweep does not converge
            e = sc.gs_energy()
        s = sc._session
        wf = s.wf0
        assert s._grading().is_graded(wf)
        assert s._sector_deviation(wf) <= 1e-12
        psi = wf.copy()
        psi.normalize()
        assert e == pytest.approx(inner(psi, s.H, psi).real, abs=1e-10)
    assert max(before) > 1e-6


def _solved_state():
    sc = _heisenberg(8, 0)
    sc.maxm, sc.nsweeps = 16, 6
    sc.gs_energy()
    return sc._session


def _with_out_of_sector_part(s, weight):
    """The solved state plus a product state of 2Sz = 2, of relative
    weight `weight`."""
    psi = s.wf0.copy()
    psi.normalize()
    out = sectortk.sector_product_mps(s.sites, [1, 1, 1, 1, 2, 2, 2, 1])
    a = np.sqrt(weight/(1.0 - weight))
    wf = mps_sum(psi, out*a, cutoff=0.0)
    wf.normalize()
    return wf


def test_a_leak_the_truncation_does_not_explain_is_projected_and_warned():
    s = _solved_state()
    wf = _with_out_of_sector_part(s, 1e-4)
    assert s._sector_deviation(wf) == pytest.approx(4e-4, rel=1e-6)
    with pytest.warns(RuntimeWarning, match="projected into the sector"):
        s._settle_in_sector(wf, "test")
    assert s._sector_deviation(wf) <= 1e-12
    # the same weight within the truncation of the last sweep is silent
    wf = _with_out_of_sector_part(s, 1e-4)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        s._settle_in_sector(wf, "test", record=[{"truncerr": 1e-4}])
    assert s._sector_deviation(wf) <= 1e-12


def test_a_state_in_another_sector_still_raises():
    s = _solved_state()
    wf = _with_out_of_sector_part(s, 0.9)
    with pytest.raises(RuntimeError, match="not in the requested sector"):
        s._settle_in_sector(wf, "test")
    # no penalty: H drives the charge away, the solve ends in another sector
    n = 8
    fc = fermionchain.Fermionic_Chain(n)
    fc.setup_python()
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdag[i]*fc.C[i + 1] + fc.Cdag[i + 1]*fc.C[i]
        h = h - 1.0*fc.N[i]*fc.N[i + 1]
    fc.maxm, fc.nsweeps = 20, 6
    fc.set_hamiltonian(h)
    fc.set_conserved_sector(Nf=2)
    fc.set_sector_penalty(0.0)
    with pytest.raises(RuntimeError, match="not in the requested sector"):
        fc.gs_energy()


def test_the_long_chain_session_gets_h_without_a_solve():
    """test_audit_2026_11_15_sector.py sends H with send_hamiltonian; the
    session then holds H and the sector, and no state."""
    sc = spinchain.Spin_Chain(["1/2"]*20, itensor_version="python")
    h = 0
    for i in range(19):
        h = h + sc.SS(i, i + 1)
    sc.set_hamiltonian(h)
    sc.set_conserved_sector(Sz=0)
    groundstate.send_hamiltonian(sc)
    s = sc._session
    assert s.have_H and s.sector and s.wf0 is None
