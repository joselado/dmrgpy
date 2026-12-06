"""The overlap-penalty excited states of itensor_version="python" stop their
sweeps once the sweeps no longer move the state (pyitensor/dmrg.py,
EXCITED_STOP_TOL). The levels with the stop must be those of the full
schedule at the same seed, and the stop must save sweeps. A state still
moving at the end of the schedule sweeps on, and a stop that is not
reached, or early sweeps with a reduced budget, run the whole schedule."""

import numpy as np
import pytest

from dmrgpy import fermionchain, spinchain
from dmrgpy.pyitensor import dmrg as pydmrg


def _xxz(n=10):
    c = spinchain.Spin_Chain(["1/2"] * n, itensor_version="python")
    h = 0
    for i in range(n - 1):
        h = h + c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1] + 0.6*c.Sz[i]*c.Sz[i+1]
    for i in range(n):
        h = h + 0.3*c.Sz[i]
    c.set_hamiltonian(h)
    return c


def _tv(n=10):
    c = fermionchain.Fermionic_Chain(n, itensor_version="python")
    h = 0
    for i in range(n - 1):
        h = h - (c.Cdag[i]*c.C[i+1] + c.Cdag[i+1]*c.C[i])
        h = h + (c.N[i] - 0.5)*(c.N[i+1] - 0.5)
    for i in range(n):
        h = h + 0.05*i*c.N[i]   # lifts the particle-hole degeneracy
    c.set_hamiltonian(h)
    return c


def _levels(build, seed, n=3):
    np.random.seed(seed)
    c = build()
    c.maxm, c.nsweeps = 32, 15
    es = np.real(np.array(c.get_excited(n=n, mode="DMRG")))
    return es, list(c._session.excited_sweeps), c


@pytest.mark.parametrize("build", [_xxz, _tv])
def test_the_stop_keeps_the_levels_and_saves_sweeps(build, monkeypatch):
    new, sweeps, c = _levels(build, 3)
    monkeypatch.setattr(pydmrg, "EXCITED_STOP_TOL", None)
    old, sweeps_old, _ = _levels(build, 3)
    assert sweeps_old == [15] * len(sweeps_old)
    assert max(sweeps) < 15
    assert new == pytest.approx(old, abs=1e-9)
    ref = np.real(np.array(c.get_excited(n=3, mode="ED")))
    assert new == pytest.approx(ref, abs=1e-6)


def test_a_stop_that_is_not_reached_runs_the_whole_schedule(monkeypatch):
    # 15 sweeps give 14 pairs, so 15 quiet pairs are never reached
    monkeypatch.setattr(pydmrg, "EXCITED_STOP_PAIRS", 15)
    _, sweeps, _ = _levels(_xxz, 1, n=2)
    assert sweeps == [15] * len(sweeps)


def test_reduced_budget_sweeps_do_not_count_toward_the_stop(monkeypatch):
    # only the last PENALIZED_FULL_SWEEPS sweeps take the full budget, so
    # the earliest stop is at the end of the schedule
    monkeypatch.setattr(pydmrg, "DAVIDSON_NITER_PENALIZED_EARLY", 6)
    _, sweeps, _ = _levels(_xxz, 1, n=2)
    assert sweeps == [15] * len(sweeps)


def test_a_state_still_moving_at_the_end_sweeps_on_until_it_settles(monkeypatch):
    # two sweeps from a random start: the second still moves the state by
    # a sizable fraction of the bandwidth, so the solve goes on past the
    # schedule and reaches the levels of ED
    def short(seed):
        np.random.seed(seed)
        c = _xxz()
        c.maxm, c.nsweeps = 32, 2
        es = np.real(np.array(c.get_excited(n=3, mode="DMRG")))
        return es, list(c._session.excited_sweeps), c
    es, sweeps, c = short(2)
    assert min(sweeps) > 2 and max(sweeps) <= 4
    ref = np.real(np.array(c.get_excited(n=3, mode="ED")))
    assert es == pytest.approx(ref, abs=1e-6)
    monkeypatch.setattr(pydmrg, "EXCITED_EXTEND_TOL", None)
    _, sweeps, _ = short(2)
    assert sweeps == [2] * len(sweeps)


def test_the_kept_mpo_of_overlap_amb_follows_the_operator():
    # Chain.overlap_aMb keeps the MPO of the last operator for the
    # rediagonalization of the purified states; a new operator, or the
    # same one in a sector, must not read the kept one
    from dmrgpy.pyitensor.mpsalgebra import inner
    c = _xxz(6)
    c.gs_energy()
    s = c._session
    wf = c.get_gs()
    h1 = c.hamiltonian.to_terms()
    h2 = (c.hamiltonian + 0.7*c.Sz[2]*c.Sz[3]).to_terms()
    for terms in (h1, h1, h2, h1):
        got = s.overlap_aMb(wf.cpp_handle, terms, wf.cpp_handle)
        ref = inner(wf.cpp_handle, s._mpo(terms), wf.cpp_handle)
        assert got == ref
    assert s.overlap_aMb(wf.cpp_handle, h2, wf.cpp_handle) != pytest.approx(
        s.overlap_aMb(wf.cpp_handle, h1, wf.cpp_handle), abs=1e-3)
    # a sector swaps the site set, which is part of the key
    c.set_conserved_sector(Sz=0)
    assert s._overlap_mpo_cache[0] is not s.sites
