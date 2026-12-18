"""The charge of a frozen spin in a plain DMRG solve.

No term of the Hamiltonian of a Kondo or Anderson chain of ysr moves
charge on a frozen spin site, so a solve keeps the block of that charge
its first sweeps leave it in. On "python" the first sweep of a fresh
start took four preconditioned Davidson steps per local solve from a
random state far above the ground state, which steered some starts into
an empty or doubly occupied frozen spin, 4.89 above the ground state with
converged sweeps. The first sweep of a fresh solve now takes Lanczos
local solves (dmrg.FRESH_SWEEP_LANCZOS) from a state centered on site 1,
and groundstate.check_frozen_charge solves again from a fresh start, with
a FrozenChargeWarning, when a solved state has another number of
electrons on a frozen site."""
import numpy as np
import pytest

from dmrgpy import groundstate, ysr
from dmrgpy.ysrtk import surrogate


@pytest.mark.parametrize("build", [
    lambda: ysr.kondo_chain(3, J=0.5, itensor_version="python"),
    lambda: surrogate.surrogate_kondo_chain(1, J=0.5, Delta=0.1, L=3,
                                            itensor_version="python")],
    ids=["kondo_chain", "surrogate"])
def test_a_frozen_spin_left_empty_is_solved_again(build):
    """A warm start with the impurity spin of a Kondo chain emptied stays
    empty in its own "python" solve, since H conserves that charge; the
    check solves again from a fresh start and reaches ED. v3 has no such
    case to catch: its warm solve from the same state reaches the ground
    state by itself, also without noise (how it leaves the empty block
    was not traced). The surrogate chain set no fc.penalized before the
    2026-12-18 hunt, and stayed 2.68 above ED with no warning."""
    fc = build()
    e0 = fc.gs_energy(mode="ED")
    fc.maxm, fc.nsweeps = 32, 10
    fc.gs_energy()
    empty = fc.applyoperator(fc.Cup[0], fc.get_gs())
    fc.set_initial_wf_guess(empty)
    with pytest.warns(groundstate.FrozenChargeWarning):
        e = fc.gs_energy()
    assert e == pytest.approx(e0, abs=1e-8)
    n = fc.Nup[0] + fc.Ndn[0] - 1
    assert abs(fc.vev(n*n)) < 1e-8
    assert fc.gs_certificate["frozen_charge"] < 1e-8


@pytest.mark.parametrize("seeds", [range(40, 50), range(250)],
                         ids=["default", "full"])
def test_fresh_python_solves_keep_the_frozen_spins(seeds):
    """Fresh "python" solves of the Anderson chain of
    test_ysr_chains_on_metal on the bond ramp started at bond dimension
    2, where the first sweep decides the charge of the frozen spins.
    With Davidson local solves on the first sweep, 8 of the starts 0 to
    249 (45 among them) ended with a frozen spin empty or doubly
    occupied, 4.89 or 4.93 above ED. Every start reaches ED now,
    with no FrozenChargeWarning, so the check never had to solve again."""
    import warnings
    kw = dict(Js=0.4, ed=-0.3, U=1.0, tD=0.35)
    e0 = ysr.anderson_spin_chain(3, 3, site=1, **kw).gs_energy(mode="ED")
    for seed in seeds:
        np.random.seed(seed)
        fc = ysr.anderson_spin_chain(3, 3, site=1, itensor_version="python",
                                     **kw)
        fc.maxm, fc.nsweeps, fc.bond_ramp_start = 64, 30, 2
        with warnings.catch_warnings():
            warnings.simplefilter("error", groundstate.FrozenChargeWarning)
            e = fc.gs_energy()
        assert e == pytest.approx(e0, abs=1e-8), seed
