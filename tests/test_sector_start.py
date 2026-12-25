"""The start of a solve in a conserved sector, and a charge that H conserves
and the sector does not fix.

The start of a sector solve was a sum of permutations of one product state
of the sector, with a redraw among states of the same charge. At even Nf on
native spinful sites that product state has only empty and doubly occupied
sites, so no summand had a singly occupied site and every summand had
2Sz = 0: a solve whose H conserves S^z, or the occupation of an impurity,
could not leave it. On "python" and on v3 half of the product states are
now drawn from all product states of the sector
(sector.sector_state_arrangements, Chain::sector_state_arrangements). On
v3 a fresh sector solve also runs at full maxm from the first sweep, since
the first sweeps of the bond-dimension ramp chose the value of such a
charge too early (Chain::gs_energy). Every case is checked against ED
restricted to the sector, over several draws of the start."""
import warnings

import numpy as np
import pytest

from dmrgpy import groundstate, cppext, fermionchain, ysr
from dmrgpy.pyitensor import sector as sectortk

needs_v3 = pytest.mark.skipif(not cppext.available(3),
                              reason="the itensor_version=3 extension is "
                                     "not compiled")


def hubbard_in_a_field(n, U, B, version):
    fc = fermionchain.Spinful_Fermionic_Chain_Native(n,
                                                     itensor_version=version)
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagdn[i]*fc.Cdn[i+1]
    h = h + h.get_dagger()
    for i in range(n):
        h = h + U*fc.Nup[i]*fc.Ndn[i] + B*(fc.Nup[i] - fc.Ndn[i])
    fc.set_hamiltonian(h)
    return fc


def test_the_python_draws_reach_singly_occupied_sites():
    """At n=4, Nf=4 the plan is [1, 1, 4, 4], empty and doubly occupied
    sites only; the other draws hold singly occupied sites and both signs
    of 2Sz."""
    fc = fermionchain.Spinful_Fermionic_Chain_Native(4,
                                                     itensor_version="python")
    fc.set_hamiltonian(sum(fc.Nup[i]*fc.Ndn[i] for i in range(4)))
    fc.set_conserved_sector(Nf=4)
    s = fc._session
    plans = sectortk.sector_state_arrangements(s.sites, s.sector, 40, seed=3)
    sz = [sum(s.sites.state_charge(i + 1, st, ("Sz",))[0]
              for i, st in enumerate(p)) for p in plans]
    for p in plans:
        assert sum(s.sites.state_charge(i + 1, st, ("Nf",))[0]
                   for i, st in enumerate(p)) == 4
    assert min(sz) < 0 < max(sz)


@pytest.mark.parametrize("n,version", [
    pytest.param(3, "python", id="3-python"),
    pytest.param(2, 3, id="2-3", marks=needs_v3)])
def test_excited_states_of_a_kondo_chain(n, version):
    """get_excited in the sector (Nf, Sz=0) of ysr.kondo_chain: before, on
    "python", [-1.66255, 1.774427, 2.487214] for the ED [-1.66255,
    -1.393188, -0.907766] at n=3, Nf=4 (an empty or doubly occupied
    impurity), with no warning. v3 was not seen to fail on these chains;
    the case pins it."""
    nf = {2: 2, 3: 4}[n]
    for _ in range(3):
        fc = ysr.kondo_chain(n, J=0.6, itensor_version=version)
        fc.maxm, fc.nsweeps = 40, 12
        fc.set_conserved_sector(Nf=nf, Sz=0)
        ref = np.array(fc.get_excited(n=3, mode="ED")).real
        es = np.sort(np.array(fc.get_excited(n=3)).real)
        assert np.max(np.abs(es - ref)) < 1e-7


@needs_v3
@pytest.mark.parametrize("U,B,nsweeps", [(2.0, 0.5, 12), (3.0, 0.7, 12)])
def test_v3_hubbard_chain_in_a_field_at_even_filling(U, B, nsweeps):
    """n=4, Nf=4: before, 0.021, 0.211, 0.460 and 0.753 above ED for the
    four cases, at 2Sz=0, with no warning. U=1 reaches 2Sz=-2 at 12 sweeps
    too, but is still 1e-7 to 4e-6 off there and warns, as on "python";
    it takes 30."""
    ref = hubbard_in_a_field(4, U, B, 3)
    ref.set_conserved_sector(Nf=4)
    e_ed = ref.gs_energy(mode="ED")
    for _ in range(3):
        fc = hubbard_in_a_field(4, U, B, 3)
        fc.maxm, fc.nsweeps = 40, nsweeps
        fc.set_conserved_sector(Nf=4)
        assert fc.gs_energy() == pytest.approx(e_ed, abs=1e-8)
        sz = sum(fc.vev(fc.Nup[i] - fc.Ndn[i]).real for i in range(4))
        assert sz == pytest.approx(-2.0, abs=1e-6)


def _odd_filling_solve():
    fc = hubbard_in_a_field(6, 2.0, 1.0, 3)
    fc.maxm, fc.nsweeps = 40, 20
    fc.set_conserved_sector(Nf=5)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        e = fc.gs_energy()
    warned = any("did not converge" in str(x.message) for x in w)
    return fc, e, warned


@needs_v3
def test_v3_hubbard_chain_in_a_field_at_odd_filling_warns_when_off():
    """n=6, Nf=5, U=2, B=1, where the lowest 2Sz=-5 and 2Sz=-3 states are
    3.3e-4 apart: before, every draw stopped at 2Sz=-3, 3.3e-4 above ED,
    with no warning, so one draw shows the bug. A draw more than 2e-5 off
    now warns that the solve did not converge."""
    ref = hubbard_in_a_field(6, 2.0, 1.0, 3)
    ref.set_conserved_sector(Nf=5)
    e_ed = ref.gs_energy(mode="ED")
    _, e, warned = _odd_filling_solve()
    assert abs(e - e_ed) < 2e-5 or warned


@needs_v3
def test_v3_starts_differ_between_new_chains(monkeypatch):
    """Every v3 session drew the same sector start, from a seed counter that
    started at 1234 in each session: one short sweep from the start of four
    new chains gave the same energy to the last bit. The solves that start
    from a product state are off, since these do not depend on the draw."""
    monkeypatch.setattr(groundstate, "BLOCK_PROBES", 0)
    monkeypatch.setattr(groundstate, "PRODUCT_BOUND_STATES", 0)
    es = []
    for _ in range(4):
        fc = hubbard_in_a_field(6, 2.0, 0.5, 3)
        fc.maxm, fc.nsweeps = 4, 1
        fc.set_conserved_sector(Nf=6)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            es.append(fc.gs_energy())
    assert len(set(es)) > 1
