"""The start of a solve in a conserved sector, and a charge that H conserves
and the sector does not fix.

The start of a sector solve was a sum of permutations of one product state
of the sector, with a redraw among states of the same charge. At even Nf on
native spinful sites that product state has only empty and doubly occupied
sites, so no summand had a singly occupied site and every summand had
2Sz = 0: a solve whose H conserves S^z, or the occupation of an impurity,
could not leave it. On "python" half of the product states are now drawn
uniformly from the sector (sector.sector_state_arrangements); on v3 the
start is unchanged and the v3 cases are expected failures, open. Every
case is checked against ED restricted to the sector, over three draws of
the start."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, ysr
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


@pytest.mark.parametrize("n", [2, 3])
def test_python_excited_states_of_a_kondo_chain(n):
    """get_excited in the sector (Nf, Sz=0) of ysr.kondo_chain: before,
    [-1.66255, 1.774427, 2.487214] for the ED [-1.66255, -1.393188,
    -0.907766] at n=3, Nf=4 (an empty or doubly occupied impurity), with
    no warning."""
    nf = {2: 2, 3: 4}[n]
    for _ in range(3):
        fc = ysr.kondo_chain(n, J=0.6, itensor_version="python")
        fc.maxm, fc.nsweeps = 40, 12
        fc.set_conserved_sector(Nf=nf, Sz=0)
        ref = np.array(fc.get_excited(n=3, mode="ED")).real
        es = np.sort(np.array(fc.get_excited(n=3)).real)
        assert np.max(np.abs(es - ref)) < 1e-7


V3_OPEN = pytest.mark.xfail(strict=False, reason="the v3 sector start "
    "has no singly occupied site at even Nf; a random start by QN blocks "
    "fixed it and broke the surrogate dimer of test_ysr_parity.py, open")


@needs_v3
@V3_OPEN
@pytest.mark.parametrize("U", [1.0, 2.0, 4.0])
def test_v3_hubbard_chain_in_a_field_at_even_filling(U):
    """n=4, Nf=4, B=0.5: before, 0.021, 0.211 and 0.460 above ED for U=1, 2
    and 4, at 2Sz=0, with no warning."""
    ref = hubbard_in_a_field(4, U, 0.5, 3)
    ref.set_conserved_sector(Nf=4)
    e_ed = ref.gs_energy(mode="ED")
    for _ in range(3):
        fc = hubbard_in_a_field(4, U, 0.5, 3)
        fc.maxm, fc.nsweeps = 40, 12
        fc.set_conserved_sector(Nf=4)
        assert fc.gs_energy() == pytest.approx(e_ed, abs=1e-8)


@needs_v3
@V3_OPEN
def test_v3_hubbard_chain_in_a_field_at_odd_filling():
    """n=6, Nf=5, U=2, B=1: the lowest 2Sz=-5 and 2Sz=-3 states are 3.3e-4
    apart, and the solve sat at the 2Sz=-3 one. It now converges to the
    2Sz=-5 one with a start that reaches it, slowly, since the two are
    close: 2e-6 to 6e-6 off after 12 sweeps."""
    ref = hubbard_in_a_field(6, 2.0, 1.0, 3)
    ref.set_conserved_sector(Nf=5)
    e_ed = ref.gs_energy(mode="ED")
    for _ in range(3):
        fc = hubbard_in_a_field(6, 2.0, 1.0, 3)
        fc.maxm, fc.nsweeps = 40, 20
        fc.set_conserved_sector(Nf=5)
        with warnings.catch_warnings():
            # the convergence warning of a slow solve
            warnings.simplefilter("ignore", RuntimeWarning)
            e = fc.gs_energy()
        assert e == pytest.approx(e_ed, abs=2e-5)
        sz = sum(fc.vev(fc.Nup[i] - fc.Ndn[i]).real for i in range(6))
        assert sz < -4.9


@needs_v3
def test_v3_starts_differ_between_new_chains():
    """Every v3 session drew the same sector start, from a seed counter that
    started at 1234 in each session: one short sweep from the start of two
    new chains gave the same energy to the last bit."""
    es = []
    for _ in range(2):
        fc = hubbard_in_a_field(6, 2.0, 0.5, 3)
        fc.maxm, fc.nsweeps = 4, 1
        fc.set_conserved_sector(Nf=6)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            es.append(fc.gs_energy())
    assert es[0] != es[1]
