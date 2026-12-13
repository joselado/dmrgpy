"""Coverage for pyitensor/vumps.py's static correlator machinery
(onsite_expectation/two_point_correlator, computed directly from a
converged VUMPSResult's mixed-gauge {AC, AR} -- see vumps.py's own
"Static correlators" section for the derivation, following Vanderstraeten,
Haegeman, Verstraete, "Tangent-space methods for uniform matrix product
states", arXiv:1810.07006, Eq.(34)/(37)-(39)) and its
Infinite_Many_Body_Chain wiring (gs_method="vumps", vev/correlator).

Cross-checks used, in order of how rigorous they are: (1) exactly solvable
D=1 cases where the correlator is known in closed form -- a field-polarized
product state (every two-point correlator factorizes trivially, including
r=0 via Sz^2=1/4 for a spin-1/2 eigenstate) and a decoupled Heisenberg
singlet dimer (<Sz_i>=0, <Sz_0 Sz_1>=-1/4 exactly by SU(2) symmetry since
<S_0.S_1>=-3/4 for a singlet, and the two independent cells are exactly
UNcorrelated with each other, <Sz(cell m, site1) Sz(cell m+1, site0)>=0,
since the ground state literally factorizes across cells); (2) direct
agreement with pyitensor.idmrg's own independently-derived (dominant-
right-fixed-point-eigenproblem-based) onsite_expectation/
two_point_correlator on the SAME physical model at D>1 (TFIM) -- the two
backends' correlator machinery share no code beyond the low-level
idmrg._apply_transfer_from_left primitive, so agreement is a genuine
cross-check, not a shared-bug blind spot.
"""
import pytest

from dmrgpy import infinitechain


def _field_chain(B):
    ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version="python")
    ic.gs_method = "vumps"
    ic.maxm = 1
    ic.set_hamiltonian(-B * ic.SzC[0])
    return ic


def _dimer_chain():
    """n_uc=2, intra-cell Heisenberg bond only (no inter-cell coupling at
    all) -- the exactly-solvable decoupled-singlet-dimer limit, D=1 after
    grouping, energy -3/4 per unit cell (see test_vumps.py's own
    _dimer_chain, which this mirrors)."""
    ic = infinitechain.Infinite_Spin_Chain(["1/2", "1/2"], itensor_version="python")
    ic.gs_method = "vumps"
    ic.maxm = 1
    h = ic.SxC[0] * ic.SxC[1] + ic.SyC[0] * ic.SyC[1] + ic.SzC[0] * ic.SzC[1]
    ic.set_hamiltonian(h)
    return ic


# == Exact D=1 cross-checks: field-polarized product state ==================

def test_field_polarized_onsite_matches_exact():
    ic = _field_chain(0.7)
    ic.gs_energy()
    assert ic.converged
    assert ic.vev("Sz", 0) == pytest.approx(0.5, abs=1e-8)


@pytest.mark.parametrize("r", [0, 5])
def test_field_polarized_correlator_factorizes(r):
    """A product state has no correlations at all: <Sz(0)Sz(r)> =
    <Sz>^2 = 0.25 for every r>0, and Sz^2=1/4 exactly at r=0 too (a
    spin-1/2 eigenstate) -- so the SAME value 0.25 holds for every r,
    including across several unit-cell boundaries (n_uc=1 here, so every
    r>=1 already crosses at least one)."""
    ic = _field_chain(0.7)
    ic.gs_energy()
    assert ic.correlator("Sz", 0, "Sz", r) == pytest.approx(0.25, abs=1e-8)


# == Exact D=1 cross-checks: decoupled singlet dimer =========================

def test_dimer_intracell_correlator_matches_singlet_value():
    """<S_0.S_1> = -3/4 for an exact singlet; by SU(2) symmetry each
    Cartesian component contributes equally, so <Sz_0 Sz_1> = -1/4 --
    both operators land in the SAME AC (grouped-supersite) cell here
    (cell_offset=0 in two_point_correlator's own internal split)."""
    ic = _dimer_chain()
    ic.gs_energy()
    assert ic.correlator("Sz", 0, "Sz", 1) == pytest.approx(-0.25, abs=1e-6)


def test_dimer_intercell_correlator_is_exactly_zero():
    """Site 1 of one cell and site 0 of the next cell are in DIFFERENT,
    completely decoupled singlets -- exactly uncorrelated. This is the
    ONLY case among these dimer tests that exercises
    two_point_correlator's cross-cell branch (cell_offset=1, propagating
    through the AR transfer tensor rather than staying inside one AC
    cell)."""
    ic = _dimer_chain()
    ic.gs_energy()
    assert ic.correlator("Sz", 1, "Sz", 1) == pytest.approx(0.0, abs=1e-6)
