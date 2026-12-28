"""The capability table: which backend can do what, as data.

This module is the single source of the status of every capability on
every MPS backend. ROADMAP.md shows the same table to a reader, with a
note per row; tests/test_capabilities.py fails when a status cell of
ROADMAP.md and this table disagree, when a row has no key here, or when
a key here has no row. tests/test_capability_conformance.py runs a probe
for a capability on a backend and compares it with its reference, so a
cell that says "yes" is checked and not only written.

Three things are enforced from here:

- A public method of a chain class belongs to a row of the table
  (Capability.methods), or to INFRASTRUCTURE, or to UNLISTED. A new
  method that is in none of them fails the coverage test, so a method
  cannot land without a status per backend.
- A row is experimental, or it names the tests of its validation gate
  (Capability.gate), or it is one of the rows that existed when the gate
  was introduced (GRANDFATHERED, which can only shrink).
- An experimental row warns once per process, with ExperimentalWarning,
  when one of its entry points is called (the `experimental` decorator),
  or at the branch that a keyword or a setting selects
  (`warn_experimental`), for a row that has no method of its own.

The coverage of the first rule is the chain classes. An entry point that
is a function of a module (ysr, infinitechain, timedependent) or a method
of a class that is not a chain (Thermal_Spin_Chain) is not seen by it.

The validation gate of a new physics method is the rule of CLAUDE.md:
agreement with ED at small size on at least two models, and with a second
MPS backend at a larger size, in the tests.

The module has no dependency on the rest of the package, so that any
module can import it.
"""

import functools
import warnings


# The MPS backends the table has a column for, in the order of ROADMAP.md.
# itensor_version=2 is frozen and ED is the reference, so neither has one.
BACKENDS = (3, "python", "julia_live")

# The status of one capability on one backend.
YES = "yes"            # implemented and reachable from the public API
PARTIAL = "partial"    # implemented with a restriction the ROADMAP note names
NO = "no"              # not implemented: the call raises
NA = "na"              # not meaningful for this backend
UNTESTED = "untested"  # the code path exists and was never run there
STATUSES = (YES, PARTIAL, NO, NA, UNTESTED)

# How a status is written in a cell of ROADMAP.md.
ROADMAP_MARKS = {YES: "✅", PARTIAL: "\U0001F7E1", NO: "❌",
                 NA: "—", UNTESTED: "not run"}

# What a call raises where the status is NO, on every backend.
REFUSAL = NotImplementedError


class ExperimentalWarning(UserWarning):
    """A method whose validation tests do not exist yet was called."""


class Capability:
    """One row of the table.

    key: the name that joins the row to ROADMAP.md and to its probe.
    section: the number of the ROADMAP.md section the row is in.
    status: one entry of STATUSES per backend of BACKENDS.
    methods: the public chain methods the row accounts for.
    functions: its entry points that are not chain methods, each written
        "module:name" with the module relative to dmrgpy ("ysr:get_x").
    experimental: True while the validation gate is not met.
    gate: the test node ids that meet the validation gate.
    """
    __slots__ = ("key", "section", "status", "methods", "functions",
                 "experimental", "gate")

    def __init__(self, key, section, status, methods=(), functions=(),
                 experimental=False, gate=()):
        if len(status) != len(BACKENDS):
            raise ValueError("capability %r: one status per backend" % key)
        for s in status:
            if s not in STATUSES:
                raise ValueError("capability %r: unknown status %r"
                                 % (key, s))
        self.key = key
        self.section = section
        self.status = dict(zip(BACKENDS, status))
        self.methods = tuple(methods)
        self.functions = tuple(functions)
        self.experimental = bool(experimental)
        self.gate = tuple(gate)

    def __repr__(self):
        return "Capability(%r)" % (self.key,)


_Y, _P, _N, _A, _U = YES, PARTIAL, NO, NA, UNTESTED
_ALL = (_Y, _Y, _Y)

# The rows that existed on 2026-12-01, when the validation gate was
# introduced. A new row does NOT go in here: it goes in _ROWS_SINCE_GATE.
# Four of them are experimental by the author's pick of that day: the KPM
# energy truncation, the variational correction vector, the STM spectrum
# by NRG and the ESR-STM spectrum.
_ROWS_BEFORE_GATE = (
    # 1. Ground state / core DMRG
    Capability("gs.energy", 1, _ALL, ("gs_energy", "get_gs")),
    Capability("gs.cbe", 1, _ALL),
    Capability("excited.penalty", 1, _ALL,
               ("get_excited", "get_excited_states", "get_gap")),
    Capability("excited.non_hermitian", 1, _ALL),
    Capability("krylov.spectrum", 1, _ALL,
               ("get_krylov_spectrum",)),
    Capability("generalized.hermitian", 1, _ALL,
               ("gs_energy_generalized",)),
    Capability("nh.dmrg", 1, _ALL, ("nhdmrg",)),
    Capability("nh.levels", 1, _ALL, ("get_nh_levels",)),
    Capability("generalized.non_hermitian", 1, _ALL),
    Capability("sector", 1, _ALL,
               ("set_conserved_sector", "promote_to_dense", "promote_mps")),
    Capability("gs.keywords", 1, _ALL),
    Capability("gs.bond_ramp", 1, _ALL),
    Capability("algebra.applyinverse", 1, _ALL, ("applyinverse",)),
    Capability("algebra.exponential", 1, _ALL, ("exponential",)),
    Capability("chain.copy", 1, _ALL, ("clone", "copy")),
    Capability("gaussian.state", 1, _ALL, ("get_gaussian_state",)),
    Capability("gaussian.basis", 1, _ALL,
               ("get_gaussian_basis", "set_gaussian_basis")),
    Capability("infinite.idmrg", 1, _ALL),
    Capability("infinite.vev", 1, _ALL),
    Capability("infinite.excitations", 1, _ALL),
    Capability("infinite.spectral_weights", 1, _ALL),
    Capability("infinite.local_gap", 1, _ALL),
    Capability("infinite.dynamical_correlator", 1, _ALL),
    Capability("infinite.window_dynamics", 1, _ALL),
    Capability("infinite.cat_state", 1, _ALL),
    Capability("infinite.imps_sum", 1, _ALL),
    Capability("infinite.apply_mpo", 1, _ALL),
    # 2. Expectation values, static correlators, entanglement
    Capability("vev", 2, _ALL, ("vev",)),
    Capability("gs.fluctuation", 2, _ALL, ("gs_energy_fluctuation",)),
    Capability("algebra.mps", 2, _ALL,
               ("overlap", "aMb", "applyoperator", "summps",
                "random_state")),
    Capability("algebra.mpo", 2, _ALL, ("toMPO", "get_dagger", "trace")),
    Capability("correlator.two_point", 2, _ALL, ("get_correlator",)),
    Capability("correlator.matrix", 2, _ALL,
               ("get_correlation_matrix",)),
    Capability("correlator.four_point.explicit", 2, _ALL),
    Capability("correlator.four_point.full", 2, _ALL),
    Capability("correlator.four_point.sweep", 2, _ALL),
    Capability("state.disk", 2, _ALL, ("save_state", "load_state")),
    Capability("entropy.bond", 2, _ALL, ("get_bond_entropy", "get_rdm")),
    Capability("topology", 2, _ALL),
    Capability("algebra.elementwise", 2, _ALL,
               ("hadamard_product", "elementwise_map",
                "get_participation_entropy")),
    # 3. Time evolution
    Capability("evolution.tdvp", 3, _ALL),
    Capability("evolution.tdvp_gse", 3, _ALL),
    Capability("evolution.tdvp_cbe", 3, _ALL),
    Capability("evolution.tebd", 3, _ALL),
    Capability("evolution.mpo_taylor", 3, (_Y, _A, _A)),
    Capability("evolution.complex_time", 3, _ALL),
    # 4. Dynamical correlators
    Capability("dynamical.kpm", 4, _ALL, ("get_dynamical_correlator",)),
    Capability("dynamical.kpm_energy_truncate", 4, (_Y, _Y, _P),
               experimental=True),
    Capability("dynamical.kpm_non_hermitian", 4, _ALL),
    Capability("dynamical.cvm", 4, _ALL),
    # Experimental on every backend: near a pole the weight is a lower
    # bound that converges slowly in cvm_maxm, which its truncation_loss
    # certificate reports; CVM_explicit is the working route.
    Capability("dynamical.cvm_variational", 4, _ALL,
               experimental=True),
    Capability("dynamical.cvm_explicit", 4, _ALL),
    Capability("dynamical.tdz", 4, _ALL),
    Capability("dynamical.td", 4, _ALL),
    Capability("dynamical.rootn", 4, _ALL),
    Capability("dynamical.sector", 4, _ALL,
               ("get_spectral_function", "get_spin_spectral_function")),
    Capability("dynamical.task", 4, _ALL),
    Capability("kondo.third_order", 4, _ALL, ("get_kondo_spectrum",)),
    Capability("stm.nrg", 4, (_Y, _Y, _P), experimental=True,
               # adaptive broadening of the spin route (2026-12-20)
               gate=("tests/test_nrg_adaptive_slopes.py::"
                     "test_slopes_of_a_kondo_coupled_heisenberg_cluster_"
                     "equal_dense_ed",
                     "tests/test_nrg_adaptive_slopes.py::"
                     "test_the_wrappers_give_the_motion_of_their_poles",
                     "tests/test_nrg_adaptive_broadening.py::"
                     "test_the_zeeman_peak_of_a_kondo_spin",
                     "tests/test_nrg_adaptive_broadening.py::"
                     "test_the_exact_route_of_ysr_is_that_of_stm_spectrum",
                     # phase 3: the stores, two spin channels
                     "tests/test_nrg_adaptive_routes.py::"
                     "test_stm_spectrum_gives_one_curve_on_every_store",
                     "tests/test_nrg_adaptive_routes.py::"
                     "test_two_spin_channels_on_the_pair_step_give_the_"
                     "motion_of_their_poles",
                     "tests/test_nrg_adaptive_routes.py::"
                     "test_multiplets_take_the_seed_of_a_spin_cluster",
                     # phase 4: the DMRG head (2026-12-20)
                     "tests/test_nrg_adaptive_task.py::"
                     "test_the_seed_of_a_complete_hand_over_is_the_exact_"
                     "route",
                     "tests/test_nrg_adaptive_task.py::"
                     "test_the_head_tail_route_against_the_exact_route_on_"
                     "three_spins",
                     # the exact head of the other chains (2026-12-25)
                     "tests/test_holes_2026_12_25_imp.py::"
                     "test_the_start_shell_against_dense_ed",
                     "tests/test_holes_2026_12_25_imp.py::"
                     "test_a_longer_chain_against_dmrg",
                     "tests/test_holes_2026_12_25_imp.py::"
                     "test_two_metals_against_one")),
    Capability("esr.spectrum", 4, _ALL, ("get_esr_spectrum",),
               functions=("esrstm:get_esr_spectrum",), experimental=True),
    Capability("dynamical.ex", 4, _ALL),
    Capability("dynamical.maxent", 4, _ALL),
    # 5. Finite-temperature methods
    Capability("thermal.purification", 5, _ALL),
    Capability("thermal.ed_sum", 5, (_A, _A, _A)),
    Capability("thermal.metts_vev", 5, _ALL, ("metts_vev",)),
    Capability("thermal.metts_dynamical", 5, _ALL,
               ("metts_dynamical_correlator",)),
    Capability("imaginary_time.implicit", 5, _ALL,
               ("evolve_imaginary_time",
                "evolve_imaginary_time_and_measure")),
    # 6. Physical models
    Capability("sites.spinful_native", 6, _ALL),
    Capability("sites.higher", 6, _ALL),
    Capability("sites.mixed", 6, _ALL),
    Capability("sites.parity_odd", 6, _ALL),
)

# The rows added after 2026-12-01. Each one is experimental=True, or it
# names the tests of its validation gate in gate=.
_ROWS_SINCE_GATE = (
    # 1. A sector of a charge that is conserved modulo n only: the fermion
    # parity Pf of a chain with pairing, the clock charge T of the
    # parafermions (2026-12-26).
    Capability("sector.modular", 1, _ALL,
               ("get_modular_charge_operators",),
               gate=("tests/test_holes_2026_12_26_sector.py::"
                     "test_parity_sectors_of_a_paired_chain",
                     "tests/test_holes_2026_12_26_sector.py::"
                     "test_clock_sectors",
                     "tests/test_parity_of_excitations.py::"
                     "test_lowest_level_of_each_parity",
                     "tests/test_holes_2026_12_26_sector.py::"
                     "test_both_parities_of_a_long_chain",
                     "tests/test_holes_2026_12_27_sector.py::"
                     "test_sectors_of_several_charges",
                     "tests/test_holes_2026_12_27_sector.py::"
                     "test_parities_of_an_ising_chain")),
    # 1. The readers of an infinite chain: magnetization, density,
    # entanglement of a cut, correlation length (2026-12-24).
    Capability("infinite.entanglement", 1, _ALL,
               gate=("tests/test_infinite_readers.py::"
                     "test_aklt_entanglement_and_correlation_length",
                     "tests/test_infinite_readers.py::"
                     "test_cuts_and_profile_of_a_cell_against_a_long_chain")),
    # 1. The static structure factor, the density matrix and the counting
    # statistics of several sites, and the chemical potential of a filling
    # (2026-12-27).
    Capability("infinite.structure_factor", 1, _ALL,
               gate=("tests/test_holes_2026_12_27_infinite.py::"
                     "test_structure_factor_and_density_matrix",
                     "tests/test_holes_2026_12_27_infinite.py::"
                     "test_superposition_of_ordered_states")),
    # 1. The entropies and the mutual information of two sites of an infinite
    # chain at any distance, and the string correlator (2026-12-28).
    Capability("infinite.pair_entropy", 1, _ALL,
               gate=("tests/test_holes_2026_12_28_infinite.py::"
                     "test_pair_entropies_of_free_fermions",
                     "tests/test_holes_2026_12_28_infinite.py::"
                     "test_string_order_of_the_aklt_chain")),
    Capability("infinite.filling", 1, _ALL,
               gate=("tests/test_holes_2026_12_27_infinite.py::"
                     "test_filling_of_a_chain",)),
    # 1. The right state of lowest real part of a non-Hermitian infinite
    # chain by imaginary time, and its static readers (2026-12-27).
    Capability("infinite.non_hermitian", 1, _ALL,
               gate=("tests/test_holes_2026_12_27_infinite.py::"
                     "test_non_hermitian_ising_chain",
                     "tests/test_holes_2026_12_27_infinite.py::"
                     "test_non_hermitian_fermions_are_those_of_a_ring")),
    # 1. Thermal averages of an infinite chain: vev(T=), correlator(T=), by
    # a purified state cooled with the gates of pyitensor/itebd.py
    # (2026-12-25).
    Capability("infinite.thermal", 1, _ALL,
               gate=("tests/test_holes_2026_12_25_infnh.py::"
                     "test_thermal_ising_chain_is_that_of_free_fermions",
                     "tests/test_holes_2026_12_25_infnh.py::"
                     "test_thermal_correlators_of_free_fermions",
                     "tests/test_holes_2026_12_25_infnh.py::"
                     "test_thermal_heisenberg_chain_is_that_of_a_long_chain_"
                     "on_v3")),
    # 1. The non-Hermitian ground state by a restarted Chebyshev filter on
    # an ellipse, applied by sketched sums (nhfilter.py), reached by the
    # setting nh_gs_method="filter" (2026-12-18). Experimental until its
    # gate is read by the author. On julia_live it runs on a copy of the
    # chain on "python" (mpsjulialive/twin.py).
    Capability("nh.filter", 1, (_Y, _Y, _P), experimental=True),
    # 4. The many-body density of states (manybodydos.py): KPM on one
    # fixed Chebyshev axis, the exact trace by purification on a doubled
    # chain for a spin chain and random MPS elsewhere, with the doubling
    # certificate and the spread over the draws (2026-12-15).
    # Experimental by the author's pick of that day. julia_live since
    # 2026-12-26.
    Capability("spectrum.many_body_dos", 4, _ALL, ("get_dos",),
               experimental=True,
               gate=("tests/test_many_body_dos.py::"
                     "test_mps_dos_matches_ed",
                     "tests/test_many_body_dos.py::"
                     "test_python_matches_v3_at_larger_size",
                     "tests/test_many_body_dos.py::"
                     "test_free_fermion_dos")),
    # 2. The two-particle density matrix of a fermion chain, a thin chain
    # method over entropytk.correlationentropy (2026-12-15), read off the
    # four-point tensor for the chain's own C (on julia_live the sweep of
    # mpsjulialive/fourpoint.jl).
    Capability("correlator.two_particle_dm", 2, _ALL,
               ("get_two_particle_density_matrix",),
               gate=("tests/test_pairing_and_two_particle_dm.py::"
                     "test_two_particle_density_matrix_holds_n_i_n_j",)),
    # 2. A sum of states kept as its list of pairs (mpssum.py).
    Capability("algebra.mps_sum", 2, _ALL, ("mps_sum",),
               gate=("tests/test_mpssum.py::test_sum_matches_ed",
                     "tests/test_mpssum.py::"
                     "test_python_matches_v3_at_larger_size")),
    # 2. A state exchanged between backends, chains and storages
    # (mpsinterop.py, 2026-12-19): every entry point converts a state of
    # another backend, another session or another storage (a conserved
    # sector, dense sites) exactly, and import_mps() does it on request,
    # into the sector by a sweep of block SVDs. julia_live goes through
    # its array bridge (mpsjulialive/arrays.jl).
    Capability("state.interop", 2, _ALL, ("import_mps",),
               gate=("tests/test_mps_interop.py::"
                     "test_a_ground_state_is_used_on_the_other_backend",
                     "tests/test_mps_interop.py::"
                     "test_a_dense_state_of_definite_charge_enters_a_sector",
                     "tests/test_mps_interop.py::"
                     "test_a_ground_state_moves_at_a_larger_size")),
    # 5. vev(O, T=T) on DMRG by purification, for every chain and in a
    # conserved sector (thermalmps.py, 2026-12-24).
    Capability("thermal.vev", 5, _ALL,
               gate=("tests/test_thermal_dmrg.py::"
                     "test_thermal_average_is_the_exact_trace",
                     "tests/test_thermal_dmrg.py::"
                     "test_free_fermions_at_a_larger_size")),
    # 5. get_dynamical_correlator(T=T) on DMRG, that of the purified state
    # under H - H^T (thermalmps.thermal_correlator, 2026-12-24).
    Capability("thermal.dynamical", 5, _ALL,
               gate=("tests/test_thermal_spectrum.py::test_thermal_spectrum",
                     "tests/test_thermal_spectrum.py::"
                     "test_weight_of_free_fermions_below_and_above_a_gap")),
    # 1. The charge gap E0(N+d) - E0(N) of a fermion chain (gap.py): a
    # penalty on N, or the shifted sector when the chain holds one.
    Capability("gap.charge", 1, _ALL, ("get_charge_gap",),
               gate=("tests/test_audit_2026_12_06_misc.py::"
                     "test_charge_gap_in_an_nf_sector_is_the_shifted_sector_gap",
                     "tests/test_audit_2026_12_06_misc.py::"
                     "test_charge_gap_in_an_nf_sz_sector_takes_both_spins",
                     "tests/test_audit_2026_12_06_misc.py::"
                     "test_charge_gap_on_the_interleaved_spinful_chain",
                     "tests/test_audit_2026_12_06_leads2.py::"
                     "test_charge_gap_python_matches_v3_at_a_larger_size")),
    # 3. Biorthogonal real-time evolution after a non-Hermitian quench
    # (biorthogonalevolution.py, arXiv:2609.15099's independent scheme).
    Capability("evolution.biorthogonal", 3, _ALL,
               ("evolve_and_measure_biorthogonal",),
               gate=("tests/test_biorthogonal_evolution.py::"
                     "test_matches_exact_biorthogonal_evolution",
                     "tests/test_biorthogonal_evolution.py::"
                     "test_python_matches_v3_at_larger_size",
                     "tests/test_biorthogonal_evolution.py::"
                     "test_paper_long_range_ising_matches_exact")),
    # 1. The one-particle spectral function of an infinite chain, from the
    # window correlators of a particle and of a hole (2026-12-27).
    Capability("infinite.spectral_function", 1, _ALL,
               gate=("tests/test_holes_2026_12_27_infinite.py::"
                     "test_spectral_function_of_a_two_site_cell",)),
    # 3. Global quench of an infinite chain by iTEBD
    # (Infinite_Many_Body_Chain.evolve_and_measure, pyitensor/itebd.py),
    # from the ground state or a thermal state (2026-12-25).
    Capability("evolution.infinite", 3, _ALL,
               gate=("tests/test_holes_2026_12_25_infnh.py::"
                     "test_ising_quench_is_that_of_free_fermions",
                     "tests/test_holes_2026_12_25_infnh.py::"
                     "test_quench_of_a_random_model_is_that_of_a_long_chain",
                     "tests/test_holes_2026_12_25_infnh.py::"
                     "test_neel_quench_is_that_of_a_long_chain_on_v3")),
    # 3. The density matrix of an open chain in time
    # (Lindblad_Chain.evolve_and_measure, 2026-12-25). The doubled chain of
    # a julia_live chain is on "python".
    Capability("evolution.lindblad", 3, _ALL,
               gate=("tests/test_holes_2026_12_25_infnh.py::"
                     "test_master_equation_from_a_product_state",
                     "tests/test_holes_2026_12_25_infnh.py::"
                     "test_free_fermions_with_loss_from_a_density_wave")),
    # 3. Two-time correlators of an open chain by quantum regression, and
    # their spectrum (Lindblad_Chain.two_time_correlator and
    # get_dynamical_correlator, 2026-12-26).
    Capability("evolution.lindblad_correlator", 3, _ALL,
               gate=("tests/test_holes_2026_12_26_open.py::"
                     "test_two_time_correlators_of_free_fermions_with_gain_"
                     "and_loss",
                     "tests/test_holes_2026_12_26_open.py::"
                     "test_spectrum_of_a_steady_state")),
    # 4. A fermionic many-body cluster as the impurity of the NRG
    # (nrgspectral.py). Pure NumPy, no MPS backend; checked against dense
    # ED of the cluster with a short Wilson chain on three models. Two
    # baths (v2 or F as a pair, Gamma as a pair) are keywords of the same
    # functions: checked against block ED of the cluster with two chains
    # on the dimer and the trimer, and against one bath in its exact
    # limits. A spin impurity with one or two Kondo channels
    # (channel_spin_shell, channel_poles, channel_thermo): one channel is
    # the spin route of chain_poles bit for bit, two are checked against
    # block ED and the fixed points of the two-channel Kondo model.
    # impurity_poles and impurity_didv run on spin multiplets (nrgsu2) by
    # default when the shell allows it (su2="auto"), with one bath or two,
    # checked against the abelian route on the same shell and, with two
    # baths, against block ED.
    Capability("stm.nrg_cluster", 4, (_A, _A, _A),
               functions=("nrgspectral:fermion_impurity_shell",
                          "nrgspectral:dense_cluster_blocks",
                          "nrgspectral:impurity_poles",
                          "nrgspectral:impurity_didv",
                          # the same route on spin multiplets (SU(2))
                          "nrgsu2:spin_cluster_shell",
                          "nrgsu2:cluster_shell",
                          "nrgsu2:dense_cluster_blocks",
                          "nrgsu2:fermion_impurity_shell",
                          "nrgsu2:multiplets",
                          "nrgsu2:spectral_poles",
                          "nrgsu2:impurity_poles",
                          "nrgspectral:channel_spin_shell",
                          "nrgspectral:channel_poles",
                          "nrgspectral:channel_thermo",
                          "nrgspectral:channel_critical_coupling",
                          "ysr:get_impurity_thermodynamics",
                          # two contacts on one metal, even and odd channels
                          "sharedbath:even_odd_shell",
                          "sharedbath:shared_bath_poles",
                          "sharedbath:shared_bath_didv"),
               experimental=True,
               gate=("tests/test_impurity_cluster_nrg.py::"
                     "test_spin_cluster_as_a_fermion_cluster",
                     "tests/test_impurity_cluster_nrg.py::"
                     "test_anderson_level_against_dense_ed",
                     "tests/test_impurity_cluster_nrg.py::"
                     "test_cluster_against_dense_ed",
                     "tests/test_impurity_cluster_nrg.py::"
                     "test_peak_on_a_doublet_and_dip_on_a_singlet",
                     "tests/test_impurity_cluster_nrg.py::"
                     "test_friedel_sum_rule_of_the_anderson_level",
                     "tests/test_nrgsu2.py::"
                     "test_anderson_level_equals_the_abelian_route",
                     "tests/test_nrgsu2.py::"
                     "test_hubbard_cluster_equals_the_abelian_route",
                     "tests/test_nrgsu2.py::"
                     "test_kondo_spins_equal_the_abelian_route",
                     "tests/test_nrgsu2.py::"
                     "test_untruncated_poles_equal_dense_ed",
                     "tests/test_nrgsu2.py::"
                     "test_auto_route_gives_the_curves_of_the_abelian_route",
                     "tests/test_nrgsu2.py::"
                     "test_stop_rule_of_the_fixed_point_equals_the_abelian_"
                     "route",
                     "tests/test_nrgsu2_two_bath.py::"
                     "test_two_baths_on_multiplets_against_block_ed",
                     "tests/test_nrgsu2_two_bath.py::"
                     "test_two_baths_on_multiplets_equal_the_abelian_route",
                     "tests/test_impurity_cluster_nrg_two_bath.py::"
                     "test_two_baths_against_block_ed",
                     "tests/test_impurity_cluster_nrg_two_bath.py::"
                     "test_one_orbital_on_both_baths_is_one_bath",
                     "tests/test_impurity_cluster_nrg_two_bath.py::"
                     "test_friedel_sum_rule_with_two_baths",
                     "tests/test_nrg_spin_channels.py::"
                     "test_two_channels_against_block_ed",
                     "tests/test_nrg_spin_channels.py::"
                     "test_two_channel_kondo_entropy",
                     "tests/test_nrg_interleaved.py::"
                     "test_interleaved_against_block_ed",
                     "tests/test_nrg_interleaved.py::"
                     "test_interleaved_spin_route_against_block_ed",
                     "tests/test_shared_bath_nrg.py::"
                     "test_uncorrelated_contacts_are_two_independent_baths",
                     "tests/test_shared_bath_nrg.py::"
                     "test_contacts_at_one_point_couple_one_combination",
                     "tests/test_shared_bath_nrg.py::"
                     "test_far_contacts_approach_two_baths_as_the_square_"
                     "of_f",
                     "tests/test_shared_bath_nrg.py::"
                     "test_free_cluster_is_its_single_particle_problem",
                     "tests/test_shared_bath_nrg.py::"
                     "test_chains_give_the_continuum_of_the_shared_metal",
                     "tests/test_holes_2026_12_27_imp.py::"
                     "test_spin_spectra_and_thermodynamics_against_dense_ed",
                     # three baths, interleaved, with a length per chain
                     "tests/test_impurity_cluster_nrg_three_bath.py::"
                     "test_three_baths_against_block_ed",
                     "tests/test_impurity_cluster_nrg_three_bath.py::"
                     "test_a_third_bath_with_gamma3_zero_is_two_baths",
                     "tests/test_impurity_cluster_nrg_three_bath.py::"
                     "test_uncoupled_levels_are_one_bath_each_untruncated",
                     "tests/test_impurity_cluster_nrg_three_bath.py::"
                     "test_free_cluster_is_its_single_particle_problem",
                     "tests/test_impurity_cluster_nrg_three_bath.py::"
                     "test_three_baths_on_multiplets_equal_the_abelian_"
                     "route",
                     "tests/test_impurity_cluster_nrg_three_bath.py::"
                     "test_a_gapped_orbital_converges_with_the_length_of_"
                     "its_chain",
                     # adaptive broadening (2026-12-20)
                     "tests/test_nrg_adaptive_slopes.py::"
                     "test_slopes_of_an_anderson_orbital_equal_dense_ed",
                     "tests/test_nrg_adaptive_slopes.py::"
                     "test_slopes_of_a_resonant_level_are_the_one_body_"
                     "slopes",
                     "tests/test_nrg_adaptive_broadening.py::"
                     "test_one_width_per_pole_is_the_kernel_of_each_pole_"
                     "alone",
                     "tests/test_nrg_adaptive_broadening.py::"
                     "test_cells_give_the_curve_of_the_raw_poles",
                     "tests/test_nrg_adaptive_broadening.py::"
                     "test_the_resonant_level_against_the_continuum",
                     # phase 3: the stores, several baths, multiplets
                     "tests/test_nrg_adaptive_routes.py::"
                     "test_every_store_gives_the_same_poles_and_"
                     "sensitivities",
                     "tests/test_nrg_adaptive_routes.py::"
                     "test_three_baths_give_the_motion_of_their_poles",
                     "tests/test_nrg_adaptive_routes.py::"
                     "test_a_hamiltonian_that_is_its_own_derivative_with_"
                     "several_baths",
                     "tests/test_nrg_adaptive_routes.py::"
                     "test_a_bath_at_zero_coupling_leaves_the_poles_of_the_"
                     "others",
                     "tests/test_nrg_adaptive_routes.py::"
                     "test_impurity_didv_of_two_baths_with_the_second_at_"
                     "zero_coupling",
                     "tests/test_nrg_adaptive_routes.py::"
                     "test_multiplets_carry_the_slopes_of_the_abelian_route",
                     "tests/test_nrg_adaptive_routes.py::"
                     "test_the_curves_of_several_baths_on_multiplets",
                     "tests/test_nrg_adaptive_broadening.py::"
                     "test_the_route_on_multiplets_gives_the_adaptive_"
                     "curve")),
    # 4. The STM spectrum with a superconducting bath by the exact NRG,
    # Route A of docs/nrg_pairing_plan.md (nrgpairing.py): the rotated
    # frame at particle-hole symmetry, where the pairing is a staggered
    # potential and the charge of the frame is conserved. Pure NumPy, no
    # MPS backend. Reached by ysr.get_stm_spectrum(submode="NRG") on a
    # chain with a gap (kondo_chain, spin_chain_on_metal with one lead),
    # and by its functions for spins and for clusters (an Anderson level,
    # a bipartite cluster). Checked against dense ED of the physical model
    # with the pairing written out, for spins, a level with the vertex
    # d^dag + q f^dag_0 and a two-orbital cluster, at T = 0 and T > 0,
    # on spin multiplets against the abelian labels, and the subgap
    # energy against DMRG sector solves on 20 sites. Experimental
    # until the author reads its gate. Route B, the general one (the
    # labels (Q mod 2, 2Sz), for an asymmetric band, potential scattering
    # or an Anderson level at any eps_d), runs through routeb_poles,
    # routeb_anderson_poles and pairing_spectrum(route=), on spin
    # multiplets (Q mod 2, 2S) at zero field, checked against dense ED of
    # the physical model, against Route A on the flat band and against
    # its abelian labels; the public entry of ysr takes it for a lead
    # given by hand (spin_chain_on_metal(wilson=)), checked against ED.
    # Since 2026-12-26 the other chains of ysr take Route B too, on the
    # start shell of ysrtk/metalnrg.py: a spin above 1/2 with Dz, an
    # Anderson level, two leads, and two spins on one superconductor.
    Capability("stm.nrg_pairing", 4, (_A, _A, _A),
               functions=("nrgpairing:pairing_poles",
                          "ysr:get_anomalous_spectrum",
                          "nrgpairing:pairing_spectrum",
                          "nrgpairing:cluster_pairing_poles",
                          "nrgpairing:chain_stm_spectrum",
                          "nrgpairing:routeb_poles",
                          "nrgpairing:routeb_anderson_poles"),
               experimental=True,
               gate=("tests/test_nrg_pairing.py::"
                     "test_untruncated_route_a_equals_physical_ed",
                     "tests/test_nrg_pairing.py::"
                     "test_kondo_chain_with_a_gap_against_its_ed_stm_"
                     "spectrum",
                     "tests/test_nrg_pairing.py::"
                     "test_subgap_energy_is_that_of_the_sector_solves",
                     "tests/test_nrg_pairing_cluster.py::"
                     "test_anderson_level_against_physical_ed",
                     "tests/test_nrg_pairing_cluster.py::"
                     "test_bipartite_cluster_against_physical_ed",
                     "tests/test_nrg_pairing_su2.py::"
                     "test_multiplets_give_the_poles_of_the_abelian_route",
                     "tests/test_nrg_pairing_stm.py::"
                     "test_the_public_route_is_route_a_on_the_record_of_"
                     "the_chain",
                     "tests/test_nrg_pairing_stm.py::"
                     "test_route_a_against_dmrg_at_a_larger_size",
                     "tests/test_nrg_pairing_stm.py::"
                     "test_the_public_route_on_a_short_chain_is_ed",
                     "tests/test_nrg_pairing_routeb.py::"
                     "test_untruncated_route_b_equals_physical_ed",
                     "tests/test_nrg_pairing_routeb.py::"
                     "test_anderson_vertex_with_q_against_physical_ed",
                     "tests/test_nrg_pairing_routeb.py::"
                     "test_route_a_and_route_b_give_one_curve",
                     "tests/test_nrg_pairing_routeb.py::"
                     "test_route_b_on_multiplets_is_the_abelian_route_b",
                     "tests/test_nrg_pairing_stm.py::"
                     "test_a_lead_given_by_hand_is_route_b_and_ed",
                     "tests/test_holes_2026_12_26_imp.py::"
                     "test_a_gapped_start_shell_against_dense_ed",
                     "tests/test_holes_2026_12_26_imp.py::"
                     "test_two_spins_on_one_superconducting_lattice",
                     "tests/test_holes_2026_12_26_imp.py::"
                     "test_two_leads_with_no_exchange_between_their_"
                     "spins",
                     "tests/test_holes_2026_12_27_imp.py::"
                     "test_large_spins_on_a_metal_against_dense_ed",
                     "tests/test_holes_2026_12_27_imp.py::"
                     "test_the_anomalous_spectrum_against_dense_ed")),
    # 4. The same cluster with an MPS head in place of the exact first
    # shell (nrgclustermps.py): DMRG in (Nf, 2Sz) sectors on the cluster
    # and the first Wilson sites, handed over to the NRG tail. Needs
    # sectors, so v3 and "python"; julia_live solves on a "python" copy
    # and says so, v2 is refused. Checked
    # against the exact-shell route on two clusters and both backends;
    # no test compares v3 with "python" at a larger size yet.
    Capability("stm.nrg_cluster_mps", 4, (_Y, _Y, _P),
               functions=("nrgclustermps:cluster_head_chain",
                          "nrgclustermps:charge_scan",
                          "nrgclustermps:tail_poles",
                          "nrgclustermps:head_tail_poles",
                          "nrgclustermps:cluster_poles",
                          "nrgclustermps:cluster_didv",
                          "nrgclustermps:didv_from_twists",
                          "nrgclustermps:finish_task"),
               experimental=True,
               gate=("tests/test_nrgclustermps.py::"
                     "test_whole_block_handover_is_the_exact_route",
                     "tests/test_nrgclustermps.py::"
                     "test_truncated_handover_against_the_exact_route",
                     "tests/test_nrgclustermps.py::"
                     "test_joined_basis_with_task_against_the_exact_route",
                     "tests/test_nrgclustermps_api.py::"
                     "test_cluster_poles_against_the_exact_shell",
                     # adaptive broadening (2026-12-20)
                     "tests/test_nrg_adaptive_task.py::"
                     "test_the_seed_of_a_whole_block_cluster_hand_over_is_"
                     "the_exact_route",
                     "tests/test_nrg_adaptive_task.py::"
                     "test_a_deferred_task_with_and_without_the_derivative_"
                     "arrays")),
    # 4. The spectral function of a spin by the exact-shell NRG
    # (nrgspectral.spin_spectrum for a spin cluster, impurity_spin_spectrum
    # for a fermionic cluster): an operator that keeps the fermion parity
    # takes the commutator, chi''(w)/pi, with its two halves (the
    # correlation functions) kept apart, on the abelian route and on spin
    # multiplets (rank 1). Pure NumPy, no MPS backend. Checked against
    # dense ED in a field and at T > 0, on multiplets against the abelian
    # route, and against the Korringa-Shiba relation and the static
    # susceptibility. Experimental until the author reads its gate.
    Capability("stm.nrg_spin", 4, (_A, _A, _A),
               functions=("nrgspectral:spin_spectrum",
                          "nrgspectral:impurity_spin_spectrum",
                          "nrgspectral:spin_correlations",
                          "ysr:get_spin_spectrum"),
               experimental=True,
               gate=("tests/test_nrg_spin_spectrum.py::"
                     "test_spin_cluster_against_dense_ed",
                     "tests/test_nrg_spin_spectrum.py::"
                     "test_fermion_cluster_against_dense_ed",
                     "tests/test_nrg_spin_spectrum.py::"
                     "test_decoupled_tail_truncated_equals_short_chain",
                     "tests/test_nrg_spin_spectrum.py::"
                     "test_spins_on_multiplets_equal_the_abelian_route",
                     "tests/test_nrg_spin_spectrum.py::"
                     "test_static_susceptibility_is_the_response_to_a_"
                     "local_field",
                     "tests/test_nrg_spin_spectrum.py::"
                     "test_static_susceptibility_at_finite_temperature",
                     "tests/test_nrg_spin_spectrum.py::"
                     "test_the_curve_of_chi_at_finite_temperature",
                     "tests/test_nrg_spin_spectrum.py::"
                     "test_korringa_shiba_relation_of_the_anderson_level",
                     "tests/test_holes_2026_12_27_imp.py::"
                     "test_spin_spectra_on_superconductors_against_dense_ed",
                     # the cross spectra of two spins (pairs=)
                     "tests/test_nrg_spin_correlations.py::"
                     "test_cross_spectra_against_dense_ed",
                     "tests/test_nrg_spin_correlations.py::"
                     "test_spin_of_two_orbitals_is_the_sum_of_their_spins",
                     "tests/test_nrg_spin_correlations.py::"
                     "test_total_spin_of_a_decoupled_cluster_has_no_"
                     "dynamics")),
    # 5. The spectral function of a charge pseudospin by the exact-shell
    # NRG (nrgspectral.impurity_charge_spectrum): eta^z = (n - 1)/2 and
    # the pair operator c^dag_up c^dag_dn of a set of orbitals of a
    # fermionic cluster, the commutator and its two halves as for a spin,
    # on the abelian route and on spin multiplets (rank 0). Pure NumPy, no
    # MPS backend. Checked against dense ED in a field and at T > 0, on
    # multiplets against the abelian route, against the particle-hole map
    # that takes a level at U < 0 to a level at -U in a field, and against
    # the response of <n> to the level energy. Experimental until the
    # author reads its gate.
    Capability("stm.nrg_charge", 4, (_A, _A, _A),
               functions=("nrgspectral:impurity_charge_spectrum",),
               experimental=True,
               gate=("tests/test_nrg_charge_spectrum.py::"
                     "test_charge_cluster_against_dense_ed",
                     "tests/test_nrg_charge_spectrum.py::"
                     "test_charges_on_multiplets_equal_the_abelian_route",
                     "tests/test_nrg_charge_spectrum.py::"
                     "test_attractive_level_pseudospin_is_the_repulsive_"
                     "level_spin",
                     "tests/test_nrg_charge_spectrum.py::"
                     "test_public_charge_curves_are_the_spin_curves_of_the_"
                     "mapped_level",
                     "tests/test_nrg_charge_spectrum.py::"
                     "test_static_charge_susceptibility_is_the_response_to_"
                     "the_level")),
    # 6. The spectral function of an orbital pseudospin by the exact-shell
    # NRG (nrgspectral.impurity_orbital_spectrum): tau^z = (n_a - n_b)/2
    # and tau^+ = sum_s c^dag_as c_bs of two orbitals of a fermionic
    # cluster, the commutator and its halves as for a spin, rank 0 on
    # multiplets. Pure NumPy, no MPS backend. Checked against dense ED,
    # against the total spin at the SU(4) point of two orbitals on two
    # baths, and against the isothermal susceptibility of a decoupled
    # cluster. Experimental until the author reads its gate.
    Capability("stm.nrg_orbital", 4, (_A, _A, _A),
               functions=("nrgspectral:impurity_orbital_spectrum",),
               experimental=True,
               gate=("tests/test_nrg_orbital_spectrum.py::"
                     "test_orbital_pseudospin_against_dense_ed",
                     "tests/test_nrg_orbital_spectrum.py::"
                     "test_su4_orbital_pseudospin_is_the_total_spin",
                     "tests/test_nrg_orbital_spectrum.py::"
                     "test_static_of_tau_plus_subtracts_its_mean")),
    # 7. A Josephson junction by the exact NRG (nrgpairing.junction_poles,
    # junction_spectrum, josephson_current): a fermion cluster whose
    # orbitals couple to up to three superconducting leads, each with its
    # own gap and phase, on Route B with a complex pairing. Pure NumPy, no
    # MPS backend. Checked against dense ED of the physical model with
    # complex pairings, on both routes, at U = 0 against the
    # Bogoliubov-de Gennes poles and ground energy of the same chains, and
    # against the gauge identities of the phases. Experimental until the
    # author reads its gate.
    Capability("stm.nrg_junction", 4, (_A, _A, _A),
               functions=("nrgpairing:junction_poles",
                          "nrgpairing:junction_spectrum",
                          "nrgpairing:josephson_current"),
               experimental=True,
               gate=("tests/test_nrg_junction.py::"
                     "test_untruncated_junction_equals_physical_ed",
                     "tests/test_nrg_junction.py::"
                     "test_the_phase_enters_through_its_differences_only",
                     "tests/test_nrg_junction.py::"
                     "test_free_level_is_the_bdg_of_the_same_chains",
                     "tests/test_nrg_junction.py::"
                     "test_the_josephson_current_of_a_free_level_is_the_"
                     "bdg_one")),
)

CAPABILITIES = {}
for _c in _ROWS_BEFORE_GATE + _ROWS_SINCE_GATE:
    if _c.key in CAPABILITIES:
        raise ValueError("capability %r is listed twice" % (_c.key,))
    CAPABILITIES[_c.key] = _c
del _c


# The rows that are stable without naming their gate tests: those that
# existed when the gate was introduced. A row added later is never in
# this set. The set can only shrink (tests/test_capabilities.py pins its
# size): a row leaves it when its gate tests are written down in gate=,
# or when it is marked experimental.
GRANDFATHERED = frozenset(c.key for c in _ROWS_BEFORE_GATE
                          if not c.gate and not c.experimental)


# Public chain methods that set up or read the chain and compute no
# physics of their own, so they have no status per backend.
INFRASTRUCTURE = frozenset((
    "initialize", "restart", "run", "get_mode",
    "setup_cpp", "setup_python", "setup_julia",
    "set_hamiltonian", "get_hamiltonian", "get_operator",
    "get_ED_obj", "get_pychain", "test_ED", "test",
    "generate_bilinear", "get_logdimension",
))

# Public chain methods that compute something and have no row yet. Each
# one is a gap of the table: nothing states or checks its status per
# backend. The set can only shrink (tests/test_capabilities.py pins its
# size); a new method goes into a row of the table and not in here.
UNLISTED = frozenset((
    # the state the chain holds
    "set_gs", "set_initial_wf", "set_initial_wf_guess", "get_gs_manifold",
    "get_gs_degeneracy", "random_mps", "scale_mps",
    # sectors
    "get_sector_charge_operators", "set_sector_penalty",
    # operators
    "is_hermitian", "is_zero_operator", "operator_norm", "bandwidth",
    "lowest_eigenvalue", "inverse_trace", "get_full_matrix", "get_heff",
    "get_effective_hamiltonian", "get_full_hamiltonian", "get_kpm_scale",
    # expectation values and correlators
    "vev_MB", "excited_vev", "excited_vev_MB", "vev_spinless",
    "excited_vev_spinless", "get_correlator_spinless", "SS",
    "get_full_SS_correlator", "get_magnetization", "get_density",
    "get_density_spinless", "get_density_spinful",
    "get_density_fluctuation", "get_density_fluctuation_spinless",
    "get_density_fluctuation_spinful", "get_pairing", "get_onsite_pairing",
    "get_gr",
    # entanglement
    "get_site_entropy", "get_pair_entropy", "get_mutual_information",
    "get_correlation_eigenvalues", "get_correlation_entropy",
    "get_correlated_orbitals", "get_correlated_density",
    # dynamics
    "get_dynamical_correlator_MB", "get_dynamical_correlator_moments",
    "get_distribution", "get_distribution_moments",
    # Kondo physics
    "get_kondo_cloud", "get_kondo_screening",
))


def status(key, backend):
    """The status of capability `key` on `backend`, one of STATUSES."""
    return CAPABILITIES[key].status[backend]


def supports(key, backend):
    """True when `backend` can run capability `key`, in full or in part."""
    return status(key, backend) in (YES, PARTIAL)


def roadmap_cells(key):
    """The status cells of the ROADMAP.md row of `key`, in column order."""
    return tuple(ROADMAP_MARKS[status(key, b)] for b in BACKENDS)


def owner(method):
    """Where a public chain method is accounted for: the key of its row,
    "INFRASTRUCTURE", "UNLISTED", or None when it is in none of them."""
    for cap in CAPABILITIES.values():
        if method in cap.methods:
            return cap.key
    if method in INFRASTRUCTURE:
        return "INFRASTRUCTURE"
    if method in UNLISTED:
        return "UNLISTED"
    return None


# The experimental rows that already warned in this process.
_warned = set()


def reset_experimental_warnings():
    """Forget which experimental rows warned, so that each warns again."""
    _warned.clear()


def warn_experimental(key, what=None, stacklevel=2):
    """Warn, once per process, when capability `key` is experimental.

    Call it at the branch that runs the capability when the row has no
    method of its own (a submode, a setting such as cvm_solver). `what`
    is the call as the user wrote it, for the message."""
    cap = CAPABILITIES[key]
    if not cap.experimental or key in _warned:
        return
    _warned.add(key)
    warnings.warn(
        "%s is experimental (capability %r): its validation tests (ED on "
        "two models and a second MPS backend at a larger size) are not "
        "written down yet, so check its result against an independent "
        "calculation. Silence this with warnings.simplefilter(\"ignore\", "
        "dmrgpy.capabilities.ExperimentalWarning)."
        % (what or "This method", key),
        ExperimentalWarning, stacklevel=stacklevel + 1)


def experimental(key):
    """Decorator of an entry point of capability `key`.

    The decorated function warns once per process, with
    ExperimentalWarning, while the row of `key` is experimental, and is
    silent once the row is stable. The row is the only switch: a method
    graduates by an edit of the table, and the decorator stays."""
    if key not in CAPABILITIES:
        raise KeyError("no capability %r in the table" % (key,))

    def decorate(function):
        @functools.wraps(function)
        def wrapper(*args, **kwargs):
            warn_experimental(key, what=function.__name__ + "()",
                              stacklevel=2)
            return function(*args, **kwargs)
        wrapper.__capability__ = key
        return wrapper
    return decorate
