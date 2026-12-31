---
paths:
  - "src/dmrgpy/manybodychain.py"
  - "src/dmrgpy/groundstate.py"
  - "src/dmrgpy/mode.py"
  - "src/dmrgpy/sites.py"
  - "src/dmrgpy/vev.py"
  - "src/dmrgpy/excited.py"
  - "src/dmrgpy/edtk/edchain.py"
  - "src/dmrgpy/statefile.py"
  - "src/dmrgpy/mpsinterop.py"
  - "tests/test_mps_interop.py"
  - "tests/test_audit_2026_12_06_edstate.py"
  - "src/dmrgpy/entropy.py"
  - "src/dmrgpy/entropytk/**"
  - "src/dmrgpy/mpsjulialive/groundstate.py"
  - "src/dmrgpy/mpsjulialive/get_gs.jl"
  - "tests/test_audit_*session*.py"
  - "tests/test_audit_*groundstate*.py"
  - "tests/test_audit_*construction*.py"
  - "tests/test_audit_*fluctuation*.py"
  - "tests/test_audit_2026_09_25b_julia.py"
  - "tests/test_audit_2026_10_23*.py"
  - "tests/test_audit_2026_11_21_corrmat.py"
  - "tests/test_restart_drops_session_state.py"
  - "src/dmrgpy/entanglement.py"
  - "src/dmrgpy/bosonchain.py"
  - "tests/test_audit_2026_12_13_entangle.py"
  - "src/dmrgpy/densitymatrix.py"
  - "src/dmrgpy/manybodydos.py"
  - "src/dmrgpy/fermionchain.py"
  - "src/dmrgpy/fermionicparity.py"
  - "src/dmrgpy/operatornames.py"
  - "src/dmrgpy/edtk/sectorbuild.py"
  - "src/dmrgpy/edtk/eigenblocks.py"
  - "src/dmrgpy/pyfermion/mbfermion.py"
  - "src/dmrgpy/gap.py"
  - "src/dmrgpy/degeneracy.py"
  - "src/dmrgpy/topology.py"
  - "src/dmrgpy/meanfield.py"
  - "src/dmrgpy/effectivehamiltonian.py"
  - "tests/test_audit_2026_12_23_ed.py"
  - "tests/test_audit_2026_12_23_esrent.py"
  - "tests/test_audit_2026_12_23_gslayer.py"
  - "tests/test_audit_2026_12_23_models.py"
  - "tests/test_audit_2026_12_23_pyreal.py"
  - "tests/test_audit_2026_12_23_readers*.py"
  - "tests/test_audit_2026_12_23_scaling.py"
  - "tests/test_audit_2026_12_23_smallmods.py"
  - "tests/test_audit_2026_12_23_hunt5a.py"
  - "tests/test_audit_2026_12_23_interop9.py"
  - "tests/test_audit_2026_12_23_small9.py"
  - "tests/test_audit_2026_12_23_sweeps9.py"
  - "tests/test_audit_2026_12_23_cert10.py"
  - "tests/test_audit_2026_12_23_edge10.py"
  - "tests/test_audit_2026_12_23_certs11.py"
  - "tests/test_audit_2026_12_23_sector12.py"
  - "tests/test_audit_2026_12_23_last13.py"
  - "src/dmrgpy/correlator.py"
  - "src/dmrgpy/multioperatortk/staticoperator.py"
  - "src/dmrgpy/pyboson/boson.py"
  - "tests/test_audit_2026_12_23_blocks15.py"
  - "tests/test_audit_2026_12_23_sectors14.py"
  - "tests/test_audit_2026_12_23_constant16.py"
  - "tests/test_audit_2026_12_23_operators14.py"
  - "tests/test_audit_2026_12_23_levels18.py"
  - "tests/test_audit_2026_12_23_mpo19.py"
  - "tests/test_audit_2026_12_23_carry20.py"
  - "tests/test_audit_2026_12_23_keys21.py"
  - "tests/test_audit_2026_12_24_hunt.py"
  - "tests/test_audit_2026_12_30_leads.py"
  - "tests/test_audit_2026_12_25_state.py"
  - "tests/test_audit_2026_12_25_spectra.py"
  - "tests/test_audit_2026_12_25_review_core.py"
  - "tests/test_audit_2026_12_25_cppdelta.py"
  - "tests/test_audit_2026_12_25_excited.py"
  - "tests/test_audit_2026_12_25_review_two.py"
  - "tests/test_audit_2026_12_25_nstatic.py"
  - "tests/test_audit_2026_12_30_core.py"
---

# Ground state, session, dispatch and static observables

These are durable rules the hole hunts left, with the mechanism and the
numbers, each first in one line and then in full. Each rule names the test
that pins it. Do not undo one without reading its finding in
`docs/audit_*.md` first. The file loads when `manybodychain.py`,
`groundstate.py`, `mode.py`, `sites.py`, `vev.py` or a file under
`entropytk/` is read or edited.

## The rules in one line

Each durable rule of the hole hunts in one line, with the test that
pins it. The rules in full, with the mechanism and the numbers, are
below.

- A set state that no read has taken is only a start after
  `set_hamiltonian(H, restart=False)`; it is never the answer for the new H
  (`test_audit_2026_12_24_hunt.py`).
- After `promote_to_dense()` the reference of SECTOR is the sector whose state
  the chain still holds (`groundstate.promoted_sector`, keyed on the state
  itself), and not a state "of the caller", which would refuse a multiplet
  (`test_audit_2026_12_24_hunt.py::test_sector_spectrum_of_a_promoted_chain`).
- On a chain that answers by ED every setter and `gs_energy(wf0=)` take an ED
  state and refuse an MPS (`groundstate._require_ed_state`); a DMRG start
  refuses an ED state, while `set_gs()` of an ED state on a DMRG chain is the
  state of its `mode="ED"` calls only
  (`test_a_state_set_on_an_ed_chain_is_measured`,
  `test_audit_2026_12_25_state.py::test_a_state_of_the_other_solver_is_refused`).
- `_reset_dmrg_state` (a change of backend) drops every cache that holds the old
  session, the key of the H sent too: a session of v3 does not pickle
  (`test_audit_2026_12_30_core.py::test_chain_that_changed_backend_pickles`).
- The search of `get_excited` takes the state of the chain as its first level, so a
  state set by hand that is no eigenstate (variance above `EXCITED_VARIANCE_BOUND`)
  gives no levels: a copy of the chain is solved then, with one warning, and the
  chain keeps its state. Do NOT do this for `submode="EX"` (`from_held=True`), whose
  basis has to hold the state it measures
  (`test_audit_2026_12_30_core.py::test_levels_with_a_state_that_is_no_eigenstate`,
  `::test_levels_from_an_eigenstate_set_by_hand`).
- `restart()` is a cold start on every backend; only `restart=False` or an
  explicit start keeps a warm state (`test_restart_drops_session_state.py`).
- The sparse levels of ED are complete only after the proof round of
  `algebra._deflated_lowest_hermitian`; do NOT return the list of one ARPACK
  call, and do NOT loosen its tolerance
  (`test_ed_degenerate_levels.py::test_a_level_lost_by_the_first_round_is_recovered`).
- A state becomes the chain's normalized (`groundstate.unit_copy`), and a
  zero state raises (`test_audit_2026_09_25b_session.py`).
- Every correlator starts from `ground_state_on_session`, so it measures a
  state the caller set (`groundstate.mark_injected`) and not the session's
  own (`test_audit_2026_09_24b_groundstate.py`,
  `test_audit_2026_09_24c_session.py`).
- `groundstate.stored_answer_holds` is the one condition under which
  `gs_energy`/`get_gs` return a stored answer
  (`test_audit_2026_09_25b_session.py`).
- `minimum_energy()` never sweeps a state the session holds without its
  energy (`test_audit_2026_09_24c_session.py`).
- An energy variance is `vev.energy_variance`, never `<H^2>-<H>^2` through
  `vev(npow=2)`; for the chain's own H on v3 and `"python"` it is read
  from the session's MPO (`groundstate.session_energy_variance`), and by
  the applied residual where that is at the rounding of E^2; do NOT drop
  this fallback (`test_audit_2026_09_24c_fluctuation.py`,
  `test_audit_2026_12_23_scaling.py`).
- A chain constructor keyword is a setting of the allowlist
  `sites.SETTINGS`, assigned after `initialize()`; anything else raises
  (`test_audit_2026_09_25_construction.py`,
  `test_audit_2026_09_25b_construction.py`).
- `mode.resolve_mode` lets only a chain pinned to `"ED"` override a call's
  `mode=` (`test_audit_2026_09_25b_construction.py`).
- The DMRG `vev` has no `**kwargs`: an unknown keyword raises, and `T>0` is
  the purified average (`test_audit_2026_10_23.py`, `test_thermal_dmrg.py`).
- `gs_energy_generalized` refuses a metric it cannot use, by a Python
  exception on every backend, and the entropy of a site or a pair is that
  of the normalized state (`test_audit_2026_10_23_leads.py`).
- `gs_energy_generalized` starts from a random state and certifies lambda
  by the lowest eigenvalue of H - lambda*A from an independent cold solve,
  going on from that state while it is negative; do NOT warm-start it from
  the state of the session, and do NOT drop the certificate
  (`test_audit_2026_12_23_gslayer.py::test_generalized_eigenvalue_of_a_solved_chain`,
  `::test_generalized_certificate_leaves_a_wrong_sector`).
- `gs_energy_generalized` of a Hermitian H goes to ED where `gs_energy` does
  (`_generalized_ed`), and a non-Hermitian one too since 2026-12-26, on one
  site, on 2 sites of v3 and without an extension: after NH-DMRG on 2 sites of
  v3 the averages were those of the ground state
  (`test_dmrg_generalized.py`, `test_holes_2026_12_26_open.py`).
- The state of `gs_energy_generalized` is not a ground state of H
  (`groundstate.generalized_state`): no plain solve sweeps from it, no
  backend switch carries it, and SECTOR refuses it unless it is the ground
  state of its sector
  (`test_audit_2026_12_23_hunt5a.py::test_plain_solve_after_a_generalized_one`,
  `::test_sector_correlator_after_a_generalized_solve`).
- `gs_energy()` of a non-Hermitian H refuses a keyword its solver does not
  read (`groundstate._nh_solver_keywords`), and `get_gs(best=True)` keeps
  the whole solve it chose, left state and certificate included
  (`test_audit_2026_12_23_hunt5a.py::test_non_hermitian_ground_state_refuses_an_unread_keyword`,
  `::test_best_of_n_non_hermitian_solves`).
- A charge of a sector may be defined modulo n only (`Pf`, `T`): add charges
  with `charge.shifted` or `siteset.wrap`, never as plain integers, and keep
  such a name out of `get_sector_charge_operators`
  (`test_holes_2026_12_26_sector.py::test_parity_sectors_of_a_paired_chain`).
- Whatever changes the conserved sector or H drops the ED object
  (`_drop_ED_obj` or `restart()`), since it carries both
  (`test_audit_2026_12_23_gslayer.py::test_ed_leaves_the_sector_with_promote_to_dense`).
- `get_gs(best=True, n=k)` always makes k solves from fresh random starts,
  whatever state the chain holds
  (`test_audit_2026_12_23_gslayer.py::test_best_of_n_solves_replaces_a_stored_state`).
- An expectation value on a state is the sandwich <n|O|n> (`wf.aMb`),
  never <n|(O|n>) through a product truncated to maxm; the purified
  excited states read <i|H|j> with one MPO built once
  (`test_audit_2026_12_23_gslayer.py::test_excited_vev_is_the_exact_sandwich`,
  `test_audit_2026_12_23_scaling.py::test_purified_levels_are_the_ed_ones`).
- `julia_live` starts every DMRG solve from a random MPS, so its solves
  vary run to run by solver noise (`test_audit_2026_09_25b_julia.py`).
- `julia_live` gives `dmrg()` 5 Krylov vectors per pair of sites and 12 for the
  excited states, not the 3 of ITensorMPS: with 3 a random start ended 5e-3 above
  the ground state after 12 sweeps, since the wrong charge sectors drain slowly
  (`test_holes_2026_12_26_julia.py::test_ground_state_from_random_starts`).
- A Hermitian ground-state solve on v3, `"python"` and `julia_live` checks the
  energy change of its last sweep against `GS_SWEEP_TOL` = 1e-9 of the scale of H, and of at
  most ten times its moving terms (`groundstate.sweep_tolerance`), since a
  large penalty in H otherwise hides a solve that is a gap too high. It warns
  naming `nsweeps` (or `maxm`) and keeps `chain.gs_certificate`; do NOT loosen
  it to quiet a test, and do NOT go back to the full scale
  (`test_gs_convergence_check.py`,
  `test_audit_2026_12_25_cppdelta.py::test_a_wrong_energy_under_a_penalty_warns`).
- The cutoff of the sweeps goes down with the share of the moving terms when H
  has far larger diagonal ones (`groundstate.sweep_cutoff`), since the weight
  that a split drops costs up to that diagonal
  (`test_holes_2026_12_28_core.py::test_cutoff_under_a_penalty`). A check that
  reads the terms of H takes them from `groundstate.hamiltonian_terms`, not
  from `self.hamiltonian`: an H of `toMPO()` was skipped, and its solve in a
  sector stayed in the wrong block
  (`test_holes_2026_12_28_core.py::test_sector_solve_with_the_hamiltonian_as_an_mpo`).
- Whether a term of H moves something is asked of its factors site by site
  (`canonical.moves_nothing`), not of each name: Cdag C is a density. The v3
  session reads names only, so `groundstate._send_scales` renames such a term
  (`test_holes_2026_12_28_core.py::test_penalty_written_with_creation_and_annihilation`).
- `rediagonalize` (`algebra/krylov.py`, the purification of `get_excited`) takes
  the overlaps of the states in and the energies relative to the first. Do NOT
  go back to the plain matrix of H: the states are orthogonal to about 1e-6, and
  a penalty of 1e6 made that an error of 1e-2 and more with no warning
  (`test_holes_2026_12_28_core.py::test_levels_and_gap_under_a_penalty_of_two_equal_fillings`).
  It takes the matrix as Hermitian, which its caller knows of H. Do NOT test the
  matrix again: its rounding is that of the largest terms of H and its size that
  of the levels, so under a penalty of 5e9 the general eigensolver ran, whose
  values come in no order, and a level was skipped with no warning
  (`::test_levels_under_a_penalty_in_a_large_unit`,
  `test_audit_2026_12_30_core.py::test_levels_in_a_span_under_a_large_penalty`).
- The same solve warns naming `maxm` (`TruncatedGroundStateWarning`) when
  the spread of the local energies of its last sweep, times n/5, is above
  `GS_TRUNCATION_TOL` = 3e-6 of the scale of H: converged sweeps can sit in
  a local minimum of that `maxm`. Do NOT raise it to 1e-5, which leaves such
  minima silent, since the estimate can be 30 times too small there. `"converged"` in the
  certificate speaks of the sweeps only, `"truncated"` of this one
  (`test_gs_convergence_check.py::test_a_state_that_maxm_truncates_warns`).
- A CBE solve on v3 and `"python"` keeps the record of its one-site solves and is judged
  the same way, with the spread taken `CBE_SPREAD` = 3 times, since its cuts are
  smaller. Do NOT write the energy of the sweep into the lowest and highest ones of a
  record: the check then passes every state
  (`test_audit_2026_12_30_core.py::test_cbe_ground_state_that_maxm_truncates_warns`).
- A solve at a loose cutoff, above `LOOSE_CUTOFF` = 1e-11, that these checks pass is also
  judged by the variance of H (`groundstate.loose_cutoff_certificate`, `"loose"` in the
  certificate), in units of the mean square of the terms per site: at most 0.04 at
  the right end of a solve and 1.7 and more at a wrong one, where a coupling between far
  sites has no channel. Do NOT run it at the default cutoff, where the variance costs
  as much as the solve and the wrong ends found all warn already
  (`test_audit_2026_12_30_leads.py::test_wrong_ground_state_at_a_loose_cutoff_warns`,
  `::test_right_ground_state_at_a_loose_cutoff_is_silent`).
- Under a large penalty P (sum_i a_i O_i - m)^2 a solve that the sweep check
  passes is also judged in the units of the other terms
  (`groundstate.penalty_certificate`, `"penalty"` in the certificate): by the
  energy that two Lanczos steps take out (one step missed 4 of 12 cases), and
  for a penalty that is not diagonal by the residual. Do NOT judge a diagonal penalty by the residual,
  which reaches 1e-1 for a right state truncated at the cutoff, and do NOT run
  the check without such a penalty, since it applies H twice
  (`test_holes_2026_12_28_core.py::test_wrong_state_under_a_penalty_that_is_not_diagonal_warns`,
  `::test_stuck_state_in_a_sector_under_a_penalty_warns`).
- A solve with `maxde=` is judged by its fluctuation once, at its end, on
  the four MPS backends (`groundstate.check_fluctuation`), and a miss warns
  with the value reached, again when the stored energy is reused. A solver
  that skips the sweep check keeps a certificate of its own; do NOT set
  `gs_certificate` to None after a solve
  (`test_audit_2026_12_23_cert10.py::test_maxde_that_is_not_reached_warns_with_the_fluctuation`).
- One predicate, `correlationentropy._full_applies`, picks the default
  `dmmode` in a sector and outside; do NOT add a condition to one branch
  only (`test_audit_2026_11_21_corrmat.py`).
- An MPO belongs to the site indices of one session, so a `StaticOperator`
  carries its recipe and builds its MPO again on other sites
  (`cpp_handle`, `on_chain`), at the truncation it was made with; the H of
  a chain is read through `groundstate.own_hamiltonian`. Do NOT hand the
  handle of one chain to the session of another
  (`test_audit_2026_12_23_interop9.py::test_an_mpo_hamiltonian_follows_the_site_indices`,
  `::test_product_and_sum_of_operators_of_two_chains`).
- Every chain class has an ED object, and `get_logdimension()` comes from
  the site codes; a count of states takes the dimension of the space it
  counts in, that of the sector when one is set
  (`test_audit_2026_12_23_interop9.py::test_ed_of_a_spin_boson_chain_against_the_mps`,
  `::test_pole_count_on_every_kind_of_chain`,
  `::test_pole_count_in_a_conserved_sector`).
- An explicit state is read as its ray and in its own sector on every
  backend: `vev.multi_vev` and `EDchain.vev` take `unit_copy(wf)`,
  `EDchain.state_vector` refuses an ED state with weight outside this
  sector, and the
  ED readers keep no `**kwargs` sink (`test_audit_2026_12_06_edstate.py`).
- A new ED route reads a state it is given through `EDchain.state_vector`
  and an `EDOperator` through `edchain.edoperator_matrix`; do NOT read
  `wf.v` or `A.SO` of a caller's object, since two sectors of one dimension
  mix silently
  (`test_audit_2026_12_23_edge10.py::test_an_evolution_keeps_the_charge_of_the_state_or_refuses_it`,
  `::test_an_operator_of_another_sector_is_refused`).
- `vev`, `aMb`, `toMPO`, `applyoperator`, `exponential`,
  `is_zero_operator` and `set_hamiltonian` read a number c as c times the
  identity, the 0 of an empty sum included
  (`test_audit_2026_12_23_edge10.py::test_a_number_is_that_number_times_the_identity`,
  `::test_a_number_in_a_conserved_sector`,
  `::test_a_constant_hamiltonian_on_ed`).
- `generate_bilinear` takes the couplings as a function f(i,j) or as a
  matrix with one row per operator of A and one column per operator of B
  (`test_audit_2026_12_23_edge10.py::test_ising_couplings_as_a_matrix`,
  `::test_complex_hoppings_as_a_matrix`).
- An H set as an MPO is judged by the coefficient scale its
  `StaticOperator` carries, never by |e0| unless the origin is unknown;
  `get_charge_gap` refuses an unreachable target, solves the shifted
  sector in a sector and bounds its penalty at 4 times the scale of H
  (`test_audit_2026_12_06_misc.py`). Its first penalty is the median over the
  sites of the largest term that moves something (`gap._penalty_start`); do NOT
  take a number, which has a unit, nor the largest coefficient, which a high
  barrier sets, nor the median of all, which a 1/r^3 tail makes tiny
  (`test_audit_2026_12_23_levels18.py::test_charge_gap_does_not_depend_on_the_units`).
- A route that builds operators from the terms of H, or shifts H by a number,
  or reads its scale, takes `staticoperator.symbolic(H)`, which writes the recipe
  of an MPO out; do NOT call `to_terms()` of the chain's H without it. `"python"`
  takes an MPO as its H the same way
  (`test_audit_2026_12_23_mpo19.py::test_evolution_with_the_hamiltonian_as_an_mpo`).
- A stored answer that depends on the sector has the sector in its key, and one
  that depends on a solver setting has the setting: `is_hermitian` probes a
  random state of the sector, and `promote_to_dense` keeps an energy only for the
  settings it was solved at. `set_initial_wf(None)` clears the state of the
  session too
  (`test_audit_2026_12_23_carry20.py::test_loss_that_vanishes_in_the_first_sector`,
  `::test_promotion_after_a_change_of_maxm`,
  `::test_a_dropped_state_is_not_the_start_of_the_next_solve`).
- The key of a stored spectrum or basis takes the whole
  `groundstate.solver_key` and the keywords of its solver, not a list of its own
  (`sectordc._reference_key`, `kpmsector._window_key`, `dcex`, `lindblad`)
  (`test_audit_2026_12_23_keys21.py::test_sector_poles_after_a_change_of_mpomaxm`).
- The penalty route of `get_charge_gap` refuses a mixture of the sectors N-1 and
  N+1, which has <A> = N (`gap._is_mixture`). Do NOT test the variance of A
  alone: H of a superconductor does not conserve N, and its state has one
  (`test_audit_2026_12_23_keys21.py::test_charge_gap_next_to_pairing`, on
  `"python"` in the full suite only).
- An excited state that ends in a state already found is solved again from a new
  start (`chain.TRAPPED_WEIGHT`, the same in `chain_session.h`): where H
  conserves a charge that the sector does not fix, the penalty lifts that state
  but no local solve leaves it
  (`test_audit_2026_12_23_mpo19.py::test_levels_of_a_sector_with_fields_only`).
- The start of a sector solve mixes permutations of one plan with
  product states drawn from the sector, on `"python"` and on v3, so it
  reaches every charge H conserves that the sector does not fix; a fresh
  sector solve runs at full `maxm` from its first sweep, on v3 and on
  `"python"` (`chain.SECTOR_FULL_MAXM`, `pyitensor.md`), since the ramp's
  first sweeps chose such a charge too early, or cut it silently; do NOT
  go back to permutations alone, and do NOT put a fresh sector solve back
  on the ramp (`test_sector_start.py`,
  `test_sector_conservation.py::test_a_sector_that_fixes_only_nf_reaches_every_sz`,
  `test_audit_2026_12_10_dense_miss.py`).
- Every fresh sector solve, on v3 and on `"python"`, on the block-sparse route
  and with CBE too, is
  compared with the lowest product state of the sector, a variational
  bound (`sector.lowest_product_state`; `groundstate.check_product_bound`
  on v3, `Chain._extra_charge_probe` on `"python"`). That state is exact by a sweep over the sites
  (`sector._lowest_diagonal_state`,
  `test_audit_2026_12_23_levels18.py::test_lowest_product_state_against_all_of_them`,
  `::test_domains_of_a_ferromagnet_in_random_fields`). Do NOT limit the comparison to a
  further charge: the domains of an easy-axis ferromagnet stayed in
  wrong places in 27 of 31 solves, silently
  (`test_audit_2026_12_23_penalty15.py::test_a_wrong_pattern_of_domains_is_solved_again`).
  A solve above it runs
  again from that product state and warns. Do NOT read a silent check as a
  certificate: it is one-sided and sees only a solve that ends above a
  product state of the sector
  (`test_audit_2026_12_23_sector12.py::test_a_solve_that_starts_in_a_wrong_block_reaches_ed`,
  `::test_fields_only_in_a_sector_against_ed`,
  `::test_lowest_product_state_of_a_field_is_exact`).
- `julia_live` makes the comparison with the lowest product state too
  (`mpsjulialive/groundstate._below_product_state`,
  `test_holes_2026_12_27_julia.py::test_weak_hopping_between_random_levels`).
- After that comparison the blocks themselves are compared: short solves on a
  copy of the chain start from the lowest product state of the 6 blocks of
  lowest product energy (`groundstate.check_sector_blocks`,
  `sector.lowest_product_states_by_block`), and a lower one is solved on with
  a warning. Do NOT run them on the session of the chain, which would lose its
  energy and its sweep record, and do NOT read a silent check as a
  certificate: it sees 6 blocks at maxm 12, and no plain solve, excited state
  or start the caller gave
  (`test_audit_2026_12_23_blocks15.py::test_one_particle_in_two_unconnected_groups`,
  `::test_bandwidth_of_one_particle_in_two_unconnected_groups`).
- Both comparisons also run outside a sector, on v3 and `"python"`, when H is
  stiff (`groundstate.is_stiff`: diagonal terms more than ten times the terms
  that move something, counted with the size of the operators on sites of more
  than four levels). The first sweeps then keep a wrong state of the many of a
  random start: five bosons on a site for N^4 - N^3
  (`test_holes_2026_12_27_core.py::test_very_anharmonic_bosons`).
- A second solve that does not end lower is dropped, and the record of the first
  one goes back with its state (`groundstate._keep_first_solve`), so that
  `gs_certificate` speaks of the state returned
  (`test_holes_2026_12_27_core.py::test_the_certificate_is_that_of_the_state_returned`).
- `Spinon_Chain` solves P H P, written as a spin Hamiltonian with a penalty
  on empty and double sites, and hands the state over next to H; do NOT
  sweep H itself, and do NOT leave the penalty in `chain.hamiltonian`,
  with which the correlators evolve. The edges of an operator come from a
  copy with no projector (`_whole_space`)
  (`test_audit_2026_12_23_certs11.py::test_the_ground_state_of_a_spinon_chain_is_that_of_php`,
  `::test_every_ed_reader_starts_from_the_projected_state`,
  `::test_the_lowest_eigenvalue_of_an_operator_is_not_projected`). A fresh
  solve in the sector Nf = n that still ends outside the space of P, after
  the check of the product state, is done again from a state with one
  particle on each orbital (`_one_per_site_start`). Do
  NOT start the first solve from it: `reconverge=False` then returned the
  energy of a random state
  (`test_audit_2026_12_23_last13.py::test_spinon_chain_in_its_sector`,
  `::test_spinon_chain_without_a_new_sweep_is_not_a_random_state`).
- The fit of effective couplings has no absolute energy in it: the cut of
  the manifold follows its spread and the accuracy of the levels
  (`LEVEL_ACCURACY`), and `tol=` follows the largest coupling. Couplings
  below that accuracy are returned with a warning; do NOT set them to zero,
  since a large penalty in H makes it a pessimistic one
  (`test_audit_2026_12_23_certs11.py::test_effective_couplings_scale_with_the_hamiltonian`,
  `::test_a_small_exchange_next_to_a_large_penalty_is_not_zero`).
  `method="full"` applies each operator once and takes overlaps, and in a
  conserved sector it applies the product as one operator, since one factor
  can leave the sector
  (`::test_one_application_per_operator_gives_the_matrix_of_the_product`).
- The Nambu correlation entropy is -Tr G ln G (half the two-term sum),
  `get_correlation_matrix` with wf= refuses a keyword it does not read,
  and a boson maxnb outside 1..99 raises (`test_audit_2026_12_13_entangle.py`).
  With `operators=` it is taken on the list closed under the dagger
  (`correlationentropy.nambu_operators`), at T = 0 and T > 0; do NOT take
  the list as given, which leaves the pairing block out
  (`test_audit_2026_12_23_small9.py::test_nambu_entropy_of_a_block_of_a_kitaev_chain`,
  `::test_nambu_entropy_of_a_block_at_finite_temperature`).
- Static readers go through `correlator.profile_vevs` or `sweep_vevs`,
  never through a loop of `vev`. One kernel (`sweep_values` in
  `pyitensor/chain.py`) serves `"python"` and v3, and a chain whose orbital
  is several sites names them in `site_cells`; do NOT add a second kernel
  for the interleaved chains
  (`test_audit_2026_12_23_sweeps9.py::test_spin_correlators_of_the_interleaved_chain`,
  `::test_a_real_state_equals_its_phase_rotated_copy`,
  `::test_onsite_pairing`).
- `get_correlation_entropy_density` has one entry per site on every
  fermionic chain and basis, and its sum is `get_correlation_entropy`; do
  NOT read the number of modes off the class
  (`entanglement._modes_per_site`,
  `test_audit_2026_12_23_esrent.py::test_the_entropy_density_of_electrons_has_one_entry_per_site`).
- Entanglement readers on `"python"` and v3 take one contraction of the
  exported site arrays, with nothing truncated: the entropies of all bonds
  (`entropy.ONE_SWEEP`), and the one- and two-site density matrices
  (`densitymatrix.site_and_pair_dms`). Do NOT shorten the second with
  `psi.center`, which an uncompressed sum sets without being canonical, and
  keep the string to the left end for the parity-odd elements
  (`test_audit_2026_12_23_readers2.py::test_bond_entropies_of_a_v3_state_from_one_sweep`,
  `test_audit_2026_12_23_pyreal.py::test_density_matrices_of_fermions`).
- The four-point tensor on v3 is by default the batched `pyitensor` engine
  on the exported arrays, on chains of one fermionic site type; "sweep" and
  "fold" are the reference
  (`test_audit_2026_12_23_esrent.py::test_v3_four_point_tensor_is_that_of_the_cpp_routes`).
- The two-particle density matrix of the chain's own C is read off the
  four-point tensor by one anticommutation, with wf= as its ray; do NOT
  bring `get_correlation_matrix` in, it refuses a spin sector on native
  sites (`test_audit_2026_12_23_readers2.py::test_two_particle_density_matrix_in_a_spin_sector`).
- An operator given by name is built from the site types: the fermionic
  parity never from the attribute `F`, `S2` of a spin as S(S+1) times the
  identity (the vendored spin-2 headers have a wrong last entry), a list
  with one entry per entry of `Sx`, `Id` on every ED class, and `F` on the
  fermion ED as the parity of the levels of its site, refused when the
  chain did not say how many those are (`test_audit_2026_12_23_models.py`).
- The full-space matrix of an operator on ED comes from
  `sectorbuild.place_terms`, so a new ED class describes its operators by
  `local_operator` or `create_operator`; the static correlators of the
  fermion ED go through `EDchain.vev`, so they take T= and wf=, and
  `get_dos(mode="ED")` takes its spectrum by symmetry blocks
  (`test_audit_2026_12_23_ed.py::test_operator_matrix_equals_the_product_of_site_matrices`,
  `test_audit_2026_12_23_models.py`, `test_audit_2026_12_23_scaling.py`).
- The small tools (`test_audit_2026_12_23_smallmods.py`): a closed contour
  or loop is sampled without its end point; a Berry phase is
  -Im ln prod <u_j|u_j+1>; `eigenvalue_degeneracy` counts within delta of
  the level nearest the target; a penalty gap is read as <h0>, not as the
  energy of the penalized H; the fit of effective couplings refuses when
  a product it dropped shares a nonzero coupling; the matrix of an operator
  in n states takes n applications; the mean field of free spins iterates
  the closed form, and keeps the loop of solves for a vanishing field or
  in a sector.
- An excited-state variance is the exact <(H-<H>)^2>, never read off a
  truncated H|psi> (`test_excited_state_variance.py`). The window of
  `get_gs_degeneracy` is relative to the energy scale per site and to the
  accuracy of the levels, with its level loop bounded by `nmax`; profile
  readers in a sector read a component that changes a conserved charge as
  an exact zero (`test_audit_2026_12_06_size.py`).
- A state of another backend, chain or storage is converted exactly where
  it enters (`mpsinterop.native` for an operator of the chain,
  `mpsinterop.common` between states), never aborts; a state with weight
  outside the chain's sector above `mpsinterop.SECTOR_IMPORT_TOL` = 1e-6
  raises ValueError naming it, and a backend switch carries the ground state
  as a warm start (reconverge), never as the solved state; do
  NOT decide where a state lives from `wf.MBO`, only from its handle
  (`test_mps_interop.py`, `test_audit_2026_12_10_low.py`).
- `copy()` and the pickle of a v3 chain carry the state of the chain
  (`groundstate.held_state`, `hold_state`), with its energy, certificate and
  left state; `clone()` and `copy.deepcopy()` do not. A library routine that
  solves another Hamiltonian, sector or state on a copy uses `clone()`; do NOT
  use `copy()` there
  (`test_audit_2026_12_25_state.py::test_a_copy_measures_the_state_of_its_chain`,
  `::test_a_copy_keeps_the_state_promoted_out_of_a_sector`).
- A chain never shares its session: `copy.copy(chain)` is `chain.copy()`.
  Library code that needs the bare attributes takes `_same_attributes()` and
  does not calculate with it
  (`test_audit_2026_12_25_state.py::test_a_shallow_copy_does_not_change_its_chain`).
- `reconverge=True` is looked at before a set state that no read has taken: the
  call sweeps from that state and does not return <x|H|x>
  (`test_audit_2026_12_25_state.py::test_a_sweep_asked_for_starts_from_a_state_not_read_yet`).
- The penalty of `gap.sector_gap` is in units of the spacing of the charge,
  which `gap.charge_spacing` reads from the coefficients of A, and its bound is
  `PENALTY_SCALE_LIMIT` times `gap._penalty_scale`; do NOT guess the spacing
  from d
  (`test_audit_2026_12_25_spectra.py::test_sector_gap_of_a_charge_of_any_spacing`).
- A solve that fails puts the state of the chain back
  (`groundstate._kept_on_error`). The sweep runs in place on the session, so
  after a throw the session holds a half swept state or none, while
  `computed_gs` and the send cache still say that the state is current. A
  method that changes a solver setting for an inner solve puts it back in a
  `finally`
  (`test_audit_2026_12_25_review_core.py::test_a_stopped_solve_leaves_the_state_of_the_chain`,
  `::test_a_stopped_refinement_puts_the_settings_back`).
- A gap sweeps on until its energies settle (`gap._solve`, `GAP_SOLVES`), and a
  penalized state with a variance of A above `MIXED_N_TOL` = 1e-3 takes a
  larger penalty. The unpenalized ground state was the first cause of the wrong
  gap of bosons on v3: it mixed two particle numbers, so E0 and the target were
  both off. Do NOT loosen the threshold back to 0.1, where a mixture was
  accepted silently, 2e-3 off
  (`test_audit_2026_12_25_review_core.py::test_sector_gap_of_bosons_of_many_levels`).
- A current state whose H is on the session only at other settings is handed to
  the session again unswept (`ground_state_on_session`, `_terms_of_state`).
  Only an H with other terms makes a new solve
  (`test_audit_2026_12_25_state.py::test_a_set_state_survives_a_convergence_check`).
- `_gs_block_open` marks a state whose block no solve of this H chose (set,
  promoted, carried, or kept by `restart=False`). The next solve from it runs
  `check_sector_blocks` outside a sector too; a cold solve does not. The start
  of `wf0=` and `set_initial_wf_guess()` keeps its block, as the choice of the
  caller
  (`test_audit_2026_12_25_state.py::test_a_solve_leaves_the_block_of_the_state_kept`).
- The energy of a solve from a start of the caller is not the lower band edge.
  `free_band_edge` drops it before a method that reads the edges, and not at
  the end of the solve, since `gs_sweep_record` goes with it and
  `nrgclustermps` reads that record
  (`test_audit_2026_12_25_state.py::test_kpm_window_after_a_solve_that_kept_the_block_of_its_start`).
- The start of an excited state in a sector is orthogonal to the states found,
  and where H conserves a charge that the sector does not fix, sweeps of two
  Krylov vectors per bond come first (`chain._orthogonal_start`,
  `chain.EXCITED_SLOW_SWEEPS`, the same in `chain_session.h`). Without them the
  penalty removes the values of that charge that hold a state found, and a
  level is missing in silence. Do NOT raise the charge penalty instead, since
  the misses become more frequent
  (`test_audit_2026_12_25_excited.py::test_levels_of_moments_with_empty_orbitals_between`).
- The search for the particle numbers of the ground level in `get_charge_gap`
  does not end at one empty N, since an attraction gives N and N+2 with N+1
  above them, and in a sector that fixes Sz alone N is found by solves at each
  (N,Sz), not by rounding <N> (`gap._ground_particle_number`,
  `test_audit_2026_12_25_excited.py::test_charge_gap_of_a_level_with_two_pair_numbers`,
  the penalty route on `"python"` in the full suite only).
- A routine that reads the ground state of a copy takes
  `groundstate.ground_state_clone` and not `clone()`, which keeps a state of
  `set_gs()` on ED
  (`test_audit_2026_12_25_review_two.py::test_sector_gap_on_ed_after_a_set_state`).
  On `julia_live` `clone()` keeps a solved ground state, since nothing ties a
  state to a session there, and drops one that was set by hand or promoted
  (`test_holes_2026_12_28_julia.py::test_gap_of_a_charge_after_another_state_was_set`).
- `get_rdm` at T=0 is the contraction of the exported site arrays
  (`densitymatrix._dms_of_arrays`), the same one as at T>0. Do NOT go back to
  the session's `reduced_dm`, which leaves the Jordan-Wigner string out of the
  parity-odd elements; only v2, which exports no arrays, still uses it
  (`test_audit_2026_12_25_nstatic.py::test_rdm_of_a_state_that_mixes_the_parity`).
- The one-sweep correlation matrix is that of the spinless sites in their
  order; `correlationentropy._C_of_sites` checks that the chain's C is that
  list. Do NOT decide it from the class
  (`test_audit_2026_12_25_nstatic.py::test_correlation_matrix_of_every_chain_with_electrons`).
- A profile may drop an operator by its charge only for a state of the sector.
  With `wf=` the state is read by `vev()` before a list of zeros is returned
  (`correlator._measured_parts`,
  `test_audit_2026_12_25_nstatic.py::test_a_profile_refuses_a_state_from_outside_the_sector`).

- The state of `gs_energy_generalized` has a block that A chose, so it sets
  `_gs_block_open`; `get_gs(best=True)` hands its state over with `hold_state`. Do
  NOT use a public setter there: the correlators then take it for a state of the
  caller and drop `dex=`
  (`test_audit_2026_12_27_lead.py::test_ground_state_after_a_generalized_solve`,
  `::test_best_of_several_solves_is_a_solve`).
- `charge_operator(chain, "Nb")` comes from `get_sector_charge_operators`. Do NOT
  look for the first of `Ntot` and `N`: a chain can have both
  (`::test_boson_number_of_a_chain_with_electrons_and_bosons`).

## The rules in full

- **`restart()` is a cold start on every backend.** It calls the session's
  `clear_wavefunction()` (v2, v3, `"python"`), so `set_hamiltonian(H)`
  solves from a fresh random MPS, and only `restart=False` or an explicit
  start keeps a warm one. A v3 warm start cannot leave the total-Sz sector
  of its state when H conserves Sz, and a field sweep on one chain stayed
  in an old sector (`test_restart_drops_session_state.py`).
- **A state becomes the chain's normalized.** `groundstate.unit_copy` is
  applied in `mark_injected`, in the `wf0=` copies and in `set_gs`'s ED
  branch, and a zero state raises; an explicit `wf=` to
  `evolve_and_measure`/`evolution_ABA` is still evolved as given
  (`test_audit_2026_09_25b_session.py`).
- **Every correlator starts from `ground_state_on_session`**, with
  `groundstate.mark_injected` marking a state the caller supplied, so that
  a DMRG correlator after `set_gs()`, `set_initial_wf` or
  `set_initial_wf_guess` measures that state and not the session's own
  solved one (on `julia_live` too, since 2026-09-25); the mark's third field,
  `supplied`, read through `groundstate.state_supplied()`, is what SECTOR
  uses to refuse a set state that is not its reference sector's ground
  state (`test_audit_2026_09_24b_groundstate.py`,
  `test_audit_2026_09_24c_session.py`).
- **`groundstate.stored_answer_holds` is the one condition** under which
  `gs_energy`/`get_gs` return a stored answer; a keyword the stored answer
  would ignore (`maxde=`, `reconverge=True`, `wf0=`) raises or re-solves.
  After `gs_energy_generalized`, `e0` is the state's own energy `<wg|H|wg>`
  (biorthogonal on the NH route) and lambda is kept as `lam_generalized`
  (`test_audit_2026_09_25b_session.py`).
- **The session's lower band edge, `minimum_energy()`, never sweeps a state
  the session holds without its energy**: it solves from a fresh start and
  puts the state back (`test_audit_2026_09_24c_session.py`).
- **`vev.energy_variance` is how an energy variance is computed**,
  `||(H-<H>)|psi>||^2` with the `maxm` cap lifted. `<H^2>-<H>^2` through
  `vev(npow=2)` is a small difference of two numbers of order E0^2 whose
  error is set by the truncation of H|psi>, and H^2 as an MPO is O(L^3) on
  `"python"` (`test_audit_2026_09_24c_fluctuation.py`). For the chain's own
  H on v3 and `"python"` the MPO of the session is contracted in two
  uncompressed layers, with no build and no apply (4.4 s to 0.33 s at 40
  sites on v3, 3.4 s to 0.71 s on `"python"`). That number has the rounding
  of E^2, so at or below `VARIANCE_ROUND_TOL` = 1e-13 times the squared
  scale of H, constant included, the applied residual is taken
  (`test_audit_2026_12_23_scaling.py`).
- **A chain constructor keyword is a setting assigned after `initialize()`**,
  exactly as an assignment afterwards, `mode` included (`sites.check_settings`,
  the explicit allowlist `sites.SETTINGS`); anything else, a Hamiltonian
  accumulator such as `hubbard=` included, raises
  (`test_audit_2026_09_25_construction.py`,
  `test_audit_2026_09_25b_construction.py`).
- **`mode.resolve_mode` lets only a chain pinned to `"ED"` override a call's
  `mode=`**; a `"DMRG"` pin is the same as None, and both names are
  validated before any fallback can return (`test_audit_2026_09_25b_construction.py`).
- **`julia_live` starts every DMRG solve from a random MPS** of link
  dimension min(maxm,10), with the chain's noise on the first half of the
  sweeps, so its solves vary run to run by solver noise and a warm 16-site
  solve is about 40% slower than before; the KPM window there trusts `e0`
  as the lower band edge only when `groundstate.mark_lower_edge` says a
  plain solve produced it (`test_audit_2026_09_25b_julia.py`).
- **`gs_energy_generalized` refuses a metric it cannot use**: `ValueError`
  for a non-Hermitian A, `RuntimeError` once `<psi|A|psi>` is not positive,
  on v3 through a C++ throw, never ITensor's aborting `Error()`; an NH-DMRG
  state that did not converge warns again on every reuse
  (`groundstate.warn_unconverged`). Entropies of a site or a pair are those
  of the normalized state, with a relative eigenvalue floor
  (`test_audit_2026_10_23_leads.py`).
- **`gs_energy_generalized` certifies its lambda.** With A = 1 + a*Sz the lowest lambda
  can sit in another charge than the ground state of H, and no sweep
  leaves the charge of its start. From the solved state of 6 Heisenberg
  spins at a = 0.3 the answer was -2.4936 for -2.8600, silent on both
  backends, and a cold start alone still missed it on v3. So the
  certificate is needed: lambda is the lowest one exactly when the lowest
  eigenvalue of H - lambda*A is zero. It missed in 0 of 40 draws per model
  and backend on 6 to 10 sites, and the call takes 1 to 4.4 times a
  `gs_energy()` there (`test_audit_2026_12_23_gslayer.py`).
- **The DMRG `vev` has no `**kwargs`**: an unknown keyword raises, and
  `T>0` was dropped there once. It is the average by purification since
  2026-12-24 (`thermalmps.py`, `julia_live` too); v2 raises naming
  `mode="ED"` and `metts_vev()` (`test_audit_2026_10_23.py`). The ED readers follow it: `EDchain.vev`
  reads its `**kwargs` only at T>0 (`n=` of `thermal_vev_ex`), the ED
  `get_excited`/`get_excited_states` take the DMRG keywords by name with
  the default n=2, and `State.applyinverse` takes `delta=`/`maxn=`; do NOT
  put a sink back, since a misspelled `wf0=` answered for the ground state
  (`test_audit_2026_12_06_edstate.py`).
- **An explicit `wf=` is read as its ray on every backend**:
  `vev.multi_vev` and `EDchain.vev` take `groundstate.unit_copy(wf)`, so a
  zero state raises ValueError everywhere (it was 0 on ED, NaN on v3,
  ZeroDivisionError on `"python"`), and ED no longer returns `<x|op|x>`
  for `<x|op|x>/<x|x>` (`test_audit_2026_12_06_edstate.py`).
- **An ED state belongs to the sector it was solved in**: `wf.MBO` keeps
  it, and `EDchain.state_vector` writes it on the space of this chain
  (`_from_sector`: a sector state on the chain without a sector, or back)
  and refuses weight outside of its sector (vev, exponential, set_gs, the
  correlator's `wf0=`, an EDOperator applied to it;
  `test_holes_2026_12_28_models.py`), `State.dot` gives exactly 0 between sectors that fix the same
  charges to other values and raises otherwise, and `save_state` writes
  the state's sector. Compare sectors by value (`statefile._same_sector`),
  never by object: `set_hamiltonian()` rebuilds the ED object
  (`test_audit_2026_12_06_edstate.py`). Since 2026-12-23 the time
  evolutions, the imaginary time, `State.applyinverse` and every reader of
  an `EDOperator` do the same. The sectors 2Sz = 2 and 2Sz = -2 of 6 spins
  both have dimension 15, and a state of the first one evolved in the
  second gave `<Sz_tot>` = -1 for +1, with no message.
- **One predicate, `correlationentropy._full_applies`, picks the default
  `dmmode`** in a sector and outside: `"full"` only for the chain's own C
  on spinless sites with a one-sweep session, else `"explicit"` in a sector
  and `"fast"` outside. Do NOT add a condition to one branch of
  `_default_dmmode` only (`test_audit_2026_11_21_corrmat.py`).
- **The sweep check of an H set as an MPO reads the scale the MPO
  carries.** A `StaticOperator` keeps `coefficient_scale` and `constant`
  from the MultiOperators it was built from
  (`groundstate.coefficient_scale`), propagated through its scalar, sum,
  product and dagger, so `groundstate.energy_scale` gives `toMPO(H)` the
  scale of `H`. The old `|e0|` fallback made every converged solve of an
  H with ground energy 0 (S^2_total) warn; it is now only for an operator
  of unknown origin. A new method that changes a `StaticOperator`'s handle
  sets both fields and the recipe, through `_with`
  (`test_audit_2026_12_06_misc.py`).
- **An operator keeps its recipe.** The recipe holds the MultiOperators and
  the algebra of a `StaticOperator`, with no handle in it. On v3 a copy of
  a chain with H = toMPO(h) met an MPO of other site indices, and ITensor
  stopped the process in `gs_energy()`, `lowest_eigenvalue` and
  `bandwidth`. Now the MPO is built on the new sites when it is first read.
  Each step that truncates runs at the `maxm`, `cutoff` and `mpomaxm` that
  the operator was made with, since an operator first read in a solve at a
  small `maxm` would otherwise keep that truncation. A chain with another
  site list raises ValueError (`test_audit_2026_12_23_interop9.py`).
- **The state of a generalized solve is marked.** On 6 Heisenberg spins with
  A = 1 + 0.3 Sz, a plain solve with new settings swept from that state on
  v3 and stayed in its charge in 2 of 20 calls, -2.0020 for -2.4936,
  converged and silent. SECTOR solves the ground state of H by itself, and
  its curve was 0.963 of the peak off (`test_audit_2026_12_23_hunt5a.py`).
- **`get_charge_gap` never loops without a bound.** A non-integer `d` or
  an N+d outside 0..nmax raises `ValueError` before any solve of the gap;
  a chain with a conserved sector solves the shifted sector directly
  (the lowest of the reachable Sz with a fixed Sz); the penalty route of
  `gap.sector_gap` stops at `PENALTY_SCALE_LIMIT` (4) times the energy
  scale of H with a `RuntimeError` (`test_audit_2026_12_06_misc.py`).
- **The start of a sector solve reaches every charge H conserves and the
  sector does not fix** (the S^z of a Hubbard chain at fixed Nf, the S^z
  split of two uncoupled halves, the charge of an impurity site). No
  local solve leaves such a charge, so a value the start lacks is never
  found. On `"python"` and on v3 half of the product states of the start
  permute one plan and half are drawn from the sector
  (`pyitensor/sector.py`, `Chain::sector_state_arrangements`). On v3 a
  fresh sector solve in `gs_energy` also runs at the full `maxm` from its
  first sweep: under the bond-dimension ramp the uncoupled surrogate
  dimer of `test_ysr_parity.py` stopped in a wrong S^z split, 3.4e-3 or
  0.235 above ED with no warning, in 5 of 8 starts. The full maxm does
  not cure that dimer: a cold solve at 2Sz = 0 still stopped in a wrong
  split in 22 of 60 draws on v3 and 34 of 200 on `"python"` (2026-12-18),
  converged and silent, so the surrogate tools choose the split before
  the solve (`surrogate._sector_solve`, `kondo.md`). The cold route
  warns where no term joins the blocks, through the hook
  `fc.sector_check` that `groundstate.check_sector_solve` calls after a
  DMRG solve in a sector. Its cure is open, see the next rule. The permutations
  alone left a native Hubbard chain at even Nf in a field 0.02 to 0.75
  above sector ED, silently. A slow case stays open and warns: at n=6,
  Nf=5, U=2, B=1, 2Sz=-5 and 2Sz=-3 are 3.3e-4 apart, and draws more
  than 2e-5 off say the solve did not converge
  (`test_sector_start.py`). The rest is in `cpp-backend.md` and
  `pyitensor.md`.
- **A solve in a wrong block is repaired only when a product state proves
  it.** With onsite terms only, every occupation is conserved, and 17 of
  200 random draws on v3 and 15 of 200 on `"python"` ended in a wrong
  block, up to 2 in energy too high and silent. The lowest <p|H|p> over 512
  product states of the sector, and over the exact lowest state of the
  one-site terms, is a variational bound. A solve above it by 1e-8 of the
  sum of the coefficients of H is solved again from that product state.
  Now no draw of the 200 misses, with 19 (v3) and 10 (`"python"`) solves
  repaired and warned. The bound says nothing about a wrong block that lies
  below every product state. The split of the uncoupled surrogate dimer is
  of this kind, 3.4e-3 above ED, and its misses stay open. v3 also checks a
  warm start. `"python"` checks a fresh start only, and not with
  padded bonds. An H given as an MPO is not checked on v3
  (`test_audit_2026_12_23_sector12.py`). The lowest product state of the
  draws also goes down by swaps of two sites with the same charges
  (`sector.DESCENT_SWAPS`), since one electron on each of 14 orbitals has a
  weight of 4e-4 in the sector and 512 draws miss it: 7 of 10 solves at 14
  and 16 orbitals ended above the Neel state, silently
  (`test_audit_2026_12_23_last13.py::test_product_state_bound_with_one_electron_per_orbital`).
  The product state is expanded before the second solve when a term of H
  skips a site, on both backends; do NOT sweep it bare, since the sweep
  returns it (`::test_a_repaired_solve_leaves_the_product_state`,
  `test_audit_2026_12_23_sectors14.py::test_second_solve_from_a_product_state_reaches_ed`).
  On v3 the noise of the sweeps opens these bonds, so with `noise=0.0` every
  fresh start of a sector, of the excited states too, is drawn at half of
  maxm and expanded (`Chain::fresh_start`,
  `test_audit_2026_12_23_constant16.py::test_levels_of_a_sector_without_noise`).

## States of another backend, chain or storage (2026-12-19)

Every entry point that receives a state converts it, exactly and with no
warning, into a state of the chain it reaches (`mpsinterop.py`,
`docs/development.md` 4.18, `docs/mps_interop_plan.md`). Where a state
lives is read off its handle (its type and its site indices,
`Chain.mps_site_set`), never off `wf.MBO`: after `setup_python()` an old v3
state still names the chain, whose session is now `"python"`. An operator
of the chain takes the state on its current site set (`native`), so a
dense state enters a sector by the block-SVD sweep of `pyitensor/grading.py`
(`uncapped=True`, the weight outside read directly as `last_outside`), and
a weight above `SECTOR_IMPORT_TOL` = `grading.LOSS_TOL` = 1e-6 of the norm
squared raises `SectorWeightError`, a ValueError naming it. Do NOT lower it
to the rounding of a norm (8 eps sqrt(L)): a dense ground state solved at
a maxm that truncates is out of its sector at the level of its truncation
(8.8e-8 on `"python"` at 60 sites and maxm 16, 1.3e-8 on `julia_live` at
24 sites), and that bound refused it. An operation between
states goes to the sector when every operand is in it and dense otherwise
(`common`). A state of another site list raises. A backend switch reads
the state before the switch and marks it after as a warm start,
`mark_injected(..., reconverge=True, supplied=False)` (`_state_to_carry`,
`_carry_state`; the author's pick of 2026-12-19). Do NOT take it unswept:
then `gs_energy()` after `setup_python()` read the old backend's state, and
a comparison of two solvers on one chain compared one solver with itself.
`require_sites`, `_check_wf_sites` and the guard of `Chain::overlap_mps`
stay as the backstop of a session call that bypasses the Python layer
(`tests/test_mps_interop.py`,
`test_audit_2026_12_10_low.py::test_a_state_of_another_site_set_is_converted_or_refused`).

## Correlation entropy and boson sites (audit_2026_12_13, fifth hunt)

In the Nambu basis the eigenvalues of the correlation matrix come in pairs
(nu, 1 - nu), so the correlation entropy is half the two-term sum, -Tr G
ln G; do NOT drop the factor, which gave exactly 2 S_electron. With wf=,
`get_correlation_matrix` raises on a keyword it does not read (mode= of
the solve excepted), since a typo of operators= returned the matrix of the
whole chain. `Bosonic_Chain` refuses a maxnb entry outside 1..99 before
any session is built, since the site code is 100 + dim and v3 has no
site for another code (`tests/test_audit_2026_12_13_entangle.py`).

## The charge gap at a degenerate level (2026-12-13)

`gap.charge_gap` on the penalty route works with an integer reference
N: round(<N>), moved down for d > 0 (up for d < 0) while the
neighbouring number is degenerate with e0 within 1e-6 of the energy
scale, so a level holding N and N + 1 gives 0 for d = 1 whatever
superposition the solver returned. It passed the raw <N> before. Do NOT
pass a non-integer N to `_penalty_energy`
(`tests/test_audit_2026_12_13_chargegap.py`).

