---
paths:
  - "src/dmrgpy/kondospectrumtk/**"
  - "tests/test_kondo*.py"
  - "src/dmrgpy/wilsonchain.py"
  - "src/dmrgpy/ysr.py"
  - "tests/test_ysr*.py"
  - "src/dmrgpy/ysrtk/**"
  - "src/dmrgpy/kondoscreening.py"
  - "src/dmrgpy/kondocloud.py"
  - "tests/test_atom_iets.py"
  - "tests/test_holes_2026_12_26_imp.py"
  - "tests/test_holes_2026_12_27_imp.py"
  - "examples/kondo/**"
  - "src/dmrgpy/esrstm.py"
  - "src/dmrgpy/esrtk/**"
  - "tests/test_esr_stm.py"
  - "src/dmrgpy/nrgmps.py"
  - "src/dmrgpy/nrgthermo.py"
  - "src/dmrgpy/nrgspectral.py"
  - "src/dmrgpy/nrgclustermps.py"
  - "src/dmrgpy/nrgpairing.py"
  - "src/dmrgpy/nrgsu2.py"
  - "tests/test_nrg*.py"
  - "tests/test_open_wilson_chain.py"
  - "tests/test_audit_*kondo*.py"
  - "tests/test_audit_2026_11_21_esr_*.py"
  - "tests/test_audit_2026_11_21_nrg.py"
  - "tests/test_audit_2026_11_conductance.py"
  - "tests/test_audit_2026_11_dcroutes.py"
  - "tests/test_audit_2026_11_dispatch.py"
  - "tests/test_audit_2026_11_leadinglog.py"
  - "tests/test_audit_2026_11_stepfunctions.py"
  - "tests/test_audit_2026_11_task.py"
  - "tests/test_audit_2026_11_twotime.py"
  - "tests/test_audit_2026_11_13_reread.py"
  - "tests/test_audit_2026_12_13_cluster.py"
  - "tests/test_audit_2026_12_13_handover.py"
  - "tests/test_audit_2026_12_13_task.py"
  - "tests/test_audit_2026_12_13_union.py"
  - "tests/test_audit_2026_12_13_joined.py"
  - "tests/test_audit_2026_12_13_spinroute.py"
  - "tests/test_audit_2026_12_13_tail.py"
  - "tests/test_audit_2026_12_13_tailcost.py"
  - "tests/test_audit_2026_12_13_scanspread.py"
  - "tests/test_audit_2026_12_13_ysr.py"
  - "tests/test_sector_graded_bonds.py"
  - "src/dmrgpy/pyitensor/task.py"
  - "tests/test_audit_2026_12_23_clusternrg.py"
  - "tests/test_audit_2026_12_23_esrent.py"
  - "tests/test_audit_2026_12_23_nrgflip.py"
  - "tests/test_audit_2026_12_23_nrgside.py"
  - "tests/test_audit_2026_12_23_hunt5b.py"
  - "tests/test_audit_2026_12_23_small9.py"
  - "tests/test_audit_2026_12_23_certs11.py"
  - "tests/test_audit_2026_12_23_nrgspeed11.py"
  - "src/dmrgpy/atom.py"
  - "src/dmrgpy/atomtk/**"
  - "tests/test_audit_2026_12_23_nrg14.py"
  - "tests/test_audit_2026_12_24_hunt.py"
  - "tests/test_audit_2026_12_27_nrg.py"
  - "tests/test_kondo_task_space.py"
  - "tests/test_audit_2026_12_25_nrg.py"
  - "tests/test_audit_2026_12_25_esr.py"
  - "tests/test_audit_2026_12_27_esr.py"
  - "tests/test_audit_2026_12_25_nrgdelta.py"
  - "tests/test_audit_2026_12_25_kondo.py"
  - "tests/test_holes_2026_12_25_imp.py"
---

# STM/Kondo tunneling spectra (`kondospectrumtk/`)

These are the notes CLAUDE.md used to carry as its "STM/Kondo tunneling
spectra" section; they load when a file under `kondospectrumtk/`, a Kondo
test or a Kondo example is read or edited.

## The rules in one line

Each durable rule of the hole hunts in one line, with the test that
pins it. The rules in full, with the mechanism and the numbers, are
below.

- The TASK route of `get_kondo_spectrum` checks its tangent space
  (`taskdmrg._checked_space`), at order=3 for ALL lines of the spin, since they
  are the intermediate states of the Kondo log at any bias, and at order=2 for
  those below max|eV| + THETA_CUT kT. The weight of S_a|GS> alone is not
  enough, since the exchange of the flipped spin can be missing with the whole
  weight there (`test_kondo_task_space.py`,
  `test_audit_2026_12_25_kondo.py::test_the_kondo_log_at_zero_bias_alone`). Do
  NOT replace the variance by the sum rule, and do NOT stop the rounds at the
  first one below the limit: a hop takes two rounds on the interleaved chain,
  and the number goes 2e-4, 0.4, 6e-4, 0.1. `expand_bonds` without Ritz feeds
  does not cure it (0.36 of the peak left).
- The correlator route of `get_kondo_spectrum` at T > 0 (order=2) integrates
  the thermal correlator over all of w with the thermal steps `Theta`, and es
  has to start `THERMAL_MARGIN` kT below 0, where the transitions from the
  occupied excited states lie; do NOT warn there by the T = 0 rule on the
  lowest point of es
  (`test_holes_thermal_nh_2026_12_24.py::test_second_order_didv_of_an_excited_sample`).
- `ysr.get_impurity_thermodynamics` is the isolated impurity at T itself
  (`metalnrg.isolated`) plus what the metal adds, which goes through the shells,
  each read at its own T_N with two derivatives in ln T
  (`nrgspectral._ShellReader.curve`). Do NOT join the rows by lines, which smears
  an activated curve over a factor Lambda in T, the same way on every twist, so
  the spread over z does not show it
  (`test_audit_2026_12_27_nrg.py::test_a_free_spin_brings_its_own_thermodynamics`).
  Do NOT read the shells at T instead: above its T_N a shell misses the states
  cut (0.03 of S_imp on a plateau with two chains and keep 2000), and below it
  the levels of the finite chain freeze out (0.03 in C_imp at T_K and Lambda = 4)
  (`::test_two_metals_keep_the_plateau`,
  `::test_the_kondo_crossover_does_not_depend_on_lambda`). The one exception is
  `metalnrg.whole_chains`, short chains with every state kept, which carry high T
  (`test_holes_2026_12_28_impurity.py::test_thermodynamics_up_to_the_bandwidth`).
  beta_bar is 1.5 where the states cut are negligible, and goes up to
  3 sqrt(2)/Lambda below Lambda = 2.8 where they are not, at every T and the same
  for all twists (`metalnrg.beta_bars`,
  `::test_thermodynamics_at_a_third_of_the_bandwidth`). `cut_heat` is the
  certificate of the states cut. `mesh_error` holds the change on longer chains
  minus twice their cut, and the change on shorter chains up to `CUT_REACH`
  times the cut of the curve: do NOT drop the second, the first one hides the
  states cut from the curve
  (`::test_the_error_of_the_states_cut_is_not_hidden`), nor the third one, `RING`
  times the change on shorter chains, without which 0.04 in C_imp had 0.006
  (`test_holes_2026_12_28_impurity.py::test_the_ringing_of_finite_chains_is_in_the_error`).
  Do NOT go back to 0.75, which is 0.33 off in C at Lambda = 2
  (`test_holes_2026_12_27_imp.py::test_specific_heat_of_a_resonant_level`).
- `nrgthermo._free_chain_levels` drops a level by the largest scale of the shells
  that still read it (`scale=`), not by the hopping before the last site: a
  chain given by hand can rise again
  (`test_audit_2026_12_27_nrg.py::test_a_free_moment_on_a_chain_that_rises_again`).
- `channel_thermo` takes beta_bar = 0.75 for one channel and 1.5 for two, and
  `cut_entropy` bounds the entropy at T_N that the discarded states of the
  shells before would add (`nrgthermo.CUT_ENTROPY_TOL` = 3e-3). Do NOT read it
  as a strict bound: the losses of the shells add
  (`test_audit_2026_12_23_nrg14.py::test_a_free_moment_that_loses_its_entropy_warns`).
- `cut_ratio`, the lowest discarded energy of a shell over the largest LATER
  hopping, warns below `nrgspectral.CUT_RATIO_MIN` = 3. It is an alarm and not
  a certificate: junctions 10 to 19 percent off were at 3.3 to 3.5. Where a run
  at keep/2 exists, that run decides `converged`
  (`::test_a_cut_without_separation_of_scales_warns`).
- `josephson_current` marks the phases where the meshes of the average have
  ground states of different parity (`info["crossing"]`) and is not converged
  there; the current to read is `I_z` of each mesh
  (`::test_the_mean_current_of_a_0_and_a_pi_junction_warns`).
- The scale of a two-channel start shell comes from the first chain that has a
  second site; do NOT read `chains[0][1][0]`
  (`::test_a_channel_left_with_one_site`).
- The NRG tail of `nrgmps` has the same number of sites at every band D,
  and its hand-over check is relative to the largest hopping of the head
  (`test_audit_2026_11_21_nrg.py`).
- The ESR Krylov basis is closed under the Korringa operators on ED, and
  both Krylov routes end with a guard that raises naming `submode=None`
  (`test_audit_2026_11_21_esr_krylov.py`).
- The ESR relaxation has one jump operator per site and spin component, not
  one per pair of eigenstates, on the rates and on the Floquet route: the
  flip of a spin next to the tip spin moves its coherence to the partner line
  (`test_audit_2026_12_27_esr.py::test_free_neighbours_leave_the_bloch_line`).
- The dephasing of T2 in ESR is local noise on every site, inside the same jump
  operators, the diagonal included. Do NOT put one 1/Tphi on every coherence: two
  spins in equal fields with an exchange had 0.81 of the peak
  (`test_audit_2026_12_27_esr.py::test_equal_fields_with_an_exchange`). Below a kT
  of one width its thermal factor takes the width, but next to the ground state
  (`test_equal_spins_at_zero_temperature`, `test_a_level_next_to_the_ground_state`).
- The ESR band follows the drive on ED, on both routes (`esrstm._ed_band`,
  `follow=` of `ed_krylov_spectrum` up to 2000 states), and on the DMRG
  eigenstates as far as the solved states reach (`_mps_band`).
  `submode="KRYLOV"` on DMRG and on a larger ED space keeps the free-spin band
  and warns. The states that started the closing space are kept as an
  orthonormal basis: with repeated columns the loop does not end
  (`test_audit_2026_11_21_esr_window.py`, `test_audit_2026_12_25_esr.py`).
- The Krylov Kondo stop reads residual intervals: a Ritz state is in the
  window when theta - r <= top (`test_audit_2026_11_21_kondo_krylov.py`).
- On a chain in a Gaussian basis, `get_kondo_cloud` and
  `get_kondo_screening` measure `fc.channels` and `lead=`/`bath=` as
  original orbitals through `kondoscreening.original_orbitals`
  (`test_audit_2026_12_06_gaussian.py`).
- `ysr.get_stm_spectrum` reads the mark of a `set_gs()` state only from
  a live ED object, `get_kondo_screening` reads a frozen impurity charge
  from H, `get_kondo_cloud` sums the spins of an impurity of several
  sites, and the `e_cut` check of the leading-log flow has a second-order
  term (`test_audit_2026_12_10_kondo.py`; the STM mark in the full suite
  only).
- The hand-over basis at B = 0 is closed under the spin flip for every
  2Sz, a truncated 2Sz = 0 head included, which is not an eigenstate of
  R and otherwise handed over its up or its down spectrum by chance; do
  NOT give it the plain basis back (`test_audit_2026_12_13_handover.py`,
  full suite only).
- The cluster route refuses its arguments and keywords before any solve,
  refuses a cluster that breaks the spin flip (`FLIP_TOL` = 1e-6, not
  REAL_TOL), and fails an inf or NaN certificate; `spin_states` steps
  from the measured S (`test_audit_2026_12_13_cluster.py`).
- TASK on a `"python"` head takes the real gauge only for a real H and a
  drop of at most 1e-12, and its apply is matmul on laid-out operands
  (`test_audit_2026_12_13_task.py`).
- The spin route takes the joined basis at any field and joins the other
  members of a head of S >= 1 (`su2="auto"`), and its TASK warns naming
  nkry on the change of the curve only; the exact route switches its flip
  average off when a field splits the spectra
  (`test_audit_2026_12_13_spinroute.py`, `test_audit_2026_12_13_tail.py`;
  the triplet head in the full suite only).
- `charge_scan` reports the spread of a sector with one solve at maxm as
  None and warns naming starts; do NOT report it as 0
  (`test_audit_2026_12_13_scanspread.py`).
- `su2="auto"` refuses a shell that records a field, and the critical
  coupling of two channels refuses a bracket without the critical point
  (`test_nrgsu2.py`, `test_nrg_interleaved.py`).
- The inline TASK cache of a cluster head keys the backend and precision
  of the run; do NOT put them into `_tip_task_key`
  (`test_nrgclustermps_deferred_task.py`).
- TASK on a head with no `head_scan` warns when its lowest Ritz energy is
  below -E0_TOL of the head energy; do NOT key it on a `charge_scan` head
  (`test_nrgclustermps_sector.py`).
- A surrogate chain of several spins has its block charges chosen before
  a sector solve: the split of least block energy with J12 = 0, each
  parity in turn with J12; with a hopping, the single solve competes with
  every parity once a block parity is definite to `PARITY_GATE`; do NOT
  pin a split under J12, and do NOT gate on |t_b|
  (`test_ysr_parity.py::test_dimer_on_the_free_spin_side`, the case with
  J12 and the case on v3 in the full suite only).
- A cold sector solve of a surrogate chain whose blocks no term joins
  warns above `COLD_SPLIT_TOL` of the exact sector energy, the block
  energies by ED plus the constant of H; its cure is open, since the
  comparison with a product state of the sector (`session.md`) does not see
  a split that lies below every product state
  (`test_ysr_parity.py::test_a_cold_sector_solve_in_a_wrong_split_warns`).
- On a gapped bath the full density matrix at T > 0 counts every later
  site with its own partition function, the pairing and eps_k together
  (`env_eps` on Route A, `nrgpairing.site_log_partition` on Route B); do
  NOT go back to 4 states per site there, a decoupled tail was 1e-2 to
  1e-1 of the peak off with it
  (`test_nrg_pairing_routeb.py::test_route_b_counts_a_decoupled_tail`).
- The NRG routes that rebuild a model from the record of a ysr builder
  (Routes A and B of a gapped bath, the exact head, `twin_chain`) refuse
  a chain whose H is not the built one (`ysr.check_built_hamiltonian`,
  an exact `is_zero` proof);
  do NOT replace it by a tolerance on energies or vevs
  (`test_nrg_pairing_stm.py::test_a_chain_changed_after_its_build_raises`).
  The DMRG head with an NRG tail refuses it too
  (`test_audit_2026_12_23_nrgside.py::test_a_dmrg_head_refuses_a_hamiltonian_its_tail_does_not_know`).

- An NRG operator that keeps the fermion parity (a spin) takes the
  commutator, with its particle and hole halves kept apart, keyed on
  the parity of the charge of its shift and not on a flag of the shell;
  do NOT form chi'' from S(w) by detailed balance at every energy
  (`test_nrg_spin_spectrum.py::test_decoupled_tail_truncated_equals_short_chain`).
- The exception is a pair of a kept and a discarded state with |w| < T, whose
  commutator weight is (P + H) tanh(w/2T) (`nrgspectral._near_pairs`): the
  difference P - H does not vanish with w there, and W/w was 65 percent too large
  on a level at U = 0 and 44 percent on a level in a field of T/1000. Do NOT
  replace this by a wider `zero_cut`
  (`test_audit_2026_12_27_nrg.py::test_charge_susceptibility_of_a_free_level`,
  `::test_spin_susceptibility_of_a_level_in_a_weak_field`).
- A spin lives on a shell of spins only: `impurity_didv` and
  `stm_spectrum` refuse one, and the binned routes on multiplets and
  abelian are compared by raw poles or curves, never by binned poles
  (`test_nrg_spin_spectrum.py`).
- The static susceptibility of a spin at T > 0 adds the degenerate pairs
  as (weight - <O>^2)/T, and the T > 0 curve of chi'' broadens chi''/w
  below omega0, so it is odd, zero at w = 0 and integrates to it; do NOT
  use the reflected kernel of a tip on a commutator
  (`test_nrg_spin_spectrum.py::test_the_curve_of_chi_at_finite_temperature`,
  `test_static_susceptibility_at_finite_temperature`).
- A charge pseudospin (eta^z = (n - 1)/2, the pair eta^+) takes the spin
  route, and on multiplets the rank of an even operator of s = 0 is read
  off its blocks, rank 0 before rank 1, since eta^z and S^z share a
  shift; do NOT key the rank on a flag or a name
  (`test_nrg_charge_spectrum.py::test_charges_on_multiplets_equal_the_abelian_route`).
- tau^+ of an orbital pseudospin keeps the labels, so the Curie weight
  of pm subtracts |<tau^+>|^2 (`_curie`); do NOT assume the mean of a
  raising operator is zero
  (`test_nrg_orbital_spectrum.py::test_static_of_tau_plus_subtracts_its_mean`).
- A cross spectrum (`pairs=`) takes MA*(MB R) averaged with (B, A), a
  cross weight symmetric in A and B, so that S_{A+B} = S_A + S_B + 2 S_AB
  pole by pole where the kept R is not diagonal; do NOT drop the
  average, and keep the pairs out of by_operator, total and the sum rule
  (`test_nrg_spin_correlations.py::test_spin_of_two_orbitals_is_the_sum_of_their_spins`).

- A pairing with a phase (a junction) runs the complex pass of the NRG
  engine: every adjoint is `.conj().T` and every Lehmann weight
  `nrgspectral._weight`, which is the old real code to the bit; do NOT
  write a new adjoint of the engine as `.T`
  (`test_nrg_junction.py::test_untruncated_junction_equals_physical_ed`,
  with a complex warning as an error).
- The Josephson current is the expectation value of the bond of each
  lead on the start shell by the full density matrix (`junction_poles`
  current), not a difference of truncated ground energies, which jump
  by more than the phase dependence; the sum of the lead currents is
  the sum of their errors on a truncated run (`current_sum`), a lower
  bound of them, and the keep/2 run of `josephson_current` is the main
  check (`test_nrg_junction.py`). An absolute floor `CURRENT_ZERO` = 1e-12
  of the largest tunneling scale lets a current that vanishes pass
  (`test_audit_2026_12_23_nrgside.py::test_a_current_that_vanishes_is_converged`).
- `josephson_current` rotates a junction to a real pass only where the
  charge generator is found on the shell (`_charge_signs`) and the bands
  are flat; do NOT decide it from eps_d = -U/2
  (`test_audit_2026_12_23_nrgside.py::test_the_charge_rotation_is_found_where_it_exists`,
  `::test_the_rotated_junction_is_the_complex_pass`).
- The partner pole of a doublet in TASK is snapped to zero inside
  `taskkondo.zero_window`, set by the energy variance of the state over the
  gap, also for an H set as an MPO, and a pole that stays unresolved warns;
  do NOT take a fixed fraction of the bandwidth
  (`test_audit_2026_12_23_kondotk.py::test_zero_bias_of_a_truncated_doublet`,
  `::test_a_field_that_the_solve_resolves_keeps_its_splitting`,
  `::test_the_doublet_of_an_mpo_hamiltonian`).
- A dI/dV over a bias grid is summed over the distinct biases
  (`folded_dIdV`) by the caller; do NOT fold inside the three sums
  (`test_audit_2026_12_23_kondotk.py::test_sums_over_the_distinct_biases`).
  The leading-log flow takes one energy per group equal to rounding too
  (`::test_leading_log_flow_over_the_distinct_energies`).
- `get_kondo_screening` in the site basis is one sweep of the two-site
  terms 4 Sz_imp Sz_n; do NOT write it with Nup*Ndn*Sz, which the sweep
  does not serve
  (`test_audit_2026_12_23_kondotk.py::test_screening_by_one_sweep`).
- The flip average of the NRG needs the spin flip to be a symmetry of the
  shell together with its bath orbitals (`nrgspectral._flip_defect`), with
  one phase for all baths; do NOT decide it on equal spectra of 2Sz and
  -2Sz alone
  (`test_audit_2026_12_23_nrgflip.py::test_a_staggered_field_with_the_bath_on_one_orbital`,
  `::test_two_baths_need_one_flip_for_both`).
- `stop_omega` ends a chain only when every later hopping is below it too,
  since a weakly coupled bath has a small first hopping
  (`test_audit_2026_12_23_nrgflip.py::test_a_weakly_coupled_bath_does_not_end_the_chain`).
- The bins of a block pair depend on the mesh only, so that the two
  operators of a cross spectrum share them
  (`test_audit_2026_12_23_nrgflip.py::test_binned_cross_spectra_at_zero_temperature`).
- `chain_poles`, `stm_spectrum` and `kondo_nrg` at B = 0 run on multiplets
  by default too. A test of an abelian internal passes `su2=False`, and
  `nrgthermo._abelian_shells` is the reference of `kondo_nrg`
  (`test_audit_2026_12_23_nrgflip.py::test_the_spin_chain_runs_on_multiplets_by_default`,
  `test_audit_2026_12_23_nrgside.py::test_the_multiplet_pass_is_the_abelian_one`).
- A pole too narrow for the grid of the thermal convolution enters
  `thermal_didv` through the closed form of the Fermi function, and only when no share of it is wide;
  do NOT put it on the energy grid
  (`test_audit_2026_12_23_nrgflip.py::test_a_narrow_pole_through_the_fermi_function_of_the_tip`,
  `::test_a_pole_with_a_wide_gaussian_share_is_not_a_line`).
- On a gapped bath every bias of the thermal continuum has its own
  integral, zero when all are far inside the gap
  (`test_audit_2026_12_23_nrgside.py::test_a_bias_grid_inside_the_gap_reads_the_same_curve`).
- A star of M levels has a Wilson chain of at most M sites; do NOT return
  the sites beyond, which are levels the band does not have
  (`test_audit_2026_12_23_nrgside.py::test_a_star_of_m_levels_has_a_chain_of_m_sites`).
- `ysr.tip_convolution` integrates the BCS edge of the tip exactly in each
  cell of the grid; do NOT sample it
  (`test_audit_2026_12_23_nrgside.py::test_tip_convolution_is_the_integral_over_the_bcs_edge`).
- At T > 0 a pole many T wide is convolved with the tip on a grid up to
  2^`GRID_LEVELS` coarser than T/64 (`nrgspectral._grid_levels`), where the
  bound `GRID_DECAY` keeps the sum exact to rounding. A pole below omega0
  stays on the finest grid, since its Gaussian is reflected at w = 0; do NOT
  coarsen it
  (`test_nrg_adaptive_broadening.py::test_wide_poles_on_a_coarser_grid_give_the_exact_convolution`).
- The joined poles of a cluster head must add up to 1 within
  `JOINED_WEIGHT_TOL` = 0.05 (provisional), or the run is not converged:
  at T > 0 the TASK part reads the lowest state only
  (`test_audit_2026_12_23_clusternrg.py::test_the_joined_weight_shows_the_lines_of_the_other_charge`).
- `head_tail_poles(task=False)` has no TASK window, so it equals
  join="cut"
  (`test_audit_2026_12_23_clusternrg.py::test_the_tail_alone_with_the_default_join`).
- The certificates of a cluster head read a grid that reaches its poles,
  by points appended to the grid of the caller; do NOT space it again
  (`test_audit_2026_12_23_clusternrg.py::test_the_certificates_read_the_lines_above_the_band`).
- The TASK runs of an STM curve that a symmetry makes equal are run once
  (`ysr.stm_twins`), only where the record, the unchanged H and the vevs
  show it
  (`test_audit_2026_12_23_clusternrg.py::test_a_broken_symmetry_keeps_its_runs`).
- The driven rate equation of ESR has two forms, on the kept states and on
  the driven pairs, chosen by cost (`lineshape.PAIR_COST`); both are the
  null vector of the dense equation
  (`test_audit_2026_12_23_esrent.py::test_both_forms_of_the_rate_equation_are_the_dense_null_vector`).
  From `ITER_FROM` = 128 states up the first form is solved by iteration,
  and a point that does not contract goes back to the linear solve; do NOT
  lower it, 64 states are slower
  (`test_audit_2026_12_23_small9.py::test_the_iterated_steady_state_is_the_dense_null_vector`).
- The third-order sums run over levels and not over states
  (`conductance._merged_levels`), with one energy per level, so a bias on a
  level difference does not read the rounding inside a multiplet
  (`test_audit_2026_12_23_kondo9.py::test_levels_give_the_sum_over_states`).
- At T > 0 the leading-log flow takes one state per spin multiplet when H,
  the energies and the weights show the full spin symmetry
  (`leadinglog._multiplet_columns`), and keeps every state otherwise;
  `su2=False` of `leading_log_dIdV` is the reference
  (`test_audit_2026_12_23_kondo9.py::test_leading_log_on_one_state_per_multiplet`,
  `::test_multiplets_are_counted_once`, `::test_a_broken_symmetry_keeps_every_state`).
- The two-time term on commensurate steps comes from one trajectory
  exp(-iHt) S_l|GS> per spin component, and from the rows otherwise
  (`dmrgtwotime._one_trajectory_grid`); do NOT round the steps to make them
  commensurate (`test_audit_2026_12_23_kondo9.py::test_one_trajectory_gives_the_exact_rows`,
  `::test_incommensurate_steps_keep_the_rows`).
- Every step of that term that begins close to t = 0 may need a subspace
  expansion when a term of H skips a site (`dmrgtwotime._needs_expansion`,
  `t0=`), a row that comes back to t = 0 included; do NOT expand only the
  first steps of a trajectory
  (`test_audit_2026_12_23_kondo9.py::test_a_magnon_that_hops_over_a_site`).
- The penalty that fixes the filling of `atom.generate_atom` follows U, J
  and the one-body term (`atomicbasis._filling_penalty`), and small entries
  are cut relative to the largest one; do NOT put an absolute energy there
  (`test_audit_2026_12_23_small9.py::test_the_atom_has_its_electrons_and_the_hund_energy`,
  `::test_the_crystal_field_of_the_atom_in_a_small_unit`).
- The multiplet pass of the NRG diagonalizes through `nrgspectral._eigh`,
  which has a fallback for a LAPACK failure; do NOT call `eigh` there
  directly
  (`test_audit_2026_12_23_hunt5b.py::test_nrg_multiplets_survive_a_failed_eigensolver`).
- The states of negative time in the two-time term are the conjugates of
  those of positive time only for an H proven real and a ground state real
  up to a phase (`dmrgtwotime._conjugation_factors`); do NOT use this for a
  complex member of a doublet or for an H without terms
  (`test_audit_2026_12_23_kondo11.py::test_conjugate_times_give_the_exact_rows`,
  `::test_a_complex_member_of_a_doublet`,
  `::test_a_complex_hamiltonian_walks_both_ways`).
- The even part of the kernel `K_F` is evaluated once for all biases, and
  its cell averages take the variable t = c y^4 next to the log at t = 0; do
  NOT assume that t = 0 is the centre of a cell, since on a grid without
  t = 0 it is the end of one
  (`test_audit_2026_12_23_kondo11.py::test_cell_averages_of_the_kernel`,
  `::test_two_time_term_at_every_bias_at_once`).
- At B = 0 the third-order ED sum takes one hub per spin multiplet with
  weight 2S+1, only where `conductance._multiplet_weights` finds the full
  spin symmetry; the partners f and m still run over every state
  (`test_audit_2026_12_23_kondo11.py::test_one_hub_per_multiplet_is_the_sum_over_hubs`,
  `::test_a_broken_spin_symmetry_keeps_every_hub`).
- The Krylov route of a state of definite S^z_tot builds one space in each
  of the sectors m-1, m and m+1, which grow together under one budget, one
  drop scale and one stop (`krylovkondo._sector_spectrum`); do NOT give each
  sector its own nkry, and do NOT split a state without a definite S^z_tot
  (`test_audit_2026_12_23_kondo11.py::test_sectors_span_the_block_space_when_truncated`,
  `::test_sectors_stop_with_the_block`).
- The certificates of a T = 0 NRG curve read it with the scale of the last
  shell and the floor of the result (`nrgclustermps._read_scales`); do NOT
  take the smallest pole as omega0 there, since a zero mode of the finite
  chain then becomes the peak
  (`test_audit_2026_12_23_certs11.py::test_the_certificates_read_the_spectrum_above_the_last_shell`).
- The subgap level of a twist average is averaged with its sign
  (`E_parity`), and meshes with ground states of both parities warn
  (`crossing`); do NOT average |E_odd - E_even|, which hides the crossing
  (`test_audit_2026_12_23_certs11.py::test_the_subgap_level_of_meshes_on_two_sides_of_the_crossing`).
- `josephson_current` checks that every chain reaches its stop
  (`reached`), and only a current at rounding is exempt
  (`test_audit_2026_12_23_certs11.py::test_a_current_on_chains_above_the_gap_is_not_converged`).
- The cells of adaptive broadening are summed by a compiled loop
  (`nrgspectral.CELL_LOOP`, `ysrtk/cellkernel.py`), which takes log10 again
  next to the edge of a bin, so that its bins are those of `cell_index`; do
  NOT drop that step
  (`test_audit_2026_12_23_nrgspeed11.py::test_the_compiled_cells_are_the_numpy_cells`,
  `::test_cells_of_poles_far_apart`).
- `channel_thermo` and `channel_critical_coupling` run on spin multiplets
  only when Hc commutes with the total S^+ and every spin is a vector under
  it, [S^+, S^-] = 2 S^z included, to rounding
  (`nrgspectral._impurity_symmetric`); do NOT leave this to the tolerance of
  `nrgsu2.multiplets`, which accepts a field of 1e-9 D that polarizes a free
  moment
  (`test_audit_2026_12_23_nrgspeed11.py::test_a_weak_field_on_a_free_moment_keeps_the_sz_pass`,
  `::test_a_weak_exchange_anisotropy_keeps_the_sz_pass`,
  `::test_channel_thermo_on_multiplets_is_the_pass_on_sz`).
- With one width for all poles, a large sum stops at `KERNEL_CUT` widths
  through the `_pole_windows` that the sum with one width per pole takes. A
  change of the crossover h goes into `crossover`, `_half_line_kernel` and
  `_pole_windows` together
  (`test_audit_2026_12_23_nrgspeed11.py::test_one_width_within_the_cut_is_the_full_kernel`).
- A curve at T > 0 of the exact NRG needs a Wilson chain that ends below T. The
  default n goes through `nrgspectral._default_sites`, and every function that
  draws such a curve calls `nrgspectral._chain_reaches` once after the twists.
  Its bound `CHAIN_END_TOL` = 1 is measured: 1 percent off in dI/dV at omega_N
  = 1.2 T, 7 percent in chi''. Do NOT move it to T/100, which is only the stop
  of the chain
  (`test_audit_2026_12_25_nrg.py::test_the_default_chain_reaches_a_low_temperature`).
- Twice the spin up is the sum over spin only when the spin flip keeps the
  shell, its baths and the tip. A flip that also exchanges two orbitals keeps
  the first two and not a tip on one of them (a symmetric dimer in a staggered
  field). So `fermion_impurity_shell` puts the tips into `_flip_defect` and
  sets `StartShell.down` when they fail, and every route with a factor 2 reads
  `StartShell.down` first
  (`test_audit_2026_12_24_hunt.py::test_didv_of_a_cluster_in_a_field_has_both_zeeman_lines`,
  `test_audit_2026_12_25_nrg.py::test_a_junction_in_a_field_holds_both_spins`).
- The kept DMRG states of the ESR spectrum have a definite charge. On a chain
  where H and every spin operator conserve Nf, or its parity when H has a
  pairing term (`spectrum.PARITY`), `_separate_charges` rotates them, and every
  matrix element that the charge forbids is set to zero. Do NOT replace this by
  a threshold on the matrix elements, since the noise of v3 reached 1e-7 of the
  largest one (`test_audit_2026_12_25_esr.py::test_two_electron_numbers`,
  `::test_two_parities_with_a_pairing_term`).
- The bias from which dI/dV at T > 0 is read without the tip depends on the
  width: max(60, 36/b) T (`nrgspectral._thermal_cut`), also for the continuum
  of a gapped bath, counted from the gap. Do NOT go back to 60 T for every b: a
  pole there was 4% high at b = 0.15 and 29% at b = 0.05, with a step of dI/dV
  (`test_audit_2026_12_25_nrgdelta.py::test_a_pole_above_60_t_is_seen_through_the_fermi_function`,
  `::test_the_continuum_of_a_gapped_bath_far_above_the_edge`).
- `taskdmrg._probe` measures the two-site variance of a line against the energy
  of that line (floor `LINE_FLOOR` of the mean energy), never against max|eV|,
  since a far bias must not loosen the check of the lines at low bias
  (`test_audit_2026_12_25_kondo.py::test_a_far_bias_leaves_the_steps_at_low_bias`).
- Rounds of `taskdmrg._enlarge` that run out of work are `spent`, and the call
  warns whatever the last check says: on 16 polarized Hubbard sites it was 1e-4
  with 6e-2 of the peak off, since the flip had not reached the ends of the
  chain. Do NOT silence it by the size of the last check.
- The exact NRG head of the normal chains of `ysr` beyond spins 1/2 on one
  Wilson chain is `ysrtk/metalnrg.py`. Two chains keep 2000 states and are
  checked at keep/2. Do NOT raise `MAX_CHANNELS` to 3 without a new
  measurement: with states cut the zero bias value of three uncoupled spins was
  2.53 for 1.62. A new builder of `ysr` records `lead_mesh` (z, mesh), or None
  for a chain given by hand (`test_holes_2026_12_25_imp.py`). A new term of H in
  a builder of `ysr` is recorded on fc, and every reader of the record takes it
  or refuses it (`metalnrg.Metal`, `nrgpairing.chain_model`,
  `nrgmps.head_tail_poles`, `ysr.conserves_sz`), since
  `check_built_hamiltonian` passes for a term of the builder itself
  (`test_holes_2026_12_28_impurity.py`).
- A warm sample on TASK is the sum over the occupied DMRG eigenstates, each
  with a tangent space of its own (`kondospectrumtk/thermaltask.py`), which
  `get_kondo_spectrum` takes when `taskkondo.WarmSample` is raised. Do NOT
  populate the Ritz states of the ground state instead, and do NOT cut a
  multiplet at `p_cut`
  (`test_holes_2026_12_26_imp.py::test_a_warm_sample_against_ed`).
- The same start shell with a pairing on the first site of each chain
  (`Metal.delta`) is Route B for every gapped chain of `ysr` beyond spins 1/2
  on one lead (`nrgpairing._metal_poles`). `metalnrg.exact_poles` takes a pairing only
  next to a normal lead. Even and odd channels of one metal carry the same Delta, sign
  included
  (`test_holes_2026_12_26_imp.py::test_two_spins_on_one_superconducting_lattice`).
- A chain of `spin_chain_on_metal` with one superconducting lead passes the
  sector tools and TASK of `get_stm_spectrum` in both orders
  (`ysr.one_superconductor`, spins or one level). `stm_poles` still raises
  there, since it does not enlarge its tangent space: 5e-3 of the peak off in a
  field, with the whole sum rule there. With several leads TASK runs in `order="sides"` with
  `expand_rounds="auto"` only: the linear order stopped in an excited state in
  9 of 12 solves. Do NOT let two spins with `shared=` into the sector tools:
  the solve stops in a local minimum that depends on the start, 3e-3 apart on
  14 sites (`::test_the_parities_of_spins_on_one_superconductor`,
  `::test_task_on_a_chain_of_spins_on_one_superconductor`,
  `::test_two_spins_between_superconductors_on_task`).
- The tol= stop of the Krylov route at order 3 waits also for the Kondo logs of
  the intermediate states (`_KrylovSpace._log_sum`). A stop on the states below
  max|eV| alone left 1.4e-5 of the peak at tol = 1e-4
  (`test_holes_2026_12_27_imp.py::test_krylov_stop_holds_the_kondo_logs`).
- The even and the odd channel of one metal have the SAME twist
  (`Metal.twists`). Do NOT give them those of the interleaved NRG: the exchange
  between the two spins is the difference of the two channels, so two meshes
  leave a false one: the exchange of one mesh moved with z by 0.66 of its size at
  F = 0.1 (Lambda = 4), and by 0.10 with one twist. At
  F = 0 the two spins run on two metals, where each spin rotates on its own and
  the cut of the states cannot couple them. Do NOT add the sites in pairs
  instead: 0.29 off in 13 s, where the merged sites were 0.012 off in 25 s
  (`::test_two_spins_on_one_metal_that_do_not_talk`).
- The slopes of adaptive broadening go through a pairing on every site
  (`nrgspectral._pair_times`), so a chain with a normal and a superconducting
  lead takes the adaptive widths, and a YSR line there is narrow
  (`test_holes_2026_12_27_imp.py::test_slopes_of_the_poles_with_a_pairing`).
- A chain with a spin above 1/2 on a metal is a `Mixed_Spin_Fermion_Chain` with
  one site per spin (`ysr.spins_are_sites`) and no penalty. `kondo_chain` keeps
  its 2S spins 1/2.
- The continuum of an operator on a gapped bath begins at the lowest state of
  the other parity that its quantum numbers allow, plus Delta. In a field S^+
  and S^- therefore have thresholds of their own
  (`nrgpairing._spin_threshold`); do NOT put them back on E_sub + Delta
  (`::test_the_threshold_of_a_spin_in_a_field_on_a_superconductor`).

## The notes in full

Since the test reduction of 2026-12-13 (`docs/test_suite_reduction.md`),
a sentence below that says a speedup is "pinned by a count of what it
saves" may have lost that test: the memory counts (`tracemalloc`) and most
counts of a saving were removed, and only a count that a "do NOT" here
names, or that records a pick of the author, was kept. These pins run in
the full suite only (`DMRGPY_FULL_SUITE=1`): the STM mark after a new
Hamiltonian (`test_audit_2026_12_10_kondo.py`), the hand-over of a flipped
head (`test_audit_2026_12_13_handover.py`), the triplet head of the spin
route (`test_audit_2026_12_13_spinroute.py`), the SU(2) closure of the
scan states (`test_nrgclustermps.py`), the partners of the ESR Krylov
route (`test_esr_stm.py`), the leading-log flow on a device
(`test_kondo_leading_log_device.py`), the residual of `block_krylov` on
the backend (`test_task_gpu_backend.py`), the Kondo cloud length
(`test_kondo_cloud.py`), and the v3 against `"python"` cluster curve
(`test_nrgclustermps_backends.py`).

`get_kondo_spectrum` (`Spin_Chain` and the spinful fermion chains, see the
last paragraph) is the third-order perturbation theory of
Ternes, NJP 17 063016 (2015), arXiv:1505.04430; `mode="ED"` (full
diagonalization, any T) is the reference implementation and `mode="DMRG"`
(T=0 only, except `submode="TASK"`, see below) reproduces its two T=0-reducible pieces via the dynamical
correlator and the third one via a two-time TDVP construction. Read
`conductance.py`'s module docstring before touching a prefactor: every
normalization there was pinned against the paper's absolutely scaled Fig. 7
(arXiv v1 numbering; the docstrings' "Fig. 3"/"Fig. F" are that figure and
Fig. 5), and `tests/test_kondo_spectrum_paper_fig7.py` holds
pixel-digitized values from it (zero-bias peaks, +-4 mV tails, the 10 T step
asymmetry) that agree to ~0.005, except the in-field Kondo term, where the
code deliberately departs from the paper (see below). Two things there are
easy to get wrong and were, until 2026-09-12: the potential-interference
term's direct and exchange diagrams enter with OPPOSITE signs (a symmetric
electron trace leaves the reversed order's hole-like sign flip
uncompensated, unlike the Levi-Civita Kondo term), so it vanishes
identically at B=0; the summed form tilted the zero-field peak and made the
10 T asymmetry 5x the figure's. And F(eps,T) is the paper's symmetric closed
form eq. 22 thermally broadened with Theta', not the electron-like defining
integral eq. 20 applied to both diagrams, which differs at O(|eV|/omega0)
(3.5% at |eV|=omega0/5) and carries a sharp band-edge singularity at
eps=omega0. On the ED side the third-order sums run over thermally occupied
initial states only (O(n_occ dim^2), not dim^3) and F is tabulated once per
FBuilder (0.4 s; it used to be a per-point quadrature that took 28 s and 4
GB at 64 states).

**The Kondo term's exchange diagram departs from the paper (2026-09-26).**
The paper's eq. 25, and the formula under its Fig. 6, put the
reversed-order diagram's log at F(eV-eps_mi) = F(eV+eps_im). A brute-force
second-order T-matrix of the paper's own Hamiltonian, built as explicit
fermion x impurity operators with every intermediate state's denominator
read off H0 (`tests/test_kondo_spectrum_tmatrix.py`), puts it at
F(eV-(e_f-e_m)): the sample vertex acts first and creates the outgoing
electron, so the hole goes on shell at an outgoing energy of e_i-e_m, and the
outgoing electron has eV-eps_if. The two differ only when f != i, so the U
term (I_fi forces f=i), every zero-bias value and a free S=1/2 at B=0 are
unaffected, which is why none of the paper's figure values caught it; its
own 10 T curves were drawn from eq. 25, and
`test_kondo_spectrum_paper_fig7.py` now checks them against a paper-form
reconstruction (`_paper_form`) and pins the code's own values separately.
Do NOT "restore" eq. 25 to get back on the figure. The two-time DMRG/ED
route cannot express the new argument along G's t2 axis, so it builds a
second, sheared function Gx(s,tau) = G(-s,tau+s) =
<psi_l(-s-tau)|Sk|psi_j(-s)> from checkpoints of the same trajectories, and `kondo_term_from_two_time` takes (t, G, Gx) triples with
the one-sided kernel `K_F` (K_W is gone; the s->t direction reuses
conj(K_F), and since 2026-12-23 the even part of the kernel is evaluated
once for all biases, `twotime._kernel_table`).

Since the 2026-09-24 audit: `mode="ED"` raises `TypeError` on any keyword
it does not read (a misspelled `Jrho_s` used to remove the Kondo peak
silently); `mode="DMRG"`'s T=0 is the single converged state unless `n_gs=`
asks for the equal-weight manifold average (TASK warns when `n_gs` is below
the level it finds, except on one spin multiplet, `warn_left_out`,
`test_a_degenerate_level_warns_unless_it_is_one_multiplet`), for which `set_gs` alone
suffices, since it hands each member to the session unswept on the next
read (it used to push with `session.set_wavefunction`, which re-swept the
member, 2026-09-24 second-pass findings 13 and 14); `n_gs>1` takes only the
submodes that read the chain's state; and the potential term needs `es`
past the top of the S_k spectrum, not just past max|eV| as the second-order
term does, and uses trapezoid weights, so a non-uniform `es` is fine (the
Kondo potential term on a non-uniform `es` and the Kondo terms on a
non-increasing `es` both moved numbers when they were fixed, 2026-09-24
finding 13 and second-pass finding 17). `submode="CVM"`'s CG tolerance used
to be absolute, so the Kondo route at its default broadening returned a flat
curve of about 1e-8 where ED has a peak; it is relative to ||b|| since the
2026-09-25b pass. Since 2026-12-23 that solver is `cvm_solver="cg"`, and the
default of `"CVM"` is the direct solve (`dynamics.md`).

**`submode="TASK"` (2026-10-22)** is a third T=0 DMRG route for all three
terms: `kondospectrumtk/taskkondo.py` builds a `KondoSpectrum`-shaped
object from the tangent-space Krylov spectrum (`pyitensor/task.py`,
arXiv:2510.07279) and feeds it to `conductance.py` unchanged, so every
prefactor and the exchange-diagram argument are inherited from the ED route
rather than reimplemented. Exact at saturation (`cutoff=0`) once the Krylov
space is exhausted (2e-11 on a 10-site S=1 impurity chain at `nkry=400`);
`itensor_version="python"`, 3 and `"julia_live"` (`taskdmrg.BACKENDS`;
v3 exports its site tensors to the same Python code,
`taskdmrg.session_spectrum`), the default on all three, and the correlator
route (order=2 only) on v2; the near-zero Ritz energies are snapped
to 0 or the zero-bias point is rounding-dependent on a degenerate ground
state. It is in `_N_GS_SUBMODES`, checked on a Kramers doublet. A Ritz
energy below the snapping window means the state handed over is not the
ground state (DMRG stopped at a mixture of a near-degenerate doublet), and
`TaskKondoSpectrum` warns (2026-10 audit, finding 3).

**The zero window of the TASK poles (2026-12-23).** A Kramers partner has
to sit at exactly zero energy, or the zero-bias value loses its elastic
part. On a truncated state the partner comes out at an energy set by the
error of the state, not at rounding: at 9 sites and `maxm=10` it sat at
1.55e-9 with a snapping window of 5.7e-12, and dI/dV at zero bias was 0.386
where ED gives 1.159. `zero_window(sigma, gap)` is the smallest of
`PARTNER_ERROR` sigma^2/gap, 0.1 sigma and 0.1 gap, with sigma^2 the energy
variance of the state (`taskkondo.energy_spread`). A field that the solve
resolves lies outside it and keeps its splitting. A pole between the window
and sigma cannot be decided, so it warns
(`tests/test_audit_2026_12_23_kondotk.py`).

**The TASK spectrum is batched and cached (2026-11-10).** Four changes,
none of which moves a number (1.7e-10 on a 24-site chain, 117 s to 28 s):
`TangentSpace.apply_many` applies an operator to a stack of tangent
vectors, and `block_krylov` and `projected_spectrum` use it; the operator
MPOs go through `task.compress_mpo` before the P S P matrices are built
(AutoMPO gives a one-site operator bond dimension 2); `task.real_starts`
removes a global phase from each start when the state and H are real, so
Sy no longer makes the basis complex; and `taskdmrg.session_spectrum`
keeps the last `SPECTRUM_CACHE_SIZE` spectra on the chain
(`_task_spectrum_cache`) under a digest of the exported arrays. The key is
the content on purpose: do NOT replace it by a flag of the chain, since
`n_gs` sets each member with `set_gs` and a flag would return the first
member's spectrum for all of them. Since 2026-11-14 it serves `n_gs>1`
too, because the members are kept on the chain (see the paragraph on the
2026-11-14 speedups of the TASK route); before, every call got new members
from `get_excited_states` and built again (2 builds per `n_gs=2` call).
The MPOs of the starts, and that of H on v3, are left uncompressed, which
is not tested either way. At
`maxm=100` the factor is 3.9 (172 s to 45 s, with `BATCH_BYTES` at 256 MB;
1 GB was slower and doubled the peak memory). Two fresh v3 solves of that
chain at `maxm=40` differ by 3e-3 of the peak with the same code, so
compare old and new code on one exported state, never across runs. On
d22 (40 sites): 691 s to 217 s at bond dimension 100 and 3701 s to 1350 s
at 200, on one core, with less memory (3.1 to 1.9 GB, 10.7 to 5.8 GB); and
1477 s on the RTX A2000 at 100, so the card loses by 7 in float64. The gain is on NumPy
only: on JAX old and new take the same time, and the new code's JAX host
memory is higher (4.6 GB against 2.2 GB on 24 sites), which is open.
`tests/test_task_batched_spectrum.py`.

**Unconverged TASK poles are measured and warned about (2026-11-10).**
`TaskKondoSpectrum.residual` is the Lanczos residual of every Ritz state
(`block_krylov(residual=True)`), `convergence(emax)` the count, weight and
largest step of the poles that have one, and `get_kondo_spectrum` warns
above `taskkondo.UNCONVERGED_STEP`. At T=0 a pole with a residual is a
sharp step at an energy that moves with `nkry` and with rounding of the
solve: two solves of one 24-site chain gave dI/dV different by 3e-3 of the
peak (1.3e-2 from `nkry=200`), and JAX against NumPy by 2e-5 on one state,
old and new code alike, with the converged poles equal to 4e-17 eV. This
is the Krylov error, not a bug, and a larger `nkry` shrinks it without
closing it on a long chain. Do NOT smooth the steps by the residual
(tested: the difference between runs went down by 4 and the rms error
against `nkry=300` doubled). Seeding the solve was not tried; it would hide
the difference between runs, not the error. What was measured to remove it
is the thermal step of the leads with the sample in its ground state
(2.9e-6 between two solves at 0.3 K, full third order), valid while kT is
far below the lowest pole. That is `T>0` on the TASK route since
2026-11-10 (the author's pick: "T with a guard"): `TaskKondoSpectrum(T=)`
keeps `p` on the ground state and raises `ValueError` when the Boltzmann
factor of the lowest pole above the ground state exceeds
`THERMAL_OCCUPATION` = 1e-3. Do NOT turn the raise into a warning or
populate the Ritz states thermally: the tangent space holds the
excitations of the ground state, not those of an excited state, so its
sums from an excited row are incomplete. The guard (`_check_cold`) takes
the lowest pole minus its residual and wants it converged (a Ritz energy
is an upper bound: 0.47 meV at `nkry=3` for 0.29 meV), counts the poles
within 1e-3 kT of zero as the manifold of `n_gs` and raises when there
are more than `n_gs`-1 (a truncated partner sits at 1.5e-9 eV, not at 0),
and raises on a reached pole below the state. Keep all three. A state the
spin does not reach (an Ising neighbour, 5e-2 of the peak) is seen by
`_check_hidden` on spin chains without a sector; do NOT run it with
electrons, where its random start leaves the charge of the state. With
`n_gs>1` the `n_gs`-1 poles closest to zero within `manifold_window`
(Gamma0, the split the `n_gs` average accepts without a warning) are
members too and skip the last two checks (2026-11-13 re-read): with 1e-3 kT
alone the partner fell outside below about 17 mK on the 9-site test
chain and the call was refused, while T=0 and 0.1 K ran. The DMRG
energies of the members are NOT the window: they agree to far below the
1.5e-9 eV at which the partner's Ritz energy sits, and a window of twice
their split still refused the call
(`tests/test_audit_2026_11_13_reread.py`). At T>0 the warning counts a pole only when its third nearest pole
is further than 5.4 kT (`THERMAL_WIDTH`), a rule fitted on one 24-site
chain, and weighs it by min(1, d/(5.4 kT)), with d = min(r, r^2/g) an
estimate of the distance a Ritz energy with residual r can still move, g
being the distance to the nearest other Ritz energy. It is NOT the
Kato-Temple bound, which needs the gap to the rest of the spectrum of PHP:
a loose pole can sit 5x further than r^2/g from its eigenvalue (3x3
counterexample in the `_thermal_shift_factor` docstring, 2026-11-13
re-read), so do not call it a bound or use it for anything but the size
of the warning (2026-11-12, the author's pick
after the 2026-11 hunt: a gapped 20-site chain at 0.1 K warned of 4.1e-3
for a true change of 6.5e-8; now 3.0e-5). Measured on two chains, the
size stays between the true change and the old size, and a uniform
24-site chain still warns where the true change is near 1e-3. T=0 is
unchanged; there the size is that of one step and the whole curve on
pole-resolved biases can move more (0.34 against 6.4e-3 on the gapped
chain), which is left as it is. The other DMRG submodes still raise at T>0. In `_overlap_columns`,
`row_overlaps` and `project_rows` a real store is never multiplied by a
complex array directly, since NumPy then copies the store as complex
(4.7 GB against 1.9 GB on 40 sites at bond dimension 100).
`tests/test_kondo_task_convergence.py`.

**The 2026-11 hunt (2026-11-12)**, `docs/audit_2026_11_hole_hunt.md`,
left these rules. `conductance.second_order_dIdV` sums over the occupied
initial states with the relative `P_CUT` of the third-order terms
(`p_cut=0` is the full sum) and builds its Theta arrays per block of
`CHUNK_ENTRIES`; it was O(n_eV dim^2) in time and memory (6.5 GB at 904
TASK states and 241 biases). `third_order_kondo_dIdV` builds its
coefficient tensor per block under `COEFF_BYTES`, with BOTH tunnelling
directions inside each block: one block is the old code path, and building
the blocks once per direction cost 36 to 46%, so do NOT split them by
direction (since 2026-11-14 the blocks are over a shared index and the
exchange accumulators of `EXCHANGE_BYTES` are gone, see the next
paragraph). `FBuilder.__call__` evaluates F0 only
outside its table; `Theta_prime` is a series below |x|=0.05, where the
closed form lost every digit; the table is accurate for omega0 >~ kT only
(2e-4 of F off for omega0 << kT, outside the paper's regimes, left as it
is, since widening it moves numbers); `stepfunctions.cached_fbuilder`
keeps the last four tables across calls, shared, so never mutate one. The
ED eigenbasis spin operator is sparse times dense. The leading-log flow
runs in real block arithmetic when the block form of the bare vertex is
real to `REAL_TOL` (the complex code stays for a field along y), and
`_hole_sum` reads r and omega0+|x| from tables built once per flow, up to
`HOLE_TABLE_BYTES` (256 MB), so the 9-spin call with 241 biases is the
same as before; still one core. A site with no spin gives the potential
scattering 2*pi*4*U^2 on the LL route, as on order 2 and 3: the stop needs
a strict crossing and a zero bare vertex gives a coupling ratio of 0. The
two-time G comes from three bra trajectories of S_l|GS> run once, so a t2
row costs only the three trajectories of Gx (on commensurate steps three
trajectories serve the whole grid since 2026-12-23); below saturation this moves
the term by the TDVP truncation error (up to 1.8e-3 of the ED peak at
`maxm=4`), with the error against ED the same size as before. The grid of
the two-time term is validated before any TDVP step, and the correlator
route warns when `es` cuts the elastic line or stops below max|eV|. In
`get_kondo_spectrum` the mode is validated first, and `n_gs` before
anything is built. Not applied: computing Sz once for the second-order
and potential terms of the correlator route (8% of the call on HEAD, re-measured
2026-11-13 after finding 11; 4% before it).

**The 2026-11-14 speedups of the ED route** (`docs/kondo_speedup_plan.md`
items 1 to 6; `tests/test_kondo_speedups_ed.py` pins each one by its
numbers against the old form kept there and by a count of what it saves).
On one core the 10-spin chain of the plan went from 5.4 s to 1.1 s at T=0
and from 6.7 s to 2.4 s at 1 K, and 9 spins at 20 K from 20.2 s to 7.7 s,
with every curve within 2.1e-15 of its peak of the old one. Six rules come with it.
(1) The second- and third-order sums skip the final states f whose step
is closed for every occupied state and bias (`_final_states`:
min_i (e_f - e_i) <= max|eV|, plus `THETA_CUT` = 40 kT at T>0), exactly 0
at T=0 and below 1.7e-16 at T>0. It is a mask and not a prefix, since the
TASK and Krylov spectra need not be sorted, and m is never cut, since it is
virtual. (2) A real H runs real: `edkondo.eigenpairs` diagonalizes it with
a real eigh when its matrix has no imaginary part (exact zeros, not a
tolerance), keeps the pairs per ED object (`_REAL_EIGH`, weak) and leaves
the ED object's own complex `get_diagonalized_hamiltonian`, which
`edtk/dynamics.py` reads, untouched; Sx and Sz come out real and Sy as i
times a real matrix, and `conductance._spin_triplet` reads that form off
the arrays. Every sum of orders 2 and 3 is a trace over each degenerate
level, so the basis the real eigh picks there moves them at roundoff; the
adaptive flow of `order="LL"` is not a sum and moves at its `rtol`
(1.8e-11 of the peak on 5 spins at zero field and 1 K, 3e-15 with a
field), which the ledger records. Read a sparse matrix through a COO copy (`edkondo._values`),
never through `m.imag.count_nonzero()`: `m.imag` shares its data with m,
and count_nonzero sums duplicates in place, which made H non-Hermitian on
a mixed S=1 and S=1/2 chain (H not in canonical form) and moved its Kondo
spectrum by 1% of the peak. (3) On that form R = Im coeff is the real
triple product of (Sx, Im Sy, Sz), since every Levi-Civita term holds Sy
once (`_levi_civita`): a numba kernel above `NUMBA_ENTRIES` = 4e6 entries
(3.7 ns per entry, against 72 ns for the complex einsum) and NumPy below,
because the kernel's first call in a process costs 0.4 s even from its
disk cache; both make the same operations in the same order. (4) F is
even, and that is used only exactly (F0 at T=0, with arguments that are
exact negatives) or when `FBuilder.odd_part`, measured at construction and
about 1e-14, is below `EVEN_TOL` = 1e-13; any other F keeps the exact form.
The potential term is chunked over biases and its two F arrays serve both
directions. (5) Several blocks of coefficients are blocks over a hub index
(`_kondo_hub_blocks`): R is symmetric under every permutation of (i,f,m)
for Hermitian spin matrices, the direct diagram is complete on a block of
initial states and the exchange diagram on a block of final states, so
every coefficient is built once per call, the direct diagram reads its F
off the exchange tables of the other direction, and the exchange Theta of
an occupied state is 1 minus the direct one. Do NOT go back to groups of
biases with exchange accumulators: they built the blocks again for every
group (7 times at 917 occupied states of 1024 and 241 biases). (6) Theta's
series below |x| = 1e-4 is 1/2 + x/6 - x^3/180 and its tail above 40 is
(|x|-1) e^-|x|; the closed form just above 1e-4 loses up to 2e-13 to
cancellation, which is left as it is. Item 2 of the plan, the s->t
exchange table read as the transposed t->s one, was measured and not
applied: after the cut of final states it saves n_f/(2 dim) of the F
entries, and it gave 0, 4 and 2% on the three chains, the copies of the
transposed block eating the rest. The plan's cache of the eigenbasis spin
operators per ED object and site (item 3) was not done.

**The 2026-11-14 speedups of the TASK route** (`docs/kondo_speedup_plan.md`
items 6 to 10, with the measurements; `tests/test_kondo_speedups_task.py`
pins each one against the old form kept there and by a count of what it
saves). On one core the 20-site chain of the plan went from 2.6 s to 1.1 s
at order 2 (nkry=100) and from 22.4 s to 14.2 s at order 3 (nkry=300,
0.3 K), and the scan of 4 values of U at n_gs=2 from 17.5 s to 4.9 s.
The rules that come with it.
(1) `order=2` builds row and column 0 of Sx, Sy and Sz only
(`TaskKondoSpectrum(order=2)`, `column_only`), under its own key of the
spectrum cache, and the third-order sums refuse such a spectrum
(`conductance._require_full_matrices`). Do NOT serve an order=3 call from
a column entry; `connected_to_ground_state` on a column sees the direct
transitions only, which is what order 2 sums over.
(2) On a real basis an operator that is a phase times a real one is
applied as the real one (`task.real_up_to_phase`, the phase snapped to
1, -1, i or -i), and its matrix comes out as that phase times a real
matrix with exact zeros (`_exact_phase_form`), the form
`conductance._spin_triplet` reads. A complex basis keeps the complex
code bit for bit.
(3) `block_krylov` takes the overlaps of Hq from the first projection
pass of `add()` (of the residual on the last block, of `_overlap_columns`
when no residual is asked for or a candidate is skipped at a full basis),
and does not gauge a Krylov candidate before its passes, since
`apply_many` ends with the gauge; the starts are still gauged first. Once
Ritz pairs converge, the next Krylov vectors are set by what rounding
leaves of the residual, so the entries of Hq differ between two codes far
above rounding (8.7e-3 of max|Hq| between the old and the new code, and
2.7e-2 between the old code and itself with its starts scaled by
1+1e-15). Compare the converged Ritz values (4e-15), never the entries.
(4) On "python" the export copy of the state is rotated to a real gauge
and H is written as a real MPO before the tangent space is built
(`taskdmrg.real_gauge_state`, `task.real_mpo`), and the spectrum keeps
`imaginary_dropped`, the norm of the part of the state this drops
(below 3e-8, the floor of its measure, on the chain of the plan). Above
`REAL_GAUGE_DROP` = 1e-6, for a complex H, and for a state that is not
real up to a phase the arrays are used as exported and nothing moves;
the last is every `n_gs` member that is a complex mixture of a doublet,
so n_gs>1 does not gain from it. Do NOT test the realness of the
"python" H entry by entry: AutoMPO writes S_y S_y with imaginary site
tensors and its compression mixes the channels, so the MPO of a real H
is complex entry by entry (`real_mpo` decides on the span of the real
and imaginary parts, bond by bond). It moves numbers, see the ledger:
the converged poles by 4e-15 of the width, dI/dV by 3e-14 of its peak at
nkry=300 and by up to 1.5e-6 at nkry=100 and T=0, where the loose poles
are steps. This is what makes rules (2) and (3) count on "python": before,
its basis was complex.
(5) With `n_gs>1` on TASK the manifold is kept on the chain
(`kondomethod._task_manifold`, `_n_gs_manifold`, one entry) under a
digest of the site arrays of the solved state gs0 and of H, n_gs, the
chain's `_gs_solver_key` and `excited_gram_schmidt`; a repeat call takes
the same members, as detached copies, and the spectrum cache serves their
spectra (a scan of 4 values of U: 4 solves and 8 builds became 1 and 2,
17.8 s to 4.9 s). It was one of the plan's choices for the author,
taken on 2026-11-14 knowing that it fixes the manifold between calls, so
repeated calls no longer differ by solver noise (4e-9 to 2.6e-8 of the
peak on the 9-site doublet). It runs on "python" and v3, where the
members' exports are the same from call to call. H stays in the key although
`set_hamiltonian` drops the entry: `set_gs` of the old state after a new
H must miss. The entry is dropped wherever `_dcex_excited_cache` is
(`restart`, `set_hamiltonian`, `_reset_dmrg_state`, `__deepcopy__`),
since its members are MPS of the session. Other submodes solve the
manifold at every call, as before.
(6) The residual of `block_krylov` is formed on the backend: the
remainders of the last block stay there, and only their Gram matrix and
the overlaps of Hq come to the host. `tests/test_task_gpu_backend.py`
reaches that branch with nkry=2 on `impurity_chain(nb=3)` (9 of 23
states; the older JAX test runs on an exhausted space, which has no
residual) and spies on `to_host` for a tangent vector, which the code
before brought over for every remainder. It was not timed: on a device
it saves the transfer of one block of tangent vectors per spectrum.
(7) The spectrum cache keeps a matrix that is real as its real part and
one that is imaginary (Sy on a real basis) as its imaginary part, by
exact zeros (`taskdmrg._stored`), so an entry of a real basis takes half
the memory (35 MB at nkry=400); what it hands out is a new complex array
with the same values, as before. The bound is still a count
(`SPECTRUM_CACHE_SIZE` = 8), not bytes, which was left as it is.

**Spinful fermion chains (2026-10-22).** `get_kondo_spectrum` lives on
`kondospectrumtk/kondomethod.py::KondoSpectrumMixin`, inherited by
`Spin_Chain`, `Spinful_Fermionic_Chain`, `Spinful_Fermionic_Chain_Native` and,
since 2026-12-24, `Mixed_Spin_Fermion_Chain`
(`tests/test_mixed_chain_readers.py`);
nothing in the route reads the site statistics, only `Sx/Sy/Sz[site]`, the
Hamiltonian and the session. `edkondo` takes its spin matrices from
`edobj.get_operator()`, so a conserved sector restricts them (Nf=n makes a
6-site Hubbard chain 924 states instead of 4096). In an Sz sector the
populations are those of the sector and every other state is of the wider space
(`kondomethod._ed_space`): do NOT take p as a function of the energy, and do NOT
give the members of a multiplet outside the sector a weight
(`test_holes_2026_12_28_spectra.py::test_kondo_spectra_of_the_sectors_add_up`, the
leading-log route on the Heisenberg chain in the full suite only).
TASK agrees with ED to 1e-11 on both classes at saturation; at maxm=12 on 6
sites the interleaved class missed by 3.5e-2 and the native by 8e-3 (at
equal maxm, which is not the same truncation on twice the bonds, so the
two-site S_site there is a likely cause, not an isolated one). `tests/test_kondo_spectrum_spinful.py`,
`examples/kondo/kondo_third_order_hubbard_VS_heisenberg`. The potential
term's `es` coverage check compares against the measured
`sum_k <S_k S_k>` on a fermion orbital (below 3/4 by the empty and doubly
occupied weight), not S(S+1). On a chain too short for the session the
correlator route's Kondo term is the exact ED one, and `order=3` with a
correlator submode raises on v2 and `julia_live`, which have no TDVP for
the two-time term (2026-10 audit, findings 2 and 4).

**Kondo screening on a Wilson chain (2026-10-30)** is a different method
that shares only the folder of its examples (`examples/kondo/kondo_screening_*`):
`wilsonchain.py` (Wilson chain of a band, `anderson_chain()` for one or two
levels) and `kondoscreening.py` (the NRG-MPS diagnostics of
arXiv:2501.10746, `get_kondo_screening` on both spinful chains through
`KondoScreeningMixin`). Nothing in `kondospectrumtk/` is involved. Every
diagnostic is a vev (M_imp = 4<Sz_imp^2>, M_n = 4<Sz_imp Sz_n>, Schmidt
coefficients from the single-occupancy block of the impurity density
matrix), so ED cross-checks it; what limits it is `maxm`, see
`docs/development.md` 4.8d. `tests/test_kondo_screening.py`.

**Open Wilson chains (2026-10-30)**, arXiv:1611.05291, are in `wilsonchain.py`
(`open_wilson_chain`, `renormalized_wilson_chain`, `boson_bath_chain`,
`spin_boson_chain`, `oscillator_chain`, `anderson_chain(kind=)`): C2 must give
Re G_bath(0) of the continuum at every length for a spectrum that vanishes
at omega=0, which `tests/test_open_wilson_chain.py` pins to 1e-10; for a
finite density of states at the Fermi level the shifts are regularized
principal values and C2 is only approximate. See `docs/development.md` 4.8e.

**The real-space Kondo cloud (2026-10-30)**, `kondocloud.py`, is Holzner
et al., arXiv:0906.2933: `anderson_lead()` (dot at the end of a uniform
lead, L sites in total, native class by default) and `get_kondo_cloud`
on `KondoScreeningMixin` (Sigma(x), xi_a, T_K of eq. 4). Sigma(L-1) = 0
is exact only for a singlet, so L even at N = L; `half_filling=True`
(the Nf sector) is needed away from ed = -U/2 and did not converge on
`"python"` at L = 40. `tests/test_kondo_cloud.py`, `docs/development.md`
4.8d. On a chain in a Gaussian basis, fc.channels and a given `lead=` are
original orbitals, and the cloud measures them through the rotation, as
`get_kondo_screening` does: both go through
`kondoscreening.original_orbitals`, which also refuses an impurity that is
not a fixed orbital. Do NOT measure on fc.channels of such a chain without
it; the sum rule cannot catch the error, since sum_i S_d.S_i is invariant
under a rotation of the lead (`test_audit_2026_12_06_gaussian.py`).

**The thermal Krylov route (2026-11-12)**, `get_kondo_spectrum(mode="ED",
submode="KRYLOV")` in `kondospectrumtk/krylovkondo.py`, asked for by the
TaSe2 session and moved from its scripts (`edk_thermal.py`,
`si13_cmf.py`): the initial states are the low states of the sparse ED
Hamiltonian, down to the relative Boltzmann weight `p_cut` (1e-8), and
each one gets ONE block Krylov space from S_x|i>, S_y|i>, S_z|i> of the
tip site, orthonormalized as a whole. Do NOT split it into three Lanczos
spaces: once Sz is not conserved they overlap and double count, 2.7
relative error on 5 spins in a 120 degree field (pinned by
`test_three_separate_spaces_double_count_with_a_field`). With S^z_tot
conserved and an initial state of definite S^z_tot the split into sectors is
exact, and `_sector_spectrum` builds it since 2026-12-23. On 12 spins it is
2.5 to 4.5 times faster, and the curve moved by at most 8.0e-9 of its peak.
The space is kept
orthogonal to |i>, so [i] + Ritz states is orthonormal, and a
`StateSpectrum` with p one-hot on i feeds the three sums of
`conductance.py` UNCHANGED; do not reimplement them (the TaSe2 version had
U=0 only). Ritz energies within the degeneracy tolerance of E_i are
snapped to it, as on TASK. Exact once each space is exhausted: 1e-15 to
1e-12 against ED on every model of `tests/test_kondo_krylov.py`.
The SU(2) reduction (`su2=None`, the default, or `su2=True`) takes one
member per multiplet with weight 2S+1, the one at
Sz_tot=0 for an integer S and at Sz_tot=+1/2 for a half-integer S, and
checks [H, S_tot]=0 on a random state; `su2=True` raises when it fails,
`su2=None` takes the full sum. Do NOT go
back to the sector of the smallest |Sz_tot|: a spinful fermion chain with
no Nf sector holds both kinds of S, and that sector dropped every
half-integer multiplet, 0.338 of the peak off ED on a 3-site Hubbard
chain (2026-11-13 re-read, `tests/test_audit_2026_11_13_reread.py`). mode="ED" accepts no other submode (it stays an unknown
keyword, TypeError), and order="LL" with it raises. Full ED refuses
a block above 2000 states (`algebra.maxsize`, on the largest block of
`edtk/eigenblocks.py` since 2026-12-14), so above 12 spins 1/2 with Sz
conserved and above 10 without, this is the only ED route. README:
`docs/new_methods/kondo_krylov_thermal/`.

**The 2026-11-14 work on the Krylov route** (`docs/kondo_speedup_plan.md`
items 11 and 12 and the `su2` choice; `tests/test_kondo_speedups_krylov.py`
keeps the old `state_spectrum` and compares on a TRUNCATED space, since an
exhausted one cannot see a change of the basis). `state_spectrum` builds
nothing of the size of the Hilbert space twice: Q^H H Q from the
coefficients of the projections (block Gram-Schmidt, since 2c41a22), the residual from the recurrence (W, the part of H B
outside the space for the last block, taken BEFORE the DROP_TOL cut, or a
deflated direction reports zero), the matrices in Krylov coordinates, and
S- as the transpose of S+ when that is exact (`_minus_is_transpose`). The
basis is the same to the last bit; dI/dV moved by 6e-16 of the peak, and
`state_spectrum` went from 0.67 to 0.60 s per state on 12 spins. Four
rules. (1) The block Gram-Schmidt over the whole space (merged on
2026-11-14 by the author's pick, 1.7x on `state_spectrum` on 12 spins)
changes the basis at roundoff and moved dI/dV by 3e-13 of the peak and
the matrices of the truncated test by 3.6e-13, so that test asks 1e-12
for the matrices; do not tighten it back. An unexhausted space is that sensitive (the
old code with its three start vectors in another order moves by 2.5e-14
on 10 spins and 6.7e-12 on 12). (2) Compare two versions with eigsh
seeded (a `v0`): SciPy 1.18's eigsh draws its start vector from fresh
entropy, and two runs of the same code on 12 spins differ by 9e-12 of the
peak. (3) The Krylov spectra of a real H already have the real form of
`_spin_triplet` (since 84090c0, pinned by a test); what costs is the two
exchange F tables, 90% of the third-order term of one state, with n_f
about the whole basis here. Plan item 2 is taken on this route only
(`transpose_exchange=True`, set by `krylov_kondo_dIdV`; the full ED route
keeps the plain loop, where n_f is far below dim): the -eV exchange table
on final x final is the +eV one transposed, n_f/(2 dim) fewer F values,
nothing moves at T=0 (exact negatives, F0 exactly even). On Triton it gave
1.49x on the term with a field on 12 spins, and the block Gram-Schmidt
1.46x on `state_spectrum`; the call went from 52.5 to 36.4 s (21578925). (4) `su2=None` is the default since 2026-11-14 (the decider's
pick, confirmed by the author): the reduction when the checks pass, the full sum when one fails
with `SU2Error`, the only error it falls back on, so an error of the
eigensolver still raises. It rests on the weight cut of the full sum,
exp(-x) > p_cut on every multiplet whatever its 2S+1 (`ded5439`); do NOT
go back to the cut on (2S+1) exp(-x) relative to the largest weight: it
kept two multiplets at 18.5 kT on the zero-field 12-spin chain at 1 K and
moved dI/dV by 2.4e-8 of the peak, against 3e-12 between nkry=100 and
200 (the old cut passed on 7 spins at the default p_cut only because no
level lies between the two cuts there). With it auto and off agree to 2.5e-12 on that chain
(19 s against 66 s) and to 3e-15 on 7 spins and on the 3-site Hubbard
chain with no Nf sector. A test that reads the full sum on an SU(2)
chain passes `su2=False`, and the Krylov tests keep their own copy of
that Hubbard chain, since importing `test_audit_2026_11_13_reread.py`
starts juliacall. (5) The residual stop of item 12 is opt-in, `tol=`
(None by default, the author's pick of 2026-11-14): it fired only above
the default nkry on the chains of the plan, and an always-on stop cost 8%
of `state_spectrum` there. A check reads Hk[:n, :n], which is complete
once the coefficients of the last block are in, and stops with the eigh
it made, so a stop is the fixed space of that size; the window is
conductance._final_states' (max|eV|, plus THETA_CUT kT), which is why
`spectra()` and `state_spectrum()` take `emax`. Since the 2026-11-21 hunt
(finding 14) a Ritz state is in the window when theta - r <= top, with r
its residual, and the stop waits until all of those are converged; a
window that no interval reaches is still a stop. Counting only
theta <= top stopped at the first check on the polarized 12-spin chain
and lost the k=0 magnon step, 14% of the peak. Do NOT go back to it.
With S^z_tot conserved, the initial state and its starts are put on their
sectors (finding 15, 301 states to 13), but only when that removes at most
SECTOR_LEAK = 1e-10 of their norm; do NOT replace it by zeroing small
entries, which depends on the basis. A state of definite S^z_tot goes to
`_sector_spectrum` first since 2026-12-23, and `_start_block` keeps the same
step for the one block space, the reference of the tests
(`tests/test_audit_2026_11_21_kondo_krylov.py`). Do not make the stop
the default without a measurement at 12 spins or more with nkry 200 to 400.

**Leading-log resummation (2026-11-06)**, `kondospectrumtk/leadinglog.py`,
is a new method documented in `docs/new_methods/kondo_leading_log/README.md`
(derivation, references, measured checks): one-loop poor man's scaling with
frequency-dependent couplings (Rosch, Paaske, Kroha, Woelfle,
cond-mat/0408506 eq. 6; cond-mat/0301106) in the impurity eigenbasis, every
vertex four impurity matrices (mu=0 potential, 1..3 exchange). The sample
vertex G(0) and the on-shell tip vertex A_on (element (x,y) at e_x-e_y) flow
together, as in the papers, and A(eV) is a quadrature over them (the first
commit kept the running A(eV) on the right-hand side, a different closure at
O(g^2) without a log; do not go back to it); the smooth
kernel 1/(D+r_x) - 1/(D+omega0+|x|) integrates exactly to F0, so its first
order IS `conductance.py`'s third order (tested as g^2 and odd-part g^3
scaling), and `SIGN=+1` maps g to `Jrho_s`. G(0) is not Hermitian; do not
symmetrize it. Fixed Gamma0, no level renormalization; NaN plus a
warning when the sample coupling or the per-bias tip coupling
(`info["coupling"]`) reaches order one, a warning above 0.5.
`tests/test_kondo_leading_log.py`. Public as `get_kondo_spectrum(order="LL")`,
at any T. The TASK space does not close under the products of spin operators
the flow needs, so `mode="DMRG"` runs the flow on the lowest `nstates` DMRG
eigenstates (`kondospectrumtk/leadinglogmps.py`) and adds the third order of
the states left out, from TASK. Its certificate closes the dropped sum with
S x S = iS; do NOT run the flow on Krylov states
(`test_holes_2026_12_27_imp.py::test_leading_logs_on_dmrg`).

**The leading-log flow at T>0 (2026-11-12)** replaces the cutoff kernel by
its thermal average with the weight of `FBuilder`,
`thermalkernel.ThermalKernel`, passed to `_joint_flow` as `kernel` (tip)
and `onshell_kernel` (G and A_on); with neither the flow is the T=0 code
line for line, hole tables included. Its first order is the thermal third
order (odd part 8.011 when g is halved, against 1.95 for the shortcut
Gamma0 -> sqrt(Gamma0^2+(c kT)^2): do NOT replace the kernel by a broader
Gamma0). The amplitude is averaged and then squared, the on-shell flow is
thermal by default (`onshell="thermal"`; "T0" differs at second order), and
at T>0 a transition is open for the coupling check when p_i Theta is above
`open_cut` = 1e-2 of the largest p. The kernel rows of the exchange sum are
filled on one core, like `_hole_sum`, which makes the kernel 2.6 times the
T=0 one on 6 spins; what T really adds is occupied states, linear in their
number (`p_cut`), one state per multiplet at B=0 since 2026-12-23, and memory (`memory_model`, `mem_gb` chunks the biases).
It came from a script on top of dmrgpy in a 1T-TaSe2 project (`llT.py`) and
agrees with it to 1e-15. README section 8,
`tests/test_kondo_leading_log_thermal.py`. Since 2026-11-14
`memory_model(d, m, real)` counts real numbers when the flow takes the real
route (the same `_block_is_real` test), as the device model already did;
the complex count cut twice as many chunks as needed with `mem_gb` (on 8
spins at 2 K a budget of 12 GB peaked at 5.8 GB). `mem_gb` stays None by
default (the decider's pick, confirmed by the author), and a flow that the model puts above
`usable_memory()` (the tightest cgroup limit minus its usage, else
MemAvailable) warns and names `mem_gb`; do not turn the warning into an
automatic budget without a pick (`tests/test_kondo_speedups_ll.py`).

**The leading-log flow is one solve on the occupied columns (2026-11-11).**
`leadinglog._joint_flow` integrates G, A_on and the tip vertex at every
bias together, with no dense output, and `leading_log_dIdV` asks only for
the columns of the occupied states (`tip_vertex(cols=occ)`): d^2 per bias
and occupied state instead of d^3. A vertex is a 2d x 2d matrix
(`_block`), the `_C` contraction is its matrix product, and the hole
channel is the product with the electron index transposed (`_swap`), so
the flow of G and A_on is four 2d x 2d products per step. The tip
potential scattering does not flow (direct and exchange cancel), so the
flow runs at U=0 and U is added at the end. Below D_stop the quadrature
is the closed-form integral of the kernel. Numbers are those of the
two-pass code to 1e-11 (pinned as `_TWO_PASS` in the tests); 5 spins 1/2
went from 110 s to 1.6 s, and 9 spins with 241 biases take 392 s on d22
(658 s on one core, 1.7 GB). Do NOT go back to `onshell_flow` plus one
flow per bias: its dense output is 350 MB per step at 512 states;
`onshell_flow` stays as the reference the tests read. The card was
measured and loses in float64 (0.235 s against 0.121 s on six cores for
the four products), and complex64 is 3e-4 off. `_hole_sum` (numba, one
core) is what is left; numba threads gave 0.38 s to 0.04 s and were not
added, since they do not follow the BLAS thread settings. The author
chose to leave it on one core (2026-11-11); do not thread it unasked.

**The S^z blocks of the leading-log flow (2026-11-14)**, `sz_blocks=` on
`leading_log_dIdV` and `get_kondo_spectrum(order="LL")`, CPU and real
route only (item 15 of `docs/kondo_speedup_plan.md`, README section 7).
The default `None` takes them at T=0 from `SZ_BLOCKS_FROM` = 32 states
on and falls back to the dense flow without a warning (the author's
picks, 2026-11-14: below 32 states they are slower, and at T>0 they gain
0.93 to 1.11x while B=0 curves still move at the rtol); `True` asks at
any size and T and warns on a fallback; `False` is the old flow bit for bit, which a test
that compares against the dense flow must pass explicitly. Every vertex conserves s + M_a in block form and its electron
transpose M_a - s, so `_SzBlocks.bracket` and `_tip_bracket_blocks` run
on blocks; the dense functions (`_bracket`, `_tip_bracket`, the hole
sums) are untouched.
Labels come from the tip spin (`_sz_labels`, `SZ_TOL` = 1e-10). When a
degenerate level mixes S^z sectors (B=0, or a crossing in a field: 9
spins at J = 1 meV, 0.3 meV along z have four) the flow runs in the
eigenbasis of S^z_tot read from the chain (`_sz_rotation`,
`KondoSpectrum.eigenbasis_operator`), accepted only when U^T diag(e) U is
diagonal to `SZ_TOL` of the spread of e, and the tip vertex is rotated
back; a transverse field runs dense (with a warning under `True`). Do
NOT replace the
rotation by an energy tolerance on the levels, and do NOT detect from the
tip spin alone: that missed the plan's own 9-spin chain and timed the
fallback. The loops of `_hole_sum_blocks_table` run on slices with local
offsets, which numba vectorizes (the loops over c0..c1 were 1.6x
slower). Measured: 2.78x on 8 spins, 2.59x and 2.19x on 9 spins (field
along z, B=0), 3% at 1 K, where the thermal tip sum is not blocked; dI/dV
moves by below 4e-11 of the peak. `info["sz_blocks"]` says whether the
blocks ran (`tests/test_kondo_leading_log_sz_blocks.py`).

**The energy cut of the leading-log eigenbasis (2026-12-09)**, `e_cut=` on
`leading_log_dIdV` and `get_kondo_spectrum(order="LL")`, None by default
(README section 7, asked for in
`docs/new_methods/kondo_leading_log/request_truncated_eigenbasis.md`). The
flow runs on a `_CutSpectrum` of the states up to e_cut, set at the first
lines of `leading_log_dIdV`, so everything below sees the cut spectrum;
the occupied states, every final state open at a bias and whole levels
are always kept, and a lower e_cut is raised with a warning. The check:
the third order on the full spectrum minus that on the kept states is the
exact error at first order, the error at second order is
`_cut_error_second_order` (the rule of 2026-12-10 at the end of this
file), and `cut_error` is the larger of the two times
max(1, max_coupling/|Jrho_s|), warned above `CUT_TOL` = 1e-2. Do NOT drop
the growth factor: the first-order number alone was 5 to 6.6 times below
the error on the 924-state trimer at Jrho_s = -0.15 (coupling 0.15 to
0.86), and with it 1.05 to 1.63; on a 6-spin chain, where every dropped
state is one spin flip away, 0.74 to 1.8 where the error is above 1e-4,
and the first order alone up to 10 times low below that (with the second
order 0.95 to 1.27 at Jrho_s = -0.3 and a 3 meV cut). It is blind to a
dropped state two flips away (0 against 7.2% of the peak on an S=2
adatom), so those numbers do not hold in general. Do NOT use the
sum-rule weight (`cut_weight`) as the check, it is 3 to 20 times looser.
On the trimer 1 eV keeps 363 states and moves dI/dV by 1.9e-5 of the peak
(`tests/test_kondo_leading_log_cut.py`).

**The leading-log flow on a device (2026-11-12)**, `leadinglog_device.py`,
is the same flow with the state on a GPU, taken by `_joint_flow` when
`pyitensor.backend.set_backend("jax")` is on (`leadinglog._on_device`,
which reads the backend module only if it is already imported, since
importing the pyitensor package costs 0.8 s). It is a port, not a new
method: the right-hand side in jax.numpy with the layout of the state of
`_joint_flow` (real block form or complex (4,d,d)), and SciPy's DOP853 as
`_Dop853` with the state on the device (13 stages, at most 20 copies
against about 24 in SciPy; the scalars, the brentq of the stop and the
thermal tables stay on the host). So the numbers are the NumPy ones to
roundoff: below 1.1e-15 on JAX's CPU device and 8e-15 on the RTX A2000
against one core. The step sizes agree only to about 1e-7 of themselves,
since the DOP853 error estimate is a difference of nearly equal stages and
its last digits depend on the order of the sum; do not test the device
integrator for identical steps. Keep the two right-hand sides in step: a
change to the equations of `_joint_flow` or `_tip_bracket` goes into
`_DeviceFlow` too, and `tests/test_kondo_leading_log_device.py` compares
them on the real and complex routes, at T>0 with both on-shell kernels, at
a stop and with chunks. The tip part has two forms (`TIP_FORM`): "columns"
is `_tip_bracket` line for line (the electron index summed first, an
operand of 4 d^2 numbers per occupied column), and "block" applies the
kernel to the vertex and does one product per bias for all the occupied
columns, twice the arithmetic but the exchange kernel built once per bias
and nothing that grows with their number. "auto" takes "block" when the
column form needs `BLOCK_FROM` = 3 or more chunks
(`_DeviceFlow.column_chunks`) of at most `BLOCK_COLUMNS` = 8 columns each.
It is a rule on the size, not on the card, and both halves are needed.
Measured on 2026-11-13, the column form wins with one occupied column on
both the A2000 and an H200. It also wins with 122 or 30 columns per chunk
(d=256, 512), even in 18 chunks, by up to 1.45. With 7 per chunk (d=1024)
the block form wins by about 1.1, and with 1 per chunk by 2.8 to 6.4 on
the A2000 (d=2048) and 4.8 on the H200 (d=8192, 24 columns). Do not key
it on the card: an earlier rule put the block form out of reach after the
small A2000 runs, and a rule on chunks alone, committed for one hour,
took it at d=512 where it loses.
`tests/test_kondo_leading_log_device.py` pins the rule. With `mem_gb` the biases are chunked by
`leadinglog_device.memory_model` on the device. The exchange sum runs on
the card there, which does not touch the author's one-core rule for
`_hole_sum` on the host. JAX's allocator is capped at
`XLA_PYTHON_CLIENT_MEM_FRACTION` of the card, 0.75 by default, also with
`XLA_PYTHON_CLIENT_PREALLOCATE=false` (checked on the A2000 on
2026-11-13: 10 GB failed under the default, passed at 0.95), and 13 spins
need about 110 GB, so a 13-spin job sets the fraction.
`leading_log_dIdV` caps its budget at `leadinglog_device.allocator_budget()`,
0.95 of `memory_stats()["bytes_limit"]`: a flow above it is chunked also
with `mem_gb=None`, a larger `mem_gb` warns and is lowered, and the error
for fewer than 8 biases names the fraction. JAX's CPU device reports no
limit, so the tests patch the reader. The model it rests on held at 13
spins on the H200 (109.6 GB against a peak of 108.9 GB at T=0, 124.26
against 124.30 GB at 0.5 K with 24 occupied states).

**The tip coupling check reads open transitions, with a floor
(2026-11-11).** `info["coupling"]` is |Jrho_s| times the largest
flowed/bare ratio over the transitions that are open at the bias
(`Th > 0`, the ones in dI/dV), with the bare vertex bounded below by
`BARE_FLOOR` = 0.1 of the largest one. The author asked for it ("make it
work and give finite results", "with some regularization if needed")
after the old check, over every final state down to 1e-8, made 211 of
241 biases NaN at 9 spins and Jrho_s=-0.05. Both parts are needed and
both are pinned: a closed transition with a large bare vertex set the
check on the S=1 test model, and open transitions with a bare vertex
near zero still gave a NaN on 4 spins 1. Do NOT lower the floor to a cut
like 1e-3: a forbidden transition gets a vertex of order g ln times the
large matrix elements (4 to 10% of the largest bare vertex on the dimer
at Jrho_s=-0.05), which is under control and far above 1e-3. The values
of dI/dV do not change, only which biases are NaN or warned. The NaN
mask around D_stop still takes every energy difference of the spectrum,
so a stopped flow on a dense spectrum is all NaN; left as it is. Section
7 of the method's README has the measurements.

**A Kondo spin on a superconductor (2026-11-06)**, `ysr.py`, is the
composite-operator dI/dV with a BCS Wilson chain (uniform onsite pairing
on every site), plan in `docs/superconducting_substrate_dIdV_plan.md`,
notes in `docs/development.md` 4.8f and 4.8g. Three things are
load-bearing. The impurity is native spinful sites with a charge penalty
(2S of them for spin S, bound by a ferromagnetic Hund coupling, and
`fc.impurity` is a list), because only that class has Sz sectors, and
E_ysr = E_free - E_screened is a few sector solves (Sz=0 and Sz=1 for
S=1/2: even total parity, an odd bath with the bound quasiparticle, and
odd total parity; every 2Sz up to 2S+1 with Dz or B);
at Delta=0 an Sz-only solve keeps the N it started with, so
`subgap_energies` raises there. On the default mesh (`mesh="mean"`) pass
J*`lambda_factor(Lambda)` to stand for the continuum J; on `mesh="zp"`
(Zitko-Pruschke, arXiv:0810.4765) pass J bare, and `fc.dos_factor` is the
factor that applies, which `ysrtk/zaverage.py` reads for its continuum
normalization (it was A_Lambda too large on zp before it did). On the mean
mesh a coupling v on the chain acts as v/A_Lambda (checked on
the classical YSR energy to 5e-4 of Delta, and on the two-loop slope of
the measured T_K); the first version divided, and was 25 times off.
And use Lambda=4: at Lambda=2 on 38 sites maxm=128 was not converged at the
scale of Delta. Averaged over four twists z, Delta_c/T_K = 4.41 at the
paper's J=0.2 (rho J=0.1, NRG 3.7) with T_K from the local susceptibility,
and 3.94 at every rho J from 0.09 to 0.2 with Wilson's T_K
(`nrgthermo.kondo_temperature`, the slope of T chi_imp, which DMRG at T=0
cannot give since S^z_tot commutes with H). The paper reads T_K from the
crossing T chi_imp = 0.07 at Lambda=2 (that crossing is 1.03 T_K(W) at
Lambda=2 and 1.11 T_K(W) at Lambda=4), and read that way we find 3.83. So
the 4.4 against 3.7 is the definition of T_K, not the mesh. Always say which
T_K a ratio uses. The absolute Delta_c at Lambda=4 depends on the mesh (29%
above the paper on mean, 0.7% below on zp) while the ratio does not, so
compare ratios at Lambda=4, not absolute values. In `nrgthermo.py` the free
chain is grown site by site with relative precision and the (Q, 2Sz) and
(Q, -2Sz) spectra are symmetrized at B=0; without either, chains past about
n=46 at Lambda=4 gave a wrong, even negative, T_K. At Lambda=2 use
beta_bar=1.5 and keep >= 800.

**A spin chain on a metal with the bath on any spin (2026-11-13)**,
`ysr.spin_chain_on_metal(ns, n, site=)`, is `island_chain` with no island
and no pairing, and the Kondo term on the spin `site`. The Wilson chain
stays after all the spins for every `site`, so the Kondo term jumps the
spins site+1..ns-1 and a position is its label. The author asked for the
order that alternates the spins with the reversed Wilson chain (every term
of range 2) and picked the linear one after the measurement: on 15 spins
and 21 Wilson sites the alternating order was 2.7e-3 above the best energy
at maxm=64 against 5e-5, since every Wilson bond carries 1.2 to 1.6 of
entropy and the cut between the spins and the metal only 0.5 to 0.8. Do
NOT interleave the Wilson chain with the spins. The builder does not
mirror the chain to jump the shorter arm, which would break position =
label; this was decided while writing the builder, not picked by the
author, and a bath on spin 1 of 7 tied with the fold. Folding the spin chain around `site` ties with linear
in energy; their dI/dV above |eV| = 1 differed by 9e-2 of the peak in one
run at nkry=200, which is open. On an odd chain the ground state is a
singlet with the bath on an even spin and a triplet on an odd spin
(S_tot^2 = 0 and 2), and most of the order comparison was on triplets; the
screened case (spin 2 of 7) gave the same ranking. Delta != 0 is not
offered with an int `site`; the list form takes it per lead, see (8)
of the next paragraph. `docs/development.md`
4.8i, `tests/test_ysr_spin_chain_on_metal.py`.

**Several spins on the metal, and an Anderson level (2026-11-18)**,
`spin_chain_on_metal(ns, n, site=[...])` and `ysr.anderson_spin_chain`,
both built by `ysr._chain_on_metal`; the record is
`docs/new_methods/chains_on_metal/README.md`, the architecture
`docs/development.md` 4.8k. They came from the author's question whether
Jacob's OCA could go to tensor networks; the answer, checked by Fable,
was no (composite OCA is not size consistent in the number of contacted
sites), and these two are the MPS routes asked for instead. Rules:
(1) An int `site` keeps the old `spin_chain_on_metal` code path, term for
term; only a list goes through `_chain_on_metal`. Do not route the int
through the new builder. (2) Every spin of the list has its OWN Wilson
chain (independent baths). Two spins on ONE normal metal are
`shared=F` (2026-12-19, `_shared_metal_chain`, the even and odd channels;
order "sides" only, plain TASK, the NRG route and the surrogate route
refuse it; development.md 4.8k, `tests/test_ysr_shared_metal.py`).
(3) The default order for several chains is `"sides"`, Fable's pick of
2026-11-18 after the measurement (README section 2): lowest at JK = 0.3
with 2, 3 and 4 chains, exact at JK = 0, where `"comb"` stalls (0.177
and 0.36 above the exact energy with 3 and 4 chains, a stall a maxm
sweep does not show). Do NOT make comb the default on its JK = 1 lead;
an explicit comb with a contact of zero coupling warns. (4) TASK on
several Kondo baths: the tangent space holds the tip vertex only in the
linear order with the tip spin first (its chain right after a block of
spins and nothing else). Missing weight of X^dag|GS> on 2 spins at maxm
128 with n Wilson sites per chain: sides 1e-3, 0.62 and 0.95 at n = 9,
15 and 21, linear tip-first 0 up to 15; on short chains at saturation
the other tips are 3e-2 to 1e-1 of the peak off ED. So plain TASK there
RAISES unless linear tip-first (Fable's decision of 2026-11-18, the
author's named reviewer for the night), linear tip-first warns until
measured at n = 21, on 5+ spins and against the variational CVM, and
with `expand_bonds` any order runs and raises above `ysr.MISSING_RAISE`
= 0.1 of the sum rule (read from `return_poles` of the same call).
Anderson levels warn only. Do NOT turn the raise back into a warning:
sides is wrong at both ends (9.6e-2 at n = 3 with nothing missing, 95%
missing at n = 21). The expansion stays opt-in (0.018 left at n = 21,
and above the tangent-space cap at maxm 256 on 3 and 4 baths). The
default CG correction vector is not a reference on these vertices
(0.115 of the peak off ED on 8 sites at saturation); use
`cvm_solver="variational"` (6e-9). The linear order stalls at Js = 0
(1.4e-2 above sides in energy on the dimer: the second spin's singlet
has to be built across the first chain), with the spectrum under the
first spin unaffected; on 8 sites against exact Lanczos both TASK
routes converge with maxm (README section 5). On the 44-site dimer
(2 x 21 Wilson sites) linear tip-first holds m0, m1, m2 of the TASK
poles to all digits and sides with 8/3 misses 1.7% of each; the
zero-bias value and the weight below |eV| = 0.35 agree between routes
and maxm 64 to 256 to about 10%, while the lines near the band edge move
by a third with maxm in both. Do not quote multi-bath TASK line heights
there without a maxm sweep. (5) `_default_site` takes the chain of
the tip spin when there are several, which also fixed
`get_stm_spectrum(imp=)` without `site=` on a surrogate chain of several
spins (it took the first spin's bath). (6) On an Anderson level the
vertex is `d^dag + q f^dag_0` (`q=`), `U=` raises there and `q=` raises on
a Kondo spin. At U >> Gamma it is the Kondo spin with JK = 8 tD^2/U and
dI/dV = 64 (tD/U)^2 times the composite-vertex one, approached as 1/U
(measured on ED, not taken from memory). (7) The NRG route takes one
level in the linear order: `head_state` scans Nf = n0-1, n0, n0+1
(`Nf="auto"`), checks the charge of `fc.penalized` only and seeds the
charge on every backend when there is a level (the "python" sector start
left the frozen spin empty at Nf = n0 +- 1); `head="exact"` raises. The
Friedel sum rule pi Gamma rho_d(0) = 1 holds to 1e-3 with two meshes
(U = 0.5, Gamma = 0.05, Lambda = 4). `tests/test_ysr_chains_on_metal.py`.
(8) Since 2026-11-20 `D`, `Lambda` and `Delta` are per contact on the
list form, so `site=[0, ns-1]` is a chain between two leads that differ,
normal or superconducting (the author's pick of the scope: "Delta per
lead in spin_chain_on_metal"; `docs/development.md` 4.8k). Keep
`fc.Delta_sc`, `fc.qp_gap`, `fc.dos_factor` scalars or None, never
arrays: the consumers compare them with 0. With exchange coupling only
the phase of a pairing is a gauge, since exchange moves no charge in or
out of a lead (tested by its sign; a complex Delta raises), so do not add
a complex Delta to get a Josephson effect; that needs a charge path
through the chain. `subgap_energies` and `parity_ground_state` raise on these
chains with several leads and with `shared=`, and `surrogate.sector_energies` on all of them
(`ysr.on_metal_leads`). With one lead under one spin
(`ysr.one_superconductor`) they seed and check the charge on `fc.penalized`
since 2026-12-26, since the sites 0..2S-1 can be Wilson sites there. With a
nonzero Delta on several leads, `refuse_dmrg_on_paired_leads` raises unless the
call resolves to ED or is TASK in the sides order with
`expand_rounds="auto"`, in `get_stm_spectrum`, `zaverage.stm_poles` and
`surrogate.get_stm_spectrum` alike (stm_poles reaches TASK directly, and has
no curve to stop on, so it raises there). Do NOT lift the raise
without a TASK or CVM route that agrees with ED there. (9) The review of
2026-11-20: `zaverage.stm_poles` takes the several-bath TASK rules
through `ysr.bath_task_guard` and `check_missing_weight`, shared with
`get_stm_spectrum`, so keep any new rule there and not in one caller;
the comb warning fires for an uncoupled contact before the last spin,
with one contact too; and on ED `get_stm_spectrum` averages over a
degenerate lowest level (`ground_level=None`), since one member picked
by a random eigensolver start gave the two tips of a mirror-symmetric
junction curves 0.13 of the peak apart. Do NOT go back to the single
member.

**The NRG route to the STM spectrum (2026-11-13)**, `nrgspectral.py`
(the complete-basis NRG with the full density matrix, and the exact first
shell of up to about six spins) and `nrgmps.py` (the shells read off a
DMRG state, the hand-over to an NRG tail, TASK on the head above it),
public as `ysr.get_stm_spectrum(fc, es, submode="NRG", head=, nz=)`, is
milestones N0 to N4 and N7 of `docs/nrg_mps_kondo_plan.md`; the measured
record is `docs/new_methods/kondo_nrg_mps/README.md`. Rules it rests on:
at T > 0 the NRG keeps the weight inside |w| < T but not its shape (250
times too much weight below 1e-7 on the free chain at T = 3.5e-4), and
`broaden_poles` with omega0 = T then dips to 0.68 inside |w| < T for the
exact density of states too, so the T > 0 result is dI/dV with the Fermi
function of the tip (`thermal_didv`, omega0 = T/4); do NOT return the
broadened A(w) at T > 0 as the STM spectrum. At T = 0 the curve below the
last shell is the kernel's, so `curve` reads |w| below `FLOOR` = 30
omega_N there, with ONE floor for all twists (read at their own omega_N
the meshes sit at one phase of their comb: 1.93 instead of 1.00). The
T = 0 density matrix is the ground manifold within `DEG_TOL` = 1e-4
omega_N, since on an even chain the fixed point has a fourfold manifold
split by 1e-7 omega_N. The Boltzmann weights use ground energies relative
to the last shell, accumulated from the per-shell increments (absolute
ones moved A by 1e-2 at T = 1e-14); the B = 0 average of (Q, 2Sz) and
(Q, -2Sz) is decided from the recorded B, not from a spectral tolerance
(which erased B = 5e-11). Keep that average on for a DMRG hand-over: a
doublet head (odd Nf) has a left basis that is not flip symmetric, and
without the average the tail was 59% off the exact route with the metal
under the middle of 3 spins, 3.8% with it. Since 2026-11-14 the hand-over
of such a head joins the left basis of R|GS>, R = exp(-i pi S^y_tot) site
by site (`symmetric="auto"`, the decider's pick, confirmed by the author;
`_joined_basis`): 1.5% of
the peak with or without the average. The join must be closed under R
EXACTLY (the (Q, -2Sz) basis is the R image of (Q, 2Sz), and 2Sz = 0 is
cut by the eigenvalues of an R-invariant overlap): a version that only
cut nearly dependent directions was still 60% off without the average,
probably because a split of the partner levels acts on the free moment as
a field. Do
NOT drop the average either (the exact route is the same with or without
it, to 1e-4). Since 2026-12-13 `symmetric="auto"` and the cluster
`basis="joined"` close the basis under R for EVERY 2Sz at B = 0, a head
with 2Sz = 0 included: a truncated 2Sz = 0 head is not an eigenstate of R
(1 - |<GS|R|GS>| = 7.8e-6 on the test dimer at maxm 32), two starts of one
sector gave |GS> and R|GS> at one energy, and the plain basis of each
handed over the up or the down spectrum: two curves 4.3e-2 of the peak
apart, chosen by the v3 start seed (a session counter) or by start noise,
0.26 and 0.33 of the peak off the exact route against 0.156 joined on
v3 (0.163 to 0.164 on "python"). The number of flipped directions it
joins follows the truncation on "python", whose cut does not respect
degenerate multiplets (39 to 44 states at maxm 32, where v3 has 44; 54
against 46 on the trimer of the backend test), so the curve of "python"
moves with the start near the join. Do NOT pin the size of a joined
basis on "python", and do NOT bound the agreement of two backends below
their distance to the exact route. Do NOT give a 2Sz = 0 head the plain
basis back
(`tests/test_audit_2026_12_13_handover.py`, docs/audit_2026_12_13_hole_hunt.md). `Export.overlap` contracts in pairs (chi^3 d); do NOT fold
it back into one three-operand `np.einsum`, which NumPy runs as a loop
over all five indices (chi^4 d: 166 s of a 250 s call at 258 states, more
than an hour at 408). On 9 spins (a Kondo resonance) the joined bases of
700 to 870 states converge to 0.03% of the peak.
The tail chain stops before its scale falls
below 1e-30 D, relative to the band (`max_sites`, 99 sites at Lambda = 4
for every D). `wilson_chain` is a Lanczos on levels proportional to D, so
it breaks near 1e-35 D at the same site whatever D is (from site 114 at
Lambda = 4, where |eps|/t passes 1e-3). With an absolute floor the tail
was 116 sites at D = 1e5 and 120 at 1e8, into the broken end, and it moved
the curve by 7.3e-3 and 9.2e-2 of its peak. The hand-over check
(`_check_prefix`) is 1e-12 of the largest hopping of the head, for the
same reason, and it runs before the head is solved. Do NOT put D back into
`max_sites` or an absolute tolerance into the check
(`tests/test_audit_2026_11_21_nrg.py`). The hand-over needs a graded
basis, so `head_state` solves in the sector (Nf, 2Sz), with the v3
charge seed, scans 2Sz in a field and promotes to dense; "python" states
come in a complex gauge and
`real_gauge` weights by the bond matrix (unweighted, Schmidt values of
1e-6 failed it at 3.7e-4), with a tolerance of 1e-4 because a solved
state is real only to the accuracy of the solve (2.5e-7 at 20 sweeps).
That tolerance holds for a state at its full bond dimension only. Below
it the complex sector sweeps of "python" do not pin the phases of the
weak directions (residual 6.9e-4, 1.3e-4 and 3e-9 for three starts of a
6-site head at maxm 12 of 32, no better after 40 sweeps), so since
2026-12-11 `Export` goes through `real_export`: above 1e-4 the state is
accepted when the weight the real gauge removes (2.75e-7 there, the
imaginary part of the state) is within `truncation_weight`, the largest
discarded weight of the last sweep times the number of bonds (1.4e-3),
and refused otherwise, as is any state with no sweep record. The record
is `gs_certificate`, which the first read after `promote_to_dense`
clears (a set state has none), so `sector_state` and `head_state` keep
it with the energy of the solve (`keep_sweep_record`); do NOT drop that
call, without it every promoted head has a bound of zero. Do NOT
raise `REAL_TOL` instead, and do NOT scale it by a Schmidt value: the
largest residual sits on the last bond, whose Schmidt values are all
0.5 (`tests/test_nrgmps_real_export.py`).
The hand-over basis needs about 150 states (m = 4, maxm >= 160): 64
states were 3% low on 3 spins, and with keep 1600 on both sides head and
tail agree with the exact route to 8e-4 (keep 800 against 1600 gave the
1.5 to 1.9% of the first comparison: compare at equal keep). On 7 and 8
spins (2026-11-14, Triton) 150 is not enough: the bases of m = 4 (160 to
210 states) were 2 to 20% off, and m = 5 and 6 (290 to 420 states)
converge to 0.4% and agree with the exact route at 7 spins to 1.6%;
the exact route needs keep 3200 at 7 spins and does not converge at 8
even at 6400 (16% off 3200). The depth floor of N2 was the MPO, not the
state: v3's svdMPO dropped a squared singular value below an absolute
1e-13 at unit scale, so the Wilson hoppings below about 3e-7 of the unit
of H lost their channels and the block levels left NRG at that scale
for every maxm, cutoff and number of sweeps (shell 21 at Lambda = 4, 32
at 2.5, 17 at 6; "python" one bond earlier). Since 2026-11-14 the cutoff
of the build is one per bond (`mo_terms.h` `bond_cutoff_args`,
`mpobuilder._bond_cutoff_factor`, see `cpp-backend.md`), the 30-site
chain keeps every channel and its block levels follow NRG to 8e-4
omega_k down to four sites before its end; the heads of 12 to 14 sites
have the same MPO to the bit. What is left is H's own clean threshold,
1e-12 of its largest coefficient (no hopping past the Wilson site 37 at
Lambda = 4 on one spin). Do NOT look for a floor in maxm or the sweeps.
`nrgmps.lost_wilson_bonds` reads the missing bonds off the MPO and
`head_tail_poles` warns for a hand-over whose block holds one. On
"python" the sum of H and the charge penalty of a sector solve was cut
at 1e-14 of each bond's weight, which the penalty constant sets, and a
30-site head lost its hoppings from the Wilson site 13 on there
(`real_gauge` failed at 1.9e-3). Since 2026-12-06 the sum is the direct
sum with no SVD sweep (`Chain._penalized`), which is exact; any
compression of it lost H at large N (an 80-site Heisenberg chain solved
to +36.4 for -70.5). Do NOT compress it again. The 30-site head now stops at `graded_basis` (a block
charge off an integer by 3.3e-8, against 1e-8), the leak of dense
storage at the rounding of the penalty (open) (`tests/test_nrgmps.py`).
Keeping
only the lowest states of the bare spin chain as the impurity is
uncontrolled (42 times too narrow a resonance on 3 spins); `project=`
exists for that test only. The exact route needs keep 800 up to 4 spins
and 1600 at 5 and 6 (1.5% of the peak off keep 3200 at 6); measure keep
in units of the peak of A, since an even chain is a singlet whose A
vanishes at low w (relative point by point it gave 100% and 5e4%).
TASK on the head is one block Krylov space from the four starts (`head_task_poles`), only the column <alpha|O|GS>: separate
`stm_poles` recursions took over 30 minutes on a 15-site head at maxm 256.
Above both cuts TASK is converged at nkry = 90 (0.7% off the exact route
on 3 spins, 0.1% on one spin; 11% at nkry = 30). The old "3.8% at 90"
read its range from the w_join of one mesh and held the other mesh's
cut. What is left is the join: a step at w_join (`join="cut"`) is 4% off
around it on 3 spins at nkry 90 and 150, and the error does not fall with
nkry, since which TASK lines fall on each side moves. The default is
`join="fade"` (the author's pick, 2026-11-14), a cosine in log|w| from
w_join/Lambda to Lambda w_join (`join_share`): 1.2% there, no pole
outside the window moves (the curve by 0.3% at most through the
broadening at nkry 90), sum rule within 0.4%. Do NOT go back to the step to
"keep each route pure", and do NOT apply the fade with task=False, whose
tail is still cut at w_join. The window weights (`overlap`) are the
check without a reference: 2% apart at nkry 150, 8 to 29% at nkry 30.
`tests/test_nrgspectral.py`, `tests/test_nrgmps.py`.

**The cut of the cluster shell (2026-12-11).** `iterate(keep0=)` cuts
the start shell with its own number; the default `"keep"` is the old
rule, bit for bit, and `keep0=None` keeps the whole cluster.
`start_cut` (on every `impurity_poles` result and in `impurity_didv`'s
info) gives the share of the transitions out of the ground manifold
that end on dropped cluster states, weighted by ln(1 + D/dE), and warns
above `START_CUT_TOL` = 5e-3 naming keep0: below 1e-3 the cut moved no
synthetic curve by more than 0.015 of its peak. Do NOT read a curve that
still moves with keep as the cut of shell 0 without that share: on
synthetic clusters the keep of the later shells moved the curve more in
70 of 72 cases. Making `keep0=None` the default moves every result of a
cluster larger than keep; it is a pick for the author
(README section 4b of `docs/new_methods/impurity_cluster_nrg/`,
`tests/test_impurity_cluster_nrg.py`).

**The storage of the shells (2026-12-11).** `spectral_poles(store=)`
is "lean" by default: once shell n+1 is built, shell n keeps only the
kept columns of its eigenvectors, the kept-discarded and discarded-kept
blocks of each operator, and at T > 0 the discarded part of the backward
step (`_Lean`, one k x k matrix per old label, scaled at the end by
exp(logC - emin/T) of `_discarded_weights`); the last shell stays whole,
and R^n exists only on the kept states. The kept-kept block of an
operator is read once, by `_carry`, and carries no pole off the last
shell. The discarded-discarded pairs are zero at T = 0 and binned in the
forward pass at T > 0, which needs the mesh before the pass: w_min comes
from `_last_omega`, the omega rule of `iterate` replayed on t, so a
change to that rule goes into both, and `spectral_poles` raises when they
disagree. With raw poles or `stop_tol` at T > 0 those blocks wait for
the backward pass. "full" is the old route and the reference, and the
one taken for `shells=`; "disk" spills the lean arrays to one unnamed
file per shell (`tempfile.TemporaryFile`), which the system removes
also when the run is killed. Do NOT give them names: a named spill of an
OOM-killed run stayed in /tmp of a Triton node, a tmpfs, and held 6.6 GB
of the job's memory. `spill_dir` must be on a disk for the same reason. Same poles to roundoff (1.1e-15 of the weights and of a curve),
3.5 times less memory and a quarter less time at keep 3000 on a
4096-state cluster (README section 6a,
`test_lean_storage_gives_the_poles_of_the_full_one`). Do NOT slice a
stored block without a copy: a view keeps the whole parent alive, and
the start shell's blocks belong to the caller (`impurity_didv` passes
one StartShell to every twist).

**The carry at T = 0 (2026-12-17).** At T = 0 the lean and disk
storages read no discarded-discarded block of an operator off a shell
but the last, so `iterate` passes the kept states of the next shell to
`_carry` (`kept_next`), which then forms the rows of the kept states and
the discarded-kept block only, and leaves the rest zero
(`nrgspectral._without_discarded_pairs`, also used by `nrgsu2._carry`).
This is the restricted carry of `docs/new_methods/kpm_nrg_shells`. The
last shell is read whole: `nrgsu2.iterate` knows it before the carry
(both stop rules read the energies of the new shell, since 2026-12-18
stop_tol too), while `nrgspectral.iterate` decides the stop of the
fixed point after it and carries a shell that turns out to be the last
again in full. T > 0, "full", `shells=` and the device route keep the
old carry bit for bit. The poles move by rounding, below 4.4e-16 of the
largest weight on the models of the three test files, with 20 to 90% of
the weights the same to the bit. On the six-orbital hub cluster at T = 0
(`bench_hub6.py`, one core), the carry goes from 7.1 to 4.9 s and the run
from 36.4 to 34.3 s at keep 3000 (abelian), and from 43.9 to 28.9 s and
209.9 to 196.3 s at 6000, with the same peak memory; on multiplets from
2.0 to 1.45 s and 7.3 to 6.8 s at 3000, and 11.3 to 7.7 s and 35.1 to
31.0 s at 6000. The curves of old and new differ by 1.4e-15 of their
peak at most there. Do NOT pass `kept_next` for the last shell, and do
NOT read the discarded-discarded block of a trimmed shell at T = 0,
which is zero now (`test_t0_carry_gives_the_poles_of_the_full_carry` in
`tests/test_impurity_cluster_nrg.py` and `tests/test_nrgsu2.py`: its two
cases with deg_tol = 4, a chain that ends at its last site and one cut
by the stop rule, fail when that last shell gets the T = 0 carry; at the
default deg_tol the ground manifold sits in the kept states and cannot
show it).

**The route on multiplets in impurity_poles and impurity_didv
(2026-12-18).** `su2="auto"`, the default of `nrgspectral.impurity_poles`
and `impurity_didv`, runs `nrgsu2` when the shell carries the total S^+
(`StartShell.Sp`; `dense_cluster_blocks` returns its E as a
`ClusterEnergies` that carries it, and `fermion_impurity_shell` takes it
from there or as `Sp=`), passes `nrgsu2.multiplets` (with two baths,
f^dag of the last site of both) and no keyword asks for what `nrgsu2` does not serve (`_SU2_SERVED`: device,
store other than "lean", shells, flip=False). A shell without Sp, or one
that fails a check of `multiplets` (a field), takes the abelian route
with no warning, since it is the right route there. `multiplets` refuses
a shell that records a field (`info["B"]` other than exactly 0, None
included, which `fermion_impurity_shell` writes for flip=False and for a
detected flip gap) before its spectral checks: a field of 2e-9 on one
Anderson orbital passed the commutator check (SU2_TOL is relative to the
spread of the cluster) and the route on multiplets gave the zero-field
n_up = 0.5 for the exact 0 at B/omega_N = 1000 (hole hunt of
2026-12-18). Do NOT replace the record by a tolerance relative to
omega_N or T: DEG_TOL omega_N is below the rounding of the commutator of
a symmetric shell on a deep chain (2e-16 at Lambda 4, n 40), so it would
refuse every symmetric cluster there; a shell with the
symmetry and such a keyword warns once.
`impurity_didv` decides once and converts once for all twists. `su2=True`
raises where "auto" falls back, `su2=False` is the old code path. The
`spectrum` and `labels` of the result keep the abelian layout on the
route on multiplets (`nrgsu2.member_spectrum`: one state per member,
labels (Q, 2Sz) sorted, energies ascending in each), so a caller reads
both routes the same way; do NOT hand out the multiplet labels (Q, 2S)
under that name, a caller that looks for (Q, 2Sz) would read wrong
states without an error.
`stop_tol` is served: `nrgsu2.iterate` reads the stop rule off the
energies of the new shell, before its carry, with each multiplet counted
2S+1 times, and stops at the shell of the abelian route. The two routes
agree to rounding because the abelian cut keeps whole multiplets: on the
six-orbital hub cluster at keep 3000 and nz = 8 the dI/dV differs by
5.7e-14 of the peak at T = 0 and 3.7e-14 at T = 4e-4, while the keep
error there is 0.036 (against keep 12000, average of the twists); 54.5 s
against 273.8 s and 67.2 s against 313.0 s, 0.53 against 1.52 GB (README section 8 of
`docs/new_methods/su2_nrg/`). Do NOT compare the two routes pole by
pole, only by curves or resolvents. A test of the abelian internals (the
T = 0 carry, the sliced products, the device) passes `su2=False`, or it
compares the route on multiplets with itself (`tests/test_nrgsu2.py`,
`test_auto_route_gives_the_curves_of_the_abelian_route`,
`test_the_auto_route_falls_back_where_multiplets_cannot_serve`,
`test_stop_rule_of_the_fixed_point_equals_the_abelian_route`).

**Two baths on multiplets (2026-12-18).** Since the same night two baths
(`start.F2`) take the route on multiplets under "auto", on both steps,
and `sharedbath` takes "auto" too (it passed `su2=False` for two
channels). Each site is one step of the one-bath code, as on the
abelian route: the hopping of a site of chain c reads the reduced f^dag
of the last site of c, the new site gives that of c (`_site_f`, parity
of the old state), and that of the other chain is carried as O x 1 with
no sign (`_carry`, dQ = 1, kept multiplets only). No new coefficient,
and no site of two orbitals (repeated site multiplets): the uncut shell
after the A site makes the shell after the pair the exact one of both
sites added at once.
`multiplets` reduces and checks `start.F2` (`checks["f2"]`); a second
annihilator that is no spin-1/2 tensor operator raises `SU2Error`, and
"auto" falls back silently. `impurity_poles` builds the two chains (both
steps, `dos=`, `wilson=`) and hands them to `nrgsu2.spectral_poles`; do
NOT build them again in `nrgsu2`, which is how a `dos` chain would be
lost. `nrgsu2.spectral_poles` passes the cut of each shell to
`_last_omega`, or the mesh of the binned T > 0 poles misses a stop after
a pair. Agreement with the abelian route: curves 4e-15 to 2.2e-14 of the
peak on the dimer and trimer of the tests at T = 0 and T > 0, on both
steps; the shared-bath free dimer at keep 1600 (pair, T = 0, one twist)
21.9 s and 0.87 GB against 112.1 s and 2.57 GB, curves 4.9e-14 apart.
One bath is bit for bit the old code (README section 9 of
`docs/new_methods/su2_nrg/`, `tests/test_nrgsu2_two_bath.py`).

**Three baths (2026-12-18).** `v3=` and Gamma as a triple give a
third Wilson chain, on the interleaved step only (a step of 64 states
is refused), with the twists `channel_twists(z, 3)` and `merge_chains`
of any number of chains; both routes, multiplets and abelian, carry
the last annihilator of every other live chain as O x 1. `n` may be one
length per chain: a short chain is the PREFIX of the full chain at its
twist, so the shells before its end are those of the full run; do NOT
build it as `wilson_chain(n3)`, which is not the same chain to the bit.
`iterate` drops a chain after its last site. Gamma3 = 0 keeps the third
chain in the run (no special case), so it equals two baths only on the
same chains, through `wilson=`. One and two baths are bit for bit the
old code (650 arrays). Truncated, three baths converge far more slowly
in keep than two (README section 9e of
`docs/new_methods/impurity_cluster_nrg/`,
`tests/test_impurity_cluster_nrg_three_bath.py`).

**The SU(2) closure of the cluster hand-over (2026-12-11).** A head of
`nrgclustermps` is solved as one member of its multiplet (a triplet as
|1, 0>), and under truncation the tail splits the multiplet like an
anisotropy. So `su2="auto"`, the default (the author's pick), joins the
left bases of (S^+)^k|GS> and their flip images to the joined and
enriched basis, for the head and for every joined state of S >= 1. The
number of members comes from the S nearest to <S^2> = ||S^+|GS>||^2 +
M0(M0 + 1); do NOT read it off a norm: a truncated doublet has
<S^2> = 0.7566 (maxm 8 of 16) and must build none, with the basis of
`su2=False` bit for bit. `mixing` = |<S^2> - S(S+1)|/(2S + 2) warns above
`SU2_TOL` = 1e-3 only when members are built, and with no member only
when S itself is in doubt; do NOT warn on the mixing of a head with no
member. Do NOT add members to the plain basis, which is left open under
the flip by design. A result with a state of S >= 1 in its basis moved
(48 to 80 states and 80 to 112 on the test dimer, whose Nf = 6 state is
a triplet), see the ledger (`tests/test_nrgclustermps_su2.py`,
`tests/test_nrgclustermps.py`). At T > 0 `states="auto"` also joins
the lowest state of the head's charge at 2S + 2 (`spin_states`, S read
from the head by `_head_multiplet`; at 2Sz + 2 an S >= 1 head solved at
2Sz = Nf mod 2 got its own member, 2.9e-13 from it), since
the scan holds (Nf, Nf mod 2) only and a low excited multiplet of the
same charge (the triplet of two end spins) was missing: 0.10 to 0.15 of
the peak off on a dimer with J = 0.01, 0.03 to 0.04 with it. Do NOT drop
it to save the solve (`test_the_spin_state_of_the_head_charge_joins_the_
basis_at_finite_temperature`). A lowest sector at the edge of the first span
makes `charge_scan` go on to the next charge, up to `SCAN_EXTEND` = 3
(the head of a doped cluster was at the edge in 3 of 8 twists), and the
scan states that join at T > 0 are the charges next to the head, Nf - 1
and Nf + 1; do NOT go back to the other sectors of the first span, which
missed Nf - 1 for a head at its edge (`test_nrgclustermps_review.py::
test_the_charge_scan_goes_on_past_its_edge`). The default order of the head is
`graph_order` (the index order or its reverse, the bath orbital last),
measured over three starts: 20 times smaller truncation for a bath on
the end orbital, the same for an interior one. Do NOT fold the cluster around its bath orbital: on 20 orbitals the fold was
5e-2 higher in energy at maxm 128. One sector solve of such a head
varies by 5e-3 from start to start at maxm 128, so compare orders over
several starts, never one solve each.

**The Krylov stop of TASK and the scan check of the cluster head
(2026-12-12).** TASK on a cluster head (`tip_task_poles` from
`head_tail_poles`) stops on the curve it feeds: its poles weighted by
the share of the join, broadened at T and CHECK_B, changing by less than
`TASK_TOL` = 3e-3 of the peak at two checks in a row, with every pole of
the window that carries weight at a Ritz residual below `TASK_RESIDUAL`
times b|w|; nkry is the cap, and reaching it warns naming nkry. The bound
follows the error bars of the route (basis_change, 0.05), not rounding.
Do NOT read the Krylov convergence off `task_missing`: it does not depend
on nkry (below 1.2e-15 from nkry 10 to 90 while the curve moved by
3e-2), it is the part of a^dag|GS> outside the tangent space, and its
warning names maxm. Do NOT key the TASK cache without the tolerance, the
cap and the join (`test_nrgclustermps_task_stop.py`). In `charge_scan`,
when the gap between the two lowest sectors at maxm is below the largest
gain of a sector from its scan, both are solved once more at maxm
(`recheck`): a solve stopped in an excited state by less than its
truncation gain ends below its scan and is not seen as a miss, so the
order rested on one unchecked solve each. With scan_maxm at or above
maxm the gain is a spread of two starts at equal maxm, not a truncation
gain, and the check stays: more starts are what such an order needs. Do
NOT drop the recheck to save the two solves
(`test_the_scan_rechecks_an_order_its_gains_hide`). `sector=` of
`charge_scan`, `cluster_poles` and `cluster_didv` fixes the head sector
(`head_scan["fixed"]`), since on a large head two solves of one twist
can land in two sectors closer than their start-to-start noise. A fixed
sector skips the decision (the comparison, the scan past the edge, the
recheck), never the per-sector protections: the starts, the retries of
`again()` and the lowest solve kept. Do NOT drop the solves of its two
charge neighbours, which join the basis at T > 0 (`scan_states`). A
2Sz above Nf mod 2 also scans (Nf, 2Sz - 2), which only the warning
reads: a scanned sector below the head by more than twice the start
spread warns. A negative 2Sz is refused, since `spin_states` steps up
from the head (`test_nrgclustermps_sector.py`).

**The sector of a head chosen by hand (2026-12-18).** A head of
`sector_state` in a charge that is not the lowest of the head chain
went through `head_tail_poles` with `converged` True (hole hunt of
2026-12-18, finding 10). `_tip_task_run` keeps the lowest Ritz energy
R of P(H - E0)P (`lowest_ritz`), a Rayleigh quotient of a state of
charge Nf -+ 1, and warns below -E0_TOL of the head energy when the
head carries no `head_scan` (`scanned` in the saved inputs, so the
deferred route reads it too). R < 0 proves a state below the head
energy, not a wrong sector: on 40 truncated heads it was negative on
all 14 wrong ones and on 4 right ones whose truncation error was 13
and 38 times their gap, so the text names both causes and `converged`
stays. Do NOT key the warning on a head of `charge_scan`, whose own
warning judges a `sector=` head with the spread of its starts; a bare
floor there would fire on the large heads `sector=` exists for. Do NOT
take a tolerance from the discarded weight (dE over it was 1.8 to 8.5)
or from the warm half head (it missed 8 of the 14 wrong heads), and do
NOT read `tail_against_task` as a sector check (0.137 on the lowest
head of n = 12, 0.128 on the other). The test pins the warning on a
head chosen by hand and the silence on its lowest sector
(`test_nrgclustermps_sector.py::test_task_finds_a_lower_charge_below_a_head_chosen_by_hand`);
no test pins the silence on a head of `charge_scan`, and `lowest_ritz`
reaches only a direct caller of `tip_task_poles`, not the info dict of
`head_tail_poles` (open).

**Refusals and certificates of the cluster route (2026-12-13).** Every
argument of the tail (b, es, join, window, task, states, keep, nkry,
task_tol) and every keyword is checked before the head chain is built
(`_check_tail_args`, `_check_extra`, which reads the signatures of
head_tail_poles, tail_poles and nrgspectral.spectral_poles: a stand-in
for one of them in a test keeps the signature with functools.wraps).
A certificate that is inf or NaN fails (one warning, converged False):
the bound tests read `not x <= bound`; do NOT go back to `isfinite(x) and
x > bound`, which passed b=nan and a tip of zero peak silently.
`didv_from_twists` reads T from the results and refuses another T, a
repeated z and results of another model. A cluster that breaks the spin
flip R (a Zeeman field) is refused in `_check_cluster`: a symbolic proof
first, then the exact rms of H - R H R^dag at `FLIP_TOL` = 1e-6 of the
largest coefficient, since the v3 MPO builder rounds an exactly symmetric
difference to 4.9e-9; do NOT tighten it to REAL_TOL, and do NOT let
the constant of H into its scale (a constant of 100 let a field of 4e-5
through). `didv_from_twists` compares T and the model fields of its
twists to `TWIST_FIELD_TOL` = 1e-12 relative, never exactly
(`tests/test_audit_2026_12_13_cluster.py`). `_union_basis` takes the
blocks between two flip images from the others (`UNION_FLIP_SHORTCUT`)
and contracts two of them in full as a check at `UNION_FLIP_TOL` =
1e-7; do NOT tighten that check below the rounding of the v3 MPO
builder (`tests/test_audit_2026_12_13_union.py`). `nrgmps._joined_basis`
takes the same rules (`JOINED_FLIP_SHORTCUT`), with each operator's image
and symmetry checked on a random probe basis of bond dimension 3 at
`JOINED_FLIP_TOL` = 1e-7 before use, and builds each MPO once; do NOT
drop the probe check, since a wrong image would silently change the
tail (`tests/test_audit_2026_12_13_joined.py`).

The spin route of `nrgmps` (third hunt of audit_2026_12_13). The joined
basis is a larger variational basis, so `symmetric="auto"` takes it at
any field, with H out of the flip rules at B != 0 and the partner
average of the tail off there; do NOT go back to the plain basis at
B != 0 (61% off at B = 1e-9). A head of S >= 1 joins the other members
of its multiplet through `nrgclustermps._union_basis` (`su2="auto"`,
`_head_members`), and a doublet keeps `_joined_basis` exactly. The TASK
of the spin route carries the certificate of the cluster's Krylov stop
as an observer (the poles stay those of nkry blocks) and warns naming
nkry on the change of the curve only, since `TASK_RESIDUAL` fails on a
converged spin head (1.97 at nkry 90 and 180); do NOT add the residual
gate to that warning without re-tuning it on spin heads
(`tests/test_audit_2026_12_13_spinroute.py`). `fermion_impurity_shell`
switches its flip average off, with a warning, when the spectra of 2Sz
and -2Sz differ by more than `FLIP_SPECTRUM_TOL` = 1e-8 of their spread
(`tests/test_audit_2026_12_13_tail.py`), or when the flip does not map the
bath orbitals on each other (`_flip_defect` above `FLIP_BATH_TOL` = 1e-8,
since 2026-12-23): in a staggered field two orbitals exchange under the
flip, so the spectra are equal while the bath sits on one of them, and the
averaged resolvent was 0.96 to 0.99 off in relative terms, with symmetric
controls at 5.6e-14 (`tests/test_audit_2026_12_23_nrgflip.py`). The NRG tail
bins its poles
once per block pair for all tips, and `nrgspectral.curves` broadens
several tips with one kernel (`tests/test_audit_2026_12_13_tailcost.py`).
`_start_spread` is None when no two solves of a sector share a bond
dimension, and charge_scan warns naming starts when the head rests on one
solve at maxm; do NOT report such a spread as 0, since sector solves of
a 34-site head land in local minima up to 1e-2 apart
(`tests/test_audit_2026_12_13_scanspread.py`). `broaden_poles` fills
w = 0 at gap 0 with the mean of both sides, `tip_convolution` ends its
integral exactly at w = 0, and `subgap_energies` refuses several spins
(`tests/test_audit_2026_12_13_ysr.py`).

**TASK in reals on a "python" head (2026-12-13).** `nrgmps._task_state`
hands TASK the real gauge of the state of a real H when it drops at most
`TASK_REAL_DROP` = 1e-12 of the weight (or real_export's own REAL_TOL
branch), 2.68 times faster for a curve 3e-7 of the peak away. Do NOT use
the truncation weight that Export accepts there: the e0 guard of TASK
reads the energy at 1e-7 and the real part of a truncated head moves it by
about the dropped weight times the bandwidth. `_apply_many_fused` runs on
xp.matmul of operands laid out once per operator (no transpose copy in a
tensordot, 1.15 to 1.23 times faster, equal to rounding); do NOT put the
tensordot form back (`tests/test_audit_2026_12_13_task.py`).

**TASK in two stages (2026-12-12).** `cluster_poles(task="defer")` and
`head_tail_poles(task="defer")` stop before the TASK runs and return a
`PendingTask` of host arrays (the tails, the TASK inputs of the head and,
with info=True, of the half head, `nrgmps.task_inputs`), and
`finish_task` runs TASK on any pyitensor backend and returns the inline
result. The two routes share the code after the export: `_task_stage`
and `_tip_task_run` (the stop, the e0 guard, `_merge_krylov`) and phase
B of `head_tail_poles` (`_phase_b`: the join, the cheap certificates,
basis_change, handover_change and the info dict). Do NOT duplicate the
stop or the certificates in a driver script or a GPU job: call
`finish_task`. The saved inputs carry the key of `_tip_task_cache`
(u, nkry, tol, the join, T, b, head energy, maxm), checked against
the head energy and maxm phase A recorded for each head, and the pending
object carries the module constants the finish reads
(`_FINISH_CONSTANTS`, `TAIL_TASK_BAND` and `nrgmps.SINGLE_SHARE`
included since the hole hunt of 2026-12-18; a dotted name is read from
its module); the finish refuses a mismatch of either; do NOT
drop those checks. On NumPy the finish is the
inline route to the bit on one solved head, and on JAX the curves agree
within TASK_TOL/10 (the Krylov entries do not, so never compare poles).
The tail of a hand-over is not the same to the bit from call to call on
one head (about 1e-15; one np.random seed before each call makes it so on
"python", not on v3), so a test of the two routes reads each tail once
(`test_nrgclustermps_deferred_task.py`).

**The half head of basis_change starts from the full head
(2026-12-17).** The author's pick ("From the full head"). `sector_state`
keeps the solved state as it is in its sector, before the promotion
(`head_sector_wf`, dropped by `_source_copy`). `_half_state` puts it on
a new copy of the source in the same sector (`rebase_sector_mps`, one
method of the session in `chain_session.h` and in `pyitensor/chain.py`),
cuts it to maxm//2 by an SVD sweep (`position` on v3, `Grading.cut` on
"python", so it stays graded), and sweeps it `_half_sweeps(nsweeps)` =
min(nsweeps, max(8, nsweeps//3)) times at maxm//2 in its sector, through
`set_initial_wf_guess`. The full solve, the charge scan and its starts
do not change. The cold solve it replaces had a start noise 3 to 6 times
the truncation basis_change measures (`reproducible_head_design.md`).
On the 10-orbital Hubbard head at maxm 128 (z = 0, T = 4e-4, v3) six
calls on one full head gave basis_change 0.0822, 0.0759 and 0.0714
cold, and 0.0820 three times warm, equal to 4e-11, with the half stage
at 62 s against 151 to 160 s (README of
`docs/new_methods/impurity_cluster_nrg/`). Three
rules. (1) The half head goes through `_solve_sector`, the tail of
`sector_state`, so it keeps its own sweep record (`keep_sweep_record`;
without it `real_export` refuses the truncated half head), energy and
maxm, which are the key a deferred TASK is checked against; do NOT build
it outside that path. (2) A state of a sector cannot go to another
session as it is, since every `set_conserved_sector` makes new site
indices, also for the same sector; do NOT take the promoted state back
into a sector instead, its links have lost their charges on v3. (3) The
sweep count is fixed. In a warm solve of 30 sweeps of the 10-orbital
head the energy sits flat to 1e-14 from sweep 4 to 15, 2.2e-9 above its
final value, until the noise stops, so a stop on the energy would end on
that plateau; 8 sweeps give the energy of 30 to 3e-14. Open: the warm
half is reproducible, but it is not always the lowest state at maxm//2.
On v3 the trimer of the tests (maxm 24 to 12) has a state of the same
sector 1.04e-4 below the warm half, 7% of its distance to the full
state, which 2 of 10 cold solves find; it is a little closer to the
full state (1 - F = 1.520e-3 against 1.529e-3), and basis_change with it
is 0.0230 against 0.0235 warm. "python" finds the lower state warm. A
likely cause, not tested: the Schmidt values of the full state at the
cut are 2 to 3% apart on the middle bonds there.
On the 10-orbital head the warm half was below three cold ones in the
twist above, and in a separate solve of the same sector two of three
cold halves were 3.6e-8 and 1.6e-7 below it, 2.5% of its 6.5e-6 above
the full state (`tests/test_nrgclustermps_warm_half.py`).

On v3 a sector solve keeps the impurity charges of its start, since no term
of H moves charge on or off an impurity site: S > 1/2 (`ysr.py`,
`_seed_impurity_charge`) and several surrogate spins
(`surrogate._warm_sector_solve`) first solve with a weak hopping onto the
impurity, and both raise when a solved state is not singly occupied there.
Do not remove the warm stage. That hopping of `_seed_impurity_charge` is
`SEED_HOPPING` = 0.1 of the band scale of the chain (`fc.band_scale`), not
an absolute number
(`tests/test_audit_2026_12_23_clusternrg.py::test_the_seed_hopping_scales_with_the_band`).

**The block charges of a surrogate chain with t_b = 0 (2026-12-18).**
With no hopping between the baths each block [spin i, bath i] keeps its
fermion parity, and with J12 = 0 also its 2Sz_i. A DMRG solve keeps the
block charges of its first sweeps, and the hopping stage of
`_warm_sector_solve` binds each spin into a singlet with its bath, so it
put every block at 2Sz_i = 0. On the uncoupled dimer of
`test_ysr_parity.py` at J = 0.6 and 0.65 (L = 3, Delta = 0.1), on the
free-spin side, where the even ground state has halves 2Sz_i = +-1,
sector 2Sz = 0 came out 2.6e-2 and 5.3e-3 above ED in 18 and 19 of 20
draws on "python" and 10 of 10 each on v3, and `parity_ground_state`
returned the odd state for the even one, with no warning; with
J12 = 1e-3 the same (10 of 10 on "python").
At J = 0.671, on the screened side, it missed 3 of 400 solves by
3.4e-3. Since 2026-12-18 `surrogate._sector_solve` chooses the block
charges before the solve, for `sector_energies` and
`paritystate._solve_sector` alike, from the terms of H
(`_block_coupling`; for a hopping between the baths see the next
paragraph). With J12 = 0 it takes the split
of least sum of the 2Sz sector energies of each block alone (ED up to
`BLOCK_ED_DIM` states), pins it by Upen sum_i (2Sz_i - q_i)^2 in the
hopping stage and checks it after the solve (`SPLIT_TOL`, `SPLIT_TRIES`
fresh solves, then a RuntimeError). With J12 it solves every assignment
of block parities the sector allows, each pinned by the parity of the
blocks in the hopping stage, and keeps the lowest, up to
`PARITY_SCAN_MAX` = 4 spins (2^(N-1) solves), and warns above. Do NOT
pin a split when J12 couples the blocks: J12 mixes (1, -1) with
(-1, 1), and pinned to one of them v3 ended 6.5e-5 above ED after 20
sweeps, against 2e-6 to 5e-6 with the parity pinned in 2 of 3 draws,
warned as unconverged ("python" 1e-11). Measured on d22 on the same draws
(maxm 64, 20 sweeps, both sectors per draw, a miss above 1e-6 of the
energy scale): 0 of 100 solves on "python" at J = 0.6, 0.65 and 0.7, 0
of 400 at 0.671 (worst 4.9e-15), 0 of 40 with J12 = 1e-3 at 0.6 and at
0.671 (worst 1e-10), and on v3 0 of 30 at each of the four J and 0 of 16
with J12 (worst 4.9e-6). With J12 = 0 it costs what the single warm
solve did (1.7 s per sector on "python", 2.2 s against 2.3 s on v3); with
J12 it is 2^(N-1) warm solves (5.9 s against 2.8 s on "python"), and
the parity pin has 4^(L+1) terms per block (1026 at L = 4, 4096 at
L = 5), which the MPO build feels: one draw of the dimer with J12 =
1e-3 took 36.8 s against 15.1 s at L = 4 and 118.5 s against 26.8 s at
L = 5 ("python"; with J12 = 0, 7.4 against 6.4 s and 15.5 against
10.8 s). A one-site parity operator would make the pin one term per
block; it was not tried, since ED of native sites was not checked for
it. A cold
sector solve
(`set_conserved_sector`, `gs_energy`) of such a chain still stops in a
wrong split: on the dimer at J = 0.671 in 34 of 200 draws on "python"
(the same draws at 9acab9ef and 517c38d2) and 22 of 60 on v3, converged.
Since 2026-12-18 it warns (the author's pick, "Warn"). With J12 = 0 the
lowest energy of a 2Sz sector is known exactly: the least sum of the
block energies by ED plus the constant of H, which `_block_chain` leaves
out (8e-15 from ED of the whole dimer in 12 sectors, with and without a
field). `surrogate_kondo_chain` hands the chain
`surrogate.check_cold_split` as `fc.sector_check`, and
`groundstate.check_sector_solve` calls it after every DMRG solve in a
sector that is not a seed. It warns above `COLD_SPLIT_TOL` = 1e-6 of the
energy scale, gives <2Sz_i> and <(2Sz_i)^2> of the state (a mixture of
(1, -1) and (-1, 1) has the mean of (0, 0)), names `sector_energies` and
`parity_ground_state`, and warns again on a reuse of the state. What
makes the threshold safe is the gap: the right solves sat at most 7.7e-6
above ED and the misses at least 2.3e-4, against a threshold of 5.3e-5.
On the same 200 draws on "python" it warned on the 34 misses and on none
of the 166 right solves, and on 60 new draws on v3, whose start numpy
does not seed, on the 26 that missed and on none of the 34 others. It
costs an ED of each block, once per H (0.05 s
at L = 3, 1.5 s at L = 5), and blocks above `BLOCK_ED_DIM` are not
checked. `_warm_sector_solve` turns it off, since its callers check the
split. Do NOT key the warning on `qndmrg.extra_charge`, which flags
every Kondo and surrogate chain, right or wrong. With J12 or a hopping
there is no cheap reference, and the cold solve stays silent. A cure on
the solver side costs a second solve on every chain the guard of
`qndmrg` flags and is open, and so are the excited states of such a
chain on v3 (`nstates > 1`), which start from random states
(`tests/test_ysr_parity.py::test_dimer_on_the_free_spin_side`,
`test_a_cold_sector_solve_in_a_wrong_split_warns`).

**A weak hopping between the baths (2026-12-18).** A hopping t_b gives
the blocks an admixture of order (t_b/dE)^2, and while that stays below
the truncation of the solve the block parities are frozen as at t_b = 0.
The single warm solve then kept the screened parities of its first
stage: on the free-spin dimer at J = 0.6, t_b = 1e-7, sector 2Sz = 0
was 2.62e-2 above ED in 16 of 16 draws on "python" and 10 of 11 on v3,
the parity odd for even, with converged sweeps, the energy variance
t_b^2 and the right impurity charges; at cutoff 1e-8 the same up to
t_b = 1e-4 (hole hunt of 2026-12-18, lens post-frame). So
`_block_coupling` returns "hopping" for a term that moves an electron
between two blocks, and `_hopping_sector_solve` runs the single warm
solve, reads <P_i> of every block, and when one is definite to
`PARITY_GATE` = 1e-8 solves the other parity assignments of the sector
pinned in the first stage (as with J12), keeps the lowest of all, the
single solve included, and passes on only the warnings of the kept
start. Do NOT drop the single solve from the competition: pinned parities
alone were 3.2e-8 above ED at t_b = 1e-3 where the single solve is right,
and 6.7 times the cost on four spins at t_b = 0.05. Do NOT replace the
gate by a threshold on |t_b|: the edge moves with the cutoff and the
backend. The gate only adds cost: it fired at 3e-11 on a right state at
t_b = 1e-6, the trapped states sat at 3e-15 to 8e-12. Its vevs have
4^(L+1) terms per block like the pin (11.8 s against a 27.1 s solve at
L = 5); a one-site parity operator would make both cheap and is not
tried (`test_dimer_on_the_free_spin_side[weak-hopping-python]`).

The z-averaged continuum
(`ysrtk/zaverage.py`) broadens in xi = sqrt(w^2 - Delta^2), not in
w - Delta (2e4 times worse), and is resolved near the gap edge by `nkry`,
not by `maxm`. The surrogate bath has no Kondo logarithm: it is
quantitative only for Delta >= 0.1 D at L=4.

`ysrtk/bcsperturbative.py` (second order with Dynes densities) must give
back `conductance.second_order_dIdV` at Delta=0 to roundoff; its substrate
relaxation rate carries the BCS coherence factor (the F F term), without
which it was 2.9x too large just above 2 Delta, and a reused `kernel=` raises outside its
range. `ysrtk/ysrcurrent.py` (Ruby et al. rate model) normalizes the
composite-vertex weights by their total per tip spin, and `ysr.bcs_dos` at
gamma=0 is exact now (zero inside the gap), while the rate model keeps its
own `tip_dos`.

Near the singlet-doublet transition a plain DMRG solve stops at random at a
mixture of the two parities (elastic weight up to 1.2e-2 of the total on 8
sites, poles split and moved, u2 halved); `parity=True` in
`zaverage.stm_poles`, `zaverage_stm_spectrum` and
`surrogate.get_stm_spectrum`, or `paritystate.parity_ground_state(fc)`,
solves inside the parity sector and promotes the state to dense indices on
its own clone (Index identity is per session, so never move it to another
chain). `parity="auto"` solves plainly and takes the sector route only when
the elastic weight is above 1e-6 of the sum rule (`paritystate.MIXTURE_TOL`).
Since 2026-11-07 "auto" is the default, chosen by the user; it never
trips at Delta=0, where there is no parity sector. On "python" a
sector solve stops its local Davidson solves on the scale of H without the
charge penalty (`dmrg(penalty=)`, passed by `Chain.gs_energy` in sector
mode only); with the penalty in the scale it stalled at 2 matvecs per bond
and needed twice the sweeps. `dmrg_excited`, `dmrg_generalized` and
`cbe.dmrg_cbe` take `penalty=` the same way, and the default penalty
strength follows each new Hamiltonian. A promoted sector state of a degenerate pair
has a smaller one-site tangent space than a plain mixture, and TASK at J=0
keeps 1/3 of the ED weight at U=0 and 0.405 at U=0.3; on short chains
`pad_bonds="full"` (TASK, `pyitensor/task.py`) makes both exact. Padding is
opt-in (None default). An int pad is not a long-chain cure (it slowed the
Krylov and moved poles on 21 sites) and it inflates the pole variances, so
they stop being an error bar; `task.MAX_PADDED_DIMENSION` = 4e6 caps the
padded space. `expand_bonds=k` (with `expand_rounds=2` at
J=0) adds at most k directions per bond from the part of B|GS> and H P B|GS>
the tangent space drops: exact on the short-chain cases at a fraction of the
"full" space, and the pole variances stay an error bar. It is not a
long-chain cure either: on 21 sites it made nkry=100 worse and nkry=300
1.5x slower, because there the missing piece is Krylov convergence, not the
space. Opt-in, None default.

`ysrtk/subgapscan.py` (warm-started scans over Delta, Dz and the Delta_c
bisection) needs `set_initial_wf_guess` on every backend, since "python"
drops its state when the terms change. The warm-sweep default
`warm_sweeps` = min(nsweeps, max(8, nsweeps//3)) has its floor 8 from
"python" (6 sweeps missed ED by 7e-9 on 4 sites); v3 does mix the chain's
noise into a warm start that is already at maxm. `nsweeps_warm="auto"`
(blocks of 2 sweeps until the energy moves by less than `warm_tol` |Delta|)
is opt-in and was not measured on the 26-site chain, so it is not the
default. A warm start does not see
a large jump in Delta, so only `cold_every` catches it.

**ESR-STM spectra (2026-11-20)**, `get_esr_spectrum` in `esrstm.py` and
`esrtk/`, is the plan of `docs/esr_stm_plan.md` with the author's picks of
that day (Korringa rates of eq. 42 of arXiv:2606.27830 with thermal
populations, V = D = m.S_tip by default, its own guide page, and `f_ref`
required: do NOT give it a default, a reference that follows the window
moved a line by 2 to 8% on zooming); the
architecture is `docs/development.md` 4.8l. Rules it rests on. (1) It is
NOT the spin spectral function: each line carries the form factor
D_nn - D_mm and the population difference p_m - p_n, and the S-T0 line
of a dimer has a form factor of exactly zero at zero tip field; the
supplement of Yang et al. (PRL 119, 227206, eq. S13, open on the APS site,
not on arXiv) uses the thermal absorption spectrum instead, and the weak
lines of their dimer differ by a factor sin^2(xi/2) between the two
(`docs/esr_stm_plan_yang_weights.py`). (2) Do NOT route the DMRG side
through KPM or the correction vector, nor through TASK from the ground
state alone: excited states are populated at 1 K and 10 to 30 GHz, and
the tangent space of the ground state does not hold the transitions out
of them (the same reason TASK refuses a thermal population of its Ritz
states). The default DMRG route is the lowest `nstates` eigenstates, and
it raises when they do not reach `emax`. `submode="KRYLOV"` (2026-11-21)
runs TASK from EVERY populated state, takes every state below the window
from DMRG (the relaxation partners: without the one empty state at
10 GHz of a 14-spin chain the widths were 5% off and the curve 8%), keeps
the window lines of each populated state relative to its own strongest
line (relative to the strongest of all, the final states of a weakly
populated state were lost: 1.9e-5 against 2.3e-6), and diagonalizes H in
one common basis; do NOT replace that basis by one two-level line per
transition (46 to 61% off). Its energy errors count only for lines read
in the window (`lineshape.READ_MARGIN`, give or take the error): above
the margin the basis does not span every eigenstate and its eigenstates
are mixtures (0.1 to 2 GHz of error on 12 spins, not noise: the same at
cutoff 1e-14 and at any overlap cut). A drive on two MPS sites takes
the checked and enlarged tangent space (`_drive_space`), since the plain one
holds only a projection of V|m>
(`test_holes_2026_12_26_imp.py::test_esr_krylov_with_a_drive_on_two_sites`).
Its basis also holds the converged Ritz states
between the window bottom and emax as partners: do NOT drop them for
speed, without them a chain with no tip field in H (V never reaches its
singlets and quintets) was 4.3e-5 off instead of 1.1e-6. Only the copies
go: a partner with more than `COPY_WEIGHT` = 0.9 of its weight in the
span of the vectors already kept within ritz_tol of its energy
(`_drop_copies`, the author's pick of 2026-11-21). Do NOT go back to
keeping every copy (52 of 60 on 14 spins, many poorly converged, which
moved V and D of the ground state by 3e-6 and the curve from 1.6e-7 to
1.1e-6), do NOT drop by energy alone, which merges two levels closer than
ritz_tol, and do NOT test the largest single overlap instead of the span:
two such levels returned rotated, (A+B)/sqrt2 and (A-B)/sqrt2 next to a
line at A, both have overlap 0.71 and B was lost; at a COPY_WEIGHT of
1/2 rounding dropped both members of that pair, so keep it above 1/2
(`tests/test_esr_stm.py`,
`test_partner_copies_are_dropped`,
`test_dmrg_krylov_partners_without_copies_match_ed`). On ED the
Krylov basis also holds every eigenstate below the window and a closing
block Krylov space from S^a_k|n> and V|n> (2026-11-21 hunt, findings 1
to 3). Do NOT drop it: with the tip moment along the field it is the only
source of the partners in the other Sz sectors (2 of the 4 states of the
dimer and a line -5.0 times the eigenstate one without it). Both Krylov
routes end with the closure guard (`GUARD_TOL` = 1e-6 of the relaxation
rate out of a final state). On DMRG the guard runs when H conserves a
charge that S^+_k changes or the total spin along any axis
(`_conserves_a_spin_axis`). Do NOT widen it to every chain: with nothing
conserved the tangent spaces reach the partners, and those above the band
are dropped by design (`tests/test_audit_2026_11_21_esr_krylov.py`,
`tests/test_audit_2026_12_25_esr.py`).
(3) The relaxation is block diagonal over what S connects (the charge
sectors of a fermion chain), each block at its thermal weight; a drive
across two blocks raises. (4) Only an exact degeneracy coupled by V, D or K
raises; a near degeneracy is not refused, since the coherence between the
two levels is kept, and `method="floquet"` (ED, up to 64 states) is
the reference for close lines (1e-3 of the peak on a dimer with two lines
sharing a level, 6e-5 on one saturated spin). Since the 2026-12-27 hunt
(finding 21) the relaxation has one jump operator per site and spin
component (`rates.Relaxation`), and lines closer than their width are solved
together (`coupled.py`). Do NOT split the jumps between pairs of
eigenstates again, on either route: a flip of a spectator spin then counts
as a loss of the coherence of the tip spin (0.596 of the Bloch value next to
four free spins). Do NOT add a frequency window to the jumps, and do NOT
group them by frequency, which costs 1e-3 to 2e-2 of the peak, and do NOT drop the factor c, the diagonal of the jumps (the dephasing) or the coherent term, which
keep the line of two equal spins at J -> 0 and the Gibbs state
(`tests/test_audit_2026_12_27_esr.py`, derivation in
`docs/esr_stm_plan.md`, "Lines closer than their width").
(5) The kept states end
`lineshape.WINDOW_MARGIN` = 30 free-spin widths above the window, plus ONE
kT ln(1/p_cut) (2026-11-21, picked for the author): p_cut is then the
accuracy of the DC part (1.8e-8 at 1e-8 on 10 spins; the default is
1e-6 since the author's pick of 2026-11-21, about 1e-5 of the DC peak with
half the states), with
6.6 times fewer states than the second kT ln(1/p_cut) of the first
version; do NOT put the second term back for a window dependence, that
1% was the homodyne tail of (7), and the DC part moves by 1.7e-5 on a
zoom with one term. 1000 widths made the DMRG route ask for 160 GHz of
states at T2 = 2 ns. Since the 2026-11-21 hunt (findings 3 and 4) the
band on mode="ED" is counted in the power-broadened width of the
strongest line (`lineshape.band_margin`, an estimate from ||V||, rabi, T1
and T2). It is counted from the highest state the temperature or the
drive can populate (`Lines.carry_top`), and the spectrum is rebuilt until
that state stops rising (`esrstm._ed_band`). Do NOT go back to a
thermal-only band: a spin 1 at 50 mK lost its second rung, 4.3e-2 at the
default drive. The DMRG eigenstate route follows the drive as far as its
solved states reach (`_mps_band`), and ED Krylov up to 2000 states. DMRG
Krylov and a larger ED space keep the free-spin band. All of them warn when
they keep less than `BAND_WARN` of the power-broadened one. On DMRG the
degeneracy tolerance adds sigma_n + sigma_m. (6) At zero tip field the
S-T0 line keeps a small DC part from
the relaxation of S and T0 to T- and T+ (1.2e-3 of the homodyne part at
rabi = 1e-4 and V_RF/V_DC = 0.2, growing as rabi T1 over V_RF/V_DC); it is
the model, not a bug. (7) The homodyne part goes through
`lineshape.homodyne_taper`: each coherence is cut smoothly between 15 and
30 widths from its resonance, on the rates and on the Floquet route
(element by element, which also removes the counter-rotating elements),
the width being `Lines.hom_unit`, the power-broadened width of the line
and at least a free spin's (in free-spin widths a saturated line was cut
inside itself). Without it the 1/detuning tail of the kept lines made the
homodyne part move by 1e-2 to 4e-2 of the DC line with the window or
with emax; do NOT remove it to "restore" the background, which needs
every state up to the exchange scale and the counter-rotating terms.
(8) T1 and T2 are those of the tip spin: the Korringa scale is divided by
`site_weights[site]` when it is positive, so only ratios matter, and at
weight 0 T1 refers to a site of weight 1. The author's pick of
2026-11-21, finding 5 of that hunt
(`tests/test_audit_2026_11_21_esr_window.py`).
(9) Since 2026-12-01 the DMRG Krylov route reads its eigenstates from
their coefficients on the common basis (`_sum_spectrum` over an
`mpssum.MPSBasis`, `docs/development.md` 4.12) and contracts none of
them, except when the closure guard runs, which needs them as MPS. The
energy error sigma is that of the uncontracted state, from the pairs of
(H - E0)|b_a> applied exactly (`_exact_apply`); do NOT form them with the
density-matrix apply, which floors at 1e-8 of the result. The read is
used on v3 and `"python"` at every size (the author's pick of
2026-12-02), so that the two take one route and raise in the same cases.
Do NOT make it depend on the backend or on a cost estimate without a
pick: it is 4 times faster on `"python"` at 14 spins and 24% slower on v3
at 20 spins with `maxm=32`, where sigma needs 141 000 overlaps at bond
160, and G2 from two MPO layers was measured not to help (1.2 times
slower per pair, sigma 3 to 12 times less accurate).
`tests/test_esr_stm.py`.

**The ED route on symmetry blocks (2026-12-14).** `KondoSpectrum` takes
its levels from `eigenblocks.of_ed` when H splits into connected
components (Sz, Nf, a parity), forms Sx, Sy, Sz block pair by block pair,
and keeps `level_block`; `conductance._has_blocks` gates the restricted
sums (`_kondo_level_blocks`, `_hub_terms`: per group of hubs only the
levels the spin operators reach, read off their exact zeros), and every
other spectrum (TASK, Krylov, `_CutSpectrum`) keeps the old path bit for
bit. Orders 2 and 3 agree with the dense route to 1e-15 on the test
models and 5.2e-14 on 10 spins, 47.5 s to 16.7 s there, and 12 spins run
(530 s, 2.1 GB). The leading-log flow is not a sum over levels: at B=0
the block eigenvectors are pure Sz states, so it moves at its rtol (3.3e-11
of the peak on 5 spins) and finds its Sz blocks without `_sz_rotation`.
The tests that pin the rotation set `eigenblocks.use_blocks=False`, since
the mixed basis they need comes only from the dense eigh
(`tests/test_kondo_ed_blocks.py`).

**The slopes of adaptive broadening (2026-12-19)**, phase 1 of
`docs/adaptive_broadening_plan.md` (sections "Phase 0, measured" and
"Phase 1, measured"). `wilsonchain.wilson_chain_dz` takes z = 0 as
z = 1 (backward, from 1 - h and 1 - 2h at nint - 1), since the chain
jumps at 0+ and is continuous at 1-, and a z within its step of 1
backward from z - h and z - 2h (`channel_twists` reaches it); do NOT
give it a forward branch for small z, which failed its own h against
h/2 check by 1e3, the chain moving on the scale of z there.
`iterate(dz=)` carries dH/dx as BD + diag(deps N - c h0) + c H with
c = dt/t (`_shell_slopes`), so only BD U is a product of the size of
the block (+10 to 13% of the forward pass, against 24 to 30% for the
dense D U). The slopes are relative to the ground state of each shell
and averaged over (Q, 2Sz) and (Q, -2Sz) at B = 0; do NOT drop that
average: without it the partner slopes of a free moment run away below
omega_m = 1e-11 (19 to 6e4 below 1e-16, 1e-2 with it). r is the
sensitivity of the exact level and the carried slope <a|dH/dx|a> its
estimate; do NOT take the motion of a truncated pole as the reference.
Against the exact slopes of a resonant level both are off at small
keep, the pole motion more (1.5 to 12 times), and the carried slopes
are within 0.3% from keep 400 at z = 1/2 and z = 0, at z = 1/16 only
from keep 1000. d/e = -1 at a fixed point holds on a free chain
(2e-7) but not for an impurity without particle-hole symmetry, whose
fixed-point spectrum depends on z (5e-3 on a siam, 2e-2 on a free
moment, carried and by differences alike), so it is no rounding
floor; `SLOPE_FLOOR` stays 0. The hand-over routes build dz and the
seed of their shell from `wilson_dz` since phase 4, so `_refuse_slopes`
(`tail_poles`, `head_tail_poles`, `_check_extra`) refuses dz and seed
given by hand only (`tests/test_nrg_adaptive_slopes.py`).

**Adaptive broadening, phase 2 (2026-12-20).** `impurity_didv`,
`stm_spectrum` and `ysr.get_stm_spectrum(submode="NRG", head="exact")`
take `adaptive=True`: every pole gets the width
b_k = max(b clip(r), min(b, max(b_min, omega0/|w|))) (`adaptive_widths`),
binned in (frequency, r) cells (`_Collector(cells=True)`, `_Cells`). A
cell sits at the |W|-weighted mean of ln|w| and of ln r of its poles; do
NOT put it at the centre of its frequency bin, which was 7.7e-2 of the
peak off the curve of the raw poles on the resonant level, against
5e-3 for the mean. Do NOT take the signed mean: the weights of the full
density matrix are not all positive (0.2% of |W| on a resonant level,
2 to 3% on a siam, and almost every cell holds both signs), and the
signed mean runs away where they cancel. Without dz, or without
adaptive, every collector is the fixed one and the binned route is that
of before bit for bit (checked with `np.array_equal` at T = 0, T > 0,
raw, gap, multiplets, `curves`, `stm_spectrum` and the exact route of
`ysr`). The width of a pole enters its crossover h too, and with one
width per pole the kernel sums each pole within `KERNEL_CUT` of its
widths only (`_sparse_half_line_density`); `curves` takes the union of
the pairs (omega, sens), since one energy with two r has two widths.
Under adaptive `info["comb"]` is the comb of the halves at 2b; the comb
at b of the fixed kernel fires on every pinned line, which adaptive
broadening keeps narrow on purpose. The route on multiplets carries the
slopes since phase 3 (next paragraph). `thermal_didv` convolves
every pole with the tip below the cut max(THERMAL_FAR, NARROW_FLOOR/b) T
(`_thermal_cut`: 60 T at b >= 0.6, 240 T at b = 0.15), and above it the
poles with b_k < b that are narrower than max(THERMAL_FAR b, NARROW_FLOOR) T
(`_narrow_poles`, NARROW_FLOOR = 36) at every bias near them (with r = 1
everywhere there are none); do NOT skip
the convolution there with `sens`: a pinned pole has the width
b_min |w|, about T at 60 T, and the adaptive peak of a resonant level at
167 T came out 1.196 of the exact one, 0.995 convolved
(`tests/test_nrg_adaptive_broadening.py`). Since phase 5 the other
poles above the cut are read as they are:
convolving every pole on the grid of the far biases cost 30 times the
fixed curve (202 s against 6.9 s, resonant level at T = Gamma/2, keep
500, a grid out to 0.9 D). A pole read without the tip is high at its
own peak by about (pi^2/3)(T/width)^2, 2.5e-3 at the floor of 36 T. Do
NOT go back to THERMAL_FAR b T alone, 9 T at b = 0.15: a pole just
above it was 4% high at its peak, and the second read against a
brute-force convolution found 8.7e-3 of the peak on the twist average of
a resonant level at 500 T, 2.6e-2 on one twist, and a step of 4e-3 to
6e-3 at 60 T on a Zeeman-split Kondo peak. With the floor: 3.1e-5 to
2.6e-4 on the average, 1.9e-3 on one twist, no step at 60 T, at 1.6 to
2.2 times the cost of the cut at 9 T and still 2.2 to 5.8 times faster
than convolving every pole
(`test_a_narrowed_pole_a_few_t_wide_is_convolved_with_the_tip`).

**Adaptive broadening, phase 3 (2026-12-20).** The route on multiplets
carries dH/dx by multiplet (`nrgsu2._shell_slopes`): it is a spin scalar
with dQ = 0, so its block is the kept block of the old shell on the
diagonal components plus the site terms, BD + diag(deps N - c h0) + c H,
with no new coefficient and no flip average; the seed of a spin cluster
is the abelian one read on the highest-weight member
(`nrgsu2._start_slopes`). `su2="auto"` takes it with adaptive, with one,
two and three baths; the poles and r agree with the abelian route to
9e-15 to 1.1e-13 (resolvents of W and W r), so compare the two by
resolvents or curves only, never pole by pole. It refuses adaptive with
a gapped bath (gap, bound) and with a pairing (delta, Route B), whose
pairing term the c H form does not hold. The disk store spills the slopes
and the cells of each shell to its file (`_Spilled` takes int64 for the
keys), and on every store the cells of a shell are summed at the end of
its trim (`_Lean.trim`), the same sums in the same order; do NOT leave
the pending groups of every shell to the Lehmann sum, which held 77 MB at
keep 1000 against 11 MB. The device route does not carry the slopes:
adaptive runs on the host with a warning, since no PyTorch is installed
where the route could be run (`tests/test_nrg_adaptive_routes.py`).

**Adaptive broadening on the TASK side, phase 4 (2026-12-20)**, the
plan's sections "The TASK side" and "Phase 4, measured". The slope of a
Ritz pole is <alpha|dH/dx|alpha> - <GS|dH/dx|GS> (`task.ritz_slopes`),
dH/dx the MPO of the derivatives of ONE `wilson_chain_dz` of the whole
chain at its twist, sliced for TASK, the block of the hand-over and the
tail (`nrgmps.chain_dz`, `chain_derivative`); do NOT take the derivative
of the head chain alone, whose default nint is not that of the tail (the
prefix rule of the tail above). A Ritz vector is not an eigenstate of
H and the tangent space moves with x through the ground state, so the
slope is off by about the residual of the FULL H: the Krylov residual,
and the part of H|y> outside the tangent space, which truncation leaves
at zero Krylov residual (r of the Zeeman pole of a Kondo spin on 5
Wilson sites: 0.274 exact at maxm 32, 0.455 at 16; do NOT call the
slope bounded by the Krylov residual). The width of a TASK pole is
gated: it takes its r only when its Ritz residual is below `GATE_WIDTHS`
= 5 of its adaptive widths, and keeps b otherwise
(`zaverage.task_sensitivity`, the author's pick of 2026-12-19, the bound
decided on the review of 2026-12-20). The gate is no smoothing of a step
by its residual, which the paragraph on unconverged TASK poles forbids: a
pole above the bound keeps the fixed width, never a wider one. Do NOT go
back to one width: the residual is the energy spread of a Ritz vector,
which scales with the band and not with the pole, and at one width the
Zeeman step of TASK alone stayed at the fixed curve up to nkry 300 (0.21
of the peak off the continuum in its window, 0.043 at five widths from
nkry 100 on). Read a rule in the window of the pinned lines, never as
the maximum over all energies, which sits in the tail of a head. The
Krylov stop of an adaptive call reads the change of the ADAPTIVE curve,
with the slopes of each check from the first check where the fixed curve
passes on; do NOT go back to the fixed curve at b, which moved by 1.3e-4
where the adaptive curve moved by 2e-3 to 1.8e-2. The stop reads the
curve of the result: its omega0 is the one the result is broadened
with (T/4 at T > 0; at T = 0 the last shell of the tail with a join,
the last hopping without), never one read from the poles
(`_TaskStop(omega0=)`, required with adaptive); do NOT read omega0 of
the stop from the poles. The smallest TASK pole with a share was 0.15
on the test dimer where the result reads 2.8e-3 to 4.7e-3, so the stop
saw widths of 0.30 at |w| = 0.5 where the result has 0.015 to 0.1, and
the 0.11 off at the band edge that phase 4 first reported was read with
that omega0 in play. No TASK pole at or above `zaverage.EDGE_HOPPINGS`
= 1 times the largest hopping of the Wilson chain of the head is
narrowed (`task_sensitivity(edge=)`, `task_edge` on the result): the
lines there are unresolved groups whose signed slopes cancel (r = 0.036
for a pole whose two members have 0.125 and 0.150, drawn 2 to 3 times
too tall), and their residual (1.5 to 3.6 widths) overlaps that of the
right Zeeman poles (2.3 to 3.5), so no bound of the gate separates them.
With the edge the test dimer stops at 35 to 50 blocks over four twists,
1.2e-5 to 8.1e-5 off 120 blocks at every energy; 0.7 to 1.0 hmax give
the same windows (at 0.7 one dimer at Lambda = 3 ended 4.4e-3 off,
above TASK_TOL), 1.4 hmax already fails. Open for the author:
`TASK_RESIDUAL` fails in 3 of 10 such dimer runs whose curve is within
4e-5, so they report converged False and warn naming nkry; it stays as
it is (the coordinator's decision of 2026-12-20). The gate reads b, so
the results carry the raw r and the residual (0 for a tail pole) and the
gate is applied where they are broadened. The seed of a hand-over shell is the block
matrix of dH/dx (`handover_shell(dH=)`, `StartShell.D`), with the flip
rule +1 at any field; with a complete basis the tail is the exact route
to 1.6e-12. The key of a TASK result carries ("slopes", b_min, omega0)
only when its inputs carry the derivative arrays, so a key, the inputs and a
pending object without adaptive are those of before (checked with
`np.array_equal`, 4348 arrays); do NOT append the flag always. The inline
cache of a head also keys a digest of the derivative, since slopes
depend on it. dH/dx of a chain of several baths sums every channel
(`nrgmps.bath_derivative`). Above a gap a pole whose xi^2 is below the
error of its energy, the larger of its rounding and its Ritz residual,
takes r = 1 (`pole_sensitivity(residual=)`; with rounding alone the two
deepest poles of 16 sites at maxm 64 had r 0.78 and 1.13 for 1)
(`tests/test_nrg_adaptive_task.py`).

**Adaptive broadening by default, phase 5 (2026-12-20)**, the plan's
section "Phase 5, measured" (Triton job 22410059, 122 cases,
`docs/adaptive_broadening/phase5_full.log`). `impurity_didv`,
`shared_bath_didv`, `stm_spectrum` and `ysr.get_stm_spectrum(submode=
"NRG")` take `adaptive="auto"` (`nrgspectral.adaptive_route`): adaptive
for every nz >= 2 where the route carries the slopes, the fixed kernel
for one twist (the ysr route at its nz = 1) and, with no warning, with
gap, bound and delta, where adaptive is not defined; with device, shells
or `wilson` without `wilson_dz` the fixed kernel and one warning naming
`adaptive`. An odd nz runs adaptive with no comb and warns for an even
nz; do NOT give it the fixed kernel silently, the level at -50 Gamma
jumped by a factor 5 in its peak between nz = 4 and 5 that way (the
review of 2026-12-20). `info["adaptive"]` of `impurity_didv` and
`stm_spectrum` says which ran; the ysr route returns no info.
On the DMRG head of the ysr route and of `nrgmps.get_stm_spectrum`
"auto" takes the fixed kernel (2026-12-21), like `cluster_didv`: the
gate and the edge rule of TASK rest on one chain and one head.
`nrgclustermps.cluster_didv` keeps `adaptive=False`, not measured at
production sizes. On the pinned lines adaptive
was closer to the exact curve by more than the keep error (a resonant
level at -50 Gamma: rms 0.73 to 0.22 at keep 2000, 0.73 to 0.088 at
4000), and where both are valid the two agree within it (the Kondo peak
at B = 0, Friedel 0.989 and 0.990 against 0.988). The default nz doubled
(16 and 8) because the comb of a narrow line stayed above COMB_TOL at the
old nz. Do NOT raise COMB_TOL under adaptive instead: the adaptive comb
is 0.6 to 2.1 times the true change of the curve between nz and 2 nz
(0.107 against 0.094 on that level), so it is no overestimate. At T > 0
the comb is taken on the curves without the tip, which bounds it since
-f' only averages; the second tip convolution it replaces was 44% of a
default call at T > 0. The run at keep/2 of `keep_check` takes no
certificates (`_certify=False`). A fixed
reference at high nz is biased on a pinned line (nz = 64 was 0.37 off
the exact level at keep 2000, worse than adaptive at nz = 8); do NOT
judge adaptive against it there. At small keep adaptive is not better
(a level at -10 Gamma, keep 100 to 400: 0.12 to 0.36 against 0.12 to
0.32), since its gain grows as the truncation error falls.
`narrowest` reads only the poles narrowed below `NARROW_PINNED` b (a
pole narrowed to between b/2 and b is not seen), with a width of at
least `TIP_FWHM` T at T > 0 with the tip and T without it, and none on
an es of one point; counting the poles of about the fixed width warned
on every default call on a coarse grid. A test that reads numbers of the
fixed kernel passes `adaptive=False` (`test_the_zeeman_peak_of_a_kondo_spin`
for its fixed curves), and the Kondo and Friedel tests run both kernels
(`tests/test_nrgspectral.py`, `tests/test_nrg_adaptive_broadening.py`,
`test_narrowest_reads_the_poles_narrowed_below_half_of_b`,
`tests/test_nrg_adaptive_routes.py`,
`test_the_default_is_the_fixed_kernel_where_auto_cannot_certify`).

**The kernel of one width per pole on numba (2026-12-20).**
`zaverage._sparse_half_line_density` sums with the numba loop of
`ysrtk/sparsekernel.py` at `NUMBA_ENTRIES` = 2^16 entries or more, and
on NumPy below. The value follows the calls of `thermal_didv`, which cut
the grid into pieces: 99.5% of the entries of a default T > 0 call are
in calls above 2^16, and only 57% above 2^20. A process with only small
calls stays on NumPy, and one with a larger call pays the load of the
loop once (0.17 s from the disk cache on d22, 0.5 s when it compiles).
The loop has its own exp and log (`_exps`, `_logs`, since 2026-12-24), which
the compiler vectorizes, so it equals the NumPy route to rounding, 2e-15 of
the peak, and not to the bit on any machine. An entry costs 14 ns, against 45
ns with a call per entry. The same loop serves one width for all the poles.
The test is `test_the_numba_sum_of_the_kernel_is_the_numpy_sum`, 1e-13 of the
peak of each curve. With the loop of 2026-12-20, on d22 with one core, a default `impurity_didv` call
(adaptive, nz 16, keep 2000, multiplets) of a resonant level at T =
Gamma/2 went from 178 s to 122 s, the kernel from 85 s to 34 s (2.1e9
entries in 3738 calls from `_tip_convolution`, 99.5% of them in calls
above the threshold), and the Kondo orbital at T = 0 from 104 s to 93 s;
the peak memory fell from 0.70 to 0.47 GB and from 0.79 to 0.53 GB,
since the list of entries is no longer built. The loop is on one core,
like `_hole_sum`; do not thread it unasked.

**The spectral function of a spin by the NRG (2026-12-20)**,
`nrgspectral.spin_spectrum` and `impurity_spin_spectrum`, the user's
request after the electron spectral function; architecture and
measurements in `docs/development.md` 4.8j, "The spectral function of a
spin". Rules. (1) An operator is even when shift[0] % 2 == 0
(`nrgspectral._even`); there is no flag on the StartShell, which is
copied by hand in several places, so a flag would be lost and give the
anticommutator back silently. Odd operators keep their code lines bit
for bit (27 calls compared with `np.array_equal`, with
`MKL_CBWR=COMPATIBLE` on a machine where MKL is not reproducible between
runs). (2) chi''/pi is the particle half minus the hole half, formed
pair by pair; do NOT build it from S(w) by the fluctuation-dissipation
theorem, which the full density matrix holds only on the discarded
pairs. Since 2026-12-27 the kept-discarded pairs with |w| < T are the
exception (`_near_pairs`), see the short rules. (3) The halves have exact sums, Tr R0 O^dag O and Tr R0 O O^dag
on the start shell (`half_rules`), and `total` counts both, so the sum
rule of the anticommutator stays the check. (4) On multiplets a spin is
a component of a rank-1 tensor operator (`_reduced_rank1`,
`carry_coef`, `_pole_factor(out, 2)` = (2S'+1)/3); the rank-1/2 calls
are unchanged. Binned poles of the two routes differ by a pole on the
edge of a bin (4e-8 of the resolvent, 1.3e-9 of a curve), so compare raw
poles or curves. (5) At T = 0 `spin_curve` holds A/w below the floor,
the linear chi'' of a screened spin; holding A (the rule of a tip)
would draw a plateau. Open for the author. At T > 0 the curve of a
commutator broadens chi''/w below omega0 with a Gaussian over the whole
axis (`_thermal_spin_curve`) and the degenerate pairs enter as
w (C/T) G(w), so it is odd, zero and smooth at w = 0, and its integral
of A/w is `static`; do NOT give the commutator the reflected Gaussian of
a tip on W (a step at w = 0, the integral 1.25 to 2.3 times too large),
an unreflected one on W (9 to 37% of it lost at T_K to 10 T_K), or a
reflection per side on W/w (a kink of pm in a field). The halves take
the unreflected Gaussian on W, which keeps their weight. (5b) `static` at T > 0 is Kubo plus (degenerate weight -
<O>^2)/T, the pairs below `zero_cut`; do NOT sum W/w over them, which is
rounding noise raw and 0 binned (a free spin gave 82.7 and 0 for
1/(4T)). <O> is Tr R0 S^z of the stored S^z (`_means`); do NOT take it
from the halves of S^+, which a projected or cut shell breaks in a field
(63.0 for 2.96). At T = 0 it is the Kubo part, with a warning above CURIE_TOL
= 1e-3; do NOT make it inf for the small weight of the ground doublet of
a finite odd chain. (6) `spin_spectrum` takes
b = 0.3: the log-Gaussian lifts a linear curve by exp(b^2/2), 4.6% at
0.3 and 20% at 0.6; divide it out before reading a slope. (7) The
Korringa-Shiba relation, read with that lift removed, holds for the
Anderson level up to about Gamma/D (0.947 at Gamma/D = 0.05, 0.989 at
0.01) and for a Kondo spin only as rho J -> 0 (0.79 at rho J = 0.2,
0.90 at 0.1; at rho J = 0.2 the same at keep 400 and 1000): do NOT read either gap as
an error of the route, and do NOT test the relation at Gamma/D = 0.05
with the lift left in, where the two cancel. (8)
Spins are refused on a gapped bath (`_check_even_route`) and run on the
host when a device is asked, with a warning.

**The spectral function of a charge pseudospin by the NRG
(2026-12-20)**, `nrgspectral.impurity_charge_spectrum`, item 3 of
`docs/nrg_spectral_quantities_plan.md`, in the form the author picked
(the pseudospin eta with the components of a spin); architecture in
`docs/development.md` 4.8j, "The spectral function of a charge
pseudospin". Rules. (1) `dense_cluster_blocks(charges=)` and
`fermion_impurity_shell(charges=)` give name + "_etaz" and
name + "_eta+" with the shifts of `PSEUDOSPIN_SHIFTS`; the curve helpers
take the suffixes (`SPIN`, `ETA`), and the two public calls share
`_impurity_pseudospin_spectrum`. (2) On multiplets `multiplets` tries
the rebuild of rank 0 for an even operator of s = 0 and takes rank 1
only when it fails; the rank goes to `_pole_factor` (2S'+1 at rank 0)
in `_poles` and `_Lean.trim`, and `carry_coef` is exactly 1 there. Do
NOT hard-code rank 1 for an even operator again: eta^z would fail the
rank-1 rebuild and "auto" would fall back to the abelian route with no
warning, so a test that does not assert `r.su2` would not see it. (3)
The check without a reference is the particle-hole map of the down
spin: the pseudospin of a level at U < 0 is the spin of the symmetric
level at -U in the field (2 eps_d + U) S^z, pole for pole, on a chain
with eps_n = 0 (3e-12 at keep 200). A level away from its symmetric
point maps to a field, not to a shifted level. (4) The Yamada-Yosida
relation is not checked: `nrgthermo` has no specific heat of a
fermionic cluster.

**The spectral function of an orbital pseudospin by the NRG
(2026-12-20)**, `nrgspectral.impurity_orbital_spectrum`, item 4 of the
same plan, in the form of eta; architecture in `docs/development.md`
4.8j, "The spectral function of an orbital pseudospin". Rules. (1)
`dense_cluster_blocks(orbitals={name: (a, b)})` and
`fermion_impurity_shell(orbitals=)` give name + "_tauz" and
name + "_tau+" (`TAU`), shift (0, 0) and rank 0 on multiplets.
(2) tau^+ keeps the labels, so it has blocks on the diagonal and a mean
<c^dag_a c_b> that is not zero when the orbitals hop; `_curie` subtracts
|<tau^+>|^2 from pm, and `_PairView.mean_product` is a pair for the same
reason. No path may assume that a block with lo == li is symmetric or
that a raising operator has no mean. (3) The check without a reference
is the SU(4) point (two degenerate orbitals, two equal baths, an
interaction of N only), where tau has the poles of the total spin of the
two orbitals; it holds on the pair step only, since step="interleaved"
gives the second chain another twist (3.9 of the scale apart
untruncated, measured by the second read), so the test pins
step="pair". It cannot see a swap of tau^+ and tau^- (the orbital SU(2)
maps one to the other), which the dense test on multiplets does (4.5e-3).
(4) Two baths converge slowly with keep: the orbital susceptibility of
the SU(4) cluster at Lambda = 4 is 51, 48, 67, 65, 65 and 66 at keep
200, 400, 600, 1200, 2000 and 4000 (settled within about 2% from 600
on), and no check warns; a truncation check for two baths is
open, as general NRG work.

**A Josephson junction by the NRG (2026-12-20)**, `nrgpairing.junction_poles`,
`junction_spectrum` and `josephson_current`, the author's request ("so that
in the future i can use this for josephson junctions, like different parts
of a cluster coupled to different superconductors"); architecture in
`docs/development.md` 4.8f, "A Josephson junction". Rules. (1) The phase is
in the pairing, Delta_c f^dag_up f^dag_dn + conj(Delta_c) f_dn f_up on every
site of lead c, and a complex delta runs the complex pass of
`nrgspectral.iterate` and `nrgsu2.iterate`, decided once by
`_pairing_values` (or a complex start shell); phases 0 and pi run the real
pass. The real code is the old one to the bit (170 arrays with
`np.array_equal`, `MKL_CBWR=COMPATIBLE`, without which MKL on the
workstation differs from itself at 1e-15 in the two-bath runs). (2) The
start shell holds the cluster and the first site of each lead
(`_junction_start`), so the current of lead c is an observable of shell 0,
(i tD_c/2) sum_s (d^dag_cs f_c0s - h.c.), equal to dF/dphi_c: exact without
truncation (checked against the exact free energy at T = 0 and T > 0), and
smooth in the phase. Do NOT take the current from differences of E_gs: at
keep 200 the truncated E_gs is 0.04 above the exact one and jumps by
1.1e-3 between phases 0.01 apart, where its whole phase dependence is
about 0.02, and the difference quotient was 10 times off. (3) The lead
currents add to zero for the exact state, and on a truncated run their sum
is the sum of their errors (`current_sum`, `CURRENT_SUM_TOL`): a shell of
the full density matrix commutes with the truncated H of its shell, not
with the hopping into its discarded states. Do NOT read the sum as the
error: three leads at keep 1600 summed to 3e-3 with errors of 2 to 9%;
the run at keep/2 of `josephson_current` (`CURRENT_TOL`) is the main
check, and three leads need it. (4) Two leads
converge slowly in keep at Lambda 2 (the Andreev level of a free level 16%
off BdG at keep 400), so Lambda 4 is the default of the three calls. Do
NOT judge a step or a keep at z = 0 alone: on the zp mesh at z > 0 the
first hoppings do not fall, and the pair step, 0.2% off at z = 0, was 26%
off at z = 0.25 at keep 400; the interleaved step at keep 1600 is the
default (0.2 to 2.2% in the Andreev level, 0.3% in the current, over four
twists). That step puts chain c at z + c/(2K), so the default nz is 2 and
3 for the current and 4 and 6 for the spectrum (two and three leads); do
NOT take nz = 2 for three leads, 1.7% off the continuum against 0.06% at
nz = 3. `junction_spectrum` has its own bounds, `JUNCTION_SUB_TOL` = 1e-2
Delta and `JUNCTION_INGAP_TOL` = 1e-3: at keep 1600 the subgap level
moved by 1e-3 to 3e-3 Delta at keep/2 on three models, and the one-bath
`KEEP_SUB_TOL` warned on every default call. The keep check of
`josephson_current` compares the parity of the ground state too
(`parity_change`), since near a 0-pi transition the change relative to
the largest current does not see the sign. (5) The conversion to multiplets takes a complex shell
(`nrgsu2.multiplets` with adjoints, `_as_array`), so `su2="auto"` runs the
junction on multiplets at zero field, 4 to 5 times faster than the abelian
route with the same numbers (`tests/test_nrg_junction.py`).

## The durable rules of the 2026-11-21 hunt, as CLAUDE.md stated them

The one line of each of these three rules is at the top of this file.
This is the full statement CLAUDE.md used to carry; the sections above have the measurements.

- **The ESR Krylov basis is closed under the Korringa operators on ED**:
  every eigenstate below the window and a closing block Krylov stage from
  S^a_k|n> and V|n>. Both Krylov routes end with a guard that raises naming
  `submode=None`, on DMRG only when H conserves a charge that S^+_k changes or
  the total spin along an axis
  (`test_audit_2026_11_21_esr_krylov.py`).
- **The Krylov Kondo stop reads residual intervals**: with `tol=`,
  `krylovkondo.block_krylov` counts every Ritz state with theta - r <= top
  in the window, since a Ritz value lies above the eigenvalue it approaches,
  and with S^z_tot conserved the start is put on its sector, so the space
  stops once it is spanned (`test_audit_2026_11_21_kondo_krylov.py`).

## The durable rules of the 2026-12-10 hunt

- **`ysr.get_stm_spectrum` reads the mark of a `set_gs()` state only from
  a current ED object** (`fc.has_ED_obj`). `restart()` and
  `set_hamiltonian()`, with or without restart, retire the ED object by
  that flag only, and the stale mark skipped the average over a
  degenerate ground level on the first ED call (0.26 to 0.33 of the peak
  off on two spins on a metal) (`test_audit_2026_12_10_kondo.py`).
- **`get_kondo_screening` reads a frozen impurity charge from H, not from
  the size of the single-occupancy weight.** When no term of H changes
  the charge of the impurity sites (`kondoscreening._impurity_charge_frozen`,
  factor by factor with the charge tables of `multioperatortk/charge.py`)
  and the state holds one number of electrons there other than one, the
  block is exactly zero: schmidt and rho come back as zeros with a
  RuntimeWarning, on every backend. Before, the trace of rounding noise
  (2e-32 on ED, 1e-16 on v3) was normalized into Schmidt values. Do NOT
  use a threshold on the trace: at tD=1e-9 a weight of 1.8e-19 is genuine
  (`test_audit_2026_12_10_kondo.py`).
- **`get_kondo_cloud` sums the spins of an impurity of several sites.**
  With `imp=None` and one channel (kondo_chain with S>1/2,
  spin_chain_on_metal) the impurity spin is sum_a S_a over fc.impurity and
  the lead is fc.channels[0] without the impurity sites; with several
  channels (the two-level anderson_chain) the default stays the first
  level against channel 0. Site 0 alone gave a connected Sigma(L-1) of
  0.119 on kondo_chain(S=1) in a field, where the sum gives 0 to 1e-12.
  The connected form has a sum rule in an eigenstate of Sz_tot, checked
  when the spread sqrt(<dSz_tot^2>/mu) is below sum_rule_tol; a doublet
  that mixes Sz (odd L at B=0) is not checked. Do NOT go back to "the
  connected form has no sum rule" (`test_audit_2026_12_10_kondo.py`).
- **The e_cut check of the leading-log flow has a second-order term.**
  `leadinglog._cut_error_second_order` dresses the sample vertex between
  kept states by the dropped ones at first order, dG^l_xy = -(i/2) Jrho_s
  sum_c eps_jkl S^k_xc S^j_cy [F(e_y - e_c) + F(e_c - e_x)], and takes
  the third order on the kept states to first order in dG. `cut_error`
  is growth*max(first, second order). Without it a dropped state two spin
  flips from the occupied ones (an S=2 adatom, D Sz^2, cut at 2 meV)
  gave cut_error = 0 against a true error of 7.2% of the peak, silent.
  The same vertex with the tip cuts at the bias reproduces the third
  order of conductance.py exactly (ratio 1 to 1e-6), which fixes its
  normalization. The returned dI/dV does not depend on the check. Do NOT
  replace it by a weight share of S^a S^b on the dropped states: it has
  no kernel, so it does not fall as omega0/|e_c| above omega0
  (`test_audit_2026_12_10_kondo.py`).
