---
paths:
  - "src/dmrgpy/dynamics.py"
  - "src/dmrgpy/dynamicstk/**"
  - "src/dmrgpy/kpmdmrg.py"
  - "src/dmrgpy/kpmwindow.py"
  - "src/dmrgpy/cvm.py"
  - "src/dmrgpy/cvmexplicit.py"
  - "src/dmrgpy/algebra/kpm.py"
  - "src/dmrgpy/algebra/kpmextrapolate.py"
  - "src/dmrgpy/timedependent.py"
  - "src/dmrgpy/timeevolution.py"
  - "src/dmrgpy/tdz.py"
  - "src/dmrgpy/taskdmrg.py"
  - "src/dmrgpy/distribution.py"
  - "src/dmrgpy/pyitensor/tdvp.py"
  - "src/dmrgpy/pyitensor/gse.py"
  - "src/dmrgpy/pyitensor/task.py"
  - "src/dmrgpy/pyitensor/resolvent.py"
  - "src/dmrgpy/mpsjulialive/dynamics.py"
  - "src/dmrgpy/mpsjulialive/timedependent.py"
  - "tests/test_audit_*kpm*.py"
  - "tests/test_audit_*realtime*.py"
  - "tests/test_audit_2026_10_task.py"
  - "tests/test_pyitensor_time_evolution_review.py"
  - "tests/test_nh_time_evolution.py"
  - "tests/test_time_evolution.py"
  - "tests/test_kpm*.py"
  - "tests/test_task*.py"
  - "tests/test_audit_2026_12_18b_start.py"
  - "tests/test_audit_2026_12_18b_session.py"
  - "src/dmrgpy/sectordc.py"
  - "src/dmrgpy/kpmsector.py"
  - "src/dmrgpy/sectorpair.py"
  - "src/dmrgpy/krylovspectrum.py"
  - "src/dmrgpy/rootndmrg.py"
  - "src/dmrgpy/algebra/rootn.py"
  - "src/dmrgpy/mpsjulialive/tdvp.jl"
  - "tests/test_audit_2026_12_23_evolve.py"
  - "tests/test_audit_2026_12_23_gslayer.py"
  - "tests/test_audit_2026_12_23_julia.py"
  - "tests/test_audit_2026_12_23_resolvent.py"
  - "tests/test_audit_2026_12_23_spectral2.py"
  - "tests/test_audit_2026_12_23_task.py"
  - "tests/test_audit_2026_12_23_hunt5a.py"
  - "tests/test_audit_2026_12_23_hunt5b.py"
  - "tests/test_audit_2026_12_23_metts9.py"
  - "tests/test_audit_2026_12_23_small9.py"
  - "tests/test_audit_2026_12_23_cert10.py"
  - "tests/test_audit_2026_12_23_cpp10.py"
  - "tests/test_audit_2026_12_23_lindblad10.py"
  - "tests/test_audit_2026_12_23_evol12.py"
  - "tests/test_audit_2026_12_23_task12.py"
  - "tests/test_audit_2026_12_23_last13.py"
  - "src/dmrgpy/biorthogonalevolution.py"
  - "src/dmrgpy/pyitensor/kpm_energy_truncation.py"
  - "src/dmrgpy/multioperatortk/charge.py"
  - "tests/test_audit_2026_12_23_sectors14.py"
  - "tests/test_audit_2026_12_23_constant16.py"
  - "tests/test_audit_2026_12_24_hunt.py"
  - "tests/test_audit_2026_12_25_spectra.py"
  - "tests/test_audit_2026_12_25_task.py"
  - "tests/test_audit_2026_12_25_v3.py"
  - "tests/test_audit_2026_12_25_ed.py"
  - "src/dmrgpy/edtk/dynamics.py"
  - "tests/test_audit_2026_12_25_review_dyn.py"
  - "tests/test_task_two_rounds.py"
  - "tests/test_holes_2026_12_25_dyn.py"
  - "src/dmrgpy/dynamicstk/groundlevel.py"
  - "tests/test_audit_2026_12_25_review_two.py"
  - "tests/test_audit_2026_12_25_nreaders.py"
  - "tests/test_audit_2026_12_30_spectra.py"
  - "tests/test_audit_2026_12_30_leads.py"
---

# Dynamical correlators and real-time evolution

These are durable rules the hole hunts left, with the mechanism and the
numbers, each first in one line and then in full. Each rule names the test
that pins it. Do not undo one without reading its finding in
`docs/audit_*.md` first. The file loads when `dynamics.py`, `kpmdmrg.py`,
`timedependent.py`, `taskdmrg.py`, `pyitensor/tdvp.py` or a file under
`dynamicstk/` is read or edited. The convention every submode returns is in
the module docstring of `src/dmrgpy/dynamics.py`, and the rule that every
correlator starts from `ground_state_on_session` is in
`.claude/rules/session.md`.

## The rules in one line

Each durable rule of the hole hunts in one line, with the test that
pins it. The rules in full, with the mechanism and the numbers, are
below.

- A start that is exactly zero gives a zero correlator before any loop runs
  (`timedependent._starts_from_zero`): no session can restore its norm, and v3
  ends the process (`test_audit_2026_12_24_hunt.py`,
  `test_task_ritz_rounds.py::test_an_operator_that_annihilates_the_state_gives_zero`).
- The Chebyshev window of the ED `get_distribution` returns up to 0.95 of its
  scale only, so the scale is at least max|x|/0.9 (`distribution._kpm_scale`).
- `kpmmaxm` follows maxm exactly (`kpmdmrg.kpm_bond_dimension`), and
  the accelerated recursion warns naming `kpmmaxm` when the doubling
  identity of its moments fails above 1e-3; do NOT loosen it to quiet a
  test, and do NOT put a floor back (`test_audit_2026_12_06_size.py`).
- The `emin` that comes with the moments of a correlator carries the energy
  that the axis is counted from (`BandEdge.origin`), which is not the band edge
  at T > 0 or for a level above the ground state. Do NOT turn it into a bare
  float (`test_holes_2026_12_26_ed.py::test_kpm_moments_of_ed`).
- KPM broadening is calibrated: every KPM route goes through
  `algebra/kpm.py::polynomials_for_broadening`, so `delta` is the
  broadening it is everywhere else; `get_distribution()` is deliberately
  not on it (`test_audit_2026_09_24_kpm.py`, `test_audit_2026_09_24b_kpm.py`).
- `submode="TD"`/`"TDZ"` return the two-sided transform from forward runs
  only (`timedependent.lehmann_density_from_one_sided`); do not take
  `np.real` instead (`test_audit_2026_09_24_realtime.py`).
- Real-time evolution on `"python"` has one stopping test,
  `_krylov_verdict`, shared by the host loop and the device path; every
  `evolve_and_measure_*` loop restores the input norm; a non-Hermitian MPO
  takes the Arnoldi route, chosen by `mpsalgebra.mpo_is_hermitian(H)` and
  never by `dt` (`test_pyitensor_time_evolution_review.py`,
  `test_nh_time_evolution.py`).
- `evolve_and_measure_biorthogonal` evolves R under H and the ket L under
  H^dagger with v3's `tdvp_arnoldi_step`, or `tdvp_step(normalize=0)` for a
  Hermitian H and in a sector, keeping the norms, since
  its certificate is the conserved <L|R>; do NOT let it take the default
  normalization of a real dt (`test_biorthogonal_evolution.py`).
- v3 real time under a non-Hermitian H takes Arnoldi local steps in
  `"TDVP"`, `"TDVP_GSE"` and the biorthogonal evolution, in a conserved
  sector too, decided before the first step
  from the operator (`cbe::mpo_is_hermitian`, or the proof on the terms), since
  the Lanczos ones stop unconverged when the loss is strong; do NOT test
  Hermiticity on QN indices with a sum of H and H^dagger, whose links run in
  opposite directions
  (`test_audit_2026_12_23_sectors14.py::test_strong_loss_in_real_time`,
  `test_audit_2026_12_23_cpp10.py::test_strong_loss_in_real_time`,
  `::test_biorthogonal_evolution_with_loss`).
- The step error of a run under h(t) is read where h(t) changes most
  (`timedependent._DriveScan`), against the two exponentials of the whole step
  and not against two midpoint steps, which see a drive of a period of dt/2 at
  one phase. Do NOT go back to the first and the last step alone, and keep the
  nodes inside the step: at its ends they would count a jump between two steps,
  which the steps follow exactly. A jump between the last node and the end is
  found by bisection and gets nodes on both of its sides (`_jump_nodes`)
  (`test_audit_2026_12_27_time.py::test_the_step_error_of_a_drive_inside_the_run`,
  `test_holes_2026_12_28_time.py::test_a_jump_of_the_drive_close_to_the_end_of_a_step`).
- An evolution under a non-Hermitian h is repeated at a lower `cutoff` when the
  growth of what a truncation drops, against a state whose norm falls, times the
  square root of the cutoff is above `AMPLIFIED_TOL`
  (`timedependent._evolve_with_loss`): averages were 0.48 off with no sign of it.
  The second run starts from a better ground state, since the start is truncated
  too. Do NOT warn from the growth alone, which is a bound, and do NOT read the
  error from a cheaper run at a larger cutoff: both drop the same weak states,
  and it gave 6e-6 for 2.8e-4. `exponential` and `evolve_WF` of an h with a loss
  do the same (`mpsalgebra.exponentials_with_loss`,
  `test_holes_2026_12_28_time.py::test_a_loss_that_takes_the_state_away`,
  `::test_exponential_under_a_loss`, `::test_several_times_under_a_loss`).
- A start given with `wf=` is truncated too, and no lower cutoff of the run brings
  back what it dropped. When it is the ground state of the chain, a better one is
  computed (`timedependent._is_ground_state`). Another one is evolved once more with
  a small noise (`_noisy`), and the growth of its distance times what the truncation
  took (`_start_error`) goes into `truncation_error`. Do NOT take the growth of the
  loss for this, a bound that is 1e3 times too large and more, and do NOT count a
  start whose error does not grow: with full bonds it is 1e-3 and the run is right
  for it (`test_audit_2026_12_30_time.py::test_a_given_start_under_a_loss`,
  `::test_a_start_with_full_bonds_under_a_weak_loss`).
- What the truncation took from a start is the discarded weight of the last sweep of its
  solve (`groundstate.note_dropped`, kept as `MPS.dropped`), 0.3 to 1 times the error
  of the state for a `cutoff` up to 1e-4, and taken as at least 1e-6, the convergence of the
  solve. Do NOT read it off the cutoff of the chain, which
  is not the one of the solve, and which was 100 times too large where the weights fall fast.
  Without a solve the smallest Schmidt weight of the open bonds bounds it (`_start_error`),
  and a warning on a right result is accepted there
  (`::test_a_start_from_a_solve_at_a_large_cutoff`).
- The states of `"python"` in a sector are dense, and rounding takes them out of it. A
  loss that vanishes in the sector amplifies that part, so the evolution, TD and TDZ
  project the state at each step (`timedependent._sector_keeper`). `is_hermitian(h)` in
  a sector speaks of the sector only, so do NOT take it for the proof that nothing
  grows (`::test_a_loss_outside_of_the_sector`,
  `::test_a_spectrum_with_a_loss_outside_of_the_sector`).
- That growth is counted inside of the charge sector of the state where h
  conserves a charge and the loss is a sum over the sites
  (`timedependent._largest_in_sector`), so the same loss on every site repeats
  nothing. Do NOT drop the look at the charges of the last state (`_charges`): the
  truncation mixes the sectors of a singlet, whose Schmidt values are equal, and
  under a loss that mixture grows
  (`test_holes_2026_12_28_time.py::test_the_same_loss_on_every_site`).
- A start with a closed bond and few states takes one-site steps after an
  expansion from the first step on (`StartExpansion.thin`). Do NOT wait for
  `START_OPEN_PHASE` there: the two-site steps of the first times alone left 1e-3
  (`test_holes_2026_12_28_time.py::test_local_quench_far_below_the_gap`).
- `timedependent._evolve_driven` adds up the numbers it takes out of h(t),
  <h> before a TDVP step and an h(t) that is a constant, and puts them back as
  the phase of the final state, which `return_wf=True` returns
  (`test_audit_2026_12_27_time.py::test_the_phase_of_the_state_after_a_drive`).
- `tevol_method="AUTO"` goes straight to TDVP on v3 in a conserved sector,
  since `tebd.h` has no gates on quantum-number indices; `"TEBD"` by name
  takes TDVP there too, with a warning, since 2026-12-27
  (`test_audit_2026_12_23_cpp10.py::test_auto_integrator_in_a_sector`,
  `test_sector_conservation.py::test_tebd_in_a_sector_takes_tdvp`).
- A v3 TEBD gate goes through `tebd.h`'s `exact_bond_gate`, the trace as an
  exact phase and the rest by scaling and squaring; do NOT call a bare
  `BondGate` on a bond matrix, whose Taylor series fails once its norm times
  the step is about 30, which a constant in H reaches
  (`test_audit_2026_12_23_cpp10.py::test_tebd_does_not_see_a_constant_of_h`,
  `::test_tebd_gates_of_a_lossy_chain`).
- `mode="ED"` real-time routes start from the cached ground state when
  called without `wf=`. They are `expm_multiply` steps, except `"TD"` of a
  Hermitian H, which is one Chebyshev series for all times
  (`test_audit_2026_09_24c_realtime.py`,
  `test_audit_2026_12_23_ed.py::test_ed_time_series_is_the_eigenbasis_sum`).
- The default `dt` of `"TEBD"` and `"MPO"` follows their own error,
  c dt^2 R^3/delta, and for the Taylor step the band width W too, since it
  grows the top of the band. Do NOT bound dt times the reach only: 18 and 36
  sites have the same reach and only the second blew up. `"TDZ"` with `"TEBD"`
  takes the TDVP step
  (`test_audit_2026_12_24_hunt.py::test_default_time_step_of_the_second_order_integrators`).
- KPM scales a band narrower than 10 delta as one of that width, in the scale
  only: `emin` and `emax` stay the band edges, since `emin` is the origin of the
  axis (`test_audit_2026_12_24_hunt.py::test_kpm_of_a_space_with_one_energy_level`).
- The default `dt` of `"TD"`/`"TDZ"` is the largest 0.1/2^m that resolves
  the highest lines of B|GS> (`timedependent.time_step`,
  `excitation_reach`), and a given `dt` that folds them warns; do NOT fix
  it at 0.1, and do NOT bound it by the norm of H. It is at most 0.05/`delta`
  too (`DELTA_PHASE`), since the damping has to be sampled as well
  (`::test_td_of_low_lines_under_a_wide_broadening`)
  (`test_audit_2026_12_23_spectral2.py::test_td_at_its_default_step_does_not_depend_on_the_units`,
  `::test_an_elastic_line_does_not_hide_the_high_ones`).
- The default angle of `"TDZ"` follows the total time and the reach, and the last order of its series is checked; do NOT go
  back to a fixed angle
  (`test_audit_2026_12_23_spectral2.py::test_tdz_keeps_the_high_lines_at_its_default_angle`).
- A finer time grid of nt points and factor f has (nt-1)*f intervals, so
  that its last time is the last time of the data
  (`test_audit_2026_12_23_spectral2.py::test_oversampling_keeps_the_line_in_place`).
- The doubling gap of `get_dos` sees the first half of the moments only, so its
  certificate is `MOMENT_FACTOR` = 20 times the gap (the error was up to 20
  times the gap on about 200 random chains) and warns above `MOMENT_TOL` =
  8e-3; do NOT report the bare gap as the error
  (`test_audit_2026_12_25_task.py::test_dos_certificate_covers_the_error_of_the_moments`).
- TASK's error bar is two numbers: the two-site variance of a pole and
  `missing_weight`, the part of `B|GS>` outside the one-site tangent space
  (`test_audit_2026_10_task.py`).
- TASK checks its poles against the broadening: it warns once per call
  (`TaskPoleWarning`) when a line that carries the curve has
  sqrt(variance) above `delta`; do NOT compute every variance by default
  (`test_task_pole_variance_warning.py`).
- A default TASK call enlarges its own tangent space (`task._remedy`) when
  share * variance / delta^2 of a line is above `ROUNDS_ERROR` = 0.01, when the
  lines together are, when the residual (`task.residual_bounds`) is above it
  where poles whose variance was not read reach `POLE_SHARE` of the curve, or
  when a weight above `AUTO_MISSING` is missing. It warns when that does not
  converge inside `AUTO_WORK`, and `POLE_ERROR` = 0.1 is only the bound that
  warns. A line at a broad delta holds several poles and only one is read, so
  do NOT drop the residual, do NOT start the rounds at the bound that warns,
  and do NOT go back to the spread alone (`test_task_own_rounds.py`,
  `test_audit_2026_12_25_task.py::test_default_task_reads_every_pole_of_a_broad_line`,
  `::test_default_task_on_a_magnon_with_a_small_bound`).
- TASK on a state the caller set that is not an eigenstate of H, its energy
  spread above `EIGENSTATE_TOL` = 1e-3 of `delta`, runs in the span of the
  state and its tangent space (`task.StateAndTangent`), and the poles hold
  the whole weight; do NOT put <A><B> back as a line at w = 0 there, and do
  NOT test the variance of a solved ground state
  (`test_audit_2026_12_23_task12.py::test_task_on_a_state_that_is_not_an_eigenstate`,
  `::test_task_on_a_supplied_ground_state_is_that_of_the_solve`). With no
  `delta` (`get_poles`) and in the Kondo TASK the state is still taken as an
  eigenstate, with a warning when it is far from one
  (`::test_poles_without_a_width_warn_on_such_a_state`,
  `::test_a_free_moment_is_no_reason_to_warn`).
- TASK with `expand_rounds="auto"` feeds every round after the first with
  the two-site residuals of the `RITZ_FEEDS` = 8 Ritz vectors that reach
  highest on `es`, and stops when the curve moves by less than
  `EXPAND_TOL` = 1e-2 times min(1, k/16) of its peak between two rounds,
  k = `expand_bonds` (at most
  `EXPAND_MAX_ROUNDS` = 8, never past `MAX_PADDED_DIMENSION`), with a
  `TaskRoundsWarning` otherwise; integer rounds keep the old feeds. The
  change does not see the error of the state, so the rounds also warn
  (`TaskRoundsWarning`, maxm with `cutoff=0`) when sigma^2/(delta *
  spread of the poles) is above `task.STATE_TOL` = 2e-2, sigma^2 the
  exact energy variance of the whole state, and naming nkry when the
  curve of the last 10% of the Lanczos steps moved by more than
  `EXPAND_TOL` (`task.krylov_change`); do NOT normalize the guard per
  site or by delta^2, and do NOT read the change as an error bound
  (`test_task_ritz_rounds.py`).
- In a sector, a pair that changes the charge runs on a copy of the chain
  without the sector that holds the state of the sector (`sectorpair.py`), on
  every submode but KPM and SECTOR, on DMRG and ED. A clone starts with no
  state, so the state is set with `import_mps`; do NOT rely on the clone, which
  solves for the global ground state (`test_sector_pair.py`). `mode="ED"`,
  `submode="ED"` averages over the ground level of the sector instead
  (`sectorpair._lehmann_ed`), with the final states of the full space and the
  energies counted from the lowest level of the sector; do NOT send it through
  `without_sector`, which carries one state of the level
  (`test_audit_2026_12_25_ed.py::test_ground_level_of_a_sector_is_averaged`,
  `test_audit_2026_12_25_spectra.py::test_equivalent_sites_of_a_degenerate_sector_have_one_curve`).
- The sweeps of `CVM_explicit` that have not converged after three expand the
  bonds of y before each further one (`widen`, `Kwiden` on v3). Do NOT take it
  out: a y of small rank wandered for ever, 8e-2 of the peak off on 6 sites
  (`test_sector_pair.py::test_correction_vector_of_one_particle`).
- `submode="CVM"` takes the direct solve of `CVM_explicit` by default
  (`cvm_solver="direct"`) wherever `cvmexplicit.applies`: v3 and
  `"python"`, for operators given as terms. In a sector the sweeps run on a
  copy without the sector that holds its state (`sectorpair.dense_resolvent`),
  for `CVM_explicit` and `CVMimag` too. The
  conjugate gradient runs only by name (`"cg"`) or as the warned fallback,
  and `cvm_tol` belongs to it; do NOT make it the default again
  (`test_audit_2026_12_23_resolvent.py::test_cvm_default_is_accurate_at_a_truncated_bond`,
  `::test_cvm_in_a_sector_takes_the_direct_sweeps`,
  `test_holes_2026_12_27_sector.py::test_resolvent_of_a_pair_inside_a_sector`).
- `submode="ROOTN"` grows its Krylov dimension until the complex G agrees
  at two dimensions, and warns at its cap; it takes one pass where
  conjugation proves the second. Do NOT judge it by the norm of the
  vector, and keep each frequency independent of the grid
  (`test_audit_2026_12_23_resolvent.py::test_rootn_on_mps_grows_until_converged_or_warns`,
  `::test_rootn_one_pass_equals_two`). On ED all frequencies run in the one
  Krylov space of B|GS> (`rootn._SeedSpace`), which is the same recursion
  (`test_audit_2026_12_23_hunt5b.py::test_rootn_in_one_krylov_space_is_the_recursion`).
- `submode="CVM_explicit"` on v3 and `"python"` is the direct solve of
  the resolvent with its own bond dimension `cvm_maxm` and a certificate
  from the discarded weight; do NOT go back to a stop on the residual of
  the vector, which returned the right-hand side and a weight of 0
  (`test_direct_correction_vector.py`).
- `CVMimag` continues 20 inputs solved to 1e-10 by the `CVM_explicit`
  sweeps, for any pair, and warns when either certificate is above 0.1 of
  the peak: the leave-one-out spread, or the bias, the distance to the
  continuation through a second grid at 20 delta; do NOT feed it BiCGSTAB
  at `cvm_tol`, and do NOT drop the bias for the spread alone
  (`test_audit_2026_12_06b_cvmimag.py`).
  `CVM_explicit` takes one solve where conjugation proves the second one,
  with the stop kept on the complex G (`test_audit_2026_12_06_resolvent.py`).
- `CVM_explicit` warm-starts only from a certified neighbour and redoes
  cold a warm solve that ends uncertified; its local residual follows
  `cvm_weight_tol` (`test_resolvent_krylov_basis.py`). delta is checked
  once in each dispatcher, DMRG and ED, before any solve
  (`test_audit_2026_12_06_leads.py`).
- `summps`, like `applyoperator`, has no `**kwargs`; on DMRG in a sector
  n of `get_excited_states` is checked against `excited.sector_dimension`
  (`test_audit_2026_12_06_leads2.py`).
- KPM checks mu_0 and mu_1 of its recursion against the exact brackets
  on every route, on the energy-filtered one those of the unfiltered t_0
  and t_1 applied at `kpmmaxm`, and the distribution follows `kpmmaxm`
  with the truncation check (`test_audit_2026_12_10_kpm_session.py`,
  `test_kpm_energy_window_check.py` for the filtered route).
- The energy-filtered KPM (`kpm_energy_truncate`) filters every
  Chebyshev vector, t_0 = B|GS>, t_1 and the bra of a cross pair
  included, so an exact filter gives ED on the window; do NOT leave t_0
  or t_1 unfiltered. It warns naming `kpm_scale` when its filter removes
  more than `KPM_WINDOW_WEIGHT_TOL` = 1e-4 of mu_0 or mu_1 (or of either
  vector of a pair), or when the doubling gap of its accelerated
  recursion is above `KPM_WINDOW_GAP_TOL` = 1.5e-2 (`kpmwindow.py`, the
  author's pick); do NOT judge that gap at 1e-3, do NOT raise either
  value to quiet delta=0.05, and do NOT read the filter of a vector
  applied at cutoff 0 (`test_kpm_energy_window_check.py`).
- The filtered recursion takes the sketch from t_2 on, and t_1 keeps the
  density matrices (`_takes_sketch(filtered=True)`, `chebyshev_step` on v3);
  do NOT sketch t_1, since the check compares it at 1e-4. The filter is one
  sweep of 10 Krylov vectors: more sweeps change nothing, and 5 vectors are too
  few (`::test_default_filter_at_a_truncated_bond_gives_ed`,
  `::test_the_filter_of_v3_is_that_of_python`).
- The energy filter of a pair that changes the charge in a sector
  (`kpmsector.py`) has one window per channel, with the lowest level of the
  target sector at x = -0.7. Do NOT put it at the edge, as the route of a
  neutral pair does with E_0: that level has weight, and the integral of a
  Hubbard spectral function came out 7% short
  (`test_kpm_sector_charged.py::test_energy_filter_of_a_charged_pair`).
- The energy filter takes one application of H per Krylov vector, and each
  pass takes over the environments of the pass before; it is still the
  projector of the Krylov space
  (`test_audit_2026_12_23_small9.py::test_the_filter_is_the_projector_of_the_krylov_space`,
  `::test_the_filter_sweeps_with_the_environments_of_the_pass_before`).
- The `kpm_energy_truncate` flag reaches the session for its own KPM
  call only and is pushed off in a `finally`; do NOT leave it on the
  session (`test_audit_2026_12_18b_session.py`).
- The global subspace expansion keeps the state: a floor against the
  unprojected norm, a second projection, and a certificate that returns
  the input with a warning; v3 runs dmrgpy's own copy, not the vendored
  `addBasis()`; do NOT move the cutoff to the unprojected trace
  (`test_audit_2026_12_10_gse.py`).
- The drift of the biorthogonal evolution is a consistency check, not an
  error bound; do NOT warn on eps/min(beta) (`test_biorthogonal_evolution.py`).
- A two-site start built inside a route (the resolvent and linear-solve
  sweeps, the TD quench, TDZ, the CBE loops) takes a global subspace
  expansion of order 3 at cutoff 1e-8 when a term of H skips a site and a
  bond of the start is below full: after the truncating canonicalization
  or the strip of the padding, once before a cold solve and before each
  of the first two steps; do NOT move it before the canonicalization, and
  do NOT expand a nearest-neighbour chain (`test_audit_2026_12_18b_start.py`).
  `julia_live` follows the same rule since 2026-12-23, with the cap inside
  the expansion sweep and never a `truncate!` after it
  (`test_audit_2026_12_23_julia.py::test_end_orbital_spectrum_matches_ed`,
  full suite only).
- `evolve_and_measure` with TDVP on v3 and `"python"`,
  `evolve_and_measure_biorthogonal` (each state with its own operator) and
  `evolve_imaginary_time` go on expanding after the first two steps, while
  a bond that a skipping term crosses is closed
  (`timedependent.StartExpansion`, fewer than `START_OPEN_STATES` = 16
  states), and for a start with a closed bond up to a time of one over the
  largest coefficient of H while a bond is below full. Do NOT stop at two
  expansions, since one reaches two applications of H however long the step
  is, and do NOT lower the 16 to 4
  (`test_audit_2026_12_23_evol12.py::test_real_time_carries_a_particle_along_the_chain`,
  `::test_biorthogonal_evolution_with_long_range_couplings`,
  `::test_imaginary_time_of_a_hubbard_chain_from_a_product_state`).
  `TDVP_CBE` and `TDVP_GSE` follow the same rule since 2026-12-26
  (`_takes_start_expansion`; `TDVP_CBE` step by step, since its session loop
  expands twice in every call), and for the one-site
  steps of `TDVP_GSE` every coupling counts, not only one that skips a site; do
  NOT gate it with `_skips_a_site`
  (`test_holes_2026_12_26_evol.py::test_an_electron_crosses_an_empty_chain`).
- A bond counts by its Schmidt states with weight when `cutoff` is below 1e-24
  (`timedependent._link_dims`), and the expansion drops the others first on
  `"python"`. Do NOT read the bare dimension there: states of zero weight filled
  the bonds of an electron on an empty chain, and it stood still
  (`test_holes_2026_12_26_evol.py::test_states_of_zero_weight_do_not_open_a_bond`,
  on v3 in the full suite only).
- `tevol_method="MPO"` under a Hermitian H warns when <psi|psi> moves by
  more than `TAYLOR_DRIFT` = 1e-3 over the run. The correlator restores the
  norm at each step, so it probes one more step and multiplies by nt. Do
  NOT normalize the drift away silently
  (`test_audit_2026_12_23_evol12.py::test_taylor_steps_that_lose_the_norm_are_reported`).
- A route that runs at its own bond dimension takes the ground state once
  before it changes `maxm` and hands it down; do NOT call `get_gs()` inside
  `cvm._cvm_sweep_params`, where `julia_live` solved again and the
  correction vector came back with the wrong sign
  (`test_audit_2026_12_23_julia.py::test_cvm_at_its_own_bond_dimension_has_the_right_sign`).
- `kernel="hodc"` is evaluated at every frequency asked for, outside of the
  window too, where its formula still holds. Do NOT cut it at the window as the
  other kernels: the lines are Lorentzians, and A(w) of 4 sites with pairing came
  out up to 13 percent off. What is left is exp(-n eta), 2.5 percent at the
  calibrated n, and `kpm_n_scale=2` takes it to 1e-3
  (`test_audit_2026_12_30_leads.py::test_spectral_function_of_a_superconductor`).
- KPM extrapolation works on moments in units of ||vi|| ||vj|| and leaves
  the computed ones untouched; do NOT clip them at 1, which lost 81% of a
  weight of 6.15
  (`test_audit_2026_12_23_evolve.py::test_extrapolated_kpm_keeps_the_weight`).
  The KPM of a pair that changes the charge in a sector returns its bound
  with the moments and takes the same `kpmdmrg.extrapolate`
  (`test_audit_2026_12_23_hunt5a.py::test_extrapolation_in_a_sector_does_not_read_the_norm`).
- `kpm_extrapolate` widens delta for the window and the number of moments only
  (`wide`), and the delta returned with the moments is the one of the call, since
  the `"hodc"` kernel takes its width from it. Do NOT return the wide one, which
  gave lines of twice the width, silently
  (`test_audit_2026_12_30_spectra.py::test_extrapolated_moments_keep_the_width_of_the_line`).
- The charge of an operator on ED is read off the operators of the chain
  (`multioperatortk/charge.py`), never off its name alone: on an interleaved
  spinful chain one orbital is two sites, and the wrong target sector gave
  a curve that was exactly zero
  (`test_audit_2026_12_23_hunt5a.py::test_interleaved_and_native_spinful_chains_agree`,
  `::test_sum_rule_of_the_addition_spectrum_of_a_mixed_chain`).
- The default time step of `get_krylov_spectrum` is a first guess from the
  typical coupling of the generator, where a diagonal term does not count,
  and the call checks it on the levels
  found (`krylovspectrum.step_certificate`, kept as
  `chain.krylov_certificate`): one repetition at the step that suits the
  first four distinct levels, never so short that it loses the first level
  above the lowest one (`KEEP`), and none when that leaves no shorter step.
  A `StepWarning` comes when the step of the result does not suit its
  levels, or when a band of four or more levels has a spacing below 7% of
  its distance to the lowest one. A given `dt` is kept and only
  judged. Do NOT fix the step to a number, do NOT read it off an onsite
  repulsion, do NOT add another rule on the coefficients, and do NOT read
  `res` as this check
  (`test_audit_2026_12_23_hunt5a.py::test_krylov_levels_follow_the_units_of_h`,
  `::test_krylov_levels_at_a_strong_onsite_repulsion`,
  `test_audit_2026_12_23_lindblad10.py::test_magnons_far_above_the_ground_state_are_warned`,
  `::test_the_charge_levels_do_not_spoil_the_spin_gap`,
  `::test_a_given_step_is_kept_and_judged`,
  `::test_levels_at_the_scale_of_the_exchange_take_one_run`).
- `captured` of `submode="SECTOR"` is the share of the inelastic weight:
  when B keeps the charges, the elastic line and the other members of the
  ground level are left out of both sides, and `captured_total` keeps them;
  do NOT count the line in, since it is most of <B^dag B> for a density
  (`test_audit_2026_12_23_cert10.py::test_captured_weight_is_the_inelastic_share`,
  `::test_missing_charge_spectrum_of_a_mott_chain_warns`,
  `::test_captured_weight_from_a_degenerate_ground_level`).
  When every state found is in the ground level, the missing weight counts as
  elastic if its mean energy above E_0 is zero, and the call warns that `nex`
  can be below the degeneracy
  (`test_audit_2026_12_23_sectors14.py::test_one_state_of_a_doublet`).
- Every expansion of a state under H takes H - <H>: `TDVP_GSE`, `TDVP_CBE`,
  the cold starts of the resolvent sweeps, the start of a sector solve and an
  explicit `gse_order` of the imaginary time. Next to a constant C the new
  directions of (H + C)|psi> have weight (Delta H/C)^2 and fall below the
  cutoff, so the state stays in its bonds: do NOT expand with H itself
  (`test_audit_2026_12_23_constant16.py::test_expanded_evolution_next_to_a_constant`,
  `::test_resolvent_next_to_a_constant`).
- A warning on the accuracy of a result is given once per call and is never
  remembered per chain, process or `id()`; the conjugate gradient of CVM
  warns once per curve, with its worst frequency
  (`test_audit_2026_12_23_cert10.py::test_every_unconverged_cvm_curve_warns`).
- The sweeps of the variational correction vector stop when W no longer
  moves, by one rule in the three languages (`ddmrg._settled`,
  `Chain::ddmrg_correction_vector`, `ddmrg.jl`), and never on a sweep with a
  local solve at its cap; `cvm_nsweeps` is the largest number of sweeps
  (`test_audit_2026_12_23_cpp10.py::test_correction_vector_stops_at_the_exact_spectrum`,
  `::test_correction_vector_stop_is_the_full_schedule`). Sweeps that end
  there with W still moving by more than a tenth of `cvm_weight_tol` warn
  naming `cvm_nsweeps`, on the three backends, and the info gives the change
  as `last_change`. On v3 and `"python"` its `converged` is then False. The
  test covers these two
  (`test_audit_2026_12_23_task12.py::test_variational_sweeps_that_end_while_moving_warn`).
- TASK of a real H and a real state runs its Lanczos in float64, whatever
  the phase of the state, and its real MPO refuses a weak channel rather
  than cutting it; a round of `expand_rounds="auto"` that adds nothing
  keeps its Lanczos
  (`test_audit_2026_12_23_task.py::test_a_real_h_runs_in_reals_and_gives_ed`,
  `::test_the_real_mpo_of_a_correlator_loses_no_weak_channel`,
  `::test_a_round_that_adds_nothing_keeps_its_lanczos`). A single
  correlator applies H through the fused kernel of the block route
  (`::test_the_fused_apply_gives_the_curve_of_the_plain_one`).
- A TASK correlator below the rounding of the operator scale is zero and
  silent; do NOT measure its weight relative to itself
  (`test_audit_2026_12_23_task.py::test_a_vanishing_correlator_is_zero_and_silent`).
- `submode="EX"` caches the excited basis and H only, and forms the
  elements of A and B with the current ground state, so each member of a
  degenerate manifold gets its own curve
  (`test_audit_2026_12_23_task.py::test_ex_from_each_member_of_a_degenerate_ground_state`).
- In `submode="SECTOR"` a channel whose target sector is empty adds zero to
  a sum over channels (`sectordc.EmptyTargetSector`), so a full or an empty
  band has a spectral function
  (`test_audit_2026_12_23_gslayer.py::test_spectral_function_of_an_empty_and_a_full_band`).
- The charges of the reference sector of `"SECTOR"` are read from the state of
  the chain (`self.get_gs()`), once per state object, and never from a new
  solve on a clone, which finds another sector when the chain kept the state of
  a promoted one: 0.62 off a peak of 0.698
  (`test_audit_2026_12_25_state.py::test_sector_measures_the_state_that_the_chain_kept`,
  `test_audit_2026_12_23_esrent.py::test_the_reference_sector_is_solved_once_and_follows_the_hamiltonian`).
- `obs()` of `get_krylov_spectrum` reads one matrix built by batched
  sweeps, not one overlap per pair of levels
  (`test_audit_2026_12_23_spectral2.py::test_the_matrix_of_an_observable_is_the_one_of_single_overlaps`).
- The default window of `submode="maxent"` follows the ratio of its last
  two moments, so it has the units of H; do NOT fix it
  (`test_audit_2026_12_23_smallmods.py::test_maxent_curve_does_not_depend_on_the_units`).
- A default TASK call (`nkry=None`) runs its Lanczos until the last tenth of
  its steps moves the curve on `es` by less than `task.KRYLOV_TOL` = 1e-3 of
  the peak and the bound of `task.KrylovCheck` is below `KRYLOV_BOUND` = 0.1.
  The steps go as the band width over `delta`, so do NOT go back to a fixed
  100, and do NOT look for a spread between runs in the ground state first
  (`test_audit_2026_12_25_task.py::test_default_task_converges_its_lanczos`).
  `get_poles` without `es` and `delta` still takes 100 steps.
- A `scale=` of `get_distribution` is checked against the edges of X on every
  backend (`distribution.window_scale`), and the window is never narrower than
  5 delta (`WINDOW_FLOOR`); do NOT take a given scale unchecked
  (`test_audit_2026_12_25_spectra.py::test_distribution_in_a_window_given_by_the_caller`).
- A band narrower than 10 delta takes no energy filter
  (`kpmdmrg._filtered_moments`), since the anchored window of the filter has no
  floor of its own
  (`test_audit_2026_12_25_spectra.py::test_energy_filter_of_a_band_narrower_than_the_line`).
- An unstable step of TDZ is seen by a rise of <H> along the contour
  (`tdz.ENERGY_RISE_TOL`), not by the norm, which grows in an exact evolution
  of an excited state
  (`test_audit_2026_12_25_spectra.py::test_tdz_names_the_step_when_the_step_is_unstable`).
- The finer time grid of `factor` > 1 is a spline of degree 7
  (`timedependent.SPLINE_DEGREE`). A cubic one filters the lines, and a degree
  above 9 rings near w dt = pi
  (`test_audit_2026_12_25_spectra.py::test_oversampling_keeps_the_height_of_the_line`).
- A total time too short for `delta` is warned from the curve itself
  (`timedependent.short_series_error`), not from delta*T, since linear
  prediction continues some short series well
  (`test_audit_2026_12_25_spectra.py::test_a_time_too_short_for_the_broadening_is_warned`).
- A TDVP step of v3 runs at unit norm. ITensor's `applyExp()` stops at an
  absolute error, so `tdvp_step` and `cbe::tdvp_cbe_step` scale the state by a
  power of two (`unit_state_scale`) and back, and the loops restore the norm
  with `restore_norm`, never with `MPS::normalize()`
  (`test_audit_2026_12_25_v3.py::test_evolution_of_a_state_of_small_norm`).
- `task.residual_bounds` holds only the residual outside of the tangent space;
  the part that the Lanczos leaves is read by `task.KrylovCheck`. Do NOT add it
  back, since it starts rounds that cure nothing.
- The spread between runs of a default TASK call is not its error. On 12
  Hubbard sites at maxm 64 the curve of one round is 7e-2 of the peak from ED at
  any `nkry` (3e-2 with the two rounds of `QUICK_STEPS`), and the tangent space
  makes it.
- A Lehmann sum on ED reads the eigenpairs by symmetry block
  (`eigenblocks.all_pairs`, `edtk.dynamics.lehmann_terms`), so
  `algebra.maxsize` is a limit on the largest block; do NOT call
  `get_diagonalized_hamiltonian()` for it, whose cap is on the whole space
  (`test_audit_2026_12_25_ed.py::test_the_limit_of_states_is_on_the_symmetry_blocks`).
- `EDchain.level_blocks()` decides whether `submode="ED"` averages over a level
  or measures a given state, and not `_injected_state`, which a `Spinon_Chain`
  also sets for its own solve
  (`test_audit_2026_12_25_ed.py::test_ground_level_of_a_spinon_chain_is_averaged`).
- KPM on ED in a sector compares the entries that leave the target sector with
  1e-10 of the largest entry of one term (`kpmsector._ed_block`), never with
  zero: the S- part of a sum of Sx and Sy cancels to rounding
  (`test_audit_2026_12_25_spectra.py::test_kpm_of_a_tilted_spin_wave_in_a_sector_on_ed`).
- `kpmsector._ed_block` takes the entries that stay in the sector when the target
  is the sector itself, which is the case of the neutral part of Sx + Sz. Do NOT
  call `sectorbuild._apply_terms` with `inside=None` there, which returns only
  the entries that leave
  (`test_audit_2026_12_30_spectra.py::test_moments_of_an_operator_with_a_neutral_part_in_a_sector`,
  `::test_lowest_levels_of_an_operator_with_a_neutral_part_with_loss`).
- `sxt_to_skomega` checks the total time as TD and TDZ do
  (`short_series_error`), against the highest peak of the whole map and once
  per call; do NOT warn per momentum
  (`test_audit_2026_12_25_review_dyn.py::test_a_map_from_a_short_time_is_warned`).
- A round of a default TASK call is cut at `QUICK_STEPS` = 0.4 of the Lanczos
  steps only when that lets the next round fit, and the last space always runs
  a converged Lanczos; do NOT return a short round, and do NOT count its curve
  as a change (`test_task_two_rounds.py`).
- An operator that changes the charge in `evolution_ABA` leaves the sector on a
  copy of the chain (`sectorpair.without_sector`, or the doubled chain at T>0),
  and h has to conserve the sector, else ValueError
  (`test_holes_2026_12_25_dyn.py::test_local_quench_that_leaves_the_sector`).
- A list of operators in `evolve_and_measure` and `evolution_ABA` runs the
  session loop one step at a time and measures the unnormalized state between
  the steps; the GSE and CBE expansions stay in the first steps of the whole
  run and are not repeated at every call
  (`test_holes_2026_12_25_dyn.py::test_several_operators_along_one_evolution`).
- `get_dynamical_correlator(manifold=True)` finds the ground level on a copy of
  the chain, so a state from `set_gs` does not enter, and it needs an
  orthonormal basis: overlaps warn, and a degenerate level of a non-Hermitian H
  raises
  (`test_holes_2026_12_25_dyn.py::test_average_over_a_degenerate_ground_level`).
- A call that averages over the ground level (`manifold=True`) takes every
  other average it needs over the same members, `groundlevel.members`: the
  elastic line of one member left `get_spinflip` 33% of the peak off on a
  doublet. On a `Spinon_Chain` these members are those of P H P
  (`Spinon_Chain._level_chain`), while `get_gs_manifold()` stays that of H,
  since `fidelity.py` takes its other levels from H
  (`test_audit_2026_12_25_review_two.py`).
- The resolvent sweeps of a low-rank start (all bonds below min(16, maxdim), a
  term of H that skips a site) run until every site is reached, and
  `cvmexplicit._settled` reads the first value that stands still. Do NOT stop
  them on the change alone, since the confined solution is stationary too, and
  do NOT read the last sweep, since a rank-2 solution can leave again
  (`test_audit_2026_12_25_nreaders.py::test_an_added_electron_reaches_the_other_end`).

## The rules in full

- **KPM broadening is calibrated.** Every KPM route goes through
  `algebra/kpm.py::polynomials_for_broadening`, which solves the Jackson
  kernel's resolution relation so that `delta` is the broadening it is
  everywhere else (FWHM `2*delta` at the band centre); the DMRG routes
  reconstruct from exactly those n moments, the ED route uses the DMRG
  rescaling so the two share the same `x` at the same physical energy (on
  the bandwidth-centred window only: under `kpm_energy_truncate`,
  `mode="ED"` raises), `kpm_n_scale` defaults to 1 and must be a positive
  integer, and
  every backend raises once a moment exceeds 1.5 times the exact bound
  `||vi|| ||vj||`. Two residuals are documented rather than removed: the
  width tightens as `sqrt(1-x^2)` away from the band centre (0.70 of the
  requested width for an intensive excitation of a long chain), and the
  Jackson line peaks about 1.5x higher than a Lorentzian of equal FWHM.
  `get_distribution()`'s own KPM path is deliberately not on the
  calibration (`test_audit_2026_09_24_kpm.py`, `test_audit_2026_09_24b_kpm.py`).
- **`kpmmaxm` follows `maxm` exactly, and the truncation is checked.**
  `kpmmaxm=None`, the default, is the chain's `maxm` at the call
  (`kpmdmrg.kpm_bond_dimension`, read by `kpmdmrg`, `nonhermitian/kpm.py`
  and `mpsjulialive/dynamics.py`); it was 50 whatever `maxm`, then at least
  50, and the author dropped the floor on 2026-12-06. The vectors
  T_n(H)A|GS> carry more entanglement than the ground state, so the
  accelerated recursion of an autocorrelator on v3 and `"python"` reads
  each moment twice, as <vi|a_k> and by the doubling formula, and warns
  naming `kpmmaxm` when the two differ by more than `KPM_DOUBLING_TOL` =
  1e-3 of mu_0 (`kpm_doubling_gap`). Measured on d22 for <Sz_c Sz_c> at
  delta=0.1 on XX and Heisenberg chains of 16 to 40 sites, `maxm` 10 to
  64 on both backends (error = max |S - S_ref| over the peak, S_ref at
  `kpmmaxm` 256 at 16 sites and XX 24, 128 beyond): every cell above
  0.5% warned (the smallest warned error 0.51%), every cell without the
  warning was at most 0.20% off, and the error is 0.6 to 5 times the
  gap. At the old default `maxm=30` (v3) the error was 0.5 to 1.5% at 16
  sites and 2.5 to 18% at 24 to 40 sites, always warned; at the default
  `maxm=64` since 2026-12-06 it is 0.2 to 2.2% from 24 to 40 sites,
  warned above 0.5%. Do NOT put a floor back, and
  do NOT loosen the tolerance to quiet a test. `julia_live` has the same
  check since 2026-12-15 (`kpm.jl` returns the direct overlaps, Python
  computes the gap). The energy-filtered route reads the gap since
  2026-12-19, with its own tolerance (below). Open: v2, the non-Hermitian
  KPM and a cross correlator have no such check
  (`test_audit_2026_12_06_size.py`). The sum of two MPS on `julia_live` is
  the direct sum compressed by SVD (`summps`), never ITensorMPS's
  density-matrix `add`, which truncates relative to the weight of the two
  terms and not of the sum (a cancellation below the cutoff came back
  orthogonal to the answer, `test_julia_live_mpo_algebra.py::
  test_julia_sum_truncates_relative_to_the_sum`): with it the KPM curve of a 24-site Heisenberg chain
  at maxm=64 was 1.1e-2 of the peak off against 2.1e-3 on v3, and 2.7e-3
  with the SVD sum (`docs/numerical_changes.md`, 2026-12-15). `get_distribution` and
  `get_distribution_moments` take `kpm_bond_dimension` too and read the
  gap (`general_kpm_moments_cpp_ext`). Before, they read `maxm` and never
  the gap, and were silent at 0.57% of the peak on 64 sites of the
  critical Ising chain with a gap 13 times the tolerance. Their delta stays off the
  calibration, as above (`test_audit_2026_12_10_kpm_session.py`).
  With the sketched step (2026-12-17) the recursion on v3 at `kpmmaxm=2`
  no longer closes on one delta, and its gap is 0.8 in place of 1e-14, so
  the doubling check itself warns there. The test of the first-moment check
  therefore pins `compress_method="deterministic"` on v3; no tolerance was
  changed.
- **The first two moments are checked against the exact ones.** A
  truncation can close the recursion on the moments of one delta,
  mu_k = mu_0 T_k(mu_1/mu_0), where the doubling identity holds exactly:
  on v3 at `kpmmaxm` 2 and 3 on 10-site XX and Heisenberg chains the gap
  was 1e-14 with the spectrum 1.5 to 1.95 of its peak off ED. So every
  KPM route on v3 and `"python"` (`kpm_energy_truncate` too since
  2026-12-19, on the unfiltered t_0 and t_1 applied as the route applies
  them) compares
  mu_0 and mu_1 of the recursion with those of the vectors applied with
  nothing truncated and the MPO bracket of the expanded operator
  (`kpmdmrg.check_kpm_first_moments`, `correlator_first_moments`), and
  warns naming `kpmmaxm` above `KPM_DOUBLING_TOL` of ||vi|| ||vj||. It also
  covers the cross correlators and `kpm_accelerate=False`, which have no
  doubling gap, but only for an error that reaches the first two
  moments. `julia_live` has it too since 2026-12-15
  (`kpm.jl::kpm_first_moments_exact`). Do NOT put a floor on `kpmmaxm` instead
  (`test_audit_2026_12_10_kpm_session.py`).
- **The energy-filtered KPM filters every vector and checks itself**
  (2026-12-19, `kpmwindow.py`,
  `docs/known_issue_kpm_energy_truncation_window.md`). The route filters
  every Chebyshev vector by a local Krylov projection, t_0 = B|GS>, t_1
  and the bra A^dagger|GS> of a cross pair included, before it gives a
  moment or feeds the recursion (`_kpm_filter_start` on `"python"`,
  `Chain::kpm_filtered` on v3), the bra by the same filter so that a pair
  and its adjoint are read the same way. Up to 2026-12-19 the filter
  started at t_2, so mu_0 and mu_1 kept the weight outside the window and
  the doubling formula carried it into every moment, a line at the window
  edges with an exact projector too: on a 4-site Heisenberg chain with a
  decoupled spin in a field of 20, where the local filter is exact and
  the window leaves 1.1% of the weight out, the curve was 6.7% to 11%
  (accelerated) and 2.3% to 3.6% (full) of the peak off ED on its window,
  and it is ED to 1e-12 now. Do NOT go back to unfiltered t_0 and t_1.
  The local filter is not a projector: when the window `kpm_scale` sets
  is too small it removes weight inside the window too, the moments stay
  below their bound, and the curve comes back wrong. On the 6-site
  Heisenberg chain, <Sz_0 Sz_0> at delta=0.1, it is 0.4% to 0.8% off ED on
  its own window at kpm_scale 0.7, 3% at 0.65, 9% at 0.6 and 36% to 38%
  at 0.45, the same as before the fix of t_0 and t_1, with the largest
  error at the window edges; on 14 sites at 0.45, where 4e-6 of the
  weight lies outside, 0.4% (J1-J2) and 1.5% to 2.6% (Heisenberg) at
  maxm=32, and 2.7% and 3.5% on v3 at maxm=128, where no bond is cut:
  the remaining error is the local Krylov projection itself. Three readings, none of which changes
  the curve, with the numbers kept as `chain.kpm_window_certificate`
  (set by a filtered call, and set to None at the start of every
  correlator and distribution call of the chain, DMRG and ED:
  `get_dynamical_correlator`, `get_dynamical_correlator_moments`,
  `get_distribution`, `get_distribution_moments`, through
  `kpmwindow.clear_certificate`). (1) The first
  two moments of the unfiltered t_0 and t_1, applied at `kpmmaxm` and
  `kpmcutoff`, against the exact brackets, the `kpmmaxm` check of every
  route. (2) What the filter did: |<t0'|t0> - mu_0| and
  |<t0'|H'|t0> - mu_1| with the route's own filtered moments, relative to
  ||t0|| ||t0'||, and for a cross pair the norm it removes from each
  vector; for an exact projector the first is the weight outside the
  window, which the curve misses, so it warns then too. These warn above
  `KPM_WINDOW_WEIGHT_TOL` = 1e-4. The vectors are applied as in the
  route, by density matrices for t_1 (a sketched t_1 moved the first
  moment by up to 2.1e-5 on v3 at 14 sites), at `kpmmaxm` and
  `kpmcutoff`: at cutoff 0 v3 keeps bonds of 12
  where at most 2 carry weight, and its filter removed 5e-4 to 1.2e-3 of
  B|GS> at 0.7, where the route's own vector loses 1.4e-5. (3) The
  doubling gap of the accelerated recursion, zero for an exact projector
  now (1e-14 on the decoupled chain, 2.7e-2 to 6.5e-2 before the fix),
  warns above `KPM_WINDOW_GAP_TOL` = 1.5e-2: the local filter has an error
  of its own, and a healthy 6-site curve has a gap of 3.7e-3 to 4.1e-3 at
  delta=0.2, 8.8e-3 to 1.8e-2 at 0.1 and 2.8e-2 to 3.6e-2 at 0.05, over
  20 to 80 starts on v3. The two tolerances are the author's pick of
  2026-12-19; at 3e-2 and 1e-3 curves 3.5% off on 14 sites stayed
  silent, at 1.5e-2 and 3e-4 curves 2.9% off, and a gap tolerance scaled
  with the number of moments left 5.5% silent. The warning is a RuntimeWarning that says which reading
  fired (`fired` in the certificate), and names `kpm_scale` first when
  the weight readings fire and `kpmmaxm` first when the gap fires alone,
  where a larger window cannot help (10-site J1-J2 at kpm_scale 0.85 and
  1.0, the filter removing 1e-14, 2.2% to 96% off at kpmmaxm 4 to 12).
  Measured with the fix on both
  backends, on that chain at delta 0.05, 0.1 and 0.2, the 10-site J1-J2
  chain at J2=0.3, a 10-site t-t'-V chain, the cross pair (Sz_0, Sz_1)
  and the 14-site chains at maxm 16 to 128 (611 runs and starts): the
  largest silent error is 1.7%, and the only silent curves above 2% are
  on the full recursion where kpmmaxm cuts the later vectors. The
  14-site J1-J2 chain at maxm=32 on v3 (0.5% to 2.9% over 7 runs, the
  larger errors at the window edges) warns through the weight removed,
  1.2e-4 to 2.3e-4; at a weight tolerance of 3e-4 (the pick before) its
  two runs at 2.9% were silent. The check warns on some curves 0.1% to 1%
  off (t-t'-V at 0.4 and 0.45, J1-J2 at 0.5 and 0.6, the 6-site chain at
  0.8); 1e-4 newly warns on 10 of 290 runs within 1%. The error of the
  filter is not monotonic in `kpm_scale` (0.6%, 2.9%, 0.9% and 4e-6 at
  0.7, 0.75, 0.8 and 0.85); the 2.9% at 0.75 warns through the gap
  (1.8e-2). At the default 0.7 the 6-site chain is silent at delta=0.2,
  warns in at least 2 of 80 v3 starts at delta=0.1 (0.4% to 0.75% off)
  and never on `"python"`, and warns in every start at delta=0.05 (1.0%
  to 1.2% off). Raising `kpm_truncate_dK` does not help (21% at
  0.6 with dK=30 and 10 sweeps). The full recursion and a cross pair have
  only readings (1) and (2): 1.7% off silent at 0.75, and 11% off at
  `kpmmaxm=8` where they see nothing. Compare a filtered curve with ED on
  its own window, not with the untruncated curve: the kernel width
  differs between the two windows, and an exact filter is 9% to 47% of
  the peak away from the untruncated curve at 0.7. These numbers are of three
  sweeps with density matrices. With the filter of 2026-12-25 (one sweep, the
  sketch) the largest silent error is 1.9% over 528 runs on 6 and 10 sites,
  against 2.6% for the old one on that grid. Do NOT judge the
  filtered gap at 1e-3, which warns on every healthy 6-site run, and do
  NOT read the filter of a vector applied at cutoff 0
  (`test_kpm_energy_window_check.py`).
- **The `kpm_energy_truncate` flag holds for its own KPM call.**
  `kpmdmrg` pushes it to the session before the call and pushes False in
  a `finally`. The "python" session reads the flag in `_takes_sketch` for
  every later operation, and `kpmsector`'s `general_kpm` does not push
  it, so a flag left on sent every later sketched operation to the
  deterministic route, ten times slower, and ran a later KPM of a charged
  pair in a sector energy-truncated and without its doubling check:
  0.56, 2.7e-2 and 2.1e-3 of the peak off ED at `kpmmaxm` 5, 8 and 12,
  silent, where a fresh chain warns (10-site t-V chain at Nf = 5,
  2026-12-18b hunt, `test_audit_2026_12_18b_session.py`).
- **`submode="TD"`/`"TDZ"` return the two-sided transform** written in
  terms of forward runs only, `(F[(A,B)] + conj(F[(B^dagger,A^dagger)]))/2`
  (`timedependent.lehmann_density_from_one_sided`), collapsing to `Re F`
  exactly when `canonical.is_dagger_pair` proves `A = B^dagger`; it refuses
  rather than guesses for a name with no known adjoint. Taking `np.real`
  instead measured worse than leaving the transform whole. The Fourier sum
  is evaluated at each requested frequency, not interpolated off an FFT
  grid; `sxt_to_skomega`, the infinite-chain `S(k,omega)` reduction, and
  the two short-window direct callers stay on the FFT stage, and
  `sxt_to_skomega` on the raw transform, since it never sees the pair
  (`test_audit_2026_09_24_realtime.py`).
- **Real-time evolution on `"python"`** (`tdvp._lanczos_expm_multiply`)
  stops on `|coeff|*beta_k*|c_k| < 1e-10` relative to the result (since
  2026-12-23; relative to the start before, which a constant in H or an
  imaginary time spoils, `test_audit_2026_12_23_pytdvp.py`), with
  sub-stepping when `niter` runs out; the host loop and the device path
  share one test, `_krylov_verdict`, and return their basis rather than a
  vector, so the sub-stepping above them cannot drift between the two. Keep
  it that way if either changes. Every `evolve_and_measure_*` loop on every
  backend restores the input norm `norm0` after each step, and
  `gse.global_subspace_expand` normalizes each Krylov vector
  (`test_pyitensor_time_evolution_review.py`). A non-Hermitian MPO takes
  `tdvp._arnoldi_expm_multiply` instead, chosen in `tdvp_step` by
  `mpsalgebra.mpo_is_hermitian(H)` and never by `dt` (METTS and TDZ pass an
  imaginary `dt` with a Hermitian H); the Lanczos route was 3.6e-3 off on a
  non-Hermitian H, since it drops `Im<q|A|q>` and the projections its
  reorthogonalization removes (`test_nh_time_evolution.py`). `TDVP_GSE` stops growing the
  bond dimension after `tdvp_gse_sweeps` steps, so a growing-entanglement
  quench saturates; recorded, not changed.
- **The global subspace expansion returns the same state, through exact
  isometries, on both backends** (`pyitensor/gse.py`, and v3's
  `gse_add_basis` in `chain_session.h`, dmrgpy's own copy of the
  vendored `addBasis()`, which is no longer called). The new directions
  are eigenvectors of the companions' density matrix projected onto the
  complement of the state's basis, truncated relative to the trace of
  that projected matrix. Near an eigenstate the matrix is rounding noise,
  its eigenvectors mix the old basis in, and they were kept: A A^dagger
  0.3 to 0.6 off the identity, bonds of 24 where the first bond holds 2,
  1-F up to 0.14, and `TDVP_GSE` at the defaults up to 1.2e-1 off ED,
  above 1e-2 in 4 or 5 of 8 runs, on a 6-site spin-1 ground state under
  its own H (v3), 3e-6
  to 1e-4 in every run at 8 sites of spin 1/2. A METTS sample of a ring
  started polarized along x, with a weak 1e-4 Sz_0 on top, came out 1-F
  = 0.14 to 1.0 off exp(-H/2T)|p>. Now three things hold, the same in
  both: no eigenvalue at or below 100 eps times the norm of the
  UNPROJECTED matrix is kept (`_new_direction_count`,
  `gse_new_direction_count`); the kept block is projected out of the old
  basis twice, and replaced by its left singular vectors above 1/2 when
  it is then not orthonormal to 1e-12; and a certificate, 1-F above
  1e-12 or an enlarged tensor off an isometry by more than 1e-10, returns
  the input unexpanded with an `ExpansionWarning` naming the route
  ("python" warns inside the expansion, v3 counts in
  `take_gse_rejections()` and `gse.warn_session_rejections` warns after
  `TDVP_GSE`, CLIK-MPS and METTS). Do NOT drop the floor, the second
  projection or the certificate. Do NOT move the cutoff to the trace of
  the unprojected matrix either: measured, it drops weak genuine
  directions in an ordinary quench, and one-site TDVP then depends on
  rounding (the units test of `test_pyitensor_time_evolution_review.py`
  1.8e-6 off for 1e-8, the v3 left-edge test of
  `test_audit_2026_09_24c_realtime.py` 1.04e-5 for 1e-5). The genuine
  directions of a converged ground state, 1e-15 to 3e-11 of the norm,
  are kept, so its edge bonds can grow past the left space, up to
  `krylov_order` times it; that growth is exact
  (`test_audit_2026_12_10_gse.py`).
- **A `"python"` TDVP step reuses its environments** (2026-12-06,
  `tdvp.REUSE_ENVIRONMENTS`): the right-to-left half-sweep takes the left
  environments of the left-to-right one, and the loops of `chain.py` hand
  the right environments of one step to the next in a dict they own
  (`env_cache`). The stored ones are used only when the tensors of sites
  2..n and of H are the same objects, which the dict holds, so a freed id
  cannot fool it. The loops only rescale site 1 between steps; a loop that
  touches another site just recomputes. The host Krylov loop works in
  place (`tdvp.HOST_IN_PLACE`). Both are the same numbers bit for bit.
  The two-site split of a Hermitian sweep takes the thin SVD with no Gram
  attempt (`tdvp.SPLIT_GRAM_HERMITIAN = False`), which moves results by
  rounding; the non-Hermitian sweeps keep the Gram route, so
  `test_lindblad.py` is untouched. The Hermitian sweeps take the
  in-place matvec plan (`tdvp.IN_PLACE_HERMITIAN`, the author's pick of
  2026-12-06): 1.05x to 1.10x, results moved by rounding; the Lindbladian
  keeps the transposing plan bit for bit (`test_tdvp_reuse.py`,
  `test_matvec_vector_in_place.py`).
- **`mode="ED"` real-time routes are `expm_multiply`** (`"TD"` of a
  Hermitian H is one Chebyshev series since 2026-12-23), start from the
  cached ground state when called without `wf=`, and
  `evolve_and_measure`/`evolution_ABA` raise on an unknown keyword on DMRG,
  take `h=` on ED and default to `nt=1000` on both
  (`test_audit_2026_09_24c_realtime.py`).
- **TASK's error bar is two numbers, not one.** The two-site variance of
  a pole does not see the part of `B|GS>` outside the one-site tangent
  space, which is dropped before the recursion starts: zero for a sum of
  one-site operators and for a fermion operator on a state of definite
  parity, up to all of the weight for `C_i` on a parity mixture (a
  degenerate Majorana pair) at truncated `maxm`. `taskdmrg.get_poles`
  returns it as `missing_weight` and warns above 1e-6 of the weight
  (`test_audit_2026_10_task.py`).

- **TASK checks its poles against the broadening.**
  `taskdmrg.dynamical_correlator` computes the two-site variance of the
  heaviest pole of every line (poles within 0.1 delta) that reaches more
  than `POLE_SHARE` = 1e-2 of the largest line on `es`, and warns once
  (`TaskPoleWarning`) when one has sqrt(variance) > delta;
  `get_stm_spectrum` and `zaverage` collect the findings and warn once
  per call. Measured against ED on 12 and 14 sites of a Kondo chain,
  points reached only by poles below one delta are off by at most 3e-3
  of the peak, and by up to 4e-2 between 1 and 1.5 delta. Do NOT compute
  every variance by default (+150 to +214% of the call at 12 and 14
  sites), and do NOT check an int `pad_bonds`, which inflates the
  variance (`test_task_pole_variance_warning.py`).
- **TASK grows its tangent space by rounds with Ritz feeds** (2026-12-19,
  the author's picks on `docs/task_sketched_expansion_plan.md`).
  `expand_rounds="auto"` (`task.expansion_rounds`) runs the first round
  of `expand_bonds` as before, then a Lanczos of `nkry` steps, and feeds
  the next round also with P^{2perp} H|alpha> of the `RITZ_FEEDS` = 8
  Ritz vectors whose lines reach highest on `es`, the two-site part of
  their residuals. It stops when the curve on `es` moves by less than
  `EXPAND_TOL` = 1e-2 of its peak between two rounds, when a round adds
  nothing, at `EXPAND_MAX_ROUNDS` = 8, or before a round whose largest
  space is above `MAX_PADDED_DIMENSION`; the last Lanczos is the result,
  and `info["rounds"]` the certificate. A `TaskRoundsWarning` names
  `expand_bonds` and `cutoff=0` when the change is still above the
  tolerance at the cap. The integer rounds feed B|GS> and H b only, and
  stall once those are inside the space: on 12 sites of the J1-J2 chain
  (J2 = 0.3, the middle S^z, delta = 0.1) at maxm = 8 they stop at 0.14 of
  the peak off ED after 4 or 8 rounds (2103 to 2267 of 4095 states),
  and the auto rounds reach 8.4e-4 to 9.4e-4, the error of the state
  itself, at 3071 to 3839 states. On 24 sites (v3, `expand_bonds=16`,
  `nkry=100`, d22, against an exact Lanczos of 2^24 states) plain TASK is
  0.12, 8.9e-2 and 4.6e-2 off at maxm 16, 32 and 64, two integer rounds
  8.6e-2, 7.1e-2 and 3.3e-2, and the auto rounds 7.7e-3, 3.3e-3 and
  5.8e-3 after 6, 6 and 4 rounds, in 200, 291 and 163 s; `cutoff=0` gives
  2.3e-2, 1.4e-2 and 6.6e-3 at maxm 96, 128 and 192 in 57, 160 and 345 s
  (the ground state included). The change between the last two rounds
  was 0.76 to 1.44 times the error of the round before, and the curve
  returned is better than both. It is not an error bound, and it does
  not see the state: on the interleaved Hubbard chain of 12 sites at
  maxm = 16 (U = 2) the rounds end with a change of 3e-5 to 8e-3 and the
  curve stays 3e-2 to 6e-2 off, the error of the exact spectrum of B on
  that state. Before the guard below the rounds made such a call silent:
  on that chain at maxm = 8 on v3 the auto call was 0.217 off with no
  warning, in three solves out of three, where the plain call warns.
  **The guard on the state** (`task.state_guard`, 2026-12-19, asked for
  before the merge). The exact spectrum of B on the truncated state is
  read against its energy E = <H>, above E0 by dE, and every line moves
  by about dE: the error of that floor was 0.7 to 1.0 times dE/delta on
  the Hubbard chain and 1.5 to 2.6 times on J1-J2. dE = sigma^2/Delta,
  sigma^2 = <H^2> - <H>^2 the energy variance of the whole state and
  Delta the energy of the excitations mixed into it, and both are
  extensive: from 12 to 16 sites at fixed maxm the variance and the
  floor grew together (16.4 and 15 times on Hubbard at maxm 32, 1.7 and
  1.6 at maxm 8). So the guard is NOT normalized per site. It is also
  not sigma^2/delta^2: at fixed state the floor falls as delta^-0.6 to
  delta^-0.8 from delta 0.05 to 0.4, as dE/delta does where the lines
  are sharper than delta, so sigma^2/delta^2 has to be set at 5e-2 to
  miss nothing and then warns on 44 of 163 good curves. The guard reads
  sigma^2 exactly, by two layers of the MPO on the site arrays
  (`task.state_variance`, any backend and device, the dense value to
  1e-6 in the test, JAX to 1.4e-14), takes the spread of the returned
  poles (their standard deviation weighted by |weight|, `pole_spread`,
  at least delta) as a stand-in for Delta, and warns when state_error =
  sigma^2/(delta * spread) is above `STATE_TOL` = 2e-2. Measured over
  244 cells (J1-J2 at J2 = 0.3 and the interleaved Hubbard chain at U =
  2 and 8, 12 and 16 sites, maxm 4 to 32, delta 0.05, 0.1, 0.2 and 0.4,
  both backends, the floor from the exact spectrum of B on each state),
  the floor was 0.1 to 0.7 times state_error, every floor above 1e-2 of
  the peak had state_error above 0.0245 (the closest: 1.15e-2 at 0.0245
  and 1.02e-2 at 0.028), so at 2e-2 no floor above 1e-2 is silent (the
  largest silent floor 9.8e-3; at 0.7 times state_error a floor of
  1.4e-2 could be), and 19 of the 163 curves below 1e-2 warn. Per site,
  sigma^2/(N delta^2), the best threshold warns on 42 of 163. Carrying
  the plain TaskPoleWarning over when the rounds moved the curve by less
  than a share of the plain error cannot work, even with the exact plain
  error: the silent auto curves above 1e-2 had moved by 0.49 to 2.9
  times it, the good ones by 0.9 to 1.0 (any share misses 32 or more, or
  warns on 51 or more). On 24 sites of J1-J2 (delta 0.1, v3, against the
  exact Lanczos of 2^24 states) the auto call is 4.1e-3 off at maxm 8
  with state_error 0.019, silent, and 1.1e-2 and 8.2e-3 off at maxm 5
  and 6 with 0.040 and 0.033, warned (the rounds also stopped at their
  cap there); error over state_error was 0.44, 0.21, 0.20 and 0.21 at
  12, 16, 20 and 24 sites at maxm 8. Beyond that the tangent space holds
  a smaller part of the Hilbert space, the shift of every line by dE may
  not appear in it, and the guard may warn where the curve is right, not
  measured: on 100 sites of Hubbard at maxm 128 and cutoff 0, sigma^2 =
  1.7e-3 gives about 0.02 at delta 0.1 and 0.04 at 0.05. The variance
  costs N chi^3 D^2 d: 0.02 to 8 s up to 40 sites at maxm 128 (D = 8),
  40 s at 100 sites, and on a chain with couplings to the sixth
  neighbour (D = 20, 40 sites) 11 s at maxm 64 and 75 s at maxm 128,
  against 8 and 60 s for the sketched residual of the sessions and 11
  and 77 s for the ground state itself; the rounds cost far more. The
  spread is a stand-in, not the energy of the error: a spectrum of B in
  two bands far apart would make it large and the guard lenient, which
  was not measured. The text of the warning is
  `info["rounds"]["warning"]`, a curve that a conserved charge forbids is
  not warned (`vanishing`, below), and `get_stm_spectrum` collects the
  checks with the rounds (`worst_rounds`) and warns once. **The Krylov
  check of the rounds** (`task.krylov_change`, the same day). When a
  round adds nothing the change between rounds is 0 and certifies
  nothing, and in a tangent space that holds the Hilbert space of a
  short chain the two-site variance of a pole is 0, so a Lanczos of nkry
  steps that had not converged the curve was silent: on the 12-site
  Hubbard chain at U = 8 on "python" (delta 0.05 and 0.1, nkry = 100) 5
  of 30 calls were 1.2e-2 to 4.5e-2 off with the state guard silent, and
  nkry = 300 brings them to the floor (1.4e-3 to 1.5e-3).
  `krylov_change` compares the curve of the first `KRYLOV_FRACTION` =
  0.9 of the steps with that of all of them, at no cost (the leading
  block of the tridiagonal matrix rebuilt from the Ritz pairs), and the
  rounds warn naming nkry above `EXPAND_TOL`. On those 5 calls it was
  1.1e-2 to 4.8e-2, 0.9 to 1.1 times the error, and over 100 calls
  (J1-J2 and Hubbard at U = 2 and 8, 12 and 16 sites, delta 0.05 and
  0.1, both backends) it flagged 10 of the 61 curves below 1e-2 that the
  state guard leaves silent, each 1.6e-3 to 6.9e-3 off with a floor 3 to
  2000 times lower, a Krylov error too; the first half of the steps
  flags 47 of them. Do NOT read the change of a round that added nothing
  as a certificate. **The stop follows k** (`EXPAND_FULL_BONDS` = 16,
  after the review of the merge). A round adds at most k directions per
  bond and moves the curve by about what they can, so one tolerance
  certified bad curves at small k: 16-site J1-J2 at maxm 16 ended
  converged 0.088 and 0.042 off ED at k = 1 and 2, 16-site Hubbard at
  maxm 32 1.1e-2 to 1.7e-2 at k = 1, 2, 4. Replayed on 27 runs of every
  round (12 and 16 sites, J1-J2 and Hubbard, k = 1 to 16, both backends),
  the tolerance times min(1, k/16) certified no curve above max(1e-2,
  twice the best round), against 5 for one tolerance, 3 for two changes
  in a row and 2 for sqrt(k/16), and warned at the cap on 3 runs within
  1e-2; k = 16 is unchanged. On the real code the J1-J2 case warns at
  k = 1, 2, 4 (0.054, 0.039, 3.2e-3) and k = 16 ends 1.7e-4, converged.
  Do NOT go back to one tolerance for every k. **The vanishing rule**
  (`taskdmrg.forbidden_by_symmetry`, `VANISHING_CURVE`): a curve at most
  1e-4 of scale/(pi delta) whose pair a conserved charge forbids is
  marked `vanishing` and not warned, and its certificate is left as it
  is; a weak pair that no charge forbids keeps every warning
  (`test_a_pair_the_symmetry_forbids_is_not_warned`).
  `TaskPoleWarning` reads the two-site
  variance in an auto call as in a plain one, with its own cure text
  (`LOOSE_POLE_CURE_ROUNDS`): the spread of a heavy pole does not follow
  the error in an expanded space, and on 24 sites 3 to 4 lines stay
  flagged after converged rounds (11 to 24 plain). The plain cure text
  names the rounds and says that they do not remove an error of the
  state. `get_stm_spectrum` collects the rounds of its four correlators
  (`collect_loose_poles`, `worst_rounds`) and warns once, with the cure
  text of the rounds for its loose poles. The routes with no
  curve of one correlator (`session_spectrum`, `zaverage.stm_poles`,
  `zaverage_stm_spectrum`) refuse "auto"; `get_poles` takes it with
  `es=` and `delta=`. On a device the padded kernels are built again
  after every round (`TangentSpace.repad`); on JAX's CPU device the curve
  is the unpadded one to the bit. Do NOT feed every round with the Ritz
  vectors when `expand_rounds` is an int (old calls do not move), and do
  NOT read the change of the rounds as the error of the curve
  (`test_task_ritz_rounds.py`).
- **`submode="CVM_explicit"` is the direct solve of the resolvent** on
  v3 and `"python"` (`cvmexplicit.py`, `docs/development.md` 4.14):
  (z - H) y = B|GS> by two-site sweeps at `cvm_maxm`, with B|GS> applied
  exactly, one solve for a Hermitian H and an adjoint pair, or for a pair
  of a real model by complex conjugation (`conjugation_symmetry`, with the
  stop kept on the complex G), a stop on the change of the weight, and
  an error estimate of 100 times the discarded weight of the last sweep.
  Do NOT go back to a stop on the residual of the vector: it returned the
  right-hand side, so a weight of exactly 0, and the residual is 0.36 of
  |b| where the weight is right to 0.9%. The
  variational route (`cvm_solver="variational"`) is a lower bound that
  converges slowly in `cvm_maxm` near a pole, since its functional needs
  the energy variance below eta^2; it is kept as a check, not as the
  working route (`test_direct_correction_vector.py`).
  Its keywords are checked before any solve, the same on both backends:
  `delta` > 0, `inverse_nsweeps` and `cvm_maxm` integers >= 1, and
  `cvm_solver` "direct", "cg" or "variational"
  (`test_audit_2026_12_06_resolvent.py`).
- **`submode="CVM"` is the same direct solve by default** (2026-12-23). The
  conjugate gradient solves the squared equation, and where `maxm` cuts
  its vectors it does not converge: on 12 sites at `maxm=30`, for the pair
  on one site next to the centre, it was 1.1 of the peak off ED, with a
  warning, and the direct sweeps 9.4e-6. At
  full bond on 10 sites the two agree and the direct one took 0.23 s
  against 7.21 s. The accuracy of the default is set by `cvm_maxm`,
  `cvm_weight_tol` and `inverse_nsweeps`. Do NOT fuse the apply and the
  sum of the conjugate gradient into one truncation: it then ran to 1000
  iterations at the truncated bond. A real H with a real B|GS> runs it in
  float64 on `"python"` (`cvm.REAL_CG`)
  (`test_audit_2026_12_23_resolvent.py`).
- **The time step resolves the lines of B|GS>, not the band of H.** A
  line at frequency w needs dt*w below pi, or it is folded into the window
  with no warning. At J = 30 the fixed `dt=0.1` gave a curve 0.92 of the
  peak off, and it is 1.2e-3 off now. The reach is the cube root of the
  norm of (H-E0)^3 B|GS> over the norm of B|GS>, with the elastic part
  taken out. That part is elastic only for an eigenstate of H: for a state set
  with `set_gs()` or `wf0=` the reach is the larger of the value of the whole
  B|psi> and that of its part orthogonal to |psi>. Do NOT take the elastic
  part out alone: for a density wave and B = N_0 the reach was 0, and TDZ was
  527 times the peak off
  (`test_audit_2026_12_25_spectra.py::test_charge_response_of_a_set_charge_density_wave`).
  And dt*reach stays at or below `REACH_PHASE` = 1. The norm of H
  grows with the length
  of the chain and the lines of a local operator do not, so a bound by the
  norm would cost steps for nothing. A given `dt` warns above
  `REACH_WARN` = 1.5 over the reach. Open: `REACH_PHASE` was measured on
  one truncated chain only (`test_audit_2026_12_23_spectral2.py`).
- **The angle of `"TDZ"` is min(0.1, x*omega0/reach)**, omega0 = 2pi/T
  with T the total time and x = (factorial(n)/24)^(1/n) at order n
  (`tdz._default_alpha0`). At a fixed angle the series diverges on the high
  lines once T is long: the error at delta = 0.1, 0.05 and 0.025 was
  2.9e-3, 1.4e-2 and 1.0e-1 of the peak, and it is 2.7e-3, 2.6e-3 and
  2.2e-3 now. The size of the last order against the curve is checked at
  `LAST_ORDER_TOL` = 3e-2 (`test_audit_2026_12_23_spectral2.py`).
- **`submode="CVMimag"` continues inputs solved to 1e-10**, by the same
  sweeps (`cvm.CONTINUATION_TOL`), for any pair: a pair that is not proven
  adjoint takes the second continuation of TD/TDZ. Do NOT feed it BiCGSTAB
  at `cvm_tol`: inputs 5e-6 off gave 0.38 to 0.61 of the peak against
  0.04 to 0.06. It has two certificates, each warned above 0.1 of the
  peak. The spread is the MEDIAN leave-one-out move of the curve; the
  largest move flags a spurious pole, not the error. The bias is the
  distance to the continuation through the main grid and a second grid
  of 20 points at `cvm.CHECK_HEIGHT` = 20 delta, main grid first, which
  doubles the solves. The spread cannot see the bias of the grid at 40
  delta: with exact inputs an 8-site Heisenberg chain at delta=0.1 is
  0.16 of the peak off with a spread of 0.013. Over 140 runs of the
  sweeps on 6 to 8 sites the bias was above 0.1 on all 77 curves more
  than 0.1 off and below it on 61 of the 63 others. Do NOT drop the bias for the
  spread alone, and do NOT take the second grid alone (it missed curves
  where the main grid lacks the points for the poles) or the lower half
  of the main grid (0.02 on a curve 0.155 off). The returned curve stays
  the one of the main grid, whose height is the author's open pick
  (`test_audit_2026_12_06_resolvent.py`,
  `test_audit_2026_12_06b_cvmimag.py`).
- **`CVM_explicit` warm-starts only from a certified neighbour**, on
  `"python"` (`resolvent.certified`) and v3 (`resolvent_certified`), and
  redoes from B|GS> a warm solve that ends uncertified. Do NOT warm-start
  from any neighbour: where `cvm_maxm` is short (20 sites, maxm 30,
  omega 1.6 to 2.5) the warm start moved the weight by 3e-3 to 3e-2, above
  a tenth of `cvm_weight_tol`, and saved no time
  (`test_resolvent_krylov_basis.py`).
- **The drift of the biorthogonal evolution is a check, not an error
  bound.** eps = |<L|R>/<psi0|psi0> - 1| of
  `evolve_and_measure_biorthogonal` is conserved by the exact evolution,
  but the ratio O_LR amplifies a truncation error by about 1/beta, beta =
  |<L|R>| for unit states. On the 6-site non-normal XY chain the error
  relative to max|O_LR| was 8 to 15 times eps while beta stayed above
  1e-4 and up to 110 times eps below 1e-5, never above 3e-4 of
  max|O_LR| while silent. The warning stays on eps alone (`EPS_WARN`):
  do NOT warn on eps/min(beta), which fires on runs that agree with the
  exact evolution (2026-12-10 audit, `docs/biorthogonal_tdvp_plan.md`).
- **A two-site start built inside a route takes a global subspace
  expansion when a term of H skips a site** (2026-12-18b audit). A
  two-site update sees a term only through the two sites it updates. On
  `Spinful_Fermionic_Chain` the up and down orbitals sit on interleaved
  spinless sites, so every hopping skips a site, b = Cdag_0|GS> is an
  eigenstate of n_0 of an end orbital, and no sweep and no two-site TDVP
  step ever opens its first bond: <n_0> stayed 1. The spectral function
  of the end orbital was 0.54 of its peak off on a 4-site Hubbard chain
  and 0.78 on 6 sites, silently, on v3 and `"python"`, through
  `CVM_explicit`, `CVMimag`, `get_gr`, TD (TDVP, AUTO and TDVP_CBE) and
  TDZ; `applyinverse` by the sweep returned <b|x> 0.76 and 1.24 off with
  a residual warning; `evolve_and_measure` with TDVP_CBE on `"python"`
  stayed at its start, 0.17 and 0.20 off. The rule is the METTS one of
  `.claude/rules/thermal.md` and the `evolve_and_measure` TDVP fix of
  2026-12-13 (`timedependent._evolve_with_start_expansion`), extended to
  every route that builds its own start: one expansion of Krylov order
  `mettsvev.GSE_ORDER` = 3 at `START_GSE_CUTOFF` = 1e-8, never the
  chain's cutoff, once before the sweeps of a cold resolvent or linear
  solve, and before each of the first `START_GSE_STEPS` = 2 steps of an
  evolution (the "python" two-site loop drops its cached environments
  after each). Where it sits matters. It comes after the truncating
  canonicalization of the start (`y.position(1, cutoff, maxdim)` in
  `resolvent_solve` on both backends) and after `_strip_bond_padding`
  (the `"python"` CBE loops), since both remove the zero-weight
  directions the expansion adds; an expansion made by a wrapper before
  the call was removed that way, which is why the CBE loops of both
  sessions and TDZ expand inside. The gate is two tests, read off the
  terms and the bond dimensions, the same on both backends
  (`pyitensor/chain.py`'s `_start_takes_expansion`, v3's
  `start_takes_expansion` and `bonds_below_full`, `tdz._start_expansion_steps`):
  max(site) - min(site) > 1 in a term ("Id" left out), and a bond of the
  start below min(cap, the local space on either side). A
  nearest-neighbour chain never takes it: on an 8-site t-V chain and an
  8-site XXZ chain, `"python"` with the expansion patched to raise gives
  every route bit for bit; v3 moved at its own run-to-run spread (1e-13
  on TD, 1e-11 on `CVM_explicit`). The bond test is True for the middle
  orbital too (k=4 of 12 orbitals at `maxm` 64, since Cdag_k fixes n_k
  and halves the bond next to it), so the middle orbitals move, at 1e-7
  of the peak and below and toward ED. It depends on the size, on `maxm`
  and on whether b was compressed. After the fix the end orbital is 1e-10
  (`CVM_explicit`), 3e-7 (TD), 1e-6 to 4e-6 (TD with TDVP_CBE, the
  one-site integrator's own error at dt=0.1) and 2.6e-5 (TDZ, the
  contour) off on 6 sites, `get_gr` 1e-11 off on 4 sites, and CVMimag
  0.08 to 0.10, with its own ill-conditioning warning. A refused
  expansion warns (`"python"` inside the expansion, v3 through
  `take_gse_rejections()` read by `gse.warn_session_rejections` after
  each route). On v3 the expansion used to be cut back to `maxm` by two
  `position()` sweeps, whose SVD replaces the zero-weight Krylov
  directions by an arbitrary completion.
  On 8 sites at `maxm` 64 the v3 TD of the end orbital kept its old
  value (y = 0.1806 where `"python"` and v3 `CVM_explicit` give 0.1734).
  Now `gse_add_basis` caps each bond at `maxm` inside the sweep: v3 TD 0.173454, TDZ 0.173333, TD with
  TDVP_CBE 0.173472 there, and on 6 orbitals at `maxm` 32 TD 2.2e-2 to
  2.2e-4 and TDZ 1.8e-2 to 2.4e-2 (once 0.84) to 2.7e-3 off ED, the
  `"python"` values. Do NOT truncate the expanded state by a sweep. Do
  NOT move the expansion before the
  canonicalization or the strip, do NOT expand on a nearest-neighbour
  chain, and do NOT fall back to the chain's cutoff
  (`test_audit_2026_12_18b_start.py`).
- **The public evolutions go on expanding after two steps** (2026-12-23,
  `timedependent.StartExpansion`: `evolve_and_measure`, both states of the
  biorthogonal evolution, `evolve_imaginary_time`). One expansion reaches
  two applications of H, and no two-site step carries one more particle
  over a bond than the channels of the state allow. With 4 states a bond
  can still have a closed channel, that of two electrons of one spin. With
  a rule of 4 states the imaginary time of two product states of a Hubbard
  chain ended 0.21 and 0.15 off ED on both backends. With 16 states and the
  early expansions it ends 2e-14 and 1.5e-7 off, the same as expanding
  before every step. On six long-range chains the biorthogonal evolution
  was 2.9e-4 to 1.1e-3 off without the expansions, and is at most 4.2e-9
  off with them, equal on v3 and `"python"`. The bonds are looked at again
  each time that the time, in units of one over the largest coefficient of
  H, has grown by 0.2 (`START_REACH_PHASE`), and before every step in
  imaginary time. Since 2026-12-25 the split evolution, TDZ and the one-run
  quench of TD do the same (`StartExpansion.due`, `_quench_expanding`).
  Still with two expansions only, which is open: METTS. The one-site loops of
  `evolve_and_measure` on v3 and `"python"` and the real-time loops of
  `julia_live` follow the rule since 2026-12-26 (`start_rule` in `tdvp.jl`)
  (`test_audit_2026_12_23_evol12.py`).
  Two things keep an expansion from doing nothing in silence. It uses
  H - <H> (`timedependent.expansion_operator`), since with a constant of 1e4
  in H the new directions of H|psi> fall below its cutoff (`"python"`, and
  `TDVP_CBE` on v3). And
  a padded bond counts as closed, since its width does not show its rank. Do
  NOT expand with the bare H
  (`test_audit_2026_12_23_last13.py::test_a_constant_does_not_freeze_an_evolution`,
  `::test_a_particle_travels_along_padded_bonds`).
