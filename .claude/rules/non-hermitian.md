---
paths:
  - "src/dmrgpy/nhdmrg.py"
  - "src/dmrgpy/nhlevels.py"
  - "src/dmrgpy/nonhermitian/**"
  - "src/dmrgpy/pyitensor/nhdmrg.py"
  - "src/dmrgpy/mpsjulialive/nhdmrg.py"
  - "src/dmrgpy/mpsjulialive/nhdmrg.jl"
  - "src/dmrgpy/algebra/algebra.py"
  - "tests/test_audit_*nh*.py"
  - "tests/test_nh_*.py"
  - "src/dmrgpy/lindblad.py"
  - "tests/test_audit_2026_12_13_lindblad.py"
  - "tests/test_audit_2026_12_23_nonherm.py"
  - "tests/test_audit_2026_12_23_hunt5a.py"
  - "tests/test_audit_2026_12_23_hunt5b.py"
  - "tests/test_audit_2026_12_23_lindblad10.py"
  - "tests/test_audit_2026_12_23_levels17.py"
  - "src/dmrgpy/algebra/kpm.py"
  - "src/dmrgpy/algebra/arpacktk.py"
  - "src/dmrgpy/algebra/arnolditk.py"
  - "tests/test_audit_2026_12_23_keys21.py"
  - "src/dmrgpy/cliksession.py"
  - "src/dmrgpy/pyitensor/clik.py"
  - "tests/test_audit_2026_12_25_nh.py"
  - "tests/test_audit_2026_12_25_review_imp.py"
  - "tests/test_holes_2026_12_25_infnh.py"
  - "tests/test_audit_2026_12_25_burst.py"
  - "src/dmrgpy/nhpencil.py"
  - "src/dmrgpy/sectorpair.py"
  - "src/dmrgpy/edtk/nhthermal.py"
  - "tests/test_holes_2026_12_27_nonherm.py"
---

# Non-Hermitian Hamiltonians

These are durable rules the hole hunts left, with the mechanism and the
numbers, each first in one line and then in full. Each rule names the test
that pins it. Do not undo one without reading its finding in
`docs/audit_*.md` first. The file loads when `nhdmrg.py`, `nhlevels.py`,
`pyitensor/nhdmrg.py` or a file under `nonhermitian/` is read or edited. The
Ritz tie window is in `.claude/rules/thresholds.md`.

## The rules in one line

Each durable rule of the hole hunts in one line, with the test that
pins it. The rules in full, with the mechanism and the numbers, are
below.

- A pair that leaves the conserved sector asks `sectorpair.hermitian_beyond`, not
  `is_hermitian`, whether H is Hermitian: a two-body loss is zero in the sector of
  one particle and acts in the one that C^dag reaches
  (`test_holes_2026_12_27_nonherm.py::test_loss_that_acts_only_in_the_sector_the_pair_reaches`).
- `get_gr` of a non-Hermitian H has the left state as its bra, handed to
  `resolvent_correlator` as one state with an extra spin 1/2
  (`fermionchain._paired_chain`). Do NOT take the bra from the right state, and
  do NOT leave out A^dagger for i = j. The identity with [(z - T)^-1]_ij holds
  between any left and right eigenvector of one level, so it does not show a
  wrong level, and the interacting case is the test of that
  (`test_holes_thermal_nh_2026_12_24.py::test_green_function_with_loss_and_interactions`).
- NH-DMRG sweeps the transposed left state, H^T|wl> = E|wl>, on v2, v3 and
  `"python"`; do not go back to the adjoint left state
  (`test_audit_2026_11_15_nh.py`).
- A certified pair of NH-DMRG can sit in a wrong block of a charge that H
  conserves and the sector does not fix, with a residual of zero. There
  `nhdmrg` compares `NH_BLOCK_STARTS` = 4 certified pairs and takes the smallest
  real part; do NOT stop at the first one, which missed in 4 of 59 chains
  (`test_audit_2026_12_23_levels17.py::test_non_hermitian_ground_state_of_two_unconnected_groups`).
- `nhdmrg_generalized` solves again from a cold start at the lambda of its
  certified pair, until no lower real part comes out: a pair of a wrong charge
  has a residual of zero. Do NOT drop this solve, and do NOT read it as a proof
  where A does not commute with H
  (`test_audit_2026_12_23_keys21.py::test_lowest_generalized_eigenvalue_of_a_lossy_chain`).
- Where A does not commute with H a higher pair of the pencil can hold the
  iteration over lambda. `nhpencil.lower_pair` then looks for a lower level by
  the imaginary time of A^-1 H, one linear solve for each Cayley step. Do NOT take
  more starts at a fixed lambda in its place: they rest at the same pair
  (`test_holes_2026_12_27_nonherm.py::test_lowest_level_with_a_metric_that_does_not_commute`).
  It follows the lowest Ritz values first; do NOT sort them by reach alone, since
  high ones that have not converged then take every place.
  The lowest eigenvalue of A is solved before; do NOT trust the starts of NH-DMRG or
  the evolution to see a singular A
  (`::test_a_metric_that_is_not_positive_is_refused`).
- The thermal correlator of a non-Hermitian H has the left states as bras, with
  the weights e^{-E_n/T}/Z, as `vev(T=)`. Do NOT write it with the conjugates of
  the right states, which breaks the sum rule
  (`test_holes_2026_12_27_nonherm.py::test_thermal_spectra`).
- Every second one of these starts has 90 percent of its weight on the lowest
  product state of one block (`nhdmrg._free_charge`, `plans=` of the session),
  since one random start missed a polarized block in 4 (v3) and 7 (`"python"`)
  of 20 draws. Do NOT put all blocks into one start with random weights: v3 then
  missed in 12 of 20 (`test_audit_2026_12_23_keys21.py::test_polarized_ground_state_of_a_lossy_chain`).
- The vectors of the non-Hermitian KPM are projected into their sector on
  `"python"`, as those of the Hermitian one (`pyitensor.md`); `E_max` bounds H in
  the sector only
  (`test_audit_2026_12_23_keys21.py::test_nh_kpm_of_bosons_in_a_sector`).
- `evolve_and_measure` under a non-Hermitian H keeps the norm of its start on
  every route, ED and `tevol_method="MPO"` included
  (`test_audit_2026_12_23_keys21.py::test_average_along_a_no_jump_trajectory`).
- A non-Hermitian `gs_energy()` on DMRG is imaginary time first
  (`nh_gs_method`, `nhlevels.py`), with its pair checked by the certificate
  of `nhdmrg()` (`test_audit_2026_11_21_nh.py`, `test_nh_levels.py`).
- The steps of that route are half-sweeps with the shift at the complex
  <H> and no step longer than `nhlevels.DT_MAX`, or than 18 over the bound
  of the distance of two levels in Im (`_im_spread`), and a lower Ritz value that
  did not converge is followed (`_resolve_low`), with its residual measured
  against the largest coefficient of H and not the unit of the certificate
  (`test_implicit_evolver.py::test_real_chain_with_hoppings_of_opposite_sign`).
  Do NOT shift at Re <H>
  alone, and do NOT lengthen the steps: levels far apart in Im are then not
  told apart, and a higher one passes the certificate
  (`test_implicit_evolver.py::test_lowest_level_far_in_im_of_the_next_one`,
  `::test_level_of_a_chain_with_strong_loss`).
- Under a charge penalty the grid begins at the full scale of H and ends at that
  of the terms that move something (`nhlevels._grid`, `_unit`), and the
  certificate counts the penalty at most as ten times those terms
  (`nhdmrg._certificate_scale`). Do NOT begin at the moving scale: a step
  dt P >> 1 only turns the sign of a level and damps nothing, nor what a
  truncation at `EARLY_DIM` puts back after the first steps
  (`test_holes_2026_12_28_core.py::test_nonhermitian_penalty`).
  Every relative residual of `nhlevels.py` takes that capped scale (`_size`),
  `_unit` keeps the imaginary part of a large diagonal term, since the last
  steps have to follow the losses, and the arithmetic of the route truncates at
  the cutoff of the sweeps (`_at_sweep_cutoff`)
  (`::test_nonhermitian_levels_under_a_moderate_penalty`).
  The tie window of the Ritz values of `get_excited` leaves the penalty out of
  their spread (`nhlevels._tie_window` with H): one Ritz value at 1e6 made
  levels 2 units apart a tie, in the order of Im E
  (`::test_order_of_the_nonhermitian_levels_under_a_penalty`).
- A space of fewer than n+2 states is diagonalized in all of its product states
  (`excited._whole_space`), since no Arnoldi search fits in it
  (`test_holes_2026_12_28_core.py::test_nonhermitian_levels_of_a_small_space`).
- `_resolve_low` follows also a value below the pick that shows up only while
  another level is refined, once, and a certified pair of NH-DMRG that lies above
  the imaginary-time value is not taken before that route ran again from new
  starts (`nhlevels._lower_pair`). A residual of zero does not say that the level
  is the lowest: 1 run in 150 of the chain above gave a higher one, silently
  (`test_implicit_evolver.py::test_level_of_nh_dmrg_above_the_imaginary_time_one`).
- In a conserved sector `gs_energy()` takes the same route, with the states
  kept in the sector by the charge labels of their bonds on `"python"`
  (`implicitevol.Evolver(grading=)`) and by the QN blocks on v3. Do NOT take it
  when H conserves a further charge (`nhlevels.available`): one start need not
  hold the block of the lowest level, and nothing shows it
  (`test_implicit_evolver.py::test_steps_in_a_sector_keep_it`,
  `test_audit_2026_12_23_levels17.py::test_non_hermitian_ground_state_of_two_unconnected_groups`).
- The left state of an H with H^T != H is the inverse iteration under
  H^dagger from psir itself, whose overlap with it cannot vanish; the
  evolution from conj(psir) is the fallback
  (`test_implicit_evolver.py::test_left_state_by_inverse_iteration`).
- ED orders a non-Hermitian spectrum by real part first
  (`algebra.eigen_order`), and takes the left state by its eigenvalue
  (`test_audit_2026_11_21_nh.py`).
- The steady state of a Lindblad chain is the member of the zero set that
  carries a trace, warned when not unique (`test_audit_2026_12_13_lindblad.py`).
- `"python"` NH-DMRG holds a sector by grading (masked local solves, a
  block-wise isometry), not by the charge penalty; when both routes miss
  the certificate the pair of smaller backward error is kept, and EX on
  ED takes its left states by eigenvalue (`test_audit_2026_12_06_nh.py`;
  the pair of smaller backward error in the full suite only).
- When H^T = H is proven (`canonical.is_complex_symmetric`) the left state
  of the imaginary-time route is conj(psir), never an evolution under
  H^dagger; the proof is one-sided, so not proven evolves
  (`test_multioperator_canonical.py`, `test_nh_levels.py`).
- The certificate of a non-Hermitian pair that is stored and warned on is
  its exact residual (`nhdmrg.measure_exact`); the residual of truncated
  MPS arithmetic decides only the retries and the route. Do NOT store or
  warn on the truncated one, and do NOT route by the exact one
  (`test_audit_2026_12_18b_nhcert.py`).
- Half of the vectors give all moments of the non-Hermitian KPM when H^T = H
  and the left vector is the conjugate of the right one (`nhkpm.doubled`). Do
  NOT take it for any other pair
  (`test_nhkpm_recursion.py::test_spectrum_against_ed`).
- The GMRES of the non-Hermitian resolvent makes its cycles longer when they
  stop to gain. Do NOT go back to a fixed restart: it stood still for a
  frequency inside the levels, and spectra were up to 50 percent off
  (`test_nh_resolvent_sweeps.py`).
- The non-Hermitian KPM returns the density per area of the complex plane,
  with integral <psi_L|A B|psi_R>, through the factor 2/(pi E_max^2) of
  `kpm.spec_from_moments_nh`; E_max sets the resolution only. Do NOT drop
  the factor to match NHKPM.jl, which leaves it out: the weight was 39.4
  and 157.8 at E_max = 10 and 20 for 0.25
  (`test_audit_2026_12_23_nonherm.py::test_nh_kpm_is_a_density_in_the_complex_plane`).
- On ED a non-Hermitian correlator measures a state given with wf0= or
  `set_gs()` from its own complex <x|H|x>, and the non-Hermitian KPM
  refuses it, as on DMRG; do NOT take the real part of that energy
  (`test_audit_2026_12_23_nonherm.py::test_ed_correlator_measures_the_given_state`,
  `::test_ed_nh_kpm_refuses_a_state_with_no_left_partner`). That KPM keeps
  H and H^dagger sparse (`::test_nh_kpm_sparse_dagger_is_the_dense_one`).
- The small projected eigenproblems go through `algebra/smalleig.py`, which
  solves again after a failed LAPACK iteration and refuses NaN by name:
  `np.linalg.eigh` does not look for NaN, and answers with "Eigenvalues did not
  converge" (`test_arpacktk_iram.py::test_small_eigenproblem_after_a_failed_iteration`).
- Ritz levels closer than their residuals are separated one by one before
  the lowest is taken (`nhlevels._refine`), since the Ritz value of their
  mixture can lie below both; do NOT take the smallest Ritz value of such a
  group, which gave the upper level in 3 of 48 solves on v3. A lower level
  that did not converge gives a RuntimeWarning
  (`test_audit_2026_12_23_hunt5b.py::test_levels_closer_than_their_residual_are_separated`).
- The first guess of the time step of the Lindblad spectrum follows the
  terms that relax the populations (`lindblad.rate_unit`): a term diagonal
  on its sites (a dephasing jump, a field along z, an Ising coupling)
  counts with 1/10 of its size, and at full size only when nothing moves
  the state. Do NOT count it at full size otherwise, and do NOT fix the
  step to a number
  (`test_audit_2026_12_23_hunt5a.py::test_lindblad_spectrum_follows_the_units`,
  `test_audit_2026_12_23_lindblad10.py::test_a_strong_dephasing_does_not_shorten_the_step`,
  `::test_strong_fields_do_not_shorten_the_step`).
- The steady state of a Lindblad chain on DMRG is certified by |lambda_0|
  over the slowest decay rate found (`lindblad.steady_certificate`,
  `STEADY_TOL` = 1e-3), with one repetition at a longer step when the step
  is the default, and a `SteadyStateWarning` when the ratio of the result
  is still above it. A given `dt` is only judged. The slowest rate is
  taken over every mode above the zero set, and `identity_weight` covers a
  steady state close to the identity; do NOT take the rates above
  |lambda_0| only, and do NOT judge by nk*dt times the gap
  (`test_audit_2026_12_23_lindblad10.py::test_a_steady_state_that_is_not_reached_is_warned`,
  `::test_near_the_identity_lambda_0_is_second_order_in_the_error`).
- The gap of a Lindblad chain is judged by the residual of its mode, which
  `get_spectrum` computes for the first `RESIDUAL_LEVELS` = 6 levels by
  default (`_check_gap`, `GAP_TOL`, `GapWarning`); do NOT judge it by the
  change with the number of snapshots, which can be 1e-4 of the residual.
  A small residual does not prove that no slower mode was missed
  (`test_lindblad.py::test_a_wrong_gap_warns`).
- The Arnoldi search of `get_excited_states` makes every linear combination
  of its basis in one sum (`arpacktk._combination`), and a state it leaves
  above 1e-6 takes steps of the resolvent at its own energy
  (`excited._polish`). Do NOT read the accuracy at a small maxm off the
  search alone, and do NOT polish the n lowest states only when it is rough: a
  level of the lowest n was then among the others, or between them, and it was
  skipped
  (`test_nh_excited_states_repair.py::test_states_at_a_bond_dimension_that_truncates_the_krylov_space`
  on v3, its `"python"` case in the full suite only,
  `::test_no_level_is_skipped_at_a_small_bond_dimension`).
- The recursive generalized Arnoldi search deflates in the inner product
  of M, with <s|M|s> = 1; do NOT normalize <s|s> = 1 there, which returned
  one level three times for 0.01*M
  (`test_audit_2026_12_23_nonherm.py::test_generalized_levels_do_not_depend_on_the_scale_of_m`).
- `mpsarnoldi` returns <wf|H|wf> of the H it was given in every mode, so a
  shift goes into its operator only
  (`test_audit_2026_12_23_nonherm.py::test_mpsarnoldi_returns_the_energy_of_the_given_operator`).
- A new boson or spin operator name needs its transpose in
  `lindblad._TRANSPOSE` or `lindblad._SYMMETRIC`
  (`test_audit_2026_12_23_models.py::test_lindbladian_of_the_quadratures`).
- A product start of the CLIK route needs the global subspace expansion
  wherever it is evolved: in the probe of the angle (`clik.probe_alpha_max`,
  `expand=True`) and before every sub-step of the first `_GSE_STEPS` snapshots,
  not once per snapshot. A step whose error does not fall with the number of
  sub-steps means a space that is too small, not an unstable step
  (`test_audit_2026_12_25_nh.py::test_gap_of_a_seeded_lindbladian_in_a_staggered_field`,
  `::test_seeded_lindbladian_with_hopping_jumps`).
- The sparse ED search for the slow modes of a Lindbladian filters with exp(T
  L) (`lindblad._sparse_modes`) and not with shift-invert, which misses a slow
  mode that turns fast. It needs the dense fallback (`ED_DENSE`): with weak
  rates every mode is slow and the filter does not separate them
  (`test_audit_2026_12_25_nh.py::test_sparse_lindbladian_is_the_dense_one`).
- The sparse Lindblad spectrum sorts the zero modes with a trace first inside
  each block and between the blocks (`lindblad._slow_first`). Do NOT cut a
  block by the real part alone
  (`test_audit_2026_12_25_review_imp.py::test_steady_state_next_to_spins_without_decay`).
- On the doubled chain of `lindblad.py` a bond of the chain is a coupling of
  second neighbors, so the evolution of a density matrix needs a subspace
  expansion before every TDVP step. With one before each dt alone the averages
  were 2e-3 off at a trace right to 3e-7, so the trace does not certify the
  step
  (`test_holes_2026_12_25_infnh.py::test_free_fermions_with_loss_from_a_density_wave`,
  on `"python"` in the full suite only).
- `E_max` of the non-Hermitian KPM bounds the norm of z-H and not the largest
  |E|. The moments may grow as the order squared, since they are derivatives of
  the Chebyshev polynomials; do NOT bound them by the norms of the two states
  alone (`nonhermitian/kpm.py::check_moments`,
  `test_audit_2026_12_25_burst.py::test_nhkpm_refuses_a_diverging_expansion`).
- The default `E_max` is `nonhermitian/kpm.py::norm_bound`, the same on every
  backend (but in a sector of one state, where DMRG takes the sum of the terms),
  since the curve depends on it through the kernel. A call with no
  submode, and one of `nonhermitian/dynamics.py::HERMITIAN_ONLY`, takes the
  resolvent with a warning. Do NOT serve them by the real-time integral, which
  diverges once a level is more than delta away from E_0 in Im
  (`test_holes_2026_12_28_spectra.py::test_non_hermitian_kpm_at_its_own_bound`,
  `::test_correlator_with_loss_under_every_name`).
- The start |wf><wf| of `Lindblad_Chain.evolve_and_measure` needs the square of
  the bond dimension of wf. What `maxm` cuts of it is `start_error`, read from
  the norm before the normalization, and it warns: neither the trace nor the
  test of the step sees that cut
  (`test_audit_2026_12_25_burst.py::test_a_cut_density_matrix_warns`).

- The lowest eigenvalue of the metric of a generalized problem is solved for every
  A, also one that commutes with H
  (`test_audit_2026_12_27_lead.py::test_a_metric_that_commutes_with_h_and_is_not_positive`).

## The rules in full

- **NH-DMRG sweeps the transposed left state.** Inside every v2, v3 and
  `"python"` sweep the left state is ITensorNHDMRG.jl's own,
  H^T|wl> = E|wl>, solved against the conjugate of the adjoint MPO and
  conjugated into dmrgpy's adjoint psil on the way out, and each bond is
  solved by a Krylov-Schur restart that keeps 3/5 of the Ritz vectors;
  `restarts` counts thick restarts. With the adjoint left state the
  shared isometry has to hold r and conj(r) of a complex-symmetric H, and
  on the 10-site PT-symmetric XX chain every attempt stopped at a
  non-eigenpair, Re E up to 0.03 below the spectrum
  (`test_audit_2026_11_15_nh.py`).
- **The `"python"` NH-DMRG holds a sector by grading, not by the
  penalty.** In a conserved sector `Chain.nhdmrg` and
  `nhdmrg_generalized` start from a graded state and `_nhdmrg_one_sweep`
  keeps the pair graded: both local Krylov solves are masked to the
  entries allowed by the link and site charges, and the shared isometry
  is diagonalized block by block with labelled links
  (`_block_eigh_truncate`). Without it the rounding outside the sector
  grew in the eigen-solve and the sweep returned another sector's level,
  an exact eigenpair the certificate passed (0.86 off at 6 sites, Nf=2).
  The charge penalty in its place failed on a conjugate-pair sector level
  (0 of 25 certified at 10 sites, Nf=4). Both states are then checked in
  the sector, and a failure is a redrawn attempt
  (`test_audit_2026_12_06_nh.py`).
- **A non-Hermitian `gs_energy()` on DMRG is imaginary time first.**
  `nh_gs_method` (a setting, in `method_key`) defaults to
  `"imaginary_time"`: `nhlevels.py` on v3 and `"python"`
  (in a sector where H conserves no further charge), its pair checked by `nhdmrg()`'s own certificate and stored by
  `nhdmrg.store_nh_pair`; a failed check runs `nhdmrg()` and keeps its
  pair if it passes, and otherwise the pair of smaller backward error
  (`nhdmrg.backward_error`, the residual per unit norm, with kappa in
  `_nh_last_backward`), never the smaller certificate, which carries
  sqrt(kappa) and kept a stalled pair 0.43 to 0.71 below the spectrum of
  the 10-site Hatano-Nelson chain at t_r/t_l = 0.05; a raised route and every other backend go to
  `gs_energy_nhdmrg`; `mode="ED"` is untouched. The pair taken is the
  smallest real part among the accepted Ritz pairs below the certificate's
  tolerance, and only a tie inside the Ritz tie window goes by residual
  (`test_audit_2026_11_21_nh.py`). Its
  grid is in units of the largest coefficient off the identity, since an
  offset as the unit leaves nothing projected. `get_nh_levels()` returns
  the accepted Ritz pairs (`test_nh_levels.py`).
- **EX on ED takes its left states by eigenvalue.** `dcex._true_left_states`
  passes to `pair_left_right` every eigenvector of H^dagger whose conjugate
  value lies in the tie window of a kept level (all of them below
  `algebra.maxsize`; above it the ARPACK search is widened until its values
  pass the real part of the cut), and raises naming `nex` when the measured
  left residual or L^dag R = 1 fails. The n+6 lowest states of H^dagger in
  `eigen_order` reversed the order inside a set of levels with one real
  part, which raised at some cuts and returned wrong residues silently at
  others (0.134 off a peak of 0.120 on the 6-site PT chain at nex=33).
  `_biorthogonal_coefficients` tests the singular values of G^(+1/2) M
  against 1/KAPPA_MAX, never the formed product M^dag G^+ M, whose rounding
  let a rank-deficient group through (`test_audit_2026_12_06_nh.py`).
- **The certificate is the exact residual; the truncated one routes.**
  max(||H r - E r||, ||H^dag l - E* l||)/(c + |E - e_id|) formed with
  MPS products and sums truncated at maxm and cutoff reads low where
  maxm limits the pair, 2.5 to 21 times on the Heisenberg chain with
  0.3i Sz_0, and pairs passed with no warning at a true residual of 1.6
  to 14 times tol (12 to 24 sites; 8.6 times at 8 sites and maxm=8,
  where it read 7.8e-5 against 8.6e-4). So `nhdmrg()`,
  `nhdmrg_generalized()` and `nhlevels.gs_energy_imaginary_time` measure
  the pair they return once more with nothing truncated
  (`nhdmrg.measure_exact`, `mpsalgebra.residual_norm_untruncated` with
  the chain passed explicitly; the generalized one applies H - lambda A
  once, against b = 0). That number is `_nh_last_residual`, the backward
  errors of the choice between two failing pairs, `_gs_unconverged` and
  the warning, which names maxm with its value, and says the bond
  dimension is the cause when the truncated one passed. On v3 and
  `"python"` the session may form it as the norm of a random sketch, low
  by less than 1%, so a test compares it with the dense residual at 2%.
  The truncated number keeps the retry break of `nhdmrg()` and the route
  choice of the imaginary-time route, including whether NH-DMRG's pair is
  taken after a failed imaginary-time pair: it still tells a stall
  (~1e-1) from a converged pair, and the exact one there burned all
  ntries where maxm limits the pair (31 s against 14 s at 12 sites) and
  sent the imaginary-time route to NH-DMRG for nothing (113 to 156 s
  against 53 s at 24 sites). The extra cost is one exact residual pair
  per solve, 0.05% of a public `gs_energy()` at 12 sites and 0.3% at 24
  (v3, maxm 12 to 64). `tol=None` is 1e-4, raised to
  `nhdmrg.NH_CERT_CUTOFF_FACTOR` sqrt(cutoff) = 5 sqrt(cutoff) when that
  is larger (`nhdmrg.certificate_tol`, a cutoff above 4e-10): a pair that
  maxm does not limit keeps an exact residual of 0.7 to 1.6
  sqrt(cutoff), growing slowly with the length (10 to 30 sites, cutoff
  1e-11 to 1e-8, two models), which at cutoff 1e-8 is above 1e-4 from 20
  sites. Do NOT take the factor 30 of the excited-state check: it is ten
  times this floor, and passed a pair that maxm limits (8 sites,
  maxm=8, 8.6 times tol) with no warning from a cutoff of 1e-9. A tol the
  caller gives is used as it is, so that `tol=1e-30` still means that
  nothing passes. The floor moves the whole tolerance: the retry break,
  the route test and the Ritz choice of `ground_pair` (`cert_tol`) move
  with it, and nothing moves at the default cutoff (2026-12-18b hole
  hunt, finding 4,
  `test_audit_2026_12_18b_nhcert.py`).
- **The left state of a complex-symmetric H is conj(psir).** When
  `canonical.is_complex_symmetric(H)` proves H^T = H (K H^dagger K = H,
  with K the conjugation in the site basis and the signs of
  `_CONJUGATION_SIGN`), `nhlevels._left_state` takes conj(psir), which is
  then exactly the left eigenvector, and only a vanishing pairing
  <conj(psir)|psir> sends it to the evolution. Its residual is exactly the
  right one, so do NOT gate it on the left residual passing the
  certificate: on the PT chain at 20 sites and `maxm=32` that gate sent it
  to an evolution under H^dagger of 65 to 94 s that returned a worse pair
  (exact certificate 1.22e-3 against 9.8e-4 on v3). The proof is
  one-sided: a name with no known sign under K, or a same-site identity,
  leaves it not proven, and the route evolves as before
  (`test_multioperator_canonical.py::test_complex_symmetry_proof_agrees_with_the_dense_transpose`,
  `test_nh_levels.py`).
- **ED orders a non-Hermitian spectrum by real part first**:
  `algebra.eigen_order`, behind `sorteigen`, groups real parts at 1e-10 of
  the largest |E| and orders by Im only inside a group;
  `biorthogonal_ground_state` takes its left state by its eigenvalue, never
  by a sort of `dagger(h)` (`test_audit_2026_11_21_nh.py`).

## The steady state of a Lindblad chain (audit_2026_12_13, fifth hunt)

Every mode with lambda != 0 is traceless (<<1|L = 0), so the steady state
is normalized by its trace only when it carries one: `_steady_first` keeps
the mode of largest real part unless its trace is below STEADY_TRACE_TOL,
then takes the member of the zero set with the largest trace, and warns
when several members carry a trace (not unique, give start=) or none
does; do NOT go back to dividing the first mode by its trace unchecked,
which gave inf from an imaginary mode tied at rounding. mode="ED" refuses
start= (`tests/test_audit_2026_12_13_lindblad.py`).

Whether the evolution reached the steady state is a second question
(2026-12-23). L has an exact eigenvalue 0, so |lambda_0| is what the
evolution left of the slow modes. Over the slowest decay rate found it was
9e-6, 2.7e-3 and 0.077 on 4-site XX chains with a ZZ coupling of 0.5, 4
and 10, where `<Sz>` was 2.9e-6, 3.1e-3 and 0.24 off. The time covered
times the gap does not order the runs (3.6e-6 off at 1.7, 3.1e-3 off at
1.5). For Hermitian jumps the steady state is the identity, a left and a
right zero mode, so |lambda_0| is of second order in the error there. The
ratio is then multiplied by trace/d (`identity_weight`), d the distance of
the normalized identity to the Krylov space, at least 1e-2. On a 4-site
Ising chain with a dephasing of 10 at dt = 0.3, 7e-4 off, the plain ratio
was 3.7e-5 and the weighted one 3.7e-3, so it warns. The step rule still
depends on the spin axis: fields of 20 along x count as moving terms, and
that chain ends 3.6e-2 off with the warning after its repetition. The
check covers the steady state only, and the slow modes after it have
`res`.
