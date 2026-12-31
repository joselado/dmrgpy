---
paths:
  - "src/dmrgpy/pyitensor/**"
  - "tests/test_mpo_automaton_builder.py"
  - "tests/test_audit_*pyitensor*.py"
  - "tests/test_audit_*mpobuilder*.py"
  - "tests/test_*gpu*.py"
  - "tests/test_audit_2026_12_23_pyreal.py"
  - "tests/test_block_*.py"
  - "tests/test_sector_block_*.py"
  - "tests/test_audit_2026_12_23_pytdvp.py"
  - "tests/test_audit_2026_12_23_hunt5b.py"
  - "tests/test_audit_2026_12_23_interop9.py"
  - "tests/test_audit_2026_12_23_metts9.py"
  - "tests/test_audit_2026_12_23_small9.py"
  - "tests/test_audit_2026_12_23_cpp10.py"
  - "tests/test_audit_2026_12_23_pychain11.py"
  - "tests/test_audit_2026_12_23_sector12.py"
  - "tests/test_audit_2026_12_23_last13.py"
  - "tests/test_audit_2026_12_23_penalty15.py"
  - "tests/test_audit_2026_12_23_blocks15.py"
  - "tests/test_audit_2026_12_23_constant16.py"
  - "tests/test_audit_2026_12_23_levels18.py"
  - "tests/test_audit_2026_12_23_mpo19.py"
  - "tests/test_holes_2026_12_24.py"
  - "tests/test_audit_2026_12_27_py.py"
---

# The pure-Python backend (`pyitensor/`)

These are the notes CLAUDE.md used to carry inside its "DMRG, pure Python"
bullet; they load when a file under `pyitensor/` is read, written or
edited. What `pyitensor/` is, and where it sits in the dispatch, is still
in CLAUDE.md.

## The rules in one line

Each durable rule of the hole hunts in one line, with the test that
pins it. The rules in full, with the mechanism and the numbers, are
below.

- The two-site variances of TASK run as one stack, bounded by `batch_size`
  over d-1, and the QRs of the complements stay on the host
  (`test_task_ritz_rounds.py::test_the_two_site_variance_is_that_of_dense_vectors`).
- `site_type.matrix(name)` is indexed `[ket, bra]`, so the product A B of two
  names of one site is `matrix(B) @ matrix(A)`. In the other order `N Cdag` is
  zero, and a term of H was dropped in a sector (`sector._vanishes`,
  `blocks.sweeps_open_charges`;
  `test_mixed_nf_sector.py::test_order_of_two_operators_of_one_site_in_a_sector`).
- The implicit steps in a sector are graded inside the sweep
  (`implicit._graded_update`), and their start keeps the zero-weight
  directions of an expansion (`_graded_copy`); do NOT replace this by
  `Grading.project` after each factor, which sorts the basis by weight (so those directions go) and
  would let the truncation leak of a dense split into the same sweep
  (`test_holes_2026_12_24.py::test_imaginary_time_in_a_sector`, the Hubbard chain
  by default, spins and bosons on this backend in the full suite only).
- `"python"` DMRG mixes noise into its Lanczos starts (`_noisy_start`), on
  the first sweep of a fresh start only; do NOT remove it and do NOT widen
  it (`test_audit_2026_10_23_leads.py`). Each excited state is a fresh start
  too: without the noise in its first sweep a level in another block of a
  charge that the sector does not fix was absent in 6 of 6 solves, silently
  (`test_audit_2026_12_23_levels17.py`). That sweep takes Lanczos local solves
  too (`FRESH_SWEEP_LANCZOS`), for the same reason as a ground state; do NOT
  give it Davidson steps
  (`test_audit_2026_12_23_levels18.py::test_levels_of_groups_that_h_does_not_join`).
- The overlap penalty of the excited states has a floor, 1e-3 of the largest
  coefficient of H, on `"python"` and v3. With one energy for every state of
  a sector the bandwidth is zero, and the states came out as random vectors
  that overlap
  (`test_audit_2026_12_23_mpo19.py::test_levels_of_a_sector_with_one_energy_are_orthogonal`).
- The first sweep of a fresh plain `"python"` solve is Lanczos
  (`dmrg.FRESH_SWEEP_LANCZOS`); do NOT go back to Davidson there. On every
  session backend a plain solve that leaves a site of `fc.penalized` empty
  or doubly occupied is solved again with a `FrozenChargeWarning`
  (`test_frozen_spin_charge.py`).
- A real H from a real state is swept in float64 on `"python"`
  (`backend.real_arithmetic`, `chain._real_mpo` refuses rather than cuts),
  and the state leaves the solve complex128; a store that may receive the
  values of several arrays is `backend.zeros_for`, never a dtype taken from
  one of them (`test_python_real_arithmetic.py`). The excited states of a
  sector, the state-averaged solve, the four-point tensor, TASK and the
  conjugate gradient of CVM follow the same rule
  (`test_audit_2026_12_23_pyreal.py`, `test_audit_2026_12_23_task.py`,
  `test_audit_2026_12_23_resolvent.py::test_real_conjugate_gradient_equals_the_complex_one`).
- The KPM recursion and the band edges of a sector take a real H in float64
  too (`test_audit_2026_12_23_hunt5b.py::test_sector_kpm_in_real_arithmetic`),
  and so does its dense ground-state solve, with the penalty MPO real as
  well. The state is settled in its sector before it is made complex, so
  that the excited states find it exactly real
  (`test_audit_2026_12_23_pychain11.py::test_levels_of_a_sector_with_a_free_charge`,
  `::test_kondo_chain_over_several_starts`). VUMPS has its own check for
  float64 (`infinite-chain.md`), and METTS its own condition (`thermal.md`).
- The start of a sector solve is one sweep of block SVDs over the distinct
  right parts of its product states (`sector._compress_product_states`),
  never a direct sum of them; do NOT give it one product state twice, since
  the sweep takes them as orthonormal
  (`test_audit_2026_12_23_pychain11.py::test_the_start_of_a_sector_is_the_truncated_sum`,
  `::test_the_start_of_a_sector_with_padded_bonds`).
- A fresh sector solve whose H conserves a charge the sector does not fix
  takes a Lanczos first sweep (`chain.EXTRA_CHARGE_LANCZOS`). Every fresh
  sector solve is checked against the lowest product state of the sector
  (`chain.EXTRA_CHARGE_PROBE`), on both routes; do NOT read the check as a certificate of
  the block, it is one-sided (`.claude/rules/session.md`,
  `test_audit_2026_12_23_sector12.py`).
- The ids of `Index` start at a random number in each process, a forked one
  included, since an Index is pickled with its id; do NOT count from 0,
  where two legs of a loaded chain could be taken as one
  (`test_audit_2026_12_23_interop9.py::test_a_python_chain_loaded_in_another_process`).
- A test of the bond dimension against the full one counts a padded bond as
  below full (`Chain._start_takes_expansion`, `timedependent._below_full_bonds`,
  `metts._expand_real_time`)
  (`test_audit_2026_12_23_metts9.py::test_evolution_of_a_padded_start`).
- The four-point tensor computes one of each pair of conjugate entries,
  which holds only because Cdag is the adjoint of C; do NOT halve it for
  other operators (`_dagger_names`,
  `test_audit_2026_12_23_pyreal.py::test_four_point_tensor`).
- The Hermitian TDVP half sweep skips a forward and backward pair of
  exponentials at a full end of the chain, where they cancel
  (`tdvp.SKIP_FULL_ENDS`); do NOT extend it to a truncated or padded bond
  nor to a non-Hermitian generator
  (`test_audit_2026_12_23_pytdvp.py::test_skipping_the_full_ends_is_exact`).
- The factors of a term are sorted by site, with the fermionic sign, before
  terms are collected for a sector, so both orders of one hopping or
  exchange term cancel what breaks the charge
  (`pyitensor/sector.py::combine_terms`, and `mo_terms.h` on v3;
  `test_audit_2026_12_23_models.py::test_dzyaloshinskii_moriya_term_in_a_sector`,
  `::test_hopping_written_in_both_orders_in_a_sector`).
- The charge penalty of a sector follows the sum of |c| times the norms of the
  site operators (`sector.terms_scale`), never of |c| alone: N of a boson site
  with five levels has the norm 4, and the levels of such a chain left their
  sector (`test_audit_2026_12_23_penalty15.py`). A solve with it passes
  `penalty=` and takes Davidson steps, the upper band edge included: 20
  Lanczos steps left that edge 20 percent of the bandwidth short
  (`::test_upper_band_edge_of_a_boson_sector`). The edge is also bounded by
  the highest product state, since -H of an antiferromagnet is a ferromagnet
  (`::test_upper_band_edge_of_an_easy_axis_antiferromagnet`).
- The sum of H and the charge penalty of a `"python"` sector solve is the
  direct sum, never compressed (`test_audit_2026_11_15_sector.py`).
- The sweeps of `CVM_explicit` run on charge blocks (`blockresolvent.py`),
  for a non-Hermitian H too, when b has one value of a conserved charge; do NOT bound the start y as
  tightly as b (`test_block_resolvent.py`).
- The KPM recursion runs on charge blocks (`blockkpm.py`) when the vectors
  have one value of a conserved charge and the bond can reach 48; each block
  has its own number of samples, drawn again when it is too small
  (`test_block_kpm.py`). So does the non-Hermitian one, from 64 on
  (`test_nhkpm_recursion.py`).
- The late sweeps of a plain ground state run on charge blocks
  (`qndmrg.plain_sweeps`), after one dense sweep at the full `maxm`, and only
  when two-site updates can open every charge; do NOT drop that test
  (`test_block_plain_gs.py`). A first-neighbor term counts there only from
  `blocks.NEAR_SHARE` of the longer term it covers: at 1e-10 to 0.01 of it
  the energy was up to 8e-5 too high
  (`test_block_review.py::test_a_weak_first_neighbor_term_opens_no_charge`).
- A block route drops the part of a state outside its charge only when that
  part is rounding, or when what is measured cannot see it to first order
  (`blocks.blind`; the bra and the observable go with `env_cache`, and `bra=`
  in `blockresolvent.start`). Do NOT judge by its weight alone: a response
  linear in an amplitude of 1e-5 became exactly zero
  (`test_block_review.py::test_response_to_a_weak_kick`,
  `::test_correction_vector_of_a_small_part`). A route that also returns the
  state passes no observable (`keep_state`), and under a non-Hermitian H only
  a weight below `LEAK_GROWING` = 1e-13 is dropped, since it can grow against
  the rest: a ground state has 1e-15 there, so do NOT lower it to 1e-16, where
  the block step is never taken
  (`test_audit_2026_12_24_readers.py::test_returned_state_keeps_a_small_part`,
  `::test_uniform_loss_brings_out_a_small_part`).
- The correction vector skips the expansion of its start only when no term of
  H skips a site (`PlainCharges.skips`); do NOT read this off the charges
  that move, since S^- of a spin moves no N_f: 0.71 of the peak off on an
  electron coupled to spins
  (`test_block_review.py::test_correction_vector_of_an_electron_coupled_to_spins`).
- The block-sparse ground state of a `"python"` sector (`qndmrg.py`, on
  only where `qndmrg.extra_charge` finds no charge beyond the sector's)
  takes its MPO from the automaton compressed by charge blocks, never from
  `Chain.H` (`test_sector_block_guard.py`, `test_sector_block_dmrg.py`).
  The excited states of a sector take the same route behind the same guard,
  with the schedule and the stop of the dense sweep from one place,
  `dmrg._PenalizedSchedule` (`test_sector_block_excited.py`).
- A two-site TDVP step runs on charge blocks by itself, for a non-Hermitian
  H too, with no sector set, when H conserves a charge and the state has one value
  of it (`qntdvp.py`). A state that mixes charges takes the dense step, and
  so does the step after a subspace expansion (`test_block_tdvp.py`).
- The first sweeps of a fresh solve of that route mix H|psi> into the
  density matrix of each split when a term of H skips a site
  (`qndmrg.MIX_WEIGHT`); do NOT drop it, since without it the up and down
  modes of a 12-orbital Hubbard chain at (Nf, Sz) ended 0.2 to 1.5 above
  the ground state, silently
  (`test_interleaved_sz_sector.py::test_twelve_orbitals_agree_with_the_native_chain`).
- Under far larger diagonal terms the block sweep turns each new bond inside
  its charges (`_Sweeper(turn=True)`, `_link_basis`), as `_LargeTermBases` does
  without a sector: a penalty on a part of the chain is not a function of the
  charge of the sector, and the solve ended 0.02 to 0.4 too high. The dense
  sweeps of a sector (H conserves a further charge) turn theirs with
  `_LargeTermBases` (`_stops_on_moving_terms`)
  (`test_holes_2026_12_28_core.py::test_penalty_on_a_part_of_the_chain_in_a_sector`,
  `::test_levels_and_gap_under_a_penalty_of_two_equal_fillings`).
- The density-matrix apply and sum of `"python"` run on arrays with K and
  K^dag folded into one Q per site; do NOT go back to contracting them one
  at a time, and pass `right_orthogonal=` to the sum only for an input
  you built (`test_pyitensor_densitymatrix_kernels.py`).
- The `"python"` DMRG local solves and the Hermitian steps of `tdvp.py`
  take the in-place matvec, and the two-site splits of both the thin SVD;
  the non-Hermitian TDVP steps (the Lindbladian) keep the transposing plan
  and the Gram split, CBE-TDVP and the iDMRG window keep the transposing
  plan, and the default of `svd()` is unchanged. Do NOT extend either to
  non-Hermitian TDVP or to `svd()` without `test_lindblad.py` and
  `test_nrgmps.py` (`test_matvec_vector_in_place.py`,
  `test_tdvp_reuse.py`).
- A `"python"` sector ground state is projected into its sector by its
  grading before its energy is read, silently up to the loss its
  truncation explains, with a warning above it, and raises only above
  half of the weight; the leak enters at a truncated split, so another
  dense sweep brings it back (`test_audit_2026_12_10_sector_leak.py`).
- A `"python"` KPM recursion in a sector projects every Chebyshev vector
  into its sector (`chain.KPM_SECTOR_PROJECT`, `Grading.project`, which
  neither restores the norm nor refuses); do NOT drop it, since the leak
  sits outside the window and grows (`test_python_sector_kpm_leak.py`). The
  non-Hermitian recursion does the same (`non-hermitian.md`).
- The KPM recursion on a device (`kpmdevice.py`, `kpm_device.jl`) makes
  one truncation per step, times the eigh on the host and on the card, and
  asks for full float32 products; do NOT fix the place of the eigh from
  one card, and do NOT multiply outside a kernel (TF32)
  (`test_kpm_device_recursion.py`).
- KPM in a sector for a pair that changes the charge runs each channel
  in the sector it reaches, with that sector's window, on every backend
  (`kpmsector.py`, `docs/development.md` 4.8a); the default sector check
  of an operator stays for every other caller
  (`test_kpm_sector_charged.py`).
- A public call that runs a recursion of sketched applies, sums or MPO
  products carries one generator over them, seeded with 0 at its start
  (`sketchstream.py`, `Chain.begin_sketch_stream`, the same on v3); one
  operation outside such a call keeps its own generator of seed 0. Do NOT
  go back to seed 0 at every step, and do NOT make it one generator per
  session (`test_audit_2026_12_18b_sketch.py`).
- The sweeps of the variational correction vector stop by
  `ddmrg._settled`; the same rule is written in `chain_session.h` and in
  `ddmrg.jl`, so change the three together (`.claude/rules/dynamics.md`,
  `test_audit_2026_12_23_cpp10.py::test_correction_vector_stop_is_the_full_schedule`).

## A recursion of sketched operations carries one generator

A sketched apply, sum or MPO product (`compress_method`,
`docs/development.md` 4.17) draws its random product states from a
generator of seed 0 of its own, so that one call repeats. A recursion of
separate calls then reuses one draw at every step, and where `maxm` cuts
the error of the sketch is correlated from step to step. The Taylor
anneal of `Thermal_Spin_Chain` on 10 spins (J1-J2-J3 Heisenberg, 1, 0.5
and 0.25, `maxm=24`, T=0.05) ended 1.60 times (`"python"`) and 1.45 times
(v3) further from ED than the density matrices, silently; a generator
carried over the steps gave 1.05 on `"python"` and any draw that differs
from call to call 1.02 to 1.07 (2026-12-18b hole hunt). The author's pick
is one generator per public call. `Chain.begin_sketch_stream()` seeds
`_stream` with 0 and `end_sketch_stream()` drops it, with a depth count so
that a stream inside another keeps the outer one, and
`sketchstream.sketch_stream(chain)` is the context manager of the Python
layer, a no-op on a session without the methods. Inside a stream
`_apply_mpo`, `_apply_mpo_with`, `sum_mps_weighted` and `_mult_mpo` pass
`rng=self._stream` to `applyMPO`, `sketched_sum` and `sketched_product`;
outside it they pass None, which is seed 0. So a call still repeats bit
for bit, and so does a single `A*wf`. The calls that open a stream:
`thermal.anneal`, `rootndmrg._seed_basis` and each `rootn_resolvent`
(one per frequency and sign of eta, so that a value does not depend on
the grid and the -eta pass stays the conjugate of the +eta one),
`mpsalgebra.exponential_dmrg` since 2026-12-23, and the session methods
`exponential_apply` (Python no longer calls it), `quench` and
`evolve_and_measure`.
v3 opens the same in C++ (`Chain::SketchStream`), there also in the two
`TDVP_GSE` evolutions, whose expansion draws from it. Not on the stream,
on purpose: KPM, NH-KPM and the sketched BiCGSTAB carry a generator of
their own per recursion already (`_sketch_rng`, a separate attribute that
is also KPM's route flag), and the norms that certify an answer
(`implicit._residual`, the CLIK residuals) keep seed 0. Not on it, and
open: the `"python"` subspace expansion (`gse.py` takes no generator, so
`TDVP_GSE` there draws seed 0 per Krylov vector), TDZ with
`tevol_method="MPO"` (`tdz.py` calls `evolve_taylor_step` once per step),
CLIK-MPS, and a loop the user writes. Do NOT go back to seed 0 at every
step, and do NOT make the stream one generator per session that is never
seeded again: a public call would then not repeat
(`test_audit_2026_12_18b_sketch.py`).

## A new method also runs on the GPU

New `pyitensor` methods are written to run on the GPU as well, whenever
that is possible, locked by the author on 2026-10-24 ("whenever we
implement a new method, if possible, we should write it so that it also
works on the GPU", for pyitensor). The way we do this is by taking the
array namespace from `pyitensor/backend.py` (`xp = backend.xp()`, once
per function) instead of `np`, moving host data to the backend at one
entry point, bringing back only scalars and small matrices
(`backend.scalar`, `backend.to_host`), and never writing into an array
in place without `backend.setblock`/`backend.setrow`; a new method is
then checked under `backend.set_backend("jax")` against its NumPy
result. `pyitensor/task.py` is a worked example. When a step cannot run
on the device, say so in the method's docstring.

## TASK runs as kernels on a device

Since 2026-12-17 the hot steps of `task.py` run on a device as `jax.jit`
kernels through `_device_kernel` (`DEVICE_KERNELS`, on by default): the
environments, the gauge sweeps of `mixed_gauge`, `project_operator`, the
gauge of a tangent vector and of a stack, and the fused apply, with
`apply_many_flat` and `apply_h_many_flat` called by `block_krylov` and
`projected_spectrum`. Each kernel asks for "highest" matmul precision
and turns XLA's autotuner off (`kpmdevice._compiler_options`). On NumPy
`_device_kernel` returns the plain function, so the NumPy route is the
old one to the bit. Eager, the 10-orbital cluster head at maxm 128 compiled
1267 kernels in 1632 s on the A2000; jitted, 162 kernels in 125 s, with a
TASK of 20 s once compiled (`docs/new_methods/impurity_cluster_nrg/
mps_gpu_plan.md`). Do NOT go back to eager products there, and keep a
new step of the device route inside a kernel. A kernel compiles once
per shape of its inputs, and two twists of one head have bonds that
differ by a state at a few sites, so the kernels run on copies of A, B
and C whose bonds above `KERNEL_BOND_STEP` = 16 are padded with zeros to
a multiple of it (`task._Padded`); the tangent vectors are scattered
into that layout and gathered back, and the code outside sees the real
shapes. Zero padding is exact. The gauge sweeps then run on the host
(`backend.host()`). The second twist went from 140 s to 32 s, the apply
costs 3% more (0.047 s against 0.046 s at two vectors), and an
environment chain starts in the type of its arrays (`_ones_for`): a
float64 start made a float32 apply run in double, 4 times slower. Do NOT
pad before `mixed_gauge`, whose QR completes zero directions into the
tangent space (`pad_bonds` does that on purpose). A float32 TASK should
build its environments in float64 and cast them: built in float32 the
curve was 1.2e-5 of the peak off NumPy, cast 9e-7.
`test_task_gpu_backend.py` runs the padded, unpadded and eager routes
against ED (full suite only).

## TASK in single precision on a device

Since 2026-12-17 `pyitensor.backend.set_task_precision("single")` runs the
applications of P(H-E0)P of a cluster-head TASK in float32 on a device.
`nrgmps.task_poles_from_inputs` reads it and builds
`task.TangentSpace(precision="single")`, so every route through it takes
it on a device: the cluster head inline and in `finish_task`,
`nrgmps.task_poles` and the TASK of the spin route (`head_task_poles`),
each with its check (the line "no other TASK route reads the setting"
was wrong, hole hunt of 2026-12-18). NumPy and the eager route
(`DEVICE_KERNELS = False`) take "single" as "double". The inline cache
of `tip_task_poles` keys the backend and the precision of the run
(`_run_setting`), and the check of the head is `info["task_precision"]`
and counts in `converged`; do NOT put the setting into `_tip_task_key`
instead, which is also the key of the saved inputs of the deferred
route, finished on another backend (stage 1 on NumPy in double, the
finish on JAX in single, was refused that way). Only
the two stacked applications run in single (`apply_many_flat`,
`apply_h_many_flat`). The operands that do not depend on the vectors are
built in double and cast once (`_fixed_left`), the vectors are cast
inside the kernel, and the image comes back in double, where E0 is
subtracted. The gauge sweeps, the environments, the starts, e0 (the e0
guard reads it at 1e-7), the Krylov store with its two Gram-Schmidt
passes, `gauge_many`, the projected matrix and its eigh stay in double.
So the basis stays orthonormal to 3e-15, and what single precision
changes is the projected matrix, by about eps32 times the energies inside
the contraction (|E0| and the block energies), whatever the energy of
the vector. The far band of the projected matrix measures that error at
no cost (`task.far_band_rms`: the entries two blocks or more above the
diagonal, zero for an exact Hermitian application, the antisymmetric
part of the error matrix otherwise). `nrgmps._single_precision_check`
divides it by the width b lo of the narrowest line of the curve of the
Krylov stop and warns, naming `set_task_precision`, above
`SINGLE_SHARE` = 0.1 of the tolerance of the stop. With a constant added
to H, which moves E0 and not the spectrum, the estimate was 1.2 to 7.5
times the change of the curve against double on two cluster heads, and it
crosses the bound before the change does
(`test_nrgclustermps_deferred_task.py::test_the_single_precision_check_follows_the_curve`).
Do NOT put the store or its Gram-Schmidt passes in single, do NOT read the
check off ||Q^T Q - I||, which stays at double rounding whatever the
products, and do NOT loosen `TASK_TOL` for it. On the 10-orbital head at
maxm 128 the curve of the finish is 3.7e-7 of its peak off NumPy (5.7e-7
on another twist), and the finish takes 94 s cold, 30 s on another twist
and 21 s warm on the RTX A2000, against 117, 48 and 36 s in double and
180 s for NumPy on one core
(`docs/new_methods/impurity_cluster_nrg/mps_gpu_plan.md`, section 17).
`test_task_gpu_backend.py` runs it against ED and
`test_the_finish_on_jax_gives_the_numpy_curves` against NumPy, both in
the full suite only; the test of the check above runs in the default
suite, with JAX on the CPU when there is no card.

## The KPM recursion on a device

Under JAX the Chebyshev recursion is `pyitensor/kpmdevice.py`, not the one
of `chain.py`: one density-matrix pass per step over 2 H T_k - T_{k-1}.
Its Julia twin is `mpsjulialive/kpm_device.jl`, so a change of one is a
change of both. Three rules, each from a wrong number or a run that did
not end (2026-12-16, `docs/gpu_cpu_performance.md`, "KPM with one
truncation per step"):

- The place of the eigh, host or device, is timed on the machine in use.
  Do NOT fix it from the timing of one card: the A2000 takes the host, and
  a card with fast double precision may not. Test both
  (`backend.set_kpm_eigh`).
- Every product on the device is inside a kernel of `_jit`, which asks for
  `jax.default_matmul_precision("highest")`. An eager float32 product
  takes TF32 on an Ampere or newer card, with an error of 3e-4 and no
  warning. JAX on the CPU does not show it, so the single-precision tests
  must also run on a card.
- The default precision is double on every card, and the eigh is in double
  also when the products are single.

Pinned by `tests/test_kpm_device_recursion.py` and, on a card,
`tests/test_julia_live_gpu.py`.

## A state of another site set raises ValueError in the session

`Chain._check_wf_sites` refuses a state whose site indices are not those
of the session, or of the MPO it meets (`op=`): a state of another
chain, of a deepcopy, or of another conserved-sector setting. It covers
two ungraded site sets too since 2026-12-10, where a state of another
chain gave "scalar() called on a rank-24 ITensor", and every method that
takes a ket calls it; `overlap` checks the two states against each
other. v3 throws the same ValueError (`.claude/rules/cpp-backend.md`).
Since 2026-12-19 it is the backstop: the Python layer converts such a
state before it reaches the session (`mpsinterop.py`, `session.md`), with
`Chain.mps_site_set` and `mps_from_site_arrays(dense=True)`, and into a
sector by `Grading._reshape(..., uncapped=True)`, whose right sweep keeps
every Schmidt value (capped at the old bond dimension it dropped weight
inside the sector of a state of mixed charge) and reads the weight outside
directly (`last_outside`)
(`test_audit_2026_12_10_low.py::test_a_state_of_another_site_set_is_converted_or_refused`,
`tests/test_mps_interop.py`).

## The global subspace expansion keeps the state exactly

`gse.global_subspace_expand` (TDVP_GSE, CLIK-MPS, the METTS expansion)
truncates relative to the projected density matrix of the companions, as
before, but keeps no eigenvalue at or below `NOISE_FLOOR` = 100 eps times
the norm of the unprojected one, projects the kept block out of the old
basis twice (`_orthogonalize`), and certifies the answer: 1-F above
`FIDELITY_TOL` = 1e-12 or an enlarged tensor off an isometry by more than
`ISOMETRY_TOL` = 1e-10 returns the input with an `ExpansionWarning`
naming the route. Without the floor the eigenvectors of rounding noise
near an eigenstate were kept and changed the state by up to 1-F = 0.14
(2026-12-10 audit). A cutoff against the unprojected trace was measured
and is wrong: one-site TDVP then depends on rounding. v3's
`gse_add_basis` in `mpscpp3/chain_session.h` is the same construction;
change both together. The rule, with the numbers, is in
`.claude/rules/dynamics.md` (`test_audit_2026_12_10_gse.py`).

## The MPO builder

MPO construction is not one of the simplifications `"python"` takes:
`pyitensor/mpobuilder.py`'s `to_mpo` assembles the finite-state machine over the terms' partial products directly (the shape ITensor's
own `toMPO(...,{"Exact",true})` produces), O(L^2) instead of the old
O(L^4) sum-and-compress, keeping two sweeps afterwards purely to honour
`cutoff`/`maxdim`, the first exact, by QR, and only the return one
truncating (a truncating first sweep compressed any operator whose
coefficients were
all below about 2e-7 into a different one), and an operator whose largest
coefficient is below 1 is built at unit scale and scaled back, like
v2/v3's `to_mpo_unit()`. Two rules in there are load-bearing and easy to
get subtly wrong: the coefficient goes on the transition into the final
state (so terms differing only by a coefficient still share partial
states), and transitions into that state accumulate while structural
ones are assigned (two syntactically identical terms trace the same path,
so their coefficients must sum while their shared structure must not be
written twice). The old construction is kept as `_sum_of_term_mpos`, the
reference the machine is tested against in
`tests/test_mpo_automaton_builder.py`.

## DMRG mixes noise into its Lanczos starts

This is a durable rule of the hole hunts; its one line is at the top of
this file.
`pyitensor/dmrg.py`'s `_noisy_start` adds a random vector of relative
weight `noise`, from its own generator reseeded per `dmrg()` call, on the
first sweep of a fresh start only; without it a state that falls into one sector of an exact
symmetry at its first local solve stays there (two equivalent spins,
-4.470573 for -5.917370). Do NOT remove it on the grounds that the random
MPS start is enough, and do NOT widen it to more sweeps, warm starts or
the global random stream without reading finding 11's Status
(`test_audit_2026_10_23_leads.py`).

## A real Hamiltonian runs in float64

Since 2026-12-06 a ground-state solve (`Chain.gs_energy`), the excited
states, the band-edge bound (`_maximum_energy`) and the KPM recursion of
a real H from a real state run inside `backend.real_arithmetic()`, where
`backend.asarray` keeps a real array float64 instead of making it
complex. It is about twice as fast (100-site Heisenberg chain at
maxm=128: 171 s to 59 s). The operator is taken real by `chain._real_mpo`,
which REFUSES a bond whose real span is smaller than its dimension rather
than cutting it (`task.real_mpo` cuts), so no weak channel is lost; the
state is made complex128 again before it leaves the solve, so nothing
downstream ever sees a float64 array. Two rules keep it safe: only turn
real arithmetic on where every input of the sweep is real, and allocate a
store that may receive their values with `backend.zeros_for(shape,
arrays)`, never with a dtype taken from one input, since NumPy drops the
imaginary part of a complex value written into a real array. In a sector
the ground-state solve on both routes, dense and block-sparse (below), the
excited states, the band edges and the KPM recursion run a real H in float64
from a real start. The dense ground-state solve was complex until
2026-12-23, since its start had complex coefficients
(`sector.sector_mps(real=True)` now). Real starts do not miss a block of a
free charge more often. `kondo_chain(5, J=0.6, Delta=0.1)` at Sz=0 missed in
0 of 300 draws either way (105 s against 265 s), and the cold surrogate
dimer in 21 of 100 against 26 of 100 (102 s against 283 s), both before the
Lanczos first sweep of these solves.
`pyitensor.chain.REAL_ARITHMETIC = False` turns the real arithmetic off
(`tests/test_python_real_arithmetic.py`,
`tests/test_audit_2026_12_23_pychain11.py`).

## The DMRG sweep

Four things make a `"python"` ground-state sweep about 1.3x to 1.6x faster
since 2026-12-06, and each has a limit that is easy to cross.

- The Davidson basis lives in two row stores of `niter` rows, written with
  `backend.setrow`, and the Rayleigh matrix grows by one column per step
  (`_davidson_ground_state`). Allocate the stores with `zeros_for`, so that
  a real solve stays real.
- `dmrg()` hands the right environments of its backward half-sweep to the
  next sweep in a dict it owns. Never key such a store by `id()`, since a
  freed tensor's id is reused, and do not pass the dict where H changes
  between sweeps (`dmrg_generalized`).
- The DMRG local solves take the matvec plan in which the vector is never
  transposed (`kernels._plan_vector_in_place`, `two_site_heff(...,
  in_place=True)`), and so do the TDVP steps with a Hermitian generator
  since 2026-12-06 (`tdvp.IN_PLACE_HERMITIAN`, on the two-site, one-site
  and zero-site chains): real time, METTS in imaginary time, TDZ in
  complex time, and any other `tdvp_step` whose MPO
  `mpsalgebra.mpo_is_hermitian` accepts. The non-Hermitian TDVP steps
  keep the old plan bit for bit, on purpose: the stiff Lindbladian of
  `test_lindblad.py` cancels to 1e-8 of its terms near the steady state, a
  perturbation of 1e-11 of the matvec output moved its occupations by 7e-4
  to 1e-2 against ED, and the new sums moved them by 3e-3. With a
  Hermitian generator the move was measured to be rounding: on a Neel
  quench of the Heisenberg
  chain at maxm 64 and 100 steps of 0.05, <Sz> of the middle site moved
  by 8e-15 at 30 sites and 4.5e-15 at 60, and a TD spectrum at 30 sites,
  maxm 40, by 3.3e-9 of its peak; the quench was 1.09x faster at 30 sites
  and 1.08x to 1.10x at 60, the TD spectrum 1.05x (d22, BLAS on one
  thread, before and after alternated, other jobs on the host).
  Do NOT turn it on for a non-Hermitian step without fixing that
  sensitivity first (`test_tdvp_reuse.py::test_stiff_lindbladian_does_not_move`,
  `test_matvec_vector_in_place.py`). CBE-TDVP (`cbe.py`) and the iDMRG
  window (`idmrg_window.py`) were not measured and keep the old plan.
- The DMRG split takes the thin SVD with no Gram attempt
  (`_DMRG_SPLIT_GRAM`), since at a cutoff of 1e-12 the Gram route gave up on
  most bulk bonds anyway. Do NOT replace it by the density-matrix split
  (eigh of the Gram matrix on the orthonormal side, no SVD): it was 16%
  faster, but it rotates the kept vectors of small singular value s by about
  eps (s_max/s)^2, and the real-gauge residual of an NRG head
  (`test_nrgmps.py`) went from 8.8e-12 to 1.7e-10.

Aligning every bond basis of a sector solve with the charges of its block
(rotate the kept basis to diagonalize the block charge after each split)
was implemented and measured, and it does not speed up the sweeps: on the
100-site Heisenberg chain at Sz=0 and maxm 64, the sweep at which the
energy is within 1e-8 of its last value was 5, 6, 8, 5, 8 and more than 9
for start draws 2 to 6 and 1 without it, and 5, 6, 7, 6, 7 and more than 9
with it. The 2x of the first prototype came from the start draw: it ran
the aligned solve on the second draw of `sector_mps`, which converges fast
either way.

## The density-matrix apply and sum run on arrays

Since 2026-12-06 `mpsalgebra._apply_densitymatrix` and
`_sum_densitymatrix` run on plain arrays in a fixed layout
(`_apply_densitymatrix_arrays`, `_sum_densitymatrix_arrays`). The ITensor
kernels stay as the reference (`DENSITYMATRIX_KERNEL` and
`SUM_DENSITYMATRIX_KERNEL = "itensor"`), and
`tests/test_pyitensor_densitymatrix_kernels.py` holds the two together to
1e-12. Three things in there are easy to undo by accident.

- The environment of the apply moves by three matrix products, with K and
  K^dag folded into one small matrix Q per site. Do NOT go back to
  contracting K and then K^dag one at a time: each of those small
  contractions copied the whole chi^2 w^2 d intermediate, 29% of a KPM
  correlator on 30 sites at kpmmaxm=64.
- `right_orthogonal=` of the sum skips the self-environment of an input.
  Only a caller that built that input may pass it, as
  `Chain._chebyshev_step` does for the apply output (center 1). A wrong
  flag gives a wrong state, not an error.
- `Chain._chebyshev_norm2` reads <a|a> of a KPM vector off its center
  tensor, which holds only for the outputs of the apply and the sum; the
  energy truncation changes the gauge and takes `inner()`.

The fused Chebyshev step, one density-matrix truncation of 2H|a> - |am>
in place of the apply and the sum, was prototyped twice and not taken: it
is 1.15x at 30 sites and kpmmaxm=50, and it moves the spectrum at the
truncation level, since it is another truncation.

## The ground state of a sector is block-sparse

Since 2026-12-06 `Chain.gs_energy` in a conserved sector can run the
two-site sweep of `pyitensor/qndmrg.py` on charge blocks, as v3 does with
QN indices, and hands back the graded dense MPS of `grading.py`. It was
off from the same night to 2026-12-17 (a start with no amplitude in a
charge H conserves exactly, the singly occupied impurity of
`ysr.kondo_chain` at Sz=0, gave +1.149 for -2.005), and since 2026-12-17
it is on wherever H conserves no charge beyond those the sector fixes
(`qndmrg.ENABLED = "auto"`, the guard below). It is about
13 times faster than the dense route at 60 sites and faster than v3, and it
needs no charge penalty, since a block tensor has nowhere to store an
amplitude outside the sector. Six things in it are load-bearing:

- The MPO is built from the machine of `mpobuilder._automaton_mpo`, whose
  channels carry definite charges, and compressed block by block
  (`qndmrg._compress`, `grading.block_svd` inside the charge blocks of a
  bond), never taken from `Chain.H`. The compressing SVD of `to_mpo`
  rotates channels of equal weight (S+ and S- of a Heisenberg chain) into
  mixtures of charges, so the channels of `Chain.H` have no definite
  charge. Do NOT build the block operator from the compressed MPO, and do
  NOT drop the block compression: the machine has O(n) channels for a
  long-range term (89 against 21 on a 30-site 1/r chain).
- The block route conserves EXACTLY every charge H conserves, also the
  ones the sector does not fix (S^z on a Hubbard chain at fixed Nf, the
  occupation of a Kondo impurity, the S^z of each half of an uncoupled
  surrogate dimer), and it settles in whichever block of such a charge
  its start and first sweep favour. No start measured was right
  everywhere: the permutations of one plan never reach a singly occupied
  impurity at 2Sz=0, a random state by blocks with a converged first
  sweep stopped in a wrong S^z split of the dimer of `test_ysr_parity.py`
  in 7 to 9 of 20 solves, and the start of `sector.sector_mps` missed 1
  of 270 Kondo solves of one scan and 1 of 3 draws of
  `kondo_chain(5, J=0.6, Delta=0.1)` at Sz=0 in another. So under
  `ENABLED = "auto"` the route runs only when `qndmrg.extra_charge` finds
  no such charge, and the dense route runs otherwise. The guard reads the
  moves of H, the label changes of every <a|H|b> != 0 between product
  states, exactly (a move made by several terms counts only when their
  elements do not cancel), puts them in the lattice of
  `mettsvev._Lattice` with preimages of the charges of the sector, and
  sees a charge of the form prod_k u_k(n_k) beyond the sector's exactly
  when the Hermite form is not the identity. It finds the impurity
  occupation of every Kondo and surrogate chain, the S^z of a Hubbard
  chain at Nf only, and nothing on Hubbard at (Nf, Sz), Heisenberg at Sz,
  all-pairs t-V at Nf and the 10-orbital cluster head (0.03 s, cached
  on H). A charge that mixes basis states of one sector charge on a site
  is not of this form and is not seen; the product states of the start
  have weight in each of its blocks. With `"auto"` the three cases above
  took the dense route in 60 of 60 draws each, bit for bit as with
  `ENABLED = False`. Do NOT drop the guard, do NOT make it a list of
  models, and do NOT set `ENABLED = True` by default: True skips the
  guard, for the tests of the route itself
  (`tests/test_sector_block_guard.py`, `tests/test_sector_block_dmrg.py`).
- The fresh start of the block route has bond dimension
  min(maxm, `START_MAXM` = 64) (`qndmrg.start_maxm`), and the sweeps run
  at maxm from the first one (`SECTOR_FULL_MAXM`). The cap dates from the
  direct sum of 4m+8 product states that `sector.sector_mps` made before
  2026-12-23, which cost about m^3: on sector (24, 0) of the 10-orbital
  head it was 17.4 s of 26.7 s at maxm 128 and 127 s of 152 s at maxm 256,
  and with the cap the whole solve was 11.2 s and 26.2 s, at the energy of
  v3. The start is one sweep of block SVDs now, and whether the cap is
  still needed was not measured. The split of the sweeps keeps or drops a
  group of Schmidt weights equal to `DEGENERATE_TOL` = 1e-3 as a
  whole, as v3's RespectDegenerate does (`_respect_degenerate`); the
  right-canonical sweep of the start does not, and neither does the dense
  route.
- The dense start, `sector.sector_mps`, sums product states of which
  half permute the one plan of `sector_state_plan` and half are drawn
  uniformly from the sector (`sector_state_arrangements`). Do NOT drop
  either half: the permutations alone never reach a singly occupied site
  at even Nf on native spinful sites (`get_excited` of
  `ysr.kondo_chain(3)` at Nf=4, Sz=0 was 3.39 above ED), and the uniform
  draws alone stopped the dimer in a wrong split in 4 of 10 starts
  (`tests/test_sector_start.py`). The seed of every sector start of a
  chain is a base drawn from numpy's global stream at its first sector
  start plus the count of draws (`Chain._sector_seed`).
- A bond of this route holds only the charges its state has, and a two-site
  update sees a term of H only through the two sites it updates. So when a
  term skips a site, a charge that is missing on two neighboring bonds never
  opens. On `Spinful_Fermionic_Chain`, where every hopping skips a site, 9
  of 9 solves of 12 orbitals at (Nf, Sz) ended above v3, the dense route
  and the native chain (0.2 to 1.5, one of them 7e-5), with no warning.
  Since 2026-12-24 the first half of the sweeps of such a fresh start mixes
  the part of H behind the bond on the state into the density matrix that is
  truncated (`_mixed_split`, weight `MIX_WEIGHT` = 1e-3 and a factor
  `MIX_DECAY` = 0.1 per sweep), as the noise term of ITensor's `dmrg()`
  does; the same solves are then at the energy of v3. The weight is relative
  to the trace of each channel group, so it does not depend on the scale of
  H. A chain where no term skips a site does not take it and keeps its
  numbers. Do NOT let it run in the last sweeps, and do NOT replace it by
  the noise of the Davidson start, which only fills charges the two bonds
  hold already.
- It calls `dmrg._davidson_ground_state` through the module, so a test
  that wraps it sees these solves too, and it shares the Davidson budget,
  the stops, `svd._truncate` and the first-sweep noise rule of the dense
  sweep. A change to those in `dmrg.py` reaches both routes.

The route falls back to the dense route, with no warning, for CBE, padded
bonds, a device backend (the code takes `backend.xp()` but was not run
under JAX), an operator with a channel of no definite charge and a start
that cannot be graded, and for a Hamiltonian with a charge the sector does
not fix; `qndmrg.ENABLED` ("auto" by default, True without the guard,
False for the dense route) switches it.
The
generalized solve, the band edges and the non-Hermitian solves
of a sector stay dense with the penalty (`tests/test_sector_block_dmrg.py`).

Since 2026-12-24 `Chain.excited_states` takes the blocks too
(`qndmrg.sector_excited`), under the same conditions. Three things to keep:

- The overlap penalty is on the blocks of the two-site tensor, from the
  environments of `qndmrg._Overlap`, whose bra is conjugated once
  (`_Overlap.direction`; the wrong conjugation is the bug that
  `dmrg._bond_projections` tells about, and a complex H shows it).
- The guard of the ground state holds here for a stronger reason: a level in
  another block of a charge that the sector does not fix would be missed
  with no sign of it. Do NOT serve such a chain here.
- `dmrg._PenalizedSchedule` holds the budgets, the noise of the first sweep
  and the stop for both routes. Change them there.

## The correction vector is swept on charge blocks

Since 2026-12-24 `resolvent.resolvent_solve` tries `blockresolvent.start` on
numpy when H is Hermitian, b has one value of a conserved charge and
`cvm_maxm` is at least 16. What is load-bearing:

- b is read with its own bounds, `SOURCE_LEAK` for the weight outside its
  charge and `SOURCE_CUT` times the cutoff for its truncation. y is only the
  start of the sweeps, so `START_LEAK` is loose; with the bound of b on both,
  a dense first sweep left 2e-10 outside and every later solve stayed dense.
- `SOURCE_LEAK` is 1e-9, that of the KPM blocks. At 1e-10 a dense ground
  state of 14 spins at `maxm=40` stayed on the dense sweeps, three times
  slower.
- `COST_RATIO`: a local solve takes tens of products, so its blocks pay off
  earlier than those of a ground-state sweep, which takes two or three. Do
  NOT carry the ratio over to `plain_sweeps`.
- When every term of H moves charge at most to the next site, the block
  sweeps start at once and the expansion of the start is skipped
  (`strict=True`). Otherwise the expansion and one dense sweep come first,
  since the block form would cut the directions that carry no weight yet.
  A Jordan-Wigner string squared (F_1 F_1 in a hopping of the native
  spinful sites 2 and 3) is a number and does not count as a reach
  (`PlainCharges.skips`).
- The local solve is the Lanczos of the dense route, with its tolerance.

## The KPM recursion runs on charge blocks

Since 2026-12-24 `Chain._kpm_moments` tries `blockkpm.moments` first on numpy,
in a sector or not, when the bond can reach `MIN_BOND`. It is the sketched
sum of `sketch.py` inside the charge blocks: a random product state,
contracted with the sites on the left of a bond, gives on every right index
only its part in the charge of that index, so one set of product states
samples every charge. What is load-bearing:

- Each charge gets 1.5 times its own dimension in samples, from the bonds of
  the last vectors with room to grow (`GROWTH`). A block that outgrows its
  samples is drawn again (`short` in `_pass`); do NOT drop that test.
- H|a> and |b> are formed as one small matrix per charge and site state
  (`_site`). Kept apart they take fewer multiplications and ten times more
  numpy calls, and the route was then slower than the dense one at bond 40.
- The recursion is real when H is, and the vectors are up to a phase, which
  is taken out first (`_phase`) and put back in the moments of a pair.
- A vector that mixes charges (Sx|GS>) takes the dense recursion, and so do
  the energy truncation, `compress_method="deterministic"` and a device.
- At equal `kpmmaxm` the truncation gap is up to 3 times smaller than that of
  the dense sketch.
- A sum with no charge block left (`ZeroSum`: X = N_2 N_3 with one particle)
  goes to the dense recursion. It raised a KeyError before
  (`test_block_kpm.py::test_an_operator_that_is_zero_in_the_sector`).

## A vev of a few sites reads kept environments

`Chain.vev` takes a sum of terms that span at most `localvev.MAX_SPAN*n` sites
in all as one matrix per site between the overlap environments of the state,
with no MPO (`pyitensor/localvev.py`, `tests/test_python_local_vev.py`). The
environments stay in the session from call to call, so a loop over sites costs
one overlap. What is load-bearing:

- An environment is reused while the site tensors it holds are the same
  objects. A site tensor is therefore replaced (`set_A`) and never written in
  place. Do NOT key the environments by `id()` or by the state handle.
- The terms still go through `_ampo`, which refuses a term out of the sector.

## The late sweeps of a plain ground state are block-sparse

Since 2026-12-24 a plain `gs_energy()` (no sector, two-site route, numpy)
hands its sweeps to `qndmrg.plain_sweeps` after the first dense sweep at the
full bond dimension. The ramp and that sweep stay dense, so the state chooses
its charge itself. The energies agree with the dense sweeps to 4e-12 on 40
random chains (spins of mixed size, fermions, weak links, fields). What is
load-bearing:

- `blocks.sweeps_open_charges`: a block bond holds only the charges its state
  has, and an update sees a term through its two sites. On the interleaved
  Hubbard chain every hopping skips a site, and the block sweeps ended 2e-5
  above the dense ones, which escape through rounding. Such an H stays dense.
  A term that reaches further is fine when a first-neighbor term moves the
  same charge across every bond it crosses (J1-J2).
- `blocks.charge_variance` is asked first. A nearly degenerate multiplet (the
  edge spins of an open spin-1 chain) mixes the charges for many sweeps, and
  five refused conversions cost 24 percent of the solve.
- The splits cut as the dense ones do, `degenerate=False`. Moved off the
  degenerate groups, as in a sector, a truncated half-filled Hubbard chain
  ended 2e-6 higher.
- The sweep that reads the charges of a state cuts at `FORWARD_CUT` times the
  cutoff. With nothing cut, the small admixtures opened a bond of 100 to
  thousands, and the conversion cost more than all the sweeps after it.

## A TDVP step on charge blocks, outside a sector too

Since 2026-12-24 the two-site step of `tdvp.tdvp_step` tries
`qntdvp.try_step` first when the caller passes `charges=`
(`Chain.tdvp_step`, `quench_tdvp`, `evolve_and_measure_tdvp`, and so TD and
TDZ). It is the same integrator on the nonzero blocks, and the state goes
back as an ordinary dense MPS after every step. What is load-bearing:

- The charges are read off the tensors, not declared. The sweep of
  `blocks._forward` splits every site inside its charge blocks with nothing
  cut, so an MPO whose compression mixed S+ and S- channels comes back to
  channels of definite charge. What remains off the charge zero on the last
  site is the part of H that does not conserve it (`MPO_TOL`).
- A state that is not of definite charge (Sx|GS>, a product state along x,
  a ground state that is not converged) takes the dense step. The tolerance
  of the first step is strict (`LEAK_BLIND`, and `LEAK_CUTOFFS` times the
  cutoff, `LEAK_MAX`, where `blocks.blind` allows it).
  Do NOT widen it: the norm lost is a part of the state.
- The conversion is cut by the rule of the step (`_right_canonicalize`).
  Without it the small admixtures open directions of their own on every
  bond: a state of bond 40 with 6e-11 of its weight outside came back with
  245 states. What the cut drops is up to the cutoff on every bond, an
  ordinary truncation: do NOT count it as weight outside the charge, or a
  Neel state (exactly 0 outside) is refused at 30 sites and cutoff 1e-10.
- The conversion cuts by weight, so it drops the zero-weight directions of
  a global subspace expansion, which the next step exists to use. A state
  that carries them is marked (`expanded`, set by `gse.py`, cleared by the
  step) and takes the dense step. Without the mark <n_1(t)> after Cup_0 on a
  3-site Hubbard chain was 0.05 off ED
  (`test_block_tdvp.py::test_a_step_after_an_expansion_keeps_its_directions`).
- `blocks.matvec_costs` decides by an estimate, and it was checked against the
  measured crossover on spins, bosons and fermions. METTS, one-site and CBE
  steps, the Lindbladian, padded bonds and a device stay dense.
- Fusing the first product of the matvec over the channel groups of one
  block gave nothing (0.47 against 0.49 ms at bond 40, 0.66 against 1.09 ms
  at 64). Do not try it again.

## A fresh sector solve runs at the full maxm

Since 2026-12-11 a fresh ground-state solve of a sector in
`Chain.gs_energy` runs at the full `maxm` from its first sweep, without
the bond-dimension ramp (`chain.SECTOR_FULL_MAXM`), as v3 does
(`.claude/rules/cpp-backend.md`) and as the excited states and
`gs_energy_generalized` always did. A warm start and every solve outside
a sector keep the ramp. The dense route holds the sector by the penalty,
and a charge H conserves and the sector does not fix keeps whatever
weight the first sweeps leave it, since no Krylov local solve enters a
block its start has no weight in. The start of `sector.sector_mps` puts 7
to 27 percent of its weight on a singly occupied Kondo impurity, and the
low-maxdim sweeps of the ramp cut it to zero. Measured on Triton against
ED in the sector, ramp against full maxm, on the same draws:
`kondo_chain(5, J=0.6, Delta=0.1)` at Sz=0 went from 8 of 400 draws at
+3.27 to 0 of 400, the Kondo scan of 2026-12-06 (n 2 to 6, three J, two
Delta, 2Sz 0/1/2, maxm 60, ten draws a point) from 11 of 900 to 0 of 900,
and the surrogate dimer of `test_ysr_parity.py` (J = 0.671) from 16 of
400 to 3 of 400 (a wrong S^z split, 3.4e-3 above ED). The dimer was
measured through the warm route of the surrogate tools
(`paritystate._solve_sector`, sectors 2Sz = 0 and 1 per draw), and the
same 3 of 400 came back on 2026-12-18 at 9acab9ef, f7e2aa12 and
517c38d2, on the same draws. A cold solve of that dimer in the sector (`gs_energy` after
`set_conserved_sector(Sz=0)`) misses far more often: 34 of 200 draws
at 9acab9ef and at 517c38d2, the same draws bit for bit, and 22 of 60 on
v3, all converged and silent. So the full maxm does not cure a charge of
this kind; what decides it is the first sweep, whose local solves on the
environments of a random start keep the block they represent best (a
block whose weight falls below about 5e-7 in the first two sweeps never
came back, one above it grew by 2.5 to 3.3 times per sweep). The
surrogate tools choose the split before the solve since 2026-12-18 (0 of
400 at J = 0.671, `kondo.md`); the cold route still misses, and since
the same day it warns where no term joins the blocks, against the exact
energy of the sector (`surrogate.check_cold_split`, `kondo.md`). Since
2026-12-23 a fresh sector solve whose H conserves a charge the sector does
not fix (`qndmrg.extra_charge`, also when the guard cannot tell) takes the
local solves of its first sweep on Lanczos (`chain.EXTRA_CHARGE_LANCZOS`,
`fresh_lanczos=` of `dmrg()`), as a fresh plain solve does. A patch outside
the tree, measured before on the same 200 draws, gave 2 misses of the dimer
for 34, at 1.35x the time, and 3 with the start also centered on site 1.
The code in the tree did not repeat this gain: on 60 draws of the dimer it
missed 6, and the code before it 4, all with the warning of the cold split.
So the dimer stays open. The solve
is then compared with the lowest product state of the sector
(`chain.EXTRA_CHARGE_PROBE`, `Chain._extra_charge_probe`), and one above it
runs again from that state, in complex arithmetic, with a warning. With
onsite terms only this took 15 silent misses of 200 draws to 0, with 10
repaired, in 102 s against 77.3 s. The comparison sees only a solve that
ends above a product state, and the split of the dimer is not of this kind
(`test_audit_2026_12_23_sector12.py`, `session.md`). The full maxm costs
1.7x to 1.9x on a fresh Heisenberg or Hubbard solve of 20 to 100 sites at
maxm 64
(Kondo scan 1.4x, dimer 2.3x), and on a Hubbard chain of 60 sites,
where maxm 64 and 15 sweeps are not converged, the energy came out 1.6e-6
higher than with the ramp. Do NOT put a fresh sector solve back on the
ramp without a check of the three cases above over many draws.

Solving each invariant group of the two-site problem on its own, the idea
of the block route on the branch night/qndmrg-gate (0db38321), was ported
to the dense route and measured on the same draws, and not kept (the patch
is not in the tree). The groups are the charges of the left block, read
off the left link and the site i, joined by the moves of the terms that
cross the bond; they come from the charges of the sector only, so Kondo
works because the impurity S^z tells odd from even occupation, and a
charge the labels cannot see is never split. Under the ramp it took the
`kondo_chain(5)` case to 0 of 400, but left 2 of 900 in the Kondo scan,
silent and 3e-2 to 7e-2 off after a switch of group, and the dimer at 16
of 400. With the full-maxm rule it puts the dimer in a wrong split more
often (35 of 400 solves, against 3 of 400 without it). A random start of
a group that holds no weight must stay on the entries of the sector
(penalty below half its strength): over the whole group four Davidson
steps never got below the kept group.

Excited states do not take the ramp and were not changed.
`paritystate._solve_sector` now runs `ysr._check_impurity_charge` for a
single impurity spin too: it caught every Kondo miss of this kind, which
leaves the impurity empty (`test_audit_2026_12_10_dense_miss.py`).

## A solved state of a sector is projected into it

The Hermitian sweep of a sector holds the charge by the penalty only, and
every split that truncates puts weight outside the sector again: the dense
SVD mixes charges inside a group of equal singular values and the
truncation cuts through the group. On the seed solve of an NRG head
(`nrgmps.head_state`, maxm 16) one truncated split took <(Q-q)^2> from
1.8e-7 to 1.0e-3, and the solve ended above 1e-6 in 3 of 200 draws; an
80-site Heisenberg chain at maxm 4 and one sweep did so in 2 of 20. At the
default maxm and nsweeps no case measured leaked (Heisenberg 40 and 100
sites, Hubbard 16 sites, at most 7e-13). Since 2026-12-10
`Chain._settle_in_sector` ends `gs_energy` and `gs_energy_generalized` in
a sector: `Grading.grade` projects the state into the sector exactly, and
the energy is that of the projected state. It is silent up to
`grading.LOSS_TOL` or up to what the truncation of the last sweep explains
(its largest discarded weight times the number of bonds), warns above
that, and raises the RuntimeError of `_check_in_sector` only above
`SECTOR_LEAK_RAISE` = 1/2 of the weight, a state in another sector (H
drives the charge away, or the penalty is too weak). Do NOT go back to
the raise at 1e-6 in <(Q-q)^2>, and do NOT expect one more dense sweep
after the projection to keep the state in the sector: it truncates again.
Masked local solves alone, as NH-DMRG has, would not help either, since
the leak enters at the split, not in the local solve. Excited states and
the NH solves keep their own checks
(`test_audit_2026_12_10_sector_leak.py`).

## The stops follow the terms that move something

The residual of a local solve and the stop of the sweeps of an excited state
are relative to at most `MOVING_SHARE` = 10 times the sum of the terms of H
that move something (`dmrg.stop_scale_cap`, `Chain._stop_scale`,
2026-12-27). Do NOT go back to the largest diagonal element: a penalty of 1e7
is in it and in no level, and the excited levels of six spins were up to 0.36
off with no warning. The clamp of the preconditioner and the rounding floor
keep the full scale. v3 has the same cap (`ScaleCap` of
`fastlocal::ground_state`). The cutoff of the MPO follows the same terms:
`mpobuilder._moving_ratio` lowers it when the strongest of them between sites
is below `MOVING_TAU` = 0.1 of the largest term. svdMPO on v3 cuts at an
absolute coefficient and does not need it
(`test_holes_2026_12_27_core.py::test_levels_under_a_large_penalty`,
`::test_couplings_next_to_a_penalty_are_in_the_operator`).

A site of more than four levels, or an operator of norm above `LARGE_NORM`,
takes the rules of the cutoff once more with every term times the norms of its
site operators, the terms of one site summed first, and with the terms on one
site (`mpobuilder._large_site_ratio`). X^6 on 40 levels moves something and has
the norm 1e6, so `_moving_ratio` is 1 there, and 0.05 Sz_i Sz_j or a field on
another spin was cut out of the operator. Do NOT read the coefficients alone for
such a chain. The bond dimension of plain chains, with couplings of long range
too, is the same with it
(`test_audit_2026_12_27_py.py::test_weak_terms_next_to_a_power_of_a_boson_are_in_the_operator`).

The weight on the overlap with the states found before is at most ten times that
scale too (`Chain.excited_states`, `first`), since a weight that follows the
penalty slows the sweeps down: 1.6e-2 off at P = 4e3. A solve that ends in a state
found before runs again with the weight of the whole bandwidth. The check of the
variances has the same scale (`excited._scale`). v3 still has the full weight
(`::test_a_level_under_a_penalty_is_right_or_warns`).

The low states of a penalty can be joined only through states that pay it, and then
no sweep of two sites goes from one block of them to the other. Every excited state
of a stiff H is solved twice, from a random start and from the lowest eigenvectors
of H between the 256 lowest product states without their part on the states found,
and the lower one is kept (`Chain._low_superposition`,
`sector.low_product_states`). The variance cannot replace this, since the states
that skip a level are exact
(`::test_no_level_is_skipped_between_the_blocks_of_a_penalty`).

Whether a term moves something is read from the product of its operators on each
site (`mpobuilder.term_moves`), not from their names: `Cdag[i]*C[i]` is a density.
A penalty written with it set the scale of the stops itself, and the levels at
P = 1e6 were up to 2e-4 off with no warning
(`::test_levels_under_a_penalty_written_with_cdag_c`).

The state-averaged solve of a stiff H starts from the same low states, a random
sum of the lowest n + `nguard` of them (`Chain.excited_states_sa`). A random start
kept one of the two blocks in 33 of 60 solves of six spins with 1e6
(Sz_0 + Sz_5)^2, and the levels were up to 0.9 off with a warning. Its local solves
have the same cap of the stops (`sadmrg._block_davidson`)
(`test_audit_2026_12_27_py.py::test_levels_under_a_large_penalty`).

The Davidson steps take the diagonal of H_eff for its large part. When two values
of a penalized charge pay the same and H joins them (P Sz^2 on an odd number of
spins 1/2 in a transverse field), the Schmidt states mix values of the charge on
one side, and P is then off the diagonal: the ground state of seven spins was 4e-2
off at P = 1e4, and the levels up to 0.2, with a warning. So every sweep of a stiff
H turns each new bond to a basis where its large diagonal terms are diagonal
(`dmrg._LargeTermBases`), which changes the gauge of the state and nothing else. It
runs outside a sector, where the bases are those of the charges already. Do NOT
raise the number of steps instead. v3 has no such turn and stays 5e-2 off at
P = 1e6, with a warning
(`::test_ground_state_with_two_values_of_a_penalized_charge`).

State-averaged DMRG in a sector where H conserves one more charge looks for a
missed level after the solve (`Chain._missed_level`) and goes on from the sum
of the states; after `SA_TRIES` solves it warns
(`::test_levels_of_an_electron_and_two_spins_state_averaged`).

## The Davidson stop leaves out the constant of H

The stop of `dmrg._davidson_ground_state` is relative to the scale of
H_eff, max(|theta|, max|hdiag|), and both carry a constant C of H. Since
2026-12-10 the DMRG solves of `Chain.gs_energy` and `Chain.excited_states`
pass `shift=` the constant of H (`Chain._h_constant`, the identity terms
of `_h_terms`), and the scale is read on theta - C and hdiag - C. At
C/S = 4700 the penalized excited states of an 8-site Heisenberg chain
stopped 6e-9 to 1e-8 of S off ED, whatever maxm; they are 2e-11 off now.
Both stops, the residual and the move of theta, are floored at 10 eps
times the scale with the constant, the rounding of theta and of the
residual, so that they stay reachable at large C; that floor is below
rtol and vtol times the scale at C = 0, where every solve is the same
bit for bit. CBE, the block-sparse sector route and the band edges pass
no shift and keep the old stop. Do NOT read the scale off theta or the
diagonal with the constant in it (2026-12-10 audit,
`test_audit_2026_12_10_low.py::test_python_excited_levels_do_not_move_with_a_constant`).

## A KPM vector of a sector is projected into it

Since 2026-12-15 every Chebyshev vector of a `"python"` KPM recursion in
a sector is projected into its sector after each sum
(`Chain._kpm_project`, `chain.KPM_SECTOR_PROJECT`), and so are the first
vectors; `general_kpm(..., sector=)` names the sector of a recursion that
runs in another sector than the chain's (`kpmsector.py`). The dense
truncation leaks weight into other sectors, and when H has a chemical
potential or a field those sectors lie outside the Chebyshev window, so
the leaked weight grows like a Chebyshev polynomial outside [-1,1]: on a
10-site t-V chain at Nf=5 with mu=3, <(Q-q)^2> was 1.6e-12, 0.59 and 16
at steps 11, 21 and 31 and the norm reached 1e47 by step 61; with the
projection at most 7e-15. `Grading.project` is `grade` without the norm
restoration and without the refusal above `LOSS_TOL`, and it keeps the
orthogonality centre that `_chebyshev_norm2` and `right_orthogonal=`
read. The sketched step (`compress_method`) needs it more: it leaks up to
1e-3 of the weight where `kpmmaxm` cuts, against 1e-14 for the density
matrices, and with the projection its curve has the same error. It costs 1.19x on a 40-site Heisenberg correlator at maxm=64, most
of it the dense `position(1)` sweep inside each projection. Do NOT drop
it, and do NOT restore the norm in it (`test_python_sector_kpm_leak.py`).

## The first sweep of a fresh plain solve is Lanczos

Since 2026-12-17 the local solves of the first sweep of a fresh plain
`dmrg()` (noisy start, no `niter_floor` of the caller, and no charge
penalty unless `fresh_lanczos` is given) are Lanczos of
`FRESH_SWEEP_LANCZOS` = 10 steps, and every later sweep keeps the Davidson
solve. The first sweep starts from a random state far
above the ground state, and the Jacobi correction (D - theta)^-1 r of four
Davidson steps grows the components whose diagonal is near that energy.
When H conserves a local charge, the blocks a penalty puts high are such
components. On the frozen spins of `ysr.anderson_spin_chain(3, 3,
site=1)` (Upen 4.8) the first local solve of a bad start ended at a Ritz
value of +4.88 with a gap of 5 between the blocks, took the weight of one
electron on site 0 from 0.32 to 0.03, and the sweep left 2e-9 of it. No
later solve enters a block of a conserved charge from there, so the state
ended 4.89 above the ground state, with converged sweeps and no warning.
Measured on d22, 30 sweeps at maxm 64 on the bond ramp, counting the
starts with less than half of the one-electron weight after the first
sweep and those that ended above ED: 12 and 1 of 1500 with Davidson, 0
and 0 with Lanczos; with the ramp started at maxdim 2, 8 of 300 ended
above with Davidson and 0 of 600 with Lanczos; `kondo_chain` with S = 1
and S = 3/2 at 40 sweeps gave 0 of 600 either way (2 of 600 below one
half after the first sweep at S = 3/2 with Davidson). More Davidson steps
only overpower the steering (at 40 sweeps, 10 steps: 12 of 1500 ended
above, 20: 1, 40: 0) and cost
1.70x on a 40-site Heisenberg chain at maxm 128 without the ramp, where
Lanczos costs 1.09x; on the ramp the cost is in the noise of the timing.
On five spins, the middle one an Anderson level (`anderson_spin_chain(5,
4, site=2)`, 9 sites, 40 sweeps), 5 of 200 starts were below one half
after the first sweep with Davidson and none ended above the lowest
energy of the run; 0 with Lanczos. v3 had
0 of 600 on the Anderson chain, and its warm solve from a state with the
frozen spin emptied reaches the ground state by itself, also without
noise, where `"python"` stays 3.19 above. Do NOT go back to the Davidson
solve on the first sweep, do NOT key the switch on the noise (it is the
first sweep of a fresh start, `noisy_start` and `sweep_i == 0`), and do
NOT trade it for a larger Davidson budget.

`dmrg()`, `dmrg_excited()` and `dmrg_generalized()` also bring a start to
its center on site 1 (`_start_at_site_one`, the QR sweep of
`tdvp._gauge_center`), as ITensor's `psi.position(1)` does, outside a
sector. `randomMPS` returns the center on the last site, so the right
environments of the first half-sweep were overlap matrices, not
isometries: at the first bond of one start the gap of 5 above came out
as 0.02. The gauge alone does not lower the rate of misses (4 of 1500
against 1 at 40 sweeps), but it speeds up the first sweeps (three sweeps
of an 8-site spin chain on a metal ended 3e-7 to 2e-6 above ED with it,
2e-6 to 2e-5 without). A sector solve (`penalty` given) skips the gauge:
its start, `sector.sector_mps`, has the same center on the last site, and
the gauge there moves the leak that `test_audit_2026_12_10_sector_leak.py`
read (since 2026-12-31 that test adds a leak of known weight). It also keeps the Davidson solve on the first sweep, except where H
conserves a charge the sector does not fix (`fresh_lanczos=`, the section
on the full maxm).

After a plain solve, `groundstate.check_frozen_charge` reads
sum_p <(N_p - 1)^2> over the sites of `fc.penalized` on which no term of
H moves charge (`frozen_sites`, the charge tables of `pyitensor/sector.py`
read factor by factor, as `kondoscreening._impurity_charge_frozen` does).
Above `FROZEN_CHARGE_TOL` = 1e-6 it solves again from a fresh start with
a `FrozenChargeWarning`, keeps that state, and warns again on each reuse
of a state that still misses; `gs_certificate["frozen_charge"]` holds the
weight. It runs on every session backend, not in a sector and not on
`julia_live`. The ysr builders and `surrogate_kondo_chain` set
`fc.penalized` (the surrogate one since the 2026-12-18 hunt: without it
a "python" solve from a start with an empty spin stayed 2.68 above ED,
silent); do NOT read
`fc.impurity` there, which lists levels of free charge on `wilsonchain`,
`kondocloud` and `nrgclustermps` (`tests/test_frozen_spin_charge.py`).
