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

- `restart()` is a cold start on every backend; only `restart=False` or an
  explicit start keeps a warm state (`test_restart_drops_session_state.py`).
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
  `vev(npow=2)` (`test_audit_2026_09_24c_fluctuation.py`).
- A chain constructor keyword is a setting of the allowlist
  `sites.SETTINGS`, assigned after `initialize()`; anything else raises
  (`test_audit_2026_09_25_construction.py`,
  `test_audit_2026_09_25b_construction.py`).
- `mode.resolve_mode` lets only a chain pinned to `"ED"` override a call's
  `mode=` (`test_audit_2026_09_25b_construction.py`).
- The DMRG `vev` has no `**kwargs`: an unknown keyword raises, and so does
  `T>0` (`test_audit_2026_10_23.py`).
- `gs_energy_generalized` refuses a metric it cannot use, by a Python
  exception on every backend, and the entropy of a site or a pair is that
  of the normalized state (`test_audit_2026_10_23_leads.py`).
- `julia_live` starts every DMRG solve from a random MPS, so its solves
  vary run to run by solver noise (`test_audit_2026_09_25b_julia.py`).
- A Hermitian ground-state solve on v3 and `"python"` checks the energy
  change of its last sweep against `GS_SWEEP_TOL` = 1e-9 of the scale of
  H, warns naming `nsweeps` (or `maxm`) and keeps `chain.gs_certificate`;
  do NOT loosen it to quiet a test (`test_gs_convergence_check.py`).
- One predicate, `correlationentropy._full_applies`, picks the default
  `dmmode` in a sector and outside; do NOT add a condition to one branch
  only (`test_audit_2026_11_21_corrmat.py`).
- An explicit state is read as its ray and in its own sector on every
  backend: `vev.multi_vev` and `EDchain.vev` take `unit_copy(wf)`,
  `EDchain.state_vector` refuses an ED state of another sector, and the
  ED readers keep no `**kwargs` sink (`test_audit_2026_12_06_edstate.py`).
- An H set as an MPO is judged by the coefficient scale its
  `StaticOperator` carries, never by |e0| unless the origin is unknown;
  `get_charge_gap` refuses an unreachable target, solves the shifted
  sector in a sector and bounds its penalty at 4 times the scale of H
  (`test_audit_2026_12_06_misc.py`).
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
- The Nambu correlation entropy is -Tr G ln G (half the two-term sum),
  `get_correlation_matrix` with wf= refuses a keyword it does not read,
  and a boson maxnb outside 1..99 raises (`test_audit_2026_12_13_entangle.py`).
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
  `"python"` (`test_audit_2026_09_24c_fluctuation.py`).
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
- **The DMRG `vev` has no `**kwargs`**: an unknown keyword raises, and
  `T>0` raises naming `mode="ED"` and `metts_vev()`
  (`test_audit_2026_10_23.py`). The ED readers follow it: `EDchain.vev`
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
  it, `EDchain.state_vector` refuses a state of another sector (vev,
  exponential, set_gs, the correlator's `wf0=`, an EDOperator applied to
  it), `State.dot` gives exactly 0 between sectors that fix the same
  charges to other values and raises otherwise, and `save_state` writes
  the state's sector. Compare sectors by value (`statefile._same_sector`),
  never by object: `set_hamiltonian()` rebuilds the ED object
  (`test_audit_2026_12_06_edstate.py`).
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
  sets both fields (`test_audit_2026_12_06_misc.py`).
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
  DMRG solve in a sector, and its cure is open. The permutations
  alone left a native Hubbard chain at even Nf in a field 0.02 to 0.75
  above sector ED, silently. A slow case stays open and warns: at n=6,
  Nf=5, U=2, B=1, 2Sz=-5 and 2Sz=-3 are 3.3e-4 apart, and draws more
  than 2e-5 off say the solve did not converge
  (`test_sector_start.py`). The rest is in `cpp-backend.md` and
  `pyitensor.md`.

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
any session is built, since the site code is 100 + dim and v3 aborts the
process on another code (`tests/test_audit_2026_12_13_entangle.py`).

## The charge gap at a degenerate level (2026-12-13)

`gap.charge_gap` on the penalty route works with an integer reference
N: round(<N>), moved down for d > 0 (up for d < 0) while the
neighbouring number is degenerate with e0 within 1e-6 of the energy
scale, so a level holding N and N + 1 gives 0 for d = 1 whatever
superposition the solver returned. It passed the raw <N> before. Do NOT
pass a non-integer N to `_penalty_energy`
(`tests/test_audit_2026_12_13_chargegap.py`).

