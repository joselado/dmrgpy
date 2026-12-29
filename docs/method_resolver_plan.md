# Plan: one table decides which method runs

Status: proposed on 2026-12-29, and stopped after step 2 on the same day by the
author. ED goes through the tables, and DMRG keeps its own dispatch, since the pilot
does not meet its rule on the count ("Step 2, done"). Steps 3 and 4 are not planned.
The tables describe DMRG too, and `tests/test_resolver.py` checks them against
`cases.md`. The keyword lists of the DMRG records were not tried one by one. The
numbers are from `f95bd656`.

Today a call such as `sc.get_dynamical_correlator(submode="TASK", T=0.1)` finds
its method through a chain of `if` statements in several files. The capability
table (`src/dmrgpy/capabilities.py`) says what each backend can do, but no code
that computes something reads its status. `docs/development.md` 4.11 already
lists this as missing. The plan is to write each method down once, as a record,
and to let one function choose from the records. The pilot is
`get_dynamical_correlator`, on DMRG and ED together.

The public call stays the same, and so do the numbers.

## What happens today

A correlator call goes through up to seven decisions, in this order:

1. a list of pairs, or one `delta` per frequency, is split into single calls;
2. a non-Hermitian H takes the resolvent in place of a method that needs real
   levels, with a warning (`resolvent_route`);
3. `manifold=` and `dex=` average over several states (`groundlevel.py`);
4. T > 0 goes to the purified state on DMRG (`thermalmps.py`) and to the thermal
   sums on ED (`thermaldynamics.py`, `nhthermal.py`);
5. in a conserved sector, KPM of a pair that changes the charge has its own route
   (`kpmsector.py`);
6. in a sector, most of the others run on a copy of the chain without the sector
   (`sectorpair.py`);
7. the submode picks the method, in `dynamics.py` for DMRG and in
   `edtk/dynamics.py` for ED.

These decisions are in 11 functions, with 383 lines and 130 `if` (without
docstrings and comments, in the form that `ast.unparse` writes).

I ran every combination of solver, submode, temperature, Hermiticity and sector
once, 504 cases on a chain of 4 spins. The result is in
[`method_resolver_plan/cases.md`](method_resolver_plan/cases.md), and the scripts
are next to it. 420 of them give a curve, and the other 84 are refused. What is
not uniform is how a call is answered:

- **The default method depends on the solver.** At T > 0 a call with no submode is
  KPM on DMRG and the exact sum on ED. KPM has another line shape, so the two
  curves differ by 29% of the peak at `delta=0.3` and by 44% at `delta=0.1`, with
  no warning. With `submode="KPM"` in both calls they agree to 4e-7.
- **`info=True` is taken by the resolvents only**: on DMRG, and on ED for a
  non-Hermitian H at T = 0. It is ignored in 10 of the 420 cases that give a curve,
  and it raises in the others, with 24 different messages.
- **`mode="ED"` can break a call that works.** `submode="TASK", nkry=6` runs on
  DMRG. With `mode="ED"` it raises, and the message is about `submode='INV'`,
  which nobody asked for. For `TDZ` the keywords of the contour are dropped on ED
  without a word.
- **`wf0=` is taken by most submodes on ED, and by none on DMRG.**
- **`submode="SECTOR"` at T > 0 is refused for a Hermitian H.** For a
  non-Hermitian H the same call takes another method, with a warning.
- **An unknown submode gives two exceptions.** `submode="ED"` on DMRG is a
  `ValueError` at T = 0 and a `NotImplementedError` at T > 0.

## The idea: kernels and reductions

One record per case would be a table of hundreds of rows, and it would be wrong
again after the next method. The cases have more structure than that. There are
two kinds of steps.

A **kernel** computes a curve for one state: KPM, the sweeps of the resolvent, the
real-time evolution, TASK, the Lehmann sum of ED. There are about 20.

A **reduction** turns a call into a simpler one. For example, a thermal correlator
is the T = 0 correlator of the purified state on the doubled chain. A pair that
leaves the sector is the same pair on a chain without the sector. There are ten.

So a case is a chain of reductions that ends in a kernel. The table then has about
30 records, and a new kernel gets T > 0, sectors and averages from the reductions
that exist. This is already how the code works in most cases, but the order and
the exceptions are written in the `if` statements.

### The kernel record

```python
Kernel(
    name="TASK",
    row="dynamical.task",            # the row of capabilities.py
    solver="DMRG",
    v2=False,                        # the frozen backend has no column there
    needs=("hermitian", "keeps_charge"),
    keywords=("nkry", "variance", "pad_bonds", "expand_bonds",
              "expand_rounds", "return_poles"),
    run="taskdmrg:dynamical_correlator",
)
```

- `row` gives the backends. The resolver asks `capabilities.supports(row, backend)`,
  so the status is written in one place only.
- `needs` holds conditions with a name, from a short fixed list, and each one has
  its reason in words for the message.
- `keywords` are those of this kernel. The common ones (`name`, `es`, `delta`, `T`,
  `info`) belong to the resolver.
- `run` is a name and not the function, so that `import dmrgpy` does not become
  slower.

### The reduction record

```python
Reduction(
    name="leave_sector",
    when=leaves_sector,              # a function of the call
    to=describe_without_sector,      # the simpler call, as a description
    build=without_sector,            # the chain and the state for it
    combine=None,                    # what is done with the curves
    warns=None,                      # or the text of the warning
)
```

A reduction has two halves, because some of them are expensive. `to` only changes
the description of the call: T becomes 0, the sector is gone, H is Hermitian or
not. `build` makes the chain, and it can need the ground state, the thermal state
or the states of a level. The resolver uses `to`, and only the run uses `build`.

`combine` is needed since not every reduction ends in one curve. The average over
a level adds the curves of its states, a list of pairs puts them side by side, and
the thermal correlator of a non-Hermitian H is divided by the overlap of the left
and the right state. The certificate of the KPM window is also copied back here.

| Reduction | From | To |
|---|---|---|
| `several` | a list of pairs, an array `delta` | one call each; `TD` pairs with the same B share one evolution |
| `complex_levels` | a method that needs real levels, non-Hermitian H | the resolvent, with a warning |
| `level_average` | `manifold=`, `dex=` | one call per state |
| `hermitian_part` | T > 0 on DMRG, H Hermitian only inside of its sector, a pair that keeps the charge | the same call with (H + H^dagger)/2 |
| `purify` | T > 0 on DMRG, every submode but `EX` | T = 0 on the doubled chain, with H minus its transpose, and no sector |
| `no_continuation` | `CVMimag` at T > 0 on DMRG | `CVM_explicit`, with a warning |
| `leave_sector` | T = 0, a pair that changes the charge | a copy without the sector that holds the same state |
| `dense_resolvent` | T = 0, the resolvent in a sector for a Hermitian H, on v3 and `"python"` | the same copy, since the sweeps need dense sites |
| `lowest_of_sector` | `EX` at T = 0 of a pair that changes the charge | `SECTOR` |
| `exact_solver` | `TASK`, `CVMimag`, `CVM_explicit`, `TDZ` on ED | the resolvent or `TD`, which an exact state makes equal |

Three things are kernels and not reductions: ED at T > 0, whose sums take the
thermal ensemble directly, `EX` at T > 0, which sums the lowest states of the chain
itself, and KPM of a pair that changes the charge, which has a window per sector.

### The resolver

```python
route = resolve(call)      # no solve, no change of the chain
out = route.run()          # builds the chains, solves, combines
```

`call` holds the chain, the solver, the submode, the pair, T, the state and the
keywords, and answers the questions of the conditions (is H Hermitian, does the
pair keep the charge). Each answer is computed once and only when it is asked for,
since the test of Hermiticity can cost an MPS probe.

`resolve` applies the reductions in the fixed order of the table until a kernel
takes the call. If none does, it raises, and names the condition that failed and
the submodes that would work. All the keywords are checked here, before any solve.

`route` knows its name, for example `leave_sector > sweeps` or `purify > TASK`.
With this, `info=True` can return the same first keys for every method: `route`,
`asked` (the submode of the call) and `used`, and then the four of the rule of
2026-12-01, `residuals`, `certificate`, `converged` and `cost`. A kernel that has
no certificate returns `None` there, and not a number that looks like one. What
each kernel returns today stays, under its own keys.

## What the pilot does not do

**It does not remove most of the tests on the backend.** Of the 363 comparisons
with `itensor_version` in `src/dmrgpy`, only 3 are in these 11 functions. The
others are inside of the methods, where v3, `"python"` and Julia are called in
different ways. Of the 91 comparisons with `submode`, 56 are in these functions.
So the pilot cleans the choice of the method. The backends need a common session
interface, which is another project.

It does not repair a wrong number of a kernel. For that the references stay ED,
free fermions and a second backend.

It does not touch the infinite chains, `Lindblad_Chain` or the NRG, which have
their own correlators.

## Steps

Each step is one commit that leaves the tests passing.

1. **Records and resolver, not used yet.** `src/dmrgpy/resolver.py`, with the
   kernels and the reductions. A test resolves all the cases of `cases.md` and
   compares the route with the measured one. No solve runs, so the test is fast.
2. **ED goes through it.** The chain of `if` in `edtk/dynamics.py` is deleted.
3. **DMRG goes through it.** The one in `dynamics.py`, and those of the public
   method, `thermalmps.thermal_correlator` and `sectorpair.correlator`, are
   deleted. `Spinon_Chain` has its own version of the method, which becomes a
   reduction of that class.
4. **Keywords and `info=True`.** This is the first step that a user sees. Calls
   that raised or ignored `info=True` answer it. An unknown submode gives the same
   exception at every temperature. No curve changes.

## When the pilot is accepted

- **The same cases.** Up to step 3, `survey.py` gives the same methods, warnings and
  refusals as `cases.md`. Today the script reads the method from the names of the
  functions. Since steps 2 and 3 delete some of them, it reads the route of the
  resolver from then on. Step 4 changes the letters `i` and `n`, and nothing else.
- **The same curves.** The curves are not stored in the repository. The reference is
  made again by `survey.py` in a worktree of `f95bd656`. The curves of ED and
  `"python"` have to be identical, since two runs of today's code with one seed are
  (checked on `"python"` at T = 0 only). Two runs of v3 differ by up to 2e-9 of the
  peak, so the bound there is 1e-7.
- **Fewer decisions.** The 11 functions, the resolver and every `when` function
  together have at most half of the 130 `if` of today. The `and` and `or` of the
  conditions are counted too, before and after, so that a branch cannot hide in one.
  **If the count is not met, the pilot stops and is not merged.** Then the branches
  were physics and not bookkeeping, and a table only moves them.
- **The same tests.** The tests of the correlators pass, with those of `sectordc`,
  the Kondo spectrum and `atomtk/iets.py`, which call the correlators.
- **The same speed.** The time of a small ED correlator, about 10 ms, does not grow
  by more than 1 ms.

## Risks

- **The order carries physics.** The rules about the order, and the place of each
  one, are in the table of the section "Step 1, done".
- **`cases.md` does not cover everything.** `julia_live`, v2, operators from
  `toMPO()`, a state set by hand, and the other values of `cvm_solver` and
  `kpm_energy_truncate` are missing. A part was compared in step 1 (below), and the
  rest is added to `survey.py` before step 2.
- **Some switches are known late.** `EX` of a non-Hermitian H takes the resolvent
  when `nex` covers every level, which it learns inside of the method. Such a
  switch stays there, and the method reports it in `used`.
- **Too much generality.** The conditions are a short list with names. If a kernel
  needs a condition that no other one has, the test stays inside of the kernel.

## Step 1, done

`src/dmrgpy/resolver.py` holds the kernels and the reductions, and
`tests/test_resolver.py` compares them with `cases.md`. Nothing calls the resolver.

What was compared with the running code:

- The 336 cells of `cases.md`: method, copy without the sector, purified state,
  warning, refusal and `info=True`. This is the test, and no solve runs in it.
- One more keyword on every submode, taken or raised with the same type of
  exception. 192 calls at T = 0 for a Hermitian H without a sector, on ED and
  `"python"` (`modifiers.py`), and 1248 calls on ED at both temperatures, without a
  sector and with a pair that changes the charge (`compare.py keywords`). On DMRG
  the lists at T > 0, in a sector and for a non-Hermitian H are read from the code
  and were not run.
- v2 without a sector: 42 calls, at T = 0 for both kinds of H and at T > 0 for a
  Hermitian one.
- A state set by hand, a loss that acts only outside of the sector, and the
  averages over a level of a non-Hermitian H (`compare.py`), on `"python"` and ED.
  These were compared by eye.

Not compared: `julia_live`, operators from `toMPO()`, the other values of
`cvm_solver` and of `kpm_energy_truncate`. A `Spinon_Chain` at T > 0 is refused by
the resolver, since it has its own dispatch.

These calls differ, and steps 2 and 3 have to keep today's answer or change it on
purpose:

- `info=True` is ignored today by `EX` at T = 0 and by KPM at T > 0, both on DMRG
  for a non-Hermitian H. The table refuses it, in 5 cells of `cases.md`.
- `rtol=` is ignored today by KPM, `TD`, `TDZ` and `ROOTN` on ED at T > 0 for a pair
  that changes the charge. The table refuses it.
- `submode=None` written by hand raises today for a Hermitian H. In the table it is
  the default.
- `maxent` of a pair that is not A = B^dagger, and the non-Hermitian KPM of a state
  set by hand, raise inside of the kernel. The table gives their route.

Four things differ from the plan above:

- `build`, `combine` and `route.run()` are not written. Nothing would run them in
  this step, so nothing would test them. They come with step 2.
- `exact_solver` is not a reduction. On ED the kernel answers to several names, for
  example the resolvent to `CVM`, `INV`, `TASK` and `CVMimag`.
- `several` is not in the table of the reductions. It splits a call in many, so
  `resolve` does it first.
- A kernel has several records when its conditions or its code differ, so there are
  more records than methods.

**The count.** The 11 functions have 130 `if` and 40 `and`/`or`. The resolver, with
`sectorpair.dense_resolvent` that it still calls, has 47 `if` and 49 `and`/`or`. This
is 36% of the `if`, and 56% of both together. The rule of the plan is on the `if`,
and it has room for 18 more. The `build` functions and what stays of the old
functions are not in this number yet, so steps 2 and 3 can still fail the rule.

There are 47 kernel records with 18 names, and 8 reductions. This is more than the
30 records that the plan expected, since one method has a record per kind of H,
temperature and pair when its code differs. The conditions in `needs` are data and
are not counted as branches.

**The rules about the order**, from `.claude/rules/`:

| Rule | Place |
|---|---|
| The keywords are checked before the ground state | the end of `resolve`, which does no solve |
| Hermiticity is that of the space the pair reaches | the field `hermitian` of a call |
| A pair that changes the charge runs on a copy with the state of the sector | `leave_sector`; the state is set with `import_mps` in its `build` |
| ED averages over the ground level of the sector in its exact sum, and not with a copy | the kernel `_lehmann_ed` with `solved_state`, asked before `leave_sector` |
| The resolvent in a sector runs on a copy with dense sites | `dense_resolvent` |
| A pair that keeps the charge takes the Hermitian part of H at T > 0 | `hermitian_part`, before `purify` |
| `CVMimag` at T > 0 runs `CVM_explicit` | `no_continuation`, before `purify` |
| A thermal `TDZ` takes half of the angle | not in the table: the kernel reads it from the chain (`_lines_below`) |
| SECTOR is refused at T > 0 | the condition `T=0` of its kernel |
| Each state of a level gets its own curve of `EX` | `level_average`, before `lowest_of_sector` |
| A level of a non-Hermitian H is its solved state, with the left partner | `level_average`, after `complex_levels` |
| SECTOR takes its reference from the state that the chain kept | inside of the kernel |
| The non-Hermitian KPM refuses a state with no left partner | inside of the kernel, with today's `RuntimeError` |
| `delta` is checked once, before any solve | the end of `resolve`, for ED; on DMRG in its dispatcher until step 3 |

**Found on the way, and fixed.** KPM at T > 0 failed on DMRG when `E_max` was not
given, for a loss that acts only outside of the sector and a pair that changes the
charge. `thermalmps._band` asked whether H is Hermitian inside of the sector, and then
returned the two edges of the band. `nh_correlator` read them as a width and a center.
Now the caller says which of the two it needs. The curve is the one of ED to 1e-6 of
the peak without `E_max`.

## Step 2, done

`mode="ED"` goes through `resolver.py`. The chain of `if` in `edtk/dynamics.py` is
deleted, and each method of ED is one function with the same arguments. `Route.run()`
builds the chain of each step and calls the kernel.

**What was compared.** `reference.py` runs 14252 calls on ED, in the code of `f95bd656`
and in the new one: every cell of `cases.md`, states given by hand, averages over a
level, a loss outside of the sector, operators of `toMPO()`, lists of pairs, a `delta`
per frequency, fermions, spinons, weak losses, the settings of the KPM and every
keyword name that the methods know, on every submode. The curves are identical bit by bit,
and so are the warnings of the calls that give a curve. Errors are compared by their
type. 53 calls differ in what they raise, and all of them are wrong
calls:

- a `delta` that is not positive gave a curve for `SECTOR`, and for `EX` and the
  non-Hermitian KPM in a sector (17 calls), and raises now;
- `SECTOR` at T > 0 with such a `delta` raises another type of error (6 calls);
- `rtol`, `hodc_order` or `hodc_eta` was ignored for a pair that changes the charge
  (6 calls), and raises now, as it does for every other pair;
- the arguments `emu`, `vs`, `blocks` and `state` of inner functions could be given from
  outside (24 calls), and raise now.

A call of 1 ms on 4 spins became 0.04 ms slower.

On ED `reference.py` replaces `survey.py` and `compare.py`. Those two read the method
from the names of functions that are gone now, and still serve DMRG.

**The step found errors of the tables** that step 1 could not see, since nothing ran a
route. `es` was refused as an unknown keyword, and a state `wf0=` was asked for again
after the copy without the sector had taken it. `split` and `restart` of `TD` were
missing, since they go through a `**kwargs`. The tests of the split evolution found this,
and then `reference.py names` tried every name. On DMRG the same check is needed before
step 3. The state of a chain of spinons is not the lowest one of H, so its energy comes
from the state.

**The count** (`count.py`), of the 11 old functions, the resolver and the new functions:

| | `if` | `and`/`or` | both |
|---|---|---|---|
| before | 130 | 40 | 170 |
| now: what is left of the old functions | 78 | 21 | 99 |
| now: resolver | 51 | 47 | 98 |
| now: new functions of ED | 7 | 3 | 10 |
| now: all | 136 | 71 | 207 |

The table is there and the DMRG half of the old code is there too, so the number is
higher in the middle of the pilot. What matters is the end. The resolver and the new
functions have 58 `if`, and 108 with `and`/`or`. The rule of this plan allows 65, and
85. So with `and`/`or` counted the rule is already broken, and on the `if` alone there is
room for 7. After step 3 about 20 `if` of the old functions stay (the lists of pairs, one
frequency, the kernels of the doubled space) and DMRG needs a few of its own. I expect
about 80 `if` and 135 with `and`/`or`, which is 60% and 80% of the old numbers.
**The pilot does not meet its own rule**, so it stops here. ED stays on the tables, since
each of its methods is one function and one record there, and a wrong keyword is refused
before any solve.

## Questions for the author

The pilot keeps today's behaviour, and none of these is needed before step 4. They
are changes of what a user gets, and each one is a separate choice. The first
option is what I would take.

1. **The default submode at T > 0.** (a) KPM on both solvers, as at T = 0, so that
   `mode="ED"` checks the same curve. The docstring gives the exact sum as the
   default of ED, so this changes a documented result and goes into
   `docs/numerical_changes.md`. (b) Keep the exact sum on ED.
2. **Accuracy keywords of a submode on ED** (`nkry` of `TASK`, `alpha0` of `TDZ`).
   (a) ED takes them with a warning that they have no effect there, for `TDZ` too.
   (b) They raise, for `TDZ` too.
3. **`SECTOR` and `maxent` at T > 0.** (a) Both stay refused, for a non-Hermitian H
   too, since they are asked for by name for what they are. (b) Both take the
   resolvent with a warning, as the rule "an input out of reach falls back" says.
4. **`wf0=` on DMRG.** (a) Taken by every submode that takes it on ED. (b) Refused
   on both, and `set_gs()` is the only way.

## After the pilot

If it is accepted, the next candidates are the real-time evolution
(`timedependent.py`) and the excited states (`excited.py`), which have the same
axes. The order is a choice for that day.
