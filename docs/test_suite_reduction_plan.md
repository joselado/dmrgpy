# Plan: reduce the test suite to the tests that check physics

The question is which tests we can remove so that the suite still checks that the physics of
dmrgpy is correct as it is now, and runs in a fraction of its present time. Tests of legacy
behaviour, aliases, renamed keywords, error wording and return shapes are not needed. This is
the same cleanup that pyqula did on 5 December 2026 (commits `23fbd71e` and `d7af2b8d`, record
`future_development/test_suite_reduction.md` there), adapted to what is different here. It was
carried out on 2026-12-13; the record of what was done is `docs/test_suite_reduction.md`.

## What pyqula did

pyqula had 6106 tests and about 62 minutes at four threads. Every test function got one tier
and one action (keep, keep N of its parametrized cases, or remove), from a reading of the code,
and then the measured time of each test was attached. The tiers were:

- core: a physical invariant that no other kept test checks (an analytic limit, a sum rule, a
  symmetry, two independent methods that agree, independence from the initial guess, a paper);
- redundant: physics that a kept test already checks, removed;
- guard-physics: a refusal that prevents a silently wrong number, thinned to one case;
- api and legacy: error wording, unknown keywords, aliases, registries, return shapes, removed
  but for the only test of a mechanism.

Each removed test named the kept test that covers it, and the names were checked across all
folders. The suite ended at 1272 tests and 18 minutes. Note that the time was in the redundant
physics and in the examples, not in the api tests, which were many but cheap. The rule that
followed is locked in pyqula's `CLAUDE.md`: a new test checks physics, the suite stays under 30
minutes, and a new test may replace an old one that it covers.

## Where dmrgpy is today

- 355 test files, 83 thousand lines, 6347 collected tests, 344 of them `julia_live`.
- About 2.7 hours on one core for the whole suite. There is no per-test timing: the last
  attempt to record one stopped at 71% without durations.
- 114 `test_audit_*` files, 27 thousand lines, one per fix cluster of the hunts.
- 875 `pytest.raises` and 118 `pytest.warns`; 490 of the raises match an error message.
- Most physics tests run on several backends (ED, v2, v3, `"python"`, `julia_live`) through
  `parametrize` or `_helpers.energy_ed_v2_v3`.
- No test runs the `examples/`; `test_audit_2026_09_examples.py` only checks their content.

## Where dmrgpy differs from pyqula

These six points decide most of the sorting, so the plan treats them explicitly.

1. **The audit tests are not "narrow past bugs".** In pyqula a regression of a past bug was
   redundant. Here an audit test pins a fix of a silently wrong number, and `CLAUDE.md` says
   "do NOT loosen it to quiet a test" for several of them. So they are sorted function by
   function, like the others: a wrong number checked against ED or a second backend is core, a
   refusal or a convergence warning that prevents a wrong number is guard-physics, and a typo,
   an exception type or a message is api.
2. **A refusal is often physics here.** Several hunts found that an ignored keyword gave a
   silently wrong number (the constructor allowlist `sites.SETTINGS`, the `**kwargs` of the
   DMRG `vev`, `summps`, `applyoperator`). So the count of `pytest.raises` is not the api count.
   One case per mechanism is kept, not one per method.
3. **Tests are referenced by name.** The 161 test files named in `CLAUDE.md` and
   `.claude/rules/*.md`, the `**Status**` lines of `docs/audit_*.md`, the `gate=` node ids of
   `src/dmrgpy/capabilities.py` and the hole-hunt skill all point at tests. Note that
   `tests/test_capabilities.py::test_a_stable_row_names_its_gate_tests` fails when a gate node
   id does not exist, so a gate test cannot be deleted without editing its row.
4. **The coverage criterion can be mechanical.** pyqula kept at least one test per user-facing
   feature by reading. Here the feature table exists: every row of `capabilities.py` keeps at
   least one physics test on v3 and one on `"python"`, and the validation gate of a row (ED on
   two models and a second MPS backend at larger size) stays intact.
5. **The backend parametrization is the main axis to thin.** v3 and `"python"` must agree by
   principle, v2 is frozen, and `julia_live` is best effort with a test cost dominated by JIT.
   How many backends each physics test keeps is a decision for you (see the picks).
6. **There is no timing to start from.** The first step measures every test, and records
   the failures of today, so that a deletion cannot hide a failure.

## The steps

### Step 1. Baseline run with timing

The whole suite without `julia_live`, with `--junitxml` (the time of every test) and
`--durations=0`, BLAS pinned to one thread, sharded by file into about six groups of 30
minutes or more. It runs as a Triton array (the repo copy on `$WRKDIR/calculations/test_baseline`,
`-p no:importnb`, numpy imported before dmrgpy) or on d22; not by subagents. The `julia_live`
cases run in a second job with the Julia environment of `$WRKDIR/julia_dmrgpy`. The output is
one table: node id, file, seconds, outcome. Failures found here are listed and fixed or
recorded before any cut, since the full suite did not run on the last commits.

### Step 2. Sort every test function

Every test function gets one tier and one action, written as one row of a TSV:
node id, tier, action (keep, keep N cases, remove), the kept test that covers it when it is
removed, the durable rule or capability row it pins when it pins one, and its seconds from
step 1. The tiers are pyqula's, with these dmrgpy readings:

- core: agreement with ED or with a second backend, an exact limit (free fermions, a product
  state, a Bethe ansatz energy), a sum rule of a spectral function, a symmetry, independence
  from the random start (over several seeds, the package principle), a paper benchmark;
- redundant: the same check on one more model, size or backend that adds no property;
- guard-physics: a refusal or a warning that prevents a wrong number, one case per mechanism;
- api and legacy: message wording, exception types beyond the one case, aliases, return shapes,
  the content of examples, timing tests that are not a rule of `CLAUDE.md`;
- infrastructure: the installer, the wheel, the import time (`test_python_overhead.py`), the
  capability table; kept when cheap, since they are the only test of the build.

Protected by construction, and so always kept: the gate tests of `capabilities.py`,
`test_capabilities.py`, the probes of `test_capability_conformance.py`, and for each durable
rule of `CLAUDE.md` at least the function that pins it.

The sorting is a reading task. I propose a workflow of 8 agents on Opus, each owning about 45
files and writing its own part of the TSV, read and write only, with no code run (your rule
for workflows). The lead runs everything. You chose this route (pick 7).

### Step 3. Mechanical checks by the lead

A script over the TSV checks that every "covered by" names a kept test, that every protected
test is kept, that every row of `capabilities.py` keeps a physics test on v3 and on
`"python"`, and sums the kept minutes. pyqula found one broken link in this check.

### Step 4. Second read

A different agent reads the remove list with the code of the removed and the covering tests,
and not the verdicts of step 2. It runs on Fable for the parts where the physics is hard (the
Kondo and NRG routes, the non-Hermitian levels, the METTS guards, the resolvent certificates),
and on Opus for the rest. Its disagreements go to you as a short list.

### Step 5. Apply

The removals are applied by file ownership, by agents that edit only, after the unmerged
branches that touch `tests/` are merged or dropped (see below). Parametrizations are shrunk in
place, keeping the cases each reason names. The v2 and `julia_live` cases beyond one per
capability are marked to run only with `DMRGPY_FULL_SUITE=1` (one marker and a few lines in
`tests/conftest.py`), and the three users of `tests/reference_data.py` get their physics
checks before the file goes. The lead runs the touched files, then the whole
suite, and measures its new time on an idle machine.

### Step 6. References and record

- `CLAUDE.md` and `.claude/rules/*.md`: every rule line that names a removed or merged file is
  updated, and the test count and the suite time are recounted.
- `capabilities.py`: the `gate=` ids that moved.
- The audit records are history: their `**Status**` lines stay as written, and the new record
  says that `git show <sha>:tests/<file>` recovers a test removed on that day.
- A record `docs/test_suite_reduction.md` in the shape of pyqula's: how the tests were sorted,
  the table of tiers with tests and minutes before and after, what is left untested on purpose,
  and the gaps found on the way.
- The rule of pick 6 is locked in `CLAUDE.md`, the hole-hunt skill and the new-example skill,
  with your words and the date.
- One or a few commits; the push waits for your go, as always.

## Before starting

Many local branches still show commits ahead of `master` after the history scrub of
2026-12-11, and about thirty of them touch `tests/` (among them `night/cluster-su2`, the
`night/cluster-*` series and `fix-v3-sector-start`). Most are probably merged under a new
SHA. A mass edit of `tests/` conflicts with every one that is not, so we list the ones with
work still unmerged and settle each first.

## The picks

You answered these on 2026-12-13, one at a time.

1. The time target of the whole suite without `julia_live`: 30 minutes on one core, plain
   pytest with no new dependency (your pick of 2026-12-13).
2. The audit regressions: sorted function by function as above, kept in their files, with the
   pinning test of each durable rule kept (your pick of 2026-12-13).
3. The v2 and `julia_live` cases: one case per capability in the default suite, and all of
   them with `DMRGPY_FULL_SUITE=1`, the sweep before a release (your pick of 2026-12-13).
4. A removed test of v3, `"python"` or ED is deleted; git and the record keep the way back
   (your pick of 2026-12-13).
5. The golden values of `tests/reference_data.py` are replaced by physics checks: the energies
   against ED, the Jordan-Wigner terms against a dense matrix or free fermions, and the file
   goes (your pick of 2026-12-13).
6. pyqula's rule is locked here too, in the Tests part of `CLAUDE.md`, the hole-hunt skill and
   the new-example skill: a new test checks physics only, the suite stays under 30 minutes on
   one core, and a new test may replace an old one it covers. A hunt still writes
   `test_audit_<date>_<cluster>.py`, but only physics tests and one case per refusal
   (your pick of 2026-12-13).
7. Step 2 runs as a workflow of 8 Opus agents, read and write only, followed by the second
   read of step 4 (your pick of 2026-12-13).
8. The baseline of step 1 is 195 minutes without `julia_live` on Triton Cascade Lake nodes,
   and the sort of step 2 left 113 minutes in the default suite, of which about 50 minutes
   are tests the plan protects (gate tests, conformance probes, the pinning test of each
   rule, 14 minutes of them JAX tests compiling on the CPU). So the target and the
   protection conflict. The heavy tests are first shrunk where their property still shows
   at a smaller size, one JAX test stays in the default suite, and what is still above
   about 10 seconds is marked to run only with `DMRGPY_FULL_SUITE=1`, like the v2 and
   `julia_live` cases (your pick of 2026-12-13, "shrink, then slow tier").
