# The reduction of the test suite to physics checks (2026-12-13)

The question was which tests we can remove so that the suite still checks that the physics
of dmrgpy is correct, and runs in a fraction of its old time. The plan, with the eight picks
of the author, is `docs/test_suite_reduction_plan.md`. This record says how the tests were
sorted, what the suite is now, what is left untested on purpose, and the gaps found on the
way. A removed test comes back with `git show <sha>^:tests/<file>`, where `<sha>` is the
commit of this record.

## The default suite and the full suite

There are now two suites. The default suite is `pytest tests`, and it is the one every
change runs. The full suite is `DMRGPY_FULL_SUITE=1 pytest tests`, the sweep before a
release. The difference is the list `tests/full_suite.txt`, read by `tests/conftest.py`: one
node id per line, a function or one parametrized case. A node id named on the command line
always runs. The list holds three kinds of tests:

- the `itensor_version=2` and `julia_live` cases, beyond one case per capability row, which
  stays in the default suite (pick 3);
- the heavy v3 and `"python"` tests whose property a smaller default test already checks;
- the full size of a test that runs shrunk in the default suite (pick 8).

As before, `-k "not julia_live"` skips the Julia cases when no Julia code changed.

## How the tests were sorted

The baseline ran the whole suite on Triton Cascade Lake nodes, one core per task, with the
time of every test written as it ran. Without `julia_live` it is 195 minutes in five tasks,
and the `julia_live` cases are 41 minutes in three tasks. Two tests failed there, and both
were kept by the sort (see the gaps below).

Each of the 3109 test functions then got one tier and one action from a reading of its code,
by eight agents, one per topic group, with the rule lines of `CLAUDE.md` that name its file
and the capability rows of `src/dmrgpy/capabilities.py`. The tiers are those of pyqula, read
for dmrgpy: core (agreement with ED or a second backend, an exact limit, a sum rule, a
symmetry, a paper), redundant (the same check on one more model, size or backend), guard of
the physics (a refusal or a warning that prevents a wrong number, one case per mechanism),
api and legacy (wording, aliases, return shapes, the content of examples), and
infrastructure. Every removal names the kept test that covers it, and a script checked that
every cover exists and is kept, that every gate test and every conformance probe is kept,
and that every file a `CLAUDE.md` rule names keeps a pinning test.

The first sort left 113 minutes in the default suite, of which about 50 minutes were tests
that the plan protects. So a second pass, ranked by measured seconds, decided the heavy
tests: shrink where the property still shows at a smaller size, then the slow tier for what
is still above about 10 seconds. The same pass read every removal again, with the code of
the removed test and of its cover but not the reasons of the first reader, on Fable for the
Kondo, NRG, YSR, resolvent, non-Hermitian and METTS groups and on Opus for the rest. It
disputed 55 of about 1500 removals, and all 55 were taken without a read by the author,
since each restores a cheap test or moves one to the slow tier and so keeps more physics.
After the edits, every deleted function has its cover in the default suite but 21, whose
cover runs in the slow tier only; almost all of them are device, JAX or refusal tests. Four shrinks failed their bounds at the smaller size on the
first measured run and went back to their old size: the two Anderson heads of
`test_ysr_chains_on_metal.py`, the anticommutator sum rule of
`test_sector_spectral_function.py` and the 8-site case of `test_excited_sweep_stop.py`.

The golden values of `tests/reference_data.py` are gone with the file (pick 5): its three
users now compare against ED, a dense matrix or free fermions computed in the test.

## Before and after

The minutes are on one Cascade Lake core, without `julia_live`. "After" is the default
suite, measured in the run before the four failed shrinks were reverted (22.4 minutes);
the two runs after the reverts took 26.6 and 25.2 minutes, on other nodes.

| tier | tests before | minutes before | tests after | minutes after |
|---|---|---|---|---|
| core | 3039 | 136.0 | 1633 | 17.2 |
| guard of the physics | 1512 | 21.1 | 749 | 3.6 |
| infrastructure | 181 | 5.7 | 163 | 1.3 |
| redundant | 662 | 24.7 | 30 | 0.2 |
| api | 462 | 6.4 | 22 | 0.1 |
| legacy | 163 | 1.5 | 7 | 0.0 |
| total | 6019 | 195.4 | 2609 | 22.4 |

A test here is one executed case. The few redundant and api tests left in the default suite
are cases of a function whose other cases are core.

| | before | after |
|---|---|---|
| collected tests | 6347 | 3314, of which 2660 in the default suite |
| test files | 349 | 340 |
| lines under `tests/` | 83491 | 69694 |
| default suite, one core | 195 min | 25 to 27 min, in two runs |
| slow tier without `julia_live` | | 56 min, in two tasks |
| every `julia_live` case | 41 min | 26 min |

Note that, as in pyqula, the time was in the redundant physics and in the heavy core tests,
not in the api tests, which were many but cheap.

## What is left untested on purpose

- Error wording, exception types beyond one case per mechanism, aliases, renamed keywords,
  return shapes, and the content of `examples/` (the old `test_audit_2026_09_examples.py`).
- The memory and allocator models of the speedups, except where a rule of `kondo.md` names
  a constant; the counts of a saving where no rule says "do NOT".
- The non-strict xfails of two open problems (the `qndmrg` block route on the Kondo
  impurity and the v3 Hubbard chain in a field at odd filling), which could never fail.
- In the default suite, the cell `dynamical.rootn` on `"python"` of the conformance probe
  (30 s), and the large-size checks that are now in the slow tier, among them the
  gate test `test_nrgclustermps_api.py::test_cluster_poles_against_the_exact_shell`, the
  v3 against `"python"` cluster curve, the hand-over of a flipped head, the triplet head of
  the spin route, the STM spectrum after a new Hamiltonian, the device flow of the
  leading-log route and the surrogate dimer near a parity degeneracy. The rule lines of
  `CLAUDE.md` whose pin is there say "full suite only", and `.claude/rules/kondo.md` lists
  its own.
- Whether a shrunk test still fails on the bug it guards. Each shrink was argued from the
  finding by reading, and each passes at its new size, but none was run against the code
  from before its fix.

## The second step (2026-12-31)

The suite had grown from 2660 to 6239 tests without `julia_live`, since every hunt adds its
regressions, and it was above the 30 minutes. The author moved 50 tests to
`tests/full_suite.txt` and chose to count the 30 minutes as waiting time with two processes
at once. The two processes are `python run_tests.py -j 2 -k "not julia_live"`: each one takes
the next test file that the other has not taken, so a file runs in one process only.

| why the test moved | tests | what stays in the default suite |
|---|---|---|
| another case of the same function stays | 29 | the same check on another model, temperature or setting |
| another test covers the property | 10 | that test |
| one backend of two stays | 8 | the same check on the other backend |
| the larger size of a gate test | 3 | the check against ED at a small size |

Measured on Triton on 2026-12-31 (job of commit cf081c7c, one Cascade Lake node, v2 and v3
compiled, without `julia_live`): 6193 tests in 58.0 minutes with two processes (four more than on the
workstation, those of `test_nrgdevice.py`), so about 115
minutes of one core. On the same nodes the suite was 25 to 27 minutes on 2026-12-13 and 56
minutes on 2026-12-20, one process each. The 50 moved tests all passed
in the same job and took 12.0 minutes in one process. So the suite is above the 30 minutes
there, and the author set the limit to one hour on these nodes. The two processes together used 4.9 GB. The two processes ended within two seconds of each other. On
the author's workstation a heavy test takes about half the time (median of 332 tests of 2 s
and more), but the whole suite with two processes was not timed there.

One test failed in that run,
`test_audit_2026_12_10_sector_leak.py::test_a_truncated_solve_ends_exactly_in_its_sector`. It
asked that one draw of eight leaks out of its sector by itself, which depends on the rounding
of the processor. It now adds a leak of known weight and passes on both computers.

What the default suite does not check any more:

- Three gate tests of `src/dmrgpy/capabilities.py` run in the full suite only, each one a
  comparison of two solvers at a larger size: `test_many_body_dos.py` and
  `test_audit_2026_12_06_leads2.py` on v3 against `"python"`, and `test_nrg_pairing_stm.py` on
  the NRG route against DMRG. The fourth of this kind, in `test_nh_filter.py`, moved too.
- The surrogate dimer with an exchange between its two spins, and the same dimer on v3
  (`test_ysr_parity.py`).
- One backend of two for a charge gap next to pairing, the free fermions with loss of
  `lindblad.py`, the non-Hermitian states at a truncated bond dimension, the sketched anneal
  at 20 sites, a state of another session, the bonds of zero weight, and the warning of a
  Lanczos that has not converged.
- The session operations of the sketch between NumPy and JAX in one test, and the
  non-Hermitian KPM on a device.

Each rule line whose case moved says so. The choice was made mostly from the docstrings and
the parameters of the tests, and no moved test was compared with its cover on a broken code.

## Gaps found on the way

These were found by the readers and are not fixed here.

- Two baseline failures. The `julia_live` cell of the four-point conformance probe is off by
  2.5e-3 on entries that are zero in the ED reference, in 2 of 2 runs; it is in
  `KNOWN_DISAGREEMENTS` for the author. The v3 case `[v3-1]` of
  `test_audit_2026_11_21_nh.py::test_default_nh_gs_energy_is_the_level_of_smallest_real_part`
  gave -0.9765 against -1 in the baseline run on Triton, and passed in the two later runs
  there and in 3 of 3 runs on the workstation. In the last run of the default suite,
  `test_idmrg_product_state_trap.py::test_lands_on_the_exact_free_fermion_answer[python]`
  missed the exact density by 0.04 against a bound of 0.03; it passed in the two runs
  before, and in 20 of 20 seeds on the workstation. Both are intermittent and older than this
  work, and the cause is not known. Measured on Triton afterwards: the trap test fails in 7
  of 100 seeds (39, 60, 62, 63, 65, 72, 91), and the v3 case in 1 of 20 fresh processes,
  although it sets its own seed. On the author's pick both failing cases were removed the
  same day: the `"python"` case of the trap test, so it runs on v3 only, and the `[v3-1]`
  case of the NH test, which keeps its three other cases. The trap fix on `"python"` and
  the NH level choice on v3 at that seed are therefore not checked any more.
- Capability rows with a thin check: `dynamical.kpm_non_hermitian` and `dynamical.maxent`
  have no v3 physics test outside the conformance probe, `dynamical.rootn` on DMRG is
  checked on v3 only, `dynamical.ex` on `"python"` only by a warning, and
  `dynamical_structure_factor` on v3 by agreement with `"python"` only.
- Methods with no capability row: most of `ysr`, `nrgthermo`, the open Wilson chains, the
  Lindblad chain, `get_fidelity`, `get_heff`, `meanfield`, and the IETS entry points.
- The joined basis at a finite field has no test of the error it removes; the
  `TAIL_WEIGHT_TOL` certificate and `cluster_poles(sector=)` on a real head lost their only
  test; `test_open_wilson_chain.py` checks the boson bath factor by reading source text.
- On infinite chains, the native spinful correlator has no test, and the v3 check of a
  three-operator term across the cell is at 5e-2, which by its own docstring cannot catch a
  dropped string.
- No site or pair entropy of a v3 or `"python"` MPS is checked against ED (the Bell pair is
  two sites, where v3 falls back to ED), and no `"python"` parafermion energy is checked.
- `test_audit_2026_09_25b_nh.py::test_certificate_passes_a_converged_run_in_small_units`
  looks for "Warning" in stdout, while the certificate warns by `RuntimeWarning`.

## The rule from now on

A new test checks physics only, the default suite stays under one hour with two processes
at once on a Triton Cascade Lake node, and a new test may replace an old one that it covers
(the author's pick of 2026-12-13, as in pyqula, with 30 minutes on one core; the hour and the
two processes are the picks of 2026-12-31). At 58 minutes there is almost no margin, so a new
test of more than a few seconds replaces an old one or goes to the full suite. A heavy check gets a small default case, and its full size goes into
`tests/full_suite.txt`. A hunt still writes `test_audit_<date>_<cluster>.py`, with physics
tests only and one case per refusal.
