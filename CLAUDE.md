# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with
code in this repository. It holds what every session needs: how to build, how
to test, the architecture, and the rules the audits taught. The detail that
only matters for one part of the codebase is in a rule file under
`.claude/rules/`, loaded only when a file it covers is read, written or
edited:

- `cpp-backend.md`: the pybind11 extension, `mpscpp2/` and `mpscpp3/`.
- `pyitensor.md`: the pure-Python backend, its MPO builder and its GPU rule.
- `infinite-chain.md`: iDMRG and VUMPS on both backends.
- `kondo.md`: `kondospectrumtk/`, YSR, the NRG routes and ESR-STM.
- `multioperator.md`: the canonical form and the Hermiticity proof.
- `session.md`, `thresholds.md`, `dynamics.md`, `non-hermitian.md`,
  `thermal.md`, `mps-algebra.md`: the bodies of the durable rules of the
  audits, by the part of the code each one guards.
- `install.md`, `packaging.md`, `benchmarks.md`: `install.py` and
  `installtk/`, the PyPI wheel, and `benchmarks/`.
- `guide.md`: the user guide: its structure and the reader's path, what a
  page contains, what stays out and where it goes, and the checks before a
  guide change is committed. It loads with `docs/guide/`, `mkdocs.yml` and
  `docs/figures/`.

A rule file loads when the Read, Write or Edit tool touches a matching
file, not when a shell command prints it, so a session that reads with
`cat` or `sed` opens the matching one by hand before touching those files;
a pointer at the place each used to live says where it went. The history of
every fix, with its repro and its reviewer, is in `docs/audit_*.md`, and
the ledger of every result that changed is `docs/numerical_changes.md`.

## What this is

DMRGPY is a Python library for quasi-one-dimensional spin chains, fermionic
systems, parafermion and bosonic models using matrix product states (MPS).
It exposes a single Python API (`src/dmrgpy/`) backed by interchangeable
solvers per calculation:

- **DMRG**, executed in-process via a pybind11 extension over ITensor
  (C++, either v2 or v3, see below), via a pure-Python reimplementation
  (`itensor_version="python"`), or via a live Julia/ITensors.jl backend
- **ED** (exact diagonalization), a pure-Python fallback used for small
  systems, for cross-checking DMRG results, and automatically whenever the
  C++ extension is not compiled

The Python layer is what this project actually develops. The C++/ITensor
backends under `src/dmrgpy/mpscpp2/ITensor/` (ITensor v2) and
`src/dmrgpy/mpscpp3/ITensor/` (ITensor v3) are vendored copies of the
ITensor library maintained upstream: treat them as black boxes, not code to
read or modify here. Read them only if some feature does not work with the
`mpscpp2`/`mpscpp3` code and you need to figure out why.

## Install / build

There is a `pyproject.toml`, but it is only for building the PyPI
distribution (see "Packaging / PyPI" below); it is not how this repo is
developed. For development the project is used from `src/` via a path added
to `PYTHONPATH` (or a symlink into `site-packages`), which is what
`install.py` sets up; there is no `setup.py` and no editable install.

```bash
python install.py                    # compiles ITensor v3 (mpscpp3) + its pybind11 extension
python install.py --itensor-version=2    # compiles ITensor v2 (mpscpp2) instead
python install.py --itensor-version=both # compiles both v2 and v3 backends
python install.py --gpp=g++-6        # use a specific compiler (needs g++ >= 6, LAPACK/BLAS)
python install.py --doctor           # only the requirement checks, no multi-minute ITensor build
python install.py --extension-only   # after a C++ edit: rebuild only the extension, not ITensor
python install.py --build-only       # build and self-test, change nothing outside this checkout
python -m dmrgpy.doctor              # which backends load in this session, and how each was built
python install_julia.py              # alternative: Julia backend instead of/alongside C++
```

`install.py` first checks every build requirement by a real trial compile
and link (`installtk/requirements.py`), and only then compiles the vendored
ITensor and the `pybind` target of the backend that `--itensor-version`
selects (`installtk/install2.py`). The compiler and the LAPACK/BLAS are
each found by a cascade of candidates, a conda compiler first under a conda
Python, and `pybind11` is installed with `pip` if it is missing. The
build ends with a self-test in a fresh process, and ITensor is rebuilt
only when its sources or the configuration changed (`--force`). The
details are in `.claude/rules/install.md`, which loads with `install.py`,
`installtk/`, `cppext.py`, `buildinfo.py` and `doctor.py`. There is no
lint config, and the only CI is the build of the user guide.

A C++ change is not tested until the `.so` has been rebuilt
(`python install.py --extension-only`); dmrgpy warns at import when the
`.so` is older than its sources, and when one is there and does not load.
To test the installer itself, use a worktree and `--build-only`: a plain
`python install.py` rebuilds the working `.so` and links into
site-packages.

## Packaging / PyPI

`pyproject.toml` builds a **pure-Python** distribution (`python -m build`):
the ED backend, the `itensor_version="python"` backend and the Julia
bridge, with no C++ at all. Users who want the compiled backends clone the
repo and run `install.py`. The release steps and what is load-bearing in
`pyproject.toml` are in `.claude/rules/packaging.md`, which loads with
`pyproject.toml`, `release_pypi.py`, `.gitignore` and `juliapkg.json`.
Three of its rules matter outside those files:

- `numba` is a core dependency, not an extra: `edtk/dynamics.py` and
  `kondospectrumtk/` decorate their kernels with it at module level,
  without a fallback. It is off the import path of a chain since
  2026-12-06 and should stay off it (0.1 s; `test_python_overhead.py`).
- Every module in the wheel must byte-compile, and the wheel says
  `OS Independent`: the ED and `"python"` backends run on Windows, so a
  shell command in their code path breaks that.
- `.gitignore` has an unanchored `julia*` pattern, so a new file or folder
  whose name starts with `julia` is ignored unless it is un-ignored, as
  `src/dmrgpy/juliapkg.json` is.

## Running / verifying changes

`tests/` is a real pytest suite. Run it with `python run_tests.py` from the repo root (a thin wrapper: `pytest tests`
from the repo root, then `clean.py`) or plain `pytest tests`.
`tests/conftest.py` inserts this checkout's own `src/` at the front of
`sys.path`, so pytest always exercises the current working tree's code,
never a stale `site-packages`/symlinked checkout (see the worktree pitfall
below). `tests/_helpers.py`'s `energy_ed_v2_v3`/`vev_ed_v2_v3` are the
standard way most tests cross-check ED against DMRG on the C++ backends (a
`versions=` kwarg lets a test opt a specific `itensor_version` out; it
covers `(2, 3)` only, and the pure-Python backend is tested by the dozens
of files that parametrize their own `itensor_version` instead).
A test compares against a reference computed in the test (ED, a second
backend, a dense matrix, free fermions, an exact limit) rather than a
golden value; `tests/reference_data.py` went on 2026-12-13 for this
reason. When a test's assertion is against exact DMRG/ED agreement, prefer `pytest.approx(..., abs=1e-6)`-style tolerances
over exact equality, since DMRG is iterative. The audits' regressions live
in `tests/test_audit_<date>_<cluster>.py`, one file per fix cluster; each
`**Status**` line in the matching `docs/audit_*.md` record names the test
that pins it (a test removed on 2026-12-13 comes back with `git show`, see
`docs/test_suite_reduction.md`).

**Two suites: the default and the full** (the author's picks of
2026-12-13, record in `docs/test_suite_reduction.md`). `pytest tests` is
the default suite, 2660 tests and about 25 minutes on one core without
`julia_live`; `DMRGPY_FULL_SUITE=1 pytest tests` is the full suite, 3314
tests, the sweep before a release. The difference is
`tests/full_suite.txt`, read by `tests/conftest.py`: the v2 and
`julia_live` cases beyond one per capability row, the heavy v3 and
`"python"` tests whose property a smaller default test already checks,
and the full size of each test that runs shrunk by default. A node id
named on the command line always runs. A rule line below that says
"full suite only" has its pinning test there. **The rule for every new test**,
pyqula's rule, locked here on 2026-12-13: a new test checks physics only
(agreement with ED or a second backend, an exact limit, a sum rule, a
symmetry, a paper; for a refusal, one case per mechanism, and never
error wording, aliases or return shapes), the default suite stays under
30 minutes on one core, and a new test may replace an old one that it
covers. A heavy check gets a small default case and its full size goes
into `tests/full_suite.txt`.

**`itensor_version="julia_live"` tests only need to run when a change
touches Julia code** (`mpsjulialive/`, any `*.jl` file, or a shared entry
point like `manybodychain.py`/`infinitechain.py` that dispatches into that
backend). These tests carry a large, mostly fixed cost unrelated to what
they are testing: `juliacall`'s JIT compiles each distinct Julia function
signature the first time it is called in a process, and this compile cost
dominates wall time regardless of how small the test's own parameters are.
Confirmed directly by isolating a `julia_live` `metts_dynamical_correlator`
call down to `nsamples=1`, `nwarmup=1`, `nt=1`: it still took ~73s, almost
entirely JIT, against ~27s of genuine algorithmic work for the same call at
its normal (nsamples=40) parameters once the function was already warm.
Reducing test parameters further cannot buy back that fixed cost, and it is
paid independently by every distinct Julia function signature exercised
across the whole suite, which is why the full suite's slowest handful of
tests are almost all `[julia_live]`-parametrized. For a change that does not
touch Julia code at all, skip them locally with
`pytest tests -k "not julia_live"` (the parametrize id `julia_live` appears in every such test's
node id); run the full suite including `julia_live` before finishing work
that does touch Julia code, or before a release.

**Subagents do not run the full suite; only the main session does** (the
author's rule of 2026-12-02: "sub-agents do not run full tests. The full
test can only be run in the main session"). The default suite is about
25 minutes on one core and the full suite about 80 minutes (both
without `julia_live`), and an agent is one Python process. An agent runs its
new tests and the tests of the files it touched, and reports; every
agent brief says so, and no brief asks for a run over the whole suite,
also not as a measurement. The main session runs the full suite when
the push gate below asks for it.

The `examples/` directory (100+ self-contained scripts, one per physical
model or feature, organized into thematic subfolders) is a second,
complementary regression surface: broader and more exploratory than
`tests/` (most scripts just print and plot rather than assert), but
covering more ground (every physical model, every dynamical-correlator
submode, every backend combination including `"python"`). Some
`examples/*/*/main.py` scripts do use real `assert`s and are meant as
regression tests in the same spirit as `tests/` (e.g.
`time_evolution/tdvp_VS_ED_time_evolution`,
`backend_comparison/backend_switch_consistency`,
`finite_temperature/thermal_purification_VS_exact`,
`staticcorrelators/static_correlator_VS_ED`,
`entanglement/entanglement_entropy_VS_ED`,
`dynamical_correlator/dynamical_correlator_VS_ED`). To run one:

```bash
cd examples/readme_examples/static_correlator_S12 && python <script>.py
```

`examples/readme_examples/` mirrors the snippets shown in `README.md`.
`examples/backend_comparison/` and the `v2_VS_v3_*`-named examples inside
each theme folder directly compare the ITensor v2 and v3 C++ backends
against each other (same script, both `itensor_version`s, small systems),
the fastest way to check a `mpscpp3` change did not diverge from
`mpscpp2`'s numerics. One rule if you use one as a template: pin the sweep
schedule inside the script instead of inheriting the library defaults
(`boson_models/v2_VS_v3_boson` inherited them and its `assert` fired
non-deterministically; it now pins `nsweeps=80`/`maxm=100`, 2026-09 audit
#24). After running examples, `python clean.py` recursively removes
generated working directories (`.mpsfolder`, `.pychainfolder`,
`.dmrgfolder`) and stray `ERROR`/`*.OUT` files from the tree.

**Examples should plot, not just print/assert.** What sets `examples/`
apart from `tests/` is that a human is expected to look at the result, so
every `examples/*/*/main.py` ends with a `matplotlib` plot of whatever it
computed whenever the script produces a sequence of values; the scripts
that also carry a regression `assert` keep it and plot afterwards. A script
whose entire output is a single scalar is the one exception, and a last
resort: sweep a cheap axis (chain length, a coupling, time, bond dimension,
backend against backend) instead. An audit found 105 scripts that had
settled for print-only output with such an axis already computed.
**Examples are short and simple** (the author's rule since 2026-10-23): 40
lines, 50 at most, written in plain English the way a condensed matter
physicist who is not a programmer would write them, about the physics and the
one capability shown, nothing else. The `new-example` skill
(`.claude/skills/new-example/SKILL.md`) has the full rules, the two
approved models, the path line, and how to run a script against this
worktree.

**Worktree/symlink pitfall**: `site-packages/dmrgpy` is typically a symlink
into one specific checkout's `src/dmrgpy/` (usually the primary working
directory, not whichever worktree you are in;
`python3 -c 'import dmrgpy; print(dmrgpy.__file__)'` shows which). Since every
`examples/*/*/main.py` does `sys.path.append(...)` (append, not insert),
that symlinked package resolves before the appended path when running a
script directly with plain `python3 main.py` from a different worktree,
silently testing the wrong checkout's code with no error. Force the intended
checkout explicitly with
`PYTHONPATH=/path/to/this/worktree/src python3 main.py`, or
`sys.path.insert(0, ...)` in a one-off driver script.
`tests/conftest.py` avoids this problem entirely for anything run through
pytest.

**A real, confirmed `mpscpp3` bug**: ITensor v3's two-site `dmrg()` (see
`chain_session.h`'s `dmrg_args()`) aborts the whole process (`SIGABRT`,
`"LocalOp is default constructed"`, an internal ITensor v3 check in
`itensor/mps/localop.h`) for any chain with fewer than 3 physical sites,
independent of physics type. `mode.py`'s `get_mode()` falls back to ED
automatically for `itensor_version==3` with `self.ns<3` (same mechanism as
the "extension not compiled" fallback), so this no longer crashes; a few
older tests under `tests/` predate that fix and still manually exclude v3
for 2-site chains via `_helpers.py`'s `versions=` kwarg (the dimer tests in
`test_spin_chain.py`/`test_fermion_chain.py`, `test_entanglement.py`'s
Bell-pair test). Those exclusions are redundant defense-in-depth now, not
something to "fix" by removing.

### Cross-backend performance benchmarking

**Pin BLAS threads before timing anything**
(`MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 ...`, set before numpy is
imported), or timings across runs are not comparable. DMRG is a great many
small dense linear-algebra calls, where more threads are slower, and under
oversubscription this dominates every other effect: on a 14-core host with
another job holding 10 cores, a 9.4s `"python"` solve became 28.2s and a
1.6s v3 solve 26.7s. dmrgpy never changes thread counts on its own. The
same cap applies to agents: at most three Python processes at once across
all subagents of a hunt or workflow (`run3.sh` in the 2026-09-24b record's
"Shared helpers").

`benchmarks/run_benchmarks.py` answers "which backend is fastest, and by
how much, for each kind of calculation" on every backend available, and
writes `benchmarks/output/report.pdf`. Its catalogue is the `CALCS` list of
`benchmarks/calctk.py`. The full notes are in `.claude/rules/benchmarks.md`,
which loads with `benchmarks/` and `src/dmrgpy/blasthreads.py`.

## The audits, and what to know before touching the code

Ten hole hunts, a fix pass and one review ran between 2026-08 and
2026-11-21, each hunt a multi-lens search for numbers that are plausible and
wrong, with every finding reproduced, handed to a reviewer briefed to refute
it, and fixed:
`docs/audit_2026_08_hole_hunt.md` (21 findings), `docs/audit_2026_09_hole_hunt.md`
(36), `docs/audit_2026_09_24_hole_hunt.md` (16), `docs/audit_2026_09_24b_hole_hunt.md`
(18), `docs/audit_2026_09_24c_hole_hunt.md` (18), `docs/audit_2026_09_25_open_items.md`
(ten open items, a fix pass rather than a hunt) and
`docs/audit_2026_09_25b_hole_hunt.md` (29, all fixed on 2026-09-26 together
with its leads), followed by the 2026-09-26 review of `"python"` real-time
evolution (regressions in `tests/test_pyitensor_time_evolution_review.py`,
measurements in `docs/numerical_changes.md`, leads ranked in
`docs/time_evolution_improvement_plan.md`), and by
`docs/audit_2026_10_hole_hunt.md` (7, over the TASK correlator and the
Kondo spectrum on fermion chains, all fixed on 2026-10-23), and by
`docs/audit_2026_10_23_hole_hunt.md` (four bugs and one performance item,
over the least-covered areas rather than a commit; the bugs fixed the same
day, and its nine leads reviewed the same day into six more findings, all
fixed), and by `docs/audit_2026_11_hole_hunt.md` (17 findings over the
Kondo machinery, bugs and measured hot spots together, 16 fixed on
2026-11-12; its rules are in `.claude/rules/kondo.md`), and by
`docs/audit_2026_11_21_hole_hunt.md` (22 findings over the 158 commits
since that one, hunted by read-only agents with every repro run by the
lead, all fixed on 2026-11-21; three only in part: finding 1 on DMRG is a
guard rather than a closing stage, finding 3's DMRG half warns, and
finding 4 warns on DMRG and keeps the free-spin band on the Krylov
routes). The night of 2026-12-06 added
`docs/audit_2026_12_06_hole_hunt.md` (23 findings over the 68 commits
since, hunted with repros run on a second workstation and every finding
reviewed, all fixed the same night). Two more hunts over the night's own work followed before the
morning: `docs/audit_2026_12_06b_hole_hunt.md` (7 findings, the v3 half
of the sector start left open) and `docs/audit_2026_12_06c_hole_hunt.md`
(5 findings, all fixed). The night of 2026-12-10 added
`docs/audit_2026_12_10_hole_hunt.md` (17 findings: 15 from an
eight-lens hunt over the 28 commits since, one, the global subspace
expansion, found during its fix pass, and one, a silent wrong block of a
`"python"` sector solve, found by the measurement of the `qndmrg` gate
the next morning; all fixed but one, which is the author's choice, and
the last in part). The night of 2026-12-12 added
`docs/audit_2026_12_13_hole_hunt.md` (12 findings over the 37 commits of
the cluster NRG with an MPS head, bugs and speed together, read-only
hunters with every repro run by the lead, all fixed the same night, and
four more from a second hunt over those fixes, three fixed, and seven
from a third hunt over the NRG tail and the spin route, all fixed, two in
part, and eight from a fourth over the sector solve, the superconducting
substrate and the infinite chains, six fixed and two left as picks, and
five from a fifth over the Lindblad chain, the entanglement readers and
the boson chains, all fixed, then a sixth of six lenses and a seventh,
a workflow of twenty, whose confirmed wrong numbers are fixed but for
three left open, and the YSR ones uncommitted at the end of the night). One more record is not a hunt:
`docs/audit_2026_11_15_hole_hunt.md` holds four defects found by the
2026-11-15 backend benchmark, one fixed at the size it was found at, two
fixed on 2026-12-06 and one open (see "Left open" below). Four things to
read before changing the kind of code they cover:

- **`docs/numerical_changes.md`** before comparing any number against
  a result from before 2026-09-26. It is the ledger of every fix that moved
  numbers rather than behaviour, by call and by size, and most of the fixes
  did: the TD/TDZ pi factor and the KPM calibration, every injected state
  (normalized now), every constructor keyword (applied now), every
  finite-temperature result, every `gs_energy_fluctuation`, every `CVM`
  spectrum, and more. The records' `**Status**` lines carry the same
  entries finding by finding.
- **`docs/development.md` section 4.10** before adding a dispatch. Almost
  every finding of the first hunt was a dispatch decision taken before the
  information that should inform it: a short circuit ahead of a cache key,
  a precondition ahead of the branch it qualifies, an `else` serving both
  "unsupported here" and "you typo'd it", a `**kwargs` with no consumer.
- **`src/dmrgpy/dynamics.py`'s module docstring** before adding a
  correlator submode. It is the single normative statement of the
  convention: every submode returns the complex Lehmann density
  `i(G^R-G^A)/(2pi)`, unchanged wherever the Lehmann weights
  `M_n = <GS|A|n><n|B|GS>` are real (`Im M_n == 0` is the discriminant,
  which a Hermitian pair implies but does not exhaust).
- **The `hole-hunt` skill** (`.claude/skills/hole-hunt/SKILL.md`) before
  running or extending an audit; the record shape and the evidence standard
  are fixed there.

The durable rules the hunts left, one line each with the test that pins it.
The body of a rule, with the mechanism and the numbers, is in the rule file
named above its group. Open that file and the finding before undoing one,
by hand if the session reads with `cat` or `sed`.

Ground state, session, dispatch and static observables
(`.claude/rules/session.md`):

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
- A state of another site set raises ValueError on v3 and `"python"`,
  never aborts; v3 `dot` across two chains still works
  (`test_audit_2026_12_10_low.py`).

Thresholds (`.claude/rules/thresholds.md`):

- Every threshold is relative to a scale of the problem it acts on. An
  operator whose largest coefficient is below 1 is brought into [1,2) by a
  power of two and is left byte-identical at 1 or more; do NOT also scale
  inside `Chain::nhdmrg` (`test_audit_2026_09_25_scale.py`,
  `test_audit_2026_09_25b_{cvm,nh,cpp,ednum,mpobuilder}.py`).
- The excited-state check floors its reference variance at 1e-12 S^2, S
  from `groundstate.energy_scale`, factor 100, and every state, the ground
  state included, also warns above 1e-10 S^2 naming maxm and nsweeps; do
  NOT go back to an absolute floor, and do NOT raise the bound to quiet the
  default maxm=30 (`test_excited_state_variance.py`,
  `test_excited_variance_bound.py`).
- A weak term is covered by a cutoff of the MPO build that is one per
  bond; do NOT edit the vendored svdMPO for this
  (`test_audit_2026_11_21_mpo_cutoff.py`).
- The ED device Lanczos stops at eps times the spectral extent of its
  tridiagonal matrix, and the v3 excited-state variance and the
  `"python"` Davidson stop leave out the constant of H; do NOT read a
  scale that carries the constant (`test_audit_2026_12_10_low.py`).

Dynamical correlators and real-time evolution
(`.claude/rules/dynamics.md`):

- `kpmmaxm` follows maxm exactly (`kpmdmrg.kpm_bond_dimension`), and
  the accelerated recursion warns naming `kpmmaxm` when the doubling
  identity of its moments fails above 1e-3; do NOT loosen it to quiet a
  test, and do NOT put a floor back (`test_audit_2026_12_06_size.py`).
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
  H^dagger with v3's `tdvp_step(normalize=0)`, keeping the norms, since
  its certificate is the conserved <L|R>; do NOT let it take the default
  normalization of a real dt (`test_biorthogonal_evolution.py`).
- `mode="ED"` real-time routes are `expm_multiply` and start from the
  cached ground state when called without `wf=`
  (`test_audit_2026_09_24c_realtime.py`).
- TASK's error bar is two numbers: the two-site variance of a pole and
  `missing_weight`, the part of `B|GS>` outside the one-site tangent space
  (`test_audit_2026_10_task.py`).
- TASK checks its poles against the broadening: it warns once per call
  (`TaskPoleWarning`) when a line that carries the curve has
  sqrt(variance) above `delta`; do NOT compute every variance by default
  (`test_task_pole_variance_warning.py`).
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
  on every route but `kpm_energy_truncate`, and the distribution follows
  `kpmmaxm` with the truncation check
  (`test_audit_2026_12_10_kpm_session.py`).
- The global subspace expansion keeps the state: a floor against the
  unprojected norm, a second projection, and a certificate that returns
  the input with a warning; v3 runs dmrgpy's own copy, not the vendored
  `addBasis()`; do NOT move the cutoff to the unprojected trace
  (`test_audit_2026_12_10_gse.py`).
- The drift of the biorthogonal evolution is a consistency check, not an
  error bound; do NOT warn on eps/min(beta) (`test_biorthogonal_evolution.py`).

Non-Hermitian Hamiltonians (`.claude/rules/non-hermitian.md`):

- NH-DMRG sweeps the transposed left state, H^T|wl> = E|wl>, on v2, v3 and
  `"python"`; do not go back to the adjoint left state
  (`test_audit_2026_11_15_nh.py`).
- A non-Hermitian `gs_energy()` on DMRG is imaginary time first
  (`nh_gs_method`, `nhlevels.py`), with its pair checked by the certificate
  of `nhdmrg()` (`test_audit_2026_11_21_nh.py`, `test_nh_levels.py`).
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

Finite temperature (`.claude/rules/thermal.md`):

- `Thermal_Spin_Chain.anneal()` is order-8 Taylor steps at `dtau*W <= 2`
  (`test_audit_2026_09_25b_thermal.py`).
- `Thermal_Spin_Chain.get_gs()` returns its stored state only under
  `thermal.purification_key`; do NOT go back to a short circuit on
  `computed_gs` alone (`test_audit_2026_11_21_thermal.py`).
- A collapse basis METTS cannot sample with is refused
  (`mettsvev._check_basis`), which refuses every fermion chain (the
  author's pick); do NOT go back to a list of diagonal names
  (`test_audit_2026_10_23*.py`, `test_audit_2026_11_21_metts.py`).
- The METTS guard finds every Z_m that H keeps of a charge it breaks, on
  any local dimension, by the gcd of the label changes read on pieces of
  H summed over supports (`mettsvev._shift_gcd`); do NOT go back to a
  term-by-term count or to prod_i 2O_i (`test_audit_2026_12_06_metts.py`).
- The METTS guard also finds a symmetry with a weight per site
  (`mettsvev._check_weighted`, `_Lattice`): the label changes of the
  pieces of H and of the collapse generate a lattice, and a Hermite form
  that is not the identity is a conserved U(1) or Z_m that freezes the
  basis; a basis name some sites lack is refused
  (`test_audit_2026_12_06b_metts.py`, `test_audit_2026_12_06_leads2.py`).
- The METTS guard labels the states the collapse samples, one class per
  eigenvector (`mettsvev._collapse_classes`), and accepts a basis that does
  not mix them only when a closure over free sites shows every product
  state connected (`_check_connected`), and refuses it when that needs
  conditional moves; do NOT label classes by distinct eigenvalues only,
  and do NOT read a move piece by piece (`test_audit_2026_12_06c_metts.py`).
- A METTS sample takes a global subspace expansion before each of its
  first two steps when a term of H skips a site, on `"python"` and v3,
  and the guard sums a large piece sparsely; do NOT expand a
  nearest-neighbour chain (`test_audit_2026_12_10_metts.py`).

MPS algebra (`.claude/rules/mps-algebra.md`):

- A BiCGSTAB solve checks its answer (`mpsalgebra.check_bicgstab`): it
  warns above 10 delta and raises above 1. Do NOT loosen it to quiet a
  test, and do NOT make `sum_mps_weighted(method="exact")` the default
  (`test_bicgstab_residual_check.py`, `test_audit_2026_11_21_exact-arith.py`).
- The fallback of MPSSum forms the exact sum with maxm lifted to the sum
  of the bond dimensions and cutoff 0, its rounding estimate is 8 eps
  sqrt(L), and `contract(method=)` has one vocabulary on every backend
  (`test_audit_2026_12_06_mpssum.py`).
- MPS arithmetic sends the chain's truncation at the point of use
  (`mpsalgebra.push_sweep_params`), and a route with its own bond
  dimension sets `truncation_override`; v3's session default is 64
  (`test_audit_2026_12_10_kpm_session.py`).
- Sums of MPO-MPS products on `"python"` and v3 are truncated by a random
  sketch where it is faster (`compress_method="auto"`), sent to the session
  by the setter; in a sector only the `"python"` KPM recursion takes it,
  since it projects every vector; do NOT drop its last sweep
  (`test_sketched_sum.py`).

Pure-Python backend (`.claude/rules/pyitensor.md`):

- `"python"` DMRG mixes noise into its Lanczos starts (`_noisy_start`), on
  the first sweep of a fresh start only; do NOT remove it and do NOT widen
  it (`test_audit_2026_10_23_leads.py`).
- The first sweep of a fresh plain `"python"` solve takes Lanczos local
  solves (`dmrg.FRESH_SWEEP_LANCZOS`) from a start centered on site 1,
  since four preconditioned Davidson steps from a random start steered
  some starts into the penalized block of a frozen spin; a plain solve
  that leaves a site of `fc.penalized` empty or doubly occupied is solved
  again with a `FrozenChargeWarning` (`groundstate.check_frozen_charge`).
  Do NOT go back to Davidson there (`test_frozen_spin_charge.py`).
- A real H from a real state is swept in float64 on `"python"`
  (`backend.real_arithmetic`, `chain._real_mpo` refuses rather than cuts),
  and the state leaves the solve complex128; a store that may receive the
  values of several arrays is `backend.zeros_for`, never a dtype taken from
  one of them (`test_python_real_arithmetic.py`).
- The sum of H and the charge penalty of a `"python"` sector solve is the
  direct sum, never compressed (`test_audit_2026_11_15_sector.py`).
- The block-sparse ground state of a `"python"` sector (`qndmrg.py`, off
  by default while a start that misses a charge H conserves is open) takes
  its MPO from the automaton compressed by charge blocks, never from
  `Chain.H` (`test_sector_block_dmrg.py`).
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
  sits outside the window and grows (`test_python_sector_kpm_leak.py`).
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

Kondo, NRG and ESR-STM (`.claude/rules/kondo.md`):

- The NRG tail of `nrgmps` has the same number of sites at every band D,
  and its hand-over check is relative to the largest hopping of the head
  (`test_audit_2026_11_21_nrg.py`).
- The ESR Krylov basis is closed under the Korringa operators on ED, and
  both Krylov routes end with a guard that raises naming `submode=None`
  (`test_audit_2026_11_21_esr_krylov.py`).
- The ESR band follows the drive on ED (`esrstm._ed_band`); DMRG warns
  instead, and the Krylov routes keep the free-spin band
  (`test_audit_2026_11_21_esr_window.py`).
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

**Out of scope by construction** for every hunt: the vendored ITensor and
TDVP folders, the three legacy quirks `.claude/rules/cpp-backend.md` lists
as deliberately reproduced (`evoloperator()`'s z^3/6 term on `H2`, the
`"moise"` key, the unreachable `"tevol_fit_td"` branch), the open
`docs/known_issue_*.md` items, and what `ROADMAP.md` marks as absent by
design.

Left open and recorded as such, in the records' "Left open" and "New leads"
sections: one of the four findings of
`docs/audit_2026_11_15_hole_hunt.md`, from the 2026-11-15 backend
benchmark: the `"julia_live"` Sz=0 sector solve going wrong from 56
sites at `maxm=128` is still open (the `"python"` one and the `"python"`
`randomMPS` overflow near 300 sites were fixed on 2026-12-06), and the
lead of its finding 3, fixed at 10 sites: on the
PT-symmetric XX chain, several eigenvalues with one real part, one
NH-DMRG attempt in three still stalls at 12 sites and the attempts stall
at 14 (ITensorNHDMRG.jl does worse), while the imaginary-time route,
now `get_nh_levels()` and the default of `gs_energy()`, finds the
distinct levels of smallest real part up to 16 sites (9 of 9 there on
`"python"`, 8 of 9 on v3 at maxm=30; its stored pair passes the
certificate at maxm=64, at maxm=30 neither route does and the better
pair is kept with a warning);
the `kpm_energy_truncate` window problem outside its worst regime
(`docs/known_issue_kpm_energy_truncation_window.md`); the sliver just below
`kpm_scale=1/2` where the elastic line is distorted while the moments are
still under the bound; the truncated CVM regime (warned, about 2x the cost,
still unconverged); `Thermal_Spin_Chain`'s cost and its variational band
width; the MPO-set Hamiltonian and
small-unit real-time evolution; v3's Krylov exponentiator's absolute error
goal (`applyExp`) and v3's run-to-run `emax` noise, which is the whole of
the ED-against-v3 KPM residual; `kpm_finite`'s `window_chain_kwargs` check;
the reason for
`julia_live`'s slowdown; `ShiftInv`'s `applyinverse(delta=)`; and the
short `nt` defaults of `td_dynamical_correlator`. The variational
correction vector (`cvm_solver="variational"`) keeps its operator
(H-E0-omega)^2+eta^2 as an uncompressed operator set on v3 and
`"python"` since 2026-12-01, so it no longer raises from 16 sites, but
its weight is a lower bound that converges slowly in `cvm_maxm` near a
pole (31% low at 14 sites with `cvm_maxm=32`) and it costs 9 times more
per sweep on v3; it warns with its truncation loss and stays
experimental, as a check of `submode="CVM_explicit"`, the direct solve
of the resolvent that is the working route since 2026-12-02
(`docs/known_issue_ddmrg_compressed_operator.md`, `docs/development.md`
4.13 and 4.14). `julia_live` still squares a compressed MPO there, and
its `CVM_explicit` still goes through `applyinverse`, which can return
its start.
The fixes of `docs/audit_2026_11_21_hole_hunt.md` left open: the ESR
DMRG guard runs only when H conserves a charge that S^+_k changes; the
ESR Krylov routes keep the free-spin band and neither grow nor warn; the
`julia_live` side of the exact BiCGSTAB check was not measured; the cost
of the exact check and of the ESR closing stage at real size was not
measured; and v3's exact `bicstab` recurrence costs 2 to 4 times more
where `maxm` limits the solve, with the divergence under truncation still
open.

## Hard problems go to Fable

When a task feels too hard for Opus, say so and suggest giving it to a
Fable agent (the Agent tool with `model: "fable"`), rather than pushing on
or settling for a weaker answer (the author, 2026-11-26: "if something
feel too hard for opus, suggest giving it to fable"). Typical cases are a
derivation that decides a threshold or a bound, a numerical failure with
no clear mechanism, and the design of a new algorithm. The suggestion
names the task and its cost; the author decides. Such an agent keeps the
usual cap of at most three Python processes at once across all agents.

## Package-wide principles (the author, 2026-12-01)

The author's aim is that calculations are physically correct and
accurate, and that the interface is consistent, predictable and robust.
On 2026-12-01 they settled the open items by principle rather than one
by one. Apply these before asking about a single item, and ask in
groups when an item does not fit them.

- **Backends in tiers.** v3 and `"python"` support every feature with
  the same results and the same exception types. `julia_live` is best
  effort with documented gaps, but raises the same exception types as the
  others (not `juliacall.JuliaError`). v2 is frozen: bug fixes only.
  The status of each capability on each backend is data, in
  `src/dmrgpy/capabilities.py`; `ROADMAP.md` shows it, and
  `tests/test_capability_conformance.py` runs a probe per cell. Do NOT
  edit a status to make a probe pass: a disagreement goes into
  `KNOWN_DISAGREEMENTS` there, for the author.
- **Defaults are converged, with a check.** A default parameter gives a
  converged answer at typical sizes, and each method checks its own
  convergence and warns naming the keyword to raise.
- **An input out of reach falls back and says so.** A method switches to
  a route that is correct for that input and warns naming the switch,
  never silently. It does not run anyway and return a possibly wrong
  number.
- **An uncertified result is returned and warned**, with its certificate,
  on every method (picked for non-Hermitian levels, the same rule here).
- **Random starts stay random, and the spread is reported**: tests check
  over several seeds instead of pinning one.
- **Sizes up to about 100 sites at `maxm=128` must work.** A failure in
  that range is a bug to fix, checked by a size benchmark on Triton
  before a release; beyond it a documented limit.
- **Push gate: subset, then full.** Push after the tests of the touched
  files pass; the default suite without `julia_live` runs right after, and
  a failure is fixed first thing; `DMRGPY_FULL_SUITE=1` runs before a
  release. `julia_live` runs when Julia code
  changed. A push still needs the author's go.
- **A change of a public result goes in at once**, with an entry in
  `docs/numerical_changes.md`; no deprecation period and no keyword to
  get the old numbers back.
- **Diagnostics by `info=True`.** Every iterative method takes
  `info=True` and then also returns one dict with the same keys
  (residuals, certificate, converged, cost); the default returns stay.
- **Tolerances per method, documented.** One tolerance keyword per
  method, relative to the scale of the problem, named `tol` where it means
  the same thing, with its meaning stated in the guide.
- **A new physics method is validated** by agreement with ED at small
  size on at least two models and with a second MPS backend at a larger
  size, in the tests, plus a paper benchmark when one exists.
  The gate is enforced by `src/dmrgpy/capabilities.py`: a new public
  chain method needs a row in the capability table, and a new row is
  experimental (it warns once, `ExperimentalWarning`) until it names its
  gate tests (`tests/test_capabilities.py`, `docs/development.md` 4.11).
  The check sees chain methods only: a new function of a module (`ysr`,
  `infinitechain`) gets its row by hand, in `Capability.functions`.
- **Priority: correctness first.** The known wrong-number and size bugs
  inside 100 sites, then the non-Hermitian follow-ups, then ROADMAP
  features, then speed and the GPU.

## Architecture

### Entry point classes

Each physical model is a thin subclass of `Many_Body_Chain`
(`manybodychain.py`), which holds all shared state (bond dimensions, sweep
count, cutoffs, mode, etc.) and implements the generic operations
(`set_hamiltonian`, `gs_energy`, `vev`, `get_gs`, correlators, time
evolution, entanglement, ...). Model modules just define the local Hilbert
space and convenience operators:

- `spinchain.py` -> `Spin_Chain` (aliased directly to `Many_Body_Chain`)
- `fermionchain.py` -> `Fermionic_Chain` (spinless fermions, `C`/`Cdag`/`N`/Fermi-string `F`)
- `spinfermionchain.py`, `bosonchain.py`, `parafermionchain.py`: same pattern for other statistics/models

### Operator representation: `MultiOperator`

Hamiltonians and observables are built as `MultiOperator` objects
(`multioperator.py`), sums of products of named single-site operators (e.g.
`Sx[i]*Sx[j]`). This is a backend-agnostic intermediate representation: the
same `MultiOperator` is later either converted to ITensor terms for the
C++/Julia/`"python"` DMRG backends (`MultiOperator.to_terms()`), or
converted to a sparse matrix via `multioperator.MO2matrix` for the ED
backend (`edtk/edchain.py`). `multioperatortk/` holds supporting machinery
(Jordan-Wigner strings for fermionic operators, static/long-range operator
construction, the canonical form below).

**Canonical form and the Hermiticity proof.**
`multioperatortk/canonical.py` rewrites every term into one spelling, so
that terms which are the same operator collect, and
`MultiOperator.simplify()`/`is_zero()`/`is_hermitian()`/`is_antihermitian()`
all read off it. The proof is **one-sided**: an empty canonical form of
`H-H^dagger` means Hermitian, and a nonempty one means not proven, so
`Many_Body_Chain.is_hermitian()` falls back to its random-witness probe; do
not turn that fallback into a rejection. Do NOT widen the same-site
reordering beyond two diagonal factors, and do NOT give the `A`-type names
no parity. The reasons are in `.claude/rules/multioperator.md`, which loads
with `multioperator.py` and `multioperatortk/`.

### Backend dispatch (DMRG vs ED, C++ vs Julia)

`mode.py` decides, per call, whether a calculation runs via DMRG or ED
(`get_mode`/`resolve_mode`): DMRG unless `self.mode` pins the chain to ED,
or unless `self.itensor_version` is `2` or `3` and the corresponding
pybind11 extension is not compiled (see `cppext.available(version)`), in
which case it falls back to ED with a printed note. Two more automatic
fallbacks exist, both structural: ITensor v3's two-site `dmrg()` aborts
below 3 sites (see "A real, confirmed `mpscpp3` bug" above), and
`"python"`'s two-site DMRG has no update to make on 1 site, where `dmrg()`
returned `None` before the fallback existed, so `itensor_version==3` with
`ns<3` and `"python"` with `ns<2` route to ED. `itensor_version="python"`
never falls back for a missing extension (it has none).
`groundstate.py::gs_energy_generalized` needs its own copy of the short-chain
guard (it has no ED fallback to be routed to), and there it raises, because
the symptom was worse than `None`: the outer self-consistent iteration
returned the Rayleigh quotient of a state no sweep ever touched, a silently
wrong number (-0.3049 for an exact -0.5); that guard sits before the
non-Hermitian dispatch, since NH-DMRG escapes v3's abort by never calling
`dmrg()` but its own sweep is two-site too. A conserved sector
(`set_conserved_sector`) makes `get_mode` raise on DMRG with
`itensor_version=2`, the one backend with no quantum numbers, rather
than answer with the global ground state; falling back to
ED is correct there, since ED restricts to the sector itself.

**Which backend a chain gets when the caller names none** is
`cppext.default_backend()`, not `DEFAULT_ITENSOR_VERSION` directly: the
default C++ version when that extension is compiled, and `"python"`
otherwise. That fallback is what makes `pip install dmrgpy` usable; before
it every default-backend chain in a pip install silently ran ED, which
cannot reach the sizes an MPS backend exists for. Only the implicit choice
moves: an explicit `itensor_version=3` with no extension still falls back
to ED, and `mode="ED"` is untouched.
`Many_Body_Chain.__init__`/`Mixed_Spin_Fermion_Chain.__init__` take
`itensor_version=None` to mean "pick one for me". See
`tests/test_default_backend_without_cpp.py`. Most public methods on
`Many_Body_Chain` accept a `mode="DMRG"|"ED"` kwarg so results can be
cross-validated between solvers.

- **DMRG, C++ (`itensor_version=2` or `3`, the default)**: entirely
  in-process through a pybind11 extension over a vendored ITensor, one
  `Chain` session per `Many_Body_Chain` held as `self._session`. Both
  versions expose the identical `Chain` session API and public
  `Many_Body_Chain` surface; `itensor_version` only picks which compiled
  extension (`mpscpp2._dmrgcpp` or `mpscpp3._dmrgcpp`, via
  `cppext.get_backend(version)`) backs the session.
  `cppext.DEFAULT_ITENSOR_VERSION` (currently `3`) is the single source of
  truth for the default, threaded through `Many_Body_Chain.__init__`,
  `setup_cpp()`, `get_backend()`/`available()`, and `install.py`'s own
  `--itensor-version` default (`installtk/__init__.py`'s matching
  constant); change it there, not per call site.
  `Many_Body_Chain.setup_cpp(version=2)` switches an existing chain between
  them. Everything else about this backend, the `cpp_handle` pattern, the
  unit-scale rule, the three deliberately reproduced legacy quirks, the
  `mpscpp3`-specific behaviour (QNs off by default and a random-MPS start,
  the opt-in conserved-sector mode, `apply_mpo()`'s `.noPrime("Site")`,
  `innerC`, TDVP as the default real-time method, `py::module_local()`), is
  in `.claude/rules/cpp-backend.md`, formerly this file's "In-process
  pybind11 extension" section.
- **DMRG, pure Python (`itensor_version="python"`)**: `pyitensor/`
  (`Many_Body_Chain.setup_python()` switches an existing chain to it) is a
  from-scratch, pure-Python/NumPy/SciPy reimplementation of exactly the
  ITensor v3 API subset `mpscpp3/chain_session.h` uses: Index/ITensor tensor
  core, the same eleven site types, an AutoMPO term compiler with its own
  from-scratch Jordan-Wigner threading, MPS/MPO algebra, two-site
  Lanczos-based DMRG (ground and excited states via the overlap-penalty
  method), two-site Krylov-based TDVP, and a `pyitensor/chain.py::Chain`
  exposing the identical method surface as the compiled backends'
  `self._session`, so every `itensor_version in (2,3)` call site elsewhere
  treats `"python"` as a third, always-available option wherever such a
  site was updated to include it. Exists so DMRG/TDVP work with zero
  compiler/pybind11 dependency, at the cost of being substantially slower
  than compiled ITensor (no block-sparsity, no JIT); see
  `pyitensor/__init__.py`'s docstring and the module docstrings throughout
  `pyitensor/` for the specific simplifications taken and why each one does
  not affect dmrgpy's own results. The MPO builder
  (`pyitensor/mpobuilder.py`, a finite-state machine over the terms'
  partial products) has two rules that are easy to get wrong, and a new
  `pyitensor` method takes its array namespace from `pyitensor/backend.py`
  so that it also runs on the GPU (the author's rule of 2026-10-24); both
  are in `.claude/rules/pyitensor.md`, which loads with `pyitensor/`.
- **DMRG, Julia (`itensor_version="julia_live"`)**: a live, in-process
  Julia session (`mpsjulialive/`, via `juliacall`/`juliasession.py`) with
  its own parallel set of modules (`mpsjulialive/groundstate.py`, `vev.py`,
  `mps.py`, `mpo.py`, ...) mirroring the top-level ones but talking to
  Julia's ITensors.jl instead of the C++ pybind11 extension.
  `Many_Body_Chain.setup_julia()` switches a chain to this mode. Since
  2026-11-08 its finite-chain surface is close to v3 and `"python"`
  (sectors, SECTOR, TASK, NH-KPM, the explicit resolvents, MPO and MPS
  algebra, every site type); `ROADMAP.md`'s Julia column is the list, and
  `docs/development.md` 4.6 the architecture. A parity-odd operator (a bare
  `C`) goes to OpSum as the Jordan-Wigner-dressed `A`/`Adag`/`F` names of
  `MultiOperator.to_terms()` (`fermion_ops.jl`), since OpSum refuses a
  parity-odd fermionic term; everything else keeps the raw names, whose
  Jordan-Wigner string ITensors.jl threads itself.
  `itensor_version="julia"` (a separate, older subprocess-based Julia path
  via `juliarun.py`) is not reachable through the normal public API today
  and should be treated as legacy/inert.
- **ED path**: `edtk/edchain.py` (`EDchain`) builds dense/sparse operators
  directly in Python/NumPy/SciPy (`pyfermion/`, `pyspin/`, `pyboson/`,
  `pyzn/` provide the per-statistics many-body operator construction,
  `edtk/one2many.py` promotes single-site operators to the full Hilbert
  space) and diagonalizes with `scipy.sparse.linalg`.

**Conserved sectors.** `Many_Body_Chain.set_conserved_sector(Nf=6)`/
`(Sz=0)`/`(Nf=8,Sz=0)` (off by default, no-args clears it) confines the
whole calculation to one quantum-number sector, by four mechanisms behind
one API: QN-carrying ITensor indices on `itensor_version=3` and, through a
second, QN-carrying ITensors.jl site set beside the dense one
(`mpsjulialive/sites_qn.jl`, `sector.py`), on `"julia_live"`; dense storage
with a charge grading plus a charge penalty on `"python"`
(`pyitensor/sector.py`), and a restriction of every assembled operator to
the basis states carrying the charge on `mode="ED"` (`edtk/edchain.py`,
where `promote_to_dense`/`promote_mps` are deliberately not implemented
since an ED re-solve is cheap). The sector lives on the chain, is re-applied
wherever a session is rebuilt (`sites.py::initialize`, `__deepcopy__`) and
is part of `groundstate.py`'s send-cache key. It pays off with size, and
only with size (0.6x at n=20, 4.2x at n=60 on Heisenberg chains); do not
quote a single speedup number. `tests/test_sector_conservation.py` and
`tests/test_sector_conservation_ed.py` cross-check every sector against ED
restricted to that sector; the reference must restrict, not filter
full-spectrum eigenvectors by `<N>`, since sector-degenerate eigenvalues
come back as arbitrary superpositions. See `docs/development.md` 4.3a and
the C++ rule file for the three ITensor behaviours that shape the v3
implementation.

### Supporting `*tk` packages

Functionality is generally split into a top-level module (the public method)
and a `<topic>tk/` package with the implementation, e.g.
`correlator.py`/`fermionchaintk/staticcorrelator.py`,
`dynamics.py`/`dynamicstk/`, `entropy.py`/`entropytk/`,
`mpsalgebra.py`/`mpsalgebratk/`, `entanglement.py`. When changing behavior
for a specific feature, look for both the thin dispatch module and its `tk`
counterpart.

### KPM / dynamical correlators

Dynamical correlators and generic operator distributions are computed with
the Kernel Polynomial Method (`kpmdmrg.py`, `Chain::kpm_dynamical_correlator`/
`Chain::general_kpm` in `mpscpp2/chain_session.h`/`mpscpp3/chain_session.h`
on the C++ DMRG side, `algebra/kpm.py` on the ED side) rather than direct
spectral decomposition, since exact diagonalization of the full spectrum is
infeasible for large chains. The convention is in the module docstring of
`dynamics.py`, and the calibration in `.claude/rules/dynamics.md`.

`submode="SECTOR"` (`sectordc.py`) is the exception to that shape, and the
only submode that does not compute a spectrum on the chain it is called on:
it solves the reference sector and the one sector `B|gs>` lands in (N+1 for
`Cdag`, Sz+2 for `S+`) on an internal clone, promotes both to dense indices
and contracts them, summing an explicit Lehmann representation over
converged per-sector eigenstates. It rests entirely on `promote_mps`
rebasing onto the chain's original `dense_sites_`, which
`set_conserved_sector` never rebuilds
(`tests/test_sector_promotion.py::test_states_promoted_from_different_sectors_are_comparable`).
`get_spectral_function`/`get_spin_spectral_function` assemble the
particle/hole and Sz channels on top, and a charge-indefinite operator
(`Sx`) is split into `(S+ + S-)/2` and summed channel by channel
(`multioperatortk/charge.py`) rather than rejected. Two things to know
before touching it: the gating is explicit inside the submode (`mode.py`'s
sector guard keys on the caller's `conserved_sector`, which is empty here,
so it never fires), and the per-sector solves are cached with the clone
that produced them (`_sector_states_cache`) because ITensor Index identity
is per session; that cache is also what makes a site sweep, and so
`S(q,w)`/`A(k,w)`, cost about one site's correlator. See
`docs/sector_resolved_spectral_function_plan.md` for the design and
`tests/test_sector_spectral_function.py` for what is pinned.

### STM/Kondo tunneling spectra (`kondospectrumtk/`)

`get_kondo_spectrum` (on `Spin_Chain` and both spinful fermion chains,
`kondospectrumtk/kondomethod.py`) is the third-order perturbation theory of
Ternes (NJP 17 063016, arXiv:1505.04430); `mode="ED"` is the reference
implementation at any T and `mode="DMRG"` reproduces it at T=0 via the
dynamical correlator and a two-time TDVP construction. Every prefactor was
pinned against the paper's Fig. 7, except that the Kondo term's exchange
diagram deliberately departs from the paper's eq. 25, where a brute-force
T-matrix puts the log elsewhere; do NOT "restore" eq. 25 to get back on the
figure. The notes, formerly this file's section of the same name, are in
`.claude/rules/kondo.md`.

`get_esr_spectrum` (`esrstm.py`, `esrtk/`, the same three chains) is the
ESR-STM line shape: the rate equation between eigenstates with Korringa
relaxation and a DC plus homodyne readout of the tip-site spin, on the ED
eigenbasis or on the lowest DMRG eigenstates, never on TASK or a
correlator (excited states are populated at 1 K and 10 to 30 GHz). Plan
and derivation in `docs/esr_stm_plan.md`, architecture in
`docs/development.md` 4.8l, rules in `.claude/rules/kondo.md`.

### Julia vs C++ backend

The two DMRG backends are independent implementations, not a shared
protocol: the C++ path runs in-process through the pybind11 extension,
while `itensor_version="julia_live"` (`mpsjulialive/`) drives a live
Julia/ITensors.jl session via `juliacall` with its own mirrored set of
modules. A feature missing on one side simply is not implemented there yet
(check the relevant `mpsjulialive/*.py` file, or lack thereof) rather than
falling back automatically; the only automatic fallbacks are the DMRG to ED
ones `mode.py` makes (missing extension, too few sites), none of which
substitutes one DMRG backend for another.

### Infinite chains (iDMRG and VUMPS)

`infinitechain.py` is the public API, `pyitensor/idmrg.py`, `vumps.py` and
`vumps_ms.py` the `"python"` implementation, and the `idmrg_*`/`ic_*`/
`vx_*`/`vms_*` helpers in `mpscpp3/chain_session.h` the `itensor_version=3`
one; the upstream reference is ITensor's own
<https://github.com/ITensor/ITensorInfiniteMPS.jl>, not vendored here. The
rules, with the reasoning and the measurements in
`.claude/rules/infinite-chain.md` (formerly this file's notes under the
"ITensor library" header):

- Both environment builders on both backends try the bond candidate first
  (`C C^dag` and `conj(C^dag C)` in this codebase's `X[ket,bra]` ordering,
  `vumps._transfer_fixed_points`, `vumps_ms._cell_fixed_points`,
  `Chain::vx_choose_fixed_point`), a yes/no residual test, and run the
  guarded eigensolver only when it fails; a threshold on `C`'s weight
  spectrum is the WRONG shape, since the ratio to catch is a moving number
  mid-convergence. The LEFT candidate is the transpose, `conj(C^dag C)`,
  and only a measured residual ever caught that.
- VUMPS's Lanczos stops on the Ritz residual (`residual_tol`, passed as
  `tol/10` by `vumps.py`/`vumps_ms.py` and by `Chain::vumps_ground_state`),
  since an eigenvalue criterion caps the eigenvector at ~1e-6 and the
  VUMPS criterion is a difference of two independently solved eigenvectors;
  `AC`/`C` are phase-aligned against their warm starts. Do not "fix" finite
  DMRG's criterion on this reasoning: measured, its sweep contracts the
  per-solve error and the tight criterion moves nothing above 5e-15.
- Any Hamiltonian with reach>1 goes to the sequential solver (`vumps_ms`,
  `Chain::vumps_ground_state`'s `use_multisite`), and the snapshot that
  exists decides the reader; `gs_method="idmrg"`'s `_active_channels_at`
  carries one pending channel per site of a term's reach by design, so do
  NOT add a guard there.
- `idmrg.py`'s transfer chain is `_TransferChain`, deliberately not
  list-like, so a leftover `Es[p]` raises instead of materializing a chi^4
  array; v3's static observables come from the extracted unit cell
  (`idmrg_cell_`), never from tiling the per-micro-step `idmrg_U_`.
- Every reader of an infinite chain solves again when a setting of the
  stored solve changed (`_ensure_ground_state`), and the grouped "python"
  correlator forms no rank-4 tensor (`test_audit_2026_12_13_infinite.py`).
- Any `itensor_version=3` VUMPS energy from before 2026-09-12 on a model
  whose exact state is smaller than the requested `maxm` is not comparable
  (`docs/known_issue_v3_vumps_variational_floor.md`, FIXED;
  `tests/test_vumps_redundant_bond_dimension.py`, with a repeated-run guard).

## Documentation

There are three documents. `docs/development.md` is the development
document: the architecture (backends, dispatch, directory layout) and the
internals of each method. The user guide covers the physics-facing API
(what calculation each method performs, with the formula behind it), kept
brief and physics-first, with no history in it. `docs/numerical_changes.md`
is the ledger of what raises and what changed numbers.

**The user guide is a website.** Its only source is `docs/guide/*.md`, one
page per topic, built with MkDocs Material from `mkdocs.yml` (repo root,
`docs_dir: docs/guide`, so nothing else under `docs/` is published) and
deployed to <https://joselado.github.io/dmrgpy/> by
`.github/workflows/guide.yml` on every push to `master` that touches it.
The PDF is generated from the same pages (`docs/build_guide_pdf.py`, pandoc
and xelatex, also run by the workflow); there is no handwritten `.tex` any
more, and `docs/user_guide.md` is only a pointer. Math is `$...$`/`$$...$$`
(MathJax through `pymdownx.arithmatex`); a `|` inside math in a table row
is written `\vert`/`\lvert`/`\rvert`, or the table splits. Pages link to
each other by page name (`[Ground state](ground-state.md)`), never by a
section number. A new page needs an entry in `nav`, or it is neither in
the menu nor in the PDF. `mkdocs build` is strict and fails on a broken
link or anchor; run it (`pip install mkdocs==1.6.1 mkdocs-material==9.7.7`)
before committing a guide change. Every figure in the guide is computed:
`docs/figures/<id>/compute.py` writes `data.npz` (committed), `plot.py`
reads only that and writes the light and dark PNGs into `docs/guide/img/`;
`docs/figures/README.md` says how to recompute, replot and run on a remote
host, and `docs/figures/plan.md` is the physics each figure checks.
Under each figure a collapsed block shows its `compute.py` and `plot.py`,
copied in at build time by `pymdownx.snippets` with `base_path:
docs/figures`, a path relative to the current directory, so `mkdocs build`
runs from the repo root.

Whenever a new feature is implemented (a new physical model, a new
`Many_Body_Chain` method, a new dynamical-correlator submode, a new
post-processing tool) update the matching page under `docs/guide/`, and
`docs/development.md` too if the change affects architecture or
backend dispatch rather than just physics; the
`docs-sync` skill (`.claude/skills/docs-sync/SKILL.md`) is the procedure.

**The structure and the style of the user guide are fixed**, in
`.claude/rules/guide.md` (the author's picks of 2026-12-15, plan in
`docs/guide_plan.md`). The rule file loads when a guide page, `mkdocs.yml`
or a figure is read or edited; open it by hand before a guide edit made
with shell commands. In short: the readers are condensed matter physicists
who want to compute things, not to learn how the code works. The guide is
a path from a model to its ground state, its spectrum, its dynamics and
its thermal averages, then the special settings. A physics page gives the
quantity, its formula and what measures it, then the code, then the few
keywords that control the physics or the accuracy. Method choice
and convergence are on the pages of "Methods and accuracy", and catalogues
on the pages of "Reference". Internals, thresholds, timings, old numbers
and the table of what each backend supports are not in the guide. A new
section goes into the existing structure; a new page or a new group is a
question for the author. Every snippet has been run. The "Ground state"
page (`docs/guide/ground-state.md`) is the model of length and tone.
History and changed numbers go to `docs/numerical_changes.md`, never into
the guide.

## Git workflow

Working directly on `master` is fine at all times, unless the user says
otherwise for a given task or the change is a really major one with real
potential to conflict with other concurrent development (in which case use
a feature branch/PR instead).

When a feature branch is warranted, new work (a new branch, a new PR) should
start from `master`, not from another feature/staging branch, unless
explicitly told otherwise. This repo previously reused a long-lived branch
(`mpo-algebra-tdvp-gse`) as a staging area for several stacked PRs; once
`master` and the staging branch diverged (each gained commits the other
lacked), a PR built on the staging branch picked up unrelated content and
produced conflicting/misleading diffs against `master`. Branching from
`master` (`git fetch origin master && git checkout -b <branch>
origin/master`) avoids this.
