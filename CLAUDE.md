# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with
code in this repository. It holds what every session needs: how to build, how
to test, the architecture, and where the rules the audits taught are. The detail that
only matters for one part of the codebase is in a rule file under
`.claude/rules/`, loaded only when a file it covers is read, written or
edited:

- `cpp-backend.md`: the pybind11 extension, `mpscpp2/` and `mpscpp3/`.
- `pyitensor.md`: the pure-Python backend, its MPO builder and its GPU rule.
- `infinite-chain.md`: iDMRG and VUMPS on both backends.
- `kondo.md`: `kondospectrumtk/`, YSR, the NRG routes and ESR-STM.
- `multioperator.md`: the canonical form and the Hermiticity proof.
- `session.md`, `thresholds.md`, `dynamics.md`, `non-hermitian.md`,
  `thermal.md`, `mps-algebra.md`: the durable rules of the audits, one
  line each and then in full, by the part of the code each one guards;
  `pyitensor.md` and `kondo.md` start with theirs too.
- `audits.md`: the list of the hunt records, what a hunt leaves out by
  construction, and what is left open.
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

- `numba` is a core dependency, not an extra: `kondospectrumtk/`
  decorates its kernels with it at module level, without a fallback. It is off the import path of a chain since
  2026-12-06 and should stay off it (0.1 s; `test_python_overhead.py`).
- Every module in the wheel must byte-compile, and the wheel says
  `OS Independent`: the ED and `"python"` backends run on Windows, so a
  shell command in their code path breaks that.
- `.gitignore` has an unanchored `julia*` pattern, so a new file or folder
  whose name starts with `julia` is ignored unless it is un-ignored, as
  `src/dmrgpy/juliapkg.json` is.

## Running / verifying changes

`tests/` is a real pytest suite. Run it with `python run_tests.py` from the repo root (a thin wrapper: `pytest tests`
from the repo root, then `clean.py`) or plain `pytest tests`. With `-j 2`
two processes share the test files, and no file runs in both.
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
the default suite, 6189 tests without `julia_live`, and
`DMRGPY_FULL_SUITE=1 pytest tests` is the full suite, 6712 tests without
`julia_live`, the sweep before a release. With two processes the default
suite took 58 minutes on a Triton Cascade Lake node on 2026-12-31 (it was 25
minutes on one core on 2026-12-13). The difference is
`tests/full_suite.txt`, read by `tests/conftest.py`: the v2 and
`julia_live` cases beyond one per capability row, the heavy v3 and
`"python"` tests whose property a smaller default test already checks,
and the full size of each test that runs shrunk by default. A node id
named on the command line always runs. A rule line of a rule file that
says "full suite only" has its pinning test there. **The rule for every new test**,
pyqula's rule, locked here on 2026-12-13: a new test checks physics only
(agreement with ED or a second backend, an exact limit, a sum rule, a
symmetry, a paper; for a refusal, one case per mechanism, and never
error wording, aliases or return shapes), the default suite stays under
one hour with two processes at once on a Triton Cascade Lake node
(`python run_tests.py -j 2 -k "not julia_live"`, the author's pick of
2026-12-31; it was 30 minutes on one core before), and a new test may replace
an old one that it covers. It is at 58 minutes, so a new test of more than a
few seconds has to replace one or go to the full suite. A heavy check gets a small default case and its full size goes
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
two hours on one core of Triton (without `julia_live`), and an agent is one
Python process. An agent runs its
new tests and the tests of the files it touched, and reports; every
agent brief says so, and no brief asks for a run over the whole suite,
also not as a measurement. The main session runs the whole suite only
when the author asks to push and approves the run (the push gate below).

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

Since 2026-08 a series of hole hunts searched the code for numbers that
are plausible and wrong. Every finding was reproduced, handed to a
reviewer briefed to refute it, and fixed or recorded as open. The list of
the records (`docs/audit_*.md`), what a hunt leaves out by construction
and what the records leave open are in `.claude/rules/audits.md`. Four
things to read before changing the kind of code they cover:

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

The durable rules the hunts left are one line each, with the test that
pins it, at the top of the rule file of their part of the code, and in
full below those lines: `session.md` (ground state, session, dispatch and
static observables), `thresholds.md`, `dynamics.md` (dynamical
correlators and real-time evolution), `non-hermitian.md`, `thermal.md`
(finite temperature), `mps-algebra.md`, `pyitensor.md` and `kondo.md`
(Kondo, NRG and ESR-STM). Open that file and the finding before undoing a
rule, by hand if the session reads with `cat` or `sed`.

## Hard problems stay on Opus

Opus is used for every task, also the hardest ones, locked by the author on
2026-12-24 ("lock that from now on we use opus also for the hardest tasks").
It replaces the rule of 2026-11-26 that suggested Fable for them. Every
Agent call and every `agent()` of a workflow passes `model: "opus"`. For a
derivation that decides a threshold or a bound, a numerical failure with no
clear mechanism, or the design of a new algorithm that resists a first
attempt, a second Opus agent takes it from the start, without the conclusion
of the first one, and what stays open is said plainly to the author. The
usual cap of at most three Python processes at once across all agents holds.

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
- **Push gate: subset, then the suite only when the author asks to push.**
  A commit needs the tests of the touched files to pass. A run over the
  whole suite (the default one, or `DMRGPY_FULL_SUITE=1` before a release)
  happens only when the author asks to push, and only after the author
  approves that run then; it is never started on its own as a gate, also not
  in the background. This was locked by the author on 2026-12-18 ("cancel,
  and lock that the full suite runs just before i ask pushing, if i approve
  it does"), after a suite started on D22 as a push gate held 8 GB of its
  queue and blocked the calculations. In practice: when the author asks to
  push, say which commits are untested by the suite and ask whether to run
  it, then push after it passes. The approved run goes to the cluster when
  it is reachable (the author, 2026-12-18: "if triton accesible, suite can
  run in triton"; how is in `CLAUDE.local.md`), otherwise to the GPU
  workstation's queue. A failure is fixed first thing. `julia_live`
  runs when Julia code changed. A push still needs the author's go.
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
`groundstate.py::gs_energy_generalized` goes to ED below these sizes too for
a Hermitian H, and so does a non-Hermitian H since 2026-12-26. The outer
iteration on DMRG must not run on such a chain: it returned the Rayleigh
quotient of a state no sweep ever touched, a silently wrong number (-0.3049 for
an exact -0.5). A conserved sector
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
