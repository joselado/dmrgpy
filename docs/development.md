# DMRGPY development notes

## 1. Overview

DMRGPY is a Python library for quasi-one-dimensional quantum lattice
models — spin chains, spinless and spinful fermionic chains, Kondo
chains, parafermion chains, and bosonic chains — solved with matrix
product state (MPS) methods, principally the density matrix
renormalization group (DMRG). Most calculations can also be run with
exact diagonalization (ED) on small systems, so DMRG results can be
cross-checked against an exact reference.

The library exposes a single, backend-agnostic Python API
(`src/dmrgpy/`). The same physics — Hamiltonian, observables, sites — is
written once, and DMRGPY dispatches the actual numerical work to
whichever solver is requested or available:

- **DMRG**, run in-process through a compiled C++ extension
  (`itensor_version=2` or `3`, built against a vendored copy of the
  [ITensor](https://itensor.org/) library);
- **DMRG**, run through a live, in-process Julia session using
  ITensors.jl (`itensor_version="julia_live"`);
- **DMRG**, run in a from-scratch, pure-Python/NumPy/SciPy
  reimplementation of the ITensor v3 API subset DMRGPY needs
  (`itensor_version="python"`) — no compiler or external language runtime
  required at all;
- **ED**, a pure-Python fallback for small systems (dense/sparse matrices
  via NumPy/SciPy), used automatically whenever a requested compiled
  backend is not available, and useful on its own as a correctness
  reference for DMRG.

## 2. Installation

There are two independent install paths, and they cover different
backends:

- **`pip install dmrgpy`** (via the repo's `pyproject.toml`) installs the
  pure-Python part of the package only — the ED backend and the
  pure-Python `itensor_version="python"` DMRG/TDVP backend both work
  immediately, no compiler needed. The compiled C++ backends
  (`itensor_version=2`/`3`) are *not* on PyPI: they're built against a
  ~400MB vendored copy of ITensor, and `pyproject.toml` excludes
  `mpscpp2`/`mpscpp3` from the distributed package entirely (see its own
  comments). Without them, DMRGPY still works end to end — it just falls
  back to ED/`"python"` (see mode.py) — but if you want the compiled
  backends you need the git-clone path below instead.
- **A git clone + `python install.py`** is required for the compiled C++
  backends (and is how this repository is developed). DMRGPY is used
  directly from `src/`, added to `PYTHONPATH` (or symlinked into
  `site-packages`) by the installer.

```bash
python install.py                        # compiles ITensor v3 (mpscpp3, the default) + its pybind11 extension
python install.py --itensor-version=2     # compiles ITensor v2 (mpscpp2) instead
python install.py --itensor-version=both  # compiles both v2 and v3 backends
python install.py --gpp=g++-6             # use a specific compiler (needs g++ >= 6, LAPACK/BLAS)
python install.py --doctor                # check build requirements only, skip the build
python install.py --extension-only        # rebuild only the pybind11 extension (after a C++ edit)
python install.py --build-only            # build and self-test, change nothing outside the checkout
python -m dmrgpy.doctor                   # which backends load here, and how each was built
python install_julia.py                   # alternative/additional: Julia backend
```

`install.py` first verifies every build requirement by actually trial
compiling and trial linking it (a C++ compiler, LAPACK/BLAS, `pybind11`,
`make`) rather than just checking version strings, auto-detecting a
working compiler (preferring a conda-provided one when running under
conda Python, since the extension shares a process with conda's own
numpy/scipy). Only once every requirement is confirmed does it compile
the vendored ITensor static library and the pybind11 extension for the
requested backend version(s). If nothing is compiled at all (the
extension build fails, or the user only ran `install_julia.py`), DMRGPY
still works: `itensor_version="python"` requires no compiled extension,
and every call transparently falls back to ED when a requested compiled
backend isn't present.

What the installer leaves behind, and who reads it:

- **`mpscppN/build_config.mk`** holds the interpreter and the compiler
  command that `install.py` validated. The Makefile of the backend includes
  it, so `make pybind` by hand, the step after a C++ edit, builds with the
  same ones. Without the file the Makefile's own detection decides.
- **`mpscppN/build_info.json`** is the record of the build: compiler, flags,
  BLAS/LAPACK, interpreter, loaded environment modules, conda environment,
  commit, and a hash of the C++ sources of the extension
  (`src/dmrgpy/buildinfo.py`; the `pybind` target stamps the hash after
  every link). It also holds the key of the ITensor library, a hash of the
  vendored sources and of the configuration, which is how a second
  `python install.py` knows that ITensor need not be compiled again.
- **`install_v<N>.log`** is the full output of the last build.

`cppext.py` uses the record at import. An extension that is there and does
not load (it was compiled for another interpreter, or a library it needs
is missing because a module is not loaded) gives a `RuntimeWarning` with
the reason, where it used to count as "not compiled". An extension that is
older than its sources gives a warning that names
`python install.py --extension-only`. `cppext.status(version)` returns the
state as a dict, `cppext.explain(version)` as a sentence, and
`python -m dmrgpy.doctor` prints it for every backend; with `--selftest`
it also solves a 6-site Heisenberg chain on each compiled backend against
ED, which is the test `install.py` runs in a fresh process after a build.

The compiler flags of both backends are in `installtk/buildflags.py`, and
the requirement check compiles a small program with them, so a compiler
that cannot build ITensor v3 fails in the check. On x86-64 with GCC the
flags are the ones every earlier build used. Clang gets ITensor's own
Clang flags (no `-fconcepts`) and other architectures get no `-m64`; these
two paths are written from ITensor's `options.mk.sample` and have not been
run on such a machine.

No compiler or pybind11 is needed at all to use `itensor_version="python"`
— only NumPy/SciPy/SymPy/`numba` (all four are core `pip install dmrgpy`
dependencies; `numba` is required rather than optional because
`algebra/kpmextrapolate.py` imports it at module level, and that module
is reached unconditionally from `manybodychain.py` via
`dynamics.py`/`kpmdmrg.py` — this is separate from `pyitensor`'s own
opt-in JAX/numba-accelerated matvec kernel, which *is* genuinely optional
and off by default, see §5.4). `jax` is optional either way.

### 2.1 Releasing a new version to PyPI (maintainers)

`release_pypi.py`, run from the repo root, automates cutting a release of
the pure-Python distribution described above:

```bash
python release_pypi.py                     # build + validate + upload to TestPyPI
python release_pypi.py --repository pypi    # the real thing
python release_pypi.py --no-upload          # build + validate only, upload nothing
python release_pypi.py --skip-tests         # skip `pytest tests` (faster iteration)
```

It runs the full `pytest tests` suite, rebuilds `dist/*.whl`/`dist/*.tar.gz`
from a clean `dist/`/`build/`, runs `twine check` on both artifacts, then
installs the built wheel into a throwaway virtualenv (not from `src/`, so
missing package-data or import bugs actually surface) and cross-checks the
pure-Python DMRG backend against ED on a small Heisenberg chain before
asking for interactive confirmation (`--yes` skips the prompt) and
uploading. See CLAUDE.md's "Packaging / PyPI" section for the specific
`pyproject.toml` pitfalls this guards against (the `numba`-driven
`requires-python` floor, the `juliapkg.json` package-data entry, etc.). A
given version can never be re-uploaded to (Test)PyPI once published — bump
`pyproject.toml`'s `[project].version` for the next attempt, then tag it:
`git tag vX.Y.Z && git push origin vX.Y.Z`.

## 3. Quick start

```python
from dmrgpy import spinchain

spins = ["S=1/2" for i in range(30)]      # 30-site spin-1/2 chain
sc = spinchain.Spin_Chain(spins)          # create the chain object

h = 0                                     # build the Hamiltonian symbolically
for i in range(len(spins) - 1):
    h = h + sc.Sx[i] * sc.Sx[i + 1]
    h = h + sc.Sy[i] * sc.Sy[i + 1]
    h = h + sc.Sz[i] * sc.Sz[i + 1]
sc.set_hamiltonian(h)

print("Ground state energy:", sc.gs_energy())
```

Every calculation follows this pattern: build a chain object for the
model of interest, build a Hamiltonian (and any observables) out of the
chain's own operators, call `set_hamiltonian`, then call one of
`Many_Body_Chain`'s methods (`gs_energy`, `get_gs`, `vev`, `get_excited`,
`get_dynamical_correlator`, time-evolution methods, ...). Most methods
accept a `mode="DMRG"|"ED"` keyword so a result can be cross-checked
against exact diagonalization on small systems, e.g.:

```python
print("Energy with DMRG:", sc.gs_energy(mode="DMRG"))
print("Energy with ED:",   sc.gs_energy(mode="ED"))
```

The `examples/` directory contains 100+ self-contained scripts, one per
physical model or feature, organized into thematic subfolders
(`groundstate/`, `staticcorrelators/`, `dynamical_correlator/`,
`spin_models/`, `fermion_models/`, `boson_models/`, `time_evolution/`,
`excited_states/`, `entanglement/`, `topological/`, `kondo/`,
`non_hermitian/`, `finite_temperature/`, `magnetization/`,
`backend_comparison/`, `utilities/`, `algebra/`, ...), and doubles as the
project's de facto regression suite (there is no separate unit-test
suite for the Python code). See `examples/readme_examples/` for the
snippets shown in `README.md`, and `examples/backend_comparison/` plus
the `v2_VS_v3_*`-named examples living inside each theme folder (e.g.
`examples/spin_models/v2_VS_v3_heisenberg_spin_half`) for scripts that
directly compare backends against each other on correctness, and
`examples/groundstate/backend_timing_gs_energy/` for timing.

## 4. Architecture

### 4.1 Entry-point classes

Each physical model is a thin subclass of `Many_Body_Chain`
(`manybodychain.py`), which holds all shared state — bond dimension,
sweep count, cutoffs, mode, temp folder, etc. — and implements the
generic operations: `set_hamiltonian`, `gs_energy`, `vev`, `get_gs`,
correlators, time evolution, entanglement entropy, and more. Model
modules just define the local Hilbert space and convenience operators
for that statistics:

| Module | Class | Notes |
|---|---|---|
| `spinchain.py` | `Spin_Chain` | alias of `Many_Body_Chain` itself |
| `fermionchain.py` | `Fermionic_Chain` | spinless fermions; `C`/`Cdag`/`N`, Jordan-Wigner string `F` |
| `spinfermionchain.py` | `Spin_Fermionic_Chain` | spinful fermions |
| `bosonchain.py` | `Bosonic_Chain` | bosonic sites |
| `parafermionchain.py` | `Parafermion_Chain` | parafermion sites |
| `mixedchain.py` | `Mixed_Spin_Fermion_Chain` | mixes spin sites and spinful-fermion locations in one chain |

Every model constructor forwards its keywords to `Many_Body_Chain.__init__`,
where a keyword naming a chain setting is assigned after the session is
built, as if assigned after construction, and anything else, including the
operator lists the model class built before calling it, raises `TypeError`
(`sites.check_settings`). The test is an explicit allowlist,
`sites.SETTINGS`, the 36 solver settings every chain holds, so a new
setting has to be added there or it is refused, and it reads nothing off
the chain but its class name, which is how `Thermal_Spin_Chain` runs the
same check under its own name before it builds its chain. `sites.STATE`
is kept for its messages, the reason each state name is refused (usually
the setter to call instead). Until the 2026-09-25b pass the rule was "a public attribute the chain
has that is not a method, less `STATE`", which admitted nine names that
are not settings: the four Hamiltonian accumulators `hopping`, `hubbard`,
`pairing` and `exchange` that `update_hamiltonian()` sums, so
`Fermionic_Chain(4, hubbard=2.0)` added $2\,\mathrm{Id}$ to the
Hamiltonian `set_hoppings()` then built, and five attributes nothing read
(`fields`, `resorder`, `resordered_indexes`, `hubbard_matrix`, `fit_td`),
which are gone from `Many_Body_Chain.__init__` (2026-09-25b record,
finding 4). The accumulators and their setters (`set_hoppings()`,
`set_hubbard()`, their spinful and spinless variants, the `_MB` helpers
and `update_hamiltonian()`) have since been removed, so a Hamiltonian is
always a sum of operators passed to `set_hamiltonian()`; their names stay
in `sites.STATE` so that such a keyword points there.

All of the above build `self.sites`, the list of per-site type codes
passed to `Many_Body_Chain.__init__`, from a **uniform** repetition of a
single type code (e.g. `[0]*n` for `Fermionic_Chain`). Nothing in
`sites.py`/the C++ or pyitensor `Chain` constructors actually requires
this — the site-construction layer (`mpscppN/get_sites.h`'s
`SpinX(std::vector<int> const&)`, `pyitensor/sites/siteset.py::SiteX`)
already accepts an arbitrary, heterogeneous per-site type-code list.
`bosonchain.py::SpinBoson_Chain` and `mixedchain.py::Mixed_Spin_Fermion_Chain`
are the two model classes that build such a heterogeneous list directly
(spin+boson, and spin+spinful-fermion+boson respectively), each following the
same pattern: build every operator that could be meaningful at *any*
site, then mask the invalid combinations to the literal int `0` per
site. `Mixed_Spin_Fermion_Chain` represents a spinful-fermion location as
a pair of physical spinless-fermion (type-code 0) sites, exactly like
`fermionchain.Spinful_Fermionic_Chain`, so it reuses the existing
`C`/`Cdag`/`A`/`Adag`/`F` operator vocabulary and Jordan-Wigner code
unchanged. It currently only supports `itensor_version` `3` and
`"python"`: a Jordan-Wigner string that has to cross a non-fermionic
(spin) site relies on `SiteSet::op()`'s "unrecognized `F` request
resolves to identity" fallback, present in ITensor v3
(`mpscpp3/ITensor/itensor/mps/siteset.h`) and in pyitensor's own
`SiteType.matrix()` (`pyitensor/sites/base.py`), but not in ITensor v2
(`mpscpp2/ITensor/itensor/mps/siteset.h`), which would hard-abort
instead.

`Mixed_Spin_Fermion_Chain` has an ED backend,
`edtk/mixededchain.py::MixedSpinFermionED`, an `EDchain` subclass built from
the chain's flat physical type list (`self.sites`): type 0 is a two-state
fermion mode, 2S+1 a spin. Single-site names are built lazily as sparse
Kronecker products and cached in `self.operators`. `C` and `Cdag` at mode p
carry Z=1-2n on the fermion modes k<p only, and `F` is the identity on a
spin site, which is the convention of `jordanwigner.py`, of ITensor v3's
`SiteSet::op()` fallback and of pyitensor, so no third convention exists.
The names are `C`, `Cdag`, `N`, `A`, `Adag`, `F`, `Id` on fermion modes and
`Sx`, `Sy`, `Sz`, `Sp`/`S+`, `Sm`/`S-`, `S2`, `Sx2`, `Sy2`, `Sz2`, `F`, `Id` on
spins; `ISy` is not built, as in `pychain/build.py`'s Spin_Chain ED, and an
unknown name raises ValueError. The Hilbert space is 4^{n_F} prod(2S+1),
capped at 2^20 states. Everything else (vev, excited states,
`edtk/dynamics`, `timedependent`, finite temperature, `sector_restrict`) is
the generic `EDchain` path, and `mode.py`'s v3 ns<3 and `"python"` ns<2
fallbacks now answer on this chain instead of raising.

Sectors on the mixed chain. `get_sector_charge_operators` gives total Sz in
2*Sz units (2 Sz on spin sites, Nup-Ndn on fermion locations) and Nf when a
fermion location exists. On DMRG the modes of a fermion location carry Sz
next to Nf through the spin labels of `_site_spins()` (§4.3a), and a spin
site carries Sz, so Sz alone and (Nf, Sz) are sectors on every backend with
sectors. So is Nf alone: a DMRG site set needs a charge
on every site, and a spin site takes one block of charge zero
(`neutral_index` in `get_sites.h`, `SiteX._names_at`, `sites_qn.jl`).
`submode="SECTOR"` runs in (Nf, Sz) when H conserves both, and in Nf
when it conserves only that. Pinned by `tests/test_mixed_nf_sector.py`,
`tests/test_mixed_chain_ed.py` and `tests/test_interleaved_sz_sector.py`;
`tests/_dense_jw_reference.py` is the independent dense oracle, with a
`dims` argument for spin-1 sites.

`fermionchain.Spinful_Fermionic_Chain_Native` uses site-type code `1`
instead (`HubbardSite`/`ElectronSite`, ITensor v3's own stock 4-state
site, `mpscpp3/ITensor/itensor/mps/sites/electron.h`) -- one
tensor-network site per physical site instead of `Spinful_Fermionic_Chain`'s
two interleaved type-0 sites. `mpscppN/get_sites.h`'s site-type dispatch
already had a branch for code `1` (`SpinX`'s `HubbardSite` case, both
constructors) before this class existed; only `mpscpp3` (the C++ side)
and ED (`pyfermion.mbfermion.MBFermion.get_operator`, extended to
understand `Cup`/`Cdn`/`Cdagup`/`Cdagdn`/`Nup`/`Ndn`/`Ntot` at a physical
site index) actually wire it up today -- `mpscpp2` never registered a
Hubbard/Electron site. pyitensor (`sites/fermion.py`'s `ElectronSite`)
and `mpsjulialive` (ITensors.jl's own `"Electron"` site, see "The parity
surface on `julia_live`" in section 4.6) implement code 1 too. See `fermionchain.py`'s class docstring for
why this alternative isn't a general-purpose speedup over
`Spinful_Fermionic_Chain` despite the halved site count (a directly
measured result, not a theoretical claim).

`bosonchain.Bosonic_Chain` uses a *range* of type codes rather than a
single one: `100+dim` per site, `dim` being the requested local Hilbert
space dimension (`Bosonic_Chain(n, maxnb=[...])`, default `dim=4`, i.e.
code `104`). This lets `mpscpp3/get_sites.h`'s `BosonFourSite`
(`extra/bosonfour.h`, generalized from a hardcoded 4-level site to an
`Args("MaxOcc",...)`-driven arbitrary occupation cutoff) build a site of
the actual requested dimension instead of always the fixed 4-level one
regardless of `maxnb` — previously a real, silent bug: the DMRG session
only ever saw type code `104` no matter what `maxnb` was, so DMRG and ED
results silently diverged for any non-default value. `itensor_version=3`
and `itensor_version="python"` both understand the extended `102..199`
range today — pyitensor's `siteset.py::_site_class()` routes it to
`sites/boson.py::get_boson_site(dim)`, a small factory that builds (and
caches) a `SiteType` subclass per requested dimension the same way
`BosonFourSite` is generalized on the C++ side, since pyitensor's
`SiteType` machinery is otherwise entirely class-level (no per-instance
state) and has no other way to parameterize a site's dimension.
`mpsjulialive/sites.jl` builds the same range as ITensors.jl `"Boson"`
sites of dimension `code-100`. `mpscpp2` still only handles the single
code `104`, so a non-default `maxnb` should be run under
`itensor_version=3` (the default), `"python"` or `"julia_live"` for
cross-backend agreement. ED
(`pyboson/boson.py::BosonChain`) always builds the exact requested
per-site dimension regardless of backend. On `itensor_version=2`,
`Bosonic_Chain` and `SpinBoson_Chain` with a boson site that does not
have 4 levels raise a `ValueError` before the session is built
(`bosonchain._check_backend_supports_maxnb`), since ITensor v2 would
abort the process.

The ED object of `bosonchain.SpinBoson_Chain` is
`pyboson/boson.py::SpinBosonChain`, a `BosonChain` whose spin sites take
the matrices of `edtk/mixededchain.spin_matrices`. It has the cap of
`BosonChain`, 10000 states, applied to the sector when one is set. The chain
has `Nb` on its boson sites and `Sz` on its spin sites. Both together are a
sector on ED and on DMRG. So is one of them
alone, where the other sites take the charge zero. A spin can also be written as a two-level boson
site of a `Bosonic_Chain`, as `spin_boson_chain()` does (section 4.8e).

### 4.1b Infinite chains (`infinitechain.py`, `pyitensor/idmrg.py`)

`Infinite_Many_Body_Chain`/`Infinite_Spin_Chain` (`infinitechain.py`) are
a deliberately **independent** object, not a `Many_Body_Chain` subclass:
`Many_Body_Chain`'s whole design (mode dispatch between DMRG/ED, a fixed
`self.ns`-length site list, KPM/dynamics/entanglement/excited-states
machinery) assumes a *finite* chain throughout, and none of that has any
meaning for a translationally-invariant, infinite unit-cell chain.
`itensor_version="python"` (default) and `3` are supported, and
so is `"julia_live"`, whose own solver is a VUMPS for `n_uc<=2` with
nearest-cell couplings (`mpsjulialive/vumps.jl`). `mpsjulialive/vumps.py`
copies its state into the `VUMPSResult` of `pyitensor/vumps.py`: AL, AR, C and
AC have the same index order there, and GL, GR and the energy per cell are
solved again from them (`idmrg_excitations._state_environments`). All readers
then take the branch of `"python"` (`Infinite_Many_Body_Chain._engine`). The
other solves (`gs_method="idmrg"`, a longer reach, `n_uc>2`; `_julia_solves`)
run on `"python"` with a RuntimeWarning. Constructing
it on `2` raises `NotImplementedError`. The public surface is deliberately narrow: `set_hamiltonian`,
`gs_energy` (energy *per site*, the physically meaningful quantity for an
infinite system), static `vev`/`correlator`, and (via a finite-window
reduction to the existing finite-chain KPM stack, see below)
`kpm_finite` — no excited states, no entanglement/entropy in v1.
Conserved sectors are not available for infinite chains: the class has
no `set_conserved_sector`.

**Quenches and thermal averages (`pyitensor/itebd.py`).**
`evolve_and_measure` and the `T=` of `vev`, `correlator`,
`get_magnetization` and `get_density` run iTEBD on dense arrays, for both
backends and both `gs_method`s, since `_itebd_state` reads the stored ground
state as arrays. `Blocks` cuts the chain into blocks of w sites, with w the
smallest number for which every coupling lies on two neighboring blocks
(`blocks_fit`), at most its reach in sites. H is then a sum of matrices on
such pairs (`Couplings`). Where these blocks have more than 16 states
(`NEAR_BLOCK_DIM`), the blocks are the smallest ones for which a term acts on
at most two of them, at any distance (`blocks_for`), and a gate on two distant
blocks is applied after one of them was moved next to the other by swaps
(`Couplings._swap_steps`). The swap carries the sign of two exchanged fermions,
which replaces the Jordan-Wigner string, and moves the ancilla with its block. The
step is then the composition of one product over all pairs with the same
product in reversed order, with the shares `COMPOSITION` that S6 gives. The
size of the unit cell does not enter. `State` is a period of an
even number of blocks that holds whole cells, in right-canonical form with
Schmidt values, updated as Hastings does. A step is the
fourth-order splitting S6 of Blanes and Moan. A gate that is not unitary, in
imaginary time or under a non-Hermitian H, spoils the canonical form, so
`canonicalize` restores it after each step from the two fixed points of the
transfer matrix. A thermal state is the purified identity, each block with
its copy as an ancilla index that no gate touches, so the Jordan-Wigner
strings stay on the physical index alone. The checks of a run are the dropped
weight, which warns above `QUENCH_DISCARDED`, and the energy drift.

**Non-Hermitian Hamiltonians.** VUMPS and iDMRG solve Hermitian local
problems, so `set_hamiltonian` tests the Hermiticity of the sum over all the
cells with random product states (`itebd.is_hermitian`), and `gs_energy` of a
non-Hermitian H evolves a random state in imaginary time instead
(`itebd.lowest_state`). The result is an `itebd.State` (`_evolved_state`), which
the static readers take through the code of the thermal state.

**Superpositions of ordered states (`pyitensor/branches.py`).** iDMRG in an
ordered phase converges to a superposition of the ordered states. Its transfer
matrix has one eigenvalue equal to 1 per state, up to 1e-9 or less, so an
eigensolver has no unique answer. The fixed points of its cell therefore come
from products of the transfer matrix with the Schmidt weights of the state
(`idmrg._guided_fixed_point`, `Chain::ic_guided_fixed_point`), which keep the
weight of each ordered state. `branches.split` finds the ordered states: the
left fixed points of a left-canonical cell are the matrices that commute with
all its tensors, so the eigenspaces of a random Hermitian one are the blocks of the
bond space. `summps` goes the other way and writes the ordered states of two
chains as the blocks of one cell (`branches.join`), in mixed gauge for VUMPS, so
the ordinary readers of both backends take it.

A state can also repeat only after several cells. VUMPS on a one-site cell gives
an antiferromagnet as the superposition of its two Néel states: the bond space
is a cycle of two blocks, and the transfer matrix has the eigenvalues 1 and -1.
`branches.ordered` repeats the cell until each ordered state has a block of its
own. `Infinite_Many_Body_Chain._state_period` is the resulting period, and the
static readers go over it and not over the cell, by `_ordered_states`. An
operator acts on each part of the state by itself (`_apply_to_parts`), and the
operator that leaves several states out of one goes through
`branches.canonical_sum` (`_apply_into_parts`). The chain that `summps` or
`apply_operator` returns keeps the list of its parts (`_derived_chain`), since
two states that are close to each other cannot be found again in the joined
tensors.

VUMPS does not converge on a cell shorter than the period, since C holds the
states of the cycle with weights that change in every iteration. `gs_energy`
then solves the longer cell (`_solve_over_the_period`), stores the
superposition of its translates in mixed gauge (`branches.translates`), and
keeps the solved chain in `_period_twin`. The excitations, their weights and the
window correlators need one ordered state, and are read from that chain. Where
VUMPS converges on the superposition, these readers solve the longer cell
themselves, and the stored state stays as it is.

**Backend dispatch, unlike the finite-chain `mode.py`, is explicit rather
than automatic**: `gs_energy` branches directly on `self.itensor_version`
rather than falling back silently (there's no ED oracle for an infinite
system to fall back *to*). `itensor_version="python"` runs
`pyitensor/idmrg.py`'s own growing algorithm (see below) and keeps the
resulting `IDMRGResult` in `self._result` for `vev`/`correlator` to reuse.
`itensor_version=3` instead calls the compiled `mpscpp3` backend's
`Chain::idmrg_ground_state` directly — a line-by-line C++ port of the same
algorithm (built from the start with fresh Index objects on every
automaton tensor to sidestep the duplicate-Index bug class described
below, rather than needing the same retrofit). The two implementations had
diverged for a while — the Python side gained McCulloch's wavefunction
prediction, the theta-cell extraction and the energy baseline described
below, and none of the three was ported — but **all three are ported
now** (`idmrg_wavefunction_prediction`, `idmrg_theta_cell` +
`ic_canonicalize_cell`, `idmrg_subtract_energy_baseline`), and with the
unit cell in hand the static observables built on it follow:
`Chain::idmrg_onsite_expectation`, `Chain::idmrg_two_point_correlator` and
`Chain::idmrg_local_excitation_gap`. So `vev`/`correlator` work under
`gs_method="idmrg"` on this backend too; `self._result` is still left
`None` on the v3 path (it is a `"python"`-backend-only cache), because
everything the v3 observables need lives inside the C++ `Chain` as private
snapshots. `test_itensor_version3_matches_python_backend` now compares the
converged *state* (`vev` plus a short `correlator` sweep) rather than only
the energy density, which was never the part that differed, so the
divergence is guarded rather than merely documented; `tests/
test_idmrg_correlator_v3.py` covers the new surface directly. Since
2026-12-24 `Chain::idmrg_superblock` exports the last superblock for the
`window>0` variant of `local_excitation_gap`, and `idmrg_cell_tensor`/
`idmrg_load_cell` export and load the cell for the iMPS algebra
(`imps_overlap`/`apply_mpo`/`imps_sum`), both on the kernels of
`pyitensor/idmrg.py`.
Benchmarked (S=1/2 uniform Heisenberg chain, `maxm=30`, `maxiter=60`,
`etol=1e-9`): v3 is ~2.6-2.7x slower than `"python"` at both `n_uc=1` and
`n_uc=2`, with energy-density agreement between the two backends to
~1e-8. This is the *gapless* (critical) case, the hardest for any
Krylov-based local solve since the correlation length diverges and the
local 2-site Arnoldi solve genuinely needs close to its full
`krylovdim` to converge at every macro-iteration (confirmed by direct
instrumentation) — for a *gapped* model the same local solve typically
converges in far fewer Krylov vectors, and v3 can end up *faster* than
`"python"` (confirmed directly on a dimerized `n_uc=2` chain: v3 0.08s
vs `"python"` 0.23s at `maxm=30`, `maxiter=60`). This asymmetry is
`arnoldi_smallest_real`'s own `early_tol` early-exit at work (see its
own doc comment): every other caller of that shared Arnoldi
routine opts out (`early_tol<0`, the default) and is completely
unaffected (the NH-DMRG sweep has its own `nh_krylov_schur` since
2026-11-15); only `idmrg_local_solve`'s own call opts in,
checking the same residual-tolerance criterion the between-restart
check already trusted, just checked incrementally (every 3rd
Krylov-vector addition, from `m>=8` on) instead of only once a full
`krylovdim`-size subspace has been built — mathematically the same
"stop once already converged" logic the pre-existing "happy breakdown"
branch already relied on (an exactly-zero residual), just generalized
to a tolerance. `TagSet` string-tag parsing (`"Site"`/`"Link"`/`"a"`)
was also confirmed by profiling to be a real, multi-percent cost on its
own (repeated on every Krylov iteration and every micro-step) and is
now cached in function-local statics instead of re-parsed per call.
`Chain::idmrg_ground_state` is reached by constructing a `Chain`
directly from the unit cell's own `site_types` (`cppext.get_backend(3).
Chain(self.site_types)`), the same low-level pattern `nhdmrg.py` uses for
its own compiled-backend calls (`H.to_terms()` fed straight into
`self._session.<method>(...)`) — terms are shifted from `infinitechain.py`'s
own 0-based `h_intra`/`h_inter` site convention to the codebase's usual
1-based one via the same `MultiOperator.to_terms()` every other compiled
backend call already uses -- but, uniquely among this codebase's compiled
backend calls, with **`jordan_wigner_transform=False`**: the infinite path
hands the C++ side the raw, untransformed operator names.

That is not an optimization but a correctness requirement, and getting it
wrong is what left `itensor_version=3` unable to run a fermionic infinite
chain at all until 2026-08-22. `multioperator.jordan_wigner()` is the
*finite*-chain transform: it makes every fermionic operator at site `s`
carry an explicit `F` on sites `1..s-1`, a string anchored at site 1 of
the chain. An infinite chain has no site 1, and each `F`
factor lands on a site of its own -- so `Chain::idmrg_ground_state`, which
then took terms on two sites only, rejected any term whose endpoints were not adjacent (the adjacent case
happens to survive, because the global string then collapses to exactly
the correct endpoint-`F` composition with nothing in between, which is why
the spin-only test suite never noticed). Both backends now thread the
string themselves, locally and translation-invariantly between each term's
own two endpoints: `pyitensor/idmrg.py`'s `_term_site_matrices` (which
always did) and `mpscpp3/chain_session.h`'s `idmrg_classify_terms`, a port
of it -- fermionic reordering sign, the endpoint `F` factor,
`IdmrgBond::mats_mid` (the matrices of the sites between the two ends,
which `idmrg_build_row` puts along that bond's pending channel), and
rejection of odd total fermion parity. An entry of `mats_mid` is `Id`, `F`
where the string is open, or the operator that the term has on that site,
so a term can act on any number of sites, and every reader takes it from
the automaton. `idmrg_classify_terms` serves
`Chain::vumps_ground_state` too, so one implementation covers both
`gs_method`s. Odd-parity terms are additionally caught in
`infinitechain.py`'s own `_canonicalize_hamiltonian`, on the raw terms
every backend shares, so that they give the same exception. The C++
rejection behind it throws. `gs_method="idmrg"` on a cell of more than 2
sites is out of reach of the growth loop: the setter of `gs_method` takes
`"vumps"` there and warns. `infinitechain.gs_energy` refuses `maxiter`
below 2 for iDMRG before either backend. Cross-site
correlators of fermionic operators are a separate, still-unthreaded code
path and are refused outright -- see `Infinite_Many_Body_Chain.
correlator`'s own guard.

**A third `gs_energy` dispatch option: VUMPS.** `pyitensor/vumps.py`
implements Variational Uniform Matrix Product States (Zauner-Stauber,
Vanderstraeten, Fishman, Verstraete, Haegeman, arXiv:1701.07035) as a
completely independent ground-state solver, reached via
`self.gs_method="vumps"` (the default since 2026-08-08, on EITHER
`itensor_version` -- `itensor_version=3` calls `Chain::vumps_ground_state`
instead, see below) rather than `pyitensor/idmrg.py`'s growing algorithm
(`self.gs_method="idmrg"`). Unlike that growing algorithm
— which extends a finite window indefinitely and truncates it back down
to `maxm` at every micro-step, so its own converged unit cell is only an
approximation to the true `maxm`-dimensional optimum — VUMPS solves
directly, in the thermodynamic limit, for the mixed-gauge `{AL, AR, C}`
fixed point at a FIXED target bond dimension (`self.maxm` doubles as
VUMPS's own `D`). `vumps.py` reuses `idmrg.py`'s automaton builder
(`_build_automaton`) and low-level transfer-matrix primitives
(`_apply_transfer`/`_apply_transfer_from_left`/
`_dominant_right_fixed_point`/`_dominant_left_fixed_point`/
`_canonicalize_periodic`) and `idmrg_excitations.py`'s own dense-
regularized-environment machinery (`_op_transfer_matrix`/`_cap_left`/
`_cap_right`/`_apply_op_ket`/`_dense_linear_map`/`_pending_channels`/
`_onsite_matrix`) rather than re-deriving any of that — the only
genuinely new derivations are the one-sided (`GL` from `AL` alone, `GR`
from `AR` alone) regularized-environment solves and the `H_AC`/`H_C`
effective-Hamiltonian actions themselves (see `vumps.py`'s own module
docstring for the full algorithm and diagram list). `self._vumps_result`
(a `pyitensor.vumps.VUMPSResult`, distinct from `self._result`'s
`IDMRGResult`) holds the converged state. Despite being a grouped-
supersite representation with no per-sublattice tensor list, `vumps.py`
itself now also implements `onsite_expectation`/`two_point_correlator`
directly on a `VUMPSResult` (mirroring `idmrg.py`'s own same-named
functions' public signature): unlike `idmrg.py`, which needs left- and
right-fixed-point eigenproblems because its own converged cell is only
approximately (left-)isometric, VUMPS's converged `AC` is already the
exactly-
normalized single-(super)site reduced state (Vanderstraeten, Haegeman,
Verstraete, arXiv:1810.07006, Eq.(34)) and `AR` is exactly right-
orthonormal, so both the left closure (via `AC`) and the right closure
(via `AR`, for a correlator spanning multiple unit cells) are exact
contractions with no eigensolve at all — a physical sub-site operator is
embedded into the grouped `d_g x d_g` space via `_embed_group_operator`
(`np.kron` in the same sequential order `_group_automaton` itself groups
physical indices in), and multi-cell separations propagate the open
right-bond object through plain `AR` transfer tensors
(`idmrg._apply_transfer_from_left`, reused as-is) before a final trace
closure. `Infinite_Many_Body_Chain.vev`/`correlator` dispatch on
`self.gs_method` to call either `idmrg.py`'s or `vumps.py`'s version
directly. `local_excitation_gap` diagonalizes the final 2-site effective
Hamiltonian of the growing algorithm, or for a VUMPS state the same block
between the environments of its mixed gauge (`idmrg_window.local_gap`).
`itensor_version=3` mirrors all of this: both
`gs_method` values support `vev`/`correlator` there
(`Chain::vumps_onsite_expectation`/`vumps_two_point_correlator` and
`Chain::idmrg_onsite_expectation`/`idmrg_two_point_correlator`), and
`local_excitation_gap` at `window=0` maps onto
`Chain::idmrg_local_excitation_gap`. `excitation_energies`/`excitation_gap`
take a VUMPS state only (see
below), since the tangent-space excitation ansatz needs exactly the
mixed-gauge `{AL,AR,C,GL,GR}` `VUMPSResult` carries, which `IDMRGResult`
has no equivalent of. Under `gs_method="idmrg"` they solve an internal copy
of the chain with VUMPS and warn (`Infinite_Many_Body_Chain._with_vumps`).

**The window on a mixed gauge.** `td_dynamical_correlator` runs the
kernels of `idmrg_window.py` on an `IDMRGResult` or on a
`MixedGaugeState`, which has the same attributes: the cell to tile, the
two environments and the automaton. It is built from center tensors
between diagonal bond matrices, so the frozen right block is orthonormal
and the Schmidt matrix of the edge is known. `from_vumps` takes the grouped
state of either backend, for any cell and reach. `from_thermal` takes the
purified state of `itebd.py` at T > 0, whose Hamiltonian is H on the chain
minus its transpose on the copy: the purification is its eigenstate with
eigenvalue zero, so the blocks outside the window are stationary. Only v3
with `gs_method="idmrg"` at T = 0 runs the compiled window. All the routes end
in `idmrg_window.checked_skomega`, which reads the damped signal at the two
edges of the window and at the last distances, and warns when the light cone
leaves them.

**A confirmed, documented convergence-robustness gap, not fully closed.**
Plain single-attempt VUMPS from a random initial tensor was confirmed
directly, during development, to reliably land on self-consistent
(gauge-mismatch-converged) fixed points at an energy *worse* than the
same model's own smaller-`D` result — impossible for the true variational
optimum, so a genuine failure to find it, not merely slow convergence.
`vumps_ground_state` mitigates this with (1) a `D`-ramp (warm-start each
bond dimension from the previous, smaller one's own best solution,
`_grow_initial_state`) plus multiple restarts at every step, and (2) an
explicit variational-principle safety net that spends a bounded extra
attempt budget, warm-started from the same known-good smaller-`D`
solution, whenever a given `D`'s own search still lands worse than that
reference. Both measurably help (eliminating the worst, qualitatively
wrong failures observed with (1) alone, e.g. a `D=4` transverse-field
Ising run landing at a *positive* energy) but do not fully close the gap:
repeated calls on the same simple, gapped model at `D=4` were still
confirmed to occasionally (roughly 1 in 10 calls) land noticeably further
from the exact answer than the typical run. See `pyitensor/vumps.py`'s
own "Convergence robustness" module-docstring section for the full,
numerically-confirmed account, and `docs/guide/infinite-chains.md`'s own iDMRG
section for the user-facing version of this caveat.

**How the `D`-ramp is walked, and where the two VUMPS backends now
diverge in cost.** The ramp visits `1, 2, 4, 8, ..., D` (doubling,
always ending exactly at `D`: `vumps.py`'s `_d_ramp`, mirrored in
`chain_session.h`'s own `d_ramp` vector). It used to step one integer at
a time, which made the *ramp*, not the solve at the target bond
dimension, dominate the whole driver: every step is a full multi-restart
VUMPS solve costing roughly `O(D^3)`, so a unit ramp is `O(D^4)` overall
and needs ~100 complete solves to reach `D=30` where doubling needs 6.
**How each rung of that ramp is warm-started is now a real divergence
between the two VUMPS backends.** `itensor_version=3`'s
`vumps_grow_init` still does what both sides used to: embed the previous
solution in the new tensors' leading block, add noise, re-canonicalize --
which assumes nothing about the size of the jump, but hands VUMPS a set of
*arbitrary* new directions and leaves it to discover by itself which ones
the Hamiltonian actually wants. `itensor_version="python"` instead picks
those directions from the Hamiltonian, by subspace expansion
(`pyitensor/vumps.py`'s `_subspace_expand`, modelled on
ITensorInfiniteMPS.jl's own `subspace_expansion.jl`): with `NL`/`NR`
orthonormal bases of the directions the current `AL`/`AR` isometries do
not reach and `theta = AL.C.AR`, the SVD of `NL^dagger (H2 theta)
NR^dagger` supplies the new tensor columns, and `C` is embedded with zeros
in the new block. Both enlarged tensors stay exactly isometric and the
enlarged state is bit-for-bit the same physical state, so the expansion
cannot move the energy -- the next rung provably starts no worse than
where the previous one finished, which the noise start cannot promise.
`_grow_initial_state` remains on the `"python"` side too, for the two jobs
expansion cannot do: padding a rung whose null space was too small to fill
(only possible when the ramp asks for more than a doubling), and the
variational safety net's extra attempts, which need a *fresh* random
perturbation of the same anchor each time and so cannot use a
deterministic expansion.

Measured at `nrestarts=1` (the setting that isolates the warm start --
under the default restart budget the driver's cost is dominated by the
random attempts, which expansion does not touch), as total outer VUMPS
iterations to walk the whole ramp, noise start -> expansion: the TFIM
rows barely move (72 -> 71 and 246 -> 238 at `g=1.5`, 146 -> 148 and
212 -> 232 at the critical `g=1.0`), and so do most Heisenberg rows --
but the hardest case, the gapless Heisenberg chain at `D=8`, goes 4001 ->
2401 iterations and 29.0s -> 6.2s, and lands 5x closer to the
Bethe-ansatz density *every* run (2.1e-3) where the noise start scattered
between 2.1e-3 and 4.0e-2. That is the shape a better warm start should
have: no help on a problem that was never hard, and the hard one no
longer depending on luck. **This is a divergence in convergence
*behaviour*, not in results**: the two backends still agree on the
converged answer, they just take different numbers of iterations to get
there, so a test comparing energies across backends is unaffected while
one pinning an iteration count is not.

A rung ends before its restarts are used up when two converged attempts
share its lowest energy (`vumps._rung_settled`, `VumpsRung` in C++).
`nrestarts` is the largest number of attempts at the target bond
dimension, and 3 at most run at the smaller ones. One converged attempt
is not enough: the warm start of an easy-axis chain can converge to a
saddle at D=4
(`tests/test_audit_2026_12_23_vumps.py::test_easy_axis_chain_is_not_left_at_a_saddle`).
At D of 1 and 2 a rung takes `max(10,nrestarts)` attempts and does not
end early (`vumps._rung_attempts`, `VumpsRung::nstart`): a random start
falls into a metastable state about half of the time there, and the rungs
above inherit it. It costs 0.3 s per solve on `"python"`.
A smaller rung only gives the start of the next one, so it runs to a
mismatch of 1e-6 and with half the iterations, and there a lower energy
wins over convergence (`_better_attempt`).

**The Lanczos stopping criterion, and why VUMPS could not previously
report convergence at all.** `pyitensor/dmrg.py`'s `_lanczos_ground_state`
stops when the lowest Ritz *value* stops moving, which is right for
finite DMRG (it reports energies) and wrong for VUMPS: for a Hermitian
operator the value error is quadratic in the eigenvector error, so a
value tolerance of 1e-12 leaves the eigenVECTOR accurate only to ~1e-6 --
and VUMPS's own convergence criterion is a norm difference between AC and
C, two independently-solved eigenvectors. The gauge mismatch therefore
floored at ~1e-6 and `tol=1e-10` was unreachable at any number of outer
iterations, while the energy was already correct, which is exactly why no
energy-based test could see it. `_lanczos_ground_state` now takes an
opt-in `residual_tol` selecting the Ritz *residual* criterion
(`beta_{k+1}*|s_k|`, free from the tridiagonal problem), which
`pyitensor/vumps.py` and `pyitensor/vumps_ms.py` pass as `tol/10`; every
other caller, finite DMRG included, is byte-identical to before. A
related second-order problem is fixed alongside it: AC and C are solved
independently, so nothing ties their signs together, and a flipped pair
made the mismatch read ~4 instead of ~1e-6 in 11 of every 100 iterations
-- each new vector is now sign-aligned against the one it was warm-started
from.

Measured through the public driver at `nrestarts=6` (**not** the default,
which is 4 -- in `infinitechain.py`'s `vumps_nrestarts`, in
`pyitensor/vumps.py`'s `vumps_ground_state` and in
`pyitensor/vumps_ms.py`'s `ground_state` alike, and has never been 6;
this sentence used to say "at the default `nrestarts=6`", 2026-09 audit
finding #36), before
-> after, as (wall time, total outer iterations, runs reporting
`converged`): TFIM `g=1.5` `D=4` (2.52s, 2911, 3/3) -> (0.22s, 263, 3/3);
`g=1.5` `D=8` (32.6s, 6450, **0/3**) -> (6.71s, 1152, **3/3**);
critical `g=1.0` `D=4` (5.87s, 7268, **0/3**) -> (0.99s, 690, **3/3**);
`g=1.0` `D=8` (38.4s, 9668, **0/3**) -> (4.64s, 865, **3/3**). Energies
are identical to every printed digit throughout. The gapless Heisenberg
chain is unchanged in iteration count (it cannot converge at these bond
dimensions either way) and within ~10% in wall time, but its `D=8`
accuracy improves from 4.1e-3 to 2.1e-3. The C++ `itensor_version=3` port shared the original
eigenvalue criterion for some time after this, so `Chain::
vumps_ground_state` floored at ~1e-6 and reported `converged=False` at
`D>=8` -- a behavioural divergence between the two VUMPS backends that no
longer exists. `Chain::vx_lanczos_ground_state` now takes the same
`residual_tol` and both C++ VUMPS drivers (grouped and sequential) pass
`tol/10`; every other caller of it is byte-identical. The alignment came
with it as `Chain::vx_align_phase`, which removes the whole phase rather
than only the sign: unlike the pure-Python solver, whose Ritz vectors come
from a real symmetric tridiagonal, the C++ one can also return a vector
from `zheev` on the dense `H_AC`/`H_C` (at or below `vx_dense_eig_max_`),
and that fixes no phase at all. Re-measured through the public driver at
`D=8`, `nrestarts=6`, the same TFIM chain: `converged` in **3/3** runs at
both `g=1.5` and critical `g=1.0`, up from 0/3, with the energy unchanged.
`tests/test_lanczos_residual_criterion.py` now covers both backends.

Since 2026-12-23 `tol/10` holds only close to convergence. Far from it the
local solves and the environments run at 1e-3 of the gauge mismatch of the
iteration before, and at 1e-4 at most (`vumps._InnerTolerance`,
`VumpsInnerTolerance` in C++). A loose iteration closes the environments
with the bond candidates whatever the mismatch is. This only shifts them
by a multiple of the identity, so H_AC and H_C keep their eigenvectors
(`tests/test_audit_2026_12_23_vumps.py::test_loose_environments_differ_by_a_multiple_of_the_identity`).
Only a tight iteration can end the run, because a Lanczos that is already
below a loose tolerance gives back its start vector, and AC and C that did
not move look converged. The environments that are returned are built anew
at the full tolerance. In a cell of several sites the right gauge of site
n is compared with the bond matrix on its left, C[n-1]. The mismatch of v3
took C[n] there before, and a cell of three or more sites never reported
convergence.

What the residual is measured against was settled in the 2026-09-25b
pass. Each ground-state run computes the Hamiltonian's own unit $u$ once,
the largest coefficient over the terms that are not a multiple of the
identity however spelled (`Chain::vx_hamiltonian_unit`,
`pyitensor/vumps.py::_hamiltonian_unit`), and hands it to both local
solves through a `scale` argument of `vx_lanczos_ground_state` and
`_lanczos_ground_state`: the residual test is
$\lVert(H-\lambda)v\rVert\le(\mathtt{tol}/10)\min(u,\max(1,|\lambda|))$ and
the breakdown $\beta\le10^{-12}\min(1,u)$. Every caller that passes no
`scale` is byte-identical. The old reference $\max(1,|\lambda|)$ is kept
wherever it is at most $u$, which covers every ordinary Hamiltonian at
unit scale or above; below it, in small units or next to a large constant,
it floored the gauge mismatch above `tol`, so TFIM at $D=8$ reported
`converged=False` from $s=0.1$ down to $10^{-8}$ and at constant offsets
of $+10$, $+100$ and $-100$ on v3, with $e_0/s$ off in the seventh digit at
$s=10^{-8}$ (2026-09-25b record, finding 24). $u$ alone was tried first
and is too loose above
1: it broke the critical TFIM's `D=8` convergence test above, and the cap
restores that model's old test exactly. `vx_lanczos_lowest` (the
excitation ansatz) reads $\max(\min(1,u),|\lambda|)$ where it read
$\max(1,|\lambda|)$, and the D-ramp's variational safety net compares with
$10^{-6}\min(1,u)$ on all four drivers, both by reading rather than
measured; the Python twin of the former,
`idmrg_excitations._deflated_lanczos_run`, still reads $\max(1,|\lambda|)$.

The same fix closed a second, initially unrelated-looking problem: the
tangent-space excitation ansatz's loss of accuracy when a state is
represented at a larger bond dimension than it needs. That was diagnosed
at the time as pure conditioning ("padding leaves near-null bond
directions and the ansatz's `(1-E)`-type inverses amplify them") and
recorded as such, with a `~1e12` spread across bond dimensions --
excitation error 1.8e-15 at `maxm=1` rising to 3.5e-3 at `maxm=8` on a
field-polarized XX chain whose exact state is `D=1`, and a ~33% flake in
the exact-dispersion tests as a result. The amplification was real, but
what it amplified was the ~1e-6 eigenvector error above. Re-measured with
the residual criterion in place: 8.9e-16, 2.1e-12, 1.4e-13, 2.9e-13,
2.1e-12 at `maxm` = 1, 2, 4, 8, 16 -- no longer monotonic in `maxm`, which
is itself the sign that the dominant error term has changed. The
regression that used to pin the degradation now pins its absence
(`tests/test_infinite_chain.py::
test_redundant_bond_dimension_no_longer_costs_excitation_accuracy`, which
its own predecessor's docstring had asked for should the conditioning ever
be fixed). Projecting the redundant directions out of the excitation
solves remains the principled fix for a genuinely-entangled case, where
the input to that amplification would be a real truncation error rather
than solver noise.

The remaining `O(D^6)` costs inside a single solve have been removed on
the `"python"` side only, and this is a real divergence between the two
ports rather than a difference of style. `pyitensor` computes the
transfer matrix's dominant fixed point with ARPACK on a matvec that
applies each site's own transfer tensor in turn (`idmrg.py`'s
`_dominant_fixed_point`), and solves the two environment systems with
GMRES on the same kind of matvec (`idmrg_excitations.py`'s
`_solve_linear_map`), instead of composing/materializing a
`chi^2 x chi^2` matrix and calling `np.linalg.eig`/`np.linalg.solve` on
it. Since the 2026-09 audit (finding #20) the fixed-point matvec goes one
re-association further: `_dominant_fixed_point` optionally takes
`sites=(ket_arrays, bra_arrays)` — the same transfer chain `Es` encodes,
as the per-position `(chi_l,d,chi_r)` tensors it was built from — and
then contracts `rho` into each site tensor rather than applying each
site's already-materialized `chi^4` transfer tensor. That is
`O(chi^3 d)` per site per Krylov iteration instead of `O(chi^4)` work
and `chi^4` bytes streamed, it is the shape `mpscpp3`'s own
`ic_arnoldi_dominant` already had, and it changes nothing about the
answer. Measured on a random left-canonical `n_uc=2` cell (one BLAS
thread, taskset-pinned), the dominant right fixed point alone: 0.853 s →
0.107 s at `chi=32`, 8.49 s → 0.477 s at `chi=48`, 41.8 s → 1.66 s at
`chi=64` (8.0x/17.8x/25.2x), with `eta` agreeing to 2e-16 and the fixed
point itself to 4e-17. That first pass left `Es` itself built, so it
bought time per iteration and no memory; the transfer chain went lazy in
a second pass on 2026-09-22, as `idmrg.py`'s
`_TransferChain`/`_transfer_chain`, which carry the same chain as the
`(chi_l,d,chi_r)` site tensors it is built from and are accepted by
`_transfer_chain_dim`, `_dominant_fixed_point` and both
`_all_*_fixed_points`, so nothing on that path allocates a `chi^4` array
at all. A lazy chain is deliberately *not* list-like, meaning that a
leftover `Es[p]` or `list(Es)` written against the plain-list API raises
`TypeError` rather than quietly materializing the chain again. What
genuinely needs the composed matrices still gets them, through one
`_compose_chain` helper that walks a lazy chain one position at a time:
the dense eigensolve below `_DENSE_EIG_MAX`, the ARPACK
non-convergence fallback, and `_dominant_eigenvalue_mixed`, which asks
numpy for a whole spectrum and so needs the matrix to exist. Converted
with it: `_CorrelatorEnv`, `_canonicalize_periodic`, `imps_overlap`'s
two self-overlap solves, `idmrg_window`'s own window environment, and
three places in `vumps.py` (`_canonicalize_raw`,
`_transfer_fixed_points` for both the eigensolve and the residual, and
`_to_mixed_gauge`). Left on the rank-4 route deliberately, and each for
its own reason: `idmrg_excitations._mixed_fixed_points`, whose caller
stores `E_RL`/`E_LR` on the `ExcitationEnvironment` for the resolvent
solves anyway, so a matrix-free fixed point there removes no
allocation; `idmrg_excitations`' resolvent tensors; and `_expectation`,
whose raw-`Es` API `tests/test_infinite_chain.py` exercises directly. Since
2026-12-23 the energy sources and the environment solves of `vumps.py` walk
the site tensors too, and a rank-4 tensor is kept only where the solve is
dense anyway (`D*D <= idmrg_excitations._DENSE_SOLVE_MAX`,
`_transfer_action`). v3's grouped VUMPS does the same with
`vms_push_left`/`vms_push_right` above `vms_dense_solve_max_` (D > 16), and
builds the dense matrix there only when BiCGSTAB does not converge
(`tests/test_audit_2026_12_23_infperf.py`). Measured on a 2-site Heisenberg
cell at `maxm=64`, threads pinned and seeded so the growth
trajectory is identical either way: the tracemalloc peak of the first
`vev` went 517.8 MB to 5.8 MB and of the growth loop 519.0 MB to
10.4 MB, peak RSS 810.8 MB to 304.1 MB, and the growth loop 23.92 s to
5.23 s. That last figure is a side effect rather than the point, and it
says where the first pass had not reached: `_canonicalize_periodic`'s
two fixed-point solves passed no `sites=` at all, so they were still on
the rank-4 matvec. `gs_method="vumps"` at `D=16` is a wash rather than a
win, 16.39 s to 16.11 s on a critical Heisenberg cell against a
run-to-run spread on that box several times larger. The two contraction
routes agree to 4.4e-16 on the fixed points and 5.8e-17 on
`vev`/correlator on one converged state, and end to end, seeded, to
5.6e-14 in the worst of four configurations. Both solvers keep the dense route as an exact
fallback below a size
threshold (`_DENSE_EIG_MAX`, `_DENSE_SOLVE_MAX`) and on non-convergence,
so neither is less robust than what it replaced; `tests/
test_infinite_chain.py` pins the thresholds to force each route and
checks they agree. `Chain::vumps_ground_state` uses the dense `zgeev` fixed
point for `D*D` up to `vx_dense_eig_max_` = 64 and a matrix-free restarted
Arnoldi above it.

**VUMPS and the tangent-space excitation ansatz, ported to
`itensor_version=3`.** `mpscpp3/chain_session.h`'s `Chain::
vumps_ground_state`/`Chain::vumps_excitation_energies` are C++ ports of
`pyitensor/vumps.py`'s `vumps_ground_state` and
`pyitensor/idmrg_excitations.py`'s `excitation_energies`, reached the
same way `idmrg_ground_state` already is (`infinitechain.py`'s `gs_energy`
branches on `self.gs_method` for `itensor_version=3` too now, not just
`"python"`; the excitations took the same way until 2026-12-23, see the end
of this paragraph). Architecturally these two new methods are a deliberate
departure from every other `Chain`
method in this file: `idmrg_ground_state` (and everything else in
`chain_session.h`) is built from genuine ITensor `Index`/`ITensor`
tensor-network objects, but `vumps_ground_state`/
`vumps_excitation_energies` instead work entirely with plain dense
row-major `std::vector<Cplx>` arrays, closed over four LAPACK routines
already vendored with ITensor v3's own build (`itensor::zgeev_wrapper`
for the transfer-matrix dominant-fixed-point eigenproblem,
`zheev_wrapper` for the `H_AC`/`H_C` ground-state eigenproblem in place
of pyitensor's own truncated Lanczos, `zgesv_wrapper` for the
regularized `GL`/`GR`/`GBL(k)`/`GBR(k)` environment linear solves, and
`zgesvd_wrapper` for both the `AL`/`AR` orthogonal-Procrustes update and
the null-space isometry `V_L` the excitation ansatz needs) rather than
ITensor's own tensor contraction/decomposition machinery. This is a
deliberate simplification, not a shortcut taken for lack of a better
option: `D` and `d_g` (the grouped supersite's own physical dimension)
are always small in this feature's scope (`n_uc<=2`, reach-1 bonds
only — the *grouped* VUMPS path's scope; `idmrg_ground_state` was never
restricted this way, and the sequential `vms_*` solver now covers
`n_uc>2` and reach>1, see the long-range paragraph below), so exact,
dense-matrix linear algebra is both simpler to get right and
dramatically lower-risk than re-deriving VUMPS's and the excitation
ansatz's own already extremely subtle fixed-point/gauge bookkeeping
(the eight independent investigation passes documented in
`pyitensor/idmrg_excitations.py`'s own "History" section, and the
missing-conjugate sign bug found along the way — see above) a second
time against ITensor v3's stricter `Index`/`IndexSet` API. Concretely,
this means the C++ port is close to a direct, line-for-line translation
of the numpy-array-based Python algorithm (same `(D,d_g,D)`/`(D,D)`
shape conventions, same automaton channel layout) rather than an
independent re-derivation in tensor-network form — the translation risk
this trades away is "did I copy the formula correctly", not "did I
re-derive VUMPS/the excitation ansatz correctly", which is exactly the
risk category the eight-pass investigation showed to be the dangerous
one. One initialization detail is intentionally NOT ported faithfully:
pyitensor's own `_random_initial_state`/`_grow_initial_state` canonicalize
a raw random tensor via `idmrg.py`'s fixed-point-based
`_canonicalize_periodic` (needed there because that function is also
used for genuine bond truncation elsewhere in `idmrg.py`); the C++ port
instead uses plain Gram-Schmidt orthonormalization of a random matrix's
columns (`vx_gram_schmidt_columns`) to build an exactly isometric
starting `AL0`/`AR0` directly — mathematically equally valid for VUMPS
initialization purposes (any exactly isometric starting tensor is a
legitimate starting point; VUMPS's own iteration, not the initialization
method, is what drives the state to a self-consistent, Hamiltonian-
optimal fixed point), and considerably simpler since the C++ port never
needs `_canonicalize_periodic`'s own bond-truncation machinery at all.
The D-ramp, the restarts of `vumps_ground_state` and the safety net that
spends extra attempts to beat the energy of a smaller `D` are ported too.
A caller doing quantitative work at a larger `D` should still call it
several times independently and keep the lowest reported `e0`, the same
discipline pyitensor's own docstring already recommends. Since 2026-12-23
the public
excitation readers of a v3 chain do not call
`Chain::vumps_excitation_energies` or `Chain::vumps_spectral_weights`. They
export the mixed-gauge snapshot of the v3 ground state
(`vumps_get_snapshot`) and run the pyitensor kernels on it
(`idmrg_excitations.environment_from_mixed_gauge`), which hold the two
parity sectors of a fermionic chain. The two C++ functions remain as a
dense reference for chains without fermions.

Validated directly against `itensor_version="python"`'s own VUMPS
(cross-checked, not just internally self-consistent): ground-state
energy density matches to ~1e-10 or tighter at `D=1,2,3` on the
transverse-field Ising model (`n_uc=1`) and the uniform Heisenberg chain
(`n_uc=2`, exercising `vumps_group_automaton`'s two-sublattice grouping
branch); the excitation dispersion matches across a full momentum scan
to the same tolerance on the gapped TFIM case, and to ~1e-4..1e-7 on the
gapless/critical Heisenberg case (attributed to the two backends'
independent, non-convex VUMPS restart searches landing on slightly
different local optima there, not a discrepancy in the ported algorithm
itself — see `tests/test_vumps_v3.py`/`tests/test_vumps_excitations_v3.py`).

**Static correlators, ported to `itensor_version=3` too.**
`Chain::vumps_onsite_expectation`/`Chain::vumps_two_point_correlator` are
the same kind of line-for-line dense-array C++ port as `vumps_ground_state`/
`vumps_excitation_energies` above, this time of `pyitensor/vumps.py`'s own
`onsite_expectation`/`two_point_correlator` (see this section's own earlier
paragraph for that algorithm — `AC`'s exact normalization and `AR`'s exact
right-orthonormality, both direct consequences of the converged mixed
gauge, mean no eigensolve is needed at either the left or the right
closure). `Chain::vumps_embed_group_operator` (a new private helper) is the
C++ analogue of `_embed_group_operator`'s `np.kron`-based embedding, built
from the SAME per-sublattice dense operator matrices `idmrg_op_dense`
already reads off `SiteSet::op()` for `idmrg_ground_state`'s own automaton
construction, combined in the identical sequential (site 0 slowest, site
`n_uc-1` fastest) order `vumps_group_automaton` itself uses for the grouped
physical index — no separate re-derivation of that ordering convention.
`Infinite_Many_Body_Chain.vev`/`correlator` route to it whenever
`itensor_version=3` and `self.gs_method=="vumps"`, calling `gs_energy()`
first (or re-running it, via the same `self._session3_has_vumps`
bookkeeping `excitation_energies` already relies on) if the cached session
does not already hold a converged VUMPS snapshot. Validated directly
against `itensor_version="python"`'s own VUMPS correlators (not just the
same exact-D=1 closed-form cases both backends already had — a
field-polarized product state and a decoupled Heisenberg singlet dimer):
matches to ~1e-14 or tighter across the ground-state energy, `vev`, and a
multi-`r` correlator scan at `D=2,3` on the transverse-field Ising model —
see `tests/test_vumps_correlator_v3.py`.

**A real, previously-undetected bug this same audit found and fixed in
the already-shipped `idmrg_build_row`** (shared by `idmrg_ground_state`
and the new `vumps_ground_state`, since both build their automaton from
it): a site's own onsite/field-operator term was being added onto the
automaton's `F,F` self-loop transition instead of the direct `S,F`
transition — exactly the bug `pyitensor/idmrg.py`'s own
`_build_periodic_mpo` docstring documents finding and fixing on the
Python side (putting it on `F,F` instead of `S,F` either silently drops
every onsite term for a bond-term-free Hamiltonian, since `W` then stays
block-diagonal between `{S}` and `{F,pending...}`, or causes an
exponential-in-macro-iteration blow-up once at least one bond term
activates `F`, since every further-absorbed site re-adds the onsite
content on top of an already-summed total). Never caught by the existing
test suite because no `itensor_version=3` `idmrg_ground_state` test
exercises an onsite/field term (every `tests/test_infinite_chain.py` v3
case is a pure bond-only Heisenberg/XXX-style Hamiltonian) — found while
building this feature's own VUMPS test cases, since a TFIM Hamiltonian
(which has a field term) is the natural first thing to validate a new
VUMPS port against.

The Hamiltonian is built from `SxL[i]`/`SxC[i]`/`SxR[i]`-suffixed
operators (previous/central/next unit cell, `i=0..n_uc-1`) rather than
absolute site indices; `_canonicalize_hamiltonian` validates every term
touches at most two adjacent cells and shifts away the `L` suffix (`L→C`,
`C→R`) before storing, so the stored Hamiltonian is uniformly "intra-cell
`C` terms" + "`C`-to-`R` inter-cell terms", each physical bond attributed
to exactly one cell.

`pyitensor/idmrg.py` implements the actual growing/infinite-size
algorithm (White 1992, with an `n_uc`-site unit cell): `_build_automaton`
builds the periodic per-sublattice MPO tensor directly as a hand-rolled
finite-state automaton (not extracted from a compressed finite reference
system — an earlier design that was tried and abandoned, see the module's
own docstring for the two independent bugs that approach hit), then
`idmrg_ground_state` grows two environments `HL`/`HR` from `HL=HR=None`,
one unit cell at a time, reusing `dmrg.py`'s own `_lanczos_ground_state`
and `kernels.make_matvec` for each micro-step's local 2-site solve (no
separate Lanczos implementation).

Three ingredients beyond the plain growth loop are what make the *state*
usable, not just the energy. All three were missing originally, and the
failure was silent — the energy was correct throughout — so the history is
worth keeping:

- **The wavefunction prediction** (`_wavefunction_prediction`, McCulloch
  2008 and the reference implementation vendored at
  `mpscpp2/ITensor/itensor/mps/idmrg.h`). Each micro-step's Lanczos starts
  from the previous step's converged state translated into the new bond
  bases, `theta = lambda_k . B_k . lambda_{k-1}^{-1} . A_k . lambda_k` —
  `idmrg.h`'s `lastV = PseudoInvert(dag(D))` together with its
  `swapUnitCells`. Substituting the canonical forms collapses it to
  `lambda.Gamma.lambda.Gamma.lambda`, i.e. it is not a heuristic warm start
  but the exact translation of the converged state into the enlarged bases.
  Note the swap (the previous step's right-canonical `V` supplies the new
  *left* physical slot): that is what makes the sublattice labels line up,
  and it only does so for `n_uc<=2`, one more reason `n_uc>=3` is rejected.
- **A gauge-consistent extraction** (`_theta_cell`). The prediction fixes
  the trajectory but not the readout. Chaining one left-canonical factor
  per micro-step, as `U_list` does, still compares bond bases minted by
  *different* micro-steps, so tiling it inserts a spurious unitary at every
  unit-cell boundary. The converged cell is instead taken from a single
  micro-step's own `theta`, whose two outer legs are the same bond by
  construction, then re-gauged (`_canonical_theta_cell`, reusing
  `_canonicalize_periodic`) and normalized to a transfer eigenvalue of
  exactly 1. This is `IDMRGResult.cell_list`, and it is what
  `_correlator_cell` hands to every static observable, `apply_mpo`,
  `imps_overlap` and `imps_sum`. `IDMRGResult.cell_raw` is the same cell
  *before* re-gauging — needed by `pyitensor/idmrg_window.py`, since only
  there are the outer bonds still literally in the `env_HL_ket`/
  `env_HR_ket` bases its environment caps are expressed in. `U_list` is
  retained but is not a valid periodic MPS on its own; nothing should tile
  it.
- **An energy baseline** (`_subtract_energy_baseline`, the equivalent of
  `idmrg.h`'s `HL += -energy*IL`). No separate identity environment has to
  be accumulated for it: the automaton's channel space already carries one,
  since `chans[p]` is `[S, F] + pending` and a growing environment's `S`
  and `F` components *are* its identity and energy accumulations. The whole
  operation is therefore a slice update — `HL[F] -= e*HL[S]` on the left
  and the mirrored `HR[S] -= e*HR[F]` on the right. Without it the
  superblock eigenvalue grew extensively while `_lanczos_ground_state`
  stopped on a *relative* criterion, so the absolute noise in the
  finite-difference density grew linearly with the iteration count:
  measured on a gapped `n_uc=2` chain, `|E| = 603` after 400
  macro-iterations with the density jittering over ~9e-11 long after it had
  physically converged, against a default `etol` of 1e-10. It is now
  `|E| = 3.8` and ~4e-15, so `etol` is meaningful down to machine
  precision. The finite-difference estimator is kept and simply adds the
  shift back, which is exact as long as the shift is constant across the
  two macro-iterations being differenced — hence it is latched once and
  never revised.

Static correlators are reconstructed after convergence from `cell_list`
via the standard infinite-MPS transfer-matrix formalism. `_expectation`
closes the operator string against the transfer operator's own left fixed
point *at the string's own starting cell position* and divides by the same
contraction with the operators dropped, rather than assuming the left fixed
point is the identity. That assumption holds only for exactly
left-canonical tensors; using the cell's position-0 fixed point instead left
`<Sz(0)Sz(0)>` at 0.2499994784 rather than the exactly-0.25 it must be for
spin-1/2.

**How the static correlators got fixed, and how they were diagnosed.**
Before the prediction and the theta-cell extraction above, the reported
*energy* was correct while the extracted *state* was not — a failure mode
worth recognizing, since every energy-based check passes straight through
it. The diagnostic that exposes it is the model-agnostic
`<H_uc>`-equals-`n_uc*density` identity: exact for any translationally
invariant state, and checkable with the module's own correlator machinery
without needing `e0` in closed form.

An intermediate fix threaded each macro-iteration's own local ground vector
back in as the next one's Lanczos warm start, reasoning that a
gapless/SU(2)-symmetric model has a (near-)degenerate local ground manifold
and that a fresh random restart lets Lanczos land on an arbitrary member of
it each time. That story is real, but it was not the cause: the same
failure persisted at 4.5e-2 on a *gapped, non-degenerate* TFIM whose energy
was exact to 1e-12, where there is no degenerate manifold to wander in. The
raw flat vector being reused carried no basis information, so it could not
reconcile two macro-iterations' bond bases — which is what actually
corrupted `U_list`. The prediction subsumes the continuity argument and is
additionally a genuine basis change; the extraction fixes the readout.

Measured across gapped TFIM and the exactly solvable XX chain, with the
energy correct to ~1e-14 throughout: `<H_uc> - n_uc*e0` went from missing by
up to 1.2e-1 to 1e-15..1e-9. On the XX chain at `n_uc=1`, `<Sz(0)Sz(1)>`
went from +0.028 against an exact -0.101 — the wrong *sign* — to
reproducing it within the bond dimension's own truncation error, and `<Sz>`
from -0.13 to 1e-13 against an exact 0. The error was also not monotone in
`maxm`/`maxiter` beforehand (4.3e-5 at `maxiter=60` versus 1.2e-1 at 240),
the signature of an unfixed gauge rather than an unconverged one.
`IDMRGResult.state_overlap` — now the overlap between the solve's result
and the prediction it started from, i.e. the direct analogue of `idmrg.h`'s
own "Overlap of initial and final psi" — reaches 1-1e-13 instead of
plateauing around 0.5-0.65.

**Currently limited to `n_uc<=2`** (enforced at `Infinite_Many_Body_Chain`
construction) — the micro-step loop's sublattice pairing
(`p_L=mstep`, `p_R=n_uc-1-mstep`) only produces two genuinely *adjacent*
active sites for `n_uc` in `{1, 2}`; for `n_uc>=3` an intermediate
micro-step's two active sites are several real, not-yet-inserted sites
apart, and `_build_automaton`'s own per-sublattice pending-channel
content differs between them (not just its count), so there is no way to
even wire them together correctly without a genuine redesign of the
growth scheme — flagged as a known follow-up rather than attempted.

**A confirmed, fixed bug worth knowing about if this module is touched
again**: `idmrg_ground_state` re-mints a fresh mpo-axis Index for `HL`'s
and `HR`'s own environment tensor at the end of *every* micro-step,
rather than reusing whatever Index `_build_automaton` happened to label
that channel space with. This is required because `_build_automaton`'s
`boundary_idx` pool has only `n_uc` distinct Index objects total, reused
verbatim every time a given sublattice position comes up again (every
macro-iteration past the first) — left un-broken, `HL`'s and `HR`'s own
mpo axes can end up being the *same* Index object (guaranteed for
`n_uc=1`, where a single sublattice's left and right automaton legs are
literally identical), corrupting the effective Hamiltonian from the
second macro-iteration onward once both environments are non-trivial and
used together in the same local 2-site solve. Confirmed directly by
extracting the dense effective Hamiltonian at macro-iteration 2 of a
uniform `n_uc=1` Heisenberg chain and finding its full eigenvalue
spectrum did not match exact 6-site ED at all, while macro-iteration 1's
spectrum matched to machine precision — the same self-referencing-Index
hazard already seen once in this module (`_project_channel`'s own
docstring), here manifesting across the growth loop's iterations rather
than within a single tensor. `idmrg.py`'s module docstring and the inline
comments in `idmrg_ground_state`/`_relabel_pos` have the full derivation.

A related symptom, now gone: `U_list[0]`'s own left bond and
`U_list[n_uc-1]`'s own right bond are, in a truly periodic MPS, the *same*
wraparound bond, but each was independently truncated by its own
micro-step's SVD, so nothing guaranteed they even came out the same
*dimension*. `_dominant_right_fixed_point` raises a clear `RuntimeError`
rather than a cryptic `reshape` crash when that happens, and its comment
once described the case as intermittent — measured, it fired in 10 of 20
`(n_uc, maxm, maxiter)` combinations on a *gapped* model, i.e. it was the
common case, and it is the same root cause surfacing as a hard failure
instead of a wrong number. Since the static path tiles `cell_list`, whose
two ends are one bond by construction, none of those 20 raise any more. The
check is kept as defense in depth for anything that still hands
`_transfer_matrices` a raw `U_list`.

**Applying an MPO to the converged iMPS**: `idmrg.py` also implements
`apply_mpo(result, W_bulk, cutoff, maxdim)` — the infinite-chain analogue
of `mpsalgebra.applyMPO`, and the primitive a future iTEBD-style
real/imaginary-time evolution feature would build on. `grow_by_mpo`
Kronecker-merges `W_bulk`'s own per-site bonds with the converged cell's (mirroring
`mpsalgebra._apply_chain`'s per-site body, generalized to a periodic
index range including the wraparound cut), giving raw, non-canonical
tensors at bond dimension `chi_A*chi_W`; `_canonicalize_periodic` then
re-canonicalizes/truncates them back down via the standard two-sided
fixed-point infinite-MPS procedure (Orús & Vidal, PRB 78, 155117 (2008)):
factor the dominant left/right transfer-matrix fixed points at every cut
into square-root factors `X_p`/`Y_p` (`_psd_sqrt_factor`), SVD
`M_p=X_p@Y_p` and truncate (reusing `svd.py`'s own `_truncate`), then
build an *asymmetric* gauge (`G_left[p]=U_p^H X_p`, no `S` factor at all;
`G_right[p]=Y_p V_p^H S_p^{-1}`, the *full* inverse) — asymmetric, rather
than a textbook symmetric `S^{-1/2}` split on both sides, specifically so
the result comes out plain left-canonical (matching `IDMRGResult.cell_list`'s
own convention) with no separate bond-weight layer to thread through,
confirmed numerically before committing to the formula (a first,
symmetric-split derivation looked plausible by analogy to Vidal's
canonical form but reproduced Identity only to ~1, not a small residual).
`_all_left_fixed_points` (the new, symmetric counterpart to the existing
`_all_right_fixed_points`) needed one more fix beyond the obvious
transpose-the-eigenproblem mirroring: its own per-cut renormalization
(needed to avoid blow-up across repeated propagation, exactly like the
existing right-fixed-point code) discards the *relative* scale between
different cuts that `_canonicalize_periodic`'s left-gauge construction
turns out to depend on (unlike the right-gauge one, which is provably
scale-invariant) — tracked via an explicit accumulated-scale return value
and undone before use. A second, independent bug (an index-order/
transpose mismatch between `_apply_transfer_from_left`'s own (ket,bra)
convention and the (bra,ket) convention the isometry derivation needs)
was only found by deriving the exact identity the gauge must satisfy by
hand and checking it numerically term-by-term — a genuine case where
tests alone (which caught that *something* was wrong, via a hand-crafted
internal left-canonicality check) weren't enough to *localize* the bug,
only real algebra was. **Scope restriction**: `W_bulk` must be a
*bounded* (non-extensive) periodic operator — the Hamiltonian's own
`_build_periodic_mpo`-built automaton is deliberately the *other* kind
(an unconditional accumulator self-loop that needs a genuine chain
boundary to mean "sum", not "product") and is not a valid `apply_mpo`
input; see `idmrg.py`'s own "Applying a (bounded) MPO to the converged
iMPS" section docstring for the specific failure mode this would hit.

**Overlap between two converged iMPS**: `idmrg.py` also implements
`imps_overlap(result_a, result_b, normalize=True)` — the thermodynamic-
limit analogue of a finite MPS inner product. Since a literal
`<phi|psi>` over an infinite chain scales as `eta**N` over `N` unit
cells (not a finite number unless `|eta|==1` exactly), the default
return value is instead the *per-site fidelity*
`eta_ab/sqrt(eta_aa*eta_bb)`, where `eta_ab` is the dominant eigenvalue
of the *mixed* transfer matrix built from the two states' own tensors
(`_transfer_matrices` generalized with a new optional `bra_list`
parameter, defaulting to the self-overlap case every existing caller
still uses) and `eta_aa`/`eta_bb` are each state's own self-overlap
(via the existing `_dominant_right_fixed_point`, reused verbatim — valid
since a self-overlap transfer tensor is always square). The mixed case
needed a dedicated eigen-solve, `_dominant_eigenvalue_mixed`, rather
than reusing `_dominant_right_fixed_point` directly: two independently
converged/truncated iMPS need not share a bond dimension, so the
composed mixed transfer tensor is `(chi_a,chi_b,chi_a,chi_b)`, square
only in the `chi_a==chi_b` self-overlap special case
`_dominant_right_fixed_point` itself assumes.

**A second, real bug found while implementing `imps_overlap`** (needed a
Hamiltonian with an onsite/field term to exercise a meaningfully
non-trivial "orthogonal states" test case, which surfaced two bugs in
`_build_periodic_mpo`'s onsite-term handling, both pre-dating and
unrelated to `imps_overlap` itself): `_onsite_matrix`'s own unpacking
loop expected 3-tuples (`rel_site, coef, mat`) but `_build_periodic_mpo`
had already consumed `rel_site` as its `onsite_by_p` dict key, storing
only `(coef, mat)` pairs — a `ValueError: not enough values to unpack`
for *any* Hamiltonian with an onsite term (dead code before this, since
every existing test used bond-only Hamiltonians). Fixing just that
crash would have been unsafe: the underlying automaton wiring was also
wrong. Onsite content was added on the accumulator's own `F,F`
self-loop (`Id + onsite_mat`) rather than a direct `S,F` transition — no
existing branch ever populates `S,F` at all, so (1) for a bond-less
Hamiltonian, `W` stays block-diagonal between `{S}` and `{F,...}`
forever, and the boundary-extracted `<S|W^N|F>` (exactly what
`_project_channel`'s boundary tensors compute) is identically 0 for
every `N` — confirmed directly: a pure-field `n_uc=1` chain converged to
energy density 0 and `<Sz>~0` regardless of field strength, instead of
the exact, closed-form `-|B|/2`/`sign(B)*0.5`; and (2) once a bond term
*did* activate `F`, every further site absorbed while `F` was already
hot re-added the onsite content on top of an already-summed running
total (an exponential, multiplicative blow-up, not the intended linear
sum) — confirmed directly: energy density reached `-1e23` by `B=0.3` and
`-1e69` by `B=1.0` on an otherwise-normal dimerized `n_uc=2` chain, with
`.converged` staying `False` throughout instead of a modest,
field-dependent shift. The fix moves the onsite content onto the direct
`S,F` transition (leaving `F,F` as plain `Id`) — the standard textbook
automaton-MPO construction for summing an onsite term into a running
total (the same upper-triangular-in-channel-index structure any
finite-range Hamiltonian MPO derivation uses), verified both by a
by-hand matrix-product induction argument and numerically (the same
field tests above now reproduce the exact closed-form field-only result
and a finite, converging energy density with a bond term present).

**The public call, `Infinite_Many_Body_Chain.apply_operator(op)`**, runs
on `pyitensor.idmrg.apply_mpo`, `pyitensor.vumps.apply_mpo` and
`Chain::vumps_apply_mpo`, for grouped cells only (`n_uc<=2` with
nearest-cell couplings). `op` is an operator on the central cell, built
from `ic.SxC`, `ic.SzC[0]*ic.SzC[1]` and so on, and it is applied in
every cell at once. It must stay inside the cell: a factor on another
cell (`SxR`, `SxL`) raises `ValueError`, since the operator is repeated
cell by cell. The returned chain holds the state normalized, and its
`eta` is <psi|W^dag W|psi>/<psi|psi> per unit cell, the factor by which
the operator changed the squared norm. A VUMPS state is first cut to the
bond directions that carry weight (`vumps.resolved_state`), on both
backends, for `apply_operator`, `overlap` and `summps`; the stored state
keeps them. The grouped VUMPS tensor is one unit cell, so its transfer
eigenvalue is already the norm per cell, and only the iDMRG cell takes the
power `n_uc/n_cell` (`_cell_norm`). A gate that entangles
neighbouring sites grows the bond dimension. Truncating it back to
`maxdim` (default `ic.maxm`) raises `RuntimeError` when it discards more
than about 1e-4 of the weight, so pass a `maxdim` larger than `ic.maxm`.
The gauge fixing behind this holds only for a state solved at a modest
`maxm`: on a free-fermion cell `maxm=4` worked and 8 did not (a
measurement of the old user guide; the docstring says that the isometry
check can fail at every `maxdim` from `maxm=8` on). So apply such a
gate to a small state. Backends: `"python"` under both `gs_method`
values, `julia_live`, and v3 under `gs_method="vumps"`; v3 with `"idmrg"`
raises `NotImplementedError`.

**Direct sum of two converged iMPS**: `idmrg.py` also implements
`imps_sum(result_a, result_b, cutoff, maxdim)` — the periodic-chain
analogue of `mpsalgebra.sum`. `_periodic_direct_sum` block-diagonally
concatenates `result_a`'s and `result_b`'s own bond spaces at *every*
unit-cell cut, including the wraparound (unlike `mpsalgebra.sum`'s finite
chain, which has two dimension-1 boundaries to instead concatenate along
— a periodic chain has no such boundary, so the sum is block-diagonal
everywhere); the raw result is then re-canonicalized/truncated by reusing
`apply_mpo`'s own `_canonicalize_periodic` verbatim, no new gauge-fixing
algorithm needed.

**A real, load-bearing correctness issue found and fixed while
implementing this** (not merely a theoretical concern — reproduced
directly before the fix): `_canonicalize_periodic`'s two-sided fixed-point
procedure assumes the combined transfer matrix has a *unique* dominant
eigenvalue, picked via `np.argmax(np.abs(w))` in
`_dominant_right_fixed_point`. Every `IDMRGResult` is individually
normalized to self-overlap eigenvalue `eta=1` exactly (left-canonical SVD
construction), so summing two *different*, ordinarily-converged
`IDMRGResult`s — the natural use case — produces a combined transfer
matrix with an *exactly degenerate* leading eigenvalue (two blocks, each
eigenvalue 1). Before a guard was added, `np.argmax` silently picked
*one* of the two tied eigenvectors (confirmed directly: summing two
independently-converged, oppositely Sz-polarized `n_uc=1` product states
reliably collapsed to just one branch, with *which* branch survived
sensitive to floating-point tie-breaking noise inside `np.linalg.eig` —
not even reproducible run to run), silently discarding the other branch
entirely while still returning a plausible-looking, correctly-normalized
`PeriodicMPS`. This is the classic "looks right, isn't" failure mode this
codebase's own testing culture exists to catch. The fix: a shared helper,
`_check_dominant_eigenvalue_nondegenerate`, checks the top two eigenvalue
magnitudes of the composed transfer matrix and raises `RuntimeError` when
their ratio exceeds `1 - 1e-9`. This threshold is set far tighter than
the loosest value that would have passed every legitimate case tried —
the genuine tie this check exists to catch lands at a `~1e-15` relative
gap (exact to machine precision), so `1e-9` still rejects it with 6
orders of magnitude to spare, while leaving a wide safety margin below:
a gapped dimerized `n_uc=2` chain's top two magnitudes were `(1.0,
0.093)`; a gapless/critical uniform `n_uc=1` chain showed a clear
maxm-dependent narrowing (top-two gap `0.376` at `maxm=40`, `0.116` at
`maxm=60`, `0.160` at `maxm=80` — not perfectly monotonic, since `n_uc=1`
has its own known convergence limitation, see above, but never close to
tight) — a threshold merely "loose enough for today's test suite" would
risk a *future* false positive on an ordinary, non-degenerate correlator
call at a larger `maxm` a user might reasonably pick for better accuracy
near criticality, so `1e-9` was chosen deliberately over a looser value
like the originally-tried `1e-6`. Physically, the tied case is a "cat
state" superposition of two macroscopically distinct branches;
representing it as a single injective/canonical periodic MPS is out of
scope for this module's existing (single-fixed-point) correlator
machinery — `imps_sum` therefore raises clearly there rather than
silently returning one arbitrary branch, mirroring `apply_mpo`'s own
"bounded operators only" scope restriction in spirit. The shared helper
is used by `_dominant_right_fixed_point`, `_dominant_left_fixed_point`,
and `_dominant_eigenvalue_mixed` (the mixed-transfer-matrix eigenvalue
`imps_overlap`'s own cross term uses) alike — all three previously used
an unguarded `np.argmax`, the identical latent bug, just not yet exercised
by an existing caller for the left/mixed cases — so this same guard now
protects `onsite_expectation`/`two_point_correlator`/`imps_overlap` for
free too; confirmed not to trip on any pre-existing test or on
`imps_overlap`'s own realistic (orthogonal and gauge-comparison) cases
(all previously-passing `tests/test_infinite_chain.py` cases still pass).

**Correction: that "wide safety margin" did not hold, and the guard was
rejecting physics.** The margin argument above was measured on Heisenberg
chains, where the top-two magnitude gap stayed at `0.376`/`0.116`/`0.160`.
It does not generalize. A *half-filled free-fermion* chain is critical with
`2k_F = pi`, so its transfer matrix carries a peripheral eigenvalue at
phase `pi` whose magnitude approaches the leading one as the correlation
length diverges. Measured on exactly that model at `D=16` (the `n_uc=1`
fermionic case in `tests/test_infinite_chain.py`), *every* observed firing
had the identical signature

```
|lambda| = (1.0, 0.999999999)      arg = (0, +-pi)
```

— a `1e-9` gap, i.e. sitting precisely on the threshold this section
argued was 6 orders of magnitude clear of any legitimate case. The cost was
not subtle: **~42% of all individual VUMPS attempts and ~16% of whole
ground-state solves** on that model died here, surfacing as an
intermittent `RuntimeError: vumps_ground_state: every attempt at D=16
failed (degenerate transfer-matrix spectrum)`. The test had already been
given `vumps_nrestarts = 10` to paper over it.

The error was conceptual rather than a bad constant. `+rho` and `-rho` are
**distinct eigenvalues with distinct eigenvectors** — nothing is
ill-defined about them. A transfer matrix's peripheral spectrum is
`rho * exp(2 pi i k / p)` for a period-`p` state, and only the `k=0`
member carries the positive(-semidefinite) eigenvector that is the density
matrix every caller wants. So a magnitude tie there is *well-posed and
must be resolved*, not rejected; only a repeated **eigenvalue** (the cat
state, where both copies sit at `+1`) is genuinely ambiguous. Worse, since
`np.argsort` orders magnitude-tied entries arbitrarily, the old code could
also have returned the `-rho` eigenvector as a "density matrix" — not
positive, and with a trace near zero that callers divide by.

`_check_dominant_eigenvalue_nondegenerate` therefore now takes a `perron`
flag selecting between two genuinely different questions:

- `perron=True` (`_dominant_fixed_point`): degenerate means the top two
  entries are close **as complex numbers**, and magnitude ties within
  `_PERRON_TIE_RTOL` (`1e-6`, deliberately wider than `_DEGENERACY_RTOL`
  so the selection is not decided by rounding at the observed `1e-9`) are
  broken toward the largest real part — the Perron root.
- `perron=False` (`_dominant_eigenvalue_mixed`): unchanged magnitude test.
  `imps_overlap` extracts a per-unit-cell factor `|eta|^N`, which
  oscillates rather than converging when two eigenvalues share a
  magnitude, so there a magnitude tie really is ambiguous.

The cat-state case the guard exists for is unaffected
(`tests/test_infinite_chain_tools.py::test_summps_norm_mismatch_keeps_larger_branch` still passes unchanged), and
`tests/test_transfer_degeneracy_guard.py` now pins both halves directly:
period-2 and period-3 peripheral spectra accepted with the Perron root
selected, genuine repeated eigenvalues still rejected, the mixed caller
still rejecting magnitude ties, and the returned fixed point verified
positive semidefinite.

**The same bug existed in `mpscpp3`, where it was worse.** `chain_session.h`
carried the identical magnitude-only test at three sites (`vx_dominant_eig`,
`ic_dominant_fixed_point`, `vms_environments`). There it did not merely
flake: the grouped (`n_uc<=2`) v3 VUMPS path could not complete a `D=8`
Heisenberg ground state at all, failing with *"every attempt at D=4 failed
(degenerate transfer-matrix spectrum)"*, and `n_uc=1` failed at every bond
dimension tried. All three now share `vx_perron_reorder` /
`vx_check_perron_nondegenerate`, the C++ counterparts of the Python fix.

One extra step is needed in the matrix-free path that the dense one does not
require. `ic_arnoldi_dominant` reconstructs and returns exactly ONE
eigenvector, so a caller handed the magnitude-dominant Ritz pair cannot
recover the Perron one if `-rho` edges ahead — the selection has to happen
inside. Selecting on the Ritz *eigenvalue* alone is also not enough, because
Ritz values are Krylov approximations and which of a `+rho`/`-rho` pair comes
out larger in magnitude is partly numerical accident: measured on a critical
chain at `D=16`, it returned the `-rho` branch and the caller then died on
*"dominant left fixed point has ~zero trace"*. So the peripheral candidates
are separated by the property the caller actually needs — a period-2 state's
`-rho` eigenvector carries opposite signs on the two sublattices and its
trace cancels to ~0, while the Perron one is positive with an O(1) trace, and
every caller of this function divides by that trace. `ic_arnoldi_tie_rtol_`
(`1e-3`) is correspondingly much looser than `_PERRON_TIE_RTOL`, since it is
applied to approximate Ritz magnitudes rather than exact eigenvalues.

That intermediate state — Perron reorder in place but selection still driven
by the eigenvalue — was caught by `test_idmrg_correlator_v3.py`'s
`test_local_gap_survives_a_positive_stored_superblock_energy`, which flipped
the sign of its starved run's stored superblock energy. The test was right;
it went green again once the selection used the trace.

**Performance, which is what the guard fix unblocked.** With the path usable
again, the grouped `n_uc<=2` route was still far slower than the pure-Python
one it ports, for the reason the multi-site (`vms_*`) path had already fixed:
a dense `zgeev` on the whole `(D^2,D^2)` transfer matrix (O(D^6), run twice
per iteration, once per side), and a `vx_build_linear_map` + dense LU in
`vx_regularized_solve` — that helper applies the action `D^2` times purely to
MATERIALIZE a matrix which then gets another O(D^6) factorization. Both now
have matrix-free branches above their thresholds (`vx_dominant_pair` using
the same `ic_arnoldi_dominant`, and `vx_bicgstab` respectively), reusing the
multi-site path's own helpers rather than adding second implementations, and
both keep the dense route below threshold so the small cases every v3 VUMPS
test was validated against stay on the path they were validated on.

Measured on a uniform Heisenberg chain, `nrestarts=2`, against the
pure-Python backend as reference:

| case | pyitensor | v3 before | v3 after |
|---|---|---|---|
| `n_uc=1`, D=8/16/24 | 6.8 / 36.2 / 171.5 s | *failed at every D* | 3.3 / 16.5 / 83.2 s |
| `n_uc=2`, D=8 | 5.3 s | 4.3 s | 4.0 s (dense, unchanged) |
| `n_uc=2`, D=16 | 22.9 s | 133.7 s | 29.3 s |
| `n_uc=2`, D=24 | 116.8 s | 1483.4 s | 45.8 s |

i.e. `n_uc=2` at D=24 went from 12.3x SLOWER than pure Python to faster than
it, and the `n_uc=1` path from unusable to working, with `e0` agreeing with
pyitensor to all printed digits at D=24 (-0.443136013 on both). Note the
pure-Python column is itself noisy run to run (random restarts), so treat the
ratios as order-of-magnitude.

**Direct sum of two converged VUMPS iMPS (`pyitensor/vumps.py`'s
`imps_sum`)**: the VUMPS-mixed-gauge port of `idmrg.py`'s own `imps_sum`
above, following the same literature check this project's own standing
practice requires before new physics work (arXiv:1810.07006, "Tangent-space
methods for uniform matrix product states", Sec. 2.1's Eq.(9)-(17)
"Algorithm for finding canonical forms", plus its own remark that
non-injective/"cat state" MPS tensors — exactly what a degenerate dominant
transfer-matrix eigenvalue signals, per that section's own footnote 4 —
appear with "measure zero" and are excluded throughout that reference too,
independently confirming the same scope limit `idmrg.imps_sum` already
documents). Since VUMPS already works at a single grouped-supersite level
(`n_uc` sites folded into one `d_g`-dimensional site via
`_group_automaton`), there is only ever one cut to sum across — no
per-sublattice list construction like `idmrg._periodic_direct_sum` is
needed, just a single block-diagonal `(D_a+D_b, d_g, D_a+D_b)` tensor built
from `result_a.AL`/`result_b.AL` directly. Both are already individually
left-canonical (isometric) by construction of any converged `VUMPSResult`,
so this raw direct sum is *already* exactly left-canonical too — a
block-diagonal direct sum of two isometries is itself an isometry
(confirmed algebraically: `sum_p AL_sum_p^dagger AL_sum_p =
block_diag(sum_p AL_a_p^dagger AL_a_p, sum_p AL_b_p^dagger AL_b_p) =
block_diag(I,I) = I`). `idmrg._canonicalize_periodic` is still reused on
this raw tensor (as a trivial `n_uc=1` "periodic chain") rather than
skipped, for two reasons: it applies the caller's requested
`(cutoff, maxdim)` truncation via a genuine two-sided fixed-point SVD (not
a naive per-block truncation), and — crucially — it is where the exact
same `idmrg._dominant_right_fixed_point` degeneracy check `idmrg.imps_sum`
relies on fires automatically for the "two ordinary/tied-eta branches"
case, with no new degeneracy-detection code needed. A new helper,
`_complete_mixed_gauge`, then completes the resulting truncated
left-canonical `AL` to the full mixed gauge `{AL,AR,C,AC}`: factor `AL`'s
own dominant right transfer-matrix fixed point `r = C C^dagger` (Hermitian
PSD square root via `eigh`, mirroring `idmrg._psd_sqrt_factor`'s own
Hermitizing-before-square-root reasoning), then `AR := C^-1 AL C` and
`AC := AL C` (`== C @ AR` as an exact algebraic identity, not merely
approximate, since `AR` is defined in terms of `C` in the first place).
This is deliberately *not* a further VUMPS energy-minimization step
(`imps_sum`'s output is generally not an eigenstate of anything) — purely
gauge bookkeeping, unlike `_random_initial_state`'s own two-direction
canonicalization trick (which leaves `C` at the identity, relying on a
follow-up VUMPS iteration to fix it up; `imps_sum` has no such follow-up,
so `C` is solved for properly here instead). The result is a new
lightweight `UniformMPS` class (mirrors `idmrg.PeriodicMPS`'s relationship
to `IDMRGResult`), accepted directly by `onsite_expectation`/
`two_point_correlator` with no changes to either (both only ever read
`.sites_uc`/`.n_uc`/`.AC`/`.AR`). Verified end-to-end against the
untouched dominant branch's own `onsite_expectation`/`two_point_correlator`
at genuinely entangled `D=2,3` (TFIM, gapped) to ~1e-6, not just the
trivial `D=1` scalar case — see `tests/test_infinite_chain_tools.py` and
`examples/idmrg/vumps_imps_sum/main.py`.

**Applying an MPO to a converged VUMPS iMPS (`pyitensor/vumps.py`'s
`apply_mpo`)**: the VUMPS-mixed-gauge port of `idmrg.py`'s own `apply_mpo`
above, reusing that function's construction and literature reference
(Orus & Vidal, PRB 78, 155117 (2008)) unmodified rather than re-deriving
it — no new physics beyond what `idmrg.apply_mpo` and `vumps.imps_sum`
(immediately above) already establish independently. `W_bulk` takes
*exactly* `idmrg.apply_mpo`'s own convention (a list of `n_uc` rank-4
`(Left, in, out, Right)` ITensors, one per unit-cell sublattice site), so
the identical `W_bulk` list can be fed to either function — reused
directly in `tests/test_vumps_apply_mpo.py`/
`examples/idmrg/vumps_apply_mpo/main.py` to cross-check both backends'
results against each other on the same operator at the exact `D=1`
field-polarized point. `W_bulk` is first grouped into a single
`Dw x Dw x d_g x d_g` grouped-supersite MPO tensor via `_group_automaton`
(the same routine `vumps_ground_state` already uses to group the
Hamiltonian automaton — grouping site-local MPO tensors into one is a
purely structural contraction, independent of whether the result feeds a
Hamiltonian or an arbitrary bounded operator), then `idmrg.grow_by_mpo`
grows `AL` by it on the trivial `n_uc=1` "periodic chain" VUMPS already
works at (the same reduction `imps_sum` uses for its own
`idmrg._canonicalize_periodic` call), which re-canonicalizes/truncates the
grown tensor exactly as `apply_mpo`/`imps_sum` already do. The resulting
truncated left-canonical tensor is completed to the full mixed gauge via
`_complete_mixed_gauge` — the identical bookkeeping step `imps_sum`'s own
construction needs, for the identical reason: neither operation is itself
a VUMPS ground-state solve, so there is no outer iteration left to fix up
an inconsistent gauge the way `vumps_ground_state`'s own iteration does.
Returns a `UniformMPS`, same as `imps_sum`. Scope restriction is identical
to `idmrg.apply_mpo`'s own (bounded/periodic operators only, the
Hamiltonian's own unbounded automaton is out of scope) — see that
function's own docstring. Verified against exact `D=1` closed-form cases,
a genuinely entangled `D=2,3` TFIM ground state (a unitary single-site
flip must preserve `eta`, flip `<Sz>`, and leave `<Sz(0)Sz(r)>` unchanged),
and a genuinely bond-growing `chi_W>1` two-site gate tiled once per an
`n_uc=2` unit cell — see `tests/test_vumps_apply_mpo.py` and
`examples/idmrg/vumps_apply_mpo/main.py`.

**Excited states: the tangent-space/quasiparticle excitation ansatz
(`pyitensor/idmrg_excitations.py`)**: an infinite chain's excitations
form a momentum-resolved band `E(k)`, not a single discrete state a
finite chain has, so `Infinite_Many_Body_Chain.excitation_energies
(k, n=1)`/`excitation_gap(ks=None)` implement the standard single-mode/
quasiparticle ansatz (Haegeman et al.), built on top of a **VUMPS**
ground state's own mixed-gauge `{AL, AR, C, GL, GR}` (under
`gs_method="idmrg"` an internal copy is solved by VUMPS, see above): a tangent-space vector
`|Phi_k(X)> = sum_n e^{ikn} |...A_L A_L B_n(X) A_R A_R...>` with one
excitation tensor `B(X)` inserted at every unit-cell position, weighted
by momentum `k`. Multi-site unit cells are handled entirely inside
`vumps.py` (which groups the `n_uc` sites into one effective supersite
before ever building `AL`/`AR`/`C`), so this module only ever sees an
already-grouped, single-supersite `VUMPSResult`; a bond term
may have any finite reach, and a coupling past the next supersite passes
through several pending channels (`idmrg_excitations._pending_links`).
This mirrors MPSKit.jl's own architecture (`QuasiparticleAnsatz`,
`src/algorithms/excitation/quasiparticleexcitation.jl` /
`src/environments/qp_envs.jl`), not just its published equations: a
null-space gauge-fixing tensor `V_L` (`B(X) = reshape(V_L @ X)`,
`V_L^dagger @ AL = 0`); the ordinary, momentum-independent
channel-resolved background environments `GL_full`/`GR_full` (built from
VUMPS's own `GL`/`GR` plus the one-more-site bond content
`vumps._precompute_bond_environments` already computes); the
momentum-dependent, channel-resolved `GBL(k)`/`GBR(k)` ("the excitation
has already happened somewhere to the left/right", MPSKit's own
`lBs`/`rBs`) — each solved as a single self-consistent linear fixed-point
system per momentum (`_build_GBL`/`_build_GBR`), rather than a
hand-summed geometric series; and a 3-term `H_eff(k)` (`_h_eff_action`)
built by reusing one generic contraction helper
(`_full_channel_contraction`) with three different environment triples.
No metric reduction is needed for the resulting eigenproblem (unlike an
earlier, uniform-gauge version of this module, see below) — the
mixed-gauge tangent-space norm is already the trivial Euclidean one.

**How that eigenproblem is actually solved.** `H_eff(k)` has dimension
`dim = D*D*(d_g-1)`, and `excitation_energies` picks between two solvers
by size (`_DENSE_EIG_MAX`): assemble the matrix from stacks of basis
vectors (`_h_eff_action_many`) and call `eigh` (`_lowest_dense`), or run
Lanczos directly on
`_h_eff_action` (`_lowest_iterative`, `scipy.sparse.linalg.eigsh` over a
`LinearOperator`). The dense route costs `dim` applications of
`_h_eff_action`; the iterative one costs a few hundred regardless of
`dim` (measured: ~155-225 per momentum for `n=2` on a D=12 chain, not the
"few tens" a first estimate suggests -- which is why the threshold is where
it is rather than at 0).
Three things keep the dense route load-bearing rather than vestigial:
`dim` can legitimately be `1` (a `D=1` spin-1/2 chain), where ARPACK
cannot be used at all since it needs `nev < dim`; it is genuinely faster
below the threshold; and it is what the iterative route falls back to when
its eigenpairs fail a residual check, the same "never less robust than the
path it replaces" contract `_solve_linear_map` already has. The iterative
route uses a fixed, deterministic start vector rather than ARPACK's random
default, so a near-degenerate or gapless dispersion does not come out
differently run to run.

**Fermionic chains.** An excitation that changes the fermion parity carries
the parity P of every cell to its left. So the ansatz has a second tangent
space, the string space, with P.AL in place of AL to the left of B. Without
it the levels of odd parity were wrong on both backends: with an odd number
of fermions per cell the band came out at k+pi (0.7 in place of 1.3 on an
SSH chain), and the gap of a topological Kitaev chain was the pair gap (4
in place of 2). When P.AL is a gauge transform of AL
($P\!\cdot\!A_{L,s}=\eta\,u\,A_{L,s}\,u$) the ground state has a parity.
The even vectors of the plain space and the odd vectors of the string space
are then the excitations, and each sector is solved in the coordinates of
its parity. When the mixed transfer of AL against P.AL is below 1 in
modulus, as in the topological phase of a Kitaev chain, P.AL is another
ground state. Both spaces are then kept in full, and a quasiparticle is a
domain wall.

The parity of a tangent vector is defined only on the bond directions that
have weight. So the state is first cut to the directions that its solver
resolves (`_resolved_state`, floor max(1e-8, ||AL C - C AR||/||C||) of the
largest Schmidt value), and the parity is read after that. Without the cut
a filled band on v3 at `maxm=3` gave a spurious level at 2.0003, and the
exact one is at 5 there. `_h_eff_action` applies $H_{eff}(k)$ by site
contractions, and the term-by-term route is kept as
`_h_eff_action_reference`. A chain written with the bare `A`/`Adag` names
has no string and keeps one space. The tests are in
`tests/test_audit_2026_12_23_infexc.py`.

The bigger cost this sits on top of is `_channel_resolvent`, which
`_build_GBL`/`_build_GBR` need once each per momentum and direction.
Nothing in it depends on the excitation tensor `B` — only on `k` and the
momentum-independent environment — yet it used to be rebuilt inside
*every* `_h_eff_action` call: a dense `(D*D, D*D)` build plus a fresh
`O(D^6)` solve, twice per application, `dim` applications per momentum.
It is now built once per momentum and cached on the environment
(`_resolvents_for`, `ExcitationEnvironment.resolvent_cache`), LU-factored
once (`scipy.linalg.lu_factor`) so every later solve is two triangular
solves. Because the factorization is now amortized over many solves rather
than paid per solve, this resolvent keeps its own dense-vs-iterative
threshold (`_RESOLVENT_DENSE_MAX`) set by *memory* rather than by flops,
far above `_solve_linear_map`'s own `_DENSE_SOLVE_MAX` — the two solve
genuinely different problems, one-shot versus reusable.

`excitation_energies(env, k, n, return_vectors=True)` additionally returns
the tangent-space parameters `X` (the excitation tensor itself being
`B = (V_L @ X).reshape(D, d_g, D)`), which the energies alone previously
discarded. `spectral_weights` is what consumes them. A v3 chain runs the
same kernels on its own ground state since 2026-12-23, so the vectors are
there on both backends. **Both solver improvements above were ported to the
C++ functions on 2026-09-22** (ROADMAP item 10). What follows describes
these functions, which are now the dense reference of
`tests/test_vumps_excitations_v3.py` and not the public route.

`Chain::vumps_exc_resolvents` is the cache, holding the two resolvents
of the momentum most recently asked for rather than a map over the whole
scan, and `Chain::vx_resolvent_build`/`vx_resolvent_solve` keep that
map's LU factorization, so the hundreds of solves one eigensolve asks
for share one factorization instead of rebuilding and refactorizing a
`D^2`-by-`D^2` map per application of `H_eff(k)`. The factorization is
hand-rolled (`vx_lu_factor`/`vx_lu_solve`) for a mundane reason worth
recording: ITensor wraps `zgesv` only, which factors and solves in one
call and keeps its pivots to itself. Above
`vx_resolvent_dense_max_ = 2048`, i.e. `D <= 45`, nothing is formed at
all and each solve stays the matrix-free BiCGSTAB it already was.
`Chain::vx_lanczos_lowest` is the second half, solving `H_eff(k)` on its
action above `vumps_h_eff_dense_max_` and falling back to the dense path
whenever it cannot vouch for what it found.

Two things there did not carry over from the `"python"` side, and both
were measured here rather than copied; the second has since been carried
the other way. The threshold is 64, not the 256
`_DENSE_EIG_MAX` uses: one application of `H_eff(k)` solves four channel
resolvents on this backend, so Lanczos already wins at `dim=36`, the
smallest size tried, and 64 sits above that crossover while keeping
every model the port was validated on (`dim<=48`) on the exact dense
path. And a plain single-vector Lanczos is *wrong* for `n>1` here, since
one Krylov space holds at most one direction out of a degenerate
eigenspace and the `n_uc=2` Heisenberg cell's `H_eff(k)` is pairwise
degenerate away from `k=0`: asked for the lowest three at `k=0.37`,
`D=2`, it returned three distinct eigenvalues where two of them should
have been the same one, an error of 1.0, with every returned value a
genuine eigenpair that no residual test rejects. `vx_lanczos_lowest`
therefore runs one deflated Lanczos per eigenvalue, each from its own
generic start vector. The `"python"` side was recorded here as exposed
to the same thing in principle and not in practice, measured on that
same cell at `D=2`, and that measurement could not discriminate: at
`dim=12` scipy's `ncv = min(max(2n+1,20),dim)` equals `dim`, so the
Krylov basis is the whole space. Above its dense threshold it was
exposed, a single ARPACK call for all `n` from one constant start
dropping one copy of a degenerate level and shifting everything after
it up one slot, 7 of 16 calls wrong over four momenta and `n=1` to 4 on
the `n_uc=2` critical Heisenberg cell at `maxm=10` (`dim=300`). Since
the 2026-09-24 audit (`docs/audit_2026_09_24_hole_hunt.md`, finding 15)
`_lowest_iterative` keeps its single ARPACK call for `n=1`, bit for
bit, and for `n>=2` calls `_lowest_iterative_deflated`, a port of
`vx_lanczos_lowest`: one Lanczos run per value with full
reorthogonalization, each from its own seeded start
(`np.random.default_rng(run)`, which leaves the global numpy stream
alone) orthogonalized against the vectors already found, deflation by a
shift sized from the first run's Ritz range, each value's residual
re-measured against the undeflated operator, and a non-ascending value,
a non-converged run or a breakdown handing the answer to the dense
path. It is hand-written rather than a chain of `eigsh(k=1)` calls
because scipy refuses `which="BE"` on a complex operator, so ARPACK
cannot supply the Ritz range. On that cell it is 0 of 16 wrong (1.9e-15
from dense) and cheaper than dense up to `n` of about 4. So the
deflation turned out to be a fix owed to both backends.

Measured over a 3-momentum scan, threads pinned to one core, before
against after: a `D=16` TFIM chain (dim 256) went 164.1 s to 10.3 s with
the resolvent cache alone and to 1.8 s with both halves, and an `n_uc=2`
Heisenberg chain at `D=10` (dim 300) went 15.6 s to 5.4 s to 1.2 s.
Forcing the two eigensolvers against each other on one converged state,
which is the only way to price the second half by itself, gives 5.3x at
`dim=256` and 6.0x at `dim=432`. No returned number changes: dense
against forced Lanczos on the same state agrees to 4.6e-11 over
`D=2,3,4` at `n=1,2,3` on both models, the new build differs from the
pre-change one by at most 1.3e-10 on TFIM against that build's own
run-to-run scatter of 1.2e-10, and the agreement with
`itensor_version="python"` stays at 2.7e-10, the figure the pre-change
build gave too. At `D=16` the converged state itself moves by ~3e-5 from
run to run, so that point prices the change and does not check it.

**Spectral weights (`spectral_weights`, `_spectral_source_vector`)**:
with the eigenvectors in hand, each branch's exact delta-peak residue
`|<k,a|O(k)|Psi>|^2` follows from one linear functional
`X -> <Phi_k(V_L X)|O(k)|Psi> = trace(X^dagger @ v)`, and
`_spectral_source_vector` builds that `(Dx, D)` matrix `v` once per
(momentum, operator). `Infinite_Many_Body_Chain.spectral_weights` /
`dynamical_structure_factor` are the public surface, gated exactly like
`excitation_energies`, on `"python"` and on v3, where the same kernels run
on the exported v3 state. On a fermionic chain an even operator (a density,
a spin) gives the branches of even parity, and a fermionic one (`"C"`,
`"Cdag"`) gives the single-particle branches of the string space.

Putting the ket in mixed canonical form with its center where the bra's
excitation tensor sits leaves only three regions — operator on the
excitation, operator somewhere to its right through an `(AR,AR)` chain,
operator somewhere to its left through an `(AL,AL)` chain — with both
semi-infinite backgrounds closing to the identity by canonicality. The
two chains are geometric series in `e^{ik} E_RR` / `e^{-ik} E_LL`.

Two implementation decisions are worth knowing, because both are about
cost or about the class of bug this module's history is made of:

- **The solves are transposed.** Written forwards, each series takes a
  `B`-dependent source, so keeping `B`'s legs open (which is what
  producing `v` rather than one scalar means) would need `D^2*d_g` solves
  per momentum. `idmrg._apply_transfer` and
  `idmrg._apply_transfer_from_left` are exact transposes of each other
  under the bilinear pairing with the *same* `E`, so transposing each
  solve moves it to the operator end of the contraction: **two** solves
  per momentum, independent of `D`, `d_g`, the operator, and the number
  of branches requested. They are cached per momentum
  (`_spectral_resolvents_for`) alongside the H_eff ones.
- **`_channel_resolvent` is deliberately not reused.** Its deflation
  projector hardcodes the `conj(r_mixed)` dual convention validated for
  the *mixed* `E_RL`/`E_LR` transfers; the transfers here are the
  ordinary `(AR,AR)`/`(AL,AL)` ones, whose duals are exactly the identity
  and whose non-trivial fixed points are `C^dagger C` / `C C^dagger` in
  closed form (no eigensolve). `_spectral_resolvent` writes that
  projector explicitly in the bilinear pairing, and — unlike
  `_channel_resolvent`, which can only deflate at the singular momentum —
  applies it at *every* momentum: what deflation adds to the solution is
  a multiple of the identity, which contracts into a multiple of `AC`,
  which `V_L^dagger` annihilates exactly. The returned weight is
  unchanged and the conditioning is bounded uniformly in `k`.

That same annihilation is why no `<O>` is subtracted anywhere: the
disconnected part of the correlator lives in exactly that direction, so
the `k=0` answer comes out connected on its own. It also makes the
branch-complete total (`return_total=True`) exactly the connected static
structure factor — a one-site operator applied to a uniform MPS lands
exactly inside the tangent space, so nothing of `O(k)|Psi>` is outside
the span the branches diagonalize — which is the sum rule
`tests/test_infinite_chain_spectral.py` checks against an independent
real-space `correlator` sum, alongside the f-sum rule and the exact
product-state limit.

**History.** An earlier version of this module built the ansatz on top
of a single uniform-gauge tensor from `idmrg.py`'s growing algorithm
instead, with a hand-derived, closed-form-resummed diagram list; it
matched the exact free-fermion dispersion of a field-polarized XX chain
(`D=1`) to $\sim$14 digits, but was wrong (anomalously flat) for a
genuinely entangled (`D>1`) ground state despite eight independent
investigation passes (three real bugs found and fixed along the way,
none of which closed the gap; see `git log` on this file and
`docs/idmrg_excitation_mpskit_port_plan.md` for the full account). That
investigation's own conclusion — rewrite from scratch mirroring
MPSKit.jl's actual architecture on top of a genuine mixed-gauge
`{AL,AR,C}` ground state (VUMPS), rather than patching the diagram list
further — is what the current version implements. Getting it working at
`D>1` additionally required fixing a real, pre-existing sign bug in
`vumps.py` itself (`_solve_left_environment`/`_solve_right_environment`/
`_energy_density_and_source_from_left`/`_right` were all missing a
conjugate on the dominant fixed point used to close an
`apply_transfer_from_left`/`apply_transfer` output — invisible at `D=1`,
where that fixed point is always real; see `vumps.py`'s own docstrings)
and a subtler point specific to the excitation ansatz itself: the
constant subtracted from `H_eff(k)`'s raw eigenvalues must be `H_AC`'s
own Rayleigh quotient on the converged `AC=AL@C` (`lambda_AC`), not the
ground state's physical energy density `e_cell` (`=lambda_AC-lambda_C`,
the difference of `H_AC`'s and `H_C`'s own eigenvalues — the standard
VUMPS energy-density identity) — see `ExcitationEnvironment`'s own
docstring. With both fixes, the `D=2` transverse-field Ising dispersion
matches an independently-converged MPSKit.jl result to 6 significant
figures at every momentum tested, and `H_eff(k)` is Hermitian to machine
precision at `D=1`, `2` and `3`. See
`examples/idmrg/excitation_gap_xx/main.py` (`D=1`) and
`examples/idmrg/excitation_gap_tfim/main.py` (`D=2`).

**A cheaper, cruder alternative: the local superblock gap
(`pyitensor/idmrg.py::local_excitation_gap`)**: rather than a fresh
tangent-space construction, this reuses the growing algorithm's own final
micro-step exactly as it already runs — `idmrg_ground_state` now stashes
the last micro-step's local-solve ingredients (`HL`/`HR` environments, the
two MPO tensors, the two physical Indices, the converged local ground
vector/energy) on `IDMRGResult.local_superblock` — and re-diagonalizes
that *same* 2-site effective Hamiltonian (rebuilding its matvec via
`kernels.make_matvec` on the stored pieces) for its second-lowest
eigenvalue instead of only its ground state, returning the difference.
Framed explicitly as the infinite-chain analogue of finite DMRG's own
Lagrange-multiplier/overlap-penalty excited-state method (`dmrg.py`'s
`dmrg_excited`/`Chain.excited_states`): that method needs a penalty term
threaded through a whole re-sweep because it enforces orthogonality
against a *separate*, externally-held ground-state MPS one local update at
a time; here the "state to stay orthogonal to" is just the local ground
vector already found, in the very same local Hilbert space, by the very
same solve, so the constraint is enforced *exactly* via deflation
(`P = I - |psi0><psi0|`; `deflated_matvec(v) = P(matvec(P(v)))`, Hermitian
since both `P` and the underlying local Hamiltonian are) rather than
approximately via a finite penalty weight — mathematically, a Hermitian
operator's constrained stationary points (extremize `<psi|H|psi>` subject
to `<psi|psi>=1`, `<psi|psi_0>=0`) are exactly its *other* eigenvectors, so
this is what a penalty method converges to anyway as its weight -> infinity,
obtained directly with nothing to tune. Implementation mirrors
`_local_two_site_solve`'s own small-dimension fallback (dense `eigh` for
`dim<=3`) and otherwise reuses `dmrg._lanczos_ground_state` (imported
already) on the deflated matvec, rather than introducing a second Lanczos
implementation or a new `scipy.sparse.linalg.eigsh` dependency.

Deliberately positioned as a *cruder, opt-in* alternative, not a
replacement: it has no momentum label at all (a single scalar, not a
dispersion), does not require `D=1`, and — critically — never lets `HL`/
`HR` relax for whatever the second local eigenstate actually represents,
since they are exactly the ground state's own converged environments.
Measured directly against the two cases the tangent-space ansatz was
itself validated against: for the field-polarized XX chain (`D=1`, exact
answer known), it comes out $\sim$10% too high (5.5 vs.\ the exact 5.0)
— confirming it is a genuinely cruder approximation, not a bug; for a
genuinely entangled (`D>1`) dimerized Heisenberg chain — exactly the case
`excitation_gap` cannot handle — it lands within $\sim$0.5% of a large
finite open chain's own ED gap (`Spin_Chain.get_gap(mode="ED")` at
`n_sites=12,14,16`, the same finite-size-extrapolation cross-check style
`test_n_uc2_dimerized_chain_matches_finite_size_extrapolation` already
uses for the ground-state energy density), a reassuring result precisely
where the tangent-space ansatz offers nothing at all. See
`examples/idmrg/local_excitation_gap/main.py` for the worked comparison.

**Sequential multi-site VUMPS** (`pyitensor/vumps_ms.py`). The unit cell may
have any number of sites. `vumps.py`'s original support for a multi-site
cell was `_group_automaton`: fold the `n_uc` sites into one supersite of
dimension `prod(d_p)` and run the single-site algorithm, which is exact but
exponential in the cell size and is why it rejected `n_uc > 2`. The
literature names that as the trap rather than an implementation detail
(arXiv:2003.01142: "the cost of a naive application of the VUMPS algorithm
would scale exponentially with the size of the unit cell ... a computational
effort that scales linearly rather than exponentially"), so `n_uc > 2` now
routes to the sequential algorithm instead: per-site `AL[n]`/`AR[n]`/`C[n]`,
one `H_AC[n]` eigenproblem per site and one `H_C[n]` per bond, swept across
the cell.

Two things generalize, not one. Beyond the site count, the environments
become fully channel-resolved -- `GL[n]`, `GR[n]` are `(Dw, D, D)`, one
matrix per MPO channel -- because `vumps.py`'s reach-1 specialization (one
accumulated `GL`, one `GR`, a list of one-site-away bond channels) is exactly what grouping bought: any coupling inside
the cell is on-site once the cell is one supersite, and ungrouped it is not.
The channel-resolved form subsumes the reach-1 one; reading `vumps.py`'s own
`_h_c_action` in that language shows its `_cap_right(C,GR)` is the `S`
channel, `_cap_left(GL,C)` is `F`, and its bond terms are the pending
channels.

`n_uc <= 2` deliberately stays on the grouped path so its validated values
do not move, and because `idmrg_excitations`' tangent-space ansatz consumes
the grouped mixed gauge (`excitation_energies` raises for `n_uc > 2` rather
than reading a list of per-site tensors as one tensor). Cross-checks in
`tests/test_vumps_multisite.py`: machine-precision agreement with the
grouped path at `n_uc = 1, 2`; exact TFIM energy and magnetization; a
trimerized free-fermion chain against its own 3-band integral with genuinely
non-uniform per-site occupations; and cell-size invariance, including the
same 3-periodic chain written on a 6-site cell.

The one exception to "`n_uc <= 2` stays grouped" is **reach**. A Hamiltonian
whose couplings span more than one unit cell has no grouped reach-1
representation on that cell at all, so `vumps_ground_state` routes it here
regardless of `n_uc` (`idmrg_excitations.is_reach_one` off the grouped
automaton is the test). This is what
makes a long-range model affordable: a range-R coupling costs the sequential
path R extra automaton channels, linear, where the only route available
before -- rewrite the chain on an `n_uc >= R` cell so every coupling becomes
reach-1 -- costs the grouped path a `d**R` supersite. On the API side,
`infinitechain.get_operator(name, i, group=c)` now takes an integer cell
offset (`c = -1, 0, 1` being `L`, `C`, `R`), and `_canonicalize_hamiltonian`
canonicalizes a term's position by translating it whole onto the cell its
leftmost site lives in -- well defined at any reach, and identical to the old
three-cell L/C/R rules everywhere those applied. `_window_hamiltonian`
(`kpm_finite`'s open-boundary tiling) now tests the fit per term rather than
dropping one fixed copy, since a longer-ranged term runs off the end sooner.
`gs_method="idmrg"` needs no dispatch: its growth loop consumes whatever
`_build_periodic_mpo` builds, and `_active_channels_at` has always carried
one pending channel per site of a term's reach. Both solvers were measured
against an exactly-solvable polarized chain carrying reach-2 and reach-3
`Sz`-`Sz` terms (agreement to 1e-14 or better, the couplings' coefficients
pinned by the exact shift they produce) and against each other on a J1-J2
Heisenberg chain written on a 1- and a 2-site cell --
`tests/test_infinite_long_range.py`.

`itensor_version=3` has the same dispatch (`Chain::vumps_ground_state`'s
`use_multisite`, on `vumps_is_reach_one` off the grouped automaton -- the
grouping is done first for `n_uc<=2`, which is cheap there and is what the
reach is read from, and never for `n_uc>2`, where `d_g` is the exponential
object that branch exists to avoid), and its energy agrees with
`"python"`'s to 2e-13 on the gapped long-range Ising chain. Its
`vumps_check_reach_one` raising wrapper is gone with the check that used it.
`vev`/`correlator` follow along on v3 too, at any `n_uc` and any reach --
after a dispatch fix worth recording, because the two halves of the
decision had drifted apart. The C++ picks the SOLVER on
`n_uc>2 || reach>1`, while `infinitechain.py` picked the READER on
`n_uc>2` alone; a reach>1 chain on a short cell therefore ran the
sequential solver and was then handed to the grouped reader, which had no
snapshot for it -- even though `Chain::vms_onsite_expectation`/
`vms_two_point_correlator` could answer it and had existed since
`b81b6a9`. `Chain::vumps_onsite_expectation`/`vumps_two_point_correlator`
now fall through to the `vms_*` pair whenever `have_vms_snapshot_` is the
one that is set, so the snapshot that exists decides the reader and the
Python side has no dispatch of its own left to drift from it.

**Redundant bond dimension** was, separately, fatal on `itensor_version=3`
for any model whose exact ground state is smaller than the requested
`maxm` -- a field-polarized chain needs exactly one direction, and a
gapped model generally needs fewer than it is given. The extra directions
carry no Schmidt weight, so the state's transfer matrix acquires a
decoupled unimodular block, i.e. a genuinely degenerate dominant
eigenvalue. That is benign, but it is indistinguishable, from the
eigenvalues alone, from the one thing `vx_check_perron_nondegenerate`
exists to reject: a "cat state", two branches with matched *nonzero*
weight. `gs_energy()` therefore raised "every attempt at D=... failed" on
the sequential solver for every such model at `maxm>1`; the grouped C++
path walked the same edge and survived only by never landing exactly on
it (its second eigenvalue was measured at 0.99996, just outside the
guard's own 1e-9 tolerance).

This paragraph used to continue "...while `itensor_version="python"` --
whose `vumps_ms._cell_fixed_points` has no such guard at all -- returned
the exact energy". **Both halves of that were wrong** (2026-09 audit,
finding #3), and the second is the instructive one: having *no* guard is
not the same as being right. A bare `eigs(k=1)` on a transfer matrix
carrying a decoupled unimodular block returns an arbitrary element of a
degenerate eigenspace, and the energy built on it came back *below* the
exact variational minimum, with `converged=True` and `<Sz>` reading
exactly 0.5 -- a wrong answer that looks like a converged one. The model
is the polarized cell of `tests/test_vumps_redundant_bond_dimension.py`
(`-4 sum Sz + 0.7 sum Sz_i Sz_{i+reach}`, exact density -1.825). Before
the fix the sequential path either raised "every attempt at D=... failed"
(a swallowed `ArpackNoConvergence`) or returned an energy below that
minimum -- the audit record has -2.347, -1.82926 and -1.1e8 against
-1.825 -- and the *grouped* Python path raised the same way
on the `n_uc=1` `reach=1` `D=4` cell, every failure traced to
`vumps._environments`' two fixed-point calls and to nowhere else in that
module. No failure *rate* is quoted for either, and none should be: the
pre-fix `eigs` call had no pinned `v0` and ARPACK's Fortran start vector
is not touched by `np.random.seed`, so the count is not seed-determined,
which is why independent records of the very same D=4 grouped
configuration disagree on it. After the fix, re-measured on this tree
(one BLAS thread on one pinned core, `maxiter=300`, `etol=1e-12`,
`vumps_nrestarts=2`): 0 of 20 runs (seeds 0-19) raise or deviate on the
grouped `n_uc=1` `reach=1` `D=4` cell, and 0 of 6 (seeds 0-5) on each of
`n_uc=1` `reach=2` `D=4`, `n_uc=1` `reach=2` `D=8` and `n_uc=3` `reach=1`
`D=4` -- every deviation over those 38 runs at machine precision
(<= 4e-15). Not a tighter digit than that: three separate processes on
the same cell and seed gave -1.11e-15, -2.22e-16 and -1.33e-15, so a
16th-digit bound is not a stable quantity to quote.

All four environment builders -- `vumps._transfer_fixed_points` (grouped)
and `vumps_ms._cell_fixed_points` (sequential) on the Python side,
`Chain::vx_bond_fixed_points` serving both halves on the C++ one --
answer with the fixed points the state itself names: `C C^dag` for the
AL-transfer's right one and `conj(C^dag C)` for the AR-transfer's left
one (the conjugate is this codebase's `X[ket,bra]` index ordering, i.e.
the transpose of the Hermitian `C^dag C`, and was confirmed numerically
against the eigensolver on a converged non-degenerate cell: agreement to
1e-12 with it, 0.65 without -- and re-confirmed by residual when the C++
half dropped it, see two paragraphs below).
`vumps._environments` takes the bond matrix
`C` alongside `(AL, AR)` for that reason. In mixed canonical gauge
`AC = AL C = C AR`, so these *are* the fixed points exactly -- redundancy
and all -- and for a real cat state they give the branch **mixture**,
where an unchecked eigensolver may instead return one arbitrary branch
carrying its own wrong energy into `e_cell`. What was tried first and is
the wrong shape: a threshold on `C`'s own weight spectrum, to tell
redundancy from a cat state before deciding. The ambiguity appears
mid-convergence, where the redundant direction is still on its way down,
so the ratio to be caught is a moving number -- measured at 2.7e-9,
1.2e-4 and 1.6e-2 on three cells of one model -- with no defensible
cutoff. The test that replaces it is a *yes/no* one on a quantity that is
zero by an exact identity: the candidate's own fixed-point residual
`max|T(M)/tr(T(M)) - M|`, accepted below `_BOND_FP_RESIDUAL_TOL` (1e-6).
Measured across whole solves it is machine-zero once the gauge relation
holds and 1e-5..0.8 while it does not, so the tolerance sits in the
middle of a ten-decade gap, and the environments whose energy is actually
reported are always built at `gauge_mismatch < tol`, where the residual
is ~1e-16.

**All four builders are bond-candidate-first, and the C++ half arrived
there second.** The residual decides, the eigensolve runs only when it
says the gauge relation does not hold, and the two answers are then
cross-checked against each other by residual --
`vumps._transfer_fixed_points`/`vumps_ms._cell_fixed_points` on the
Python side, `Chain::vx_choose_fixed_point` (shared by
`vumps_build_environments` and `vms_environments`) on the C++ one.

Until 2026-09-12 the C++ was eigensolver-*first*, with the bond candidate
reached only from a `catch (ITError const&)`, and the two orderings are
not equivalent: a near-degeneracy at a ~1e-8 relative gap -- just
*outside* `idmrg._DEGENERACY_RTOL`/`vx_degeneracy_rtol_`, measured on a
4-site cell whose two leading eigenvalues came out at (1, 0.99999999),
with the returned mixture still 2.9e-6 from the exact fixed point -- is
caught by the residual test and passes the guard. That gap was not
hypothetical: `itensor_version=3` VUMPS intermittently returned an energy
**below** the exact variational minimum on this same family of models, on
both its solvers, with nothing downstream flagging it (13 of 80 grouped
runs at D=6, 6 of 30 sequential at D=4, worst 6.1e-04). It is 0 of 330
past 1e-12 across six cells afterwards. Porting the ordering also
surfaced a latent transpose in `vx_bond_fixed_points`' own left
candidate, which nothing had caught because no code path had ever
measured that candidate. See
`docs/known_issue_v3_vumps_variational_floor.md`, now FIXED, for both and
for the measured rates and thresholds; the audit's finding #3 is
correspondingly fixed on both backends.

Two consequences for existing results. Converged energies on paths that
already *succeeded* move only at the ~1e-15 level (the bond candidate and
the eigensolver agree to the gauge mismatch, and it is only the final
environments, built at `gauge_mismatch < tol`, that switch), so those
remain comparable -- unlike the two number-changing fixes recorded
elsewhere in this document. Sequential-path results at `maxm` *above* the
state's own bond dimension do not: they were wrong, not merely less
converged. That last sentence applies to `itensor_version=3` too, and
with a later date: any v3 VUMPS energy from before 2026-09-12 on a model
whose exact state is smaller than the requested `maxm` is not comparable,
on either solver. And run-to-run reproducibility changed in the user's favour --
`eigs` had no `v0`, so ARPACK's Fortran-internal random start (which
`np.random.seed` does not touch) made the sequential solver
irreproducible at a fixed seed. Measured directly on `n_uc=3` `reach=1`
`D=4`, seed 2, in three separate processes: -1.825, -1.825000231,
-1.825000052 before; identical to all printed digits in every run after.
`v0` is now pinned (to the bond candidate where there is one, the
identity otherwise). `tests/test_vumps_redundant_bond_dimension.py`.

**`Chain::vms_ground_state`'s D-ramp did not warm-start at all**, which is
what made the above reachable at every rung rather than occasionally: its
`reuse` test compared the previous rung's tensor size against the *new*
`D`, so it could never hold across a ramp step and every rung began from
pure noise, landing straight in the redundant configuration. The per-site
`Chain::vms_grow_init` (the sequential analogue of `vumps_grow_init`, and
the port of `vumps_ms.grow_initial_state`) fixes that, and the ramp also
picked up the variational safety net both Python drivers have and neither
C++ one did -- a bounded extra attempt budget spent only when a rung lands
above the best smaller-`D` energy, which a variational method cannot
legitimately do. Subspace expansion is still not ported to either C++
driver; they noise-pad.

**The ramp on `"python"`** (since 2026-12-23). `vumps._climb_ramp` runs the
bond dimensions of both solvers. A rung below the target that fails keeps
the state of the rung before it, and only the target raises; v3 does the same. For a target D of at least 32
(`_REAL_MIN_D`) a real H runs in float64 on the rungs above D = 16, when the
real energy was as low as the complex one on the rungs up to D = 16. A real
state cannot carry an order that breaks complex conjugation (an order along
y, a chirality). When
such an order sets in only above D = 16, the real solve ends in the mixture of
the state and its conjugate. The transfer matrix of the last state shows it
(`vumps._is_mixture`, which tells it from spare copies of one state), and the
complex ramp is then solved too. A mixture that remains gives a warning. The sequential solver takes one MPO bond
dimension for the whole cell, so `vumps_ms.uniform_automaton` pads the
tensors with zero channels
(`tests/test_audit_2026_12_23_inf11.py`, `tests/test_audit_2026_12_23_inf12.py`).

**Per-bond subspace expansion** (`vumps_ms.subspace_expand`,
`h_two_site_action`). `vumps.py`'s `_subspace_expand` warm-starts each rung
of the D-ramp by picking the new bond directions from `H` itself rather than
from noise (see the D-ramp section above); ungrouped, a cell has `n_uc` bonds
rather than one, which is also the shape ITensorInfiniteMPS.jl's own
`subspace_expansion(psi, H)` has -- a loop over every bond of the cell,
feeding an outer expand-then-solve ramp. Two things generalize rather than
repeat: the two null spaces at bond `n` come from DIFFERENT tensors (`AL[n]`
and `AR[n+1]`), so `AR[n]`'s new directions come from bond `n-1`; and the
cell's last bond straddles the cell boundary, where the right
environment/automaton/tensor are site 0's of the next cell, i.e. by
periodicity the same `GR[0]`/`W_list[0]`/`AR[0]` this cell already holds.
Every bond grows by the same amount, so the state stays uniform-`D` and the
rest of the module (which carries one `D`, not one per bond) is untouched;
`keep` is the min over bonds and a bond that can supply nothing declines the
whole expansion, whereupon `_warm_start` falls back to noise-padding exactly
as the grouped version's does. The new two-site effective Hamiltonian is a
single channel-resolved contraction rather than the grouped version's four
diagrams (on-site x2, intra-pair bond, two straddling bonds): the channel
*between* the two sites is what makes the intra-pair term fall out for free.
`tests/test_vumps_subspace_expansion_ms.py` pins that it reproduces
`vumps._h_two_site_action` on a random tensor as well as on the physical
theta (an operator identity, not agreement on one vector), that it picks the
same directions as the grouped expansion at `n_uc = 1` (compared as a
subspace -- the SVD fixes each direction only up to a phase), and per site
the same exact invariants the grouped version's own test file pins:
isometry, an unchanged `AC`, and an energy density that does not move.

**Product-state traps in the growing algorithm, and the noise that breaks
them** (`pyitensor/idmrg.py::_noise_perturbed_split`,
`Chain::idmrg_noisy_isometry`). A particle-number-conserving Hamiltonian has
the vacuum as an exact eigenstate, hence an absorbing fixed point of the
growth loop: rank-1 state, warm-started solve returns it unchanged, no
mechanism to regrow `chi`, and `etol` trips immediately because consecutive
densities are identically equal. Both backends collapsed identically on a
dimerized spinless-fermion chain at uniform `mu=+1.25` (6 runs of 6),
returning `e = n = 0` where the band integral gives `e/site = -0.01648450`
at `n/site = 0.166092` — a shared algorithmic gap, not a porting bug.

The cure has two halves and the second is the load-bearing one here: White's
density-matrix perturbation built from the individual MPO *channels* (using
`H|theta>` would be useless — it is parallel to `|theta>` at an eigenstate),
plus a random admixture of weight `O(noise)` on the local solve's start
vector, because a product state stays an exact eigenvector of the local
effective Hamiltonian in any basis however enriched, and a Krylov solve
started on an exact eigenvector breaks down immediately. Measured: the
density-matrix term alone grew `chi` off 1 and left the energy identically 0
for every macro-iteration.

The schedule is demand-driven rather than a fixed iteration count, for two
measured reasons: escape depends on duration not magnitude (`1e-4` over 12
iterations escapes, `0.1` over 10 does not), and a fixed schedule perturbed
healthy runs enough to regress a correlator test by 1.3e-6 against a 1e-6
tolerance. Noise therefore arms only while the noise-free reduced state has
purity 1 (i.e. is a product state), plus a short tail; an entangled model
never arms it. `noise_iters` caps the total so a legitimately-product ground
state stops re-arming, and `etol` is suppressed while noise is active so a
perturbed state is never reported as converged.

**The deflated excited solve must shift, not merely project**
(`pyitensor/idmrg.py::_lowest_two_eigenvalues`, and its C++ port inside
`Chain::idmrg_local_excitation_gap`). The obvious implementation — build
`P = I - |psi0><psi0|` and hand `P H P` to a smallest-eigenvalue solver —
is wrong. `P H P` agrees with `H` on `psi0`'s orthogonal complement, but it
also carries `psi0` itself at eigenvalue *exactly zero*. That extra
eigenvalue is invisible while the rest of the spectrum lies below zero, and
fatal the moment the stored operator's own ground eigenvalue is positive:
zero is then `P H P`'s smallest eigenvalue and precisely what the solver
returns, so the reported gap is `0 - e0` — minus the stored superblock
energy. Reported from an external Kondo-chain session at `maxm=16` as
−358.003 meV against a stored energy of +0.358002587681, digit for digit,
and reproduced in isolation on a random Hermitian matrix shifted to a
positive ground energy (`tests/test_idmrg_local_gap_deflation.py`), where
the deflated solve returns 0.0 with `|<psi0|v>|**2 = 1`, i.e. `psi0` itself.
Deflation excludes `psi0` from the Krylov space in exact arithmetic only;
rounding regrows the component every iteration and a restarted solver locks
onto it. Which models this hits is not under anyone's control — the per-site
baseline (`_subtract_energy_baseline`) leaves the stored energy as a small
residual boundary term of either sign, so the same model was correct at
`maxm=8` (energy −1.05) and wrong at `maxm=16` (+0.358). Both backends now
diagonalize `P H P + sigma |psi0><psi0|` with `sigma` far above the bottom
of the spectrum. Two safety nets sit on top, both no-ops normally: if the
solve still returns something sitting on `psi0`, `sigma` is raised and the
solve retried; if it returns something *below* the accepted ground
eigenvalue, that lower state is promoted and the deflation redone.

**Both eigenvalues come from the stored superblock, at the same solver
strength.** The ground one is not read back from the growing algorithm even
though its stored value is by construction the Ritz value of the stored
local ground vector: that loop warm-starts every micro-step from McCulloch's
prediction and stops on a *relative* Ritz-value criterion, which bounds the
distance to *some* eigenvalue rather than to the lowest one, so mixing its
number with a strong random-started solve is not a difference of two
eigenvalues of one operator. The detail entry point
(`Chain::idmrg_local_excitation_gap_detail`, `detail=True` on the Python
side) hands back both ground eigenvalues so `infinitechain.py`'s
`_warn_if_growth_missed_local_ground_state` can raise a `RuntimeWarning`
when they disagree.

**The local superblock gap is not a fixed-charge quantity.** Neither backend
conserves QNs (`ConserveQNs=false` in `mpscpp3/get_sites.h`, and `pyitensor`
likewise), so the 2-site local spectrum contains particle-number-changing
excitations against the frozen environment. Measured exactly, by dense
diagonalization of the stored superblock on a gapped SSH spinless-fermion
chain at `maxm=16`: at `mu=0` the second and third eigenvalues are exactly
degenerate (the ±1-electron pair) and the gap is 0.631321; adding `mu` to
every on-site energy splits them and the gap becomes 0.431325 / 0.431324 at
`mu=±0.2` — exactly `|mu|` lower — while the converged state, its energy
density per the shift, and its correlators to 8 decimals are unchanged, and
the stored ground vector remains the exact ground state (overlap 1.0000)
throughout. So "add a constant to every on-site term and assert the gap is
unchanged" is *not* a valid invariance test for this estimator, however
reasonable it looks: a correct implementation fails it. It is a real
limitation of the quantity, not of the code.

**Tightening the local superblock gap further: `window=`
(`pyitensor/idmrg.py::local_excitation_gap_windowed`)**: rather than adding
Krylov vectors to the same frozen 2-site block — `local_excitation_gap`'s
own `dim>3` branch already diagonalizes that to Krylov convergence, so more
iterations there do not change the answer — this grows the local
block itself by `window` extra *free* physical sites on each side, using
fresh copies of the periodic per-sublattice MPO tensor (`_build_automaton`)
threaded onto `HL`/`HR`'s own mpo axis via the same `_relabel_pos`/
`_fresh_physical_copy` machinery `idmrg_ground_state`'s own growing loop
uses (recovering `HL`/`HR`'s mpo-axis Index by elimination from their own
3 legs, since `local_superblock` does not store it directly). Both the
ground state and the deflated first excited state are then re-solved fresh
within this larger block via `_lanczos_ground_state`, rather than reusing
the growing algorithm's own ground vector — `window=0` reduces to exactly
the same effective Hamiltonian `local_excitation_gap` diagonalizes (used as
an internal consistency check on the construction, confirmed to agree to
Lanczos precision). Costs `d**(2*window)` more local Hilbert space
dimension per extra site pair (`d` = the physical dimension), and is
supported only for `n_uc=1` — widening needs to know which sublattice
position each extra inserted site takes, which is not tracked for `n_uc=2`.

Measured directly, this is a real, converging refinement, not just noise:
on the field-polarized XX chain (`D=1`, exact answer known) the error
drops monotonically from 10\% at `window=0` to 3.8\%/2.0\%/0.81\%/0.44\% at
`window=1/2/4/6`; on a gapped, genuinely entangled (`D>1`)
transverse-field Ising chain, `window=3` (an 8-site local block, gap
2.047) matches an 18-site open finite chain's own ED gap (2.049) to
$<$1\%, converging at least as fast as growing the finite chain itself
does (`n`=10/12/14/16/18 give ED gaps 2.133/2.099/2.076/2.060/2.049).
Reproducible to $\sim$1e-9 across repeated calls despite the randomized
Lanczos start, exactly like `local_excitation_gap` itself. The convergence
*rate*, however, depends on the model's correlation length, not just its
gap: on the `S=1` Heisenberg chain (the Haldane gap, correlation length
$\sim$6 sites), `window=0/1/2` only move the estimate from
$\sim$29\%/24\%/21\% too high — still improving, but far more slowly,
since a handful of extra sites barely dents a correlation length that
long, and the larger physical dimension (`d=3` vs.\ `d=2`) makes each
extra site pair 9$\times$ more expensive rather than 4$\times$, making
large `window` impractical there. See
`examples/idmrg/local_excitation_gap/main.py` for the worked comparison
across models.

**Dynamical correlators, via a finite-window reduction to the existing
finite-chain KPM stack (`infinitechain.py`, not `pyitensor/idmrg.py`)**:
unlike the static-correlator machinery above, `Infinite_Many_Body_Chain.
kpm_finite` deliberately does **not** add any new Chebyshev-recursion
code to `idmrg.py`. Named `kpm_finite` (not `get_dynamical_correlator`,
the finite-chain method it wraps) so the name itself flags that this is
a finite-window approximation, not the exact infinite-size method
described further below. `H` is extensive/unbounded in the
thermodynamic limit, so there is no infinite-chain analogue of the
transfer-matrix formalism `vev`/`correlator` use — a literal KPM
expansion of the full infinite `H` has no meaning (the same reason
`apply_mpo` restricts `W_bulk` to *bounded* periodic operators, see
above). Instead, `kpm_finite` builds an ordinary finite, open-boundary
`Many_Body_Chain` (`itensor_version="python"`, `n_window` repeats of
the unit cell) with a Hamiltonian tiled from `self._h_intra`/
`self._h_inter` (`_window_hamiltonian`/`_shift_terms`, new module-level
helpers in `infinitechain.py` — pure term-list arithmetic, reusing the
same `MultiOperator.op` 0-based-site-index format `_canonicalize_
hamiltonian` already produces, just concatenated across cells with an
increasing site-index shift), places the two operators at the window's
central cell, and calls `kpmdmrg.get_dynamical_correlator` on that
temporary chain directly — the exact same code path (and, transitively,
`pyitensor/chain.py`'s `Chain.kpm_dynamical_correlator`/`_kpm_moments_
full`/`_scaled_hamiltonian`) an ordinary finite `Spin_Chain`/
`Fermionic_Chain` already uses, completely unmodified. `kpmdmrg.
get_dynamical_correlator` is called directly rather than through the
usual public `Many_Body_Chain.get_dynamical_correlator`/`dynamics.
get_dynamical_correlator` dispatch, to sidestep `dynamics.py`'s own
`is_hermitian()` gate — confirmed, at the time (this was
`set_hamiltonian`'s own already-documented gap, not a new finding), that
`is_hermitian()`'s `simplify()` step false-rejected an ordinary
cross-site `Sx[i]*Sx[j]+Sy[i]*Sy[j]+Sz[i]*Sz[j]`-style term as
non-Hermitian, which would have misrouted a perfectly ordinary
Heisenberg-type window Hamiltonian to the non-Hermitian KPM/dynamics
path. The canonical form (§4.2a) has since fixed that at the root, so
such a term is now proven Hermitian and the gate would pass it; the
direct call is kept because it is the shorter route to the same place,
not because the gate is still wrong.

Correctness of the term-tiling itself (as opposed to the pre-existing,
independently-tested KPM math it feeds into) is checked in `tests/
test_infinite_chain.py` by an *exact* ED ground-state-energy comparison
between `_window_hamiltonian`'s output and an independently, by-hand-built
equivalent finite chain — the same finite-size-extrapolation pattern
`test_n_uc2_dimerized_chain_matches_finite_size_extrapolation` already
uses for `gs_energy`, just applied to the Hamiltonian construction
directly instead of to iDMRG's own converged energy density.

This is a genuine finite-size **approximation**, not an exact
infinite-size dynamical-correlator method — see `kpm_finite`'s own
docstring (and the user guide page `docs/guide/infinite-dynamics.md`) for the
light-cone/moment-count argument for why a fixed `delta` needs
`n_window` chosen large enough (and, past a point, `delta` itself
coarsened) to avoid open-boundary reflections contaminating the result,
and `examples/idmrg/dynamical_correlator_finite_window/main.py` for a
worked `n_window`-convergence sweep.

**A genuinely infinite-chain KPM is possible in principle, but not
implemented here.** Two separate ingredients would be needed, both
reusing machinery this module already has, not a small patch on top of
`kpm_finite`:

1. Cap the window's two ends with the *converged environment* — the
   `HL`/`HR` accumulated Hamiltonian blocks `idmrg_ground_state` already
   builds during growth, or an equivalent construction from the
   fixed-point machinery `apply_mpo`/`imps_overlap` already use —
   instead of plain open boundaries: infinite boundary conditions (IBC,
   Phien/McCulloch/Vidal, PRB 86, 245107 (2012)). This removes a real
   error source `n_window` alone cannot fix no matter how large: an open
   chain's own ground state carries boundary artifacts (e.g.
   Friedel-oscillation-like features) that contaminate even the
   *central* region, not just the two edges, because the window's own
   DMRG ground-state search has no way to know it should match the true
   infinite bulk rather than terminate at a physical edge.
2. Independently, let the *active* window grow by roughly one site per
   Chebyshev moment as the recursion proceeds (reusing the converged
   unit-cell tensors to extend the state on demand, similar in spirit to
   a "growing window" real-time TEBD/TDVP simulation on an infinite
   chain), rather than fixing a static `n_window` up front. This removes
   the `n_window`-vs-moment-count constraint entirely, bounding cost
   only by the usual bond-dimension/computational budget of any DMRG
   calculation, not by a fixed geometric window guessed in advance.

Assembling these into a working IBC-window KPM implementation is a new,
nontrivial feature in its own right — flagged as a known, deliberate
follow-up rather than attempted here (see `kpm_finite`'s own docstring
for the same note, addressed to a caller rather than a maintainer).

**Infinite-boundary-condition (IBC) window construction and real-time
dynamical correlator (`pyitensor/idmrg_window.py`)**: following
Milsted/Vanderstraeten et al., "Infinite boundary conditions for response
functions and limit cycles in iDMRG" (arXiv:1804.09163), Sec. V.1 — the
item-1 ingredient flagged just above as unimplemented future work. The
paper's method time-evolves a finite window of tensors
around a local perturbation, with everything outside the window frozen
at the uniform ground state and capped by "the Hamiltonian terms outside
the window, projected onto the reduced D-dimensional Hilbert space of the
left/right block" — which turns out to be *exactly* what
`idmrg_ground_state`'s own growth loop already computes as `HL`/`HR`,
just discarded once converged. `idmrg.py` was extended (`IDMRGResult`'s
own `env_HL`/`env_HL_bra`/`env_HL_ket`/`env_HL_mpo` and mirrored `env_HR_*`
fields, plus `W_bulk`) to snapshot these — specifically, `HL`/`HR` as
they stood *entering* the last executed macro-iteration (captured via a
per-macro-iteration `env_window_boundary` snapshot, overwritten every
iteration so whatever remains at loop exit is the one consistent with the
cell the window tiles: the snapshot is taken *entering* the very micro-step
whose `theta` `_theta_cell` is built from, so that `theta`'s own two outer
legs literally are this snapshot's `HL_ket` and `HR_ket`) — no new
environment solve needed, only exposing what already exists.

`idmrg_window.py`'s `build_window(result, n_window)` tiles periodic repeats
of `IDMRGResult.cell_raw` (the window's MPS) and `W_bulk` (its MPO)
into an ordinary `mpscontainer.MPS`/`MPO` pair (`_tile_periodic`, fresh
Link Indices at every copy boundary to avoid the identity-collision
hazard `_relabel_pos`/`_project_channel` already warn about elsewhere in
this module), with the very first/last tensors' outer legs left as `env_
HL_ket`/`env_HL_mpo`/`env_HR_ket`/`env_HR_mpo` so they attach directly to
the environment caps. Environment extension *through* the window
deliberately reuses `idmrg.py`'s own explicit-Index `_extend_HL`/
`_extend_HR` (`_extend_through_left`/`_extend_through_right`), not
`dmrg.py`'s generic `_Chain`/`_link_at`-based `_extend_left`/
`_extend_right`: the latter infers a site's left/right Link purely by
looking for a same-Index neighbor *within the chain itself*, correct for
an ordinary finite chain (whose boundary sites truly have no further leg,
see `mpscontainer.py`'s own docstring) but wrong here, since the window's
own edge sites *do* carry one more leg each (connecting to `env_HL`/
`env_HR`, tensors living outside the `_Chain` object entirely) that
`_link_at` cannot see — confirmed directly: using the generic functions
silently mis-contracted the bra/ket legs at the window's own edge sites
(auto-contracting them together instead of leaving them properly
dangling for a fresh bra-side mint), since `_link_at`'s neighbor lookup
returns "no such leg" for a boundary site regardless of whether the
tensor itself actually has one.

**A confirmed, non-obvious normalization finding**: `window_total_energy`
(the capped window's total energy, via `_extend_through_left` then
closing against `env_HR`) is *not* simply `e0 * (site count)` — with both
`env_HL_ket` and `env_HR_ket` left as free/dangling legs (rather than
contracted against a specific boundary vector), `<window|window>` is not 1
(confirmed numerically against an independent Lanczos-Rayleigh-quotient
computation using the identical `env_HL`/`env_HR`/`W_pL`/`W_pR`, to machine
precision) — `window_total_
energy` divides by it. Even normalized, the *absolute* total still
carries a large, `n_window`-independent baseline from whatever
`env_HL`/`env_HR` themselves represent (every macro-iteration already
absorbed before the snapshot) — so `window_energy_density(result,
n_window)`, a finite difference between window sizes `n_window` and
`n_window+1` divided by the number of physical sites actually added
(mirroring `idmrg_ground_state`'s own
`density = (energy-prev_energy)/(2*n_uc)` diagnostic), is the well-posed
sanity check this module validates against, not `window_total_energy`
directly. Since 2026-12-23 the last tensor of the window carries the
Schmidt matrix $Y=\sqrt{\rho_R}$ of its right bond. The trace over the
right leg is then the weighting by the right fixed point, and the value is
the Rayleigh quotient of the state that is evolved.

**Three assumptions of exact left-canonicality, and why the window stopped
tiling `U_list`.** `window_total_energy` used to shortcut `<window|window>`
to `dim(env_HR_ket)`, which is what the chain collapses to when *every*
tiled tensor is an exact isometry. That held for `U_list` (svd()'s own `U`
factors) but not for `cell_raw`, whose second tensor
`S.V.lambda_o^{-1}` is an isometry only to ~1e-3 — and it failed
informatively, reporting an energy density *below* the true `e0`, which is
variationally impossible and is what identified the normalization rather
than the state as the culprit. `window_norm_squared` now contracts the
overlap in one pass, reproducing the shortcut to machine precision wherever
the shortcut was valid.

Two more places made the same assumption. `_close_array_chain` closed on
the left with a bare trace; `S(x=0,t=0)`, which must equal
`<Sz Sz> = 0.25` for spin-1/2, came out at -0.078. It now closes with the
transfer operator's own left fixed point at the chain's starting cell
position and calibrates against the same contraction with no operator
inserted, so a bare chain returns exactly 1. And `snapshot_correlator`/
`_padded_arrays` indexed bulk tensors by *sublattice* (`position % n_uc`);
they now index by *cell* position (`% n_cell`), while operator matrices are
still looked up by sublattice.

With all three fixed, `window_energy_density` reproduces `e0` to
1e-14..1e-9 tiling `cell_raw`, against 2.2e-4..9.5e-3 tiling `U_list` —
and the `U_list` error saturated in `n_window`, i.e. it was a genuine gauge
error rather than a window-size effect. One consequence: a window's tiling
unit is the *cell*, which is two unit cells when `n_uc=1`, so `n_window` is
rounded up to a whole number of cells and the realized size is reported
back as `IBCWindow.n_window` (`dynamical_correlator_td` takes its centre
from that, or the perturbation would sit off-centre). For `n_uc=2` nothing
changes. `build_window`'s old wraparound-dimension precondition is gone: it
existed because tiling `U_list` needed its two ends to agree, and the
cell's ends agree by construction. **A second, real bug this same finite-difference check caught**:
an earlier version compared window sizes `n_window` and `n_window+n_uc`
(not `n_window+1`) while still dividing by `n_uc` — `n_window` counts
*unit-cell copies*, so `+n_uc` copies adds `n_uc*n_uc` physical sites,
not `n_uc` — invisible for `n_uc=1` (where `n_uc*n_uc==n_uc`), but
confirmed directly to inflate every `n_uc=2` result by *exactly* a factor
of 2 for an easy, cleanly-converged test model (an exact ratio, not
convergence noise, which is what exposed it as a real off-by-`n_uc` bug
rather than an iDMRG convergence limitation).

**How `_close_array_chain` contracts, and what it caches** (2026-09
audit, findings #8, #32 and #9 — all three pure performance, none changing a
returned number). It used to build a running rank-4 transfer tensor,
growing it site by site with
`E = einsum('lLrR,rRsS->lLsS', E, step)`, and then immediately close that
`E` on both ends against the two fixed points. Composing is `O(n chi^6)`
(and, at numpy's default `optimize=False`, an unoptimized C loop rather
than BLAS); propagating the left cap through the chain one site at a time
instead — two `tensordot`s per site, the running object a `(chi,chi)`
matrix — computes the identical scalar in `O(n chi^3 d)`. That is
`_propagate_close`, the same re-association as
`idmrg._apply_site_transfer`'s. Head to head on identical random inputs
(10 sites, one BLAS thread, taskset-pinned): 24x at `chi=8`, 1303x at
`chi=16` and 8283x at `chi=24`, with the two scalars agreeing to
1.4e-15..2.7e-14.

Alongside it (finding #32), everything in that closure that does *not*
depend on the snapshot being measured — the tiled cell as plain arrays, both families
of transfer-matrix fixed points, and the ground-state calibration
denominators — now lives in an `_IWEnv` memoized on the `IDMRGResult`
(`_window_env`), instead of being rebuilt per call: two `chi^2 x chi^2`
eigenproblems, re-solved once per `x` value inside `snapshot_correlator`
and therefore once per `x` *per time step* inside
`dynamical_correlator_td`. `local_expectation` built a third copy of its
own and then discarded it unused (its `rho_R` came from `_window_cell`,
not from the environment it had just built). This is the same defect and the same fix
as `idmrg._CorrelatorEnv` on the static-observable path and
`mpscpp3`'s own `iw_build_cache` for the v3 window; the calibration
denominator is additionally memoized per `(p_left, p_right, nsites)`,
`p_right` belonging in that key because `snapshot_correlator` varies it
independently of `p_left`. Measured end to end through the public API on
a critical `n_uc=1` transverse-field chain at `gs_method="idmrg"`,
`maxm=maxdim=24`, `nt=4`, `n_window=10`, 9 `x`-values:
`td_dynamical_correlator` went **378 s → 0.73 s**, with `e0` agreeing to
1e-11 and the summed `|S(k,w)|` to 3e-6 (the residual being the iDMRG
solve's own run-to-run convergence, not the contraction). Its own
documented defaults are `nt=200`, `maxdim=60` (`docs/guide/infinite-dynamics.md`'s
`td_dynamical_correlator` entry) — fifty times the time steps and more
than twice the bond dimension of the run above — so what changed is
whether those defaults are usable at all, not how fast an already-cheap
call is.

One more in the same pass, in `idmrg_excitations._op_transfer_matrix`:
its `einsum(...).transpose(0,2,1,3)` returned a stride-permuted *view*,
and every consumer (`idmrg._apply_transfer`,
`_apply_transfer_from_left`) immediately does `E4.reshape(chi*chi,-1)`,
which numpy cannot do on a non-contiguous array without materializing a
full `chi^4` copy. These tensors are built once and applied thousands of
times inside `vumps.py`'s environment solves, so that copy was being paid
per iteration for an operator that never changes — cProfile attributed
41% of a `D=24` VUMPS ground-state solve to `ndarray.reshape` called from
exactly those two functions. One `np.ascontiguousarray` at construction
pays it once. It cannot change any arithmetic (the reshape was copying
into a contiguous buffer anyway), and it is the same mistake and the same
fix as `kernels.py`'s own note on the finite-chain matvec.

**Real-time evolution, shifted overlaps, and `S(k,ω)`**: `window_tdvp_step`
two-site-TDVP-evolves a capped window in place (mirroring `tdvp.py`'s own
`tdvp_step`), but `tdvp.py`'s own sweep functions cannot be reused
directly — they build each bond's local effective Hamiltonian and
environments via `mpsalgebra.py`'s `_link_at`, which finds a site's
left/right Link purely by looking for a same-Index *neighbor in the chain
itself*; correct for an ordinary finite chain (whose boundary sites truly
have no further leg) but wrong for a window, whose edge sites *do* carry
one more leg each (connecting to `env_HL`/`env_HR`, tensors outside the
chain object entirely) that `_link_at` cannot see — confirmed directly,
passing a window straight through `tdvp.py`'s own sweep functions
silently mis-contracts the bra/ket legs at the window's own edge sites.
`idmrg_window.py`'s own `_window_two_site_heff`/`_window_one_site_heff`
read a site's left/right Link directly off its own tensor instead (always
present for a window, unlike an ordinary chain's boundary), and
`_all_left_environments_window`/`_all_right_environments_window` build
environments via idmrg.py's own explicit-Index `_extend_HL`/`_extend_HR`.
`apply_local_operator`/`local_expectation` add the perturbation and
readout primitives; `local_expectation` needed its own real fix, distinct
from the TDVP one: a plain observable's own boundary weighting is *not*
symmetric between the window's two ends — the *right* boundary needs the
dominant right fixed point (`_all_right_fixed_points`), exactly like
`onsite_expectation`/`two_point_correlator` already rely on; an earlier
version used a bare
trace on both ends and produced a visibly non-uniform profile for a
converged, translation-invariant ground state that should read exactly
uniform everywhere.

**A real, previously-undiscovered bug and its fix (`eshift`)**:
`window.env_HL`/`env_HR` are, like `window_total_energy`'s own docstring
documents, *not* energy-baseline-subtracted — they carry a large,
`n_window`-independent additive constant left over from every
macro-iteration `idmrg_ground_state` already absorbed before the
environment snapshot was taken, which varies run to run with iDMRG's own
unseeded convergence path even for the *same*, equally-converged physical
ground state. Since this constant multiplies the identity on the window's
own local Hilbert space at every bond (a standard property of a
canonically consistent DMRG/TDVP environment — `<θ|Heff|θ>` reproduces
the *total* energy of the whole capped window+environment system
regardless of which bond `θ` sits at), TDVP-evolving under the unshifted
Heff produced a *global*, unphysical, run-dependent phase
`exp(-i*const*t)` — confirmed directly: for the identical physical model,
`window_total_energy` differing between -33 and -96 across otherwise-
equivalent iDMRG runs left the resulting `S(x,t)` trajectory essentially
uncorrelated between runs. The fix (`window_tdvp_step`'s `eshift`
parameter, subtracted from every local effective Hamiltonian before
exponentiating) is not a novel design choice — it restores consistency
with the rest of this codebase's own established real-time correlator
convention: an ordinary finite chain's `mpscpp3::quench_tdvp` already
computes `EGS=<wf0|H|wf0>` and evolves under `Hshift=H-EGS*Id` (never raw
`H`), and `edtk/timedependent.py::evolution_DC` (the ED reference) does
the same. `dynamical_correlator_td` passes `eshift=window_total_energy
(window_B)` (measured once, on the unperturbed ground window, before any
perturbation) into every `window_tdvp_step` call. Verified two ways: (1)
a dense-matrix exact cross-check — a 2-site window's own (env_HL, window,
env_HR) system is small enough to diagonalize directly, giving a literal
`exp(-i(H-EGS)t)` to compare `window_tdvp_step`'s own result against, no
approximation involved — matches to ~1e-6 (Krylov/SVD-truncation-limited,
not a real discrepancy); (2) two independent, well-converged iDMRG solves
of the same physical model now give closely-agreeing `S(x,t)`, not just a
coincidentally-agreeing `e0` (`tests/test_idmrg_window_free_fermion.py`).
The native ITensor v3 port (below) had the identical bug. It was fixed
there first with a post-hoc `exp(+i*eshift*t)` correction (ITensorTDVP's
own `tdvp()` is a vendored black box that cannot be wrapped at the source
like pyitensor's own matvec), and then, with the 2026-08-29 gauge fix,
replaced by the same vacuum normalization described below: once the
snapshot closes the window's boundary legs with transfer-matrix fixed
points rather than a bare trace, an `eshift` measured with those legs
*traced* is no longer the right constant to divide out.

`dynamical_correlator_td`/`snapshot_correlator` reconstruct
`S(x,t)=<ψ|A_x e^{-i(H-EGS)t}B_0|ψ>` for *every* `x` from a *single* window
evolution (the paper's own headline efficiency result), by inserting
operator `A` directly into the *bra* side of the overlap at the shifted
absolute position, padding whichever side's explicit tensor list falls
short with unevolved `cell_raw` copies (`_padded_arrays`) — valid because,
outside each window's own causal cone, its tensors already equal the
converged cell exactly. This is a simplification of the paper's own Eq. 7 to
`t1=0` (the naive Eq. 3 form) rather than the full two-branch trick
(evolving a *second* window backward by `t1` too, doubling the accessible
total time for the same TDVP cost) — `window_tdvp_step` already supports
backward evolution via a negative `dt`, so only the second branch and its
overlap bookkeeping are missing, a documented follow-up. `connected=True`
(the default) subtracts the disconnected background `<A><B>`
(`onsite_expectation`) — confirmed directly to matter: the *raw*
correlator approaches `<A><B>` (not 0) at large `|x|`, and summing that
non-decaying background over `x` with `e^{-ikx}` produces a spurious,
dominant `k=0` contribution with no discernible dispersion.
`dynamical_correlator_komega` does the spatial DFT
(`S(k,t)=Σ_x e^{-ikx}S(x,t)`), conjugates it (the finite TD route's
conjugate-at-return, which puts the lines at ω = +D_n; without it every
infinite-chain `S(k,ω)` was mirrored in ω until the 2026-09-24
second-pass audit, finding 8), then reuses `timedependent.py`'s own
`_fourier_transform_correlator` unchanged (it was explicitly factored out
for other time-domain submodes to reuse, see `tdz.py`'s own use of it),
so `delta` means the same Lorentzian-broadening thing here as in every
other dynamical-correlator submode in this codebase.

Validated: `S(x,t=0)` matches idmrg.py's own exact static
`two_point_correlator` to machine precision (1e-16) for every `x` tested
(`tests/test_idmrg_window.py`); `S(k,ω)` (with `connected=True`) shows a
clear, k-dependent peak instead of a featureless background; cross-checked
against `kpm_finite` (an independent approximation scheme: open-boundary
window + KPM, against this method's IBC window + TDVP) on the local
`Sx,Sx` spectrum of the transverse-field paramagnet `1.4 Sz + Sx Sx`,
whose single-magnon band [0.9, 1.9] is known: both put the line inside it
at positive frequency (TD +1.120 against KPM +1.060 in the example, 0.056
of the TD weight below zero; `tests/test_infinite_chain.py`,
`examples/idmrg/td_dynamical_correlator/main.py`). The check used to
compare `Sz,Sz` at r=1, KPM's disconnected elastic line against the TD
route's connected continuum, and passed only because `S(k,ω)` was
mirrored (2026-09-24 second-pass audit, finding 8). Also cross-checked at
`t>0` against an *exact* non-interacting reference: the XX spin chain
(`H=J*Σ(Sx_iSx_{i+1}+Sy_iSy_{i+1})`) maps exactly to free fermions under
Jordan-Wigner (`tests/_free_fermion_reference.py`), whose connected Sz-Sz
correlator has a closed form computable via one N×N diagonalization —
polynomial cost, so exact for N far beyond many-body ED's exponential
reach (`tests/test_idmrg_window_free_fermion.py`). The reference itself
is validated against exact ED to ~1e-12; a *dimerized* (SSH-like, still
exactly free-fermion) variant is used for the quantitative iDMRG
comparison since it opens a gap and converges far better than the
gapless uniform chain (state_overlap ~0.98-0.999 vs ~0.87-0.96 at the
same bond dimension) — this is the check that found the `eshift` bug
above.

**Fermionic operators (2026-08-29)**: a parity-odd pair on this path
needs the Jordan-Wigner string threaded on both sides, and did not have
it. `apply_local_operator` now dresses the ket with `F` on every window
site left of the perturbation *before* the evolution (so the string is
evolved along with it), `snapshot_correlator` dresses the bra the same
way up to its own measurement site, and at `t=0` the two strings cancel
down to the finite one between the endpoints of `two_point_correlator`
(`F²=Id`). The rest of the string is the parity $P_L$ of the frozen left
block. It does not cancel at `t>0`, since $P_L e^{-iHt}P_L=e^{-iP_LHP_Lt}$
and $P_LHP_L$ differs from $H$ in the terms that cross the left edge. So
since 2026-12-23 the perturbed branch evolves with the left environment
whose parity-odd MPO channels are negated (`_parity_conjugated_left_env`,
`Chain::idmrg_window_parity_env`). Before, the string stopped at the edge
and the fermionic Green function was off linearly in t, 3.4e-2 at `t=0.4`.
It is now 3e-8 on both backends (`maxm=20`, `n_window=6`).
`snapshot_correlator` also had a latent convention bug the same work
exposed: `_close_array_chain` conjugates the bra, so applying
`A` there computes `<ψ|A†…>`, not the documented `<ψ|A…>` — invisible for
every Hermitian name (only `Sz` appeared in the tests and examples),
exactly wrong for `C`/`Cdag`/`Sp`/`Sm`. It now applies the adjoint.

**Vacuum normalization (2026-08-29, all operators)**: `eshift`
(`window_total_energy`) is a Rayleigh quotient with the window's two
dangling boundary legs *traced*, while `snapshot_correlator` measures
with them closed by the transfer-matrix fixed points (identity on the
left, `rho` on the right — the closure `local_expectation`'s own
docstring derives). The two closings see different energies, so the
evolved branch carried a spurious factor relative to the un-evolved one:
measured on a dimerized spinless-fermion chain, the *unperturbed*
window's own `<ψ|ψ(t)>` stayed at arg = -0.0014 rad at t=0.4 through the
trace closure while rotating at 3.21 rad per unit time and growing to
|·| = 1.05 through the fixed-point one. `dynamical_correlator_td` now
evolves a second, unperturbed copy of the same window alongside and
divides every `S(x,t)` by its `<ψ|ψ(t)>`, which is exact for an
eigenstate (both branches carry the same `exp(-i(E0-eshift)t)`) and costs
one extra TDVP evolution. This was not a small correction: the residual
of the dimerized-XX free-fermion check dropped from ~0.07 — which the
test had attributed to iDMRG convergence quality — to ~1e-5, and the
fermionic Green-function check from 7.1e-1 to 4.2e-2. What was left there
was the parity of the left block (the paragraph above), not the size of the
window. Since 2026-12-23 the window carries $Y=\sqrt{\rho_R}$ of its right
bond on the last tensor and is centered on site 1 before a step. So
`eshift` is the energy of the evolved state, and the vacuum is stationary
up to the convergence of the iDMRG state. The vacuum branch is kept for
what the convergence and the truncation leave. A ket that ends at the
window edge is closed with $Y$ ($YY=\rho_R$). The tests are in
`tests/test_audit_2026_12_23_window.py`.
In a converged state the amplitude after $n$ steps is the $n$-th power of the
one after a step, so the Python kernels stop this branch after two steps where
these show it (`VACUUM_TOL`).

`Infinite_Many_Body_Chain.td_dynamical_correlator` (`infinitechain.py`)
wires this up as the public API, mirroring `kpm_finite`'s own docstring
conventions (`p_i` sublattice position, an `n_window` convergence
caveat), calling `gs_energy()` automatically like `vev`/`correlator`.

**Native ITensor v3 port (`Chain::td_dynamical_correlator_window`,
`mpscpp3/chain_session.h`)**: `itensor_version=3` is also supported now,
via a genuinely different (and simpler) implementation than the
pyitensor path above, made possible by a real ITensor v3 capability
pyitensor's own from-scratch tensor engine has no equivalent of: the
vendored ITensorTDVP library (`mpscpp3/TDVP/tdvp.h`) already ships an
overload taking explicit left/right boundary tensors —
`tdvp(psi,H,t,LH,RH,sweeps,args)`, backed by `LocalMPO(H,LH,RH,args)` —
so the C++ port needs no window-aware sweep/environment machinery of its
own at all: it tiles the converged unit cell's own per-sublattice ket
tensors and automaton MPO rows into an ordinary window MPS/MPO, then
hands `idmrg_ground_state`'s own converged `HL`/`HR` straight to that
existing overload as `LH`/`RH`. `idmrg_ground_state` was extended to
snapshot `HL`/`HR` (and the per-sublattice ket tensors) as private
`Chain` state — mirroring pyitensor's own `IDMRGResult` snapshot, but
kept off the public `idmrg_ground_state()` pybind11 binding so its
existing 3-value return stays unchanged; `td_dynamical_correlator_window`
requires `idmrg_ground_state` to have been run first on the same `Chain`
(`infinitechain.py` keeps that `Chain` instance alive across calls in
`self._session3` for exactly this reason). One genuine bookkeeping
adaptation was needed: `idmrg_extend_HL`/`HR`'s own "bra" leg convention
(minted via `sim()`, an independent Index unrelated to the "ket" leg) is
not what `LocalMPO::makeL`/`makeR`'s own `dag(prime(psi))` convention
expects (a boundary tensor's bra leg being literally `prime()` of its own
ket leg) — a one-time `replaceInds` relabeling reconciles the two.
**Gauge (fixed 2026-08-29)**: this port originally tiled `idmrg_U_`, the
raw per-micro-step iDMRG factors, in both `idmrg_build_window` and
`idmrg_window_snapshot_correlator`'s own bra — not the gauge-consistent
unit cell that `idmrg_onsite_expectation`/`idmrg_two_point_correlator`
were moved onto for exactly this reason, and that `idmrg_window.py`'s own
`_window_cell` uses on the Python side. That failed the exact
`S(x,t=0) == two_point_correlator` identity by up to 1.7e-1 on a plain
spin chain, with no fermions involved; `x=0` stayed exact and the error
grew with `|x|`, the signature of a bond-basis mismatch, on a model whose
energy density the two backends agreed on to 6.7e-11 — which is why an
energy-only comparison never noticed. Both now tile the *raw* (not
re-gauged) cell, kept as `idmrg_cell_raw_`: only there are the two outer
legs still literally `idmrg_HL_ket_`/`idmrg_HR_ket_`, so the cell attaches
to the window's environment caps with no assumption at all — the same
choice, for the same reason, as `IDMRGResult.cell_raw` on the Python side.
Because the raw cell is not exactly left-canonical, the snapshot's
closures moved with it: a bare left trace became the cell's own left
transfer fixed point, and the result is divided by the same contraction
run over the ground state, so an operator-free chain returns exactly 1
(`iw_build_cache`, `idmrg_close_array_chain`).

Two further bugs surfaced in the same pass. First, that closure change
invalidated this backend's `exp(+i*eshift*t)` phase correction: `eshift`
is measured with the window's dangling boundary legs *traced*, and the
two closings genuinely see different energies, so `S(x,t)` came out exact
at `t=0` and drifted linearly after it (5.2e-2 by `t=0.15`). v3 now
co-evolves an unperturbed vacuum window and divides by its
`<psi|psi(t)>`, measured through the identical contraction — the same
exact construction `dynamical_correlator_td` uses, which needs no energy
measurement at all, so the whole `eshift` machinery is gone. Second, a
latent index-stride bug in `idmrg_close_array_chain`'s own chain
composition indexed the bra's left axis with the bra's *right* extent:
silent for as long as every tiled tensor was square, and wrong the moment
it is not — a dimerized spinless chain at `maxm=20` converges to a
(18,20)/(20,18) cell, where it put `S(x,0)` at 0.83 against an exact 0.51
for every operator. See `tests/test_idmrg_window_fermionic.py` (the t=0
identity and the free-fermion Green function, both on v3),
`tests/test_idmrg_window_v3.py`, and
`examples/idmrg/td_dynamical_correlator_python_VS_v3/main.py`, now an
agreement check again — and evaluated at every `x`, not just at `x=0`,
which is the one point a gauge error cannot touch and the reason the old
form of that example missed this for so long.

The window's own static overlap/measurement machinery (`S(x,t)` itself,
closed by the converged unit cell's own left and right dominant
transfer-matrix fixed points and calibrated against the operator-free
contraction, mirroring
`idmrg_window.py`'s own `_close_array_chain`/`_all_right_fixed_points`)
is, by contrast, implemented with plain dense arrays extracted from
ITensor tensors rather than ITensor's own Index-based auto-contraction —
for the same reason pyitensor's own version is: the window's
TDVP-evolved ket tensors have their own, freely SVD-re-minted internal
bond Indices with no shared identity to the statically-tiled bra tensors
used for measurement, so only their *dimensions* (not Index identity)
are guaranteed to align.

Scope differences versus the `"python"` backend: `x_values` may not
extend beyond the window's own explicit range (no beyond-window padding
is implemented — increase `n_window` instead); and, independently,
`itensor_version=3`'s own `idmrg_ground_state` has a known,
pre-existing divergence bug for Hamiltonians carrying an onsite ("field")
term, unrelated to this feature but inherited by it. See
`docs/guide/infinite-chains.md`'s own iDMRG section for the user-facing version.

### 4.2 Operator representation: `MultiOperator`

Hamiltonians and observables are built as `MultiOperator` objects
(`multioperator.py`) — sums of products of named single-site operators,
e.g. `Sx[i]*Sx[j]`. This is a backend-agnostic intermediate
representation: the *same* `MultiOperator` is later either

- converted into a plain list of `(coefficient, [(opname, site), ...])`
  terms and written directly into an ITensor `AutoMPO`/`HTerm` by the
  C++/pyitensor DMRG backends, or
- converted into a sparse matrix via `multioperator.MO2matrix` for the ED
  backend (`edtk/edchain.py`).

`multioperatortk/` holds the supporting machinery: Jordan-Wigner string
threading for fermionic operators, static/long-range operator
construction, and the canonical form described in the next section.
Spinless fermionic
operators (`C`/`Cdag`, one fermionic mode per site, `Fermionic_Chain`/
`Spinful_Fermionic_Chain`'s interleaved sites) are threaded by
`jordanwigner.py`; flavor-resolved operators on a native spinful site
(`Cup`/`Cdn`/`Cdagup`/`Cdagdn`, two fermionic modes per site,
`Spinful_Fermionic_Chain_Native`) are threaded by the separate
`jordanwigner_spinful.py` instead, dispatched by operator name in
`multioperator.jordan_wigner()`. The two never mix within one term (the
operator name sets are disjoint), and `jordanwigner_spinful.py` always
uses the generic per-factor dressing recipe (no separate optimized
2-/4-point path the way `jordanwigner.py` has for plain `C`/`Cdag`),
since that recipe is already exact for an arbitrary product/order of
factors — see its module docstring.

### 4.2a Canonical form, and what it proves

A term is a coefficient times an ordered product of named single-site
operators, and nothing in `multioperator.py` knows that two terms
spelling the same product in a different factor order are the same
operator: terms are collected and cancelled by their literal spelling.
`multioperatortk/canonical.py` is what closes that gap. It rewrites
every term into one canonical spelling, factors sorted by site with a
stable sort, so factors sharing a site keep the order they were written
in, the coefficient picking up a minus sign for every pair of fermionic
factors the sort exchanges, and identity factors dropped, after which
terms that are equal have equal signatures and are collected in a dict.
`MultiOperator.simplify()` returns exactly that, and `is_zero()`,
`is_hermitian()` and `is_antihermitian()` are read off it.

This replaced a sympy round trip (`sympymultioperator.py`, deleted with
it, which is what took sympy out of the package's dependencies), which
mapped each factor to a non-commutative `Symbol` and so carried no
algebra beyond "these do not
commute": it collected terms already spelled identically and nothing
else. Measured on an n=20 spin-1/2 chain, `MultiOperator.is_hermitian()`
took 0.834 s to report `False` for an ordinary
`Sx[i]Sx[j]+Sy[i]Sy[j]+Sz[i]Sz[j]` Heisenberg Hamiltonian, which is the
false negative `mpsalgebra.exponential` and `infinitechain.
set_hamiltonian` both carry a comment about. The same chain is now
proven Hermitian in 0.5 ms, and n=40 in 0.9 ms.

What matters before using it is that the rewrite is exact and therefore
the proof is one-sided. An empty canonical form of `H - H^dagger` means
`H` is Hermitian, full stop, and no numerical witness is needed. The
converse does not hold, because two spellings can be the same operator
for reasons a `MultiOperator` cannot see:

- same-site identities, `Sx Sx = 1/4` on a spin-1/2 site, `N N = N`, and
  every other product rule that depends on the local Hilbert space the
  chain was built with;
- aliases between names, `Sp = Sx + i Sy`, or `Sz = (Nup-Ndn)/2` on a
  spinful fermionic site, so one factor is already a sum of others;
- the order of two factors sharing a site, which the sort only
  canonicalizes when both of them are diagonal (`canonical.py`'s
  `_DIAGONAL`), since same-site operators do not commute in general and
  `get_dagger()` reverses their order. `Nup[i]*Ndn[i]`, the Hubbard U
  term, is diagonal and so is proven, and `Sx[i]*Sz[i]` is deliberately
  left spelled as written;
- the order of a pre-Jordan-Wigner `C`-type factor and a bare local
  `A`-type one (`canonical.py`'s `_LOCAL_LADDER`: `A`, `Adag`, `Aup`,
  `Adagup`, `Adn`, `Adagdn`), whose exchange is not a parity at all: with
  `C_j = F_0...F_{j-1} A_j`, `A_i` anticommutes with `C_j` for `j>i` and
  commutes with it for `j<i`, so the sign depends on which of the two
  sits on the lower site, and a term naming both kinds is not reordered
  at all. `C0*A1 - A1*C0` is exactly zero and is not proven zero.

The first three need the site type, which lives on the chain and not on
the operator, and the fourth the string convention of the Jordan-Wigner
transform, which the infinite-chain path does not use. So `True` means proven and `False` means not proven, and
`Many_Body_Chain.is_hermitian()` (`mpsalgebra.is_hermitian`) consumes
it in exactly that spirit: it takes the proof when it lands, which is
what happens for every ordinary Hamiltonian, and falls back to its
random-witness probe otherwise. The gain there is correctness rather
than speed, the probe having already been made cheap by building its
witness at a small fixed bond dimension: measured on a Heisenberg chain,
the probe costs 0.010 s to 0.018 s on `itensor_version=3` and 0.041 s to
0.130 s on `"python"` for n=16 to n=40, against 0.4 ms to 0.9 ms for the
proof.

Both halves decide on $A/\max|c|$, $c$ the raw coefficients, and the probe
compares $\lVert(A-A^\dagger)w\rVert^2$ against a roundoff-level $10^{-20}$:
for a Hermitian $A$ the MPO of $A-A^\dagger$ cancels exactly in floating
point, so the probe reads exactly 0 there and the tolerance only has to sit
above roundoff. Until the 2026-09-24 third pass it compared the unnormalized
norm against an absolute $10^{-4}$, so the verdict depended on the units the
operator was written in and an anti-Hermitian part below about $10^{-2}$ was
called Hermitian (finding 12). The ED side decides on one relative test,
`algebra.is_hermitian`, $\lVert h-h^\dagger\rVert_F\le10^{-10}
\lVert h\rVert_F$, which `algebra.ishermitian` now calls too (the two were an
absolute $10^{-8}$ on $\lVert h-h^\dagger\rVert_F^2$ and an absolute
$10^{-6}$ on the largest entry, and disagreed with each other), and an ED
`State`'s `MBO`, the `EDchain`, answers `is_hermitian` exactly on the
operator's matrix, which is what `disentangle_manifold` asks of it (finding
18).

The canonical form's own near-zero test is relative since the 2026-09-25
pass: a summed coefficient is dropped at or below $10^{-12}$ times the larger
of $\max|c|$ and the sum of the $|c|$ collected into that signature, the
second being what the rounding dust of a long accumulation scales with
(2000 copies of one term minus their adjoints leave $2.1\times10^{-12}$ of
$\max|c|$ but $1.1\times10^{-15}$ of their own sum), and taking the scale
from the sums themselves would keep everything in $H-H^\dagger$ of a
Hermitian $H$. `multioperator._filter_small`, which every consumption point
(`write()`, `to_terms()`, `MO2matrix`) goes through, drops a term at or
below $10^{-12}$ of the largest coefficient of its own list, so exact zeros
such as the `0*identity()` placeholder always go. So the division by
$\max|c|$ is needed only by the probe, whose $10^{-20}$ is absolute. An
anti-Hermitian part between about $10^{-10}$ and $10^{-8}$ of the largest
coefficient, which the absolute $10^{-8}$ used to drop inside the proof, now
reaches the probe and is called non-Hermitian, so `gs_energy()` sends such a
Hamiltonian to NH-DMRG (the first-order decay rate $g\langle S^z_0\rangle$
comes out on every backend, where it was exactly 0); between $10^{-12}$ and
about $10^{-10}$ the proof says not proven and the probe still says
Hermitian.

Only the operator names dmrgpy itself builds are canonicalized, listed
in `canonical.py`'s `_PARITY` table together with their grading. A term
naming anything else, a parafermionic `Sig`/`Tau`, which reorders with a
Z_n phase rather than a sign, or a name a caller invented, is left
spelled exactly as it was written and only ever collects with a term
spelled the same way. Nothing is reordered on a grading the table cannot
check, and since `get_dagger()` also leaves an unrecognized name
untouched, such an operator would cancel against its own "dagger": the
Hermiticity proof refuses outright when any name is off the table. A
term mixing `C`-type and `A`-type names is treated the same way, left as
written and collected only with its own spelling, which is the fix for
the 2026-09-24 audit's finding 1 (`docs/audit_2026_09_24_hole_hunt.md`):
the `A`-type names used to be graded even against the `C`-type ones, so
a mixed term was sorted with the wrong sign, and an exactly
anti-Hermitian operator was proven Hermitian and one of norm 4 proven
zero. The `A`-type names keep parity 0, since they are also the boson
ladder operators of `Bosonic_Chain`/`SpinBoson_Chain` and the boson and
Jordan-Wigner-transformed proofs need them even, and no dmrgpy chain
class puts a `C`-type name next to a boson ladder operator, so no
ordinary Hamiltonian lost its proof. The adjoint side carries one more
piece of information than a renaming: `get_dagger()` multiplies the
conjugated coefficient by a phase for a name whose adjoint is a
multiple of itself (`multioperator._dagger_phase`, so far only
`ISy -> -ISy`, since `ISy` is `i*Sy`), once per occurrence, so daggering
twice gives the operator back and a term without such a name comes out
byte-identical (finding 2 of the same record, where `ISy` passed through
unchanged and every correlator with it in the first operator came out
exactly minus itself). `ISy` stays off `_PARITY`, so the proof refuses
it and the chain's random-witness probe, which now sees the phase,
answers instead: `sc.is_hermitian(ISy)` is `False` and
`sc.is_hermitian(1j*ISy)` is `True`.

### 4.3 Backend dispatch

`mode.py` decides, per call, whether a calculation runs via DMRG or ED
(the `get_mode`/`run` functions): DMRG unless `self.mode` forces ED, or
unless `self.itensor_version` is `2` or `3` and the corresponding
compiled pybind11 extension isn't available (`cppext.available(version)`)
— in which case DMRGPY silently falls back to ED.
`itensor_version="python"` never falls back *this* way, since it has no
compiled-extension precondition at all; it does fall back below two
sites, its two-site DMRG having no update to make on a one-site chain.
`"julia_live"` takes the same fallback below two sites, since
ITensorMPS's `dmrg()` refuses a one-site chain with a `JuliaError`
(`mode.resolve_mode`), `gs_energy_generalized` included, also for a
non-Hermitian $H$ since 2026-12-26.
Most public `Many_Body_Chain` methods accept `mode="DMRG"|"ED"` so
results can be cross-validated between the two solver families.

| `itensor_version` | Engine | Requires | Fallback |
|---|---|---|---|
| `2` | ITensor v2, in-process C++ (`mpscpp2`) | compiled pybind11 extension | ED |
| `3` (default *when compiled*) | ITensor v3, in-process C++ (`mpscpp3`) | compiled pybind11 extension | ED |
| `"python"` (default otherwise) | pure-Python `pyitensor/` | NumPy/SciPy only | ED below 2 sites |
| `"julia_live"` | live in-process Julia session (`mpsjulialive/`), ITensors.jl | `juliacall`/PythonCall.jl (self-provisions Julia) | ED below 2 sites; otherwise none (feature-by-feature; a missing method raises `NotImplementedError` naming the backends that have it) |

Regardless of `itensor_version`, if `self.mode` is forced to `"ED"`, or
the requested backend isn't available, calculations run through
`edtk/edchain.py` (`EDchain`): dense/sparse operators built directly in
Python/NumPy/SciPy (`pyfermion/`, `pyspin/`, `pyboson/`, `pyzn/` provide
per-statistics many-body operator construction; `edtk/one2many.py`
promotes single-site operators to the full Hilbert space), diagonalized
with `scipy.sparse.linalg`.

**Which backend a chain gets when its caller names none** is a separate
decision from all of the above, taken once at construction time rather
than per call: `Many_Body_Chain.__init__` takes `itensor_version=None`
("pick one for me") and resolves it through `cppext.default_backend()`,
which returns `DEFAULT_ITENSOR_VERSION` when that extension is compiled
and `"python"` when it is not.

That fallback is what makes `pip install dmrgpy` usable. The wheel ships
no C++ at all (§1), so every default-backend chain in a pip install used
to reach the extension-not-compiled branch above and run **exact
diagonalization** — meaning a script written against the compiled backend
kept running and silently changed algorithm, to one that cannot reach the
sizes an MPS solver exists for. `pyitensor` implements the same `Chain`
API with no compiler, pybind11 or BLAS requirement, so it is the correct
answer there.

Only the *implicit* choice moved. An explicit `itensor_version=3` on a
machine with no extension still falls back to ED, because a caller who
named a version asked for that backend specifically and silently
rerouting them to a different DMRG engine would be the worse surprise;
and `mode="ED"` remains exactly what it always was, a deliberate choice
and the cross-check the whole test suite is built on. See
`tests/test_default_backend_without_cpp.py`.

`get_mode()` is a two-step decision, and the split is deliberate.
`resolve_mode()` picks the solver on the availability grounds above
alone; only then does `get_mode()` check that answer against the chain's
conserved sector, if it has one. Written the other way round — the sector
guard first, as it originally was — the guard had to *predict* which
solver would answer, and it predicted wrong in both directions: it
refused ED outright (which now targets a sector perfectly well, §4.3a)
and it refused the extension-missing and `n<3` fallbacks (which land on
ED, i.e. on the one solver that can still answer correctly). This is
§4.10's pattern exactly: a precondition placed ahead of the branch that
qualifies it.

**Which mode wins, the chain's or the call's.** After the automatic
fallbacks, `resolve_mode()` returns `"ED"` when the chain's `self.mode` is
`"ED"`, and the call's own `mode=` otherwise. The asymmetry is deliberate:
every reader defaults to `mode="DMRG"`, so a call cannot tell an explicit
`"DMRG"` from the default, and a chain's `"DMRG"` carries nothing the call
lacks, so a chain whose mode is `"DMRG"` behaves exactly as one whose mode
is `None`. Until the 2026-09-25b pass the chain's mode was returned ahead
of the call in both directions, so a chain set to `"DMRG"` answered the ED
cross-check `gs_energy(mode="ED")` by DMRG ($-3.6734578613$ against the
exact $-3.7040879103$ on an 8-site chain at `maxm=2`), and
`get_correlation_matrix(T>0)`, which is ED only, came back up to 0.149 off
the Fermi function (2026-09-25b record, finding 3). `Thermal_Spin_Chain`
now defaults to `mode=None` for the same reason; `check_settings` still
admits `mode="DMRG"`, since a constructor keyword is the assignment it
names.

**Switching an existing chain's backend is atomic.** `setup_cpp(version)`,
`setup_python()` and `setup_julia()` are now one helper,
`Many_Body_Chain._switch_backend(version)`. All three used to assign
`self.itensor_version` and only then call `initialize()`, which leaves
the chain *half-switched* if `initialize()` raises: the new
`itensor_version` alongside the previous backend's `self._session`.
Everything keying on the session kept working off the stale one
(`gs_energy(mode="DMRG")` still answered correctly) while everything
keying on `itensor_version` diverged from it — `tevol_method`'s "TDVP
only on `itensor_version==3`", and `__deepcopy__`'s
`cppext.get_backend(self.itensor_version).Chain(...)`, which would mint a
session of the version the switch never actually reached. `initialize()`
can raise in two ways, and they fail at *different points*, which is why
all three fields are snapshotted rather than just the version:
`Bosonic_Chain.initialize()` refuses `itensor_version=2` for any local
boson dimension other than 4 before anything at all is built, while
`sites.py::initialize` assigns `self._session` and only *then* applies
the conserved sector, which refuses a backend with no quantum numbers —
so in that second case the session has already been replaced when the
raise happens. On a failed switch `itensor_version`, `_session` and
`_sector_on_session` are all restored and the cached ground state is
**not** discarded (`_reset_dmrg_state()` is deferred until the switch has
actually succeeded): a chain left on its old backend still holds a valid
wavefunction for it.

#### 4.3a Conserved sectors on the ED backend

ED is the third implementation of `Many_Body_Chain.set_conserved_sector`,
alongside `mpscpp3`'s block-sparse QN tensors (§4.4) and `pyitensor`'s
charge grading plus penalty (§4.5), and it is the simplest: a conserved
charge is diagonal in the ED product basis, so a sector is a *set of
basis states* and confining a calculation to it is taking a submatrix.
This is the same construction the sector tests have always used as their
independent reference (`ed_sector_energy`), promoted to a supported path.

Three pieces:

- **The charge operators come from the chain, as `MultiOperator`s.**
  `Many_Body_Chain.get_sector_charge_operators()` returns
  `{name: MultiOperator}` — `{"Nf": sum(self.N)}` for spinless fermions,
  `{"Sz": 2*sum(self.Sz)}` for spin chains (the factor of two is what
  puts `Sz` in ITensor's integer $2S^z$ units, the same units every other
  backend takes), `Nf`/`Sz` for both spinful chains, `{"Nb": sum(self.N)}`
  for bosons, and it raises for parafermions, which have no charge that adds
  up as an integer. The charges that are conserved modulo n only come from
  `get_modular_charge_operators()`, see below. Deriving the charges from the
  chain's own operators rather than from a per-ED-class hook is what keeps
  the two spinful chains — with quite different mode layouts — from each
  needing a special case.
- **The product basis, digit by digit.** An ED basis state is a list of
  local digits, one per site, at the full-space index
  sum_s digit_s*stride_s (`EDchain.digit_strides`: the Kronecker order
  by default, the first site running fastest on the spin chain and on
  `MBFermion`, where level k is bit k). Every ED class with a sector
  (`pychain/build.py`'s `Spin_chain`, `MBFermion`, `BosonChain`,
  `MixedSpinFermionED`) describes each single-site name by
  `local_operator(name, i)`: a sum of tensor products of small matrices
  on the digits. A fermion operator carries its Jordan-Wigner string as
  `diag(1,-1)` on the digits it runs over, so `C_i` on `MBFermion` is
  `F_0...F_{i-1} a_i` and on the mixed chain the string skips the spin
  sites. A product of names is then one d x d matrix per digit, the
  product in operator order of what each factor puts there, so the
  strings of `C^dag_i C_j` cancel below min(i,j) by themselves.
- **`EDchain.set_conserved_sector(qns, charges)`** reads each charge as a
  sum of single-site diagonal terms (`sectorbuild.local_charge`) and
  enumerates the states of the sector site by site
  (`sectorbuild.sector_states`): the partial codes each suffix of sites
  reaches are counted first, which gives the dimension before any state
  is listed (and refuses a sector above the class's cap `_maxdim`), and
  a partial state is kept only when the charge left can still be placed
  by the sites that remain, so the work and the memory are the sector
  dimension times the number of sites. The sector is
  `self._sector_cols`, the sorted full-space indices of its states, and
  the position of a state is a binary search. A charge that is not of
  that form, or `direct_sector_build=False`, takes the full-space route:
  the charge assembled and read by `_diagonal_of`. An empty sector
  raises rather than producing a chain every later call would fail in.
- **`EDchain.operator_matrix(MO)`** is the one route by which a
  `MultiOperator` becomes a matrix: `get_operator(MultiOperator)`,
  `MO2matrix`, the overrides of the spin, fermion and mixed ED classes,
  `MBFermion.get_hamiltonian` and `MBFermion.get_correlator`. In a
  sector it calls `sectorbuild.sector_matrix`, which applies every term
  to the sector's states by digit arithmetic, so a term costs the sector
  dimension times the entries of its local matrices and nothing of the
  size of the full space is formed. On the full space the matrix is built
  by `sectorbuild.full_matrix`. The terms on the same digits are summed
  into one local matrix, which is placed by index arithmetic, and a long
  Jordan-Wigner string is one sign per basis state. The first
  `<GS|O|GS>` of an `EDOperator` forms no matrix
  (`sectorbuild.expectation`): the state is reshaped to the digits of the
  term times the rest. The second read builds the matrix, and in a sector it
  is always built. A name with no local
  description (an `EDOperator`, a name only the full space knows) sends the
  operator to the full space, where it is the product of the full-space
  matrices, and then through `sector_restrict(A)`. The full-space
  single-site matrices are built on first read only, under the cap of the
  class
  (300000 states for spins, 2^20 for `MBFermion` and the mixed chain,
  10000 for bosons), so a chain in a sector never builds them and its cap
  is on the sector, with the one limit that the full space must have
  fewer than 2^62 states for a 64-bit index (`check_index_range`):
  a 30-site chain with a full space of 2^30 states solves its two-fermion
  or one-magnon sector exactly. The module switch
  `edchain.direct_sector_build` sends everything back to the full-space
  route for a test to compare.

**A charge modulo n.** With pairing H conserves the parity of the fermions
only, and a parafermion chain only its clock charge modulo Z.
`get_modular_charge_operators()` returns `{"Pf": (2, Nf)}` for every chain
with a fermion number and `{"T": (Z, sum(N))}` for the parafermions, the
parity `Ps` of the steps of the spins and of the up electrons for every chain
with `Sz`, and the parity `Pb` of the excitations for a chain with bosons. It
stays apart from the additive list so that a reader of the latter never adds
such a charge as an integer. The number of excitations `Nexc` of a chain of
spins and bosons adds up, so it is in the additive list, but it is asked for by
name too: `charge.offered_qn_names` leaves it out, since `Nb` and `Sz` fix it.
A sector holds any number of these charges next to the additive ones (four in
all on v3, the size of a QN), with a target in 0,...,n-1.
`charge.without_fixed` drops a charge that the others fix on every state, as
`Nf` does with `Pf`, and raises ValueError when they disagree. It decides by
the integer lattice of the charge differences of the site states. The three
implementations:

- On ED the charge table is the additive one, and `sector_states` lists the
  union of the additive sectors q, q+n, q+2n, ...
- On `"python"` the site types hold the table `_MODQN` beside `_QN`, and
  every sum of charges goes through `siteset.wrap`. In `Grading` the charge
  modulo n is the last digit of the packed integer key, so that keys add
  modulo `Grading.key_mod`, and the block route (`qndmrg.py`) takes that
  number as the `mod` of its layouts. With several such charges `key_mod` is
  a `siteset.KeyModulus`, which reduces every digit in `key % key_mod`. The penalty is lambda (1-P), P the
  projector (1/n) sum_j exp(2 pi i j (Q-q)/n), an MPO of bond n. A state in
  another sector costs lambda, as one unit away of an additive charge does.
  `extra_charge` compares the lattice of the moves of H with the kernel of
  the charge modulo n, so an H that conserves Nf inside a `Pf` sector is
  known to hold a further charge.
- On v3 the site indices carry `QN({"Pf",q,-2})`, the label and the
  fermionic flag of ITensor's own fermion and electron sites, and
  `QN({"T",q,n})`. A sector with `Ps`, `Nexc`, or `Pb` next to another charge
  takes `named_index()` of `get_sites.h`, one block per run of site states
  with equal charges, from the table `site_charge()`. ITensor reduces the sums itself. Only the choice of the
  start states (`sector_state_plan`, `sector_uniform_arrangements`) adds
  charges as integers, and takes them modulo n.

`multioperatortk/charge.py` reduces the charges of operators the same way, so
C and Cdag carry the same charge 1 of `Pf`. A new reader adds charges with
`charge.shifted` or `siteset.wrap`.
On `julia_live`, `sector.py` passes the charge of every basis state
(`SiteX.state_charge`) and the moduli to `get_sites_qn`, which builds the QN
indices of any charge from them. v2 raises NotImplementedError. Pinned by
`tests/test_holes_2026_12_26_sector.py`,
`tests/test_holes_2026_12_27_sector.py` and `tests/test_holes_2026_12_27_julia.py`.

The direct build *refuses* an operator that does not commute with the
charge. The check is not term by term: `Sx[i]*Sx[j]` alone changes Sz and
only its sum with `Sy[i]*Sy[j]` conserves it, so the entries that leave the
sector are summed over all terms first, and refused above the relative
threshold of `sector_nonconserving` (an exactly cancelling $S^+S^+$/$S^-S^-$
pair leaves rounding dust). It is checked in two directions: A on the
sector's columns must stay in the sector, and A^dagger on them too, which
is A not entering the sector's rows from outside; `C` in `Nf=0` and `S+`
in the fully polarized sector are caught only by the second. The second
pass is skipped when `MultiOperator.is_hermitian()` proves A Hermitian,
since its leaks are then the conjugates of the first. The old
`sector_restrict` checks the whole full space instead, so an operator that
changes a charge only between states outside the sector is refused there
and is zero, and accepted, in the direct build. Refusing rather than
projecting matters: $PAP$ is exact for a static expectation value but
identically *zero* for a charge-changing operator, so a dynamical
correlator of `C` or `S+` inside a fixed-charge sector would come back as
a clean, wrong zero. That also matches what the DMRG backends do with a
flux-violating operator, so the same script behaves the same way on all
three.

Two asymmetries against the DMRG backends, both deliberate:

- **`promote_to_dense()`/`promote_mps()` stay DMRG-only.** They exist
  because a sector re-solve is expensive on a DMRG backend; in ED it is
  not, so clearing the sector and re-solving is the whole answer. The
  promotion drops the ED object, which carries the sector it was built
  with, so `mode="ED"` answers in the full space afterwards.
- **One quantity alone on a chain with two kinds of sites**
  (`Nb` or `Sz` on `SpinBoson_Chain`, `Nf` on `Mixed_Spin_Fermion_Chain`)
  works on every backend with sectors. The other sites take the charge zero.

**Sz on spinless modes.** `Spinful_Fermionic_Chain` stores orbital i as the
spinless modes 2i (up) and 2i+1 (down), whose site type (code 0) carries only
`Nf`. `Many_Body_Chain._site_spins()` gives one spin label per site, +1, -1 or
0, and None on every other chain. When a sector fixes `Sz`,
`_apply_conserved_sector` hands the labels to the session
(`set_conserved_sector(qns, spins)`), and the occupied state of a labelled
mode then carries Sz=+1 or -1 next to Nf=1: `SiteX(..., spins=)` on
`"python"`, `labelled_fermion_site()` of `mpscpp3/get_sites.h` on v3, and the
`conserve_sz="Up"`/`"Dn"` of ITensors' `"Fermion"` site on `julia_live`. The
type codes, the operators and the dense sites do not change, and without
`Sz` in the request no label is sent, so a dense solve and a sector of `Nf`
alone are the same to the bit. Four rules follow:

- Every other charge table of the chain reads the labels too
  (`charge.chain_sites`, `charge.offered_qn_names`, `mpsinterop._graded`,
  `V3Sweep`, `excited.sector_dimension`). `SiteX` raises when no site
  carries a requested quantity. Without that, a site set built from the
  codes alone would be graded by Nf only and look right at Sz=0.
- The shuffled product states of a start permute sites of one type code and
  one label, since an up and a down mode exchanged change Sz.
- Every hopping of such a chain skips a site, and a charge that is missing
  on two neighboring bonds opens only through H|psi> mixed into the density
  matrix. v3 takes at least the noise 1e-4 in the first half of the sweeps
  there (`Chain::open_spin_charges`), `julia_live` the same at the full
  `maxm` from the first sweep (`mpsjulialive/sector.py::fresh_noise`), and `"python"` mixes it in the block
  route (§4.5, `qndmrg._mixed_split`).
- At fixed `Nf` alone the S^z of a Hubbard chain is a charge the sector does
  not fix, so `qndmrg.extra_charge` keeps the dense route of `"python"`. With
  `Sz` fixed too, the block-sparse route runs.

The four-point tensor and the correlation matrix have entries that change
Sz, and in a state of the sector those are zero. The sweeps compute them as
such, and the routes with one operator per entry take
`charge.conserving_part` of each product, on every spinful chain and on ED.

Regression coverage: `tests/test_sector_conservation_ed.py` (sector
energies against an independent full-space-then-restrict reference, ED
against `itensor_version=3` sector by sector, both spinful chains,
bosons, and the enforcement errors),
`tests/test_interleaved_sz_sector.py` (Sz on the spinless modes, on both
backends) and `tests/test_ed_sector_direct_build.py` (the direct build against
the sliced full-space matrices on every ED class, the refusals in both
directions, and a 30-site sector against free fermions and one magnon).

Above `algebra.maxsize` (2000) that diagonalization is iterative, and
`algebra.lowest_states` does **not** hand the Hermitian case to a single
`eigsh` call. A plain `eigsh(h,k=n)` silently loses members of a degenerate
level — it stops once the Ritz pairs it holds have converged, which one copy
of a degenerate eigenvalue already satisfies — so the ED path, the very one
used to judge whether a DMRG result is right, returned 1 of 4, 3 of 8 and 4
of 13 ground-level copies on a ferromagnetic spin-1/2 chain at dim 4096.
`algebra._deflated_lowest_hermitian` instead takes all the converged pairs of
one round and then proves the list: the n-1 lowest states are deflated and
the lowest level of the rest is solved for. It is the n-th level, or a
missing one, which is added, and the proof runs again. Each round solves for
the lowest eigenvalues of `P h P + sigma|V><V|` with `P = 1 - |V><V|` over
the eigenvectors found so far, which makes any remaining copy the extremal
eigenvalue rather than an already-converged one.
No setting of `tol`/`ncv`/over-requesting substitutes for this; measured,
each fixes some (N,n) and breaks others. Four numbers inside the routine
are absolute, calibrated for a matrix of order one: the residual that
accepts a Ritz pair, the window that takes one for a degenerate partner,
the shift that parks converged levels and the skip that recognizes a
parked copy. Since the 2026-09-25b pass a matrix whose infinity norm
(`algebra._infinity_norm`, which bounds the spectral radius where the
largest element does not) lies in $(0,1)$ is solved as $2^kh$, the power
of two that brings the norm into $[1,2)$, and the levels are divided back
exactly, which moves all four together; at a norm of 1 or more nothing is
rescaled. The shift that parks the converged levels is
$\max(E_0+10(1+|E_0|),\,2h_\infty+1)$, with $h_\infty$ the infinity norm,
so it lies above the whole spectrum. The Krylov solves run on $h-2h_\infty$
(`algebra._off_zero`), so that no level sits at exactly zero energy, which
ARPACK can lose. `algebra.hermitian_edge` gives the lowest levels in the
same way to the Kondo, ESR, density of states, Gaussian state and
distribution routes (`tests/test_audit_2026_12_23_ed.py`). Before, a
12-site ferromagnet written at $s=2\times10^{-7}$ got a magnon in place of
one of its six ground-level
copies in 8 of 8 calls, and at $s=10^{-5}$ and $10^{-6}$ half the calls
stalled under a capped restart count (2026-09-25b record, finding 20).
The non-Hermitian branch (`eigs`)
is *not* deflated — the projector needs orthogonal eigenvectors — and can
still drop copies. See `docs/ed_vs_dmrg_degenerate_multiplets.md` and
`tests/test_ed_degenerate_levels.py`.

#### 4.3b The ED device switch (`edtk/device.py`)

`device.set_backend("jax")` moves three sparse ED routes to a GPU. The
switch is global and separate from `pyitensor.backend`, so ED can run on
the card while the MPS backend stays on the CPU. On the RTX A2000 of d22
(slow float64) that is the useful setting: the ED routes are products of
a sparse matrix with a vector, so they are limited by memory bandwidth,
and they win 8 to 14 times over one CPU core at 18 and 20 sites (KPM
loop of 500 moments 0.50 s against 4.2 s, a Lanczos step 1.9 ms against
23.5 ms at 18 sites), while TASK on the pyitensor backend loses there.
Each route is chosen by `device.on_device(dim)`: the switch is on and the
dimension is at least `device.MIN_DIM`. jax is imported only when the
switch is set, so it stays off the import path.

- `kpm.get_moments_vivj_python` hands the whole recursion to
  `device.kpm_moments`, one jitted loop. The moment bound is checked on
  the whole array after the loop, and a moment that is not finite fails
  it too, since a diverging recursion overflows to nan and `abs(nan)` is
  not above any bound.
- `algebra._deflated_lowest_hermitian` replaces only its `eigsh` call by
  `device.lowest_hermitian`, a thick-restart Lanczos with full
  reorthogonalization (two passes of classical Gram-Schmidt) and ARPACK's
  stop at `tol=0`. The unit scale, the real or complex choice, sigma, the
  acceptance of the lowest level, the reorthogonalization against the
  found levels and the residual check stay the same code. V is padded to
  n columns, so one round shape is compiled per call. When the restart
  budget runs out, the round goes back to ARPACK with a warning.
- `tdtk.stepper(h, t)` builds a `device.Stepper` once per real-time loop
  (`evolution_ABC`, `evolution_DC`), so H is uploaded once. A step is a
  Chebyshev expansion of e^{+iht} over the Gershgorin interval, with
  Bessel coefficients cut where every further one is below 1e-18 and the
  phase of the centre taken out exactly, so a constant offset in H does not
  lengthen it. It agrees with `expm_multiply` to about 1e-16. On the host
  `evolution_DC` of a Hermitian H takes no steps: it is one Chebyshev
  series for all times (`chebyshev_series` in `edtk/timedependent.py`).

The matrix is a jit argument, never a captured constant: captured, XLA
constant-folds it for minutes (3 minutes at dimension 2^20). The
non-Hermitian routes (`eigs`, `get_mu_n_nh`, a non-Hermitian real-time
step) stay on the host and warn once each. Building H, imaginary time
(`imaginarytime._ed`) and the dense paths below `algebra.maxsize` stay on
the host. `tests/test_ed_device.py` runs every route under jax on the CPU
against the host.

#### 4.3c Full diagonalization by symmetry blocks (`edtk/eigenblocks.py`)

The routes that need every eigenstate of an ED Hamiltonian (the T>0
Lehmann sum, `submode="ED"`, the ED Kondo spectrum, IETS, `get_gr`) take
it block by block when H splits. The blocks are the connected components
of the graph of H (`find_blocks`), so no charge has to be named: Sz and Nf
give their sectors, an anisotropy E(Sx^2-Sy^2) leaves the two parity
blocks of Sz, and a transverse field leaves one block, where the dense
route runs unchanged. An entry at or below 4 eps times the largest entry
of H is rounding dust and joins nothing. The scale is the largest entry
and not a norm of H: a weak coupling inside a degenerate level splits it,
and the dense eigh resolves that split whatever the size of the rest of
H, so a threshold of 64 eps times the infinity norm dropped a coupling of
1e-12 next to S=5/2 spins with an Sz^4 term (norm 117) and changed a
thermal average at kT = 2e-13 from -0.5 to 0
(`tests/test_ed_eigen_blocks.py` pins that case and a field of 1e-6).

`eigenblocks.of_ed(edobj)` returns a `BlockEigen`, kept on the ED object
and keyed by the H matrix, with the levels ascending over the whole
space, the eigenvectors of each block, and `operator_blocks(a)`, the
matrix of an operator in the eigenbasis between the pairs of blocks it
connects, every other pair an exact zero. The cap is on the largest block
(`algebra.maxsize`), not on the dimension. `get_diagonalized_hamiltonian()`
builds its dense `(emu, vs)` from the blocks and keeps the cap of the
dense view on the dimension, so its callers keep their memory bound; the
Lehmann sums and the Kondo spectrum read the blocks and never form the
dense vectors. `eigenblocks.all_pairs(edobj)` is the same object for an H
that is one block. `dynamics.lehmann_terms` gives the matrix elements of a
few weighted initial states, one entry per block of final states, and
`submode="ED"` at T=0, `get_gr` and the correlators that leave a sector
(4.8a1) sum over them, so the cap is on the largest block there too. Inside a level that is degenerate across two blocks the
vectors are pure block states, where the dense eigh gave a mixture;
every consumer sums over whole levels, so nothing depends on it.
`eigenblocks.use_blocks = False` gives the dense route back, for a
measurement against it.

`eigenblocks.full_trace(edobj, T)` gives the thermal density matrix by
block (`ThermalState`), from the eigenpairs for a Hermitian H and from the
matrix exponential of each block for a non-Hermitian one.
`vevtk/thermalvev.py` and `get_correlation_matrix(T=)` read their averages
from it. A non-Hermitian H with a block above the cap raises
`NotImplementedError`, since a sum over the lowest states is not its trace.
For a non-Hermitian H the average at T=0 is that of the right ground state,
$\langle R|O|R\rangle$, while the limit of the trace for T to 0 is $\langle
L|O|R\rangle/\langle L|R\rangle$, so the two do not join. The first
`ThermalState.trace` at a temperature takes blocks of 400 states and more
from the eigenvectors, and the second one forms the density matrix.

Two equal blocks, in the same or in the reverse order of their states, are
diagonalized once (`eigenblocks._Twins`): without a field the block at -Sz
is the one at Sz. Dense ground states and levels above 200 states come from
the blocks too (`algebra._block_states`, `_block_levels`). When two of the
lowest levels are close, the states come from the dense solve of the whole
matrix, since inside a degenerate level the blocks give another basis.

The Lehmann sum at T>0 bins its poles (`edtk/polesum.py`). Each bin is a
power series around its centre, cut at the rounding of a double, so it is
the sum to rounding and has no tolerance. `dynamics.thermal_pole_sum=False`
gives the sum term by term. `submode="CVM"` takes every frequency from one
Lanczos run from B|GS> (`dynamics.cv_spectrum`), which stops when the
residual of the worst frequency is below 1e-9.

### 4.4 The in-process C++ backend (ITensor v2 and v3)

`mpscpp2/bindings.cc` and `mpscpp3/bindings.cc` each compile a pybind11
extension (`mpscpp2/_dmrgcpp*.so` / `mpscpp3/_dmrgcpp*.so`) that runs DMRG
entirely in-process against its own vendored ITensor copy — no task
files, no operator files, no subprocess, no temp directory. `mpscpp3` is
a line-by-line port of `mpscpp2` to the ITensor v3 API (which merges
`IQTensor`/`IQIndex` into a single `ITensor`/`Index` type carrying QN
blocks on the Index), exposing an identical `Chain` class and Python
surface. `cppext.py` lazily imports whichever compiled extension a chain
needs (`get_backend(version)`, `available(version)`).

`mpscppN/chain_session.h`'s `Chain` class is the stateful, in-process
session — one instance per `Many_Body_Chain` (held as `self._session`) —
with a method per DMRG task: `gs_energy`, `vev`, `apply_operator`,
KPM/CVM dynamical correlators, `correlation_matrix`, `reduced_dm`,
`excited_states`, time evolution, and more.
The chain setting `verbose` (default False) reaches the solver through
the session's `set_verbose()` before a solve (`groundstate.py`), so it
prints the sweep output on `itensor_version=2`, `3` and `"python"`.
`julia_live` has no session, and its finite-chain solves do not read it.

The session caches its ground-state energy and (for KPM) both band
edges, but `Chain::set_hamiltonian` unconditionally invalidates those
caches — so the Python side (`groundstate.py::gs_energy_single`) only
re-sends the Hamiltonian when its `to_terms()` output, any solver
parameter a re-run would pick up (`maxm`, `nsweeps`, `cutoff`, `noise`,
the effective MPO bond dimension, the bond-ramp settings below), or the
session object itself actually
changed since the last send (`_session_ham_cache`). Repeated calculations on an
unchanged Hamiltonian (e.g. successive `get_dynamical_correlator` calls,
each of which checks the stored ground state and makes no session call
when it is current, `groundstate.ground_state_on_session`) then hit the session's
caches instead of re-running warm DMRG sweeps and band-edge solves. Code
paths that *want* a fresh solve of the same Hamiltonian either pass
through `restart()`/`set_hamiltonian` (which force DMRG via
`skip_dmrg_gs=False`) or clear `_session_ham_cache` explicitly (see
`groundstate.py`'s best-of-`n` loops). `set_hamiltonian(H, restart=False)`
resets `computed_gs` too and drops the caches keyed on the Hamiltonian
(`_dcex_excited_cache`, `_sector_states_cache`, `has_ED_obj`), keeping only
the session's state as the next solve's warm start; before the 2026-09-24
third pass it kept the stored state current, so every reader but
`ground_state_on_session` answered for the old Hamiltonian (finding 5).

`restart()` (so `set_hamiltonian(H)` with the default `restart=True`) also
drops the session's own warm start, through `clear_wavefunction()` on the
v2, v3 and `"python"` sessions, so the next solve starts from a fresh random
MPS on every backend; `restart=False` keeps it, as above. Before 2026-11-07
the v2/v3 session swept from the previous Hamiltonian's state after a
restart too. ITensor's Davidson escapes an exact eigenstate (it randomizes a
Krylov direction below a 1e-10 residual), so the polarized trap of the
`"python"` finding 2 below did not fire there, but when every term
conserves total Sz a two-site sweep, noise included, cannot leave the Sz
sector of its start: a field sweep on a reused Kondo chain c S c S c stayed
in the old sector across the level crossing between B=0.46 and 0.58 in
about 40% of the passes on v3, 3.3e-2 too high
(`tests/test_restart_drops_session_state.py`). `restart()` calls the method
only when the session has it, so an extension built before it keeps the old
behaviour silently; rebuild with `make pybind`.

`ground_state_on_session` runs in `dynamics.get_dynamical_correlator`
after the KPM route's argument checks (`kpmdmrg.check_kpm_arguments`, the
same function `dynamical_correlator_moments` calls for its direct callers)
and not at all for `submode="SECTOR"`, which solves both of its sectors on
a clone; `dynamical_correlator_moments` itself calls it in place of a bare
`get_gs()`. Put first, as `867e2b4` had it, a malformed KPM call paid a
full solve before raising and SECTOR one it never read (finding 11).

The session's lower band edge, `minimum_energy()` in both
`chain_session.h` and `pyitensor/chain.py::_minimum_energy`, is the cached
energy when the session holds one for its state, and otherwise a full
solve from a fresh start with the held state put back afterwards, so a
state handed in by `set_wavefunction()` (every injected state, whose energy
the push drops) is never swept by it. `867e2b4` had the Python side pre-fill
both band edges with `excited_states(1)` before every push instead, which
cost an upper-edge solve and an energy fluctuation on the first read after
an injection (finding 9).

**Unit scale for ITensor's absolute thresholds** (`mo_terms.h`'s
`unit_scale_up()`/`to_mpo_unit()`, `Chain::hscale_up_`/
`solver_hamiltonian()`, both backends). Three numbers inside ITensor are
absolute: svdMPO's `truncate()` compares the discarded squared singular
values against its `Cutoff`, $10^{-13}$ by default and read from Args,
without dividing by the operator's own scale; svdMPO skips a coefficient
below a hardcoded $10^{-14}$; and `davidson()` replaces a Krylov direction
whose residual is below a hardcoded $10^{-10}$ by a random vector. On a
6-site Heisenberg chain written as $sH$ the first removes the exchange
channels at $s\le6.3\times10^{-7}$ and $4.5\times10^{-7}$ on v3 (one
realified channel, then both) and below $3.2\times10^{-7}$ and
$2.2\times10^{-7}$ on v2, predicted and measured to the digit by
`vev(s*X)/s` on a fixed state with no eigensolver running, which is the Néel
$-1.25$; the third costs digits continuously from about $10^{-6}$ down even
on an exactly scaled MPO. `to_mpo_unit()` hands `toMPO` the AutoMPO
multiplied by the power of two that brings its largest coefficient into
$[1,2)$ and multiplies the MPO back by $2^{-k}$; `build_mpo()`, the
evolution Hamiltonians with their appended $-E_{GS}\,\mathrm{Id}$, the KPM
band-centre shift and CVM's $z\,\mathrm{Id}$ go through it. Every `dmrg()`
on the Hamiltonian (`gs_energy`, `excited_states` with its overlap weight
scaled too, v3's `gs_energy_generalized`, `maximum_energy`) solves on
`hscale_up_*H` and divides the energy back. `hscale_up_` is the factor
`to_mpo_unit()` itself used, reported through its `up_out` argument and
threaded through `build_mpo()` (and v3's `mpo_from_terms()`, after
`sector_terms()` in sector mode) to `Chain::set_hamiltonian`, which stores
it after `set_hamiltonian_mpo`'s reset, so the solver's scale and the
MPO's are one reading of the merged AutoMPO by construction. Until the
2026-09-25b pass `hscale_up_` was read from the raw term list Python sends
(`max_abs_coef`, since removed), which `MultiOperator.to_terms()` does not
collect, so a list whose duplicate terms cancel, $sH+S^z_0-S^z_0$, built an
exact MPO at unit scale and ran `dmrg()` unscaled: $E_0/s$ 0.09 to 0.53 off
at $s=10^{-10}$ on a 6-site Heisenberg chain, now $5\times10^{-15}$
(2026-09-25b record, finding 28). A power of two makes the
scaling and the scale-back exact, since ITensor's MPO `operator*=(Real)`
multiplies the stored elements of one tensor. The gate is a largest
coefficient of 1: at or above it `unit_scale_up()` returns 1.0 and the term
MPO and the solver run the unscaled code, byte for byte, while below it
every $J=0.5$ model moves only within the run-to-run noise of the random
start. The coefficient is read after AutoMPO's merge and, on v3, after it
realifies the terms, so the XX chain at $J=1$, raw 1 and realified 0.5, has
been built at scale 2 since the 2026-09-25 fixes and, since the 2026-09-25b
pass, also solves at 2, which ends the byte-for-byte claim for that solver
path: a 20-site chain at `maxm=10` moved from a mean of $-6.190466081518$
to $-6.190466063581$ over five runs, inside the run-to-run noise.
`set_hamiltonian_mpo` resets `hscale_up_` to 1, since an
already-built MPO carries no scale the session can read. With `verbose`
on, `Chain::announce_solver_scale()` prints one line before each solve
`solver_hamiltonian()` or `maximum_energy` scales, saying that the energies
logged below are $2^k$ times those of the operator being solved; they
were logged unannounced until the 2026-09-25b pass, $2^{27}$ times the
returned energy at $s=10^{-8}$ (2026-09-25b record, finding 29). The
scale is one
number per operator while `truncate()` runs bond by bond, so a bond whose
strongest crossing term is far below the largest coefficient still meets
the absolute cutoff: an $O(1)$ offset or field next to exchange at
$10^{-7}$, or a weak link $J'=10^{-7}$ in a $J=1$ chain, keeps a third of
its exchange at any units, and `"python"` drops such a bond altogether
through the relative return-sweep cutoff of `pyitensor/mpobuilder.py`.
Since 2026-11-14 the cutoff of the build is one per bond: it is lowered
by $m^2$, $m$ the strongest coefficient crossing the weakest bond over
the largest one, floored at $(10^{-14})^2$ (`bond_cutoff_args` in both
`mo_terms.h`, `_bond_cutoff_factor` in `pyitensor/mpobuilder.py`), and an
operator with $m=1$ is built exactly as before. Since 2026-11-21 $m$ also
takes the weakest multi-site coefficient below $10^{-5}$ of the largest
one, whatever else crosses its bonds. A term crosses the bonds from its
leftmost site that is not Jordan-Wigner strings cancelling in pairs to
its last site (2026-11-21 record, findings 18 and 19;
`tests/test_audit_2026_11_21_mpo_cutoff.py`). On `"python"` the terms next to
a penalty or to a high power of a boson operator lower the cutoff too, there
counted with the norms of their site operators (`_moving_ratio`,
`_large_site_ratio`, 2026-12-27). The strict xfails of
`tests/test_audit_2026_09_25_scale.py` are plain tests now (2026-09-25
record, small-units).

**The eigensolvers that do not go through `solver_hamiltonian()`** got
the same treatment in the 2026-09-25b pass (whose record the finding
numbers below refer to), each where its absolute thresholds live. NH-DMRG is scaled at its Python entry, not inside
`Chain::nhdmrg`/`nhdmrg_generalized`: `nhdmrg.py::nhdmrg` and
`nhdmrg_generalized` hand every session backend (v2, v3, `"python"`)
$2^kH$ and its adjoint, $2^k$ the factor `unit_scale_up()` takes from the
largest raw coefficient (exactly 1, i.e. the unscaled call, at 1 or more),
carry a caller's `lam0` into the same units, leave the metric $A$
untouched, and divide the energy or $\lambda$ back exactly; the session
keeps nothing of the scaled operator, and NH-KPM reads the divided-back
`e0` and builds its own operators from `self.hamiltonian`. The tie window
of the right solve's Ritz selection (`arnoldi_select_kbest` on v3, its
inline copy in v2's `arnoldi_smallest_real`, `_select_ritz` on
`"python"`) is $10^{-6}$ of the Ritz values' real-part spread plus a
$100\epsilon\max|\theta|$ roundoff floor, compared with `<=` so a lone
value stays a candidate, rather than $10^{-6}(1+|\mathrm{Re}\,\theta_{\min}|)$,
which a small unit or a constant offset made meaningless; it is about three
times wider at unit scale, which moved nothing measured. The certificate
in `nhdmrg.py` divides the worse residual by $c+|E-e_{\rm id}|$, $e_{\rm
id}$ the summed coefficient of H's identity terms and
$c=\min(1,\text{largest other coefficient})$ (`_residual_scale`), in place
of $1+|E|$, which it equals for any H with no identity term and a largest
coefficient of 1 or more, and forms both residuals at the solve's unit
scale (findings 25 to 27). `arnoldi_smallest_real` itself, which v3's
iDMRG and `local_excitation_gap` also call, now stops relative to
$\min(1,\lVert A\rVert)$, $\lVert A\rVert$ the largest $\lVert Av\rVert$
over the vectors it has applied $A$ to: the breakdown at
$10^{-13}\min(1,\lVert A\rVert)$ and both residual tests at
$10^{-10}(\min(1,\lVert A\rVert)+|\lambda|)$, the old tests exactly at a
norm of 1 or more. v3's iDMRG energy density of TFIM at $s=10^{-14}$ had
the wrong sign before and is $4.8\times10^{-12}$ off now, as at $s=1$
(finding 27).

**The ground-state sweep schedule is ramped, not flat**
(`Chain::make_sweeps_ramped()` in both `chain_session.h`s,
`pyitensor/chain.py::_make_sweeps_ramped()`; the public knobs are
`Many_Body_Chain.bond_ramp`/`bond_ramp_start`/`bond_ramp_fraction`/
`bond_ramp_noise_decay`).
`Chain::gs_energy()` builds its `Sweeps` through this variant rather than
the flat `make_sweeps()`: the first `floor(nsweeps*bond_ramp_fraction)`
sweeps interpolate the bond dimension geometrically from
`bond_ramp_start` up to `maxm`, the rest run at `maxm`, and the noise
term decays by `bond_ramp_noise_decay` per ramping sweep and is off
afterwards. Four things about it are load-bearing:

- **It is plumbed as its own session setter** (`Chain::set_bond_ramp`,
  bound in both `bindings.cc`), not as extra `set_sweep_params`
  arguments, because `set_sweep_params` has ~15 call sites across
  `vev.py`/`kpmdmrg.py`/`excited.py`/`nhdmrg.py`/`timedependent.py` that
  have nothing to say about the ground-state ramp. Only
  `groundstate.py::gs_energy_single` calls it (`hasattr`-guarded, so an
  extension compiled before the method existed still loads).
- **Only `Chain::gs_energy()` uses it.** `make_sweeps()` itself is
  unchanged in shape and still backs `excited_states()`, the band-edge
  solves, and `gs_energy_generalized()`'s per-outer-iteration schedules —
  the last of which would restart the ramp from its floor on every
  Lagrange-multiplier update.
- **A warm start is floored, not truncated.** `gs_energy()` passes
  `maxLinkDim(wf0_)` (v2: `maxM`) as the ramp's `floor_dim` whenever a
  wavefunction is already present, so re-entering it with a converged
  state (`set_wavefunction`, or `gs_energy_single`'s own `maxde`
  reconvergence retry, which also disables the ramp outright) cannot
  throw that state away. A fresh start instead builds its random MPS
  directly at the ramp's first bond dimension.
- **A fresh v3 start in a conserved sector skips the ramp** (since
  2026-12-10): `gs_energy()` sets the floor to `maxm` there, so the start
  and every sweep run at `maxm`, as `excited_states()` does. No local
  solve leaves a charge H conserves and the sector does not fix, and the
  first sweeps at the ramp's low bond dimension chose its value from
  environments that represent each value badly: the uncoupled surrogate
  dimer of `test_ysr_parity.py` stopped in a wrong S^z split in 5 of 8
  draws, silently. It costs 1.45 to 1.5 times more on a 20-site Hubbard
  chain at `maxm=128` (`.claude/rules/cpp-backend.md`).

The ramp's shape is deliberately a *fraction of the schedule* rather than
"double until you reach `maxm`". The latter was implemented first and
measured: it minimizes the number of cheap sweeps, so on a 30-site
inhomogeneous Heisenberg-Hubbard chain at `nsweeps=20` it leaves only 4 of
20 sweeps below a `maxm` of 150 and buys almost nothing. Filling half the
schedule instead measures **2.15x** at `maxm=90` and 1.7–2.0x at
`maxm=60` on that model, for the same energy to ~1e-8 (BLAS pinned to one
thread on two dedicated cores, as any timing in this repo must be — see
§19). The speedup grows with `maxm`, since that is what makes the ramped
sweeps cheap relative to the full ones. Rerun it with
`examples/groundstate/bond_dimension_ramp`.

While rewriting that schedule, a real pre-existing off-by-one in the flat
`make_sweeps()` was fixed in both C++ backends: `Sweeps` is 1-based (its
arrays are sized `nsweep+1`, and ITensor's `dmrg()` loops
`for(sw=1; sw<=nsweeps; ++sw)`), but the "turn the noise off for the
second half" loop was written 0-based (`for (i=ns/2;i<ns;i++)`), which
left the *final* sweep running with the full noise term — i.e. every
returned state and energy was the output of a noisy sweep.
`pyitensor/chain.py`'s mirror of the same loop was already correct, so
this also removes a silent C++/Python divergence.

**The ground-state solve checks its own sweeps**
(`groundstate.check_gs_convergence`, 2026-12-02). Both first-tier
sessions keep a record of the solve that produced the state they hold,
one row per sweep: the energy after the sweep, the lowest and highest
local eigenvalue of the sweep, its largest truncation error and its
maxdim. On v3 a `DMRGObserver` subclass (`Chain::SweepRecorder`) fills it
inside ITensor's own `dmrg()`, and on `"python"` `dmrg.dmrg(record=)`
does. `gs_sweep_record()` returns it, and returns nothing when the state
held is not a solve's own (a state set with `set_wavefunction()`). The
check reads the energy change over the last sweep, dE, and warns with a
`RuntimeWarning` when dE is above `GS_SWEEP_TOL` = 1e-9 of the energy
scale of H, the sum of the magnitudes of its non-constant coefficients.
Where the diagonal terms are more than ten times those that move something
(a charge penalty, a very large U), the tolerance is 1e-9 of ten times the
moving terms, and not less than 1e-12 of the full scale
(`groundstate.sweep_tolerance`, 2026-12-25), since such a term says nothing
about the levels that the sweeps have to resolve. The cutoff of the sweeps
goes down in the same ratio (`groundstate.sweep_cutoff`), because the weight
that a split drops costs up to the diagonal of H. On v3 and `"python"` the
preconditioner of the local solves is then the diagonal in turned bond states
(`turned_link` in `fastlocal.h`, `_LargeTermBases` in `pyitensor/dmrg.py`).
An H of `toMPO()` is read through its recipe
(`groundstate.hamiltonian_terms`).
The energy and the state are returned anyway. The warning names
`nsweeps`. It names `maxm` instead when the local energies of the last
sweep spread over more than ten times dE: then the truncation moves the
energy from sweep to sweep, and more sweeps do not help.

The same record gives an estimate of what the truncation leaves on the
energy (2026-12-24): the spread of the local energies over the last sweep,
what one cut costs, times max(1, n/5) for the cuts of n sites. Above
`GS_TRUNCATION_TOL` = 3e-6 of the scale of H the solve raises a
`TruncatedGroundStateWarning` that names `maxm`. It costs nothing. Without
it a solve that `maxm` truncates converges in its sweeps to a local minimum
and says nothing. In 281 solves of 5 to 40 sites (random spins
and fermions, Kondo, J1-J2, Hubbard, one run) against ED or a larger `maxm`:

| above, in units of the scale | solves | warned before | estimate above | missed | flagged, error below a third |
|---|---|---|---|---|---|
| 1e-4 | 44 | 12 | 45 | 5 | 0 |
| 1e-5 | 73 | 18 | 75 | 2 | 0 |
| 3e-6 | 87 | 19 | 86 | 3 | 0 |
| 1e-6 | 98 | 21 | 100 | 2 | 0 |

The factor n/5 was chosen on these same solves. In 96 solves with other
seeds 40 were more than 3e-6 off: the estimate flags 38 of them, the sweep
check the other two, and none of the 42 converged ones is flagged. At a local minimum the
estimate can be 30 times too small: the Kondo chain of 4 cells at `maxm=24`
is 2e-4 of the scale off with an estimate of 7e-6, and a threshold of 1e-5
left 2 of its 12 starts silent.

The energy variance follows the error too, but it costs a contraction of its
own and is quadratic in H, so it has no scale without the gap. Under a large
penalty $P(\sum_i a_iO_i-m)^2$ on v3 and `"python"` the solve pays for a
vector of that kind, $(H-E)|\psi\rangle$, since sweeps held at a wrong state
by the penalty change nothing (`groundstate.penalty_certificate`,
`gs_certificate["penalty"]`). It warns when two Lanczos steps lower the energy
by more than `PENALTY_ENERGY_TOL` of the sum of the other terms. For a penalty
that is not diagonal it also warns when the norm of the vector is above
`PENALTY_RESIDUAL_TOL` of that sum. A solve at a cutoff above `LOOSE_CUTOFF` pays
for the variance itself (`groundstate.loose_cutoff_certificate`,
`gs_certificate["loose"]`), since the first sweeps can then drop the state of a
coupling between far sites for good. The variance is then that of the
missing coupling, and the scale is the mean square of the terms of H per site. The certificate
is kept as `chain.gs_certificate`, and a stored state of an unconverged
solve warns again on every reuse (`warn_unconverged`), as the NH-DMRG
mark does. What decided the check:

- On the 16-site chain of two spins on a metal (`ysr.spin_chain_on_metal`,
  maxm=64), dE is 4e-6 to 2.5e-4 after 10 and 15 sweeps and 1e-11 to
  2e-10 after 40, on v3 and `"python"`, three seeds each. The energy
  error after 10 sweeps is 2e-5 to 2e-4. At the chain defaults (maxm=30,
  15 sweeps) it is 1.3e-3 to 1.6e-3, half the gap of 2.4e-3, and the
  check warns there too.
- The energy variance does not separate these solves. At maxm=64 it is
  2.8e-5 after 40 sweeps and 3.0e-5 to 4.5e-5 after 10, because the
  truncation sets it, and it costs 2 to 5 s next to a v3 solve of 5 to
  8 s. The spread of the local energies of the last sweep does not
  either: it stays at the truncation level (6e-6 here) when the sweeps
  have converged.
- Easy chains are far below the threshold: Heisenberg and spinless
  fermion chains of 10 to 30 sites at the defaults have dE/scale below
  2e-13.
- The check reads numbers the sweep computes anyway. It costs 1e-5 to
  6e-5 s per solve.

What it does not see: a solve that sits in a wrong symmetry sector with
zero overlap with the ground state has dE = 0, and so does a solve whose
error is set by the truncation once its sweeps have converged. A solve
of one sweep has no dE and is not judged. The CBE route keeps the same
record on v3 and `"python"` since 2026-12-30, and none on `julia_live`. Its
local solve has (1+cbe_delta) maxm states on a bond, so a cut costs less than
in a two-site solve and the spread is 1.0 to 3.9 times smaller at
cbe_delta=0.1, for the same error of the energy. The estimate takes it
`groundstate.CBE_SPREAD` = 3 times. The excited states, `gs_energy_generalized`, the infinite
chain, v2 and `julia_live` are not checked here. A solve with `maxde=`
is judged by its fluctuation instead (`groundstate.check_fluctuation`),
once, when the doublings of `maxm` end, on v2, v3, `"python"` and
`julia_live`. The certificate then holds the record of the last sweep, if
there is one, and `fluctuation`, `maxde` and `maxm`, and `converged` says
if the fluctuation per site is within `maxde`. A miss warns, and warns
again when the stored energy is reused.

A library routine that solves first to get a start for a
later solve (a small maxm, few sweeps or a helper term in H) wraps that
first solve in `groundstate.seed_solve(chain)`, which keeps the
certificate and does not warn; the solve that starts from the seed is
checked as usual. Three routines do: `ysr._seed_impurity_charge`,
`surrogate._warm_sector_solve` and the warm blocks of `subgapscan`,
which stop on their own test. A new staged solve should do the same,
and not lower the threshold.

Notable, deliberate implementation details (not bugs to "fix"):

- `mpscpp3` builds every site with `ConserveQNs=false` *by default*, and
  starts DMRG from an actual `randomMPS`, not a plain product state —
  matching v2's real (unconstrained-search) behavior rather than ITensor
  v3's stricter, QN-conserving-from-the-start convention, at the cost of
  losing the QN block-sparsity speedup for `itensor_version=3`.
  `Many_Body_Chain.set_conserved_sector()` is the opt-in that turns the
  quantum numbers back on for a chain whose caller wants the search
  confined to one sector — see "Conserved-sector mode" below, which also
  records why the "DMRG gets stuck at the product state" observation
  behind the default does *not* generalize to sector mode. The pure-Python
  backend implements the same public API by a different mechanism (dense
  storage plus a charge penalty, §4.5); no other backend has quantum
  numbers at all.
- **Conserved-sector mode** (`Chain::set_conserved_sector`,
  `mpscpp3/chain_session.h`): rebuilds `sites_` through
  `SpinX(site_types,conserved)` (`get_sites.h`) with QN-carrying indices,
  keeps a permanently dense `dense_sites_` alongside it, and drops every
  piece of session state built on the old site set. Three parts are worth
  knowing about, each forced by a hard ITensor behavior confirmed
  directly:
  - *The start state is a sum of random in-sector product states*
    (`sector_mps`), not `randomMPS`: `randomMPS(SiteSet)` refuses to
    guess a sector under QNs and `randomMPS(InitState,m>1)` does not
    exist in this vendored copy (both hard `Error`s in `mps.cc`). The
    per-site assignment comes from a small dynamic program over reachable
    partial charges (`sector_state_plan`), exact rather than greedy
    because a Hubbard chain at fixed `Nf` *and* `Sz` dead-ends a greedy
    fill; arrangements are then shuffled within each site-type code
    (and spin label, §4.3a), which is charge-neutral by construction. Since 2026-12-06 every site
    of a shuffled arrangement then takes a random local state among those
    with the same conserved charges (`sector_state_arrangements`), so the
    start spans the charges the sector leaves free. The shuffle alone
    kept every summand at one value of them, and a solve where H conserves
    such a charge could not leave it (-1.42009 for -2.22009 on the 3-site
    native Hubbard chain at $N_f=3$ in a field, one draw in three). At
    even $N_f$ on native spinful sites the plan has no singly occupied
    site, so the redraw changed nothing and every summand had 2Sz=0
    (0.02 to 0.75 above sector ED). Since 2026-12-10 half of the product
    states are drawn from the sector instead, stratified by the charges
    the sites carry and the sector does not fix
    (`sector_uniform_arrangements`), as on `"python"`, and a fresh
    sector solve runs without the ramp (above). The old `default_mps()`
    comment about DMRG being "stuck at the product energy no matter how
    large a noise term" is about the *all-first-basis-state* start it was
    measured with — that state is the unique state of its own sector, so
    nothing can move it. An in-sector start converges to the identical
    energy as the dense path (−5.142090632836 on a 12-site Heisenberg
    chain, twelve digits, from either a Néel or a sum-of-products start).
  - *Terms are normalized and flux-checked before AutoMPO sees them*
    (`sector_terms`, `mo_terms.h`'s `expand_xy_terms`/`combine_terms`).
    A non-conserving operator does not fail cleanly in ITensor: building
    `Sx` on Sz-conserving sites fails inside `ITensor::set` (it ended the
    process before 2026-12-25), and so does handing AutoMPO a flux-violating term *even when its
    coefficient cancels exactly* ("Index does not contain given QN
    block"). That last one is why the textbook Sx.Sx+Sy.Sy+Sz.Sz
    Heisenberg Hamiltonian needs the Sx/Sy → S± expansion plus explicit
    cancellation of identical strings here, rather than being left to
    AutoMPO. An operator's charge is inferred from its *dense* matrix
    elements against the QN labels of the local basis states
    (`op_charge`), never by building it on QN indices. Since ITensor's
    own `Error()` called `abort()` (`util/error.h`, a `RuntimeError` since
    2026-12-25 through `itensor_error.h`), the sector code
    throws `std::invalid_argument`/`std::runtime_error` instead, so the
    failures reach Python as catchable exceptions.
  - *Every `terms → MPO` path in the session goes through
    `mpo_from_terms`/`ampo_from_terms`*, so the check covers `vev`,
    correlators, KPM vertices and excited states, not just
    `set_hamiltonian`. Both helpers are pass-through when no sector is
    set, which is what keeps the default path byte-identical.
  On the Python side the sector lives on the chain
  (`Many_Body_Chain.conserved_sector`), is re-applied whenever a session
  is rebuilt (`sites.py::initialize`, `__deepcopy__`/`clone`), is part of
  `groundstate.py`'s Hamiltonian-send cache key, and is checked in
  `mode.py` against the solver that will actually answer (§4.3): DMRG on
  `itensor_version=2` *raises*, since it has no quantum numbers and
  would silently return the global ground state instead of the
  sector's, while a fallback to ED is fine because ED targets the sector
  too (§4.3a). `"julia_live"` has its own QN implementation, on a second
  Julia site set (see "The parity surface on `julia_live`" in section
  4.6).
- **Static profiles and pairs go through one NumPy sweep** (`v3sweep.py`,
  reached from `correlator.sweep_vevs`, since 2026-12-06, and on
  `julia_live` since 2026-12-27, where `JuliaSweep` reads the arrays). The per-term
  route builds one AutoMPO per operator and contracts the chain twice per
  value. Here the site arrays of the state are read once
  (`mps_site_arrays`, after `promote_mps` in a sector), the right
  environments are built once and one left walk serves every pair that
  starts at a site. The kernel is `sweep_values` of
  `pyitensor/chain.py`, the one that `"python"`'s own `sweep_measure`
  uses, strings and signs included. It closes each second site once for
  all the first sites, and runs in float64 for a real state. A chain with
  `site_cells` is measured by cells, where a cell is a spinful orbital of
  an interleaved chain (`correlator._pieces`), so its spin correlators and
  its onsite pairing take the sweep too. Every term is checked
  against the sector as the per-term route checks it. The one-site
  matrices come from the pyitensor site types, transposed since their
  storage is (in, out), and never from a one-term v3 MPO, which was off by
  order one in the prototype. A site type outside `SERVED_CODES` (the
  parafermions) and a name the pyitensor site type lacks keep the
  per-term route. The export behind `mps_site_arrays`/`mpo_site_arrays`
  (`bindings.cc`'s `tensor_to_array`) reads dense Real or Cplx storage in
  one strided pass at the offsets `eltC()` computes from the tensor's own
  IndexSet, so the arrays are the same to the bit; other storage keeps the
  `eltC()` route. At 100 sites and `maxm=128` the sweep took
  `get_magnetization()` from 13.6 s to 0.39 s and a row of
  `get_correlator` from 4.5 s to 0.28 s, at 1e-14 from the per-term route
  (`tests/test_v3_sweep_vevs.py`); in a later run the strided export
  took them from 0.37 s to 0.20 s and from 0.28 s to 0.12 s.
- **Promotion out of a sector** (`Chain::promote_to_dense`/`promote_mps`,
  `Many_Body_Chain.promote_to_dense()`/`promote_mps(wf)`): leaves sector
  mode *keeping* the state computed inside it, which
  `set_conserved_sector()` with no arguments cannot do (it drops
  everything built on the QN site set). The conversion is ITensor's own
  `removeQNs` (`mps.cc`) — a block scatter into dense storage plus an
  index-level QN strip, exact and truncation-free — followed by
  `replaceSiteInds` onto `dense_sites_`. The point is that
  `sector_terms`' conserving-operator rule, unavoidable while the sector
  is set, forbids exactly the operators a fixed-$N$ state is usually
  wanted for (`C`, `Sx`, a pairing term); afterwards they are ordinary
  again. `dense_sites_` is therefore now the chain's *own* site set, kept
  from construction and never rebuilt — clearing the sector puts it back
  into `sites_` too — so that anything built before a sector was set, and
  any two states promoted out of *different* sectors, live on the same
  indices and stay comparable (a photoemission weight
  `|<gs_{N-1}|c_i|gs_N>|^2` needs exactly that). What promotion does not
  keep is the Hamiltonian MPO and the band-edge/iDMRG/VUMPS caches, all
  built against the QN indices; the ground state and its energy survive,
  so `computed_gs` stays true and a bare `gs_energy()` afterwards returns
  the sector's energy rather than re-solving unconstrained. `promote_mps`
  exists because `self.wf0` is a *separate* C++ MPS from the session's own
  (`groundstate.gs_energy_single` copies `gs_wavefunction()` out), as is
  any MPS the caller kept a reference to.
- `mpscpp3`'s (and `pyitensor`'s) real-time MPS evolution defaults to a
  proper two-site TDVP integrator (vendored under `mpscpp3/TDVP/`;
  `pyitensor/tdvp.py` for the pure-Python backend), selectable via
  `Many_Body_Chain.tevol_method` (default `"TDVP"`, `itensor_version` 3 or
  `"python"` only); `mpscpp2` has no TDVP and always uses a hand-rolled
  2nd-order Taylor expansion of `exp(-i dt H)` as an MPO instead.
- `tevol_method="TDVP_GSE"` (`itensor_version` 3 or `"python"` only,
  same support as plain `"TDVP"`) runs one-site TDVP with Krylov *global
  subspace expansion* (GSE) beforehand for the first `tdvp_gse_sweeps`
  steps (default 3) — the scheme of Yang & White, arXiv:2005.06104/Phys.
  Rev. B 102, 094315 (2020): a Krylov subspace `{psi, H*psi, H^2*psi,
  ...}` of dimension `tdvp_gse_krylov_order` (built via repeated MPO
  application) enlarges the MPS's local bond bases *without changing the
  represented state*, giving one-site TDVP (which conserves bond
  dimension exactly on its own, unlike two-site) room to grow into the
  entanglement the subsequent evolution generates. `itensor_version=3`
  (`Chain::global_subspace_expand()`/`Chain::tdvp_step(...,num_center=1)`,
  `mpscpp3/TDVP/basisextension.h`, vendored unmodified from upstream) and
  `"python"` (`pyitensor/gse.py`) implement this. A v2-API port
  (`mpscpp2/TDVP/`) was attempted and briefly landed: numerically correct
  (verified against ED and against v3/`"python"`, exact agreement on a
  6-site cross-check), built on a from-scratch Lanczos `applyExp` (v2's
  own `itensor/iterativesolvers.h` never had one) since v2's stock
  `LocalMPO` also turned out to have no working one-site local
  Hamiltonian at all (confirmed in `LocalMPO::position()`, which
  unconditionally builds a two-site block regardless of `numCenter()`),
  paired with two-site TDVP instead as a result. It was reverted after a
  severe, unresolved performance regression at `n≳10` sites (the
  dynamical-correlator step didn't finish in 25 minutes at `n=12`, versus
  under a second for the same computation on `itensor_version=3`) that
  couldn't be root-caused in the time available — see git history around
  `mpscpp2/TDVP/` if picking this up again.
- `tevol_method="TDVP_CBE"` (`itensor_version="python"` and 3) runs
  one-site TDVP with controlled bond expansion before every local forward
  step (`pyitensor/cbe.py` and `mpscpp3/cbe.h`, see "Controlled bond
  expansion" in section 4.5), and so does `julia_live` (`cbe.jl`). v2 raises
  `NotImplementedError` naming `"python"`, from
  `timedependent.check_tevol_method()`, which all three
  dispatch sites (`evolution_dmrg_DC`, `evolve_and_measure_dmrg`,
  `tdz._advance_complex_time_step`) call before any branch: each chain ends
  in the MPO-Taylor `else`, which v2 would otherwise reach with this
  name. The session methods are `quench_tdvp_cbe`,
  `evolve_and_measure_tdvp_cbe` and the one-step `tdvp_cbe_step` (TDZ).
  When a term of H skips a site and a bond of the start is below full, the
  start takes a global subspace expansion before each of the first two
  steps, in the two-site loops (`quench_tdvp`) and in the CBE loops of both
  sessions, after the strip of the padding, which removed an expansion made
  before the call; TDZ does the same in `tdz._complex_time_correlator`.
  `julia_live` does it too since 2026-12-23, in its real-time loops, in TDZ
  and in the `applyinverse` sweeps (`start_expand` of
  `mpsjulialive/tdvp.jl`, `tests/test_audit_2026_12_23_julia.py`). Without
  it Cdag_0|GS> of a `Spinful_Fermionic_Chain` never left its start (the
  2026-12-18b audit; the rule is in `.claude/rules/dynamics.md`).
  `evolve_and_measure` with TDVP on v3 and `"python"`,
  `evolve_imaginary_time` and the biorthogonal evolution follow
  `timedependent.StartExpansion`, which goes on after the first two steps.
  The operator of these expansions is H - <H>
  (`timedependent.expansion_operator`), and a padded bond counts as closed.
  One expansion reaches two applications of H, however
  long the step is. So it is repeated while a bond that such a term
  crosses has fewer than `START_OPEN_STATES` = 16 states. For a start with
  such a bond it is also repeated up to a time of one over the largest
  coefficient of H, while a bond is below full. With 4 states a channel can
  still be closed: from a start with two full orbitals the imaginary time
  ended 0.108 above ED (`tests/test_audit_2026_12_23_evol12.py`).
- `tevol_method="TEBD"` (`itensor_version="python"` via
  `pyitensor/tebd.py`'s `TEBDEvolver`, `itensor_version=3` via
  `mpscpp3/tebd.h` -- a from-scratch C++ port, not a shared code path --
  or `itensor_version="julia_live"` via `mpsjulialive/tebd.jl`, a third
  independent from-scratch port -- see "TEBD on `julia_live`" below)
  runs the standard 2nd-order-Trotter, even/odd-bond algorithm instead of
  TDVP: every bond's evolution gate `exp(-i*tau*h_bond)` is the exact
  exponential of the *bare* local 2-site Hamiltonian, built once from a
  `bond_hamiltonians()` function and reused unchanged for every subsequent
  time step — no per-step Krylov/Lanczos work at all, unlike TDVP's
  per-bond, per-step environment-projected exponentiation. `"python"`
  exponentiates a small dense matrix directly (`scipy.linalg.expm`);
  `itensor_version=3` instead builds the gate as an `ITensor` via
  ITensor's own `BondGate` primitive (`itensor/mps/bondgate.h`, its own
  Taylor-series `exp`, order 100, so no `expm()` port is needed), through
  `tebd.h`'s `exact_bond_gate`. The series fails once the norm of the bond
  matrix times the step is about 30, and a constant in $H$ is part of that
  norm. So `exact_bond_gate` takes the trace out as an exact phase, divides
  the step until the norm times the step is at most one, and squares the
  gate back, for a Hermitian $H$ or not. In a conserved sector
  `tevol_method="AUTO"` goes to TDVP on v3
  (`timedependent._tebd_or_tdvp`), since these gates are dense. Only valid
  for a strictly nearest-neighbor Hamiltonian (`bond_hamiltonians()`
  raises `NotImplementedError` in `"python"`, a catchable `ITError` in
  `3`, for any term spanning 3+ distinct sites; span is computed from each
  term's *resolved* per-site operator against the identity, not from raw
  op-name lists, since both `MultiOperator` placeholder-site bookkeeping
  and native-spinful-site Jordan-Wigner string pairs can otherwise look
  like spurious long-range support — see `tebd.py`'s `_true_span()`).
  `mpscpp3/tebd.h`'s own `bond_hamiltonians()` reimplements the identical
  algorithm as `pyitensor/autompo.py`'s `HTerm.resolve()` (same
  carried-parity Jordan-Wigner threading, same per-site factor composition
  order) directly against ITensor v3's own site operators, composing
  same-site factors via ITensor's `multSiteOps()` primitive rather than
  going through `AutoMPO`/`toMPO()`: a probe against real ITensor v3
  confirmed a single, unsummed `HTerm` does *not* compile to a
  bond-dimension-1 MPO (a bare one-site term already comes out with
  uniform bond dimension 2 on every link), so there is no cheap way to
  "slice" a term's own local operator out of its compiled MPO the way
  other bond-dimension-1-only extraction tricks in this file work.
  `Chain::quench_tebd()`/`evolve_and_measure_tebd()` mirror the TDVP
  counterparts one-for-one (down to the ground-state-energy-shift
  convention `quench_tebd()`/`quench_tdvp()` share), so
  `get_dynamical_correlator(submode="TD")` (a `quench_tebd()` call under
  `timedependent.py`'s `evolution_dmrg_DC()`) and
  `evolve_and_measure_dmrg()` both support `"TEBD"` on `itensor_version`
  `3` or `"python"` the same way they support `"TDVP"`. Individually
  validated against exact diagonalization (both agree to ~1e-4) on small
  nearest-neighbor systems, including a native-Hubbard chain, in
  `tests/test_time_evolution.py`; the two `"TEBD"` backends additionally
  agree with *each other* to machine precision (~1e-14) on a fermionic
  hopping+onsite cross-check, confirming the C++ port's Jordan-Wigner
  threading and onsite-splitting match the Python reference exactly.
  TEBD's cost advantage scales up dramatically since TDVP's per-step cost
  scales with the local Hilbert-space dimension squared (16 for a
  dimension-4 Hubbard site) while TEBD's gates are built once and reused
  every step — see
  `examples/dynamical_correlator/dynamical_correlator_tebd_VS_tdvp_hubbard_20site`
  for a 20-orbital native-Hubbard timing (TEBD ~2s/step vs TDVP
  ~200s/step there, a >100x per-step speedup). At that system size and
  `maxm`, though, TEBD and TDVP no longer agree tightly with *each
  other* (found directly while building that benchmark: essentially the
  whole bulk of the chain is already truncated at the `maxm` cap from
  the first step, and TDVP's per-bond Krylov-approximated update vs
  TEBD's per-bond exact-exponential update are then two genuinely
  different approximations whose errors compound differently across
  ~16 saturated bonds) — a real characteristic of running two different
  truncated real-time propagators at a saturated bond dimension on a
  strongly-interacting model, not a correctness bug in either (ruled out
  by the small-system ED cross-checks above); see that example's module
  docstring for the full diagnosis. `evolve_and_measure_tdvp[_gse]`/
  `evolve_and_measure_tebd` all copy their input `wf` before evolving
  (`wf.copy()`) rather than evolving it in place — both TDVP's
  `_tdvp_step_fn` and `TEBDEvolver.step()` mutate their input MPS's
  tensor list via `set_A()`, so without the copy, evolving the default
  `wf=self.wf0` (the common case, see `timedependent.py`'s
  `evolve_and_measure_dmrg()`) would silently corrupt the cached ground
  state itself.
- `timedependent._evolve_session` holds all the loops of the integrators,
  and `evolve_and_measure_dmrg` calls it once. For a function `h(t)`,
  `_evolve_driven` takes the midpoint rule: one step of the same integrator
  under H(t+dt/2). The Hermitian TDVP routes keep one state of the start
  expansion over the whole run (`_SplitState`), since a new expansion at every
  step would restart the count of its steps. ED takes the commutator-free
  Magnus step of fourth order and halves it until it converges
  (`edtk/timedependent.driven_series`), and `_DrivenMatrix` builds the matrix
  of each distinct term of H(t) once.
- `timedependent._check_evolution` is the certificate of `evolve_and_measure`
  on v3, `"python"` and `julia_live`, which has no session and runs it with
  the object that stands for one (`mpsjulialive/timedependent.with_session`).
  At the first and at the final state it compares one
  step of `dt` with two of `dt/2`, and with one at 1.25 `maxm` when a bond is
  full. The step errors are added in phase, so `step_error` is an upper
  estimate. The truncation errors are added in square.
  Under an `h(t)`, `_DriveScan` reads the coefficients of h at the five Gauss
  nodes of every step before the run. It gives each step a scale for the error
  of the integrator, |c|^2 dt^2, and one for that of the midpoint rule, from
  the integral of h(t) over the step and from its commutator with the first
  moment. The run keeps the states at the heaviest step of at most three pieces
  of equal weight. There a step of `dt` is compared with two of `dt/2` under
  the same h, and these with the two exponentials of the fourth-order Magnus
  step. In between the errors follow the two scales. The part of the midpoint
  rule has its own bound, `DRIVE_TOL`: on 630 random drives of 4 sites it was 2
  to 27 times the largest error of the state, and below it only for a jump
  closer than dt/20 to the end of a step. `STEP_TOL` and
  `TRUNCATION_TOL` were read from random quenches against ED. `submode="TD"` reads the truncation only, on the state after the
  time that the damping leaves (`_marked_truncation`), and warns above
  `SERIES_TRUNCATION_TOL`. TDZ takes no check, and
  `evolution_DC` that of `evolve_and_measure`, off (`_check=False`) under TD.
- `dynamics.several_correlators` serves a list of pairs and an array `delta`.
  With `submode="TD"` the pairs with one B go to
  `timedependent._one_state_series`, which evolves B|GS> and overlaps it with
  every A^dagger|GS>, so nothing is split between the bra and the ket.
- All three session backends implement a real non-Hermitian DMRG
  (`Chain::nhdmrg`, driven by `nhdmrg.py`, exposed as
  `Many_Body_Chain.nhdmrg()`): a port of ITensorNHDMRG.jl's
  "onesided"+"fidelity" algorithm that optimizes a biorthogonal
  left/right eigenpair of a non-Hermitian `H`, targeting the eigenvalue
  with smallest real part. `mpscpp3/chain_session.h`'s copy is the
  annotated original (including two deliberate deviations from the
  reference for Re-degenerate spectra); `mpscpp2`'s is its v2-API
  back-port, and `pyitensor/nhdmrg.py` is the pure-Python port (built on
  `dmrg.py`'s environment/matvec machinery; unlike `dmrg.py` it *does*
  implement the noise term, because for NH-DMRG it measurably matters).
  `groundstate.py`'s non-Hermitian `gs_energy` branch routes to it for
  `itensor_version` 2, 3 and `"python"`; the MPS Arnoldi route (default
  `algebra/arpacktk.py`, an Implicitly Restarted Arnoldi Method ported
  from ARPACK; `algebra/arnolditk.py`'s explicit-restart Arnoldi remains
  available for comparison, see `mpsalgebra.py`) remains as the fallback
  for other backends.
  `get_excited_states(n>1)` of a non-Hermitian $H$ goes to
  `excited.excited_states_non_hermitian`. A space (or sector) of fewer than
  n+2 states is diagonalized between its product states
  (`excited._whole_space`, not on v2). Any other one takes, since 2026-11-30 one IRAM
  search for n+6 levels with `ncv=40`, then `arpacktk.rayleigh_ritz`, the
  diagonalization of $H$ in the span of the states with their measured
  overlap matrix (floored at 1e-10 of its largest eigenvalue, vectors
  formed by one sketched MPS sum, order by the Ritz tie
  window of NH-DMRG), and the n lowest kept. The orthogonalization, the
  implicit shifts and the Ritz vectors are each one weighted sum
  (`arpacktk._combination`) and not one sum per basis vector. The space kept over a
  restart is `nev` plus the converged levels, at most half of the rest,
  counted from `nev` each time as in `znaup2`. On v3 and
  `"python"` a state whose residual is above 1e-6 then takes six half-sweeps
  of the resolvent at its own energy (`excited._polish`): the vectors of the
  Krylov space need a larger bond dimension than the levels, and at
  `maxm=30` on a 10-site chain the search alone was 1e-4 off where the levels
  are now 1e-10 off. When a residual of the search is above `NH_SEARCH_TOL`
  its order of the levels is not known either, so all n+6 states take the
  steps and are diagonalized together, with the state after the first two
  steps next to the last one, which shows the levels that no state stood for;
  a pair that is no level yet and lies below the n-th one is followed again.
  It sends the chain's sweep
  parameters to the session, caps the Krylov size by the dimension of the
  space (of the conserved sector, counted on the ED object up to 10^4
  states), keeps on `"python"` in a sector only the directions of the
  span whose measured charge variance is below 1/2 (its dense SVDs leak
  into the other sectors, and the search amplifies the leak toward lower
  sectors) and raises when fewer than n remain, measures the residual of every state with nothing truncated
  (`mpsalgebra.residual_norm_untruncated`, shared with `check_bicgstab`),
  stores it as `excited_residuals` and warns above 1e-6 of the
  certificate's scale, or 30 sqrt(cutoff) on MPS. A search that deflates
  one state at a time returns Schur vectors for a non-Hermitian $H$, and
  the IRAM Ritz bound is not a residual under truncation; both are
  measured in `docs/nh_eigensolver_plan.md`. Its Phase 2 is
  `algebra/blockdavidson.py`, a block Davidson solver with the small
  matrices measured (S, A, K), soft locking and a restart that is
  S-orthonormal in coefficient space, on ED vectors. Its Phase 3 is
  `block_davidson_mps` in the same module, on `"python"` and v3 outside a
  sector: the basis is compressed to `maxm`, the products are formed with
  the cap lifted, and the energy and residual it reports are measured on
  the compressed Ritz vector. Neither is wired to a public method.
  The adjoint MPO is built from `MultiOperator.get_dagger()`'s terms on
  the Python side, and since the non-Hermitian energy is not variational,
  `nhdmrg.py` certifies each run by the eigen-residual and redraws a
  fresh random start when a run stalls. Inside a sweep the left state is
  the reference's transposed one, $H^T|w_l\rangle=E|w_l\rangle$, solved
  against the conjugate of the adjoint MPO, and it is conjugated into
  dmrgpy's adjoint $|\psi_l\rangle$ on the way out of every sweep. The
  shared truncation basis has to hold the right state and the sweep's
  left state, and for a complex-symmetric $H$ the transposed one is the
  right state itself. The local solver is a Krylov-Schur restart that
  keeps 3/5 of the Ritz vectors (`_krylov_schur_smallest_real`,
  `nh_krylov_schur`), not a restart on the single selected one. Both
  were needed to reach an eigenpair when four eigenvalues share the
  smallest real part (2026-11-15 audit, finding 3).
- `gs_energy()`/`get_gs()` on a non-Hermitian `H` with `mode="DMRG"` do
  not call NH-DMRG first: `groundstate.py`'s non-Hermitian branch, after
  its `wf0=` and injected-state cases, dispatches on
  `Many_Body_Chain.nh_gs_method` (a setting, in `sites.SETTINGS` and in
  `method_key`, so a stored answer of one route is never returned for the
  other). The default `"imaginary_time"` is `nhlevels.py`: implicit
  log-grid steps (`Chain.implicit_evolve_with`, on v3 and `"python"`,
  below) with `H` itself, the shift at the running <H>, a complex number, a
  Rayleigh-Ritz in the span of
  the last 24 states with a residual per Ritz pair from the Gram matrices,
  the Ritz vector of smallest real part among the pairs whose relative
  residual is below the certificate's tolerance, a tie inside NH-DMRG's
  Ritz tie window going to the best converged one
  (`nhlevels._select_ground`, after `_refine` has separated the levels that
  are closer than their residuals, since a Ritz value of their mixture can
  lie below both), as one exact weighted sum
  (`Chain.sum_mps_weighted(method="exact")`, the direct sum truncated
  once), and the left state from 18 resolvent steps of `H^\dagger` at
  $E^*$ that start from the right one (`_left_state`), or the conjugate of
  the right one when $H^T=H$ is proven. The pair goes through
  `nhdmrg()`'s certificate and is stored by `nhdmrg.store_nh_pair`, the
  storage NH-DMRG uses. The certificate of truncated MPS arithmetic
  (`nhdmrg._certificate`) decides the route: a failed one runs `nhdmrg()`
  and keeps the pair of smaller exact backward error (marked unconverged
  if it is still above the tolerance). The certificate that is stored and
  warned on is the exact residual (`nhdmrg.measure_exact`, 2026-12-18b
  hunt, finding 4). A raised route
  goes to `gs_energy_nhdmrg` with the same keywords. v2, `julia_live` (its own branch, ITensorNHDMRG.jl), a
  conserved sector where H conserves a further charge (`nhdmrg._free_charge`,
  one start need not hold the block of the lowest level) and v3 below 3 sites
  stay on NH-DMRG. The grid is in
  units of the largest coefficient off the identity, so an offset does not
  shrink it. The cost is one evolution of 117 half-sweeps, plus the left
  state and the Gram matrices, in exchange for reaching the levels where
  NH-DMRG stalls
  (every distinct level of smallest real part of that chain up to 16
  sites, 9 of 9 on `"python"` and 8 of 9 on v3 at `maxm=30`; the stored
  pair, a Ritz vector compressed to `maxm`, has to hold all 16 tied
  levels there and passes the certificate at `maxm=64` on both backends,
  not at 30, where the better of it and NH-DMRG's pair is kept with a
  warning). `Many_Body_Chain.get_nh_levels()` exposes the Ritz pairs
  themselves. `tests/test_nh_levels.py`.
- `implicit_evolve_with` (`pyitensor/implicitevol.py`,
  `Chain::implicit_evolve_with`) makes many implicit steps in one call, for
  the eigenvectors at the end of an evolution and not for its curve. A step
  is one half-sweep in place of the two of `implicit_step_with`, the
  direction alternates, the environments of one step are those of the next,
  and the right-hand side, the first residual and the shift share their
  products with H. On `"python"` a real H runs in float64. The bond
  dimension is `maxm`/4 (16 at least, `EARLY_DIM`) up to `EARLY_TAU`=6,
  where the random start fills any bond with levels that die out later. In a
  conserved sector on `"python"` the bonds carry charge labels, each local
  start and right-hand side is kept to the entries of the sector, and every
  split is taken inside the charge blocks (`Evolver(grading=)`); on v3 the
  quantum numbers of the indices do it. Three things make the
  result independent of how the levels spread in Im. The shift is the
  complex <H>. A step is at most `DT_MAX`=6 in the units of the grid, since
  the factor of a level at a distance Y in Im goes to -1 for $b\,Y\gg1$ and
  a lower level gains nothing there. Where the levels cannot be far apart in
  Im the cap is longer, `DT_SPREAD`=18 over the distance: the norms of the
  terms of $H-H^\dagger$ bound it (`_im_spread`), so a chain with a loss on
  one site takes 80 steps in place of 117. And a Ritz value below the level taken,
  with a residual up to `LOW_TOL` of the largest coefficient of H, is
  followed by resolvents at its own value (`_resolve_low`, also for
  `get_nh_levels()`). In exact arithmetic, on random 6-site chains with
  imaginary parts twice the real ones, the lowest level was missed in 17 of
  60 runs with the shift at Re <H>, in 18 of 300 with the complex shift, and
  in none of 300 with all three. `tests/test_implicit_evolver.py`.
- `nh_gs_method="filter"` (`nhfilter.py`, experimental, row `nh.filter`)
  is a second route to the same pair, by a polynomial in place of
  e^{-tau H}. It is described in "The Chebyshev filter on an ellipse"
  below.
- A few pre-existing bugs in the original (pre-refactor) file-based
  backend are deliberately reproduced rather than silently fixed —
  see the call-site comments in `chain_session.h` for both versions.
- `itensor_version` 2, 3 (and `"python"`) expose MPO algebra directly on
  already-built operators: `StaticOperator` supports `+`, `-`, unary `-`,
  and scalar `*`/`/` between two `StaticOperator`s (or a scalar), on top
  of the pre-existing `*` for `StaticOperator*MPS`/`StaticOperator`
  contraction. `A + B` (`Chain::sum_operators`, a public wrapper each
  backend already had internally as a private `sum_mpo()` helper used by
  `custom_exp()`/`evoloperator()`) is a compressed direct sum at the
  tensor-network level: an exact direct sum, truncated once by an SVD
  sweep, at the larger of `maxm` and `mpomaxm` on v3 and `"python"` and at
  `maxm` on v2 and `julia_live` (on v3 `cbe::direct_sum_right_canonical`, after the norm of both
  operands is put on site 1). A sum by the density matrix, as ITensor's
  `sum()`, squares the weights and loses the difference of two close
  operators. v2 still takes `sum()`. This is
  not a MultiOperator-level symbolic sum
  (which already existed, see §4.2, and remains the preferred way to
  combine Hamiltonians before ever building an MPO). It exists for
  combining operators that only exist as already-built `StaticOperator`s,
  e.g. two independently constructed products or exponentials. An MPO
  handle is tied to the site indices of one session, so a `StaticOperator`
  also keeps its recipe: the MultiOperators and the algebra it was made
  with. `cpp_handle` is a property that builds the MPO again when the
  session or its site set changed, with the `maxm`, `cutoff` and `mpomaxm`
  of the moment when the operator was made. `on_chain(chain)` moves it to
  another chain with the same site list and raises a `ValueError`
  otherwise. `groundstate.own_hamiltonian` does this for an H set as an
  MPO, so copies, sectors and a change of backend can use it
  (`tests/test_audit_2026_12_23_interop9.py`). A route that reads the terms
  of H, or shifts H by a number, takes them with
  `staticoperator.symbolic(h)`, the recipe written out: the imaginary-time
  steps, METTS, `exponential`, `applyinverse`, the non-Hermitian solvers,
  `get_krylov_spectrum`, `get_dos` and the biorthogonal evolution. The sum of
  a `StaticOperator` and a number or a `MultiOperator` is built from all the
  terms too. In a conserved sector `trace()` is the trace over the sector,
  by one left environment per charge (`staticoperator._sector_trace`).
  `"julia_live"` has the same algebra on its own MPO class
  (`mpsjulialive/mpo.py`, `mpo_ops.jl`), see "The parity surface on
  `julia_live`" in section 4.6.
- `mpscpp3`-specific: `Chain::gs_energy_generalized`
  (`mpscpp3/chain_session.h`, exposed as
  `Many_Body_Chain.gs_energy_generalized`) solves the generalized
  eigenproblem $H|\psi\rangle=\lambda A|\psi\rangle$ for a Hermitian
  positive-definite metric MPO $A$ via a self-consistent
  Lagrange-multiplier iteration: each outer iteration builds the MPO
  $H-\lambda A$ (`sum_mpo()`) from the current $\lambda$ estimate, sweeps it
  with ITensor v3's own `dmrg()` for a single length-1 `Sweeps` step
  (looping outer iterations by hand rather than handing the whole
  schedule to one `dmrg()` call, since $\lambda$ must be updated between
  sweeps — noise is halved off partway through exactly like `nhdmrg()`'s
  own per-sweep loop above), then updates $\lambda$ to the swept state's
  generalized Rayleigh quotient
  $\langle\psi|H|\psi\rangle/\langle\psi|A|\psi\rangle$. A line-for-line
  port of `pyitensor/dmrg.py`'s `dmrg_generalized` (§4.5) against real
  ITensor v3 calls instead of the hand-rolled two-site sweep pyitensor
  uses; `mpscpp2` has no analogous session method yet, so
  `itensor_version=2` still raises `NotImplementedError`. See
  `examples/groundstate/dmrg_generalized_benchmark`, which heads all
  three available routes (pyitensor, v3, and `algebra/arpacktk.py`'s
  pre-existing ARPACK-mode-2 `mpsiram_generalized`) up against each
  other on the same test problem — v3 is consistently the fastest of the
  three at the (small) sizes benchmarked there.
- `mpscpp3`-specific: `Chain::nhdmrg_generalized` (exposed as
  `Many_Body_Chain.gs_energy_generalized` for a non-Hermitian
  `self.hamiltonian`) is the non-Hermitian counterpart of the bullet
  above, generalizing `Chain::nhdmrg` (§4.4's own NH-DMRG bullet) the
  same way `gs_energy_generalized` generalizes plain `gs_energy()`.
  Since the metric $A$ is Hermitian, $(\lambda A)^\dagger=\bar\lambda A$,
  so the same self-consistent Lagrange-multiplier trick carries over
  with a *complex* $\lambda$ and *biorthogonal* (not plain) expectation
  values: each outer iteration shifts both $H$ and its precomputed
  adjoint $H^\dagger$ by $\lambda A$/$\bar\lambda A$ respectively, runs
  one ordinary NH-DMRG sweep (a new private `nhdmrg_one_sweep` helper,
  factored out of `Chain::nhdmrg`'s own loop body) against the shifted
  pair, then updates $\lambda$ to
  $\langle\psi_L|H|\psi_R\rangle/\langle\psi_L|A|\psi_R\rangle$. Because
  `nhdmrg_one_sweep`'s two-site solve is hand-rolled directly against
  `arnoldi_smallest_real`/manual ITensor contractions rather than a call
  into ITensor v3's own `dmrg()`, it does *not* need
  `gs_energy_generalized`'s own short-chain guard (confirmed directly, a
  2-site chain runs it without aborting) — a real asymmetry between the
  two `mpscpp3`-specific bullets in this section, not an oversight.
  Pyitensor gained the identical algorithm first (`nhdmrg.py::
  nhdmrg_generalized`); `mpscpp2` still has no analogous session method
  for either backend's non-Hermitian generalized solver.

#### The Chebyshev filter on an ellipse (`nhfilter.py`)

In this section we will now see the second route to the non-Hermitian
ground pair, `nh_gs_method="filter"`, on `itensor_version=3` and
`"python"`. It is experimental (row `nh.filter`), and the default stays
`"imaginary_time"`. On `julia_live` it runs on a copy
of the chain on `"python"` (`mpsjulialive/twin.py`), with a warning, and the
pair comes back to the chain.

The question is the same as for imaginary time: how do we project a
random state onto the level of smallest real part of a general
non-Hermitian H, with no PT symmetry and no H^T = H? Imaginary time
multiplies the weight of each right eigenvector by e^{-tau E_n}. A
polynomial p(H) multiplies it by p(E_n), so a p that is large at the
wanted level and small on the rest of the spectrum does the same job,
with a degree in place of a time. For a spectrum inside an ellipse with
foci c +- d the scaled Chebyshev polynomial T_K((z-c)/d)/T_K((gamma-c)/d)
is the best such p. Every level inside the ellipse through the unwanted
spectrum is damped by rho(E)/rho(gamma) per degree, where rho(z) = |w|
with w + 1/w = 2(z-c)/d labels the confocal ellipse through z. Each step
of the three-term recurrence (Saad's scaled form) is one sum of three
MPS, H x_k, x_k and x_{k-1}, cut once by the random sketch (section 4.17).

The route, pass by pass:

1. A sketched Arnoldi of 16 vectors from a random MPS outlines the
   spectrum.
2. The ellipse. The target gamma is the Ritz value of smallest real
   part. The left vertex a is the real part of the (p+1)-th Ritz value.
   Every value seen right of a is unwanted. The foci are complex and
   free: Nelder-Mead minimizes the damping per degree from three starts
   (the box of the unwanted values, the same along their principal axes,
   and the box made symmetric about Im gamma). So the ellipse may be
   tilted and off the real axis, and nothing assumes a spectrum
   symmetric about it. Three constraints hold it: the semi-minor axis is
   at least 0.1 of the semi-major one (on a real spectrum the optimum is
   a segment, and a non-normal H amplifies directions just off it), no
   converged level between gamma and a may grow faster than gamma, and no
   point just left of gamma, over the whole band of Im seen, may be
   damped against gamma. The last one, the guard, is what keeps a level
   that no Ritz value has found yet: without it the filter converged to a
   higher level of the random chain at 12 sites. Where the levels spread
   far in Im next to gamma it allows no damping at all (the PT chain at 60
   sites found no Ritz pair), so it is kept only while it costs at most
   twice the degree of the ellipse without it.
3. A block of p = 3 vectors (with p = 2 v3, where a step is cut twice,
   found no accepted Ritz pair of the random chain, and `"python"`
   converged to a higher level of it once) is filtered to the degree that damps the unwanted values by 10 (16 to
   64), and the last q = 2 iterates of each go to a Rayleigh-Ritz with
   exact overlaps. The residuals of the Ritz
   pairs come from <i|H^dagger H|j> on `"python"`, with nothing
   truncated, and from sketched sums at 2 maxm on v3.
4. The pair is taken as `nhlevels.ground_pair` takes it
   (`_select_ground`, the tie window). The pass of best progress is kept,
   where progress means a lower level first and a smaller residual
   second. With the residual alone, a higher level that converged early
   held the best pass of the random chain on v3, and the route returned
   it 0.57 off with a residual that passed. Two Ritz values of two passes
   are one level when they are closer in the complex plane than 10 times
   their residuals, and two levels are ordered by real part only beyond
   the sum of their residuals and the tie window, the radius of the disk
   that holds each level. Between a certified and an uncertified pair the
   certified one is kept, unless the other is lower beyond that sum. A
   window in real part alone merged a lower level accepted at 1e-3 with a
   higher one 0.26 away in Im, on the PT chain in a field 5e-3 at 10
   sites, and the route returned the higher one, certified and silent, in
   6 of 8 starts on each backend. The block restarts from the picked
   vector and the lowest Ritz vectors.
5. The passes stop at 0.1 of the certificate's tolerance, below 0.2 of
   it at a pass that does not halve the residual, or when two passes
   gain nothing (a stall). Three things hold a stop. A Ritz value below
   the pair beyond its residual, at a relative residual from the
   tolerance to 3e-2 that still drops, may be a lower level the filter
   has not converged yet (the hold). The residual of the pair must be
   below 0.01 of its distance to the closest other Ritz value, since the
   eigenvector mixes with that level by about their ratio. Next to a Ritz
   value within the tolerance in real part, other than the conjugate of
   the pair, the stop is at 1e-3 of the tolerance, since a level closer
   still may have no Ritz value yet. When such levels fill the block, it
   grows to two more than them, up to 8 vectors, one new vector random.
   The case is the 6-site PT chain in a field 5e-5, where four levels lie
   within 1e-4 in real part: a block of 3 held E0 +- i gamma and a mix of
   the two real levels, and the route returned E0 -+ i gamma, certified
   and silent, in 13 of 16 starts. A pass after one without gain, and a
   pass near the tolerance, runs at the smallest degree.

The left state is conj(psir) when `canonical.is_complex_symmetric(H)`
proves H^T = H. Otherwise the same filter runs under H^dagger from
conj(psir), with the target fixed at conj(theta), and the left Ritz
vector closest to conj(theta) is taken, within the window the one that
pairs best with psir. A left run that ends above 1e-2 runs again from a
random start, since conj(psir) is the left eigenvector only when
H^T = H.

The verdict is the certificate path of the imaginary-time route: the
truncated certificate routes, `nhdmrg.measure_exact` is the stored
certificate and the warning, and `nhdmrg.store_nh_pair` stores. Every
switch of route warns (`UserWarning`), and every warning about the pair
returned is a `RuntimeWarning`. The cases, in order:

- The filter raises (no left Ritz pair accepted): the imaginary-time
  route runs, with a warning naming the switch.
- A Ritz value lower than the pair was left unresolved by the hold, a
  certified pick lower than the pair lay inside the two residuals, or the
  right run stalled while `maxm` holds every state of the chain: the
  imaginary-time route is asked. Its pair is kept when it is certified and
  lower than the filter's beyond 1e-6 of the scale, or the same level with
  a smaller residual; when it confirms the filter's real part, the
  filter's pair is kept. When the unresolved value still lies below both
  pairs, or the other route did not confirm, a warning says that a lower
  level may exist. A pair of the other route for a level the filter did
  not converge warns when a Ritz value of the filter lies closer to it
  than 10 times its residual: its state may mix with that level (on the
  6-site PT chain in a field 5e-5, <Sz_total> = -0.91 to -0.998 for -1 at
  certificates of 2e-5 to 9e-5).
- The pair is certified and no Ritz value lies below it, but the lowest
  product state does (`_sector_product_bound`): the random starts can miss a
  level that lives in a few states, as the vacuum of fermions. The
  imaginary-time route is asked, and its pair is kept when it is certified and
  lower.
- The pair misses the certificate with both runs stalled on one level and
  `maxm` truncating: the pair is kept, and the warning says that `maxm`
  truncates the states and that raising it may lower the residual.
  `maxm` is named only there, where the truncated certificate is the
  limit.
- Any other miss: the imaginary-time route runs, and the pair of smaller
  exact backward error is kept, with a warning naming the switch. A pair
  of that route that lies above the filter's beyond both residuals is not
  taken, and the filter's pair is kept with a warning naming both. An
  exception in that route keeps the filter's pair, warned.

On top of that the route warns when kappa b^2 times the scale over the
gap is not below the tolerance, with kappa = ||l|| ||r|| / |<l|r>| and b
the backward error, and marks the pair unconverged. The reason for this is
that the two-sided quotient <l|H|r>/<l|r> has an error of second order in
the residuals, |dE| <= |<rho_l|S|rho_r>|/|<l|r>| with S the reduced
resolvent, about 1/gap. The gap is the distance to the closest other Ritz
value of the right run. On the non-reciprocal t-V chain kappa grows
exponentially with the length (the skin effect).

What the selection, the holds and the questions to the other route buy,
on the chains where a review found the route returning a higher level,
certified and silent (D22, `maxm=32`, several starts each, "silent wrong"
meaning a level other than the lowest, or on the 6-site chain a state off
by more than 1e-3 in <Sz_total>, with no `RuntimeWarning`):

| chain | before: silent wrong, `"python"` / v3 | after: silent wrong, warned, `"python"` / v3 |
|---|---|---|
| PT chain in a field 5e-3, 10 sites | 6 of 8 / 6 of 8 | 0, 0 of 16 / 0, 0 of 16 |
| 6-site PT chain in a field 5e-5 | 8 of 8 / 8 of 8 | 0, 2 of 16 / 0, 6 of 16; v3 in one process 0, 35 of 96 |
| random couplings, rng 37, 8 sites | 2 of 10 / 2 of 10 | 0, 2 of 20 / 0, 0 of 20 |
| 25 random chains, 8 to 10 sites | 0 of 25 / 0 of 25 | 0, 0 / 0, 2 |
| the 12-site gate chains above | 0 of 24 / 0 of 24, warned 6 / 8 | 0, 7 / 0, 10 |
| PT chain, no field, 10 sites | 0 of 3 / 0 of 3 | 0, 0 of 6 / 0, 3 of 3 |

The cost is the other route, asked in 40% of these solves, so a solve at
8 to 12 sites takes 2 to 5 times longer (the PT chain in a field 5e-3: 1.3
s before, 4.6 to 5.9 s after). At 60 sites nothing changes (`"python"`:
the Heisenberg chain 72.7 s against 74.3 to 76.4 s, the PT chain 88.8 s
against 93.1 to 93.5 s, the same certificate). The warnings on the plain
PT chain are false alarms: the levels E0 and E0 +- i gamma, tied in real
part, look the same to the residual disks as a lower level the filter did
not separate.

v3 has no session call that returns a sketched sum with an MPO term, so
there a step is the sketched apply followed by the sketched sum: two
truncations per step in place of one.

What the route costs, and where. All numbers are from D22, one core, BLAS
on one thread, `maxm=32` unless said, seed 0. The error is |E - E_exact|
where an exact level is known (ED, free fermions for the PT chain, the
gauge map of the non-reciprocal t-V chain onto a Hermitian one with
hopping sqrt(t_r t_l)). The certificate is the exact two-sided relative
residual (`measure_exact`), tolerance 1e-4.

The first version of the route spent most of its time in the Ritz
residuals and in the overlaps. On the Heisenberg chain with 0.3i Sz_0 it
took 14.6 s, 74.7 s and 155 s at 20, 40 and 60 sites. The sketched
residuals at 4 maxm were 51 to 58% of that, and every overlap went
through the ITensor contraction of `inner()`, 6.5 ms each at 40 sites for
about 1 ms of arithmetic. Three changes took the 60-site solve to 72 to
74 s, at the same certificate: the overlaps and <i|H|j> on the site
arrays (`mpsalgebra.overlap_matrix`), the Ritz residuals from
<i|H^dagger H|j> with nothing truncated (0.54 to 0.88 of the sketched
ones at 2 maxm, and not low), and q = 2 kept iterates in place of 3. The
stops near the tolerance (a pass near it runs at the smallest degree,
and a pass below 0.2 times it that does not halve the residual stops)
took the 60-site solve at `maxm=64` from 397 s to 296 s, at a
certificate of 1.7e-5 and 1.9e-5: before them two passes of degree 64
and 19 after a residual of 1.6e-5 gained 1.2 times together. What is left is the sketched sum of each step, about 60
ms at 60 sites and 380 ms at `maxm=64` (60% to 70% of a solve), and the
residuals (15% to 20%). The prototype that this route replaced took 647 s
on the same chain, all 40 passes at the floor of `maxm`.

At 60 sites on `"python"`, against the imaginary-time route on the same
chain. The stops near the tolerance act only once the right run is
below 0.2 times it, so they are inert on every row but the Heisenberg
row at `maxm=64`, which ran with the stop at 0.5 times the tolerance.
The rows at `maxm=32` of the first two chains are three random starts,
the others one:

| chain | maxm | filter: error, certificate, time | imaginary time: error, certificate, time |
|---|---|---|---|
| Heisenberg, 0.3i Sz_0 | 32 | -, 2.7e-4, 71 to 74 s | -, 2.9e-4 to 3.0e-4, 87 to 88 s |
| | 64 | -, 1.9e-5, 296 s | -, 2.0e-5, 367 s |
| PT chain | 32 | 4.6e-5 to 5.7e-5, 6.6e-3 to 7.4e-3, 85 to 111 s | 7.0e-5 to 9.0e-4, 6.9e-3 to 3.5e-2, 382 to 389 s |
| | 64 | 1.9e-7, 6.4e-4, 828 s | 2.0e-7, 6.9e-4, 1880 s |
| non-reciprocal t-V | 32 | 1.5e-2, 0.43, 714 s | 0.55, 10.3, 579 s |
| | 64 | 3.8e-2, 0.21, 3365 s (the imaginary-time pair) | 3.0e-2, 0.14, 2620 s |

On v3 at `maxm=32` the filter takes 90 s on the Heisenberg chain
(certificate 2.7e-4, against 111 s and 2.9e-4 by imaginary time) and
134 s on the PT chain (error 7.6e-5, certificate 7.5e-3, against 1152 s,
6.5e-4 and 2.6e-2). On the non-reciprocal t-V chain its two runs end on
two levels, the imaginary-time route runs, and its pair is kept, 8.4e-2
off (the filter's was 6.7e-2 off), in 1719 s; the imaginary-time route
alone took 1526 s to a pair 0.38 off (certificate 2.5).

Every pair above the tolerance warns. The non-reciprocal t-V chain is the
skin effect: its right eigenvector is the Hermitian ground state times
exp(g sum_j j n_j), so kappa grows exponentially with the length (3.9 at
20 sites, 260 at 40, 2e4 to 2e5 at 60). Its residual does not fix the
level there. At 40 sites the filter's pair has a certificate of 7.9e-3
and is 2.3e-3 off the level, the imaginary-time pair a certificate of
1.9e-3 and 1.2e-2 off. At 60 sites the filter's two runs end on Ritz
values that differ by more than the residuals allow, so the
imaginary-time route also runs (576 s of the 714 s), and the filter's
pair is kept by its smaller backward error. At `maxm=64` the right run
reaches 4.7e-5 and its value is 5.7e-3 off the level, but the left run
stops at 1.5e-3: the left eigenvector is the Hermitian ground state times
exp(-g sum_j j n_j), piled up at the other edge. The imaginary-time route
then runs (2640 s), and its pair is kept by its smaller backward error
(4.8e-4 against 1.0e-3), although it is 3.8e-2 off the level. On this
level the backward error does not order the errors of the eigenvalue. No
route certifies that level in float64 at these bond dimensions.

At 12 sites, three random starts each, `"python"` and v3 (error |E -
E_ED|, certificate, time; the imaginary-time route on seed 0 for
comparison):

| chain | filter, `"python"` | filter, v3 | imaginary time, `"python"` |
|---|---|---|---|
| PT chain | 5e-11 to 9e-11, 6e-6 to 9e-6, 2 s | 5e-11 to 1.1e-5, 6e-6 to 9.1e-4, 2 to 13 s | 1.4e-7, 7.0e-6, 6 s |
| phase chain | 2e-10 to 3e-10, 6e-6 to 8e-6, 6 s | 1e-10 to 3e-10, 4e-6 to 9e-6, 5 s | 1.0e-8, 5.9e-5, 15 s |
| random couplings | 2e-9 to 6e-9, 3.8e-5 to 4.2e-5, 10 to 16 s | 5e-10 to 2.7e-7, 1.6e-5 to 7.7e-4, 10 s | 6.2e-9, 2.0e-4, 30 s |
| non-reciprocal t-V | 7e-11 to 2e-10, 4e-6 to 8e-6, 2 s | 1e-10 to 4e-10, 3e-6 to 1e-5, 1.5 s | 9.7e-9, 1.5e-6, 9 s |
| Hatano-Nelson, 10 sites | 1.3e-3 to 1.6e-2, 2 to 8, 20 s | 1.6e-2 to 1.8e-2, 2 to 6, 39 s | 1.5e-2, 2.0, 16 s |

One start of v3 on the PT chain and one on the random chain end above the
tolerance with a warning. The Hatano-Nelson chain (t_r/t_l = 0.05) has
kappa of 1e6 and no route certifies it; every pair warns.

The chains with neither PT symmetry nor H^T = H, at 12 sites against
ED, three starts, both backends: an XXZ chain with complex Jz, a chain
with complex second-neighbor terms, and a spinful chain of 6 sites with
complex onsite energies and non-reciprocal hopping. The filter reaches
certificates of 1.3e-6 to 6e-6 on the first, 5e-6 to 7e-6 on the second,
in 0.7 to 3 s, against 1.3e-6 and 2.9e-6 by imaginary time in 3 to 12 s.
On the spinful chain `maxm=32` limits the pair, and both routes stop at
a certificate of about 1.2e-3 with a warning (filter 4 to 5 s, imaginary
time 23 to 68 s).

The errors of the eigenvalue in these tables do not compare the two
algorithms. The imaginary-time route read its energy as <l|H r>/<l|r>
with H r a truncated apply, which is off at first order in the
truncation. With the exact sandwich the same pair is 1.2e-8 against
6.6e-12 off on the XXZ chain, 1.5e-8 against 1.6e-12 on the
second-neighbor chain, and 1.6e-5 against 1.4e-9 on the non-reciprocal
t-V chain at 20 sites. Both routes now take the exact sandwich
(`overlap_aMb_operator`, `nhlevels.ground_pair` and
`nhfilter.ground_pair`). On the imaginary-time route at 10 sites, two
starts on each backend, the stored E moved from 6.6e-5 to 1.0e-8 off on
the Hatano-Nelson chain at t_r/t_l = 0.2 (kappa 148, `maxm=32`), from
3.5e-6 to 1e-10 off on the non-reciprocal t-V chain, and from about
1.5e-8 to 2e-11 or less on the chain with random couplings (both at
`maxm=16`), at the same certificate. At equal certificate the filter is faster, not
more accurate.

How good is kappa times the backward error b as a bound? To first
order it bounds the error of a Rayleigh quotient of the right state
alone. For the exact two-sided quotient it is loose: over the filter's
pairs of all the tables above the relative error is below kappa b in
every row, by 1e3 to 1e5 on a well-conditioned level (the random chain at
12 sites: 1.3e-9 against 8.6e-5) and by 4e4 on the PT chain at 60 sites
(2.7e-6 against 0.1). As a warning it fired on 35 of 468 certified pairs
on the right level (kappa up to 148, the error at most 0.3 kappa b, median
2e-6 kappa b). The warning reads kappa b^2 times the scale over the gap
instead, the second-order error of the two-sided quotient, and it fires
on none of them. Neither number sees a wrong level: of the 29 certified
pairs on a higher level that the route returned before the selection of
step 4 and the holds of step 5, kappa b warned on 2 and kappa b^2 on none.
A wrong level is a matter of the selection, not of the condition.

The Heisenberg chain with 0.3i Sz_0 at 100 sites and `maxm=64` on
`"python"`: E = -44.0761431 + 5.9e-8 i, certificate 5.3e-5, in 12 passes
and 1082 s; on v3 -44.0761431 - 1.3e-7 i, certificate 5.4e-5, 1633 s.
The imaginary-time route on v3 gives -44.0761504 at a certificate of
6.5e-5 (Triton, 1552 s). The two filter pairs, with two different
truncations of a step, agree to 3e-10 with Im below 2e-7. The
imaginary-time value is 7.3e-6 lower, the size of the first-order error
of its truncated quotient, and the prototype of this route, 3.3e-4 lower
with Im 5.6e-4, was not the level. So the level is -44.0761431.

Under JAX (`backend.set_backend("jax")`) every sketched sum of the
route runs as one jitted kernel per site, over bonds padded to multiples
of 8 (`sketch.DEVICE_BOND_STEP`) and term counts padded with zero states,
both exact, and an overlap matrix as one `lax.scan` over the sites
(`mpsalgebra._overlap_scan`, `OVERLAP_SCAN`). The random draws keep
NumPy's order and go to the card in one transfer. The QR of the samples
and the eigh of the Gram matrices stay on the host by default
(`backend.set_sketch_factor("host"|"device")`), the author's pick of
2026-12-19 over an "auto" as in KPM: on the A2000 the factor on the card
was 3 times slower (96 s against 32 s, 30 sites, `maxm=32`), and no card
with fast float64 has been timed. `OVERLAP_SCAN` stays on, also the
author's pick: it saves 50 to 90 s in a first solve and costs at most 5%
in a second one at `maxm=64`. The NumPy path is bit for
bit the one before, at the same speed. On the RTX A2000 of D22,
Heisenberg with 0.3i Sz_0, NumPy on one core against the card, the first
solve of a process and the second in brackets:

| sites, `maxm` | NumPy | JAX on the card |
|---|---|---|
| 12, 32 | 1.07 s | 129 s (4.7 s) |
| 30, 32 | 16.7 s | 176 s (32.2 s) |
| 60, 32 | 73 s | 276 s (131 s) |
| 30, 64 | 71.0 s | 308 s (70.7 s) |
| 60, 64 | 295 to 303 s | 518 s (264 s) |

So the card wins from `maxm=64` at 60 sites, at the float64 rate of this
card, which is 1/28 of a V100's. The first solve compiles 1100 to 2600
programs; `backend.set_compile_cache(dir)` keeps them between processes
(a second process at 30 sites, `maxm=32`: 49 s against 177 s). The
second solve at 30 sites, `maxm=32`, spends 13.8 s waiting on the card at
the host syncs, 5.4 s in dispatch, 3.7 s in the host QR and eigh and 2.2
s in transfers. The energy is NumPy's to 1e-14 at 12 sites and to 1e-10
to 3e-10 at 30 and 60. That is the rounding floor of the iteration, not a
device error: the kept bond dimensions are the same at every one of the
11,371 truncations of the 30-site solve, and a change of 1e-16 in one
coupling moves NumPy's own energy at 60 sites, `maxm=64`, by 3.5e-10
(`tests/test_sketch_device.py`).

`tests/test_nh_filter.py`.

### 4.5 The pure-Python backend (`pyitensor/`)

`pyitensor/` is a from-scratch, pure-Python/NumPy/SciPy reimplementation
of exactly the ITensor v3 API subset `mpscpp3/chain_session.h` uses: an
`Index`/`ITensor` tensor core, the same eleven site types, an `AutoMPO` term
compiler with its own Jordan-Wigner threading, MPS/MPO algebra, two-site
Lanczos-based DMRG (ground and excited states via the overlap-penalty
method), two-site Krylov-based TDVP, and a `chain.Chain` facade exposing
the identical method surface as the compiled backends' `self._session`.
Because of that shared surface, every call site elsewhere in DMRGPY that
accepts `itensor_version in (2, 3)` treats `"python"` as a third,
always-available option with no separate code path.

It exists so DMRG/TDVP work with zero compiler/pybind11 dependency, at
the cost of being slower than compiled ITensor by default (no
block-sparsity, no JIT) — see §5 for how much slower in practice, and how
`numba`/`jax` narrow that gap. It is also the backend a chain gets by
default when no C++ extension is compiled (§4.3), which is every `pip
install`.

**The Davidson local solve, and where it stopped short.** Since
2026-10-25 the two-site ground-state and excited-state solves of
`pyitensor/dmrg.py` are a diagonally preconditioned Davidson
(`_davidson_ground_state`), not the 200-step Lanczos solve before. Two ways
it stopped short were found on 2026-11-07, each as an older audit test that
failed. First, on a nearly diagonal H the correction (D - theta)^-1 r is
almost the current vector and vanishes after orthogonalization; the solve
took that as convergence and stopped with a residual of 5e-4 on energies of
1e-2 (a field-polarized S=1 chain), so the excited states were 1e-5 to
6e-5 above ED. It now takes the residual itself as the next direction and
stops only when that lies in the basis too. Second, and left open: a solve
from a random start can stop at an excited state of a sector H conserves
when the ground state's component in it is tiny, since the residual stop
does not see it and no later sweep grows it. A 3-site flux ring of spinless
fermions at mu=3 ended at the one-particle state 1.2679 instead of the
vacuum in about 1 of 40 starts, on the code before and after, which seed
and process history decide; stronger first-sweep noise made it worse (15 of
120 at 1e-3). Converging the first sweep fully (20 steps per bond) cured it
there but broke the decoupled surrogate dimer of `tests/test_ysr_parity.py`,
whose two bath parities are conserved one by one: the first solves then
collapsed onto the even state with both baths flipped, 0.034 Delta above
the ground state, and the dI/dV came out at half the ED value. So that
budget was not kept. `groundstate.best_gs` now clears the session's state
before each of its n solves, which were all the same solve before, and is
how the flux-ring test gets its ground state. Pinned by
`tests/test_python_davidson_robustness.py`. The padding strip of one-site
TDVP (`chain._strip_sweep`) also changed the same day: it dropped exactly
zero singular values, which svd.py's Gram route has not returned since its
kept block is refactorized by a thin SVD (`ec2e2eb`), so a padded state kept
its padding and left the unpadded run by 8.9e-8. It now drops weights below
`_STRIP_CUTOFF` = 1e-28 (s below about 1e-14 of the largest).

**A real Hamiltonian runs in float64.** Since 2026-12-06 a ground-state
solve (`Chain.gs_energy`), the excited states, the band-edge bound
(`_maximum_energy`), the KPM recursion, the state-averaged excited states
and the four-point tensor of a real H from a real state run inside
`backend.real_arithmetic()`, where `backend.asarray` keeps a real
array float64 instead of making it complex128. The operator is made real
by `chain._real_mpo`, which refuses a bond whose real span is smaller than
its dimension rather than cutting it, so no weak channel is lost, and the
state is made complex128 again before it leaves the solve, so nothing
downstream sees a float64 array. A complex H, operator or state keeps the
complex route. The ground state of a sector runs in float64 on the dense
and on the block-sparse route; the dense one takes a real penalty MPO, and
settles the state in its sector before it is made complex. The excited
states, the band edges and the KPM recursion of a sector run in float64
when that state is real, and so do the static METTS samples on plain TDVP
steps when the bases of the collapse are real.
`chain.REAL_ARITHMETIC = False` turns the route off. Two rules keep
it safe: real arithmetic is turned on only where every
input of the sweep is real, and a store that may receive the values of
several arrays is allocated by `backend.zeros_for(shape, arrays)`, never
with the dtype of one of them, since NumPy drops the imaginary part of a
complex value written into a real array. The gain is about a factor 2 (the
100-site Heisenberg chain at `maxm=128`, 171 s to 59 s), at the same
energy to 1e-12 (`tests/test_python_real_arithmetic.py`). The TASK export
gives a real state the real MPO of H, so its tangent space stays real.

**The ground-state sweep.** Four changes of 2026-12-06 make it 1.3 to 1.6
times faster, each with a limit that is easy to cross. The Davidson basis
lives in two row stores of `niter` rows, allocated with `zeros_for` so
that a real solve stays real. `dmrg()` hands the right environments of its
backward half-sweep to the next sweep in a dict it owns, never keyed by
`id()` (a freed tensor's id is reused), and not where H changes between
sweeps (`dmrg_generalized`). The local solves use the matvec plan in which
the vector is never transposed (`two_site_heff(..., in_place=True)`); time
evolution keeps the old plan, since the stiff Lindbladian of
`test_lindblad.py` cancels to 1e-8 of its terms near the steady state and
moved by 3e-3 with the new sums. The split is the thin SVD with no Gram
attempt (`_DMRG_SPLIT_GRAM`); the density-matrix split was 16% faster but
rotates the kept vectors of small singular value s by about
eps (s_max/s)^2, and the real-gauge residual of an NRG head went from
8.8e-12 to 1.7e-10.

**MPO construction (`mpobuilder.py::to_mpo`).** Every operator this
backend touches — the Hamiltonian, but equally every `vev`/correlator/
time-evolution vertex — is built here, and it is worth knowing what
changed. The original construction turned each `HTerm` into its own
exact bond-dimension-1 MPO and block-diagonally concatenated all $T$ of
them (`mpsalgebra.sum_many`), then ran one bidirectional truncating sweep
to compress. That reached the right operator at the right *final* bond
dimension — the textbook constant 5 for a nearest-neighbour Heisenberg
chain — but only by passing through an intermediate of bond dimension
$T \approx 3(L-1)$, so the compression sweep ran $O(L)$ truncating SVDs
on $O(L)$-sized matrices: **$O(L^4)$**. Measured on an $S=1/2$ Heisenberg
chain at the defaults (`maxm=30`, `nsweeps=15`, threads pinned), one
`gs_energy(mode="DMRG")` scaled as $\sim L^{3.7}$, and at $L=100$ spent
95% of a "ground state calculation" building the Hamiltonian and 5%
solving it (the DMRG itself scaled linearly, i.e. correctly).

`to_mpo` now assembles the MPO **directly as a finite-state machine** over
the terms' partial products — the shape ITensor's own
`toMPO(...,{"Exact",true})` produces. Each term, once `HTerm.resolve()`
has spelled it out as one matrix per site (Jordan-Wigner strings
included), occupies sites $[\mathrm{first},\mathrm{last}]$, and across
any bond is in one of three situations, which are the machine's states:
not started (**I**), finished (**F**), or one **partial** state per
*distinct* left-partial product among the terms straddling that bond.
Sharing partial states between terms is what compresses, and creates no
spurious paths: sharing a state *means* the prefixes are identical, so
following one term's prefix into another's suffix just reproduces that
other term. The two sweeps are kept, now purely to honour the caller's
`cutoff`/`maxdim` and to squeeze out redundancy prefix-sharing cannot see
(suffix sharing, linearly dependent channels); they are cheap because the
incoming bond dimension is now $O(1)$. The first is exact (`cutoff=0`) and
only the return sweep truncates: a truncating sweep over the machine as
built weighs each channel from the left, where the identity channel's weight
dominates although that channel is dead at the right boundary, so a relative
cutoff of $10^{-14}$ made a lone `1e-7*Sz0` the zero MPO and built a
Heisenberg chain in units of $3\times10^{-7}$ 89 to 95 per cent wrong
(2026-09-24 third pass, finding 13). After the exact left-canonicalizing
sweep the truncation sees true operator-Schmidt values, and the final bond
dimension is unchanged.

The build runs at unit scale since the 2026-09-25b pass: an operator whose
largest coefficient is below 1 is built at the power of two that brings it
into $[1,2)$ and one tensor is scaled back (`_unit_scale_up`, the rule of
v2/v3's `to_mpo_unit()`), and at 1 or more the unscaled path runs byte for
byte. The machine's identity channel carries $O(1)$ entries whatever the
coefficients, so the roundoff the two sweeps leave there is an absolute
error, about $10^{-16}/s$ relative for an operator at scale $s$, and whether
it comes out as exact zero depends on the BLAS: on numpy with OpenBLAS a
Heisenberg chain written at $s=10^{-7}$ came out $1.1\times10^{-9}$ off
relative to itself and at $s=2^{-40}$ $2.5\times10^{-4}$ off, and
$\lVert(sH)|u\rangle\rVert/s$ for a fixed random MPS read 1.432 at
$s=10^{-16}$ against 0.897242774928 at $s=1$, while MKL rounded those
entries to zero and hid it. Both are at roundoff at every scale now
(2026-09-25b record, finding 30).

Two rules in there are load-bearing. A term's **coefficient goes on its
transition into F**, never earlier, so terms differing only by a
coefficient still share every partial state. And transitions into F
**accumulate** while structural transitions are **assigned**: two
syntactically identical terms trace the very same path, so their
coefficients must sum, but their shared structural transitions must not
be written twice.

Same operator, same final bond dimension, and a build that is now
$O(L^2)$ rather than $O(L^4)$ — the machine itself is $O(L)$, and what is
left of the square is `HTerm.resolve()` spelling each of the $O(L)$ terms
out over all $L$ sites, which is cheap (small dense per-site matrices) but
real. `to_mpo` in isolation (min of 5, threads pinned, nearest-neighbour
Heisenberg; the host was under unrelated load, so read the ratios rather
than the absolutes):

| $L$ | old | new | speedup |
|---|---|---|---|
| 20 | 0.125 s | 0.027 s | 4.6x |
| 40 | 0.663 s | 0.029 s | 22.7x |
| 60 | 2.96 s | 0.119 s | 24.8x |
| 100 | 24.6 s | 0.235 s | **105x** |

The previous construction is kept as `_sum_of_term_mpos`, as the
independent reference the machine is checked against over a zoo of term
shapes in `tests/test_mpo_automaton_builder.py`. That rewrite also fixed
a real bug in it: on a **one-site** chain there were no bonds to sweep,
so the concatenation was returned uncompressed and all but the last term
was silently dropped ($0.8 S^z + 0.6 S^x$ came back as $0.6 S^x$ alone).

**MPO application (`mpsalgebra.py::_apply_chain`, behind `applyMPO` and
`nmultMPO`): build exactly, compress afterwards.** This used to be a
"zip-up" in the sense of Stoudenmire & White, New J. Phys. 12, 055026
(2010), §3.2 — one left-to-right sweep contracting `K` against `X` site
by site and SVD-truncating each cut to `cutoff`/`maxdim` before moving
on — and the docstring claimed the result was therefore "exact up to
cutoff/maxdim". It is not, and the gap is not a tolerance. At cut $i$ the
left side of that SVD is orthonormal (it is the previous $U$), but the
right side is the *not-yet-contracted* product of `K`'s and `X`'s
remaining tensors, and the product of two right-canonical chains is not
itself right-canonical: right-canonicity of each factor gives
$\sum_{s,s',a_R} K K^* = \delta_{a_L a_L'}$, whereas the product needs
the finer $\sum_{s',a_R} K K^* = \delta_{a_L a_L'}\delta_{s s_2}$, which
nothing supplies. So the singular values being truncated are not the
Schmidt values of the exact product, and discarding the smallest of them
is not the 2-norm-optimal truncation. Measured (2026-09 audit, finding
#13): applying an 8-site Heisenberg $H$ to its own ground state, whose
exact $H|\psi\rangle$ has Schmidt rank `[2,4,8,16,8,4,2]` — so
`maxdim=16` discards *literally nothing*, the 17th singular value being
0.0 at every bond — the zip-up still lost 9.4e-05 in 2-norm, against
1.6e-14 at `maxdim=32`. The sweep now truncates nothing (and splits with
a QR rather than an SVD, since no singular values are wanted), and the
caller's `cutoff`/`maxdim` are enforced afterwards by one truncating
right-to-left `position()` sweep over the finished chain — the gauge in
which discarding the smallest singular values *is* the optimal
truncation, the same recipe and the same reason as `sum_many()`'s own
`position(1)`-then-`position(n)`. The exact sweep's cut dimensions run up
to `dim(K-link)*dim(X-link)` instead of `maxdim`, so this costs: measured
in isolation on a 10-site Heisenberg chain at `maxdim=30` (20 chained
`applyMPO`+`sum` pairs, min of 7, one BLAS thread, taskset-pinned)
0.241 s → 0.258 s, i.e. 1.07x, and it grows with the gap between the
exact product's bond dimension and `maxdim`. `_apply_chain`'s own
docstring records the larger end-to-end figures the change was measured
at, on a KPM dynamical correlator: 1.30 s → 1.82 s at 12 sites,
`maxm=kpmmaxm=30`, and 9.9 s → 13.5 s at 16 sites, `maxm=kpmmaxm=60`,
i.e. ~1.4x — the cost to budget for on a repeated-application workload,
rather than the 1.07x of the micro-benchmark above.
The numbers this moves are *everything* on this backend that applies an
MPO — `applyoperator`, `vev(..., npow>1)`, `gs_energy_fluctuation()`, the
KPM Chebyshev recursion, CVM, `apply_inverse`, the MPO-Taylor evolution
path, and `nmultMPO`-built operators such as the $H\cdot H$ of
`custom_exp`/`evoloperator` — at the 1e-5..1e-9 level, toward the values
`itensor_version` 2/3 and ED already gave.

**The density-matrix route (`applyMPO(method="densitymatrix")`,
`mpsalgebra._apply_densitymatrix`, opt-in since 2026-11-15).** This is the
algorithm ITensorMPS.jl applies by default (`apply(A,psi;
alg="densitymatrix")`, the other half of the same Stoudenmire-White
paper), and it is not the zip-up above. We build the exact left
environments of $\langle x|K^\dagger K|x\rangle$, then sweep from the
right: at each site the reduced density matrix of the product on (site,
right bond) is diagonalized, its leading eigenvectors become the new
right-orthogonal tensor, and the carry moves one site left. These
eigenvectors are the right Schmidt vectors that the truncating sweep of
`_apply_chain` keeps at the same bond, so the two routes give the same
state up to roundoff and up to the choice inside a degenerate multiplet at
a cut, while the product never exists at bond dimension
`dim(K-link)*dim(X-link)`. Measured with one BLAS thread on four cores
(`MKL_NUM_THREADS=1`, `taskset -c 0-3`): a 30-site Heisenberg MPO on a
random MPS goes from 1.06 s to 0.39 s at `maxdim=60` and from 4.03 s to
1.43 s at 100, a 20-site long-range MPO (bond dimension 14) from 5.07 s to
1.44 s at 60, the states agreeing to 3e-14 in 2-norm; the KPM correlator
of a 20-site Heisenberg chain at `kpmmaxm=40` goes from 27.0 s to 15.1 s,
the spectra agreeing to 1.7e-8 of the peak. It is the default since the
author's pick of 2026-11-15 ("default everywhere"), with two limits: the
eigenvalues of the density matrix are squared singular values and carry a
roundoff of about eps ||K||^2 ||x||^2, so singular values below about
1e-8 of ||K|| ||x|| are not resolved. That is not of the product's own
largest singular value: when K|x> is small by cancellation, as
`(H-<H>)|psi>` of `vev.energy_variance` on a converged state, directions
of real weight come out as negative eigenvalues and are dropped, and the
variance comes out low. Measured on the ground state of an 8-site
Heisenberg chain at `maxm=64`, which the MPS holds exactly:
`gs_energy_fluctuation()` is 2.05e-12 by the exact route and 4.5e-13 by
the density-matrix one, while at 10 and 20 sites, with variances of 6e-6
and 4e-5, the two agree to every printed digit. The exact residual of
`implicit.py` (cutoff 0) would floor the same way. Since 2026-12-23 an
energy variance of the chain's own H on v3 and `"python"` does not apply H
at all. It is contracted as two layers of the session's MPO
(`groundstate.session_energy_variance`, `Chain._energy_fluctuation`), and
the exact apply is used only where that number is at the rounding of $E^2$
(`VARIANCE_ROUND_TOL`). On a 40-site chain this takes 0.33 s against 4.4 s
on v3, and 0.71 s against 3.4 s on `"python"`
(`tests/test_audit_2026_12_23_scaling.py`). And a cut inside a degenerate
Schmidt multiplet, the rule for SU(2) states, can pick
a different member than the SVD sweep, which moves a number at the
truncation level. `pyitensor.mpsalgebra.APPLY_METHOD = "exact"`
switches every session call back; `tests/test_pyitensor_apply_densitymatrix.py`
pins the agreement. The MPS sum has the same route, also the default since the same
night (`sum(..., method="densitymatrix")`, `SUM_METHOD`): unlike
ITensorMPS.jl it keeps the cross terms of the operands and sweeps from the
left, so it gives the truncation of the exact route, and two random
30-site MPS summed to bond 60 take 0.13 s against 0.47 s, equal to 3e-14
(`tests/test_pyitensor_sum_densitymatrix.py`). Its writer found by
reading that `sum_many`'s exact route keeps only the last operand on a
one-site chain; that is not changed yet.

**The correction vector on charge blocks (`blockresolvent.py`).** The solve of
`submode="CVM_explicit"` sweeps the nonzero blocks of y when
B|GS> has one value of a conserved charge, with the local solve (Lanczos for a
Hermitian H, GMRES for another one) and the certificate of the dense route.
The cycles of that GMRES get longer when one of them gains less than a factor
of ten (`implicit.GMRES_GAIN`, also on v3). With 30 vectors they stood still
for a frequency inside the levels of a non-Hermitian chain, and the sweeps
then wandered. `blockresolvent.ENABLED = False` turns it off.

**The KPM recursion on charge blocks (`blockkpm.py`).** The Chebyshev vectors
of a pair whose operators have a definite charge keep it, so the recursion of
`Chain._kpm_moments` runs on the nonzero blocks when H conserves a charge and
the bond can reach 48. Each step is one sketched sum (4.17) inside the blocks,
in reals when H and the vectors are real up to a phase. The dense recursion
serves the rest. `blockkpm.ENABLED = False` turns it off.

**The late sweeps of a plain ground state on charge blocks
(`qndmrg.plain_sweeps`).** After the bond ramp and one dense sweep at the full
bond dimension, `dmrg.dmrg` converts H and the state to blocks (`blocks.py`,
shared with the TDVP step below), runs the remaining sweeps with the sector
code of `qndmrg.py`, and writes a dense MPS back. It returns to the dense
sweeps when the state mixes charges, when H conserves none, when two-site
updates could miss a charge, or when the blocks are estimated to cost more.
`qndmrg.PLAIN = False` keeps every sweep dense.

**The two-site TDVP step on charge blocks (`qntdvp.py`).** A spin chain
that conserves $S^z$, evolved from a state of definite $S^z$, has tensors
that are zero outside their charge blocks, also when no sector is set.
Since 2026-12-24 `tdvp_step` makes the step on the blocks in that case.
The charges come from the site types (`candidate_charges`), and a sweep of
SVDs inside the charge blocks of each bond brings H, read as an MPS with
the site charge $q_{out}-q_{in}$, to channels of definite charge. The same
sweep over the state gives its weight in every total charge. If H conserves
the charge and the state has one value of it, the step runs on the
environments of `qndmrg._Sweeper`, with the exponentials of `tdvp.py` on the
blocks and the singular values of all blocks cut together. The block form
and its environments are kept in the `env_cache` of the trajectory, and the
caller sees a dense MPS after every step. The dense step runs in every other
case, and where an estimate of the cost says that the bonds are still too
small. A non-Hermitian H takes the block step too, with the Arnoldi
exponential, and the Lindbladian of `clik.py` stays dense. The state after a truncated evolution is as far from a run at a
larger bond dimension as that of the dense step (3.29e-6 against 3.28e-6
in the infidelity on a 12-site Hubbard chain at `maxm=60`)
(`tests/test_block_tdvp.py`).

**TDVP's gauge precondition (`tdvp.py::tdvp_step`).** Each half-sweep of
two-site TDVP builds its local generator from plain
$\langle\psi|\cdots|\psi\rangle$ environments, and such an environment is
the projection of $H$ onto the tangent space *only* when the tensors it
was contracted from are orthogonal — left-orthogonal to the left of the
site being updated, right-orthogonal to its right. The left-to-right
half-sweep therefore requires $\psi$ right-canonical (orthogonality
centre at site 1) on entry, and that requirement was never stated or
enforced: when this was found, a state arriving from
`mpsalgebra.applyMPO` (or from any `position(n)`) was *left*-canonical,
so every right environment the first half-sweep used was a non-orthogonal
overlap matrix rather than an isometry, and the first step of every
trajectory evolved under the wrong generator. (What `applyMPO` returns
has since become gauge-dependent on its own arguments: the untruncated
call still ends left-canonical, while a call carrying a `cutoff`/`maxdim`
ends in `_apply_chain`'s own `position(1)` and arrives *right*-canonical
— measured on an 8-site chain, `maxdim=None` leaves the centre at site 8
and `maxdim=16` or `32` at site 1. Which of the two arrives no longer
matters, which is the point of the fix below.) Only the first — `_half_sweep_rl` leaves $\psi$ genuinely
right-canonical, so every later step found the gauge it wanted — which is
why the symptom at fixed total time looked like a *first-order
integrator* rather than like one broken step, and why the audit's
isolation had to rule out truncation, `maxdim`, the Krylov stopping rule,
one-vs-two-site, the MPO and the environments before landing here.
`tdvp_step()` now canonicalizes to centre 1 first (`_gauge_center`),
mirroring `mpscpp3/TDVP/tdvp.h`'s own `if(!isOrtho(psi) ||
psi.leftLim()!=0) psi.position(1)`. Measured through the public
`evolve_and_measure` on a 6-site Heisenberg chain with symmetry-breaking
fields (`+0.5*(-1)^i Sz + 0.3 Sx`, `maxm=64`, `cutoff=1e-14`, so bond
dimensions are full and truncation is not in play), evolving
`Sz[0]|gs>` to `T=1.0` and reading `<Sz_0>` against `mode="ED"` at the
same `dt` — before → after, at `dt` = 0.2 / 0.1 / 0.05 / 0.025:

| `dt` | error before | error after |
|---|---|---|
| 0.2   | 7.57e-03 | 1.73e-06 |
| 0.1   | 3.87e-03 | 6.09e-08 |
| 0.05  | 1.94e-03 | 1.95e-08 |
| 0.025 | 9.71e-04 | 5.88e-10 |

The "before" column halves exactly when `dt` halves — first order, from
an integrator that is second order by construction and *exact* here. In
the "after" column the backend's own value is constant to all ten printed
digits across the whole `dt` range (-0.0288689911), as an exact
integrator's must be; what is left is the ED reference's own time-grid
discretization converging onto it. Two details are load-bearing. The move
is done with **QR, not
`MPS.position()`**: `position()`'s SVD, even at its lossless `cutoff=0.0`
default, still *drops* exactly-zero singular values, and the bond
directions `gse.global_subspace_expand()` adds carry exactly zero weight
by construction — that is what makes the expansion state-preserving — so
canonicalizing with an SVD right before the sweep that exists to use them
would throw them all away again; QR is not rank-revealing and leaves
every bond dimension as it found it. And the guard is a no-op on a state
that is already right-canonical, i.e. on every step after the first, so
it costs one QR sweep per *trajectory*, not per step. `n<=4` hid the
whole thing: there every two-site block already spans the full Hilbert
space, so each local flow is the exact global one — and the backend's own
TDVP-vs-golden regression test in `tests/test_time_evolution.py` runs at
`n=2`.

**Session state across `set_hamiltonian` (`chain.py`).** `Chain` keeps
the previous solve's converged state in `self.wf0` and warm-starts DMRG
from it. That is right for a re-send of the *same* operator and wrong for
a different one, and until the 2026-09 audit (finding #2) nothing here
distinguished the two: `Many_Body_Chain.set_hamiltonian` calls
`restart()`, whose comment promises "a genuinely cold recalculation", and
that promise stopped at the Python object. Unlike the compiled backends
this one has no noise term for a warm start (see `dmrg.py`), so when the retained state
happens to be an exact eigenstate of the *new* Hamiltonian the
variational solve is stationary there and never moves — a field sweep on
one chain object passing through a polarized phase is enough, and the
measured symptom was a 6-site Heisenberg chain reporting +1.25, the
ferromagnetic *maximum* retained from `B=4`, against an exact -2.4936,
surviving `maxm=40`/`nsweeps=40`/`noise=1e-2`. `Chain.set_hamiltonian`
now clears `self.wf0` when the term list actually changes. Note the
deliberate asymmetry: `_wf0_energy` is still cleared *unconditionally*,
because `groundstate.py`'s send-cache relies on that to force a fresh
solve after a `maxm`/`nsweeps`/`cutoff`/`noise`/ramp change, and
`best_gs()` relies on it to re-run DMRG. And one exception, `Chain.
_promoted_gs`: `promote_to_dense()` drops the MPO built on the graded
indices and so forces one re-send of the *same* terms through
`set_hamiltonian` purely to rebuild it densely — the state and its energy
are handed across that one re-send, because it is a rebuild rather than a
change of Hamiltonian. Without the carry the session re-solved
*unconstrained* (this backend confines a sector by a penalty on the
variational solve, not structurally, so nothing holds the solve inside
the sector once the penalty is gone) and silently returned the global
ground state — the opposite of what `promote_to_dense`'s own docstring
guarantees, and of what `mpscpp3` and `mode="ED"` already did. The carry
covered only a state the session held with its energy, so since the
2026-09-24 third pass `Many_Body_Chain.promote_to_dense` also re-marks the
promoted state as injected (`groundstate.mark_injected(...,
supplied=...)`), whenever it was current or an injection was pending, and
the next read takes it unswept with $\langle\psi|H|\psi\rangle$ on every
backend: without that, a state set with `set_gs()` was dropped (the copy
retired the injection mark) or re-swept on the dense sites, on v3 always,
since `set_hamiltonian_mpo` clears the energy `Chain::promote_to_dense`
carries (findings 3 and 4).

One partial exception to that shared-surface rule:
`dmrg.py::dmrg_generalized` (exposed as `Chain.gs_energy_generalized`/
`Many_Body_Chain.gs_energy_generalized`) solves the generalized
eigenproblem $H|\psi\rangle=\lambda A|\psi\rangle$ for a Hermitian
positive-definite metric MPO $A$ — a self-consistent Lagrange-multiplier
iteration built directly on top of `dmrg()`'s own per-sweep machinery
(factored into a shared `_dmrg_one_sweep` helper): each outer iteration
rebuilds the MPO $H-\lambda A$ from the current $\lambda$ estimate,
sweeps it with the ordinary two-site solver, then updates $\lambda$ to
the swept state's generalized Rayleigh quotient
$\langle\psi|H|\psi\rangle/\langle\psi|A|\psi\rangle$. `mpscpp3` has
since gained a line-for-line port of this same algorithm against real
ITensor v3 calls (§4.4's own `mpscpp3`-specific bullet), so
`itensor_version` 3 supports it too now. `"julia_live"` has its own
port (`mpsjulialive/generalized.jl`, see "Generalized-eigenvalue and
non-Hermitian DMRG on `julia_live`" in section 4.6), so only `mpscpp2`
(`itensor_version=2`) still raises `NotImplementedError`.

The Python layer (`groundstate._certified_generalized`) starts every solve
cold and certifies it on the three backends. The reason is that the sweeps
stay in the sector of their start when H and A conserve a charge, so
$\lambda$ alone cannot tell whether it is the smallest one. It is the
smallest exactly when the lowest eigenvalue $\mu$ of $H-\lambda A$ is zero.
So $\mu$ is computed from an independent cold solve, and it has to be zero
to `GENERALIZED_TOL` = 1e-6 of the coefficient scale. While $\mu<0$ the
solve goes on from the state $\phi$ of $\mu$, and the lower of the quotient
of $\phi$ and of that solve is kept, so $\lambda$ goes down in every round.
`julia_live` starts from a random state and takes only the quotient, as
`lam0`. A $\lambda$ that is not certified is returned with a
`RuntimeWarning`, and the certificate is `chain.generalized_certificate`.
The cost is one plain ground-state solve per call, and each continuation
costs both solves again (`tests/test_audit_2026_12_23_gslayer.py`).

`nhdmrg.py::nhdmrg_generalized` is the non-Hermitian counterpart,
generalizing NH-DMRG (§4.4's own bullet above, and pyitensor's own port
of it) exactly the way `dmrg_generalized` generalizes plain `dmrg()`:
`groundstate.gs_energy_generalized` checks `self.hamiltonian` for
Hermiticity and transparently dispatches a non-Hermitian one here instead
of raising. Since $A$ is Hermitian, $(\lambda A)^\dagger=\bar\lambda A$,
so the same trick carries over with a *complex* $\lambda$ and
*biorthogonal* (not plain) expectation values: each outer iteration
shifts both $H$ and its precomputed adjoint $H^\dagger$ by
$\lambda A$/$\bar\lambda A$ respectively, runs one ordinary NH-DMRG sweep
(`_nhdmrg_one_sweep`, factored out of `nhdmrg()`'s own loop body the same
way `_dmrg_one_sweep` was) against the shifted pair, then updates
$\lambda$ to $\langle\psi_L|H|\psi_R\rangle/\langle\psi_L|A|\psi_R\rangle$.
`mpscpp3` has since gained a line-for-line port of this algorithm too
(§4.4's own second `mpscpp3`-specific bullet), so `itensor_version` 3
supports a non-Hermitian `self.hamiltonian` here just like the Hermitian
case above — `mpscpp2` is still the only backend without an analogous
session method for either. See
`examples/non_hermitian/nhdmrg_generalized_benchmark`, which cross-checks
both implementations against `mpsiram_generalized` (ARPACK mode 2 needs
no adaptation at all for a non-Hermitian primary operator, only its own
$M$ positive-definite precondition was ever required) on a non-Hermitian
test problem: the same accuracy/speed pattern as the Hermitian benchmark
holds against ARPACK, but unlike the Hermitian case v3 isn't consistently
faster than pyitensor here — NH-DMRG's per-bond cost already pays for
*two* Arnoldi solves (right block and its adjoint) regardless of backend,
narrowing the compiled-vs-pure-Python gap relative to plain ground-state
DMRG's single local diagonalization per bond.

An A that does not commute with H lets the iteration over $\lambda$ rest at a
higher pair, whatever the start is. For such an A (`nhpencil.commutes`) the
certified pair is compared with the imaginary time of $K=A^{-1}H$
(`nhpencil.lower_pair`): Cayley steps, each one linear solve with $A+b(H-sA)$, a
Rayleigh-Ritz step of the pencil, and resolvents at its lowest values. A lower
pair is taken when its certificate is below the tolerance.

What the chain stores after either generalized solve is decided above
the backends, in `groundstate.gs_energy_generalized` and
`nhdmrg.gs_energy_generalized_nhdmrg`, and is the same on every backend:
`wf0` is the generalized state and `e0` its own energy, through
`groundstate._state_energy()`, the quotient
$\langle\psi|H|\psi\rangle/\langle\psi|\psi\rangle$ a set state also gets,
or the biorthogonal $\langle\psi_L|H|\psi_R\rangle/\langle\psi_L|\psi_R\rangle$
on the non-Hermitian route; $\lambda$ is the return value and is kept as
`lam_generalized`. No reader changed: KPM, CVM, ROOTN, TDZ, NH-KPM and
`julia_live`'s TD route measure from `e0`, and TD and EX already measured
from the state's own energy. Until the 2026-09-25b pass `e0` was
$\lambda$, so those two groups of submodes put the same state's lines
$\lambda-E_{w_g}$ apart (2026-09-25b record, finding 8).

The chain is marked while it holds such a state
(`groundstate.generalized_state`). A plain ground-state solve then starts
anew instead of sweeping from it, and `submode="SECTOR"`, which solves the
ground state of H by itself, raises `NotImplementedError` unless the state
is the ground state of its sector. The state is not carried to another
backend as a ground state.

**Conserved-sector mode (`pyitensor/sector.py`).** The pure-Python
backend implements the same `set_conserved_sector`/`promote_to_dense`
surface as `mpscpp3` (§4.4), reached by the identical
`Many_Body_Chain.set_conserved_sector(Nf=6)`/`(Sz=0)` call and giving the
same answers, but by a different mechanism — and the difference is the
interesting part.

An `Index` here gains an optional *charge grading*: one integer charge per
basis state, per conserved quantity (`index.py`, from the per-site-type
`_QN` tables in `sites/base.py` and friends, in ITensor's own units — `Sz`
in integer $2S^z$). That is all it gains. Real ITensor v3's QN indices also
sort their basis states into contiguous per-charge blocks and make every
tensor built on them block-sparse; these only *label* the states they
already had, so storage stays dense, `Link` indices are not graded
during the sweeps (the end of a solve labels them, below), and no
contraction or SVD in the engine changes at all. `SiteX(site_types,
conserved)` mints the graded set with fresh Index identities (mirroring
v3, where a QN site set is necessarily a different object), and the
session keeps its own permanently dense `dense_sites` alongside, so
`promote_to_dense`/`promote_mps` is exactly an index relabeling —
position-based, so it still works on a state handed back long after the
sector that produced it was cleared.

The consequences of the dense choice:

- *The term-list normalization is still needed, for a different reason.*
  `sector_terms` transcribes `mo_terms.h`'s `expand_xy_terms` +
  `combine_terms` + charge check, so the textbook $S^xS^x+S^yS^y+S^zS^z$
  Heisenberg Hamiltonian is accepted (its $S^+S^+$/$S^-S^-$ strings cancel
  exactly once expanded) and a genuinely non-conserving operator is
  rejected by name. In `mpscpp3` this exists because ITensor fails inside
  the library over a flux-violating term; here nothing would fail — the
  check exists so that the operator being diagonalized provably commutes
  with the conserved charges, which is what makes the answer the sector's
  answer. Every `terms → MPO` path in `chain.py` routes through
  `Chain._ampo`/`_mpo`, so the check covers `vev`, correlators, KPM
  vertices and time evolution, not just `set_hamiltonian`; both are
  pass-through outside sector mode.
- *A charge penalty is needed, which `mpscpp3` does not need.* Contraction
  preserves exact zeros, but a dense LAPACK SVD does not: Householder
  bidiagonalization mixes rows across charge blocks, so every truncation
  injects ~$10^{-16}$ of amplitude into neighboring sectors, and a
  variational sweep amplifies that geometrically toward whichever sector
  is lower in energy. So the *variational* solves (ground state, excited
  states, band edges — nothing else) minimize $H+\lambda\sum_k(\hat
  Q_k-q_k)^2$ instead of $H$, with the penalty MPO built in closed form as
  the standard bond-dimension-3 $(\sum_i B_i)^2$ automaton
  (`charge_penalty_mpo`) rather than by handing $O(N^2)$ two-site terms to
  `mpobuilder.py`. H and the penalty are added as the exact direct sum,
  at a link dimension of H plus 3, and never compressed: the penalty
  grows as $\lambda N^2$, and the SVD sweeps of a compressed sum lost H
  next to it (the 80-site Heisenberg chain at $S^z=0$, `maxm=128`, gave
  +36.42 for -70.53 until 2026-12-06,
  `tests/test_audit_2026_11_15_sector.py`). It is identically zero on the target sector and
  `gs_energy` reports $\langle H\rangle$ under the plain Hamiltonian
  regardless, so no reported number changes (in a sector,
  `gs_energy_generalized` likewise reports $\langle H\rangle/\langle
  A\rangle$ of its converged state under the plain $H$, after the same
  in-sector check); $\lambda$ defaults to the sum
  of the Hamiltonian's coefficient magnitudes (enough to outweigh its
  spectral range, so the target sector's ground state is the global
  minimum of the penalized operator), rebuilt by `set_hamiltonian` when
  that sum changes, and `Chain.set_sector_penalty` (`Many_Body_Chain.set_sector_penalty`)
  overrides it. The local Davidson solves of every penalized route
  (`dmrg`, `dmrg_excited`, `dmrg_generalized`, `cbe.dmrg_cbe`, all with
  `penalty=`) stop on the scale of $H$ without the penalty, see the parity
  paragraphs of 4.8f. This is not defensive coding: measured on a 12-site chain
  with attractive $V$ asked for $N_f=2$, an in-sector start with the
  penalty disabled converges to the *full* band ($\langle(\hat Q-q)^2
  \rangle = 144$), and with it enabled reproduces sector-restricted ED —
  `tests/test_sector_conservation_python.py::test_the_charge_penalty_is_load_bearing`
  locks that down. Every solve also checks its converged state's
  $\langle(\hat Q-q)^2\rangle$ and raises rather than reporting the wrong
  sector's energy.
- *The bond bases are graded at the end of a solve*
  (`pyitensor/grading.py`, since 2026-12-06). The penalty holds the
  state in its sector, but not the bases of its bonds. The dense SVD of a
  two-site tensor returns an arbitrary rotation of every group of equal
  singular values, the Schmidt values of a symmetric state are degenerate
  across charge blocks (a spin multiplet holds every $S^z$), and `maxm` or
  the cutoff cuts through such a group: a mixed vector is kept, its
  partner is dropped, and the left basis of the bond is not closed under
  the charge. On the head of an NRG hand-over (one spin on 7 Wilson
  sites, `maxm=64`) the last kept vector of the cut bond had 5.7e-2 of its
  $2S^z$ variance across the cut, and `nrgmps.graded_basis` or the check
  of the start shell raised at the three couplings tried; a singular
  value with no partner within 1e-3 had a variance below 1e-13, so the
  rounding of the SVD alone is not the cause. So `gs_energy`,
  `gs_energy_generalized` and `excited_states` end with
  `Chain._grade` (and `excited.get_excited_states` grades its purified
  states, which are sums of the session's):
  `Grading.grade` diagonalizes the reduced density matrix
  of every left block inside its charge blocks (`block_svd`), sets the
  entries of the last tensor off the target charge to zero, and sweeps
  back block by block to the orthogonality centre. The state it leaves
  has charge eigenstates as bond bases, `Link` indices labelled by the
  charge left of the bond, and every tensor exactly zero outside its
  charge blocks (`Grading.is_graded` tests that on the data). It removes
  the weight the state had outside the sector, 1e-12 to 3e-11 on those
  heads, and refuses above `LOSS_TOL` = 1e-6, where `_grade` warns and
  returns the state as it is. The sweeps are unchanged. A later move of
  the state with the dense SVD (`position`) loses the labels and keeps
  the span, as long as it does not truncate.
  `tests/test_sector_graded_bonds.py` pins the property with a measure
  that shares no code with `grading.py`.
- *The non-Hermitian sweep of a sector holds it by grading, not by the
  penalty* (since 2026-12-06). `Chain.nhdmrg` and `nhdmrg_generalized`
  start from a graded state and `nhdmrg._nhdmrg_one_sweep` keeps the pair
  graded: both local Krylov solves act only on the entries allowed by the
  charges of the links and sites, and the shared isometry is diagonalized
  block by block, each new link labelled with its charge
  (`_block_eigh_truncate`). This is what the QN indices of v3 do. Without
  it the rounding outside the sector grew in the eigen-solve and the sweep
  returned the level of another sector, an exact eigenpair that passed the
  certificate (-2.1714-0.8510j with $\langle N\rangle=3$ for -2.0484 on
  the 6-site non-reciprocal chain at $N_f=2$). A charge penalty in its
  place did not converge on a sector level that is a conjugate pair (0 of
  25 attempts certified at 10 sites, $N_f=4$). The returned pair is
  checked in the sector, and a failure is a redrawn attempt
  (`tests/test_audit_2026_12_06_nh.py`).
- *The start state is a sum of random in-sector product states*
  (`sector_mps`): half of them permute the plan of the same exact dynamic
  program over reachable partial charges as `chain_session.h`'s
  `sector_state_plan` (greedy dead-ends on a Hubbard chain at fixed `Nf`
  *and* `Sz`), and half are drawn uniformly from the sector by the counts
  of that program (`sector_state_arrangements`), so that the start
  reaches every charge H conserves and the sector does not fix. The sum
  is compressed in one left-to-right sweep of block SVDs by charge. The
  distinct right parts of the product states are orthonormal as they
  stand, so no direct sum is formed, and the state comes out graded. A single product
  state would be a poor start for the same reason `default_mps()` avoids
  one: this backend's DMRG has noise only on the first sweep of a fresh
  start (a random part in each Lanczos start, `dmrg.py`'s `_noisy_start`,
  added after the 2026-10-23 leads, finding 11), so a start that is an
  exact eigenstate has little to move it. Routing every solve through
  `Chain._default_mps` means excited states and band edges inherit the
  in-sector start for free.

**A block-sparse ground state of a sector, behind a guard
(`pyitensor/qndmrg.py`).** Since 2026-12-06 `Chain.gs_energy` in a sector
can run the two-site sweep on charge blocks, the counterpart of v3's
QN-blocked `dmrg()`. It was off until 2026-12-17; since then it runs by
default (`qndmrg.ENABLED = "auto"`) wherever H conserves no charge beyond
those the sector fixes, and the dense route with the penalty above runs
otherwise. The guard, `qndmrg.extra_charge`, reads the moves of H between
product states exactly and decides by the Hermite form of their lattice
together with preimages of the sector charges (`mettsvev._Lattice`)
whether a diagonal charge prod_k u_k(n_k) is left beyond the sector's: the
impurity occupation of a Kondo chain, the S^z of a Hubbard chain at
fixed Nf only. The fresh start of the route has bond dimension
min(maxm, 64), and its split keeps a group of degenerate Schmidt weights whole, as v3's
RespectDegenerate does. The reason it was off is the start: a solve that keeps every charge of H exactly
cannot leave a start with no amplitude in a charge that H conserves, and
on the 4-site Kondo chain of `ysr.kondo_chain` at $S^z=0$ it returned
+1.1492010594 for the sector ground state -2.0054710722, since the start
had no weight on the singly occupied impurity
(`tests/test_ysr_parity.py::test_auto_parity_takes_the_sector_route_on_a_mixture`).
The dense route has the same weakness. Its first-sweep noise gives some
weight to every value of such a charge, but a sweep that truncates can cut
it, and no later Krylov solve brings it back; rounding does not either.
Under the bond-dimension ramp the low-maxdim first sweeps did so on
`kondo_chain(5, J=0.6, Delta=0.1)` at $S^z=0$ in 8 of 400 draws (+3.27,
the impurity empty, no warning), so since 2026-12-11 a fresh sector solve
on `"python"` runs at the full `maxm` from its first sweep, as on v3
(`pyitensor.chain.SECTOR_FULL_MAXM`; 0 of 400 there, and the surrogate
dimer of `test_ysr_parity.py` from 16 of 400 wrong S^z splits to 3 of
400 through the warm route of the surrogate tools, and to 0 since they
choose the split before the solve; a cold solve of that dimer still
misses in 34 of 200 draws, see 4.8g). The guard keeps such a chain off the block route, and what follows
describes the route where it runs. A site tensor
is stored per local basis state, `A[(qa, s)]`, a matrix between the block
of charge `qa` on its left bond and the block of `qa + q_s` on its right
bond. The two-site tensor is one matrix per charge of the middle bond, so
the local problem lives on the blocks of the target charge and the SVD is
block by block, with the singular values of all blocks merged and cut by
`svd._truncate`. When a term of H skips a site, the first half of the
sweeps of a fresh start truncates the density matrix of the state mixed
with that of the part of H behind the bond on the state, with the weight
1e-3 and ten times less at each sweep (`_mixed_split`), as the noise of
ITensor's `dmrg()` does. The reason is that a two-site update sees a term
only through its own two sites, and a bond holds only the charges its state
has, so a charge missing on both bonds of a pair never opens: on the 24
modes of a 12-orbital `Spinful_Fermionic_Chain` at (Nf, Sz) the plain sweeps
ended 0.2 to 1.5 above the ground state in 8 of 9 solves. The state cannot
leave its sector, so the sweep needs no
penalty. The effective Hamiltonian acts as
`sum_b LW[b] M RW[b]^T`, with `LW` and `RW` the environments contracted
with the MPO tensor of their side for every channel `b` of the middle MPO
bond, and the same `LW`, `RW` give the next environment. The MPO is built
from the machine of `mpobuilder._automaton_mpo`, where each channel is a
partial product of operators of definite charge, and compressed as
`to_mpo` compresses but with `grading.block_svd` inside the charge blocks
of each bond; the compressing SVD of `to_mpo` itself rotates channels of
equal weight (S+ and S- of a Heisenberg chain) into mixtures of charges.
The result goes back as the
graded dense MPS of `grading.py`, complex128, centre at site 1, and
`gs_energy` still checks the sector, grades (a no-op now) and reports
$\langle H\rangle$ with its own dense MPO. A real H from a real start runs
in float64. The route is taken for the two-site method on the NumPy
backend; CBE, padded bonds, a device backend, an operator with a channel of
no definite charge and a start that cannot be graded fall back to the dense
route without a warning, so does a Hamiltonian with a charge the sector
does not fix under `"auto"` (the default), and `qndmrg.ENABLED = False`
sends every sector solve there. The excited states of a sector take the
blocks since 2026-12-24 (`qndmrg.sector_excited`): the same sweep, with
the overlap penalty of the states found before applied on the blocks, and
the schedule and stop of `dmrg.dmrg_excited`. The generalized solve, the
band edges and the non-Hermitian solves of a sector are still dense with
the penalty.
On one core with 10 sweeps, Heisenberg at $S^z=0$: 1.6 s at 40 sites and
`maxm=100` (dense 17.6 s, v3 2.7 s), 3.5 s at 60 sites and `maxm=200`
(dense 46.5 s, v3 5.7 s), 7.4 s at 100 sites and `maxm=128` (v3 10.3 s);
the native Hubbard chain at 24 sites, $N_f=24$, $S^z=0$, `maxm=128`: 3.7 s
(dense 194 s, v3 17.2 s). `tests/test_sector_block_dmrg.py` pins it
against sector ED, the dense route and v3. One consequence for TASK: the
block state keeps the sector exactly, without the zero-weight bond
directions of the dense solve, and on the promoted spin-1 parity state at
`cutoff=0` (`tests/test_ysr_parity.py`) its spectrum is 1.4e-5 off ED
against 2e-8 for the dense route.

Two smaller differences from `mpscpp3`. `tevol_method="TEBD"` *works*
here, where v3 refuses it: v3's gate assembly sums bond gates before their
fluxes agree, while these gates are dense and simply inherit the
Hamiltonian's charge conservation (checked against dense TDVP/TEBD to
5e-7). And because mismatched dense site indices do not fail loudly — they
would silently not contract, producing an outer product — `Chain` checks
the site set of every wavefunction handed to `vev`/`apply_operator`/
`overlap`/`set_wavefunction` and raises instead. The METTS chain of the
session refuses in sector mode on both backends, since its collapse on single
sites samples every sector. The canonical average has its own collapse, below.

**METTS in a sector** (`vevtk/mettssector.py`, v3 and `"python"`). The collapse
is the symmetric one of Binder and Barthel (arXiv:1701.03872): the state is
measured on blocks of neighbouring sites, in a basis of definite block charge,
drawn at random inside each charge at every collapse, and the cuts between the
blocks move by about half a block between two collapses. The average is stationary for any sequence of
orthonormal bases. It is ergodic when the moves inside the blocks connect all
the configurations of the sector. `block_length` checks this by listing the
configurations of every window of the chain, and takes the shortest block that
works: two sites on spins, bosons and electrons, more where a charge skips
sites, as on a chain of spins and electrons. The blocks used are longer, up to
`BLOCK=64` states, because the charge moves by one block per collapse and two
samples in a row are correlated at high T. `errors_of` counts this correlation in
the error bar. When no block below `MAX_BLOCK`
states works the call is refused. A sample evolves on the session inside the
sector (`metts_evolve`, with a projection after each step on `"python"`), and is
measured on its site arrays. The two states of a dynamical sample evolve on a
copy with no sector, so A and B may leave it.

**The check of a solve whose H has a charge that the sector does not
fix** (since 2026-12-23). No local solve leaves a block of such a charge,
so a sweep that starts in a wrong block stays there. The lowest product
state of the sector is a variational bound
(`sector.lowest_product_state`). It is found by one sweep over the sites
(`sector._lowest_diagonal_state`), which keeps the lowest energy for each
charge and each configuration of the sites that later terms still read. The
result is exact as long as these are at most `SWEEP_STATES` = 4096. Above it
the best ones are kept, and the best of 512 drawn states, going down by swaps
of two sites with the same charges (`DESCENT_SWAPS`), is compared with it.
Among product states of one energy the sweep takes the one that the
off-diagonal terms couple to most others. A solve above it by more
than 1e-8 of the sum of the coefficients of H is in a wrong block. It is
solved again from that product state, the lower state is kept, and a
RuntimeWarning says so. The product state is expanded first
when a term of H skips a site, since a two-site sweep cannot leave it. On v3 this is `groundstate.check_product_bound`,
after every solve of a sector, a warm one too. On `"python"` it is
`Chain._extra_charge_probe`, after every fresh solve of a sector, on the
dense and on the block-sparse route. With a further charge its first sweep
is Lanczos (`EXTRA_CHARGE_LANCZOS`). The comparison also finds a local
minimum in one block, such as the wrong pattern of domains of an easy-axis
ferromagnet. For H of one-site terms only, the
misses go from 17 to 0 of 200 on v3 and from 15 to 0 of 200 on
`"python"`. The bound is one-sided, and a wrong block below every product state is not
seen by it (`tests/test_audit_2026_12_23_sector12.py`).

So the blocks are also compared with each other
(`groundstate.check_sector_blocks`, on v3 and `"python"`). Two product states
are in one block when their difference is in the lattice of the moves of H
(`sector.product_state_blocks`). The lowest product state is searched in
every block (`sector.lowest_product_states_by_block`), and the 6 blocks of
lowest product energy each start a short solve, 4 sweeps at `maxm` 12, on a
copy of the chain (`BLOCK_PROBES`, `BLOCK_PROBE_SWEEPS`,
`BLOCK_PROBE_MAXM`). When one ends below the solve, the solve goes on from
its state with the settings of the chain, the lower state is kept, and a
RuntimeWarning says so. This finds a wrong block whose error is larger than
that of a solve at `maxm` 12. The cold surrogate dimer of 4.8g, 3.4e-3 above
ED, can still be missed. Plain solves, excited states and a start given by
the caller are not checked (`tests/test_audit_2026_12_23_blocks15.py`).
Since 2026-12-27 both comparisons also run outside a sector when H is stiff
(`groundstate.is_stiff`), that is when its diagonal terms are more than ten
times those that move something. A random start then holds states of very
different diagonal energy, and the first sweeps can keep a wrong one.
For the same reason every excited level of a stiff H on `"python"` has a second
solve, from a superposition of the lowest eigenvectors of H between its product
states of low energy (`Chain._low_superposition`, `sector.low_product_states`), and
the lower of the two solves is kept.
NH-DMRG has no such bound, so with a further charge it compares four
certified pairs from fresh starts and takes the smallest real part
(`nhdmrg.NH_BLOCK_STARTS`, `tests/test_audit_2026_12_23_levels17.py`). Every
second start has most of its weight on the lowest product state of one block
(`nhdmrg._free_charge`, the argument `plans` of the session's `nhdmrg`).

**Spectrum from time-evolved snapshots (`pyitensor/clik.py`,
`krylovspectrum.py`).** `Many_Body_Chain.get_krylov_spectrum` is the
eigensolver of arXiv:2509.07709 for any generator G (default `-H`), and is
Phase 1 of `docs/clik_mps_lindblad_plan.md`. It exists on `"python"`,
`itensor_version=3` and `julia_live`, also in a conserved sector. v2 raises
`NotImplementedError`. `mode="ED"` is a
dense `eig` of G in the same order. The default time step is a first
guess, 0.5 over `generator_unit`, which is read off the terms that move the
state. The call checks it on the levels it finds
(`krylovspectrum.step_certificate`, kept in `chain.krylov_certificate`)
and makes at most one more run, at the step that suits the fourth distinct
level. A shorter step still has to separate the first level from the
lowest one (`KEEP`), and the second run is not made when this leaves no
shorter step. A `StepWarning` is given
when the step of the result is too long or too short for its levels, and
when a band of four or more levels has a spacing below 7% of its
distance to the lowest one, which no step resolves.
`Lindblad_Chain.get_spectrum` takes 2 over `lindblad.rate_unit`, where a
term that is diagonal in the basis of the sites counts with a tenth of its
size, unless nothing else is there. Its check is on the steady state
(`steady_certificate`): L has an exact eigenvalue 0, so |lambda_0| over
the slowest decay rate measures what the evolution left of the slow modes. `identity_weight` corrects that ratio
for a steady state close to the identity, where |lambda_0| is of second
order in the error. Above `STEADY_TOL` = 1e-3 the default step is made
longer once, by a factor of 2 to 4, and the run of smaller ratio is kept.
A `SteadyStateWarning` is given when the ratio stays above. A given `dt`
is kept in both calls and only judged. The reasons for the constants are in
the comments above `LEVELS` in `krylovspectrum.py` and at `STEADY_TOL` in
`lindblad.py`. The evolution is `tdvp_step` with
`dt -> i z` on the MPO of G itself, so G's Hermiticity picks the
exponentiator once, as in the chain loops. Two things are easy to get
wrong. First, `nmultMPO(X, prime(Y))` followed by `mapPrime(2, 1)` is the
product `Y X`, so `clik.mpo_product(A, B)` swaps its arguments to return
`A B`; this is pinned in `tests/test_krylov_spectrum.py`. Second, the
matrix elements grow one snapshot at a time (`clik.KrylovMatrices`, linear
work per step, as in the paper), and convergence is the paper's tracking of
the spectrum: the change of each eigenvalue when the last snapshot of each
branch is dropped, read off restricted matrices. The exact residual of
every level is opt-in (`exact_residuals=True`), since it needs `<rho_i|G^dag G|rho_j>` for
every pair through an MPO of squared bond dimension. It is a
quadratic form, a difference of numbers of order `||G||^2`, so it cannot
certify residuals below about 1e-8 of the operator scale. Above that floor
it agrees with the residual of the reconstructed MPS to three digits.
`Lindblad_Chain.get_spectrum` computes the residuals of its first
`RESIDUAL_LEVELS` = 6 levels by default (`KrylovSpectrum.exact_residuals`),
one sketched sum per level, and warns (`GapWarning`) when that of the
slowest mode is above `GAP_TOL` of its |lambda|. Random starts come from
`randomMPS(..., rng=)`, never from the global stream (2026-10-23 finding
11).

On v3 the same algorithm runs in `cliksession.py`: the orchestration of
`clik.py` is repeated there, every MPS and MPO operation goes to the
session, and the small projected problem uses `clik.py`'s own host
functions, so the two backends cannot drift in the parts that decide the
numbers. A Hermitian G steps with the session's `tdvp_step`, and any other
G with `tdvp_arnoldi_step`, two-site TDVP whose local exponentials are an
Arnoldi port of `tdvp._arnoldi_expm_multiply` (`mpscpp3/cbe.h`). This
split is needed: ITensor's Lanczos `applyExp` does not converge on a
Lindbladian (on the seeded 3-site Bose-Hubbard one at dt=0.5 it stops at
its iteration cap and the next SVD meets a NaN). On a Hermitian H the
Arnoldi sweep agrees with the vendored TDVP to 5e-15 in the overlap. On a
3-site Lindbladian (XXZ, decay, pumping, dephasing), five steps of z=0.3
follow exp(zL) to 2e-9 in every `<Sz>`, against 2e-10 for `"python"`'s
Arnoldi step and 1.3e-10 for the vendored Lanczos one, which converges on
that mild case; the factor of 10 to `"python"` has not been chased. The
starts are Gaussian MPS from a `std::mt19937_64` seeded with `seed`
(`clik_random_starts`), not ITensor's `randomMPS`, whose `randomOrthog`
draws from `std::random_device` and so cannot be seeded (and `seedRNG(0)`
is a no-op besides). A v3 run is then reproducible, but its starts are
not those of `"python"`: over seeds 0 to 4 on the non-Hermitian chains of
the tests the worst of the four lowest levels spreads the same way on both
backends, up to 6.4e-4 on v3 and 4.1e-4 on `"python"` for the PT chain.
The seeded Lindblad starts (`product_mps`) are the same on both. `krylov_spectrum_dmrg` asks `is_hermitian(G)` before it
sends the sweep parameters, because the witness probe leaves the session
at a bond dimension of 8: in the other order the whole v3 evolution ran
at 8 and the levels were 1e-3 off.

`Lindblad_Chain.evolve_and_measure` evolves one density matrix with the same
steps. The pure initial state goes to the doubled chain as arrays
(`lindblad.pure_density_arrays`), whose Schmidt values are the products of
those of the ket and the bra. A bond of the chain is a coupling of second
neighbors on the doubled chain, which two-site TDVP does not reach from a
product state, so a global subspace expansion comes before every TDVP step.
The trace does not see that error, so the number of steps is chosen by
comparing the states of n and 2n steps at times that double, and by the change
of the trace in every `dt`. The trace also misses part of an error of the
truncation, so an evolution that cuts a bond runs again at two thirds of `maxm`
(`EVOLVE_CHECK_MAXM`) with the same steps, and the difference of the values is
"truncation" in the log. The thermal start (`T=`) is
`thermalmps.purified_state` at T/2, whose vector on the doubled chain is
e^{-H/T} on the identity.

The sector of a spectrum is that of the chain when H and every jump keep it
(`_sector`), or that of the charges that the two states of `start=` share. On
ED L is then built in the sector. On DMRG the two branches start from product
states of the sector, the second one is kept orthogonal to the identity of the
sector (`thermalmps.sector_projector` on |1>>), and the Ritz vectors of other
sectors are dropped.

`Lindblad_Chain.two_time_correlator` evolves B rho by the same loop
(`_propagate`). Three things differ from a density matrix. The steady state is
one MPS, the sum of the snapshots with the coefficients of the mode at
lambda = 0. B is taken without its average there, so that the state decays and
the constant `<A><B>` is exact. And an operator with an odd number of fermions
evolves under another generator, with -J X J^dag for an odd jump J: the mode of
the environment that J exchanges an electron with anticommutes with X. With
the other sign the loss of an electron on one site damps the operators of all
the others. The trace of B rho is zero when B changes a charge, so it
certifies nothing. Where a bond is full the evolution runs again at 2/3 of
`maxm`, with the same steps, and the difference is the certificate.
`get_dynamical_correlator` transforms `<A(t)B>` and the conjugate of
`<B^dag(t)A^dag>`, and stops where the state has decayed to 1e-6. On ED it
solves with L + iw - delta at every frequency, on the blocks of L that B rho
enters.

Measured on one P-core, BLAS at one thread, nk=20, wall time of the whole
call (v3 / `"python"`): Heisenberg spin 1/2, maxm=32, dt=0.5, n=12 5.5 s /
7.2 s, the two lowest levels equal to 3e-9, and n=24 23.0 s / 32.1 s,
where nk=20 does not converge the ground state on either backend (5e-6 to
1e-4 above the DMRG energy over seeds 0 to 4 on v3 and 0 to 3 on
`"python"`, the same spread); driven XXZ (the test model), maxm=64, dt=2, n=4 5.0 s / 3.0 s and n=6
43.8 s / 26.5 s, steady states agreeing to 1e-4 in `<Sz_0>`; seeded
Bose-Hubbard, two bosons, dt=0.5, L=3 7.0 s / 3.7 s and L=4 23.4 s /
11.0 s, the same `<N_0>` to 2e-7. So v3 wins where the step is the
vendored Lanczos TDVP, and loses by about 2 where it is the Arnoldi sweep
of `cbe.h`, which is built on ITensor objects and pays their overhead on
every Krylov vector.

**Open systems (`lindblad.py`, `pyitensor/vectorize.py`).**
`Lindblad_Chain(chain, jumps, H=None)` builds the vectorized Lindbladian as
a `MultiOperator` on a doubled chain of the same model class, `Spin_Chain`
or `Bosonic_Chain`, on `"python"` or on v3 when the physical chain is v3,
so that the doubled chain also has the model's ED route. Physical site i becomes 2i (the ket) and 2i+1 (the bra).
The bra side needs the transpose of every operator, and `get_dagger`
cannot give it. `lindblad.transpose` uses an explicit table of names
instead: `Sy` and `ISy` change sign, ladder operators swap, a listed set of
real symmetric names stays the same, and any other name raises. A chain
with other sites (fermions, electrons, parafermions, mixed) takes
`thermalmps.doubled_operator` for the ket and `thermalmps._mirrored`, the
conjugate matrix by name, for the bra, on a plain `Many_Body_Chain`. Both write
the Jordan-Wigner strings out, each over its own sublattice. L needs only
A x 1 and 1 x B^T of the matrices of the product basis, so no superfermion
representation is needed. The spectrum is `krylov_spectrum_dmrg` on the
doubled chain. Traces come from `vectorize.identity_mps`, which has bond
dimension d inside each pair and 1 between pairs, so
`Tr(O r) = <<1|O x 1|r>>` is one linear functional per stored state. On
v3 the same identity and its sector version are built in C++
(`doubled_identity_mps`, `sector_identity_mps`).
`mode="ED"` builds `kron(A, B^T)` from the physical matrices, an
independent route; `tests/test_lindblad.py` matches its `Tr(L^k)` against
the doubled-chain operator. Strong symmetries are not projected out, so
every conserved sector gives its own `lambda = 0`.

**Controlled bond expansion (`cbe.py`).** `dmrg_method="CBE"` and
`tevol_method="TDVP_CBE"` are one-site DMRG and one-site TDVP with
controlled bond expansion (Gleis, Li, von Delft, PRL 130 246402,
arXiv:2207.14712; the projector formalism of arXiv:2207.13161; TDVP in
Li, Gleis, von Delft, arXiv:2208.10972). Before each one-site update the
bond is expanded from D to D+D~, `A_ex=[A|A~]` and `C_ex=[C;0]`, so the
state does not change; after the update a truncating SVD cuts it back to
`maxdim` and `cutoff`. `A~` spans the part of `H|psi>` in the discarded
space `(1-AA^dag) x (1-B^dag B)`, chosen by the shrewd selection of the
paper's Table I (four small SVDs, never the full two-site object);
`selection="naive"` does the full two-site projected SVD and is the
reference the kernel is tested against. The structure mirrors FiniteMPS.jl
(MIT, `src/Algorithm/CBE/`), with the paper's sizes: `D_ex =
ceil((1+cbe_delta) maxdim)`, `D~ = D_ex - D`, preselection to
`ceil(D_ex/w)` for an MPO bond w; in TDVP the thresholds 1e-4 and 1e-6
are relative to the norm of the unprojected object. TDVP is the
repository's symmetric second-order step, the QR of one-site TDVP
replaced by the truncating SVD. Every SVD in `cbe.py` is a full SVD
(`cbe.svd`), not `svd.py`'s Gram-matrix route: the Gram route returns U
columns orthonormal only to about `eps (s_max/s)^2`, so `1-AA^dag` was not
a projector, local energies dropped below the ground state and the energy
rose from sweep to sweep (L=40, maxm=50: -17.54 to -15.16).
`tests/test_cbe.py::test_both_svd_routes_give_exact_isometries`
pins it. `_noisy_start`
is reused unchanged: noise on the first sweep of a fresh start only.

Dispatch: `groundstate.check_dmrg_method` runs in `gs_energy`/`get_gs`
before `get_mode`, so the ED fallback of a missing extension cannot answer
a CBE request; it raises `ValueError` for an unknown name or a bad
`cbe_delta` and `NotImplementedError` naming `"python"` on v2. In a
conserved sector `mpsjulialive/cbe.jl` runs the same kernel on dense blocks,
and `_cbe_graded` splits the new directions of a bond by their charge before
they become states of its QN index; v3 runs two-site DMRG there, with a warning. On v3 `require_cbe_session` raises too when the extension is
missing or was built before `cbe.h` (no `set_dmrg_method`); the setter
call in `_session_parameters` is `hasattr`-guarded like `set_bond_ramp`,
so `"TWO_SITE"` still runs on such a build. The excited-state search, `gs_energy_generalized` and the
non-Hermitian ground state run their own solver and say so
(`groundstate.warn_two_site`). `method_key` is part of `solver_key`
and `_send_key`, so switching `dmrg_method` re-solves. `"TWO_SITE"` and
`"CBE"` are uppercase like `tevol_method`, and `"TDVP_CBE"` follows
`"TDVP_GSE"`; a separate setting, rather than a new `tevol_method`-like
name for DMRG, keeps the default byte-identical.

Measured on one core, threads pinned, cutoff 1e-12. In pure Python, CBE
is not faster for spin 1/2, since numpy's SVD dominates its cost (3.7 of
8.9 s at L=40, maxm=100). It wins for d=4, as the paper predicts. The
Heisenberg runs are 6 sweeps, the Hubbard runs 3, all from a random start:

| model | maxm | two-site s/sweep | CBE s/sweep | E, last sweep (two-site / CBE) |
|---|---|---|---|---|
| Heisenberg L=40 | 50 | 0.77 | 1.35 to 1.82 | -17.541473283931 / -17.541473284022 |
| Heisenberg L=40 | 100 | 2.0 | 3.9 to 5.4 | -17.541473299793 / -17.541473299785 |
| Heisenberg L=40 | 200 | 2.2 | 6 to 7 | equal |
| Hubbard U=4 L=16 (`_Native`) | 50 | 1.40 | 0.96 | -24.818716941774 / -24.818714752791 |
| Hubbard U=4 L=16 (`_Native`) | 100 | 6.9 | 4.8 | -24.818767009610 / -24.818764421427 |

At maxm=200 the cutoff holds D at 95, but `D~ = D_ex - D` still adds
about 125 states, which is most of the extra cost there; a smaller `D~`
rule is left open. Neel quench of the Heisenberg chain, n=14, maxm=32,
dt=0.1, 60 steps, `<Sz_7>` against ED: TDVP 0.200 s/step, max error
1.8e-3; TDVP_GSE 0.078 s/step, 1.3e-2, bond stuck at 26; TDVP_CBE 0.116
s/step, 2.0e-3, bond 32.

On `itensor_version=3` the kernel is `mpscpp3/cbe.h`, a port of `cbe.py`
on dense ITensor indices, so a conserved sector is refused there. Three
choices in it were measured. The noise of a fresh start follows the
local tensor (`random(phi,{"Complex",isComplex(phi)})`): complex noise
made every tensor of a real Heisenberg solve complex and the whole solve
about 4x slower. The weight factors of the shrewd selection, steps (a)
and (b), come from the Gram matrix `T T^dag` (one `diagHermitian`), which
is safe there because they only rank directions; the isometries, step (c)
and the final split, stay on full SVDs for the reason above, and step (c)
takes the orthonormal complement directly instead of a separate SVD.
Together these took one L=40, maxm=100 Heisenberg solve from 43.5 s to
11.6 s. The TDVP local steps follow `cbe.py`: ITensor's Lanczos
`applyExp` for a Hermitian H and `cbe::arnoldi_exp`, the exponential CLIK
uses, otherwise. The choice is `cbe::mpo_is_hermitian`, the same test as
`mpsalgebra.mpo_is_hermitian` (`||H-H^dag||_F <= 1e-12 ||H||_F`, the
difference built as an exact direct sum), taken once per
`quench_tdvp_cbe`/`evolve_and_measure_tdvp_cbe` and on every
`tdvp_cbe_step`, as `"python"` does. On a driven XXZ Lindbladian on the
doubled chain of 3 sites, 20 steps exp(dt L) at dt=0.1 from a product
state give the same `<Sz_i>` on v3 and `"python"` to 1e-13; the Lanczos
route was 9e-10 away (3e-10 at dt=0.5, 4 steps), so it did not fail there,
it only stopped following `"python"`, and the test's 1e-11 bound catches
it. Per step, on one P-core with BLAS at one thread (v3 / `"python"`): the
Neel quench of a Heisenberg chain, L=30, maxm=64, dt=0.1, 0.065 s / 0.107 s
on the Lanczos route; the driven XXZ Lindbladian above on the Arnoldi
route, maxm=64, dt=0.1, 0.0137 s / 0.0152 s on 4 physical sites and
0.155 s / 0.121 s on 8. So v3 won on the Lanczos route and lost by about
1.3x on the Arnoldi one, which was built on ITensor objects then
(`ArnoldiBasis` came later, and made a Lindbladian steady state of native
electrons 2.1 times faster). Both backends approach exp(tL) linearly in dt, 0.075 at
dt=0.5, 0.012 at dt=0.1 and 0.0023 at dt=0.02 on the worst `<Sz_i>`.
The two-site Arnoldi TDVP (`tdvp_arnoldi_step`) gives the same three
numbers from the same start, at a bond dimension that truncates nothing,
so this is the TDVP integrator on this generator and not the expansion;
it is left open.

Measured on one P-core (`taskset -c 2`), BLAS at one thread (v3 links
OpenBLAS, numpy here uses MKL), 10 sweeps from a random start, cutoff
1e-12, s/sweep, with other users' jobs on the other cores:

| model | maxm | v3 two-site | v3 CBE | python two-site | python CBE |
|---|---|---|---|---|---|
| Heisenberg S=1/2 L=40 | 50 | 0.097 | 0.142 | 0.274 | 0.424 |
| Heisenberg S=1/2 L=40 | 100 | 0.264 | 0.413 | 0.918 | 1.529 |
| Heisenberg S=1 L=40 | 50 | 0.230 | 0.225 | 0.839 | 0.867 |
| Heisenberg S=1 L=40 | 100 | 2.45 | 2.39 | 4.18 | 4.56 |
| Hubbard U=4 L=20 (d=2 sites) | 100 | 1.57 | 2.08 | 2.84 | 18.8 |
| Hubbard U=4 L=40 (d=2 sites) | 100 | 3.61 | 4.80 | 5.52 | killed after 5 min |
| Hubbard U=4 L=16 (`_Native`, d=4) | 50 | 0.241 | 0.144 | 0.523 | 0.345 |
| Hubbard U=4 L=16 (`_Native`, d=4) | 100 | 2.15 | 1.58 | 4.79 | 1.92 |
| Hubbard U=4 L=32 (`_Native`, d=4) | 100 | 4.13 | 2.11 | 8.13 | 4.77 |

The energies of the four columns agree to 1e-9 on S=1/2, where every
solve converges; on S=1 and on the d=4 chains they differ from the fifth
to the eighth digit, which is convergence in 10 sweeps, not the method
(CBE gives the lower energy in eight of the ten pairs there). So on v3, as in
pure Python and as the paper predicts, CBE does not pay at d=2, is even at
d=3 and wins for d=4, by 1.4x to 2x. The `"python"` columns of the first
six rows are from a run earlier the same day under the same pinning. The
Neel quench of a Heisenberg chain, L=30, maxm=64, dt=0.1, 20 steps, costs
0.092 s/step with TDVP and 0.145 with TDVP_CBE on v3, against 0.186 and
0.117 on `"python"`, with `<Sz_15>` equal between backends to 3e-10.

### Implicit imaginary-time steps and elementwise products (`imaginarytime.py`, `pyitensor/implicit.py`, `pyitensor/rsi.py`)

Two methods of 2026, both on `itensor_version=3` and `"python"` only, and
both with one implementation of the numerics shared by the two backends
wherever the numerics allow it.

**Imaginary time on a logarithmic grid** (arXiv:2606.02930). The grid and
the factors of a step live in Python (`imaginarytime.py`): panels
$[0,\tau_0],[\tau_0,2\tau_0],\dots,[\tau/2,\tau]$ with `nsteps` equal steps
each, and for each step a list of complex $b$ such that the step is the
product of $x\to(1+b(H-s))^{-1}(1-b(H-s))x$. The trapezoid rule is one
factor, $b=\Delta\tau/2$; the $s$-stage Gauss-Legendre rule is the diagonal
Pade approximant of $e^{-z}$, $s$ factors with $b=-\Delta\tau/q_j$ and $q_j$
the roots of its denominator. The paper solves its spectral variant as one
coupled system per panel and leaves the details to a later paper; the
product form gives the same end-of-step propagator and needs nothing but
the factor solver. The session method is `implicit_step(wf, betas, shift,
shift_energy, nsweeps, tol, krylov, maxiter)` on both backends
(`pyitensor/implicit.py`, `Chain::implicit_step`), one call per step. A
factor is a Galerkin two-site sweep over $x$, starting from $\psi$: the
local operator is $(1-bs)\theta+bH_{\rm eff}\theta$ from the $\langle x|H|x\rangle$
environments, and the right-hand side $(1+bs)P[\psi]-bP[H\psi]$ comes from
the overlap environments $\langle x|\psi\rangle$ and the mixed ones
$\langle x|H|\psi\rangle$. So no MPO for $1+b(H-s)$ and no MPS for the
right-hand side are built, which the paper does and compresses. The local
system is solved by restarted GMRES (`implicit.gmres` on the backend
namespace; ITensor's `gmres` of `iterativesolvers.h` on v3), since it is
not Hermitian for a complex $b$.

In a conserved sector v3 takes the same sweep on its QN tensors. On
`"python"` the state is brought to the graded form of `grading.py`
(`implicit._graded_copy`, which keeps the bond directions of zero weight that
a subspace expansion added), every local system is masked to the entries of
the sector, and every split is taken inside the charge blocks
(`_graded_update`). A dense split that truncates leaves weight in the other
sectors. A factor amplifies the weight below the shift, so a projection only
after each factor would not be enough. `nhlevels._runs` says where the
levels run, and `nhlevels.available` where `gs_energy` takes them by itself,
which excludes a sector.

What limits the accuracy, measured on a 10-site Heisenberg chain from the
Neel state against the exact rational propagator (order 4, 4 steps per
panel): $7\times10^{-6}$ in the energy at `cutoff=1e-12`, $5\times10^{-8}$
at `1e-16`, $10^{-10}$ with no cutoff and the default single sweep, and
$10^{-13}$ with 4 sweeps and a tight GMRES. More sweeps change nothing at
a finite cutoff: the truncation of the new directions, not the solve, is
the floor. The two backends agree to every printed digit.

A numeric shift must be the ground-state energy. The default,
`shift="ground"`, starts from `gs_energy()` and follows the lowest level
that the state shows, $l=\max(E_0,\langle H\rangle-\tau|d\langle
H\rangle/d\tau|)$, so a start in another charge sector goes to the lowest
level of its sector (`imaginarytime._GroundShift`). With
$d\tau(l-E_0)\le1/4$ the step is the plain one at $E_0$. Above it the shift
is $l$, in substeps with $d\tau(l-E_0)\le\min(1,4/n_{steps})$. In both cases
the substeps also have $d\tau(\langle H\rangle-s)\le(p/4)\min(1,4/n_{steps})$
at order $p$. The reason for this is that $l$ falls to $E_0$ as soon as $\langle
H\rangle$ moves, while the state is still far above. A start with an overlap $a$
with the ground state falls at a time of about $\log(1/a)$ over the gap, where
the steps of the grid are long, and one step at $E_0$ then has $z$ of 5 to 9,
where the factor is not $e^{-z}$. The middle of the run was wrong by up to 0.4 per
site for 20 to 100 free spins, and the end was right. The number of these
substeps is about $4/p$ times $\log(1/a)$. At the end of the run
`_GroundShift._step_error` sums the errors of the exponents of all steps, at
$\langle H\rangle$ against the lowest level, turns them into an error of $\langle
H\rangle$ with $d\langle H\rangle/d\tau=-2\,{\rm Var}(H)$, and warns above
one percent of the range that $\langle H\rangle$ goes through. When the
energy stands still while the ground state would have grown by $e^{14}$
(`GROUND_GAIN`), the step is $1/p_k(z)$ in `ceil(16/(order*nsteps))`
substeps, with $p_k$ the Taylor polynomial of $e^z$ of the even order $k$.
It has no real pole and goes to 0 on both sides. This has one limit: a
state that has to pass through several levels in turn, each a small
admixture of the one before, can stop at one of them. That the start holds
no ground state is a property of the start, so once found it holds for the
rest of the run, and a grid step in which the ground state would grow by
more than $e^{14}$ is stopped there to read the energy
(`_GroundShift.pieces`). METTS keeps the fixed
shift at $E_0$. The reason for these rules is that neither step is L-stable
at a fixed shift: the propagator of a mode tends to $(-1)^s$ when the step
is long against its energy, so with the shift a distance $m$
below $E_0$ the ground state is sent to $-1$ like everything else once
the steps exceed about $1/m$, and the projection stops
(`tests/test_imaginary_time_implicit.py::test_state_and_running_shift`
pins it). `shift="energy"`, the running energy of the paper's Anderson
run, is the other option. The ED reference shifts $H$ by its own $E_0$
too, or `expm_multiply` overflows on a step of order 100. When the ground
state would have grown by more than $e^{23}$ (`ED_GROWTH`), the start holds
none, and the run is done from the eigenvectors without the levels that
the start holds only at rounding. It warns when a symmetry block is too
large for that.

A non-Hermitian H on DMRG has no damped steps (`_evolve_general`), so an error
on a level below those of the start grows until it takes over. At the end
`_check_lowest_level` reads the amplitude of the lowest level with its left
state, and the norms of the steps give back what it was in the start. It warns
when this is below 1e-4 (`LEVEL_START`) and the state stood on another level in
between. The lower edge of the Hermitian part of H, which is known from the
band, excludes most short runs. The others take one `gs_energy()`, which the
chain keeps: 0.1 to 0.6 s of 1 to 3 s on 4 to 6 sites, and 3.6 s of 16 s on 12.

METTS takes the same steps through `metts_plan`, which hands the session's
METTS loop the list of factors of every step of the grid to $\beta/2$:
`implicit=` (a dict) on `"python"`, through `metts.py`'s workers, and
`itime_*` keywords on v3, which become an `ImplicitPlan` (namespace scope,
since GCC refuses a nested struct with default member initializers as a
default argument of its enclosing class) for `metts_imaginary_evolve`, the
loop both METTS methods now share. `itime=None`, the default, takes the
implicit steps whenever they can run and their solves are fewer than the
TDVP steps, $\lceil\beta/(2\,{\tt dbeta\_half\_step})\rceil$, with 8 steps per
panel, which matches the time-step error of TDVP at `dbeta_half_step=0.05`
(12 sites from the Néel state, against ED at $\tau=\beta/2$: $2.0\times10^{-5}$
against $2.1\times10^{-5}$ at $\beta/2=5$, $4.6\times10^{-8}$ against
$5.9\times10^{-8}$ at 25; 4 steps per panel are 5 to 30 times worse at
intermediate $\beta$). One solve costs about one TDVP step, so this is the
cheaper of the two at matched accuracy: TDVP above $T\approx0.12$ and the
implicit steps below, 1.4, 2.6 and 4.1 times faster at $T=0.1$, 0.05 and
0.02 on a 16-site METTS run (v3). The complex Gauss-Legendre factors cost
more per solve on v3, whose real storage the trapezoid rule keeps for a
real state: 3.4 times the trapezoid rule at equal solve count on that METTS
run, 1.4 times on the 12-site evolution. `itime="tdvp"` is the code of
before.

**Purification on the same steps.** `Thermal_Spin_Chain.anneal_method =
"implicit"` hands the singlet
purification to `imaginarytime.evolve` up to $\beta/2$, through
`thermal.anneal_implicit`, with the shift at the lower band edge that
`band_edges()` has already solved for, and `anneal_options` for the
keywords. `Thermal_Spin_Chain` keeps the band edges and the singlet start
between temperatures, until the Hamiltonian, the mode, the backend or a
solver setting changes (`_kept_solve`). The purification starts from the
$T=\infty$ state, which holds every energy, and that is the worst case for
the time step: in closed
form over the exact spectrum of 10 sites at $T=0.5$, the trapezoid rule
with 8 steps per panel is $10^{-3}$ off, order 8 with 2 steps per panel
$7\times10^{-9}$, and the Taylor stepper $1.2\times10^{-7}$, so the
default is `order=8`, `nsteps=2`. On MPS the floor is the truncation, four
truncating sweeps per step: $4.1\times10^{-6}$ at $T=1$ on 4 sites at
`cutoff=1e-12`, against $3.1\times10^{-8}$ for Taylor, on both backends. Against Taylor on v3 at
`maxm=64` (one thread, one P-core): 0.45, 0.91, 1.18 and 1.88 times its
speed at $T=0.5$, 0.1, 0.05 and 0.02 on 10 sites, and 1.87 and 2.80 at
$T=0.05$ and 0.02 on 16 sites, since the Taylor count grows with the
extensive $W$ and the grid does not. One complex solve costs about 3.4
MPO applications there. On `"python"` a solve costs more against an
application: 0.40 and 0.32 times Taylor's speed at $T=1$ and 0.1 on 6
sites, and 0.96 at $T=0.02$ on 8 sites. A first panel of $2/W$ instead of
$0.01$ halves the solves in closed form but not the time: the GMRES of a
long step takes more iterations, and one sweep does not follow a long
step out of the $T=\infty$ state ($8\times10^{-5}$ at $T=0.5$). The
default, `anneal_method=None`, is `thermal.auto_anneal_method`: the grid
on v3, when it can run there, $T\le$ `_AUTO_TMAX = 0.05` times the largest
coupling and Taylor needs at least `_AUTO_RATIO = 4` times as many
applications as the grid needs solves (`anneal_counts`), and Taylor
otherwise, on `"python"`, on ED and on a chain whose `anneal_step` or
`anneal_order` was set. The ratio is where the grid was much faster: 4.9
gave 1.87 times and 10.3 gave 2.80 times (16 sites), 3.0 only 1.18 (10
sites, $T=0.05$). The temperature bound is the range that was measured:
above $T\approx0.1$ the grid is less accurate at the default cutoff, and
the count alone would take it at $T=0.5$ on 100 sites (280 applications
against 64 solves), where it was never timed.
`tests/test_thermal_anneal_implicit.py`.

**The same sweep as a linear solver.** `implicit._galerkin_sweep` is the
sweep of a factor written for $(a_0+c_0H)x=b_0\psi+d_0H\psi$, and
`implicit.linear_solve` is the case $a_0=d_0=0$: $Ax=\psi$ for any MPO
$A$, with the environments of $A$ and the overlap environments of $\psi$,
the construction of ITensorMPS.jl's `linsolve`. It sweeps until the
residual $\lVert Ax-\psi\rVert$ meets the
tolerance, stops improving by a tenth, or `inverse_nsweeps` runs out, and
returns the swept iterate of smallest residual. The start, which is
$\psi$ itself, is returned only when it already meets the tolerance:
before 2026-12-02 it was a candidate like the others, so a first sweep
that raised the residual handed back the right-hand side as the solution
and stopped (the section on the direct solve of the resolvent has what
that did to `CVM_explicit`). v3 has
the same solver since 2026-12-02 (`Chain::apply_inverse_sweep`, with
`inverse_solver="sweep"`; its default stays BiCGSTAB). The residual is the norm of the
orthogonality centre of the untruncated difference $Ax-\psi$: $\langle
r|r\rangle$ from the full contraction is a cancellation of terms of order
$\lVert\psi\rVert^2$ and floors near $10^{-8}\lVert\psi\rVert$, which
stopped the sweeps early and warned for nothing below that tolerance
($8.5\times10^{-9}$ against $3.9\times10^{-14}$ on a converged 6-site
solve). `applyinverse` takes it with `inverse_solver="sweep"`, in a sector on a
copy without it, and by
default (`None`, `mpsalgebra.resolve_inverse_solver`) on `"python"`
without a conserved sector when $A$ is not proven Hermitian
(`MultiOperator.is_hermitian()`, the symbolic proof): for $z-H$ with
$\mathrm{Im}\,z\neq0$, the case of `CVM_explicit` and of the analytic
continuation, every local problem is well posed, $|z-E|\geq|\mathrm{Im}\,z|$,
while a Hermitian $A$ such as the $H-e$ of shift-invert can make one
nearly singular (the run below). A Hermitian $A$ and the other backends
keep BiCGSTAB, whose recurrence compresses after every MPS operation. On 8 sites with every state held
(`maxm=30`), $\langle\psi|A^{-1}|\psi\rangle$ is $10^{-12}$ off against
$10^{-10}$ for BiCGSTAB, for $z-H$ off the axis, $H-e$ below the spectrum
and $H-e$ between two levels, at 10 to 50 times less time, and
`CVM_explicit` on 6 frequencies is 26 times faster at the same numbers.
Under truncation (10 sites, `maxm=12`, 8 frequencies, $\delta=0.1$,
against the ED Lorentzian) the sweeps are $1.9\times10^{-2}$ of the peak
off in 22 s, with 16 warnings that the residual stayed above the
tolerance, while BiCGSTAB returned $3\times10^{73}$ of the peak after
1108 s, without a warning. On 24 sites at `maxm=40`, one resolvent
$\langle\psi|(z-H)^{-1}|\psi\rangle$ with $z=E_0+1+0.1i$ and
$\psi=S^z_{12}|\mathrm{GS}\rangle$ took 67 s by the sweeps, $9\times10^{-4}$
(relative) off the value at `maxm=120`, which `maxm=80` reproduces to
$2\times10^{-7}$, with a warning of a residual of $6.4\times10^{-2}$:
the overlap is far more accurate than the residual. BiCGSTAB took 1893 s
and returned $3\times10^{9}$, without a warning. That divergence of
BiCGSTAB, still the solver of every other backend and of a Hermitian $A$,
reproduces in a second on `itensor_version=3`: $z-H$ with
$z=E_0+1+0.1i$, $\psi=S^z_5|\mathrm{GS}\rangle$, 10 sites at `maxm=12`,
returned $\lVert x\rVert/\lVert b\rVert=3\times10^{64}$ after the 1000
iterations of `cvm_nit`, and $H-e$ below the spectrum, positive definite,
stopped at once on its truncated recurrence with a true relative residual
of $10^{-2}$. Since 2026-11-21 every BiCGSTAB solve of `applyinverse` on
DMRG measures its true relative residual $\lVert Ax-b\rVert/\lVert
b\rVert$ once (`mpsalgebra.check_bicgstab`: on `"python"`, on v3
without a conserved sector and on `"julia_live"`, $Ax$ and the difference
are formed with nothing truncated and the norm is read off the
orthogonality centre, through the session's `residual_norm` or
`mps_residual_norm`, since the density-matrix apply has a floor set by
$\lVert A\rVert\lVert x\rVert$ that reads 1.0 for a true residual of
$1.4\times10^{-7}$ next to a level; v2, and v3 in a sector, apply and sum
by the session's routes with the `maxm` cap lifted and the cutoff at 0;
one MPO application next to the two of every iteration), warns above
`BICGSTAB_WARN` = 10 times the requested `delta`, and raises above
`BICGSTAB_RAISE` = 1, where $x$ is worse than $x=0$ (picked for the
author). A converged solve measured
$1.1\times10^{-5}$ at `delta` = $10^{-5}$. On `"python"` and, since
2026-11-21, on v3 without a conserved sector the recurrence forms every
product and every sum exactly and truncates once (`_bicstab`,
`Chain::bicstab` with `exact_apply_truncated` and `exact_sum_truncated`;
v3 in a sector keeps the old body as `bicstab_truncating`). Next to a level
with every state held this reaches a tolerance the density-matrix routes
could not: on 8 sites at a shift of $10^{-8}$ and `delta` = $10^{-5}$, v3
converges to $6.9\times10^{-6}$ in 0.3 s, where the old recurrence stopped
at 0.62 after 2.5 s. Where `maxm` limits the solve it is 2 to 4 times
slower and no better, and the cases above diverge as before (20 sites at
`maxm=40`: 2258 s against 539 s, both raised by the check), so the
divergence does not come from the route of the apply. A guard inside the
recurrence that returns the iterate of smallest residual (C++ on v2/v3,
`pyitensor`'s `_bicstab`, `bicgstab.jl`) is a lead
(`tests/test_bicgstab_residual_check.py`,
`tests/test_audit_2026_11_21_exact-arith.py`). The check is not cheap: on 20
sites on v3 it took 122 s next to a solve of 111 s at `maxm=40`, and
164 s of 272 s at `maxm=60`, since it forms $Ax$ without truncation.
These times were measured on the density-matrix route before 2026-11-21
and were not measured again on the exact route. A cheaper form,
$\langle x|A^\dagger A|x\rangle-2\,\mathrm{Re}\langle
b|A|x\rangle+\langle b|b\rangle$ from an $A^\dagger A$ MPO built at
cutoff 0, was tried on 2026-11-21 and was slower still (not understood, not
committed); a cheaper check is a lead.
Nothing guarantees convergence for an indefinite $A$. In a seeded run
(8 sites), shift-invert Arnoldi with a target 0.05 above a triplet warned
of a residual of $1.2\times10^{-5}$ against $10^{-6}$ and returned
$-2.374$, which is not a level of the chain (the triplet is at $-2.504$),
while BiCGSTAB from the same start found $-2.504$. The cause is the
truncation at `cutoff=1e-12`, amplified by $\lVert A^{-1}\rVert=20$, and
not the stop rule: without it, 10 sweeps give the same residual and the
same $-2.374$, and at `cutoff=1e-14` the sweeps return $-2.504$ (with a
residual of $3.7\times10^{-6}$, still warned). BiCGSTAB stops on the
residual of its own recurrence, which is built from truncated sums, so it
does not measure such a floor.
`tests/test_inverse_solver_sweep.py`. The compiled backends raise for
`"sweep"`; a port is `Chain::implicit_step`'s sweep with the mixed
environments dropped.

**Elementwise products by recursive sketched interpolation**
(arXiv:2602.17974). It builds the compressed product directly, one core
at a time, at a cost O(n d^2 chi^3), against at least O(chi^4) for the
exact product followed by a compression. The kernel is one array function,
`rsi.hadamard_arrays`, on the backend namespace like `task.py`. The states
go out through the sessions' `mps_site_arrays` and come back through
`mps_from_site_arrays`, new on v3 (`Chain::mps_from_site_arrays`, fresh
links on `sites_`, one sweep from the right with `Cutoff` 0) and on
`"python"` (two exact sweeps, since `position()` needs a known centre).
Both work on dense sites. In a conserved sector the arrays go in and out
through `mpsinterop.py` (`hadamard._SectorStates`), since a product of two
states of the sector stays in it. The authors' Python code has no licence,
so it is not used. Two departures from the paper: the interpolation
tolerance is relative to the first pivot, and the sketch columns and the
re-interpolated inputs are rescaled as they are built, with the scale put
back at the end, since amplitudes of order $2^{-n/2}$ underflow in a
product past a thousand sites. `method="direct"` (the Kronecker product,
then a sum with the zero state, which every session truncates to its
cutoff and `maxm`) is the reference.

### METTS: the backends and the collapse bases that are refused (`vevtk/mettsvev.py`)

The guards are `metts_vev`'s backend checks and `_check_basis`, run
before any sample; the rules behind them are in `.claude/rules/thermal.md`.
What they refuse:

METTS works with `itensor_version=3` (at least 3 sites), `"python"` and
`"julia_live"`. It is not available on `itensor_version=2`, where it raises
an error. It raises for a non-Hermitian $H$, since the samples
$e^{-H/2T}|i\rangle$ give the average of $e^{-H^\dagger/2T}Ae^{-H/2T}$. It
also raises if the samples cannot leave one sector of a charge or a parity
that $H$ conserves. This is the case when every basis operator commutes
with a conserved particle number or $S^z_{\rm tot}$. It is also
the case for a single $S^x$ when $H$ conserves $\sum_i S^x_i$. A charge
that $H$ breaks can still leave a discrete symmetry, and a basis that
commutes with it is refused too. Examples are $\prod_i 2S^x_i$ on spin
1/2, $e^{i\pi S^z_{\rm tot}}$ on spin 1 with an anisotropy
$E(S_x^2-S_y^2)$, and $e^{2\pi i S^z_{\rm tot}/3}$ with a term
$S_+^3+S_-^3$. The symmetry can also act on part of the chain, with a
weight of its own on each site. Examples are $S^z_0$ of a spin coupled
to the rest only by $S^z_0S^z_1$, and $4S^z_1S^z_2$ on an Ising chain
with a term $S^x_iS^x_{i+1}S^x_{i+2}$. With `basis_ops=("Sz",)` both are
refused. A projector such as `Proj0` of a clock site collapses on the
number states, so it is refused where $H$ keeps $\sum_iN_i$ mod $Z$.
A kinetic constraint can also trap the samples, with no symmetry at all.
In the PXP chain, $P^\downarrow_{i-1}S^x_iP^\downarrow_{i+1}$ flips a
spin only when both neighbours are down, so the product states split
into fragments. A basis whose operators do not mix the states of a
site, as `("Sz",)` here, is accepted only if every site can flip for
every state of its neighbours, directly or with the help of sites that
can, with no condition on them. A site that flips only under a
condition on its neighbours is refused too. An example is the East
chain, where $(\tfrac12+S^z_{i-1})S^x_i$ flips spin $i$ only when spin
$i-1$ is up: the product states are connected, but the samples mix
slowly, with an error bar that does not show it. This test is
sufficient and not necessary, so it can refuse a basis that would work.
The error message names a basis that mixes every site, such as
`("Sz","Sx")`. On a fermion chain METTS raises for every given basis, since $H$
conserves the fermion parity and no Hermitian operator of one fermion site
changes it. With no `basis_ops=`, fermion, boson and clock chains on v3 and
`"python"` take the collapse of a conserved sector (`vevtk/mettssector.py`,
`own_collapse`) with one charge for every state: blocks of neighbouring sites
are measured in random bases of all their Jordan-Wigner states, so the parity
changes from sample to sample. A boson chain with
a pair term $AA+A^\dagger A^\dagger$ keeps the parity $(-1)^N$, and `N`
keeps it on each site, so `basis_ops=("N",)` is refused there. The
quadrature `X`, $X=A+A^\dagger$, changes the boson number, so
`basis_ops=("N","X")` mixes the number states on any boson chain. The
default `basis_ops` avoids all of this on a spin chain.

A two-site step sees a term of H only through the two sites that it
updates, so from a product state it cannot open the bond that a longer
term crosses. When a term of H skips a site, a sample is therefore
expanded in the subspace of H before its first imaginary-time steps, and
both states of `metts_dynamical_correlator` are expanded again before
their first two real-time steps, on v3, `"python"` and `"julia_live"`
(`tests/test_audit_2026_12_23_metts9.py`). A bond padded by
`set_pad_bonds` counts as below full, since its width is not its rank.
`metts_vev` with a list reads the operators on one or two sites off one
sweep per sample (`metts.LocalSweep`, `Chain::metts_local_sweep`) when
this folds fewer site tensors than one MPO per operator, and it keeps one
MPO for every other operator.

### 4.6 The Julia backend (`mpsjulialive/`)

`itensor_version="julia_live"` drives a live, in-process Julia session
(via [`juliacall`/PythonCall.jl](https://github.com/JuliaPy/PythonCall.jl),
`mpsjulialive/juliasession.py`) with its own set of modules mirroring the
top-level ones (`mpsjulialive/groundstate.py`, `vev.py`, `mps.py`,
`mpo.py`, `dynamics.py`, ...) that talk to Julia's ITensors.jl instead of
the C++ pybind11 extension. This is an independent implementation, not a
shared protocol with the C++ path — a feature missing on one side simply
isn't implemented there yet. The subsections below follow the order in
which the pieces landed; the current architecture of conserved sectors,
the extra site types, parity-odd MPOs, clones and the shared
dynamical-correlator dispatch, with the load order of the `.jl` files, is
in "The parity surface on `julia_live`" at the end of this section.

`juliacall` replaced an earlier PyJulia-based bridge: PyJulia requires the
Julia build's PyCall to be linked against a matching libpython (the same
class of ABI landmine documented in §2 for the C++ extension) and needs a
`compiled_modules=False` workaround for slow/broken precompilation.
`juliacall` avoids both, and self-provisions Julia plus the required
packages (`ITensors`, `ITensorMPS` 0.4, `KrylovKit`, `VectorInterface`,
pinned in `src/dmrgpy/juliapkg.json`) into its own managed project the
first time
`mpsjulialive` is imported — no manual Julia download step. One porting
detail worth knowing: unlike PyJulia, `juliacall` does *not* implicitly
convert a Python `list` of `str` into a Julia `Vector{String}` (it wraps
it as a lazy `PyList{Any}`, which fails to dispatch against
strictly-typed Julia functions like `sites.jl`'s `get_sites`); every call
site that used to rely on that now goes through
`juliasession.to_julia_strvec()`, which forces the conversion explicitly
via `juliacall.convert`.

**Start state and noise.** Every `julia_live` DMRG-family solve that has
no state of its own starts from `mpsalgebra.jl::dmrg_start_state`,
`random_mps(sites; linkdims=k)` with `k = min(maxm, bond_ramp_start)` (10
by default; `mpsjulialive/mps.py::start_linkdims`/`start_mps`, built on
`self.jlsites` rather than through the chain's `random_state()`): the
fresh branch of `groundstate.py`'s Hermitian and non-Hermitian
`gs_energy`, `generalized.py`, `nhdmrg.py::julia_random_mps` (so
`nhdmrg()` and the non-Hermitian generalized solve) and each state of
`excited.jl::excited_states_dmrg`. `get_gs.jl::make_sweeps(...; noise,
taper=true)` puts `sc.noise` on sweeps 1 to `div(nsweeps,2)` only, as v2,
v3 and `"python"` do, and `get_gs_dmrg` and `excited_states_dmrg` receive
`self.noise`; `get_gs_generalized` applies the noise it is given on outer
iterations 1 to nsweeps/2 (`taper=false` on its one-sweep schedules, as
v3's `Chain::gs_energy_generalized`). The non-Hermitian solves stay
noise-free on purpose (see the ITensorNHDMRG discussion below), so for
them the start is what matters. `random_state`/`mps.random_mps` stay
product states for their other consumers. Until the 2026-09-25b pass
every solve started from `random_mps(sites)`, a bond-dimension-1 product
state, and the Hermitian ones got no noise, so a Hamiltonian that couples
two sites across a site carrying no term had nothing to entangle the pair
through and stopped at a classical product state with no warning: $-0.5$
against $-1.0$ on the Heisenberg chain on the even sites of 6, $-1.5$
against $-3.232051$ on an 8-site next-nearest-neighbour chain, and
$\langle H\rangle=-0.5$ against $-1.0$ for `Thermal_Spin_Chain` at $T=0$,
whose physical Hamiltonian lives on the even sites of the doubled chain
(2026-09-25b record, finding 7). Every solve now carries run-to-run noise
from its random start, and a warm 16-site solve went from 1.5 s to 2.1 to
2.35 s, a cost not isolated further.

The KPM dynamical correlator's Chebyshev-moment recursion runs natively
in Julia (`mpsjulialive/kpm.jl`'s `kpm_moments_full`/
`kpm_moments_accelerated`, driven through `kpm.jl`'s own `apply_op`/
`mpsalgebra.jl`'s `summps`), one call per correlator rather than one
Python↔Julia round trip per Chebyshev step. `mpsjulialive/dynamics.py`
only builds the scaled-Hamiltonian MPO and the two seed wavefunctions in
Python (mirroring `pyitensor/chain.py`'s own pure-Python KPM algorithm,
since `julia_live` has no single `Chain` session object comparable to
`self._session` on the C++/pure-Python backends for `kpmdmrg.py` to
dispatch to directly), then hands the whole moment loop to Julia in one
call. Measured directly on a 30-site Heisenberg chain: eliminating the
per-step round trip only closed part of the gap to the compiled ITensor
v3 backend (v3: 23.4s, Julia native loop warm: 34.0s, vs. 37.7s for the
earlier per-step Python loop) — most of the remaining time is genuine
Julia-side tensor-contraction/truncation cost (`alg="densitymatrix"`
SVD-based `add`/`contract`), not Python↔Julia marshaling overhead.

**The KPM window's lower edge** is `e0` only when `e0` is a solve's lower
band edge of $H$. `groundstate.mark_lower_edge()` says so; only a plain
Hermitian solve in `_gs_energy_julia()` sets it, and the mark holds the
state and energy it was made for, so every other writer of `e0` or `wf0`
(`gs_energy_generalized()` on every route, the setters, a take of an
injected state, `restart()`) retires it without a line of its own, the way
`mark_injected()`'s mark works. `mpsjulialive/dynamics.py` reads
`emin = e0 if e0_is_lower_edge(self) else _min_energy(self,H)`, and the
origin of the lines stays `e0`. The two band-edge helpers there,
`_min_energy()` and `_max_energy_bound()`, put back the solver key and this
mark in their `finally` (`groundstate.solve_marks()`/
`restore_solve_marks()`), since their solves run at a clamped
`maxm`/`nsweeps` and would otherwise leave the restored state looking
stale. The session backends need no mark: their window is
`minimum_energy()`, which solves whenever the state carries no energy of
its own. Until the 2026-09-25b pass the window took `e0` whatever had
written it, so after `gs_energy_generalized()` with $\lambda$ above $E_0$
($A=2\,\mathrm{Id}$, $A=1.5+0.4S^z_0$) the moments diverged and the call
raised, and with $\lambda$ below $E_0$ the window was too wide
(2026-09-25b record, finding 10).

**Follow-up optimization**: `kpm_moments_full`/`kpm_moments_accelerated`
originally called `mpsalgebra.jl`'s `applyoperator()` once per Chebyshev
step, which does *two* truncated MPO-MPS contractions per call
(`contract(A,psi)` plus a second contraction against an identity MPO —
the same "fixes a bug" workaround documented above for `tdvp.jl`'s
`apply_clean`, which switched to `ITensorMPS`'s own higher-level
`apply()` for the same reason, on the TDVP side, to fix a *different*
bug). `mpsalgebra.jl`'s `apply_op()` does the same swap, cutting one of
the two contractions per moment (not a clean 2×, since the identity-MPO
contraction is against a trivial bond-dimension-1 operator, much cheaper
than the contraction against the real, bond-growing scaled Hamiltonian).
Measured directly on the same 30-site chain: 34.5s → 28.4s warm (~18%
faster), narrowing the gap to v3 from ~1.47× to ~1.21× slower. Peak
positions confirmed unchanged against the existing ED cross-check after
the change. `apply_op()` is shared between `kpm.jl`'s recursion and
`tdvp.jl`'s `apply_clean()` (which layers its own `orthogonalize!()` on
top, needed for `tdvp()`/`dmrg()` inputs but not for KPM's) — it lives in
`mpsalgebra.jl`, loaded before both, rather than as two independently
maintained near-duplicates. `mpsalgebra.jl`'s `summps()` (the `add()`
wrapper the Chebyshev recursion sums consecutive Chebyshev vectors with)
now also takes an explicit `cutoff` argument: `add()`'s own default
(`1e-15`) is three orders tighter than dmrgpy's usual configured cutoffs,
so every moment step used to silently keep far more Schmidt values than
`self.kpmcutoff` called for, up to `kpmmaxm`. The KPM seed vectors
(`psi1`/`psi2` in `mpsjulialive/dynamics.py`) are now also built via
`apply_op()` rather than the older `applyoperator()`, closing the one
spot the original optimization pass left on the old primitive.

Real-time TDVP evolution (`timedependent.py`'s `evolve_and_measure_dmrg`/
`evolution_dmrg_DC`, submode `"TD"`) is implemented the same way —
`mpsjulialive/tdvp.jl`'s `evolve_and_measure_tdvp`/`quench_tdvp` run the
whole nt-step trajectory in one Julia call, driving `ITensorMPS.jl`'s own
`tdvp()` (already exported by the `ITensorMPS` dependency; no separate
`ITensorTDVP.jl` package needed). One real-time step is `exp(-i·dt·H)`,
i.e. `tdvp()`'s complex evolution parameter is `-im*dt`. Two real,
non-obvious `ITensorMPS`/`ITensors` bugs had to be worked around to get
this correct, both confirmed by direct inspection of the intermediate
tensors' index structure rather than guessed at from the stack trace
alone:

- `mpsalgebra.jl`'s `applyoperator()` (`contract(A,psi)` plus a
  second contraction against an identity MPO, "this fixes a bug" — a
  *Site*-index priming issue) leaves the *Link* indices of its result
  carrying a stale nonzero prime level. This is invisible to KPM (which
  only ever feeds `applyoperator()`'s output back into more
  `applyoperator`/`summps`/`inner` calls), but `tdvp()`'s internal
  environment bookkeeping (`ProjMPO`) cannot handle it: it aborts deep
  inside `KrylovKit.expintegrator` with "... but the indices are not
  permutations of each other" on the affected Link index. `tdvp.jl`'s
  `apply_clean()` uses `ITensorMPS`'s higher-level `apply()` instead
  (`contract()` is the lower-level primitive both `applyoperator()` and
  `apply()` are built on, but only `apply()` avoids the stale prime).
- Whenever `tdvp()`'s input MPS did not come straight from `dmrg()`
  (e.g. `evolution_ABA()` first applies an operator via
  `mpsjulialive/mpo.py`'s `MPO.__mul__`, which still goes through
  `applyoperator()` for other callers' sake), the same stale Link prime
  reappears — and, confirmed directly, `orthogonalize!()` alone does
  *not* clear it. `evolve_and_measure_tdvp()` therefore explicitly
  `noprime(copy(wf),"Link")`s (never mutating the caller's own MPS) before
  `orthogonalize!()`-ing and starting the TDVP loop.

Both paths were validated directly against exact diagonalization
(quench from a Néel-favoring field to a Heisenberg chain, mirroring
`examples/time_evolution/tdvp_VS_ED_time_evolution`): `evolve_and_measure` agreed with
ED to ~8e-7 on a 4-site chain, and `evolution_DC`'s quench correlator
agreed to ~9e-11 on a 6-site chain.

Excited states (`get_excited_states`/`get_excited`, `n>1`, Hermitian) and
the single-site reduced density matrix (`get_rdm`) are implemented the
same way: `mpsjulialive/excited.jl`'s `excited_states_dmrg` runs the
whole *n*-state loop in one Julia call (one new warm state per additional
excited state, a random MPS of link dimension `min(maxm, bond_ramp_start)`
swept with `sc.noise` on its first half since the 2026-09-25b pass, see
"Start state and noise" above, deflated against every wavefunction found
so far via `ITensorMPS.jl`'s own orthogonality-penalty
`dmrg(H, wfs, psi0, sweeps; weight)`, mirroring
`mpscpp3/chain_session.h`'s `Chain::excited_states` and
`pyitensor/chain.py`'s `excited_states`); `mpsjulialive/densitymatrix.jl`'s
`reduced_dm` is a direct Julia port of `pyitensor/chain.py`'s
`reduced_dm` (itself a port of `Chain::reduced_dm`). All four divide the
state by its norm, $\sqrt{\langle\psi|\psi\rangle}$, since the 2026-09-25b
pass; before, all four divided by $\langle\psi|\psi\rangle$, a quirk kept
for cross-backend consistency on the grounds that it was a no-op for a
unit-norm state, which a state set by hand need not be: $c\,s$ gave
$\rho/c^2$, trace 0.25 at $c=2$ (2026-09-25b record, finding 11).
`densitymatrix.py::reduced_dm`
also scales the state by $1/\sqrt{\mathrm{Re}\langle\psi|\psi\rangle}$
before it dispatches (skipped within $10^{-14}$ of 1, so a solved state is
handed over byte-identical), which makes `get_rdm` the matrix of the ray
whatever a backend's formula does, and `densitymatrix.jl` takes the
last-site guard `pyitensor/chain.py` got for 2026-08 finding 16, line for
line, where `get_rdm(i=ns-1)` raised `BoundsError` (finding 12). Validated directly: excited
energies matched the golden values of a 4-site chain to ~3e-15 (a
test since replaced by `tests/test_excited_states_pyitensor.py`, against ED), and
`get_rdm` matches the existing backend-agnostic `reduced_dm_projective`
to ~1e-15. `n==1` and non-Hermitian excited states already worked before
this — they route through `gs_energy()`/the generic MPS Arnoldi method
(default `algebra/arpacktk.py`'s IRAM, via `mpsalgebra.mps_excited_states`;
`algebra/arnolditk.py`'s `mpsarnoldi` remains available for comparison),
neither of which is backend-specific.

Bond entanglement entropy (`MPS.get_bond_entropy`, used e.g. by
`entropy.py`'s `central_charge`) was missing entirely on the Julia
backend (`mpsjulialive/mps.py`'s `MPS` class had no `get_bond_entropy`/
`get_site_entropy` methods at all — a plain `AttributeError`, not a
crash inside a dispatch branch). `mpsjulialive/entropy.jl`'s
`bond_entropy` computes it the standard MPS way, via SVD of the two-site
tensor at that bond (mirrors `pyitensor/chain.py`'s `bond_entropy`,
itself a port of `Chain::bond_entropy`) — much cheaper than the generic
`get_correlation_entropy`/`"explicit"`-dmmode fallback the Julia backend
already had (still the only option for multi-site correlation entropy,
just not for a single bond). Validated directly: a 2-site Heisenberg
singlet gives exactly ln 2 (the analytically known Bell-pair
entanglement), and on a 6-site chain the bond entropy at the first bond
exactly matches the existing generic `get_site_entropy` (which computes
the same quantity a completely different way, through
`reduced_dm_projective`).

Since 2026-12-23 the entropies of `"python"` and v3 read the state once.
`entropy.all_bond_entropies` takes every bond from one sweep
(`get_entropy()`, `get_CFT_central_charge()`). The density matrices of one
and two sites (`densitymatrix.py`: `get_site_entropy`, `get_pair_entropy`,
`get_mutual_information`) come from one contraction of the exported site
arrays. `ONE_CONTRACTION = False` takes the loop of one expectation value
per element, which v2, `julia_live` and ED always use, for spins up to
S=3/2. An ED state of a chain with a larger spin takes `_general_dms`, and on
`"python"` and v3 the spin can be any. The projectors of that loop
exist on spin chains and spinless fermions. Every other chain takes
`_general_dms`: the same contraction with the string of each site type, on
the site arrays of a `"python"` or v3 state, or on those of an ED vector
(`_ed_arrays`, which takes the order of the ED basis from
`EDchain.digit_strides`, so a new chain class needs nothing there). A list of
sites instead of one gives the matrix of all of them (`_block_dm`, up to
`BLOCK_MAXDIM` = 4096 states).

Under an ED mode the bond entropy and `get_rdm` are read off the ED vector,
on `julia_live` as on the other backends. The mode is resolved before the
branch of a backend, since `get_rdm(mode="ED")` once answered by DMRG there
(the record's lead `session-julia-ed-guard-carveout-rdm-bond-entropy`).

The CVM dynamical-correlator submode (`get_dynamical_correlator(...,
submode="CVM")`, `cvm.py`) needed almost no Julia-specific code at all:
its correction-vector CG solve (`cvm.py::cvm_correction_vector`) is
already implemented purely with backend-agnostic MPS/MPO algebra
(`self.toMPO()`, MPS `+`/`-`/scalar-`*`, `.dot()`), which already works
against `julia_live`'s `mpsjulialive.mpo.MPO`/`mpsjulialive.mps.MPS`
classes without any changes. The only thing standing in the way was that
`cvm.py` unconditionally called `self._session.set_sweep_params(...)` to
point every MPO application at `cvm_maxm` rather than the DMRG `maxm`
(no `_session` object exists for `julia_live` to call this on);
`cvm.py::_set_cvm_sweep_params` now temporarily overrides `self.maxm`
instead for that backend, since that's what
`mpsjulialive/mpo.py`/`mps.py` actually read. Validated against ED with
the same tolerance `examples/dynamical_correlator/dynamical_correlator_VS_ED/main.py` uses
for the C++/pure-Python backends (`1e-6`) — matched to `~2e-15` here, in 3
CG iterations per frequency point. `dynamical_correlator` hands its ground
state to `cvm_correction_vector(wf0=)`, since at a `cvm_maxm` other than
`maxm` the chain solved again there, and the phase of the new state could
flip the sign of the spectrum.

Wiring this up surfaced a real bug in
`mpsjulialive/dynamics.py::get_dynamical_correlator`: its first version
declared `name=`/`delta=`/`es=` as its own named parameters (with
KPM-flavored defaults) purely so it could compute the KPM moments
directly in the same function, which silently captured a caller's
`es=`/`name=`/`delta=` kwargs out of `**kwargs` before they could reach
`cvm.dynamical_correlator` — confirmed directly, `submode="CVM"` ran on
a completely different, wrong frequency grid as a result (CVM's own
`np.linspace(0.,10.0,100)` default instead of the caller's requested
window). Fixed by splitting the KPM implementation out into its own
`_kpm_dynamical_correlator` and making the public
`get_dynamical_correlator(self,submode="KPM",**kwargs)` take no named
parameters of its own — mirroring the top-level
`dynamics.py::get_dynamical_correlator`'s own signature, which was never
vulnerable to this because it never declared submode-specific parameters
either.

The TDZ dynamical-correlator submode (complex-time evolution +
perturbative real-axis reconstruction, `tdz.py`, arXiv:2311.10909) needed
only one new backend primitive, same as CVM: the whole algorithm is
otherwise generic MPS/MPO algebra (`self.toMPO()`, `.dot()`) already
working on `julia_live`. That one primitive is a single complex-time-step
propagator (`tdz.py::_advance_complex_time_step`, formerly gated to
`itensor_version in (3,"python")`) — `mpsjulialive/tdvp.jl`'s `tdvp_step`
already generalizes to it with **no changes**, since `-im*dz` is exactly
the right formula whether `dz` is real (the `evolve_and_measure_tdvp`/
`quench_tdvp` case) or genuinely complex (TDZ's per-step contour
increment); only a thin Python wrapper
(`mpsjulialive/timedependent.py::advance_complex_time_step`) was needed.

Wiring TDZ up caught a second occurrence of the same stale-Link-prime bug
documented above for TDVP: `tdz.py`'s first evolved state,
`self.toMPO(A)*wf_g`, goes through the same `applyoperator()` path
`evolution_ABA()` does, and `tdvp_step` had only been sanitized against
that inside `evolve_and_measure_tdvp`'s own wrapper loop, not inside
`tdvp_step` itself — so any *other* direct caller (TDZ's driver loop in
`_complex_time_correlator`) hit the identical failure. Fixed by moving
the `noprime(copy(psi),"Link")` + `orthogonalize!()` sanitization into
`tdvp_step` itself, so it runs on every step regardless of caller,
instead of relying on each call site to remember to pre-clean its input
— a small, one-time cost next to the sweep itself. Validated against the
same golden test `tests/test_dynamical_correlator.py` uses for the other
backends: peak within `0.03` of the exact 4-site Heisenberg gap
(`0.658919`) — landed at `0.68`.

METTS (`metts_vev`, finite-temperature sampling, arXiv:1002.1305) needed
no new evolution primitive either — its imaginary-time half-beta
propagation is exactly `tdvp_step` again, with a purely imaginary rather
than purely real/complex effective step, the same generalization TDZ's
paragraph above already relies on. What it does need, unlike CVM/TDZ, is
genuinely new machinery: the sequential-sampling collapse of an MPS onto a
new classical product state (`mpsjulialive/metts.jl`'s
`metts_collapse_to_cps`), since nothing already backend-agnostic performs
that. Rather than deriving it as a fresh ITensor-level tensor primitive
(the route `mpscpp3/chain_session.h`'s C++ port took, via `diagHermitian`/
`setElt`), `metts.jl` is a value-level port of `pyitensor/metts.py`'s
already-validated NumPy implementation: at each site, extract the local
MPS tensor as a plain Julia array (`Array(T, s, right_link)`), rotate into
the eigenbasis of the requested single-site operator via a plain matrix
product, sample from the resulting marginal, and rebuild a bond-dimension-1
product state from the sampled eigenvectors by hand (mirroring
`build_product_state()`/`product_state()` on the other two backends).
`LinearAlgebra.eigen(Hermitian(...))` replaces `np.linalg.eigh`/
ITensor's `diagHermitian` for the per-site eigendecomposition (cached once
per `(opname, site)` pair, same as both other backends, since it never
changes across a sampling run), and a hand-rolled inverse-CDF categorical
sampler replaces `np.random.Generator.choice`/`std::discrete_distribution`
(no `Distributions.jl` dependency declared in `juliapkg.json`, and this is
the only place one would be needed). The whole `nwarmup+nsamples` Markov
chain runs inside one Julia call, same design as `kpm.jl`'s moment
recursion and `tdvp.jl`'s `quench_tdvp`. Passing the list of observable
MPOs to sample together across that one call needed no explicit
Python→Julia list conversion (unlike `sites.jl`'s `get_sites`/
`read_operator.jl`'s `toMPO`, which both need `to_julia_strvec` because
their signatures declare a strict `Vector{String}` parameter): confirmed
directly that `juliacall`'s default `PyList{Any}` wrapping already
transparently unwraps each element back to its real underlying Julia
object on indexing, for any Julia function that doesn't itself declare a
stricter parameter type. Validated against exact ED thermal averages the
same way `tests/test_metts_vev.py` already does for the other two
backends (several seeds, energy and local magnetization, generous
Markov-correlated-error tolerance) — no systematic bias, deviations
consistent with the reported (correlated, so likely optimistic) standard
error. `metts_dynamical_correlator` (the real-time finite-temperature
generalization, arXiv:2405.18484) is now ported too, in the same
`metts.jl` file: for each retained METTS sample, `apply_op`
(`mpsalgebra.jl`, the same primitive KPM/TDVP already share) applies the
`B` operator once to build `v(0)=B|phi>`, then `tdvp_step` — the exact
same real-time-evolution primitive `evolve_and_measure_tdvp`/`quench_tdvp`
already use, just with a purely real rather than purely imaginary `dt` —
advances `v(t)`/`w(t)=phi(t)` independently under `H`. No manual
norm-restoration step is needed the way `mpscpp3/chain_session.h`'s C++
port requires for the deliberately non-unit-norm `v(t)` (see that file's
own comment): this backend's `tdvp_step` already passes `normalize=false`
to ITensorMPS's `tdvp()` for every caller (unlike ITensorTDVP's hardcoded
`DoNormalize=true` the C++ port has to work around), so `v`'s norm simply
falls out of the (truncated but otherwise unitary) evolution itself.
`tdvp_cutoff`/`tdvp_maxdim` are wired through as ordinary per-call
arguments to Julia's `tdvp_step`/`apply_op`, unlike v3's hardcoded
restriction to this chain's own `cutoff`/`maxm`.

The last two dynamical-correlator submodes needed no new Julia code at
all, only dispatch routing: `dcex.py` (submode `"EX"`, correlator via
exact diagonalization in the excited-state subspace) only calls
`self.get_excited_states()` (already backend-agnostic, see above) and
generic `MultiOperator`/MPS algebra (`.dot()`, `A*wf`) before dropping
into plain NumPy/SciPy (`eigh`); `distribution.py`'s maxent path
(submode `"maxent"`) is built the same way on top of
`vev.py::power_vev`. Validated `"EX"` the same way
`tests/test_dynamical_correlator.py` already does for the other
backends — cross-checked directly against `"KPM"` and `"CVM"` on the
same chain/operator/frequency grid, landing on the exact same peak
(diff `0.0`) rather than just the analytic gap. `"maxent"` is wired up
for parity but not actually functional on *any* backend right now —
`distribution.py::get_distribution_maxent` imports
`dmrgpy.maxenttk.pymaxent`, which doesn't exist in this checkout
(confirmed directly: `ModuleNotFoundError`), so it hits the same
`except: print("Not functional yet"); exit()` regardless of
`itensor_version` — a pre-existing, cross-backend gap, not something
introduced or left broken by this work. (Since 2026-10-23 the module
exists: `maxenttk/pymaxent.py` is a Newton solution of the convex
maximum-entropy dual in a Legendre basis, with PyMaxEnt's
`reconstruct(mu, bnds) -> (sol, lambdas)` interface, and
`padetk/bruteforcepade.py` is the Thiele continued fraction `"CVMimag"`
continues with; both submodes now run. Since 2026-12-23 the default
interval of energies is $[-b/50, b]$, with $b$ twice the ratio of the last
two moments, so the curve follows the units of H.)

The fermionic 4-point correlator tensor (`MPS.get_four_correlation_tensor`,
`<Cdag_i C_j Cdag_k C_l>`) was missing the same way bond entropy was — no
`get_four_correlation_tensor` method at all on `mpsjulialive/mps.py`'s
`MPS` class — and needed the same fix: just add the method, delegating
to `entropytk/correlationentropy.py`'s `ctmode="explicit"` (a
Python loop of `MultiOperator` products + `.aMb()`/`.dot()`, already
generic). Validated directly against ED on the same well-gapped free-fermion
model `tests/test_four_point_correlator.py` uses (agreement to `~2e-15`).
`ctmode="full"` was ported afterwards: `gs_extra.jl`'s
`four_correlation_tensor` builds one exact MPO per tuple and contracts
`inner(psi',M,psi)`, filling the conjugate partner as pyitensor does. It
is the default on a `julia_live` chain of spinless fermions, and raises on
any other site type, which keeps `"explicit"`.

`get_four_correlation_tensor_explicit`'s Python loop
(`entropytk/correlationentropy.py`) didn't exploit the tensor's own
Hermitian symmetry
(`<Cdag_i C_j Cdag_k C_l>^dagger = Cdag_l C_k Cdag_j C_i`, so
`ct[i,j,k,l]` and `ct[l,k,j,i]` are complex conjugates) the way
`ctmode="full"`'s C++/pyitensor implementations already did via their
own `accelerate` flag — added the same `accelerate=True` default there
too (skip one representative of each `(current,conjugate)` pair,
fill in its mirror from the other), an exact, not approximate,
speedup. This mattered for `fermionchain.Spinful_Fermionic_Chain_Native`
(added alongside the interleaved `Spinful_Fermionic_Chain`, see the
model table above): its self.C/self.Cdag are flat, single-flavor-per-
entry lists (`Cup`/`Cdn` interleaved as mode `2*i`/`2*i+1`, matching
`Spinful_Fermionic_Chain`'s own indexing exactly, so the two classes'
tensors compare index for index) added purely so this already-generic
`ctmode="explicit"` path works unchanged for it.

`ctmode="full"` (the C++-accelerated path) was then added for this
class too, via a dedicated `Chain::four_correlation_tensor_spinful()`
(`mpscpp3/chain_session.h`/`bindings.cc`) — the existing
`Chain::four_correlation_tensor()` couldn't be reused as-is, since it
hardcodes the literal `"Cdag"`/`"C"` operator names, undefined on
ITensor's `ElectronSite` (only `Cup`/`Cdn`/`Cdagup`/`Cdagdn` are). The
new method instead hands ITensor's own `AutoMPO` the flavor-resolved
names directly and relies on its built-in automatic fermionic-sign
insertion (`autompo.cc`'s `isFermionic()`/`fermionicTerm()`, triggered
by any operator name starting with `'C'`) to do the Jordan-Wigner
threading — a deliberate, one-off exception to this codebase's usual
rule of threading Jordan-Wigner strings explicitly at the Python level
for backend-agnosticism (see `multioperatortk/jordanwigner_spinful.py`);
safe here only because this calculation always builds and discards its
own fresh, self-contained `AutoMPO`, not a change to the general
Hamiltonian/MPO pipeline. Since 2026-11-22 there is a second exception, in the
Hamiltonian pipeline itself but narrow: on v3, a Hamiltonian of a chain
of spinless fermion sites whose hoppings and pairings would carry more
than `groundstate.NATIVE_STRING_FACTORS` explicit `F` factors keeps the
names of those two-fermion terms (`groundstate.native_strings`,
`MultiOperator.to_terms(native_strings=)`), since svdMPO's cost grows
with the length of an explicit string (90 s against 18 s on a
Gaussian-basis Hamiltonian of 128 orbitals). Parity-odd and four-fermion
terms, every other operator and the real-time routes keep the explicit
strings, and below the threshold every MPO is built as before. `entropytk/correlationentropy.py::
get_four_correlation_tensor_cpp` dispatches to whichever C++ method
matches `type(wf.MBO)`.

Measured (n=3,4,5,6,12 orbitals): `Spinful_Fermionic_Chain_Native`'s
`ctmode="full"` is the fastest of all four combinations (native/
interleaved × explicit/full) tried at every size, including n=12 (24
flat modes: ~620s vs ~890s for `Spinful_Fermionic_Chain`'s own
`ctmode="full"`, a ~30% win — see
`examples/staticcorrelators/four_correlation_tensor_spinful_native`). Before this
C++-accelerated path existed, native's only option
(`ctmode="explicit"`) still beat interleaved's `ctmode="full"` at
n=3..6, by a margin that grew with n there but did not continue to
n=12 (the two `ctmode="explicit"` numbers alone came back to
essentially tied, ~700s each) — adding `ctmode="full"` for this class
is what restores and extends the win at n=12. This remains the one
calculation checked so far where the native-site class wins at all,
since it is a static overlap computation rather than an iterative
two-site search, so it never pays the two-site combined-local-
dimension penalty documented in `Spinful_Fermionic_Chain_Native`'s own
class docstring.

A third implementation, `ctmode="sweep"` (`Chain::four_correlation_tensor_sweep`,
`mpscpp3/chain_session.h`/`bindings.cc`, plain non-native-spinful sites
only), replaces `ctmode="full"`'s `O(N^4)` *independent* AutoMPO builds
with a single-sweep, environment-reuse algorithm following the idea of
[ITensorCorrelators.jl](https://github.com/ITensor/ITensorCorrelators.jl).
Only the `N(N-1)(N-2)(N-3)` pairwise-distinct-index entries go through
the fast sweep (nested loops over four strictly increasing sites
`a<b<c<d`, each level extending a running left environment by exactly
one site rather than rebuilding it, with both `Cdag`/`C` tried at each
of the four operator sites); the remaining, subdominant `O(N^3)`
repeated-index entries fall back to the same per-tuple AutoMPO method
`ctmode="full"` uses, since those need same-site multi-operator products
(e.g. `Cdag_i C_i = N_i`) the sweep isn't built to produce. Reordering
the four fermionic operators from the abstract `(i,j,k,l)` order into
physical site order picks up the standard fermion-anticommutation sign
(parity of the reordering permutation) *plus* one further correction:
of the six possible `Cdag`/`C` type patterns across the four sorted
sites, the two that strictly alternate (`Cdag,C,Cdag,C` or
`C,Cdag,C,Cdag`) need no extra sign, but the other four (which have at
least one pair of *adjacent same-type* operators) need one more flip on
top of the plain permutation parity — this was found empirically (every
entry with such a pattern disagreed with `ctmode="full"` by exactly this
sign, for every site quadruple and chain length tried, before the
correction was added) rather than purely re-derived by hand from Jordan-
Wigner strings, though it traces to the same extra `-1` that
`jordanwigner.py`'s `CC()`/`CdagCdag()` carry but `CdagC()`/`CCdag()`
don't (reordering two *same-type* operators into JW-canonical form costs
one more local `F`/`Adag` or `F`/`A` anticommutation than a mixed pair
does). Validated to machine precision against `ctmode="full"` and to ED
solver tolerance across `n=4..8` (every index tuple, not just a sample)
and spot-checked at `n=16`; measurably faster than `ctmode="full"` at
every size tried, by a margin growing with `n` (~1.4x at `n=6` up to
over 2.5x at `n=16` for a nearest-neighbor Hubbard chain at fixed
`maxm=60` — absolute numbers are noisy across runs on a shared machine
(measured 2.8x-3.4x at `n=16` across separate runs), but the *trend*,
measured within any single run, consistently holds — see
`examples/staticcorrelators/four_correlation_tensor_sweep_VS_full`,
whose Part 3 loop actually runs and reproduces this trend, rather than
reporting only development-time measurements that would not be
reproducible from the checked-in tree; `n=20` was also checked
informally during development, ~4.4x, but is not part of the shipped
example since a single `n=20` `ctmode="full"` call alone takes ~5
minutes). `accelerate` (default `True`) only gates the subdominant
repeated-index fallback here — unlike `ctmode="full"`'s own
`accelerate`, which skips ~half of the *dominant* per-tuple AutoMPO
builds via conjugate-pair symmetry, this method's dominant pairwise-
distinct sweep pays its cost (the shared environment sweep, and six
cheap per-pattern `eltC()` evaluations) once regardless of how many
output entries a given leaf value gets scattered into, so there's no
equivalent saving to skip there — confirmed directly (`accelerate=True`
vs.\ `False` gives identical wall-clock on the dominant part).

`four_correlation_tensor_sweep()` originally renormalized its internal
copy of `wf` before the fast-sweep computation (`psi /=
innerC(psi,psi).real()`, mirroring `reduced_dm()`'s convention of the
time, which the 2026-09-25b pass replaced by a division by the norm), but
the repeated-index fallback loop calls `innerC(wf,...)` on the raw,
un-renormalized `wf` — a real bug, caught by code review, not by any of
the (unit-norm-only) validation above: for any non-unit-norm input MPS
(e.g. `wf*c` for a scalar `c`, as opposed to an already-converged DMRG
ground state, which is unit-norm to solver precision and so didn't
expose it), the two halves of one output tensor came back scaled
inconsistently with each other *and* with `ctmode="full"`/`"explicit"`.
Fixed by dropping the renormalization entirely, matching
`four_correlation_tensor()`'s own convention (no enforced normalization,
caller's responsibility) exactly — confirmed with a direct repro
(`wf*3.0`: `ctmode="full"` scales every entry by $3^2=9$ as expected;
`ctmode="sweep"` did too only on the repeated-index entries, and by
$1/9$ on the pairwise-distinct ones, before the fix). The same bug,
same fix, applies to the `pyitensor/chain.py` port below.

Not ported to `Spinful_Fermionic_Chain_Native`: that class's
`ctmode="full"` gets its Jordan-Wigner threading for free from ITensor's
own `AutoMPO` acting on flavor-resolved operator names, since two
flavors share one physical site there — a different threading problem
than this sweep's per-flat-mode gap rule solves, not attempted here.

The same algorithm was then ported to `pyitensor/chain.py::
Chain.four_correlation_tensor_sweep` for `itensor_version="python"` —
close to a mechanical transcription of the C++ version, including
`_four_pt_perm_table()` (the same sign/index-role table, generated with
`itertools.permutations` instead of hand-rolled `next_permutation`), with
one adaptation: this engine never primes `Link`-tagged indices to keep a
self-overlap's bra and ket from colliding the way `chain_session.h`'s
`dag(prime(psi.A(site),TagSet("Link")))` does (see `mpsalgebra.py`'s
`inner()`) — instead the bra side is built once per outer site `a` via
`mpsalgebra.py`'s own `_fresh_link_copy(psi)` (freshly relabeled `Link`
indices, physical indices untouched), and the running environment
carries one leg from the *ket*'s own unrelabeled links and one from this
fresh bra copy's links; the boundary `delta` "shortcut" tensors are built
from `commonIndex` on each side (ket vs.\ fresh-bra) rather than from a
single primed/unprimed pair. Matched the C++ version and ED to machine
precision immediately (0 mismatches out of every distinct- and
repeated-index tuple tried, `n=5`), confirming the ported sign table is
correct and the fresh-link-copy substitution is a faithful translation,
not just an analogous-looking one. Real but smaller speedup than the C++
version (~1.2–1.4x at `n=5..7`, vs.\ ~1.4–4.4x at `n=6..20` for
`itensor_version=3`): pure-Python loop/function-call overhead is a
bigger fraction of the per-step cost here than the underlying NumPy
linear algebra, so there is less for environment reuse to save on
relative to the total.

### The four-point tensor as batched GEMMs (`pyitensor/fourpoint.py`)

`ctmode="batched"` is a third implementation of the same tensor, and the
default on `"python"`, v3 and `julia_live`. On the last two it runs on the exported site arrays
(`mpsinterop.export_arrays`, dense also in a sector), on chains whose sites
are all spinless or all native spinful. `"sweep"` and `"fold"` stay as
fallback and reference. It exists because both of the others are shaped
wrong for the hardware. `"sweep"` and `"fold"` evaluate one tuple's worth
of MPS transfer at a time -- a chain of
`chi x chi` by `chi x d x chi` contractions -- and there are `O(n^4)` such
tuples, each contraction individually far too small to keep a BLAS call
busy. On top of that, `"sweep"` shares environments only across the
pairwise-*distinct* tuples; the `O(n^3)` repeated-index ones fall back to
independent per-tuple folds, and a smaller count times a costlier per-tuple
price still wins: instrumented at `maxm=20`, that fallback is 61–65% of the
sweep's own runtime at `n=12`, `16` and `20`. Fixing only the distinct half
would therefore cap the achievable speedup below 1.6x.

The reorganization is a trie. Written in site-sorted order, a tuple becomes
a sequence of at most four *ranks* -- rank `r` is the `r`-th smallest
distinct site the four factors occupy, carrying the product of whichever
factors sit there, with the Jordan-Wigner `F` folded in. Two tuples that
agree on their first `r` `(matrix, parity)` steps have the same partial
environment *whatever sites those steps landed on*, so all `n_modes^4`
tuples collapse onto a trie of a few dozen matrix sequences (75 shapes for a
spinless chain: `m! * S(4,m)` = 1, 14, 36, 24 for `m = 1..4` distinct sites,
times the mode-name combinations, minus every shape whose composed local
matrix vanishes -- which on spinless sites is most of the repeated-index
enumeration, `Cdag*Cdag = 0`). Each trie node holds one array of
environments, `(B, chi, chi)` with `B` up to `C(n, r)`, batched over the site
combinations that realize it, and one site of the sweep becomes, per node,
exactly two GEMMs:

    X[b,j,p,k] = sum_i  E[b,i,j] A_op[i,p,k]
    E'[b,k,l]  = sum_jp X[b,j,p,k] conj(A)[j,p,l]

each reshaped into a single `(B*chi, chi) x (chi, d*chi)` matmul. Distinct
and repeated tuples go through the same machinery, so the trie subsumes the
sweep's environment reuse and extends it to the half the sweep never
covered.

A real state is contracted in float64. Of two shapes that are conjugate to
each other, `T[l,k,j,i] = conj(T[i,j,k,l])`, only one is kept. The matrix
of the partner at a rank depends only on the matrix of the shape at that
rank, so whole subtrees go, about half of the nodes, and the other half of
the tensor is filled by conjugation. `get_two_particle_density_matrix` is
read off the same tensor by one anticommutation when the operators are the
C of the chain (`correlationentropy._pairs_from_tensor`).

Every *convention* is inherited from `four_correlation_tensor_fold` rather
than re-derived, because that is the one implementation covering all tuples
under a single rule and already validated against the AutoMPO+`to_mpo`+
`inner` pipeline: operator matrices indexed `[ket, bra]` and applied as
`tensordot(A, mat, ([1],[0])).transpose(0,2,1)`; same-site factors composed
in increasing factor-position order; and the Jordan-Wigner string reduced to
one statement covering gap sites and operator sites alike — *a site carries
an extra `F` iff the number of factors placed up to and including it is
odd*, which is what the fold's incremental `carry != odd` test amounts to.
The cross-site reordering sign `_four_pt_site_sort_sign` depends only on the
rank assignment, so it is constant across every site combination realizing
one shape and is applied once per shape at scatter time.

The one thing not inherited is the gauge. The fold re-runs
`psi.position(mn)` per group so it can start from an identity left
environment; a single left-to-right batched pass cannot re-gauge per tuple,
so this calls `psi.position(1)` once and grows the operator-free left
environment `E0` alongside the trie. Closing is still a plain trace, because
`position(1)` leaves every site to the right right-canonical.

Two implementation notes that are load-bearing:

- **The arrays are read through `backend.xp().asarray`, not
  `np.ascontiguousarray`.** `chain.py::_mps_arrays_lpr` uses the latter,
  which on a device backend is a silent device→host copy per site — the
  exact round trip the GPU port exists to avoid — so `fourpoint.py` carries
  its own `_arrays_lpr`. That single conversion, `O(n chi^2 d)`, is the only
  host↔device traffic in the whole calculation apart from one leaf-value
  transfer per site; `tests/test_four_point_correlator.py::
  test_batched_stays_on_the_device` asserts it by the returned array's
  *type*, since a kernel that transferred every step would return identical
  numbers, only slower.
- **It is deliberately not routed through `backend.jit`.** The composites
  that module fuses have shapes fixed by the bond dimension, which
  `set_pad_bonds` can freeze; this one's leading axis is the environment
  batch, which changes at every site and every trie node by construction, so
  jitting would trade one dispatch for thousands of retraces. The batch is
  what replaces the fusion: one GEMM here already carries what would
  otherwise be tens of thousands of calls. That is also why this is a GPU
  target at all — at the ~0.35 ms eager dispatch floor Phase 0 measured,
  164430 separate `chi=20` contractions would cost ~57 s of pure dispatch at
  `n=30`, more than the entire calculation costs on one CPU core.

Measured single-threaded (`MKL_NUM_THREADS=1`), spinless chain, `maxm=20`,
full tensor, `"sweep"` / ITensor v3 (C++) / `"batched"`: `n=16`, 10.65 s /
6.69 s / 0.38 s; `n=30`, 117.3 s / 72.4 s / 7.4 s — 15.9x over the
pure-Python sweep it replaces and 9.8x over the compiled C++ backend, from
NumPy. (The `n=30` v3 number is a separate process on the same host with the
same pinning.) For `Spinful_Fermionic_Chain_Native` the comparison is
against `"fold"`: 1.29 s → 0.22 s at 5 sites, 3.02 s → 0.31 s at 6, with the
crossover at 4 sites — below that the trie build is a fixed cost the tensor
is too small to amortize. See
`examples/staticcorrelators/four_correlation_tensor_batched_VS_sweep`. The
v3 numbers here are those of its C++ sweep, before v3 took the batched
engine too.

On a device the same kernel is the one calculation in this library that
wins below the chi ~ 120-160 crossover `docs/gpu_cpu_performance.md`
establishes for everything else, and for a reason worth stating plainly:
the arithmetic per array operation comes from the tuple batch, not from
bond dimension, so it does not need a large chi to clear the dispatch
floor. H200 against one Xeon core, n=30, warm: 0.97 / 0.95 / 0.98 s at
`maxm` = 20 / 40 / 80 against 1.89 / 9.44 / 22.81 s on the host (2.0x,
9.9x, 23.3x) and against 24.7 / 40.0 s for the compiled v3 backend at the
first two (25x, 42x). The device column does not move across the range --
it is entirely dispatch-bound, the GEMMs are free at these sizes -- so
every one of those ratios is a lower bound and the growth is the host
getting slower. The price is a ~20-25 s near-constant cold run, which is
XLA compiling one kernel per array shape and which `set_pad_bonds` cannot
touch here (what varies is the batch, not the bond): worth it for several
tensors in one process, or at maxm=80 where a single cold run is already
break-even at 0.92x. The ground state does not need to be on the device --
`_arrays_lpr` converts the MPS once, so `backend.set_backend("jax")`
immediately before the call is enough, which sidesteps DMRG's own
below-crossover device tax.

**Blocking, and why the block width is a budget rather than a constant.**
The trie as described holds `O(n^3)` live environments at level 3 --
`6*C(n,3)`, which is fine at n=30 (140 MB at chi=20) and 6.0 GB at n=100.
The sweep is therefore split on the *first occupied site*: tuples whose
smallest site falls in a given range are swept together. That split is exact
rather than an approximation, and for a reason that falls straight out of
the trie -- two tuples merge only when their `(matrix, parity, site)`
prefixes agree, so environments with different first sites never meet, and
partitioning on that site costs no arithmetic at all.

The block *width* is the knob, and both extremes are wrong. One block is the
6.0 GB above. One block per site holds only `6*C(n-a,2)` (0.19 GB at n=100,
chi=20) but issues n times as many array operations -- and on a device each
pays the ~0.35 ms dispatch floor, so n=100 would spend ~50 s in pure
dispatch, reintroducing exactly the cost the batching exists to remove. So
`_block_width()` solves a byte budget (`_LIVE_BYTES`, 2 GB) for the width:
one block for everything up to about n=40, 11 first-sites per block at
n=100/chi=20, one per site only when chi is large enough to force it. The
scatter is bounded the same way -- codes are accumulated incrementally as
the trie descends (`code*(n+1)+site`) and a leaf node's values are aligned
to `itertools.combinations` order by a single `argsort`, rather than through
a dense `(n+1)**m` table that would be 1.66 GB per m=4 node at n=100.

Measured at n=100 (maxm=20, chi=20, 10^8 tuples, 23.5M distinct-index leaf
values, a 1.6 GB output tensor): 481.6 s on one Xeon core, 19.9 s warm on an
H200 -- and, unlike n=30, 103.7 s *cold* as well, i.e. 4.65x even for a
single one-shot tensor, because the near-constant compile cost is now small
against an 8-minute host run. At maxm=40: 2171.8 s / 79.1 s warm / 328.6 s
cold. Agreement with the host stays at 1.8e-15 to 2.8e-15.




`get_four_correlation_tensor(ctmode=...)`'s default changed from a fixed
`ctmode="explicit"` to `ctmode=None`, resolved per-wavefunction by the
new `_four_correlation_tensor_default_ctmode()`
(`entropytk/correlationentropy.py`): `"batched"` whenever it applies
(`"python"`, and v3 on one fermionic site type), else `"sweep"` (v3 on
chains that are not native spinful, and `julia_live` on spinless sites),
else `"fold"` (native spinful sites), else `"full"` whenever it applies,
else `"explicit"`. An explicit `ctmode=` argument is unaffected — it is
still a hard request
that raises if unavailable, not a hint the resolver can override. ED-
backed wavefunctions (`edtk/edchain.py`, `pyfermion/mbfermion.py`) never
reach the resolver at all: they hardcode `ctmode="explicit"` themselves,
as before. Verified the resolver picks the right mode across every
backend actually reachable from the public API (`itensor_version` `2`
falling back to ED when the C++ extension is not compiled, `3`,
`"python"`, and `Spinful_Fermionic_Chain_Native`), and made it use
`getattr()`/`hasattr()` defensively rather than assume `wf.MBO` always
carries `.itensor_version`/`._session` — cheap insurance since the
function is easy to reach with an unusual `wf.MBO` from outside the two
call sites it is actually designed for.

Investigated whether `get_correlation_matrix`'s default `dmmode="fast"`
(`entropytk/correlationentropy.py::correlation_matrix_fast`, `n` MPO
applications total rather than `explicit`'s `n(n+1)/2` two-operator
products) could also work on `julia_live` — `mpsjulialive/mps.py`'s
`get_correlation_entropy`/`get_correlation_entropy_density` already
force `dmmode="explicit"`, and this turned out to be necessary, not an
arbitrary choice: `dmmode="fast"` builds an MPO for a single bare
fermionic operator (`Cdag[i]`, odd particle-number parity) before
combining it with another, and `ITensorMPS.jl`'s OpSum-to-MPO compiler
rejects that outright ("Parity-odd fermionic terms not yet supported by
OpSum to MPO conversion", confirmed directly) — `explicit` avoids the
problem by always building the two-operator *product* (`Cdag_i C_j`,
even parity) before ever converting to an MPO. Not pursued further: it's
a real `ITensorMPS.jl` limitation, not a bug on this side, and
`explicit` is already fast in absolute terms (0.29s for a 10-site
chain's full correlation matrix) — a from-scratch fermionic-JW-string
MPO builder to work around it would be a disproportionate amount of new
code for a performance-only win on an already-cheap operation. The
limitation was later worked around without such a builder, by sending
parity-odd operators in their Jordan-Wigner form (see "The parity
surface on `julia_live`" below), and `dmmode="full"` now calls
ITensorMPS's own `correlation_matrix` on spinless fermions.

Since 2026-12-23 the default route on `"python"` and v3 tries one sweep of
the state first, for operators of one or two sites
(`correlation_matrix_pairs`, over `correlator.sweep_vevs`). It is exact,
without the truncated `X_i|wf>` of `"fast"`, and it returns to the other
routes when the sweep does not serve the state or an operator.

A final sweep of every remaining `self._session.` call site reachable
from `julia_live` (`grep -rl "self\._session\." *.py`, checked against
what each call site's own top-level dispatcher actually routes for that
`itensor_version`) turned up two more real gaps, deliberately left
unfixed rather than pursued further, since both fall outside the
"already-generic code, just needs a dispatch branch or a small native
Julia primitive" pattern every fix above followed:

- **`vev.py`'s `npow=` kwarg** (`sc.vev(op, npow=2)`, computes
  `<X^2>`/`<X^n>` via repeated MPO application instead of building the
  `O(n^2)`-term squared operator directly) — `mpsjulialive/vev.py`'s
  `vev(MBO,MO)` takes no `**kwargs` at all, so this raises a plain
  `TypeError` for `julia_live` rather than silently misbehaving. This
  sentence used to draw that contrast against nothing in particular; the
  2026-09 audit (finding #6) found the `mode="ED"` path *was* the one
  silently misbehaving — `EDchain.vev(self,op,T=0.,**kwargs)` swallowed
  `npow` and returned `<op>` for every `n`, so `gs_energy_fluctuation()`
  on any ED route (explicit, or `mode.py`'s automatic fallbacks) was
  computing `sqrt(|<H>-<H>^2|)`. ED honours `npow` now, and raises on the
  cases it cannot answer (`NotImplementedError` at `T>0`, `ValueError`
  for a negative `npow`), so `julia_live` is genuinely the last backend
  where this kwarg is unimplemented (it no longer is: the `julia_live`
  `vev` now has the signature of `vev.py`'s `multi_vev`, and
  `gs_energy_fluctuation` goes through `vev.energy_variance` there too).
  The one example exercising it, `examples/utilities/power_vev/main.py`, sets
  `sc.itensor_version = "julia"` directly (bypassing
  `setup_julia()`/`_reset_dmrg_state()` entirely) — the legacy,
  already-inert subprocess-based backend documented below, not
  `julia_live` — so it wouldn't validate this fix even if made.
- **`get_distribution`/`kpmdmrg.py::general_kpm`** (spectral distribution
  of an arbitrary operator, not just the Hamiltonian; has example
  coverage in four `examples/magnetization/magnetization_distribution*` scripts and
  `examples/dynamical_correlator/dynamical_correlator_shift`, but no
  `pytest` coverage) — unlike everything above, this is not a
  wire-up-already-generic-code fix: `kpmdmrg.py::general_kpm_moments`
  depends on `scale_operator()`, which calls `self.lowest_eigenvalue()`/
  `self.bandwidth()` (`manybodychain.py`), both of which route through
  `self.clone()` → `deepcopy(self)` — and `julia_live`'s live Julia
  session handles (`self.jlsites`, every `MPS.jlmps`/`MPO.jlmpo`) are not
  established to be deepcopy-safe (this is exactly why
  `dynamics.py::_max_energy_bound`/`excited.py`'s energy-bound helpers
  were written as their own mutate-and-restore functions instead of
  calling `bandwidth()`/`lowest_eigenvalue()` directly, see their
  docstrings). Doing this properly means generalizing that same
  mutate-and-restore pattern from "the Hamiltonian, negated" to "an
  arbitrary caller-supplied operator" — real, but new design work rather
  than a small addition, so left as a documented follow-up rather than
  implemented here.

**Fixes from an independent multi-angle code review of the whole Julia
backend** (8 finder passes + per-finding verification, run once the above
was otherwise feature-complete): six real, confirmed issues, all fixed
directly rather than left as follow-ups —

- `cvm.py`'s `_set_cvm_sweep_params` (the `julia_live` equivalent of
  `self._session.set_sweep_params`) is now a context manager
  (`_cvm_sweep_params`) instead of a plain set-and-return-the-old-value
  function: `self.maxm` is restored via `finally`, so a CG blow-up mid-loop
  (or a standalone call to the public `cvm_correction_vector`, which
  previously never restored it at all) can no longer leave `self.maxm`
  permanently stuck at `cvm_maxm`.
- `dynamics.py`'s `julia_live` branch now checks `self.is_hermitian(...)`
  before dispatching, the same way the `(2,3,"python")` branch already
  does — previously a non-Hermitian Hamiltonian silently ran the
  Hermitian-only KPM/CVM/TDZ math and returned numerically wrong output.
  There was no non-Hermitian route to fall back to for `julia_live` at
  the time (that needs `applyinverse()`), so this raises a clear
  `NotImplementedError` instead. `applyinverse()` and the NH-KPM
  recursion now exist there (`bicgstab.jl`, `nhkpm.jl`), see "The parity
  surface on `julia_live`" below.
- `mpsjulialive/excited.py`'s `get_excited_states_dmrg` now honors
  `self.excited_gram_schmidt` (previously silently dropped — `excited.jl`
  has no Gram-Schmidt step of its own), applying the same generic,
  backend-agnostic `algebra.arnolditk.gram_smith` the top-level
  `get_excited_states`'s own `purify=True` path already uses, and
  recomputing energies against the orthogonalized states to match.
- `mpsjulialive/dynamics.py`'s `_max_energy_bound` now restores
  `self.maxm`/`self.nsweeps`/`self.hamiltonian` in a `finally` block —
  previously a `self.gs_energy()` failure partway through (a real
  possibility for a live juliacall session) would leave the chain
  object with a negated Hamiltonian and clamped bond dimension/sweep
  count for every later call.
- `mpsjulialive/tdvp.jl`'s `evolve_and_measure_tdvp` now explicitly
  renormalizes every step (matching `quench_tdvp`'s own existing pattern,
  and `mpscpp3/chain_session.h`'s `tdvp_step`, which passes
  `"DoNormalize",true`) — `tdvp_step`'s own `normalize=false` stays
  unchanged, since `tdz.py`'s `advance_complex_time_step` also calls
  `tdvp_step` directly and its physically-meaningful norm decay (the
  whole point of TDZ's damping mechanism, arXiv:2311.10909) must not be
  renormalized away.
- `mpsjulialive/tdvp.jl`'s `tdvp_step` no longer forces `mindim=2`: that
  floor was a guessed fix for a bug later found to be the stale-Link-prime
  issue (fixed separately, see above) and was never confirmed necessary:
  neither `mpscpp3`'s own `tdvp_step` nor `pyitensor/tdvp.py`'s `svd`
  calls force a floor above ITensor's own default of 1, and forcing 2
  could pad in a spurious singular value at a bond whose true Schmidt
  rank genuinely is 1 (e.g. a near-product state on a small chain).

One more finding was fixed as a cleanup rather than a correctness bug:
`mpsjulialive/excited.jl`'s `excited_state_dmrg` had copy-pasted the
`Sweeps`-construction + stdout-silencing boilerplate a third time
(`get_gs.jl` already had two near-identical copies); both are now built
on shared `make_sweeps`/`run_quiet` helpers in `get_gs.jl`.

A seventh candidate (`densitymatrix.jl`/`entropy.jl` lacking a bounds
check when `site`/`b` is the chain's last site) was recorded here at the
time as a pre-existing, deliberately-preserved limitation shared
identically by `pyitensor/chain.py` and `mpscpp3/chain_session.h`, and
left as-is. That was false on both counts: `pyitensor` had been guarded
since 2026-08 finding 16, and v2 and v3 return the last-site matrix to
$10^{-11}$, so only `julia_live` had it, `get_rdm(i=ns-1)` raising
`BoundsError`. `densitymatrix.jl::reduced_dm` has taken `pyitensor`'s
guard since the 2026-09-25b pass (2026-09-25b record, finding 12).

(A separate, older subprocess-based Julia path, `itensor_version="julia"`
via `juliarun.py`, is not reachable through the normal public API and
should be treated as legacy/inert.)

**A second review round** (run against the KPM optimization + the six
fixes above together) found two of those fixes were themselves
incorrect, plus several smaller cleanup items — all fixed, and this time
backed by persisted regression coverage (`tests/test_julia_live.py`,
`julia_live`'s first, since the first round's validation was ad hoc and
non-committed):

- `evolve_and_measure_tdvp`'s new renormalization (previous round, above)
  forced the state to *unit* norm every step instead of preserving its
  own starting norm — diverging from `quench_tdvp`'s existing
  `norm0`-target pattern in the same file, and silently rescaling every
  result by `1/‖wf‖²` whenever the input wasn't already unit-norm (e.g.
  `evolution_ABA()`'s `wfA = A*wf`, for any non-unitary `A`). Now
  captures `norm0 = ‖wf‖` once at entry and renormalizes to that every
  step, matching `quench_tdvp` and the pure-Python reference's physical
  behavior.
- The non-Hermitian guard added to `dynamics.py`'s `julia_live` branch
  (previous round, above) ran *before* submode dispatch, so it
  unconditionally blocked every submode — including `submode="EX"`,
  which already has a working, itensor_version-agnostic non-Hermitian
  path (`dcex.py` → `excited.py`'s `excited_states_non_hermitian`, not
  gated on `itensor_version` at all) and `submode="maxent"`. The guard
  now only fires for `submode in ("KPM","CVM","TDZ")`, matching what its
  own error message already claimed.
- Both renormalization sites now use `norm(psi)` instead of
  `sqrt(abs(inner(psi,psi)))`: `tdvp_step()`'s own `orthogonalize!(psi,1)`
  guarantees a well-defined orthogonality center on its output, so
  `ITensorMPS`'s `norm()` short-circuits to a cheap `O(D²)` single-tensor
  norm instead of a full `O(N·D³)` chain contraction — confirmed via a
  live benchmark (`N=40`, `D=60`: ~4ms vs ~1.18s per call).
- `mpsjulialive/dynamics.py`'s `_same_mps` had an unused `jlsites`
  parameter left over from the same cleanup that removed it from its
  sibling `_kpm_moments_full`/`_kpm_moments_accelerated` — dropped, and
  `same_mps`/`summps` on the Julia side gained the `cutoff` argument
  described above.

The commit that introduced this round's fixes claimed "new targeted
tests" without actually adding any (`tests/`/`examples/` were untouched)
— `tests/test_julia_live.py` now covers exactly the four behaviors that
commit described validating: CVM's `maxm` restoration, the non-Hermitian
dispatch split, `evolution_ABA`'s norm preservation, and the KPM peak
position after the `apply_op`/`summps` changes. The whole file is skipped
if `juliacall`/Julia isn't available, the same way `tests/` already skips
itensor_version 2/3 when the corresponding compiled extension isn't
present.

#### Generalized-eigenvalue and non-Hermitian DMRG on `julia_live`

`mpsjulialive/generalized.jl` and `mpsjulialive/nhdmrg.jl` close what
`ROADMAP.md` listed as the single biggest structural gap in this backend:
the generalized eigenproblem $H|\psi\rangle=\lambda A|\psi\rangle$ and
non-Hermitian DMRG, both of which previously existed only on
`itensor_version` `3`/`"python"` and raised `NotImplementedError` here.

Both follow the same "reuse the backend-agnostic algebra, write a Julia
primitive only for the piece that genuinely needs it" pattern as CVM and
TDZ above:

- `generalized.jl::get_gs_generalized` is the Hermitian solver — the same
  self-consistent Lagrange-multiplier iteration as
  `pyitensor/dmrg.py::dmrg_generalized` and
  `Chain::gs_energy_generalized`, i.e. rebuild `Heff = H - lambda*A`
  exactly (`add(...; cutoff=0.0)`), run one ordinary `dmrg()` sweep
  against it, reset `lambda` to the swept state's generalized Rayleigh
  quotient, repeat. The whole loop runs in one Julia call (same design as
  `kpm.jl`/`tdvp.jl`), so no MPO/MPS marshalling per outer sweep;
  `groundstate.gs_energy_generalized` gained a `julia_live` branch, and
  its pre-existing `self._session is None` guard was narrowed to exclude
  this backend, which legitimately has no session object at all.
  Cross-checked against `scipy.linalg.eigh`'s exact generalized
  eigensolver and against pyitensor: agreement to ~1e-15
  (`tests/test_dmrg_generalized.py`, now parametrized over `julia_live`
  too).
- `nhdmrg.jl::get_nhdmrg_pair` and
  `generalized.jl::get_gs_generalized_nhdmrg` are the non-Hermitian plain
  and generalized solvers. Unlike the other three backends, the local
  sweep here is *not* a dmrgpy port of ITensorNHDMRG.jl — it is
  ITensorNHDMRG.jl (an unchanged copy of its `src/` in
  `mpsjulialive/ITensorNHDMRG/`, loaded by `juliasession.py` before the
  other Julia files, since its compat entry refuses ITensorMPS 0.4). The retry
  loop and two-sided eigen-residual certificate in `nhdmrg.py` are built
  purely on generic `MultiOperator`×MPS algebra, so they are shared
  unchanged; `mpsjulialive/nhdmrg.py` supplies only a per-attempt
  function, and `nhdmrg.py`'s `nhdmrg()`/`nhdmrg_generalized()` were
  refactored to call an `attempt()` closure instead of `self._session`
  directly.

Two ITensorNHDMRG-specific corrections were needed, both documented in
full in `nhdmrg.jl`'s header, and both **invisible on a
complex-*symmetric* Hamiltonian** — which is what every non-Hermitian
model previously in `tests/`/`examples/` happens to be, since their
hoppings are symmetric and every non-Hermitian piece is diagonal. Pinning
them down needed a genuinely non-symmetric model, hence
`tests/test_nh_dmrg.py::nh_asymmetric_hopping_chain` and
`examples/non_hermitian/nhdmrg_julia_asymmetric_VS_ED` (Hatano-Nelson
asymmetric hopping + staggered imaginary potential):

1. **Left-vector convention.** ITensorNHDMRG's `ProjNHMPO` builds its
   "adjoint" projector from `dag(swapprime(conj(H), 0 => 1))`; since
   these sites carry no QNs (`sites.jl` uses plain `Index(...)`), `dag()`
   is just a conjugation, the two conjugations cancel, and what it
   actually sweeps against is `swapprime(H, 0 => 1)` = $H^{T}$. So its
   returned `wfl` solves the *transpose* eigenvalue equation
   $H^{T}|wfl\rangle=\lambda|wfl\rangle$, whereas dmrgpy's convention
   throughout (`nhdmrg.py`, and what its residual certificate checks) is
   the adjoint one $H^{\dagger}|\psi_L\rangle=\bar\lambda|\psi_L\rangle$.
   The two differ by exactly a complex conjugation, so
   `nh_biorthogonal_pair` returns `conj(wfl)`, renormalized (`inner()`
   conjugates its first argument, so ITensorNHDMRG's own
   `inner(wfl,wfr)=1` does not survive the conjugation, and the correct
   rescaling factor is `1/conj(s)`, not `1/s`). Confirmed directly:
   without it the left residual sits at ~2 while the right one is ~1e-15.
2. **Unanchored left solve on a real-part-degenerate spectrum.** dmrgpy
   targets the eigenvalue of smallest *real* part; when a
   complex-conjugate pair ties for it — the generic PT-symmetric /
   Hatano-Nelson situation — nothing in ITensorNHDMRG ties its left solve
   to whichever member its right solve picked, so the two can converge to
   *different* eigenvalues (observed deterministically, on every attempt
   from every random start: `conj(wfl)` came back satisfying the equation
   for `lambda` rather than `conj(lambda)`, and its overlap with `wfr`
   was exactly 0). dmrgpy's own ports anchor against precisely this
   (`arnoldi_smallest_real`'s `Sel` comment in
   `mpscpp3/chain_session.h`), but that isn't reachable from outside the
   package. `nhdmrg_solve` breaks the tie instead: it re-solves against
   `exp(i*theta)*H`, which leaves every eigen*vector* untouched and maps
   every eigen*value* to `exp(i*theta)*lambda`, so
   `Re(exp(i*theta)*(a±ib)) = a*cos(theta) ∓ b*sin(theta)` is no longer
   degenerate; the eigenvalue is mapped back exactly by dividing by the
   same phase.

   The rotation is **not** harmless on its own, and an earlier version of
   this section wrongly claimed it was. It shifts every eigenvalue's real
   part by `-Im(lambda)*sin(theta)`, which grows with `|Im lambda|` and
   therefore with system size and coupling strength: ~5e-3 at n=4 with
   gamma=0.7, but ~0.07 at n=20 — comparable to a real low-lying gap. A
   large enough `theta` can make ITensorNHDMRG converge on a genuinely
   different eigenvalue, which maps back to a perfectly valid eigenpair
   of H that simply isn't the smallest-real-part one, and *neither*
   residual in `nhdmrg.py`'s certificate can catch that (both sit at
   ~1e-15 for any true eigenpair). Two things make it safe:

   - The untied solve's own eigenvalue is kept as an **anchor**. Only its
     left vector is suspect — its right vector and eigenvalue are a
     converged eigenpair — so a tie-break result is accepted only if it
     reproduces that eigenvalue (`same_eigenvalue`, a 1e-3 relative
     separator: two runs finding the same eigenvalue have differed by up
     to ~1e-5 in measurement, two different ones by O(0.1–1)). Otherwise
     it is rejected, `nh_biorthogonal_pair` raises, and `nhdmrg.py`
     treats it as a failed attempt. Refusing to answer is the right
     outcome: the alternative is a wrong eigenvalue with a clean bill of
     health.
   - `theta` runs over a ladder, **largest first** (`TIEBREAK_ANGLES`).
     That order is measured, not obvious: the induced split has to be
     large enough for the solver to resolve, and starting at 1e-4
     reproducibly returned the right eigenvalue with a ~3e-2 residual on
     a chain where 1e-2 gives ~1e-15. The two failure modes point in
     opposite, safely asymmetric directions — too small a `theta` gives a
     poorly-converged pair that the residual certificate catches and
     retries, too large gives a well-converged pair for the wrong
     eigenvalue that only the anchor check catches.

   The mechanism runs only when the bilinear overlap actually collapses,
   so the normal path costs one extra `inner()`.

One deliberate backend difference is documented rather than forced:
`get_gs_generalized` applies `self.noise` (DMRG's density-matrix noise
term, default 1e-1) on the first half of its outer iterations, as v3's
`Chain::gs_energy_generalized` does, since without it this backend would
silently run a noise-free variant of an algorithm whose whole point is
escaping local minima. This paragraph said so before it was true: until
the 2026-09-25b pass the function took `noise=` and built its sweeps
with `make_sweeps(1, maxm, cutoff)`, without it (2026-09-25b record,
finding 7, and "Start state and noise" above). The ITensorNHDMRG-backed paths deliberately do **not**:
noise is defined against a Hermitian density matrix, and the "fidelity"
algorithm's biorthogonal `rho=(rho_l+rho_r)/2` isometry is not that.
Feeding a noisy `Sweeps` through it was tried and measurably broke
previously-converged runs — the tie-break's anchor check began rejecting
every angle on a chain that had converged to ~1e-15 without it.

A related robustness fix landed in the shared driver: `nhdmrg()` now
treats an attempt that *raises* the same way `nhdmrg_generalized()`
already did — as a bad random draw, redrawn — and only raises when every
attempt fails. Before this, a single unlucky/degenerate draw aborted the
whole call even when the very next draw would have converged to ~1e-15.
`mpsjulialive/generalized.py::metric_guard` translates the `.jl` layer's
own collapse guards into the `RuntimeError` the other backends raise for
the same condition, matching on the guard's message rather than blanket-
translating every `JuliaError` (so a genuine bug in the `.jl` code — an
`UndefVarError`, a dispatch failure — keeps propagating as itself instead
of being silently swallowed `ntries` times by that retry loop).

#### TDVP_GSE on `julia_live`

`self.tevol_method` used to be ignored entirely on this backend --
`timedependent.py` routed every `julia_live` call to
`mpsjulialive/timedependent.py`, which only ever ran plain two-site TDVP.
It is now honored: `"TDVP"`, `"TDVP_GSE"`, and `"TEBD"` (see below) all
work, and anything else (the legacy `"MPO"` path) raises
`NotImplementedError` instead of silently running a different integrator
than the caller asked for -- the failure mode that would make a
backend-comparison script quietly compare the wrong things. `"TEBD"` with a
coupling beyond first neighbors takes TDVP with a warning, as on v3 and
`"python"`.

`"TDVP_GSE"` is one expansion of the bonds before each of the first
`gse_sweeps` steps and a one-site step after it, the structure of
`pyitensor/chain.py`. The one-site step is the `tdvp` of ITensorMPS.jl with
`nsite=1`. The expansion is `mpsjulialive/tdvp.jl`'s `start_expand`, the one of
the default `"TDVP"` start: it applies H minus the energy of the state at `maxm`,
caps the enlarged bonds there as v3 and pyitensor do, and refuses a changed state.
The `expand(psi, H; alg="global_krylov")` of ITensorMPS.jl was used until
2026-12-30 with its Krylov vectors at the bond dimension of the state plus one.
From a product state that is 2, and on three Hubbard sites the evolution was
1.6e-2 off for a v3 at 3e-12. A `truncate!` after the expansion
would be wrong: the new directions carry zero weight in the state, so a
truncation discards them first.

Validated against ED on a quench *from a genuine product state* (bond
dimension 1), which is the configuration that separates "the expansion
ran" from "the call fell through to the two-site path": one-site TDVP
conserves bond dimension exactly, so with the expansion switched off
(`tdvp_gse_sweeps=0`) the same integrator is structurally unable to
follow the quench. Measured on a 6-site chain: two-site TDVP 3.1e-7 from
ED, one-site+GSE 9.4e-9, one-site with GSE off 4.9e-1. Both directions
are asserted, in `tests/test_julia_live.py` and in
`examples/time_evolution/tdvp_gse_julia_VS_ED_time_evolution`. This same
product-state start was where `itensor_version=3` had a failure recorded as
isolated; it was general, any start whose site 0 is one local basis
vector, and is fixed (2026-09-24 third pass, finding 14):
`Chain::global_subspace_expand` truncated after `addBasis` with two
`Cutoff=0` sweeps, and ITensor v3's `truncate()` discards exactly-zero
weights at `Cutoff=0`, which is what the directions added next to such a
site carry. It then truncated only when a bond exceeded `maxm`, with
`Cutoff=-1`, and a Néel start is exact in 8 of 8 runs. Since the follow-up
of the 2026-12-18b audit it does not truncate after the sweep at all:
each enlarged bond is capped at `maxm` inside the sweep (the state's own
rank plus at most `maxm` minus it new directions, `pyitensor/gse.py`'s
`bond_maxdim`). An SVD sweep over the expanded state keeps the nonzero
part of each bond and completes it by arbitrary vectors, not by the
Krylov ones.

#### TEBD on `julia_live`

`mpsjulialive/tebd.jl` is a third, independent from-scratch port of the
same 2nd-order-Trotter algorithm `pyitensor/tebd.py`/`mpscpp3/tebd.h`
already implement (see the main TEBD bullet above) -- not a value-level
transcription of either, since real ITensors.jl gives it different
native primitives to build on:

- **Gate construction is entirely ITensor-native, not dense-matrix-based.**
  Each per-site factor of a Hamiltonian term becomes an `ITensor` directly
  via `op(name,s)`; composing several factors at the same site uses plain
  dense-matrix multiplication on the `(dim,dim)` arrays extracted via
  `Array(op(name,s),s',s)` (the same convention `metts.jl`'s
  `metts_site_operator_matrix` already established), but *placing* a
  local or 2-site operator onto a bond uses ITensor outer products
  (`op("Id",s) * local_tensor`, `tA * tB`) rather than `np.kron`/
  `scipy.linalg.expm`-style dense reshaping -- there is no row/column
  storage-order convention to get wrong, since ITensor tracks index
  identity rather than positional array layout. The gate itself is then
  built via ITensors.jl's own tensor exponential, `exp(-im*tau*Hbond)`
  (`exp(::ITensor)`, which auto-splits primed/unprimed indices into
  "output"/"input"), where `mpscpp3/tebd.h` scales and squares ITensor's
  `BondGate` series in C++ (`exact_bond_gate`). `pyitensor/tebd.py` has no
  ITensor-level `exp()` of its own and takes a manual `scipy.linalg.expm`
  on the dense `(D,D)` bond matrix.
- **Jordan-Wigner threading is genuinely exercised here, not a
  pass-through.** `mpsjulialive/tebd.jl`'s `term_add!`/`resolve_term` are
  a direct port of `pyitensor/autompo.py`'s `HTerm.add()`/
  `HTerm.resolve()` -- but fed the *raw* `"C"/"Cdag"` term list
  (`mpo.py`'s `text_mpo()`/`MO2list()`, the same serialization the
  existing MPO path already uses to talk to Julia), not
  `MultiOperator.to_terms()`'s Jordan-Wigner-*predressed* `"A"/"Adag"/"F"`
  form the other two backends' TEBD consume. This is a deliberate,
  confirmed-necessary choice, not a stylistic one: real ITensors.jl's
  builtin `"Fermion"` site type
  (`ITensors/src/lib/SiteTypes/src/sitetypes/fermion.jl`) only defines
  `op("C",..)`/`op("Cdag",..)`/`op("F",..)` -- there is no `"A"/"Adag"`
  operator registered for it at all, unlike dmrgpy's own hand-rolled
  pyitensor/C++ site tables, which do define `"A"/"Adag"` as their own
  name for the bare, string-free annihilation/creation operator (exactly
  what ITensors.jl's `"C"`/`"Cdag"` already are -- the Jordan-Wigner
  string is inserted separately, by the automaton or, here, by
  `term_add!`/`resolve_term`'s own carry tracking, never baked into the
  operator itself on either side). So on this backend, unlike the other
  two (where the equivalent carry-tracking pass is mostly an inert
  no-op over already-dressed input, see the main TEBD bullet's
  `_true_span()` discussion), the Jordan-Wigner carry logic does the
  actual string threading.
- **The observable/quench-operator path is untouched.** Only the
  Hamiltonian goes through `bond_hamiltonians()`'s from-scratch term
  resolution; `A`/`B` operators (`evolution_ABA`, `quench_tebd`'s
  two-state overlap) are still built as ordinary MPOs via the ITensors.jl
  `AutoMPO` automaton and applied via `tdvp.jl`'s existing `apply_clean`,
  unchanged from the TDVP path. One consequence, confirmed directly and
  not a TEBD-specific bug: applying a single *bare*, fermion-parity-odd
  operator (e.g. `Cdag[0]` alone, as `tests/test_time_evolution.py`'s own
  `evolution_ABA`-based TEBD tests do for `itensor_version` `3`/
  `"python"`) fails on `julia_live` independent of `tevol_method`, since
  ITensorMPS.jl's own `OpSum`-to-`MPO` conversion does not yet support a
  parity-odd operator sum ("Parity-odd fermionic terms not yet supported
  by OpSum to MPO conversion") -- `tests/test_julia_live.py`'s TEBD
  fermion test measures `N[2]` (parity-even) against a hopping+staggered
  quench instead, mirroring
  `test_tebd_v3_matches_python_fermion_chain`'s setup rather than
  `test_tebd_matches_ed_fermion_chain`'s.
- `psi[i] = U` / `psi[i+1] = S*V` (`apply_bond_gate!`'s SVD-truncation
  step) relies on `ITensorMPS.jl`'s own `setindex!(::MPS,::ITensor,n)`
  to keep the MPS's orthogonality-center bookkeeping (`leftlim`/
  `rightlim`) consistent automatically -- unlike `mpscpp3/tebd.h`'s
  `apply_bond_gate`, which has to set `psi.leftLim(b)`/`psi.rightLim(b+2)`
  by hand after `psi.set()`, since ITensor C++'s `MPS::set()` primitive
  does no such bookkeeping on its own.

Validated against ED on both a spin (Neel-favoring field to Heisenberg)
and a fermion (staggered field to hopping+staggered) quench, and against
a direct rejection check for a term spanning 3+ sites (`bond_hamiltonians`
raises a plain Julia `error(...)`, surfacing to Python as a
`juliacall.JuliaError` -- the same propagation mechanism
`mpsjulialive/generalized.py` already relies on for its own retry-loop
guard) -- see `tests/test_julia_live.py` and
`examples/time_evolution/tebd_julia_VS_ED_time_evolution`.

#### The parity surface on `julia_live`

What we will now see is how `julia_live` reaches most of the finite-chain
surface of v3 and `"python"`: conserved sectors, the extra site types,
parity-odd fermion operators, clones, the chain-level MPS and MPO
algebra, and the dynamical-correlator submodes. The matrix of what runs
where is `ROADMAP.md`; this section is the architecture behind it.

**Two Julia site sets.** The chain keeps `jlsites_dense`, the set
`sites.jl::get_sites` builds, as its reference, and it never changes.
`jlsites` is what every MPO and every start state is built on: the
QN-carrying set of `sites_qn.jl::get_sites_qn` while a conserved sector
is set, the dense set otherwise. So `mpo.py::get_MPO`, `mps.py::start_mps`
and `excited.jl` build on the right one without knowing about sectors.
`Many_Body_Chain._apply_conserved_sector` has a `julia_live` branch that
calls `mpsjulialive/sector.py::apply`, and `promote_to_dense()`/clearing
the sector only point `jlsites` back at the dense set. ITensorMPS's
`dmrg()` keeps the flux of its start state, so the confinement is
structural, as on v3, and needs no penalty. The start is a random circuit on
the product state of `sector.even_plan`, whose charge is spread evenly along
the chain. A sweep moves charge over one or two bonds, so from a domain wall
the number of sweeps grew with the length. The charge bookkeeping is
pyitensor's (`pyitensor/sector.py`, run over a `SiteX` built from the
same site codes and used for nothing else): every operator passes
`sector.prepare_operator` first, which expands `Sx`/`Sy` into `S+`/`S-`
and raises the same `ValueError` as `"python"` for a term that breaks the
sector, and a fresh solve, an excited state or `random_state()` starts
from a random MPS (link dimension up to 4 for `random_state()`) around
pyitensor's in-sector product state. The charge of every basis state is
pyitensor's too, so the two backends agree on units and on basis-state order
for every site type, which is what
makes `promote_mps` a relabelling: `dense(psi)` with the site indices
replaced by the dense set. An MPO applied to an MPS on QN sites uses
`apply()` with the naive contraction, since the identity-MPO trick of
`applyoperator` does not work with QN arrows.

**Site types.** `get_sites` builds every code of
`pyitensor/sites/siteset.py`: `Electron` (code 1), S=3/2, 2 and 5/2
(codes 4 to 6), the Z2, Z3 and Z4 clock sites (codes -1 to -3) and
`Boson` sites of dimension `code-100`; an unknown code raises naming it.
`sites_custom.jl`, loaded before `sites.jl`, defines what ITensors.jl does
not ship (the higher spins from one spin-S builder, the Z_n `Sig`/`Tau`
of `pyitensor/sites/parafermion.py`, the `N0`..`N98` boson projectors,
`Sp`/`Sm`/`ISy` on S=1/2 and S=1, `Sy` on `Electron`), each name only when
`op()` does not know it already. It also makes `F` the identity on every
spin site type, which is what lets `Mixed_Spin_Fermion_Chain` run: ITensorMPS
puts an `F` on every site a fermionic term crosses, spin sites included.
`Spinful_Fermionic_Chain_Native` runs on the `Electron` site, basis
`Emp, Up, Dn, UpDn`, with the raw `Cup`/`Cdn` names, and ITensorMPS
threads the strings with up before down on a site, the mode order of ED.

**Parity-odd fermion MPOs.** ITensorMPS's OpSum refuses a parity-odd
fermionic term ("Parity-odd fermionic terms not yet supported"), so a
bare `C_i` could not be an MPO and there was no fermionic Green's
function. `mpo.py::operator_text` now sends a parity-odd operator in the
Jordan-Wigner form of `MultiOperator.to_terms()`,
`C_i = F_1...F_{i-1} A_i`, the form v3 and `"python"` consume.
`fermion_ops.jl` defines `A`/`Adag` on `Fermion` sites as plain local
matrices with no fermion string, so OpSum treats the term as bosonic and
the explicit `F` factors carry the sign; `Electron` already has
`Aup`/`Adn`/`Fup`/`Fdn` in ITensors. Parity-even operators keep the raw
names and let ITensorMPS thread the strings itself. This route is what
`dmmode="fast"`, the fermionic `submode="SECTOR"` spectral
function and an `applyoperator(C[i], wf)` after a promotion stand on.

**Clones.** `Many_Body_Chain.__deepcopy__` shares `jlsites` and
`jlsites_dense` between a `julia_live` chain and its clone instead of
deep-copying them: a Julia `Index` is immutable, and a clone on the same
indices is what lets its states contract with the original's. The
excited-state and sector caches are dropped from the copy, as on the
session backends. `bandwidth()`, `lowest_eigenvalue()`, the KPM window's
band edges and `submode="SECTOR"` all solve on clones, so the
caller's chain is never touched.

**Chain-level algebra.** `mpsalgebra.wavefunction_mode` recognizes a
Julia state by its `jlmps` attribute, without importing `mpsjulialive`,
and `overlap`, `aMb`, `applyoperator`, `summps`, `scale_mps` and
`conjugate` have a Julia branch. `aMb` is the exact `inner(a',M,b)`
(`mpsalgebra.jl`, and `gs_extra.jl` for the last factor of a `vev`
power), not a dot with a truncated `M|b>`. `applyinverse` is
`bicgstab.jl`, a line-by-line port of pyitensor's `_bicstab` with the
same bilinear inner products and absolute stop; its sums are a direct sum
compressed by SVD, since `summps`'s density-matrix algorithm squares the
weights and resolves a cancellation only to about 1e-8 of its terms.
`exponential`
is the shared `mpsalgebra.exponential_dmrg` of v2, v3 and `"python"`:
`ceil(|dt| W)` steps, W the bandwidth, each the order-8 Taylor polynomial
about the middle of the band as its 8 linear factors, one MPO each. An
imaginary exponent on v3 and `"python"` without a given `nt` or `nt0` takes
the Chebyshev expansion of 4.17. The MPO class
(`mpsjulialive/mpo.py`, `mpo_ops.jl`) has `M*N` (N acting first, cut at
`mpomaxm`), `M+N` (cut at `maxm`), scalars, `get_dagger()` (`dag` with
`swapprime`), `trace()` and `aMb()`. `M*N` is the operator product with
`N` acting first on every backend. On the session backends the internal
`mult_mpo(X,Y)` (`nmultMPO(X,prime(Y))`, and v2's `nmultMPO`, which primes
`Y` itself) applies `X` to the ket first, so it is `Y*X`; the public
`multiply_operators(A,B)` swaps its arguments to give `A*B`, and
`cliksession.py::product(first, then)` passes `(then, first)`.

**Ground state and expectation values.** `groundstate._gs_energy_julia`
takes `maxde=` (the doubling loop of `gs_energy_single`, from the stored
state), `reconverge=True` and the `restart=False` warm start, which
`set_hamiltonian` marks with `groundstate.mark_warm_start`; only a cold
solve marks `e0` as the KPM lower band edge. `get_gs.jl::make_sweeps_ramped`
is the sweep-by-sweep counterpart of pyitensor's `_make_sweeps_ramped`,
with the link dimension of a warm start as its floor. The Julia `vev` has
the signature of `vev.py`'s `multi_vev` (`wf=`, `npow=`, `T=`, an unknown
keyword raises), and `gs_energy_fluctuation` goes through
`vev.energy_variance`. A non-Hermitian H goes through `nhlevels.py` and
`nhdmrg()` (see "The non-Hermitian ground state" below), which keep the
left state as `nh_left_wf`. `tdvp.jl` takes a `herm` keyword that `chain.is_hermitian(h)`
decides once, Lanczos for a Hermitian H and Arnoldi otherwise.

**Dynamical correlators.** `julia_live` takes the shared dispatch of
`dynamics.py`, so `TD`, `ROOTN`, `TDZ`, `EX`, `maxent`, `TASK`, `SECTOR`
and the non-Hermitian routes reach the same modules as on the session
backends. Only the KPM moments are its own
(`mpsjulialive/dynamics.py::kpm_moments` plus `kpm.jl`), reached through
`kpmdmrg.dynamical_correlator_moments`, so `get_dynamical_correlator_moments`
and `get_distribution` work there too. `TASK` reads the site
tensors through `arrays.jl` (see section 4.8). The NH-KPM recursion is
`nhkpm.jl`, a line-by-line port of the coupled forward/adjoint Chebyshev
recursion on the Julia MPOs of `(z-H)/E_max` and its dagger, on the
`nh_left_wf` pair. `CVM`, `CVM_explicit`, `CVMimag` and `get_gr` go
through the resolvent of `resolvent.jl` (next paragraph), and the
non-Hermitian `KPM` through `nhkpm.jl`. `kpm_energy_truncate` runs
on a copy of the chain on `"python"` (`twin.py`), with a warning.

**Site arrays, CLIK and implicit steps.** Three features reuse an
algorithm of the other backends instead of a Julia one of their own.
`arrays.jl` exports the site tensors of an MPS or an MPO as arrays, for
`TASK`, and its `mps_from_site_arrays` builds an MPS back on the chain's
Julia site indices with fresh links, so the Hadamard products of
`mpsalgebratk/hadamard.py` run the array kernel of `pyitensor/rsi.py`
here too. `get_krylov_spectrum` runs the driver of `cliksession.py` on
the operations object of `mpsjulialive/clik.py`, built on the functions
of this folder plus `clik.jl`'s seeded starts and global subspace
expansion; it takes random and product starts, in a sector too, and
refuses the traceless branch of a Lindbladian. `implicit.jl` is a port of
`pyitensor/implicit.py`, the two-site Galerkin sweep behind
`evolve_imaginary_time`, `anneal_method="implicit"`, METTS with
`itime="implicit"` (`metts.jl`'s `metts_evolve`) and the opt-in
`inverse_solver="sweep"`. Its environments are written on ITensors, not
on ITensorMPS's internal `ReducedLinearProblem`, the local system is
solved by KrylovKit's GMRES, and the split is an SVD
(`which_decomp="svd"`, since `factorize` would take an eigendecomposition
above a cutoff of 1e-12). The defaults of `julia_live` stay where they
were: BiCGSTAB for `applyinverse`, TDVP for METTS, Taylor for the
purification.

**The session adapter.** `julia_live` has no `self._session`, and a driver
written over the session operations could not run there.
`mpsjulialive/session.py::Session` gives those operations under the names
of the compiled `Chain`, for the calls the shared drivers make and no
others: overlaps, matrix elements, exact weighted sums, the implicit steps,
the MPO algebra and the resolvent. A driver asks `mpsalgebra.session_of(chain)`
for its session, and gets the real one on v3 and `"python"`. `handle_of(wf)`
and `state_of(chain, handle)` go between a state and what the session
takes, and `terms_of(chain, h)` gives the terms, or the `MultiOperator`
itself on `julia_live`, whose MPO builder reads that. `nhlevels.py`,
`thermalmps.py`, `cvmexplicit.py`, `krylovspectrum.py`, `mpssum.py`, the
state-averaged excited states and `StaticOperator` are written this way, so
there is no second implementation of them in the Julia folder.
Two files are ports. `evolver.jl` is `pyitensor/implicitevol.py`, the
implicit half-sweeps that carry their environments from step to step, for
the non-Hermitian levels. `resolvent.jl` is `pyitensor/resolvent.py`, on the
sweep of `implicit.jl`, with GMRES as the local solver and the same
certificate per frequency. The `MPO` of `mpsjulialive/mpo.py` is a subclass
of `StaticOperator`, so it carries its recipe, moves to another chain and
can be given to `set_hamiltonian`.

**The non-Hermitian ground state.** `gs_energy` takes the route of the
session backends: `nhlevels.py` by default, `nhdmrg()` when asked with
`nh_gs_method="nhdmrg"` or when the first one does not certify its pair.
The ITensorNHDMRG.jl solve is reached through `nhdmrg()` only.

**The local solves.** `dmrg()` of ITensorMPS takes 3 Krylov vectors per pair
of sites. `mpsjulialive/groundstate.py` sends 5 for a ground state
(`KRYLOVDIM`, the four steps of v3 and `"python"`) and 12 for the penalized
excited states (`KRYLOVDIM_EXCITED`). With 3 a random start, which mixes the
charge sectors, did not reach the ground state in 12 sweeps. `get_gs.jl::SweepRecord`
is an observer that writes the record of the sweeps, which
`groundstate.check_gs_convergence` judges as on the sessions.

**The start of an evolution.** `tdvp.jl::start_rule` is
`timedependent.StartExpansion` for the loops that run inside one Julia
call: the first steps are preceded by a subspace expansion when a term of H
skips a site, and later ones as long as a bond that such a term crosses is
closed. `timedependent.py::_start_kwargs` reads the bonds from the terms.

**Load order.** `juliasession.py::initialize()` first includes the copy
of ITensorNHDMRG.jl (`ITensorNHDMRG/ITensorNHDMRG.jl`, as a file, so that
its own `include` calls resolve next to it), and then evaluates the `.jl`
files in this order: `sites_custom.jl`, `sites.jl`, `get_gs.jl`,
`read_operator.jl`, `mpsalgebra.jl`, `kpm.jl`, `tdvp.jl`, `metts.jl`,
`tebd.jl`, `excited.jl`, `nhdmrg.jl`, `generalized.jl`,
`densitymatrix.jl`, `entropy.jl`, `fermion_ops.jl`, `mpo_ops.jl`,
`bicgstab.jl`, `nhkpm.jl`, `arrays.jl`, `correlations.jl`, `gs_extra.jl`,
`sites_qn.jl`, `vumps.jl`, `ddmrg.jl`, `fourpoint.jl`, `cbe.jl`,
`clik.jl`, `implicit.jl`, `resolvent.jl`, `evolver.jl`. The comment next to each entry says which file it has to
follow, for example `sites_custom.jl` ahead of `sites.jl` and `bicgstab.jl`
and `nhkpm.jl` after `mpsalgebra.jl`, whose `apply_op`/`summps` they
call. A new `.jl` file is appended to that list.

### 4.7 Supporting `*tk` packages

Functionality is generally split into a top-level module (the public
method) and a `<topic>tk/` package with the implementation, e.g.
`correlator.py` / `fermionchaintk/staticcorrelator.py`, `dynamics.py` /
`dynamicstk/`, `entropy.py` / `entropytk/`, `mpsalgebra.py` /
`mpsalgebratk/`. When changing behavior for a specific feature, check
both the thin dispatch module and its `tk` counterpart.

### 4.8 KPM / dynamical correlators

Dynamical correlators and generic operator distributions are computed
with the Kernel Polynomial Method (`kpmdmrg.py`;
`Chain::kpm_dynamical_correlator` / `Chain::general_kpm` in
`chain_session.h` on the C++ side; `algebra/kpm.py`-style
moment recursion on the ED side) rather than by direct spectral
decomposition, since exact diagonalization of the full spectrum is
infeasible for large chains.

**The convention every submode returns is stated in exactly one place**,
`src/dmrgpy/dynamics.py`'s module docstring, and every submode
implementation points at it. That single statement is new (2026-09 audit,
finding #5); before it there was none, and the consequence is the last
entry in §4.10's list. The quantity is the *complex* Lehmann density
of the operator pair, Lorentzian-broadened by `delta`,

    C_AB(w) = sum_n M_n * delta/(pi*((w-D_n)^2+delta^2))
            = i*(G^R_AB(w) - G^A_AB(w))/(2*pi),
    M_n = <GS|A|n><n|B|GS>,  D_n = E_n - E_0

and *not* the also-common `-(1/pi) Im G^R_AB(w)`, which coincides with it
only for real `M_n`. That is *implied* by the Hermitian pair
`A = B^dagger` but is strictly weaker than it: a real Hamiltonian with
real matrix elements has real `M_n` for off-diagonal pairs too
(`A = S^z_0`, `B = S^z_1` agree to 6.6e-15 on a 0.42 peak). `Im M_n == 0`
is the discriminant, and `src/dmrgpy/dynamics.py` says so normatively. What selects it is the kernel-independent sum rule
`integral dw C_AB(w) = <GS|A B|GS>`: the `-(1/pi) Im G^R` form carries a
dispersive term whose principal-value tails leak arbitrarily far outside
any finite frequency window and so does not satisfy it. The default
`submode="KPM"` — a Chebyshev expansion of the spectral density, with no
notion of a retarded resolvent at all — computes `C_AB` directly and
always has, as do `submode="INV"`/`"CVM"` under `mode="ED"` and
`submode="EX"`; `submode="ED"`, `submode="ROOTN"` and `mode="DMRG"`
`submode="CVM"` were the three sitting off it, and were brought onto it
rather than the other way round.

**The two real-time routes joined that list on 2026-09-22, through one
shared assembly point rather than per submode** (open item O1 of the
2026-09 audit). `submode="TD"` and `submode="TDZ"` both end in a
one-sided Fourier transform, which is a resolvent and not a density, so
neither could be corrected by scaling: what they were missing is the
`t<0` half of the transform. `timedependent.lehmann_density_from_one_sided`
is where that half is supplied, and both submodes now call it instead of
returning their transform directly (`timedependent.dynamical_correlator`
and `tdz.py`'s own driver, which is why the complex-time contour needed
no special case: the contour's damping `exp(-D_n*alpha*t)` is real and
identical for a pair and for its adjoint). Architecturally it is a
higher-order function: the submode hands it a `transform(pair)` closure
carrying its own evolution, and *it* decides how many times to call it.
`multioperatortk.canonical.is_dagger_pair` is that decision, and it is
one-sided in the same way the Hermiticity proof next to it is: a proof
that `A` is `B^dagger` collapses the combination to `Re F` and costs one
evolution, anything unproven costs two, and a name with no known adjoint
is refused rather than guessed, since `get_dagger()` would otherwise
leave it untouched and the "adjoint" run would be the same run. What
the refusal protects is the one-run shortcut, not the adjoint the second
run is built on: that run comes from `get_dagger()`, which was wrong for
`ISy` until the 2026-09-24 audit gave it a phase (finding 2, see §4.2a).
The same pass fixed a parity defect one layer down: `edtk/timedependent.
evolution_DC` put the caller's `A` on the ket and `B` on the bra, so
`mode="ED"` returned `C[B,A]` where the DMRG route returns `C[A,B]`,
invisible for as long as every test and example used one operator twice.
The 2026-09-24 audit found two more at this layer. `evolution_DC`
re-solved the ground state from a random start on every call, so on a
degenerate ground state the two halves of the density were built on two different randomly chosen
members of the manifold; it now measures in the `EDchain`'s cached
ground state (`wf0=`, forwarded by `edtk/dynamics.py::time_of_state`) with
the energy origin at the cached `e0`, as KPM does (finding 8). And the
lower-level route `timedependent.dynamical_correlator` dropped `i=`/`j=`
on its way to `lehmann_density_from_one_sided`, which now takes them
(finding 10); ROOTN's sibling on that route still drops them.
One consumer of the same transform is deliberately left off this
assembly, `timedependent.sxt_to_skomega`: it reduces `S(x,t)` to
`S(k,omega)` and never sees the operator pair, so there is no adjoint
pair for it to run. It does take the finite route's conjugate-at-return,
after the spatial sum, and the direct frequency stage (2026-09-24
second-pass audit, findings 7 and 8).

**`delta` is one broadening across five independent KPM
implementations**, and the helper that makes it so is
`algebra/kpm.py::polynomials_for_broadening` (open item O2 of the same
audit). The Jackson kernel fixes the line width from the moment count,
`FWHM = JACKSON_FWHM_FACTOR * half_width * sqrt(1-x^2) / npol` with
`JACKSON_FWHM_FACTOR = 2*sqrt(2*ln2)*pi = 7.39786`, so choosing `npol`
*is* choosing the broadening, and every route now solves that relation
for `2*delta` at the band centre rather than picking a count of its own.
Three of the five call the helper (`edtk/dynamics.py`,
`pyitensor/chain.py`, `mpsjulialive/dynamics.py`, the last measured
since the 2026-09-24 audit on one case only, the band-centre pole of two
decoupled dimers, where it matches `mode="ED"` to better than 1e-6 at
the reconstruction's own grid points, `tests/test_audit_2026_09_24_kpm.py`);
the two C++ backends
cannot, so `mpscpp2/chain_session.h` and `mpscpp3/chain_session.h` each
carry a `kpm_polynomials_for_broadening` transcription with the constant
written out, each pointing back at the Python original. That duplication
is the thing to keep in step when the relation is touched. What the
helper calibrates is the number of moments the kernel is handed, since
`jackson_kernel` takes its `N` from `len(mus)`, and that is not the
number the backend loops return: the two C++ loops, pyitensor's and
`kpm.jl`'s return `n+2` (`n+1` on the accelerated path at odd `n`), and
until the 2026-09-24 audit every DMRG route handed all of them to the
kernel, so its line came out narrower and taller than the ED one by
about `2/n` (`docs/audit_2026_09_24_hole_hunt.md`, finding 4). The cut is
made in Python rather than in the loops, which `general_kpm` shares:
`kpmdmrg.dynamical_correlator_moments` (and through it v2, v3, v3's
`kpm_dynamical_correlator_truncated`, `"python"` and
`infinitechain.kpm_finite`) and
`mpsjulialive/dynamics.py::_kpm_dynamical_correlator` keep the first `n`
before `kpm_extrapolate`, meaning that a sixth route has to make the
same cut or its line is `2/n` off the other five. The ED route
additionally adopted the DMRG rescaling window, which is the part that
is a dispatch decision rather than an arithmetic one: it used to anchor
at the ground state over `3*max(|E_0|,|E_max-E_0|)` while the DMRG
routes centre on the middle of the bandwidth, so even an identical
moment count would have placed the same physical energy at a different
Chebyshev `x`, where the kernel has a different width. `kpm_n_scale`
survives as a multiplier on the calibrated count and its default moves
from 3 to 1, and since the 2026-09-24 audit (finding 5) it is validated
once, before dispatch, by `algebra/kpm.py::validate_kpm_n_scale`, which
accepts a positive `numbers.Integral` (numpy integers included, `bool`
excluded) and raises `TypeError` or `ValueError` naming it otherwise. It
is called in `kpmdmrg.dynamical_correlator_moments` ahead of `get_gs`
and of both session calls, in `edtk/dynamics.py::kpm_of_state` before the
ground state (the non-Hermitian KPM reads it on neither mode, its count being
`n=`; it sat in the `mode="ED"` push until the 2026-09-24 second-pass
audit, finding 5, ahead of the branch that decides whether it is read),
at the top of the
`julia_live` KPM and inside `polynomials_for_broadening` itself, so the
C++ transcriptions' `n_scale>0 ? : 1` branch is unreachable and the
Python routes no longer round a float down where the C++ ones raised.
It is checked only where it is read, so an invalid value does not break
the ED route's other submodes. One KPM path is deliberately outside this,
`kpmdmrg.general_kpm_moments`: `get_distribution()` expands an arbitrary
operator rather than the Hamiltonian, so there is no band whose centre
the relation could be anchored to, and `delta` there still only sets a
polynomial count. The `kpm_energy_truncate` route is inside it and worth
one clarification: it takes the calibrated count like every other route,
but rescales onto a ground-state-anchored window
(`scaled_hamiltonian_gs_anchored`) rather than a bandwidth-centred one,
so `FWHM = 2*delta` holds at the centre of *that* window and the
`sqrt(1-x^2)` profile is read against it. Where on the window a
ground-state correlator's weight sits is fixed by the same arithmetic on
every route: `shift = -(emin+emax)/2` and
`scale = 1/((emax-emin)*kpm_scale)`, so the ground state is at
`x0 = -1/(2*kpm_scale)` on every chain (-0.714 at the default), the band
centre is the energy `E0 + W/2`, and as `W` grows every intensive
excitation tends to `x0`, where the calibrated line is 0.70 of the
requested width, and to 0.157 of it at `E0` on the anchored window. That
is a documentation fact rather than a defect (finding 6 of the same
record), and `polynomials_for_broadening`'s docstring carries the
measurements and the one compensation, `delta/sqrt(1-x(omega)^2)`.

Two mechanism notes on that move, because the two implementations respond
to it very differently. The conjugate gradient of `cvm.py`
(`cvm_solver="cg"`) gets the advanced resolvent for free: its system
`[(H-w-E0)^2 + eta^2] xc = -eta*B|GS>` is *even* in `eta`, so flipping the
sign only negates the right-hand side,
`xc(-eta) = -xc(+eta)`, and the whole correlator collapses to
`-<GS|A|xc>/pi` with the dispersive `(H-w-E0)*xc/eta` piece cancelling
identically — one MPO application *cheaper* than the `-Im(G^R)/pi` it
replaced, which had to assemble the full correction vector first.
`algebra/rootn.py` (and its MPS twin `rootndmrg.py`) applies a *function*
of `H`, not a resolvent linear system, so a general pair takes a second
pass at `-i*eta`. The pass is skipped where `G(z*) = s conj(G(z))` is
proven: an adjoint pair, or a problem that is real in the site basis
(`rootndmrg._mirror_sign`, `rootn.mirror_factor`). There the Lanczos matrix
of every seed is real, and the second pass would repeat the first with
conjugate coefficients. By default the Krylov dimension grows until the
complex G moves by less than `KRYLOV_TOL` = 1e-2 of |G| between two
dimensions, up to 60 on MPS and 150 on ED (`rootn.converged_resolvent`),
and a warning names `nkry` when it does not.

**The truncation check of the Chebyshev vectors**
(`kpmdmrg.check_kpm_truncation`). For an autocorrelator, a pair
(A, A^dagger), the accelerated recursion gives two estimates of each
moment: the overlap <v_i|a_k> and the moment mu_k of the doubling
formula. They agree when the vectors are not truncated. The session
reports their largest difference relative to mu_0 as
`kpm_doubling_gap`, and the call warns naming `kpmmaxm` when it is above
`KPM_DOUBLING_TOL` = 1e-3 of the total weight. A cross correlator has no
such second estimate at no cost, so it is not judged this way. The
`kpm_energy_truncate` route filters every vector, t_0 = B|GS>, t_1
and the bra included, and reads the same gap with its own tolerance,
together with what its filter removes from mu_0 and mu_1
(`kpmwindow.py`, `docs/known_issue_kpm_energy_truncation_window.md`).
The filter is one sweep with 10 Krylov vectors per site by default. Two more
sweeps did not change the error on 20 sites (4.65e-3 against 4.64e-3 of the
peak), while fewer vectors do: at 14 sites 5 vectors give 6.5e-2 and 3 vectors
0.33. On v3 the local products are those of `fastlocal.h`, 1.0 to 1.25 times
faster at bonds of 32 to 64.
The rules and their measurements are in `.claude/rules/dynamics.md`.

**Moment extrapolation** (`kpm_extrapolate`, `algebra/kpmextrapolate.py`).
With `kpm_extrapolate = True` (default False) the moments are computed
for the broadening `kpm_extrapolate_factor` times `delta` (default 2.0,
so half as many moments). The sequence is then extended to the full
count by an autoregressive fit (statsmodels `AutoReg`, the extra
`dmrgpy[stats]`). The wider broadening sets the window and the number of
moments only. The `delta` that is returned with the moments, which is the
width of the `"hodc"` line, is the one of the call. `kpm_extrapolate_mode` (default `"plain"`) sets how
the moments are rescaled before the fit: `"plain"` takes them as they
are, `"1/n"` multiplies the moment n by n+1, and `"power"` fits their
decay to a power law first. Another name raises `ValueError`, and a
missing statsmodels raises `ImportError`, both before any moment is
computed (`check_extrapolation_mode`, `require_statsmodels`). The fit runs
on the moments in units of their bound $\lVert v_i\rVert\lVert v_j\rVert$.
The computed moments are kept as they are, and only the predicted ones are
limited to the bound (`kpmextrapolate.extrapolate_bounded`). Complex
moments raise `NotImplementedError`. On a Heisenberg chain of 10 sites
the line agreed with the full calculation within 2 per cent of its
peak, at half the cost (a measurement of the old user guide).

**The moments of a distribution.** `get_distribution_moments()` returns
the raw Chebyshev moments of the expansion of `get_distribution()`
(`kpmdmrg.general_kpm_moments`), as `(mus, shift, scale)`. ED has its own
(`edtk/distribution.distribution_moments`), with a window centred at zero and
4 `scale/delta` moments, where DMRG takes the band of X and 3 `scale/delta`.
At T>0 both sum over the ensemble: DMRG on the purified state, ED on the
vectors sqrt(p_n)|n> in blocks of columns.

**The origin of the moments of a correlator.** `emin`, the second number of
`get_dynamical_correlator_moments()`, is a `kpmdmrg.BandEdge`, a float that also
carries the energy that frequencies are measured from.
`dynamical_correlator_from_moments` reads it when it gets no `origin=`. The two
differ at T>0, where the window is [-W, W] and the origin 0, after `set_gs()` of
an excited state, and for a pair that leaves a conserved sector.

#### 4.8a-sector Sector-resolved correlators (`sectordc.py`, `submode="SECTOR"`)

`submode="SECTOR"` is architecturally unlike every other submode: it does
not compute a spectrum on the chain it is called on. It solves *two*
quantum-number sectors on an internal clone and contracts states from one
against states of the other.

The mechanism it rests on is a property of `promote_mps`, not of anything
new: promotion rebases a wavefunction onto the chain's **original** dense
site indices (`dense_sites_` in `mpscpp3/chain_session.h`, fixed at
construction, `self.dense_sites` in `pyitensor/chain.py`), and
`set_conserved_sector` only ever replaces `sites_`. So two states solved
in *different* sectors of one live session promote onto the same indices
and can be contracted with each other — which is exactly what a
cross-sector matrix element `<n^{N+1}|Cdag_i|0^N>` is. This is
independently regression-tested in
`tests/test_sector_promotion.py::test_states_promoted_from_different_sectors_are_comparable`,
which predates the feature.

Pipeline (`sectordc.sector_poles`), in an order that is forced rather
than chosen:

1. clone the chain — every sector switch happens on the clone, since the
   pipeline ends *outside* sector mode and that must not be a side effect
   the caller sees. `__deepcopy__` already rebuilds a fresh session and
   re-applies the sector.
2. solve the reference sector, promote its ground state;
3. solve the target sector `reference + charge(B)`, promote its `nex`
   lowest states;
4. clear the sector, and only *now* build A and B — a charge-changing
   operator cannot be built while a sector is set (`sector_terms` rejects
   it, and ITensor's AutoMPO would abort the process over it);
5. matrix elements via `aMb` on the promoted handles, then the Lehmann
   sum in `dcex.py`'s convention.

The two spectral functions run the same pipeline on a chain whose solver is
ED (`sectordc.on_mode`). There the target sector is diagonalized whole up to
`algebra.maxsize` states, and `_algebra` puts the vectors of a sector into
the full space (`_sector_cols`) in the place of `promote_mps`.
`submode="SECTOR"` itself stays refused on ED.

Three consequences worth knowing:

- **Everything must happen in one session.** ITensor Index identity is
  per session, so a fresh `Chain` mints indices no earlier handle
  matches. The states are therefore cached *together with the clone that
  produced them* (`_sector_states_cache`, a small dict, dropped by
  `restart()`). The same object (`sectordc._SectorCache`) keeps the charges
  measured on the unconstrained ground state, which tell the reference
  sector when none is set, so a site sweep solves that state once. The
  cache is also what makes a site sweep cheap: nothing in the expensive
  half depends on which operators are correlated, so one
  pair of sector solves serves the whole `(i,j)` matrix. Measured on a
  12-site chain, a full `S(q,w)` map costs about one site's correlator.
  The cache is a dict rather than a single slot because a spectral
  function alternates between the `N+1` and `N-1` targets as it sweeps —
  a one-entry cache is evicted by every call.
- **Charge inference happens in Python, before any session is touched**
  (`multioperatortk/charge.py`). It reuses `pyitensor/sector.py`'s
  `op_charge`/`expand_xy_terms`/`combine_terms` as a *library* — an
  ungraded `SiteX` built from the chain's site codes serves any backend,
  since charge tables are a property of the site types, not of the
  grading. The Sx/Sy expansion is load-bearing: the textbook Heisenberg
  Hamiltonian conserves Sz only as a sum of terms, so the "does H
  conserve this quantity" test would answer "cannot tell" without it.
  The same module's `charge_components` runs that split the other way,
  for the *operators being correlated* rather than for H: an `Sx` with no
  definite charge is decomposed into `(S+ + S-)/2`, the components whose
  charges cancel are paired, and `sectordc.sector_lehmann` sums one
  contribution per surviving channel -- which is why `name=(Sx,Sx)`,
  the way essentially every spin correlator in `examples/` is written,
  works rather than raising. `sector_poles` remains the single-sector
  primitive and still refuses a multi-channel pair, since its `info`
  names one sector and carries that sector's matrix elements.
- **Gating is explicit in the submode, not inherited.** `mode.py`'s
  sector guard keys on `self.conserved_sector`, and the sector here lives
  on the clone — the caller's chain typically has none, so that guard
  never fires. `sectordc._check_backend` therefore rejects
  `itensor_version=2` and non-Hermitian
  Hamiltonians itself (`julia_live` is accepted: the sector solves run on
  a clone that shares the caller's dense Julia site set, and the poles
  are assembled with the Julia MPS's own `dot`/`aMb`), and
  the table of `resolver.py` names it on ED too — the last one
  because `mode.py` can route a well-formed DMRG call to ED *silently*
  (extension not compiled, or v3 below 3 sites), and a generic "no ED
  implementation" would misdescribe what happened.

`spectral_function`/`spin_spectral_function` in the same module are thin
assemblies on top: two (or three) of these correlators, plus the
chemical-potential bookkeeping for the particle/hole halves. A channel
whose target sector is empty ($S^+$ on a polarized state, $c$ on the
vacuum) adds zero (`sectordc.EmptyTargetSector`), also in the split of
(Sx,Sx). On an empty or a full band $\mu$ is not defined: `shift="mu"`
raises, and `shift=None` returns with `mu` and `gap` None in the info.

`info["captured"]` is the share of the inelastic weight
$\langle GS|B^\dagger B|GS\rangle-|\langle GS|B|GS\rangle|^2$ that the
`nex` states hold. When $B$ keeps the charges, the elastic line and the
other members of a degenerate ground level are left out of both sides,
since the line is most of the weight of a density and would hide a missing
spectrum. A level belongs to the ground level by its energy
(`_elastic_tolerance`) or by its overlap with the reference state. An
inelastic weight below `INELASTIC_FLOOR` counts as nothing missing. When all
the states found are in the ground level, `nex` can be below its degeneracy.
The weight left is then counted in that level if its mean energy above E_0 is
zero, and `ground_level_open` is True.
`captured_total` is the share with the line, `inelastic_total` the
denominator and `elastic` the mask of the poles left out. The channels of
an assembled spectrum are averaged with their inelastic weights.

#### 4.8a-task Tangent-space Krylov (`taskdmrg.py`, `pyitensor/task.py`, `submode="TASK"`)

`submode="TASK"` is the method of Kovalska, von Delft and Gleis,
arXiv:2510.07279. The Lanczos recursion runs in the one-site tangent space
of the ground-state MPS, vectors $\sum_\ell A_1\cdots A_{\ell-1}T_\ell
B_{\ell+1}\cdots B_L$ with $T_\ell$ in the discarded space of $A_\ell$, so
that the terms are mutually orthogonal and orthogonal to the ground state
and every vector operation acts on the $T_\ell$ alone. Nothing is
compressed, which is the difference from `rootndmrg.py` and from a
Hallberg continued fraction on MPS, whose Krylov bases lose orthogonality
through the compression after every $H|v\rangle$. One application of
$P(H-E_0)P$ is one sweep, $O(LD^3dw)$, through two families of
environments: the plain $A$-$A$ and $B$-$B$ ones built once, and the mixed
ones carrying $T$ to their left (right), rebuilt every step.

What to know before touching it:

- Everything is dense NumPy on `_mps_arrays_lpr` arrays and on
  `task.mpo_arrays(self.H)`, with every contraction a `tensordot` chain.
  `np.einsum` with a precomputed path ran the same complex contractions
  outside BLAS and was measured 1400x slower (576 s against 0.4 s for 30
  steps on a 12-site chain at $D=64$).
- The arithmetic is real whenever the ground state, $H$ and the operator
  are exactly real (`task.real_if_exact`), and complex otherwise, numpy
  promoting a complex start vector on real environments. The Lanczos and
  block Krylov bases are stored flattened, so the reorthogonalization is
  two matrix products. Together they took a 32-site Heisenberg chain at
  $D=64$, `nkry=100`, from 17.9 s to 5.0 s, on both backends. One
  application of $P(H-E_0)P$ at $L=40$, $D=64$ is then 56 ms, about 0.8
  Gflop of real matrix products, which is close to what one core of BLAS
  gives at these matrix sizes; this is why the v3 route exports arrays
  instead of reimplementing the recursion in C++, which would run the same
  products.
- `mixed_gauge` makes $A_\ell$ and $B_\ell$ the same shape (a left QR
  sweep, a right LQ sweep, a second left QR sweep). A rank-deficient bond
  keeps its dimension, and the $A_\ell$ there is completed arbitrarily by
  the QR, which keeps both gauge relations.
- It uses `self.H`, never `_solve_H()`: under a conserved sector the
  penalized operator would be wrong for $B|\mathrm{GS}\rangle$, which
  leaves the sector.
- The elastic term $\langle A\rangle\langle B\rangle$ at $\omega=0$ is
  added explicitly, since the tangent space is orthogonal to the ground
  state.
- A state that the caller set and that is not an eigenstate of $H$
  (`taskdmrg._is_eigenstate`, an energy spread above 1e-3 delta) runs in
  `task.StateAndTangent`, the span of the state and its tangent space.
  There $H-E_0$ is $[[0,h^\dagger],[h,P(H-E_0)P]]$ with
  $h=PH|\psi\rangle$, and there is no elastic term. A solve of $H$ is
  never tested. `get_poles` without `delta` and `session_spectrum` still
  take the state as an eigenstate and warn (`_warn_mixed_state`), since
  the parity probe of `ysr` reads the elastic weight
  (`tests/test_audit_2026_12_23_task12.py`).
- For $A\neq B^\dagger$ (`canonical.is_dagger_pair` false) the weights are
  $\overline{\langle\alpha|a\rangle}\langle\alpha|b\rangle$ with
  $|a\rangle=PA^\dagger|\mathrm{GS}\rangle$ expanded in the Krylov basis
  of $|b\rangle$, one approximation beyond the paper.
- The tangent space is the whole complement of the ground state only when
  every bond is at its full dimension, which needs `cutoff=0`: with the
  default cutoff a 10-site Heisenberg ground state keeps 31 of 32 states
  on the middle bond and TaSK misses one direction, flagged by a two-site
  variance of 1.8e-6 on the weighted poles.
- With `nkry` well past the converged spectrum (400 steps on that 10-site
  chain) extra poles appear with negligible weight and a large variance;
  they do not move the curve, so the variance is read on the weighted
  poles only.
- The correlator checks its own poles (2026-12-02). The two-site variance
  is a lower bound of the energy variance of a Ritz state, so its square
  root is the energy spread of the eigenstates one pole stands for. A
  pole whose spread is above the broadening is not one line at that
  resolution. `taskdmrg.dynamical_correlator` groups poles closer than
  `CLUSTER` = 0.1 delta into lines, computes the variance of the heaviest
  pole of every line that reaches more than `POLE_SHARE` = 1e-2 of the
  largest line on `es` (`line_shares`, `checked_poles`), and raises one
  `TaskPoleWarning`, a `RuntimeWarning`, when such a line has
  sqrt(variance) above `POLE_SPREAD` = 1 times delta (since 2026-12-24
  also when its share times variance / delta^2 is above `POLE_ERROR`, see
  the end of this item). The curve is still
  returned, and `return_poles=True` gives the variances and the flagged
  lines (`"loose_poles"`). A line whose weight is at most `WEIGHT_FLOOR`
  = 1e-12 times the product of the largest coefficients of A and B is
  rounding and is not read. Without it a 7-site Kondo chain at maxm 4,
  in one solve where X|GS> vanished, had its rounding lines flagged
  (seen once, the run was not kept); the floor is tested on arrays only.

  The case that asked for it is two spins on two Wilson chains
  (`spin_chain_on_metal`, order "sides", eta 0.02, maxm 64, cutoff
  1e-10). The pole near 0.3 sits at 0.29165 for 0.29122 on 8 sites,
  0.25446 for 0.25344 on 12 and 0.34652 for 0.34206 on 14, split in two
  copies, with sqrt(variance) of 1.13, 1.35 and 1.22 delta. The curve at
  0.3 is 1.8% and 3.5% high and 5.7% low against ED, while
  `missing_weight` is 3e-7. Against sector ED on 20 points from 0 to 1
  (12 and 14 sites, four ground states each) the spread tracks the error
  point by point. Where the poles that reach a point have a spread below
  delta, the error is at most 3.2e-3 of the peak of ED (41 points); from
  1 to 1.5 delta it is up to 3.9e-2 (21 points), and above 3 delta up to
  0.41, with a median of 1.1e-2 (74 points). A spread below delta is not
  a proof, since the variance does not see the Krylov error or a line
  below the share.

  What moves such a pole is a larger tangent space. At 8 sites the state
  is exact and its bonds are small, so maxm (16 to 256) and cutoff (down
  to 1e-16) leave the pole where it is, and `expand_bonds=8` with
  `expand_rounds=2` gives ED. At 12 sites cutoff 1e-14 brings the weight
  at 0.3 from 3.5% to 0.27% off ED, and with `expand_bonds=16`,
  `expand_rounds=2` to 0.02%. At 14 sites only maxm 128 together with
  cutoff 1e-14 helps (0.2%); each of them alone, and the expansion at
  maxm 64, leave 2 to 5%. `nkry` (100 against 300) does not move the
  pole. The warning names these keywords and `submode="CVM_explicit"`.
  At 12 and 14 sites the warning stays on after every cure on a window
  from 0 to 1, where lines near 0.38, 0.7 and 1.0 keep a spread of 1.1
  to 10.5 delta and the curve there stays a few percent off ED, up to
  28% at 0.7 on 14 sites.

  The variance of every pole costs about twice the call (+152 to +214%
  at 12 and 14 sites, nkry 100 and 300), the checked poles alone up to
  +12% on two frequencies and +5 to +34% on 201. An int `pad_bonds`
  below the bound is not checked, since the padding inflates the
  variance. On the TASK tests the largest value on a chain that agrees
  with ED is 0.97 delta (the S=1 degenerate pair before padding, 8.7e-4
  off ED), and the one call that warns is the S=3/2 pair before padding,
  4.8e-2 off ED.

  `get_stm_spectrum` collects the findings of its four correlators (on a
  `kondo_chain` with a gap, those that a symmetry of H and of the state
  makes equal run once, `ysr.stm_twins`) and reads each line against the
  summed curve, and `zaverage_stm_spectrum` collects those of its twists
  (`collect_loose_poles`), so each call
  warns once. `zaverage.stm_poles` has no single broadening: it checks
  each line at the half-width of the log-Gaussian kernel, max(0.4
  |omega|, omega0), or at `width=`, with the share taken from the
  weights of all four correlators. `get_poles` does not check, since it
  does not know the width. The rule is in the shared Python layer, so
  `"python"`, v3 and `julia_live` behave alike
  (`tests/test_task_pole_variance_warning.py`).

  A default call then repairs the curve by itself (2026-12-24,
  `task._remedy`). Let P project on the tangent space, and let x be the
  solution of (z-H+E0)x = B|GS> inside it. With rho_b = B|GS> -
  (z-H+E0)|x> and rho_a the same for A^dagger, the error of the curve is
  <rho_a|(z-H+E0)^-1|rho_b> exactly. So |rho_a| |rho_b|/(pi delta) bounds
  it at every frequency. Only the two-site part of a residual is computed,
  which is all of it for a nearest-neighbour H. On one line this is its share times variance /
  delta^2, meaning that a spread of delta allows an error of the whole
  peak. The rounds of `expand_rounds="auto"` run with `AUTO_BONDS` = 16
  when that number passes `ROUNDS_ERROR` = 0.01 on a line, when the lines
  together pass it (`residual_ceiling`, then `task.residual_bounds` at up
  to `CEILING_POINTS` frequencies), or when the sum rule misses more than
  `AUTO_MISSING`. They stop at `AUTO_WORK` floating-point operations, and
  the warning is raised when the curve still moves then
  (`tests/test_task_own_rounds.py`).

  Against ED on random chains (single runs), curves more than 1e-2 of their
  peak off:

  | chains | curves | plain space | default call | warnings |
  |---|---|---|---|---|
  | 4 to 9 sites | 260 | 58 | 1 | 0 |
  | 10 to 16 sites, 1 to 3 magnons | 39 | 6 | 0 | 3, on curves 6e-4 to 8e-3 off |

  The rounds ran on 63 of the first 260, 6 times without need. They started
  at a bound of 0.1 then, and the curve that is still wrong, 1.7e-2 of its
  peak off without a warning, had a bound of 0.076. They start at 0.01 now,
  and `POLE_ERROR` = 0.1 is only the bound that warns. The variance is read
  on one pole per line, and at a broad delta a line holds several poles, so
  a loose pole next to an exact one was not seen (2.7e-2 of the peak off at a
  bound of 1e-22). The residual (`task.residual_bounds`) is therefore also
  computed where the poles that were not read reach `POLE_SHARE` of the
  curve. When the rounds that it starts do not fit, the call warns on it above
  `POLE_ERROR`. On 278 chains of 5 to 7 sites with one or two magnons the largest
  silent error is 1.8e-3 of the peak, with rounds in 85 calls against 71
  with a start at 0.03 and without the residual. On the 39 longer chains all calls together take
  5 times longer, and one call up to 50 times (at most 18 s).
- The number of Lanczos steps follows the curve (2026-12-25,
  `task.KrylovCheck`). The steps needed go as the band width over delta, so
  the fixed 100 steps of before were not converged on a long chain. Such a
  curve also moves from one solve to the next, since the smallest Schmidt
  states differ. On the Hubbard chain of 14 sites (U = 4, maxm 64, delta =
  0.1, v3) four solves have energies equal to 1e-8 and curves 1.6e-2 of the
  peak apart at 100 steps. The error of the Krylov space is 1.2e-2 there,
  and 7e-2 at delta = 0.05. With `nkry=None` the Lanczos goes on until the
  last tenth of its steps moves the curve by less than `KRYLOV_TOL` = 1e-3 of
  the peak (200 steps, an error of 3e-4). With T the tridiagonal matrix, beta
  the norm of the next vector and G = (z-T)^-1, the exact resolvent of the
  tangent space differs from that of T by r^2 times one element of the
  resolvent, with r = beta G_{m-1,0} |b|. So r^2/(pi delta) bounds the error,
  and the recursion does not stop while this is above `KRYLOV_BOUND` = 0.1 of
  the peak. The bound was about 100 times the error. The recursion ends at
  `KRYLOV_CAP` = 1000 steps or at `KRYLOV_BYTES`. A given `nkry` is kept, and
  every call warns, naming `nkry`, when the change is above 1e-2. What stays
  between solves is the tangent space at `maxm`. In that example it moves
  the curve by 8e-3 of the peak before the rounds. A default call had room
  for one round there (`AUTO_FACTOR`), which moves the curve by 0.10, and it
  warns. Its curves were 1.2e-2 apart between three solves, against 2.3e-2 at
  100 steps (`tests/test_audit_2026_12_25_task.py`).
- The first round can be cut short (2026-12-25, `task.QUICK_STEPS` = 0.4).
  The Ritz vectors that feed the next round do not need a converged curve.
  So when a converged Lanczos would leave no room for the next round and a
  short one does, the round takes 0.4 of the steps. The last space always
  runs a converged Lanczos, and the change that is reported is the one
  from the last converged curve. When the short curve is within the
  tolerance of the same number of steps in the space before, the full
  Lanczos runs in the same space. On Hubbard chains at U = 4, maxm 64 and
  delta = 0.1 on v3, against ED, the error goes from 1.8e-2 to 3.3e-3 of
  the peak on 10 sites and from 7.2e-2 to 3.1e-2 on 12 sites. The Lanczos
  work goes from 2.7 to 4.6 and from 3.0 to 5.2 times that of the plain
  space, that one counted, and both calls still warn. A call whose rounds
  fit, or where no second round fits, is unchanged
  (`tests/test_task_two_rounds.py`).
- The tangent space grows by rounds with Ritz feeds (2026-12-19, plan and
  measurements in `docs/task_sketched_expansion_plan.md`).
  `expand_bonds=k` with `expand_rounds="auto"` runs
  `task.expansion_rounds`: the first round is the expansion of the code
  (feeds B|GS>, A^dagger|GS> and H b), then every round runs the Lanczos
  of `nkry` steps, takes the `RITZ_FEEDS` = 8 Ritz vectors whose
  Lorentzians reach highest on `es`, and feeds their two-site residuals
  P^{2perp} H|alpha> to `TangentSpace.expand(extra=...)` next to the
  feeds of the code. The step is that of a Davidson iteration, made on
  the space and not on one vector. The rounds stop on the change of the
  curve on `es` relative to its peak (`EXPAND_TOL` = 1e-2), when a round
  adds nothing, at `EXPAND_MAX_ROUNDS` = 8, or before a round whose
  largest space is above `MAX_PADDED_DIMENSION`, and the Lanczos that
  passed the stop is the result. The certificate is `info["rounds"]` of
  `dynamical_correlator(return_poles=True)` and `get_poles`, which needs
  `es=` and `delta=` for it; a `TaskRoundsWarning` names `expand_bonds`
  and `cutoff=0` when the rounds end with the curve still moving. The
  routes with no single curve refuse "auto" (`session_spectrum`, the
  spectrum of the Kondo route, `zaverage.stm_poles` and
  `zaverage_stm_spectrum`), and
  integer rounds keep the old feeds, so no old call moves. Every new
  array comes from `backend.xp()`, and on a device the padded kernels are
  built again after every round (`TangentSpace.repad`); on JAX's CPU
  device the expanded curve is the one without them to the bit.

  On 12 sites of the J1-J2 chain at maxm = 8 the integer rounds stop at
  0.14 of the peak off ED, since their feeds are then inside the space,
  and the Ritz feeds reach the error of the state, 8.4e-4. On 24 sites
  (v3, `expand_bonds=16`, `nkry=100`) the auto rounds give 7.7e-3,
  3.3e-3 and 5.8e-3 from maxm 16, 32 and 64, where plain TASK is 0.12,
  8.9e-2 and 4.6e-2 and the default cutoff stops the bonds at 63, in 200
  to 290 s on one core; `cutoff=0` needs maxm 192 for 6.6e-3 in 345 s.
  At equal tangent dimension (1.8e5) the Ritz feeds are 4 times closer to
  the exact curve than the Schmidt directions of `cutoff=0`. The change
  between the last two rounds was 0.76 to 1.44 times the error of the
  round before. It does not see the error of the ground state: on the
  12-site interleaved Hubbard chain at maxm = 16 the rounds converge and
  the curve stays 3e-2 to 6e-2 off, the exact spectrum of B on that state,
  and at maxm = 8 on v3 the auto call was 0.217 off with no warning at
  all, where the plain call warns.

  So the rounds come with a guard on the state, `task.state_guard`,
  called by `correlator_poles` after `expansion_rounds` on every backend.
  That floor is the spectrum read against the energy of the truncated
  state, above E0 by dE = sigma^2/Delta (sigma^2 the energy variance of
  the whole state, Delta the energy of the excitations mixed into it),
  and its error was 0.7 to 2.6 times dE/delta. `task.state_variance`
  computes sigma^2 exactly on the site arrays, by one left sweep with two
  layers of the MPO (N chi^3 D^2 d, memory chi^2 D^2, on `backend.xp()`);
  `pole_spread`, the standard deviation of the returned poles weighted
  by |weight|, stands in for Delta. The guard fails when sigma^2/(delta *
  spread) is above `task.STATE_TOL` = 2e-2, and its fields go into
  `info["rounds"]` (`state_variance`, `pole_spread`, `state_error`,
  `state_tol`, `state_ok`). `taskdmrg.warn_unconverged_rounds` then
  raises the `TaskRoundsWarning`, naming maxm with `cutoff=0`, and puts
  its text in `info["rounds"]["warning"]`; `get_poles` returns the fields
  without a warning, and `get_stm_spectrum` merges the guard of its
  correlators in `worst_rounds` and warns once. The variance is not per
  site, since the floor grows with the length at fixed maxm like the
  whole variance, and not over delta^2, since the floor falls as 1/delta.
  Over 244 cells (J1-J2 and Hubbard at U = 2 and 8, 12 and 16 sites, maxm
  4 to 32, delta 0.05 to 0.4, both backends) no floor above 1e-2 was
  silent at 2e-2, and 19 of the 163 curves below it warned, against 44 for
  sigma^2/delta^2 and 42 per site at their best thresholds. On 24 sites
  of J1-J2 the auto call at maxm 8 is 4.1e-3 off and silent (0.019), and
  at maxm 5 and 6 1.1e-2 and 8.2e-3 off and warned (0.040, 0.033). Open:
  beyond 24 sites the guard is not measured, and since a tangent space
  that holds a small part of the Hilbert space may not show the shift of
  every line by dE, it may warn on a curve that is right; the
  spread is a stand-in that a spectrum in two far bands would make
  lenient.

  The rounds also check their last Lanczos (`task.krylov_change`): a
  call whose rounds fill the Hilbert space of a short chain, or stop
  because a round added nothing, has a change of 0 between rounds and
  poles of zero two-site variance, and it was silent where nkry was too
  small (Hubbard at U = 8, 12 sites, nkry 100, delta 0.05: up to 4.5e-2
  off, 1.5e-3 at nkry 300). The curve of the first `KRYLOV_FRACTION` = 0.9
  of the steps, from the leading block of the tridiagonal matrix rebuilt
  from the Ritz pairs of `poles()`, is compared with the curve of all of
  them; above `EXPAND_TOL` the rounds certificate carries `krylov_ok`
  False and the `TaskRoundsWarning` names nkry. `get_poles` marks a
  curve at most `VANISHING_CURVE` = 1e-4 of the largest curve of the
  operator scale as `vanishing` when a charge H conserves forbids the
  pair (`forbidden_by_symmetry`, from the charge components of A and B,
  `multioperatortk/charge.py`); its single weights can reach 5e-2 and
  cancel, its certificate is left as it is, and it is not warned. The
  stop of the rounds is `EXPAND_TOL` times min(1, k/16) for
  `expand_bonds=k` (`EXPAND_FULL_BONDS`), since a round moves the curve
  by about what its k directions per bond can: one tolerance certified
  16-site J1-J2 0.088 off at k = 1. The guard on
  the state reads the spread as at least delta, since lines closer than
  delta are one line
  (`.claude/rules/dynamics.md`, `tests/test_task_ritz_rounds.py`).

`tests/test_task_dynamical_correlator.py` pins the saturated case against
the Lehmann sum (Hermitian pair, complex off-diagonal pair, the elastic
term) and that truncation shows up in the variance;
`examples/dynamical_correlator/task_VS_ED` plots both.

The same machinery gives the T=0 Kondo spectrum
(`kondospectrumtk/taskkondo.py`, `get_kondo_spectrum(mode="DMRG",
submode="TASK")`). `task.projected_spectrum` runs a block Krylov from
$PS_a|\mathrm{GS}\rangle$ and $PS_a^\dagger|\mathrm{GS}\rangle$, keeps
the basis flattened so every overlap is one matrix product, and returns the
energies of $\{|\mathrm{GS}\rangle\}\cup\{$Ritz states$\}$ with
$\langle a|S_a|b\rangle$ in that basis, the tangent-tangent block as
$PS_aP$. `TaskKondoSpectrum` has the six attributes `conductance.py`
reads, so the second-order, Kondo and potential sums run unchanged. Every
route calls them through `conductance.folded_dIdV`, once per distinct
$|eV|$, since the first two are even in the bias and the third is odd. Two
measured traps: a block Krylov breakdown threshold of 1e-12 accepted
rounding noise once the reachable space was exhausted and normalized its
gauge violation up to a unit vector, which made $PSP$ non-Hermitian by 0.4
on the basis (the threshold is 1e-10, and the gauge is reapplied after each
orthogonalization pass); and a ground-state partner comes out of the Ritz
solve at $\pm10^{-16}$, so the zero-bias step read the wrong side of
$\Theta_0$ in 5 runs of 6 on a Kramers doublet until energies within
`edkondo`'s degeneracy tolerance were snapped to 0
(`tests/test_kondo_spectrum_task.py`). At a truncated `maxm` the partner
sits further off, at the error of the solve (1.5e-9 eV on 9 sites at
`maxm=10`). So a pole near zero is also compared with the energy spread
$\sigma$ of the state (`taskkondo.energy_spread`, also for an H set as an
MPO). `_partners_to_zero` sets it to 0 below `zero_window`, which is
$10\sigma^2/\Delta$ with $\Delta$ the next pole, and at most $0.1\sigma$
and $0.1\Delta$. With `n_gs>1` the declared members go to 0 up to $\sigma$
itself, unless the solve gives them split. A pole that stays between the
window and $\sigma$, or a declared member above $\sigma$, is not decided,
and the call warns at T=0 (`tests/test_audit_2026_12_23_kondotk.py`).

Four things keep this spectrum cheap, and none of them moves a number
(1.7e-10 of the peak on a 24-site S=1/2 chain at `maxm=40`, `nkry=100`,
old code against new on the same exported state, 117 s against 28 s on one
thread, and 3.1e-10 with 172 s against 45 s at `maxm=100`; on d22, 40 sites
at bond dimension 100, 1.6e-13 with 691 s and 3.1 GB against 217 s and
1.9 GB, and at bond dimension 200, 3.5e-13 with 3701 s and 10.7 GB against
1350 s and 5.8 GB, a factor 2.7, with two runs sharing the host). The gain is on NumPy only. On JAX the old and the new code take
the same time (297 s and 301 s on the CPU for the 24-site case, where NumPy
takes 23 s), and on d22's RTX A2000 the 40-site run took 1477 s, 7 times
one CPU core, in float64. The JAX host memory went up (4.6 GB against
2.2 GB on that 24-site run), which is open. The tangent-space applications take a stack of vectors
(`TangentSpace.apply_many`, with a leading batch axis and a stack size set
by `task.BATCH_BYTES`): each Krylov block goes through $P(H-E_0)P$ at once,
and the three matrices $PS_aP$ are built from the whole basis in stacks,
where they used to take 909 of the 1212 applications one by one. An
operator MPO is brought to its exact bond rank first (`task.compress_mpo`):
AutoMPO writes a one-site operator with bond dimension 2, and with it $S_a$
cost half an application of $H$. The starts lose a global phase when the
state and $H$ are real (`task.real_starts`): $S_y|\mathrm{GS}\rangle$ is
$i$ times a real vector, and that one start made the whole basis complex.
And `taskdmrg.session_spectrum` keeps the spectrum on the chain under a
digest of the arrays it was computed from (the state, $H$, the operators,
the settings), so a scan of `get_kondo_spectrum` over `Jrho_s`, `U`,
`omega0` or the bias grid builds one Krylov space; the key is the content,
so a state set with `set_gs`, a new Hamiltonian or a re-solve gives a new
key and nothing is invalidated by hand (`tests/test_task_batched_spectrum.py`).

Five more changes of 2026-11-14 (`docs/kondo_speedup_plan.md`, items 6 to
10; `tests/test_kondo_speedups_task.py`). `order=2` builds only row and
column 0 of the three matrices, the transitions out of the ground state
that the second-order sum reads, under its own cache key. On a real basis
$S_y$ is applied as $i$ times a real operator (`task.real_up_to_phase`),
so every application and the Ritz transform run in real arithmetic, and
its matrix is imaginary with exact zeros, the form `conductance.py` reads
to run real. `block_krylov` takes the overlaps of $H_q$ from its first
projection pass instead of a second product with the basis, and forms
the residual on the backend. On `"python"` the state of a real $H$ is
rotated to a real gauge and $H$ is written as a real MPO before the
tangent space is built (`taskdmrg.real_gauge_state`, `task.real_mpo`),
since the `"python"` state and MPO are complex entry by entry; this
moves numbers by the imaginary part the solve left, which the spectrum
keeps as `imaginary_dropped`, and it halves the store and about halves
the build. The correlator route (`taskdmrg.session_poles`) does the same on
every backend with `cut=False`, which refuses a real MPO that would lose a
weak channel. `task.poles` takes the phase out of a start such as
$S_y|GS\rangle$ and puts it back on the weights. With `n_gs>1` the members
of the manifold are kept on the chain (`kondomethod._task_manifold`) under
a digest of the solved state, $H$,
`n_gs` and the solver settings, so a repeat call takes the same members
and the spectrum cache serves them; the entry is dropped wherever the
excited states of `dcex.py` are. The spectrum cache keeps real and
imaginary matrices in real storage.

Which poles are converged is measured. `block_krylov(residual=True)`
returns the Gram matrix of what $P(H-E_0)P$ takes out of the basis from
its last block, and `projected_spectrum` turns it into the residual norm
$\lVert(PHP-e)|a\rangle\rVert$ of every Ritz state, which
`TaskKondoSpectrum` keeps as `residual`. The reason is the $T=0$ step: a
Ritz state with a residual is a quadrature node that stands for a group of
eigenstates, and its energy moves with `nkry` and with a change of the
state far below what an overlap resolves. Measured on a 24-site S=1/2
chain (`maxm=40`, `nkry=100`), with the state changed by 1e-8: the poles
with a residual below 1e-7 eV moved by less than 1e-11 eV, the others by
about $r^2/(2\,\mathrm{meV})$ for a residual $r$, up to 3e-5 eV, the
spacing of the poles; on a 161-point bias grid $dI/dV$ differed by up to
3e-3 of its peak between two fresh solves (overlap 1 to 1e-15), at the
points a pole had crossed, and by 1.3e-2 from the `nkry=200` curve. NumPy
and JAX on one state differ in the same way, by 2e-5 of the peak with the
old and the new code alike: their poles with a residual below 1e-9 of the
width agree to 4e-17 eV, the others to 1e-6 eV.
The mean displacement between runs (8e-7 eV) was half the distance to an
`nkry=300` reference (1.6e-6 eV), so the difference between runs is the
Krylov error itself and not a second error. `convergence(emax)` counts the
poles below `emax` with a residual above `CONVERGED_RESIDUAL` (1e-8 of the
width of the spectrum), their share of the weight and their largest step,
and `get_kondo_spectrum` warns when that step is above `UNCONVERGED_STEP`
(1e-3 of the total spectral weight of the spin, which is the plateau of the
second-order curve at U=0 once every pole is below |eV|, and not its
largest value on the biases asked for). On that chain the share was 0.86,
0.61, 0.31 and 0.09 at `nkry` = 50, 100, 200 and 400, so a long chain
always warns at $T=0$, and a larger `nkry` only makes the difference
smaller. Smoothing each step by its residual was tried and dropped: it cut
the difference between runs by 4 and doubled the rms error against
`nkry=300`. What removes the dependence is the thermal step of the leads.
With `TaskKondoSpectrum.T` set by hand and the occupation left on the
ground state, the three sums of `conductance.py` at 0.3 K gave, for two
fresh solves, curves different by 2.9e-6 of the peak at `nkry=100`
(3.4e-3 at $T=0$), and 1.0e-5 from the `nkry=200` curve (1.3e-2 at $T=0$).
This holds while the sample stays in its ground state: the lowest pole
there is 0.29 meV, a Boltzmann factor of 1.3e-5 at 0.3 K and of 3e-2 at
1 K, where `mode="ED"` would occupy the excited states too.

This is what `T>0` now does on the TASK route (the author's choice,
2026-11-10: "T with a guard"). `TaskKondoSpectrum(T=)` keeps `p` on the
ground state and sets `T`, so `conductance.py` uses its thermal step and
the thermal Kondo log of `FBuilder`, built once per call. The constructor
raises when $e^{-e_1/k_BT}$ of the lowest pole above the ground state is
above `THERMAL_OCCUPATION` (1e-3), or above `p_cut` when it is smaller. A
state that the spin of the site does not reach is looked for apart, on a
chain of spins without a sector: `_check_hidden` reads the lowest Ritz value
of one Lanczos from a random tangent vector (`taskdmrg.tangent_levels`),
which is an upper bound of the lowest excitation. A random vector has every
charge, so the other chains keep the check of the reached states only. Three
cases shape the check of the reached states
(`TaskKondoSpectrum._check_cold`). The lowest pole enters with its
residual subtracted and must be converged, since a Ritz energy is an upper
bound: at `nkry=3` on the 24-site chain it is 0.47 meV for 0.29 meV, which
would let a warm sample through. The poles within 1e-3 $k_BT$ of the
ground state are the degenerate manifold, which `n_gs` averages as at
$T=0$, and there must be at most `n_gs`-1 of them: at a truncated `maxm`
the partner of a member is not at zero (1.5e-9 eV on 9 sites at
`maxm=10`, where the first version refused the average), and one state of
a doublet with `n_gs=1` is refused. And a pole the spin reaches below the
state handed over raises, where $T=0$ warns. Since 2026-12-26
`get_kondo_spectrum` catches the refusal of a warm sample (`WarmSample`) on
v3 and `"python"` and runs `thermaltask.thermal_task_dIdV`: the lowest
eigenstates by `get_excited_states` down to the Boltzmann factor `p_cut`,
one `TaskKondoSpectrum(excited=True)` on each, and the sums of
`conductance.py` with weights $e^{-e/k_BT}/Z$. The Ritz states of the ground
state are never populated, since its tangent space does not hold the
excitations of an excited state. Below the bound
the route agrees with `mode="ED"` to about that factor (2e-8 on the 3-site
chain of the guide at 0.5 K and 10 T, 1.7e-4 at a Boltzmann factor of
1.3e-4, and 1e-9 at saturation with a factor of $e^{-45}$). A chain too
short for the session falls back to `KondoSpectrum(T=)`, the thermal ED
spectrum. The other DMRG submodes still raise at `T>0`. The warning
follows the temperature: a pole that is not converged counts only when its
third nearest pole with weight (the three spin operators give up to three
poles per step) is further than the thermal width $5.4\,k_BT$. On the
24-site chain it fires at 0.1 K and 0.2 K for `nkry=100` (8e-4 and 1e-4
from the `nkry=200` curve) and not at 0.3 K (1e-5); for `nkry=50` it fires
up to 0.3 K (2e-3) and not at 0.45 K (3e-4)
(`tests/test_kondo_task_convergence.py`).

On `itensor_version=3` the numerics are the same Python code. The session
exports the ground-state MPS, the Hamiltonian MPO and each operator MPO as
dense numpy site tensors (`Chain::hamiltonian_mpo`, and `mps_site_arrays`/
`mpo_site_arrays` in `mpscpp3/bindings.cc`, which scatter QN blocks into
the dense layout first, so a conserved-sector state exports too), and
`taskdmrg.session_poles`/`session_spectrum` hand them to
`task.correlator_poles`/`task.spectrum_from_arrays`, which the `"python"`
session calls as well. Only the basis of each site index must be shared
between the MPS and the MPOs, which it is since all are built on the
session's own `sites_`. On a saturated 10-site Heisenberg chain v3 and
`"python"` agree to 1e-11, and the export costs nothing next to the
Lanczos. `julia_live` takes the same route: `mpsjulialive/arrays.jl`
exports the ground-state MPS as `(chi_l,d,chi_r)` arrays and each MPO as
`(w_l,d_out,d_in,w_r)` arrays, as they are, and `pyitensor/task.py` runs
on them; `get_poles` hands that branch the MultiOperators, so the Julia
MPOs carry their own Jordan-Wigner strings. TASK is the Kondo default on
all three backends; v2 raises.

Everything in `task.py` runs on the array library of
`pyitensor/backend.py`, so under `backend.set_backend("jax")` the
environments, the Krylov basis and every matvec stay on the device, on
`"python"` and on v3 alike: `real_if_exact` moves the host site arrays to
the backend once, and only scalars and the small Krylov-space matrices
(`Hq`, the operator matrices, both `eigh`) come back. What sets the memory
is the basis, one flattened tangent vector per row, so it is the only
basis-sized array ever alive. $HQ$ is not stored: when $P(H-E_0)P|q_j\rangle$
is computed its overlaps with every vector already in the basis give the
upper triangle of `Hq`, and Hermiticity gives the rest; the Ritz vectors
$U^TQ$ and $OQ$ are never formed either, their overlaps are accumulated
column by column. Before this the block Krylov held about four copies of
the basis at its peak (on a 16-site Hubbard chain at `maxm=60`, 1651 MB
against 525 MB now, at the same time). Rows are written with
`backend.setrow`, a jitted update with the store donated, since
`.at[].set()` in eager JAX would allocate a second store per row, and on
a device the full store is used in every overlap rather than a slice of
it, the rows not yet written being exactly zero. Old and new agree to
rounding; with `nkry` past convergence the unconverged Ritz values are
sensitive to rounding at that level, and a 1e-14 perturbation of the
start vectors moves them more than the rewrite does.

A tangent space that is too small is cured by `pad_bonds` and
`expand_bonds`/`expand_rounds` (`pyitensor/task.py`). The mechanism and
the measurements are in section 4.8f, "A ground state of definite
parity". The old user guide showed the cure on a spin 1 with $D_z<0$,
whose free state is the pair $\pm S_z$:

```python
import numpy as np
from dmrgpy import ysr
from dmrgpy.ysrtk import paritystate
fs = ysr.kondo_chain(4, J=0.6, Delta=0.1, S="1", Dz=-0.05)
fs.maxm, fs.nsweeps = 64, 15
gs, info = paritystate.parity_ground_state(fs)
es = np.linspace(-1.2, 1.2, 241)
es, A = ysr.get_stm_spectrum(gs, es, delta=0.08, U=0.3, pad_bonds="full")
es, A = ysr.get_stm_spectrum(gs, es, delta=0.08, U=0.3, expand_bonds=4)
```

Against ED this spectrum was off by 1.1e-3 of the peak without padding,
by 1e-8 with `pad_bonds="full"` and by 1.5e-11 with `expand_bonds=4`, in
a tangent space much smaller than the padded one. At $J=0$ it needs
`expand_rounds=2`: the second round starts from the expanded state and
reaches the directions where the flipped impurity spin has moved into
the bath. These numbers are from a different run than those of section
4.8f. `examples/kondo/ysr_task_tangent_space` plots the padding and
`examples/kondo/ysr_task_expansion` the expansion.

#### 4.8a Cost of the dynamical-correlator submodes, and what makes them fast

Both `submode="KPM"` and `submode="TD"` are dominated by one inner loop
repeated hundreds of times — the Chebyshev recursion
`a_{k+1} = 2 H a_k - a_{k-1}` for KPM, the TDVP step for TD — so their
wall time is set almost entirely by the cost of a single MPO application /
local Krylov solve. Three backend-internal choices dominate that cost;
each is invisible at the API level (every number reported is unchanged),
but each is worth knowing about when reading or extending these paths.
Reference point throughout: an `L=30` `S=1/2` Heisenberg chain, `delta=0.2`,
default `maxm=30`/`kpmmaxm=50`, one BLAS thread (see §5 and
`src/dmrgpy/blasthreads.py` on why thread pinning comes first).

**Real- vs complex-valued MPOs (`mpscpp3/mo_terms.h`).** ITensor decides
whether an MPO's tensors are real or complex from the AutoMPO
*coefficients* only; the per-site operator matrices go in unexamined. `Sy`
is purely imaginary (`spinhalf.h` sets ±0.5i), so the textbook dmrgpy
Heisenberg Hamiltonian `Sx·Sx + Sy·Sy + Sz·Sz` — all coefficients real —
still produces a *complex* MPO, even though the operator it represents is
real in the S<sup>z</sup> basis. DMRG's ground state then comes out complex
too, and every subsequent `applyMPO`/`sum`/`inner` runs in complex
arithmetic. Since `Sy = (S+ − S−)/(2i)` exactly (any spin S) and a real
Hamiltonian contains `Sy` an even number of times per term, `build_ampo()`
expands `Sy` — and `Sx = (S+ + S−)/2` alongside it, which is what lets
AutoMPO see the exact `Sx·Sx + Sy·Sy = (S+·S− + S−·S+)/2` cancellation
rather than growing the MPO bond dimension — into products of the *real*
ladder operators, with a real overall coefficient. Measured at bond
dimension 50: `applyMPO` 4.4x, `sum(MPS,MPS)` 3.0x, `inner` 3.2x. The
rewrite is gated (real coefficients, even `Sy` count per term, at most four
`Sx`/`Sy` factors, and the sites must actually define `S+`/`S-`, which
keeps it away from Z3/Z4 clock operators whose complexity is genuine) and
can be turned off process-wide with
`mpscpp3._dmrgcpp.set_realify_spin_terms(False)` — used by
`tests/test_dynamical_correlator.py` to check both paths agree. It is
`mpscpp3`-only: `mpscpp2` is untouched, and `pyitensor` stores every tensor
as `complex128` by design (`pyitensor/tensor.py`), so there is nothing for
it to win there.

**The local product of v3 (`mpscpp3/fastlocal.h`).** The projected H of DMRG
and of two-site TDVP runs on plain arrays. A channel of the MPO whose
environment is the identity takes no product, and the terms that end on one
side of the bond are added into one matrix per pair of site states. A
Heisenberg chain takes 16 link-sized products of 40, a native Hubbard chain 96
of 192. Tensors with quantum numbers go to ITensor's `LocalOp`. The ground
state of 40 spins at `maxm=64` is 1.75 times faster, one of 16 Hubbard sites
2.8 times, and an evolution 2 to 3 times.

**The local solves of v3 (`fastlocal::ground_state`).** ITensor's `davidson()`
has its preconditioner commented out, so the few steps per bond are Lanczos
steps. They converge at a rate set by the gap over the width of the local
spectrum, and a large U, a charge penalty or bosons with many levels make it
wide. The ground state and the excited states therefore use a Davidson solver
of this repository, with the diagonal of the local H, and of the overlap
penalty, as preconditioner, on dense tensors and on the blocks of a sector.
`DMRGWorker` finds it by the type of the projected H, so the vendored sweep
stays as it is. The first sweep of a random start keeps `davidson()`, for the
reason `"python"` takes Lanczos steps there. The ground state takes at most 5
products per bond, as before, and an excited state at most 20, with the stop of
`"python"` (a residual of 1e-8 of the scale of H). The upper band edge keeps
`davidson()`.

**The two-site variance of TASK.** On each bond the two-site part of H|T> is
F_T G_B + F_A G_T, with each half projected on the discarded space first, for a
stack of poles at once (`TangentSpace._two_site_reduced`).

**Krylov convergence in the pure-Python TDVP (`pyitensor/tdvp.py`).**
`_lanczos_expm_multiply` builds a Krylov subspace up to `niter` (its
callers pass 50, matching the compiled backend's `MaxIter`) and
exponentiates the projected tridiagonal matrix. `niter` is an upper
*bound*, not the iteration count: the recursion stops as soon as Saad's a
posteriori error estimate `|coeff|·β_k·|e_k^T exp(coeff·T_k) e_1|` falls
below 1e-10 times `‖exp(coeff·T_k) e_1‖`, the norm of the result over
`‖v‖`. In imaginary time that norm is $e^{-\tau E}$, so a goal relative to
the input would depend on a constant in H. ITensor's own `applyExp()`
(`iterativesolvers.h`) uses the same number as an absolute goal. So on v3
METTS (`Chain::metts_tdvp_step`) and CLIK (`cliksession._Centered`) evolve
under H minus the energy of the state. A Hermitian sweep also skips the two
exponentials of a site whose block is square with the bond ahead, where
they cancel exactly (`tdvp.SKIP_FULL_ENDS`,
`tests/test_audit_2026_12_23_pytdvp.py`). The first column of
`exp(coeff·T_k)` is needed to assemble the result anyway,
so the test costs one extra `eigh_tridiagonal` of a k×k matrix per
iteration against an O(D³) MPS-level matvec. Typical convergence is under
ten iterations, so running the full 50 unconditionally was the single
largest cost in the pure-Python `submode="TD"` path. Until 2026-09-26 the
estimate read `‖v‖·β_k·|…|`, with no time factor and absolute in the
vector, so it carried the units of H and the norm of the state; the
Lanczos-exhaustion test (`β_k ≤ tol` times the largest α or β so far) is
relative for the same reason. A step the budget cannot take is split
rather than returned unconverged: the largest dyadic fraction of it that
converges on the basis already built is taken with that basis, and the
rest follows as further sub-steps. The host loop and the device path
(below) share one stopping test, `_krylov_verdict`, and the sub-stepping
lives above both, so they still pick the same Krylov dimension and the
same sub-steps. v3's `applyExp` is vendored ITensor and keeps its absolute
goal.

**A non-Hermitian H takes the Arnoldi exponentiator.** The Lanczos route
keeps only `Re<q|A|q>`, and its full reorthogonalization removes the
projections of `A q` on the older basis vectors without writing them into
the tridiagonal matrix. For a Hermitian A both are rounding; for a
non-Hermitian one they break the Krylov relation `A Q = Q T + f e_k^T`,
and two-site TDVP was 3.6e-3 off the exact evolution on a 4-site chain
with `0.7i Sz_0` (v3, a three-term recursion with no reorthogonalization
and so an exact oblique relation, was 9e-7 off). `_arnoldi_expm_multiply`
records the whole column, so `T` is the Hessenberg `Q^† A Q`, and it keeps
the Lanczos route's stopping test, exhaustion test and sub-stepping with
`h_{k+1,k}` in place of `β_k`. `tdvp_step(hermitian=None)` picks the route
from the operator through `mpsalgebra.mpo_is_hermitian`, the relative
Frobenius norm of `H - H^†` read off a canonicalized direct sum (no
cancellation, threshold 1e-12), never from `dt`: METTS and TDZ pass an
imaginary or complex `dt` with a Hermitian H and stay on Lanczos. The
chain loops decide once before stepping. Pinned by
`tests/test_nh_time_evolution.py`. v3 does the same since 2026-12-23:
`evolve_and_measure_tdvp` and the biorthogonal evolution decide before
their first step, and take `cbe.h`'s `tdvp_arnoldi_step` for a non-Hermitian H. Its
Lanczos steps are right at a weak loss and stop unconverged at a strong one
(`tests/test_audit_2026_12_23_cpp10.py`). `TDVP_GSE` and a conserved sector
take Arnoldi steps too. The local products are those of `fastlocal.h`, and the
Krylov vectors of a dense tensor are the columns of one array
(`cbe::ArnoldiBasis`), so a Gram-Schmidt pass is two matrix-vector products.
Tensors with quantum numbers keep the sums of ITensors.

**Truncation via the smaller Gram matrix (`pyitensor/svd.py`).** Every
truncation in the pure-Python engine is "reshape across an index partition,
factorize, keep the largest singular values". Those matrices are strongly
rectangular — MPS bond dimension × physical dimension on one side, MPS bond
dimension × MPO bond dimension on the other — and at most `maxdim` vectors
are ever kept. `_svd_truncated()` therefore eigendecomposes the smaller of
`M M†` / `M† M` and recovers the kept factor on the other side with one
matmul, the same trick ITensor's own `densityMatrixApplyMPOImpl` uses. It
falls back to the exact SVD whenever the smallest *kept* singular value
drops below 1e-7 of the largest, where the squared spectrum stops resolving
it — so this is a speedup, never a silent accuracy trade.

Net effect at the reference point (before → after):

| backend | KPM | TD |
| --- | --- | --- |
| `itensor_version=3` | 67.4 s → 19.6 s (3.4x) | 128.5 s → 110.2 s (1.17x) |
| `itensor_version="python"` | 57.4 s → 37.4 s (1.5x) | 1081.7 s → 156.0 s (6.9x) |

The modest C++ `TD` figure is expected rather than a missed opportunity:
`exp(-iHt)` makes the evolved state genuinely complex whatever the MPO's
type, so only the H-side of each contraction gets cheaper there.

Note the `"python"` row predates the 2026-09 audit's correctness fix to
`mpsalgebra._apply_chain` (§4.5): MPO application on that backend now
forms the product exactly before truncating, which is more expensive, so
the "after" column no longer reproduces and the `"python"` KPM figure in
particular should be read as a lower bound. The C++ rows are unaffected.

#### 4.8a-bis Time-grid convention: measure before evolving

Every real-time evolution loop in the library — `Chain::quench*` /
`Chain::evolve_and_measure*` in `mpscpp2/` and `mpscpp3/`, their
counterparts in `pyitensor/chain.py`, `mpsjulialive/{tdvp,tebd}.jl`, and
`edtk/timedependent.py`'s `evolution_ABC`/`evolution_DC` — records its
observable at the **top** of the step loop. `correlator[k]` is therefore
the value at `t = k*dt`, matching the `ts = [0, dt, ..., (nt-1)*dt]` grid
`timedependent.py` returns alongside it.

This was previously the other way round (evolve, then measure), which
made `correlator[k]` the value at `(k+1)*dt` while still labelling it
`k*dt`. The consequences were real, not cosmetic:

- a spurious `exp(i*omega*dt)` phase on the Fourier transform, and
- more seriously, `C(0)` — the largest sample — was omitted from the
  Riemann sum in `_fourier_transform_correlator` altogether, leaving an
  `O(dt*C(0))` error in every `submode="TD"` spectrum that did **not**
  vanish as `nt` grew at fixed total time.

Confirmed on an L=10 Heisenberg chain: `correlator[0]` came back as
0.2409 / 0.2477 / 0.2494 for `dt` = 0.2 / 0.1 / 0.05 against an exact
`C(0) = <A B> = 0.25`, its imaginary part halving exactly with `dt`; and
the `submode="TD"` spectral weight moved 75% across `dt` = 0.1 / 0.05 /
0.025 (−0.105 / −0.159 / −0.184) for a `C(t)` that is itself
`dt`-independent to 5e-5. After the fix the same sweep gives −0.2047 /
−0.2061 / −0.2065 — converging rather than drifting — and
`correlator[0]` reproduces `C(0)` to 1e-13 on `itensor_version` 2, 3,
`"python"` and `mode="ED"` alike.

All backends were changed together, ED included, so every DMRG-vs-ED
cross-check in `tests/` and `examples/` still compares like with like.
`submode="TD"` results from before this change are not comparable with
results from after it.

#### 4.8a-ter The split evolution of `submode="TD"` (`split`)

The default of `submode="TD"` on v3 and `"python"` computes its time
series from two states evolved to half of the time each
(`timedependent.split_series`, since 2026-12-19, the default the same
day by the author's pick; `split=False` is the one-run route). It uses the time
translation invariance of a ground-state correlator (Kennes and
Karrasch, Comput. Phys. Commun. 200, 37 (2016), arXiv:1404.3704, Eq. 4).
With

    y(s) = e^{-i(H-E0)s} A^dagger|GS>,   x(s) = e^{+i(H-E0)s} B|GS>,

the series the one-run route measures, S(t) = <GS|B^dagger
e^{-i(H-E0)t} A^dagger|GS> in the session's convention, is <x(s')|y(s)>
for any s + s' = t. On the grid, S(2m dt) = <x_m|y_m> and S((2m+1) dt)
= <x_m|y_{m+1}>, so each state takes about nt/2 steps. The one-run route
evolves A^dagger|GS> to the full time and overlaps it with B|GS>.

How many states are evolved, in `_split_loop`:

- A Hermitian pair of a real H: one state. When H is proven real
  (`canonical.conjugation_sign`) and the start is real up to a phase,
  y_0 = e^{ia} r, then x(s) = e^{2ia} K y(s), with K the complex
  conjugation in the site basis, and S = e^{-2ia} y_a^T y_b, a bilinear
  overlap (`conjugate` and `overlap` of the session).
- Any other pair of a real H: two states, y forward and x backward. The
  adjoint pair (B^dagger, A^dagger), which `lehmann_density_from_one_sided`
  needs, comes from their conjugates: S_adj(2m dt) = p S(2m dt) and
  S_adj((2m+1) dt) = p <x_{m+1}|y_m>, with p = e^{2i(b-a)} the ratio of
  the phases of the two starts.
- A complex H: two states for a Hermitian pair and four for any other.

The test of a real start is `_conjugation_phase`: 1 - |<K psi|psi>|/<psi|psi>
at most `CONJUGATION_DEFECT` = 1e-12. The defect is about twice the
squared weight of the imaginary part, so a state with a relative
imaginary part above 7e-7 takes the explicit route. Each identity was
checked against `mode="ED"` before it was relied on: a J1-J2 chain with a
real H and with a Dzyaloshinskii-Moriya term, for Sz Sz, Sy Sy and Sx Sy
(p = -1, an imaginary density), agree with ED to 1e-9 to 2e-7 at full
bond dimension on both backends, and the route by conjugation gives the
same S as the explicit backward evolution to rounding.

Each state follows the rules of the one-run loops
(`.claude/rules/dynamics.md`). The norm of the start is put back after
every step. A start takes the global subspace expansion of order 3 at
cutoff 1e-8 before each of its first `START_GSE_STEPS` steps when a term
of H skips a site and a bond of the start is below full, the backward
state too, on the two-site and CBE steps; `TDVP_GSE` expands by its own
rule. E0 is the energy of the state, as the quench loops take it, and
the sketched operations of the call draw from one stream. The two-sided
transform is the one of `lehmann_density_from_one_sided`, which asks
`transform(pair)` for the pair and then the adjoint pair, in that order;
`dynamical_correlator` computes both series in one lockstep and hands
them out.

The integrators are the per-step forms of the session loops: two-site
`tdvp_step` for `TDVP` and `AUTO` (AUTO is TEBD on a nearest-neighbour
chain in the one-run route; TEBD has no per-step form), `tdvp_cbe_step`
for `TDVP_CBE`, and a global subspace expansion on the first
`tdvp_gse_sweeps` steps followed by one-site `tdvp_step` for `TDVP_GSE`.
On `"python"` the starts of the two one-site routes lose the padding of
`set_pad_bonds` first (`_strip_bond_padding`), as `quench_tdvp_cbe` and
`quench_tdvp_gse` strip theirs, since a padded start reads its bonds as
full and skips its expansion.
`TEBD` and `MPO` keep the one-run route: the per-step form of MPO,
`evolve_taylor_step`, builds the Taylor operator at every step and was 7
to 12 times slower than the one-run loop on 8 sites. So do v2,
`julia_live` and an H set without terms. `split=None`, the default,
means "where it applies" (`split_applies`), so these take the one-run
route silently, since the caller did not ask for the split; an explicit
`split=True` warns naming the reason. The
`"python"` session's `tdvp_step` takes `hermitian=` and `env_cache=`, so
that a state stepped many times keeps its Lanczos decision and hands its
right environments to the next step, as `quench_tdvp` does; v3's
`tdvp_step` has neither and builds its own.

The measurement behind the default. The rule of the brief was to make
it the default if it was at least as accurate as the one-run route in
every case and not slower; it was not, in the cells below, and the
author picked it as the default on these numbers (2026-12-19). On 12 sites against ED (J1-J2 with J2 = 0.3, the interleaved
Hubbard chain at U = 2, the nearest-neighbour Heisenberg chain, the
J1-J2 chain with a Dzyaloshinskii-Moriya term; Sz_c Sz_c, Sz_c
Sz_{c+1}, C_c Cdag_c and C_c Cdag_{c+1}; delta = 0.1, dt = 0.1,
maxm 8, 16 and 32; the numbers are the same on both backends), the error
of C(t) over the last quarter of the window was smaller with the split
in most cases at maxm 16 and 32, by up to a factor 3, and the time was
1.5 to 3.5 times shorter for a real H and the same for a complex one.
The spectrum, after the linear prediction of the default `predict=True`,
did not follow: it was up to 2.5 times further from ED (J1-J2, Sz_c
Sz_c, maxm 32: 8.2e-4 of the peak against 3.2e-4) in some cells and
closer in others, and at maxm 8, where the ground state itself is off,
both routes are 5 to 60 per cent off with no order between them. With
`predict=False` that J1-J2 cell is 3.2e-5 against 5.0e-5, so it is the
prediction that amplifies the late-time error of the split. On 12 sites
the excitation reaches the ends of the chain long before T/2, so both
routes run at a saturated bond dimension, where the split has no
advantage to give; it is built for times shorter than the time the
excitation takes to cross the chain (`tests/test_td_split.py`).

At larger size, against the one-run route at maxm 128 (d22, one BLAS
thread, T = 120): on the J1-J2 chain of 32 sites (Sz_c Sz_c) the split
was closer at both maxm and both delta, 1.6e-2 against 2.4e-2 of the
peak at maxm 16 and delta 0.1, 4.4e-2 against 6.6e-2 at delta 0.05,
5.6e-3 against 6.4e-3 and 1.7e-2 against 1.9e-2 at maxm 32, with the
error of C(t) over the last 20 time units 4e-2 against 8e-2 at maxm 32,
the same on v3 and `"python"`, and 1.8 to 2.0 times faster. That
reference has no error bar of its own (its split run did not finish). On
the interleaved Hubbard chain of 12 orbitals (C_c Cdag_c), whose
reference is good to 7e-4 of the peak at delta 0.1, maxm 16 and 32 are
too small for either route (0.5 to 1.2 off at maxm 16, 0.11 to 0.20 at
maxm 32), and at maxm 16 the split is the worse of the two (0.65 against
0.53 at delta 0.1).

### 4.8a1 The other submodes for such a pair (`sectorpair.py`)

A pair that changes the conserved charge (C and Cdag at fixed Nf, S+ and S-
at fixed Sz) leaves the sector, but the correlator needs the sector only for
its state. `Many_Body_Chain.get_dynamical_correlator` then runs every submode
but KPM and SECTOR on a copy of the chain with no sector, whose ground state
is set to the one of the sector (`import_mps`, or the vector on the full space
on ED). `mode="ED", submode="ED"` is the exception, since it averages over the
ground level: its initial states are the levels of the sector below `dex`, or
the thermal ensemble of the sector at T>0, and its final states those of the
full space (`sectorpair._lehmann_ed`). A state given with `set_gs()` is
measured alone. `submode="EX"` of a given state, or at T>0 for a pair that leaves
the sector, takes its states from the chain with no sector too
(`sectorpair.lowest_states`): the final states are the `nex` lowest ones
above the state, and a warning names `nex` when they miss weight. `EDchain.level_blocks()` says which levels the average runs
over, or None for a given state; on a `Spinon_Chain` they are those of P H P.
On `"python"` the block routes of 4.17 find the charge again by
themselves.

### 4.8a KPM in a sector for a pair that changes the charge (`kpmsector.py`)

Since 2026-12-15 `submode="KPM"` takes a pair that changes the conserved
charge while the chain holds a sector: (C_i, Cdag_j) at fixed Nf, (S-, S+)
or (Sx, Sx) at fixed Sz, on v3, `"python"`, `julia_live` and ED. The plan,
with the review that shaped it, is `docs/kpm_cross_sector_plan.md`.

`Many_Body_Chain.get_dynamical_correlator` asks `kpmsector.channels`
first. It returns None outside a sector and for a pair that keeps the
charge as written, so those take the routes of 4.8 unchanged. Otherwise
`multioperatortk/charge.py::homogeneous_pairs` (moved there from
`sectordc.py`, which SECTOR still uses) splits the pair into channels of
definite charge dq, and each channel is one KPM recursion:

- B|0> and A^dag|0> are formed by the backend primitive at four times
  `kpmmaxm` and cutoff 1e-14 (`kpmsector.apply_charged`): a flux MPO of
  OpSum on the QN sites of `julia_live` (`sector.prepare_operator(...,
  allow_charge=dq)`), `Chain::apply_charged_terms` on v3 (single-site
  operators of definite flux applied term by term, each term moved to
  one centre before the sum, since AutoMPO aborts on a flux term), and
  `Chain.apply_charged_terms` on `"python"`, the dense MPO projected into
  the target sector by its grading. The terms go through
  `charge.charged_terms` first, which normalizes them as the sector check
  does and requires the charge dq on every term.
- The window is the band of H in the target sector, from two
  reduced-effort solves on a clone in that sector
  (`kpmsector.target_window`); on ED the exact extreme levels of that
  sector. The cache, `_kpm_window_cache`, holds the H object it was
  computed for and is valid for that object only, and `set_hamiltonian`
  and `restart` drop it: keyed by `id(H)`, a new H that reused the id of a
  freed one took its window, and the curve came out 1e85 off, silent. A
  band narrower than 10 delta (a target of one level) is widened about
  its centre to 10 delta.
- The moments are the session's `general_kpm` of the scaled H, with the
  doubling and first-moment checks of 4.8; on `"python"` with
  `sector=` the target, so every Chebyshev vector is projected into it.
- The curve is `dynamical_correlator_from_moments(..., origin=E_0)` with
  E_0 the energy of the state of the chain's sector, and the channels
  are summed as curves, since each has its own window. A channel whose
  target sector is empty, or whose B|0> is zero, adds nothing.

ED builds the block of B from sector q to sector q+dq without the full
space: `sectorbuild._apply_terms` gives the entries that leave sector q,
and `sectorbuild.positions` places them on the basis of the target.
`get_dynamical_correlator_moments` takes a charged pair of one channel
(`kpmsector.moments`), with E_0 carried by `emin`. A pair of several channels
raises, since each has its own window. A non-Hermitian H and an H set as an MPO raise on this
route. With `kpm_energy_truncate` (v3 and `"python"`, since 2026-12-25; ED
raises) the recursion filters every vector as in 4.8, on a window of its own
per channel. The lowest level of the target sector sits at x = -0.7
(`kpmsector.FILTER_LOW`), and the top at `kpm_scale` times the band of that
sector above it. The window of a pair that keeps the charge puts E_0 at
-0.9875 instead. For a charged pair the lowest level is the quasiparticle and
carries weight, and at that edge its line has 0.16 of its width and is partly
cut. The vectors start at `kpmmaxm` and `kpmcutoff`, and
`kpmwindow.check_charged_window` reads them. The certificate that is kept is
that of the worst channel, and the call warns once for all of them. E_0 is <psi|H|psi> on ED too, so a state
set with `set_gs()` is measured from its own energy. A pair of prebuilt
operators (`toMPO`, an ED operator) has no terms to read a charge from
and keeps the in-sector route.

### 4.8b Non-Hermitian KPM (NH-KPM)

For a non-Hermitian Hamiltonian, `submode="KPM"` (the gate of `dynamics.py`
on DMRG, the table of `resolver.py` on ED) routes to `nonhermitian/kpm.py` instead of
`kpmdmrg.py`/`algebra/kpm.py`'s Hermitian moment machinery (previously
every submode fell through unconditionally to the correction-vector
fallback `nonhermitian/dynamics.dynamical_correlator_non_hermitian`,
which assumes `A^\dagger=B` and never used the left ground state at all).
NH-KPM is a port of the biorthogonal Chebyshev-moment algorithm in
[NHKPM.jl](https://github.com/GUANGZECHEN/NHKPM.jl) (Phys. Rev. Lett.
130, 100401): rather than a single self-dual ground state, it uses the
biorthogonal pair `(psi_L,psi_R)` already produced by NH-DMRG (§4.4,
`nhdmrg()`/`gs_energy_nhdmrg`) on the DMRG side, or
`algebra.biorthogonal_ground_state` (a small addition to `algebra.py`
diagonalizing both `h` and `dagger(h)` and matching/normalizing the pair
so `<psi_L|psi_R>=1`) on the ED side.

The algorithmic difference from Hermitian KPM: a non-Hermitian rescaled
operator `hs=(z*Id-H)/E_max` has no real spectrum, so the ordinary
single-operator Chebyshev recursion (valid once `H` is rescaled onto
`[-1,1]`) doesn't apply. NH-KPM instead builds a *coupled*
forward/adjoint recursion from both `hs` and `hs_dag` (`get_mu_n_nh`/
`spec_from_moments_nh` in `algebra/kpm.py`, `Chain::nhkpm_moments` in
`mpscpp3/chain_session.h`, ported line-for-line from the reference's
`get_vn_NH`/`get_mu_n_NH`/`get_spec_kpm_NH`). One factor is added since
2026-12-23: `spec_from_moments_nh` multiplies the sum by $2/(\pi
E_{max}^2)$, which the reference leaves out. With $w=(z-H)/E_{max}$ the
bare sum is $(\pi/2)\,\delta^2(w)=(\pi E_{max}^2/2)\,\delta^2(z-H)$. The
result is now the density in the complex plane, whose integral is
$\langle\psi_L|AB|\psi_R\rangle$. The practical consequence: unlike
Hermitian KPM (moments computed once, reused at every frequency
via cheap Chebyshev polynomial evaluation), NH-KPM's expansion operator
depends on `z` itself, so `nonhermitian/kpm.py` rebuilds the MPO/matrix
and recomputes the full moment recursion at *every* requested frequency
point — mirroring the reference algorithm's own cost profile, not a
missed optimization. `E_max` is by default `norm_bound`,
$\lVert z-H\rVert\le\max_z|z-c|+W/2$, where $c$ and $W$ are the centre and the
summed widths of the bands of the Hermitian and the anti-Hermitian part of
$H$ (`mpsalgebra.general_band`, `band_of_matrix` on ED). The same bound is
used on every backend, since the curve depends on `E_max` through the kernel. In
a sector of one state DMRG takes the sum of the terms instead, which is larger
(`mpsalgebra._checked_band`), and its curve is broader than that of ED.

`nonhermitian/dynamics.py::resolvent_route` runs at the top of
`Many_Body_Chain.get_dynamical_correlator`: for a non-Hermitian $H$ a call
with no `submode`, or with one of `HERMITIAN_ONLY`, goes to `"CVM"` with a
warning. `thermalmps.spectral_route` does the same for the spectral functions.

Half of the recursion is enough when $H^T=H$ and the left vector is the
conjugate of the right one, as for $A^T=B$ on a chain with an imaginary
potential. The moments are derivatives of Chebyshev polynomials of the matrix
$h=((0,w),(w^\dagger,0))$, so the product identity
$T_{2m+1}=2T_{m+1}T_m-h$ gives those of order $2m+1$ from the vectors of
order $m$ and $m+1$ (`pyitensor/nhkpm.py`, `doubled`, and the `symmetric`
argument of `nhkpm_moments` on v3 and `"python"`). `nonhermitian/kpm.py`
takes it when `canonical.is_complex_symmetric` proves $H^T=H$ and the
overlap of the two vectors is one up to `SYMMETRIC_TOL`. On `"python"` the
recursion runs on charge blocks (`blockkpm.nh_moments`) when the vectors
have one value of a conserved charge and the bond can reach 64.

On the DMRG side, the `(z*Id-H)/E_max` operator and its dagger are built
once per frequency as ordinary `MultiOperator`s in Python (`z*identity()
- self.hamiltonian`, then `.get_dagger()`), converted via the existing
`to_terms()`/`build_mpo` machinery — no new MPO arithmetic was needed in
C++, only the new coupled-recursion primitive `Chain::nhkpm_moments`
(public, alongside `general_kpm`) and its `bindings.cc` wrapper. One
non-obvious bookkeeping fix was needed to reuse NH-DMRG's own state:
`gs_energy_nhdmrg` renormalizes `wf0=psir.normalize()` to unit norm but
leaves `nh_left_wf` at NH-DMRG's own `<psi_L|psi_R>=1` scale, so the two
attributes no longer satisfy that biorthogonal relation together;
`nonhermitian.kpm.dynamical_correlator_nhkpm` restores it explicitly
(`psil = psil/conj(psil.dot(psir))`) before using the pair, rather than
assuming the convention still holds after `gs_energy()`.

Implemented so far for the ED backend, `itensor_version=3`, and
`itensor_version="python"` (`itensor_version=2` raises
`NotImplementedError` from the DMRG-side driver, matching the same
scope limitation `nhdmrg()` itself doesn't have but this feature's C++
side does — no `Chain::nhkpm_moments` was ported to `mpscpp2`). The
pure-Python backend's own `Chain.nhkpm_moments`
(`pyitensor/chain.py`) is a line-for-line transcription of
`mpscpp3/chain_session.h`'s version, built on the same MPO/MPS algebra
(`applyMPO`/`sum`/`inner`) `general_kpm` already used there; no new
pyitensor primitives were needed. All three backends agree to machine
precision (`examples/non_hermitian/nhkpm_v3_VS_ED` for ED vs v3,
`examples/non_hermitian/nhkpm_python_VS_v3_timing` for v3 vs
`"python"` — the latter on a non-uniform-hopping, non-uniform
imaginary-onsite-energy interacting fermionic chain, chosen to avoid
the Re-degenerate-ground-state pitfall a uniform staggered pattern can
trigger; `"python"` measured ~1.8-2x slower than v3 for this workload,
consistent with NH-KPM's per-frequency moment recursion being far more
matvec-heavy than the Hermitian KPM path, which amortizes its moments
over the whole spectrum instead of recomputing per frequency).
Validated directly against the live upstream Julia implementation, not
just by hand: the reference's own shipped `.OUT` output files did not
reproduce under the parameters recorded in the currently-checked-in
example scripts (plausibly stale, given the upstream repo ships
multiple undated `_backup`/`_old` source variants of the same
algorithm), so instead the exact `get_vn_NH`/`get_mu_n_NH`/
`get_spec_kpm_NH`/`dos_kpm_NH` function bodies were run directly (Julia
was available; only the `mode="matrix"` branches were needed, which
have no `ITensors.jl`/`Arpack.jl` dependency) on the same single-particle
Hatano-Nelson-type chain used in the reference's own `Hatano.jl`
example (asymmetric-hopping non-Hermitian SSH chain, N=20, all-real
spectrum). Comparing the resulting tDOS(E) (E scanned along the real
axis at fixed small imaginary broadening) against this dmrgpy port on
the identical matrix and identical E_max/N/kernel/energy grid: all 22
detected peaks land at bit-for-bit identical energies and heights (max
relative difference ~3e-15 before the factor $2/(\pi E_{max}^2)$ that
dmrgpy now applies, i.e. floating-point round-off, not an algorithmic
discrepancy), and every peak sits at the real part of a genuine eigenvalue
of the underlying matrix, to within the energy
grid's resolution. (Earlier, weaker checks are kept for context: the
coupled recursion also reproduces an independently-derived scalar
recursion exactly for a 1x1 test case, and the reconstructed density
correctly sharpens with more moments.)

### 4.8c STM/Kondo tunneling spectra (`kondospectrumtk/`)

`get_kondo_spectrum` (physics documented in the user guide page
`docs/guide/kondo.md`) is defined once, on
`kondospectrumtk/kondomethod.py::KondoSpectrumMixin`, which `Spin_Chain`,
`Spinful_Fermionic_Chain` and `Spinful_Fermionic_Chain_Native` inherit;
it reads only the chain's `Sx/Sy/Sz[site]`, Hamiltonian and session, so
on a fermion chain the impurity spin is the electron spin of the orbital.
It is a different kind of ED calculation from the dynamical-correlator
machinery above: it needs the *full* spectrum (every eigenstate, as a
possible virtual intermediate state in the third-order perturbation
theory), not just the ground state or a resolvent at a target frequency.
It reuses the ED backend's existing `EDchain.get_diagonalized_hamiltonian`
(dense `eigh`, already used elsewhere for small systems) rather than
adding a new diagonalization path, and is deliberately independent of a
chain's own `itensor_version`/mode setting -- DMRG cannot supply the
full spectrum this method needs regardless of which backend a chain
would otherwise use, so `KondoSpectrum` (`kondospectrumtk/edkondo.py`)
always goes through `Spin_Chain.get_ED_obj()` directly.

In a sector that the spin of the site leaves (a fixed $S^z$) the initial
states and $Z$ are those of the sector, and the final and intermediate states
are of every sector, since $dI/dV$ is linear in the density matrix.
`kondomethod._ed_space` gives a copy of the chain without the charge that
changes and the mask of the basis states inside the sector, which
`KondoSpectrum(inside=)` and `KrylovKondoSpectrum(inside=)` use for the
populations only, so $p$ is no function of the energy there and levels can lie
below zero. On DMRG `thermaltask.sector_task_dIdV` solves the occupied states
in the sector and sets each one on a copy without it. `order="LL"` on DMRG
takes the kept states sector by sector up to one energy
(`leadinglogmps._states_of_sectors`). The spectra of all the sectors weighted
by $Z_s/Z$ add up to the thermal one, which is the test of it. `get_esr_spectrum`
refuses such a sector: its rate equation relaxes through $S_\pm$. Both calls
refuse a non-Hermitian $H$.

Two of the source paper's own closed-form equations for supporting
numerical functions (the temperature-broadened step and a
temperature-broadened logarithmic Kondo function) are garbled as
printed; `kondospectrumtk/stepfunctions.py` implements the evident
intent of each (the step re-derived from the paper's current formula,
the Kondo function as its closed-form symmetric log convolved with the
paper's own thermal kernel), each verified against values digitized
from the paper's figures. The derivation notes are in the header
comments of that module and of `kondospectrumtk/conductance.py`, in the
docstring of `conductance.third_order_potential_dIdV` and in
`.claude/rules/kondo.md`; the user guide page `docs/guide/kondo.md`
("STM spectra of spins") holds only the physics of the spectrum. See
them for the two
2026-09-12 behaviour changes (the potential-interference term's
exchange-diagram sign, and the switch from the electron-like defining
integral to the symmetric closed form for F), and the feature's other
scope limitations (single tip-coupled site, the potential-scattering
interference term's general-spin form is an extrapolation from the
paper's own worked example) -- as well as the normalization
conventions, which every term's prefactor is checked against via the
paper's absolutely scaled Fig. 7 (arXiv v1 numbering; called Fig. 3 in
the docstrings), now pixel-digitized in
`tests/test_kondo_spectrum_paper_fig7.py`. On the ED side the
third-order sums are restricted to thermally occupied initial states
(`conductance.P_CUT`, O(n_occ dim^2) instead of dim^3) and F is
tabulated once per `FBuilder`. Since 2026-11-12 the second-order sum is
restricted the same way, and both sums work in blocks under the byte
budgets at the top of `conductance.py` (`CHUNK_ENTRIES` for the Theta
and F arrays, `COEFF_BYTES` for one block of the third-order
coefficients), so their memory does not grow with the number of biases or
of occupied states. `stepfunctions.cached_fbuilder` keeps the last four
tables across calls (`docs/audit_2026_11_hole_hunt.md`). Since 2026-11-14
the sums also skip the final states that the step closes
(`_final_states`), the spectrum and the coefficients are real for a real
H (`edkondo.eigenpairs`, `conductance._spin_triplet`), and several blocks
of coefficients are blocks over the index that both diagrams share
(`_kondo_hub_blocks`), built once per call. The sums run over levels: the
states of one level share every step function, so their weights are added
first (`_merged_levels`), and a spectrum with few equal levels keeps the
sum over states (`LEVEL_SHARE`). With the full spin symmetry, checked on
the spectrum from 64 states of the shared index up (`SU2_HUBS`), one state
per multiplet stands there for its 2S+1 members (`_multiplet_weights`).
The rules are in
`.claude/rules/kondo.md`.

**`mode="ED", submode="KRYLOV"`** (2026-11-12) is the one submode of
`mode="ED"`, and the only one it accepts: any other `submode` stays in the
list of unknown keywords and raises `TypeError` as before, and `nkry`,
`p_cut` and `su2` are read only under it. It does not diagonalize the
whole Hamiltonian (`kondospectrumtk/krylovkondo.py`): the initial states
come from `EDchain.get_hamiltonian()` through a sparse eigensolver, and
each one gets one block Krylov space started from `S_x|i>`, `S_y|i>`,
`S_z|i>` together, orthogonal to `|i>`, so that `[i] + Ritz states` is an
orthonormal basis. When H conserves S^z_tot and `|i>` has a definite
S^z_tot, this space is the direct sum of one space in each of three
sectors, and it is built that way (`_sector_spectrum`), with one budget,
one drop threshold and one residual stop for the three. In that basis it
builds a `KondoSpectrum`-shaped object with `p` one-hot on `i` (`krylovkondo.StateSpectrum`), as
`TaskKondoSpectrum` does, and the three sums of `conductance.py` run
unchanged and are added with the Boltzmann weights. `order="LL"` with it
raises `NotImplementedError`. The derivation and the checks are in
`docs/new_methods/kondo_krylov_thermal/README.md`.

**`mode="DMRG"`** (`T=0` only) is a second, independent route through
this same feature that *does* stay within `itensor_version=3`, never
diagonalizing beyond the ground state -- viable because at `T=0` both
terms simplify enough to avoid needing the full spectrum `mode="ED"`
requires:

- The second-order term (`secondorder_dc.py`) becomes a `Theta0`-weighted
  cumulative integral of the ordinary `T=0` dynamical structure factor,
  so it reuses `get_dynamical_correlator` (`submode="KPM"`/`"CVM"`)
  as-is.
- The third-order Kondo term (`twotime.py`, `dmrgtwotime.py`) is a
  genuinely new construction: a Heisenberg three-point function
  `G(t2,tau)=<GS|Sl(t2+tau)Sk(t2)Sj(0)|GS>` built via real TDVP time
  evolution (a "checkpoint-and-branch" pattern: evolve `Sj|GS>` forward
  and backward through `t2`, apply `Sk` at each checkpoint, evolve each
  branch further through `tau`, overlap with a fixed `Sl|GS>` reference
  at every step -- reusing the single-step `tdvp_step` primitive
  `tdz.py` already drives manually the same way), then converted to a
  frequency-domain quantity via two closed-form time-domain kernels
  (`Theta0`'s Cauchy-principal-value kernel, the row at `tau=0` of the
  discrete Hilbert transform, applied as one weighted sum; `F0`'s kernel,
  closed-form in sine/cosine integrals and log-singular at `t2=0`, where
  the Riemann sum takes cell averages. The bias enters it as a phase, so
  its real part is evaluated once for all biases, `_kernel_table`)
  rather than
  by evaluating those functions pointwise on a discrete frequency grid --
  an initial FFT-grid attempt at the same physics did not converge
  robustly (a discontinuous step function and a log singularity both
  have slowly-decaying spectral content that a finite discrete grid
  resolves poorly), which is why this construction exists in the first
  place rather than a simpler direct approach. Since 2026-09-26 a second,
  sheared function `Gx(s,tau)=G(-s,tau+s)=<psi_l(-s-tau)|Sk|psi_j(-s)>`
  rides along, built from checkpoints of the same `t2` trajectories plus
  one short `tau` trajectory per `l` per row: it carries the exchange
  diagram, whose log sits at `eV-(e_f-e_m)`, a frequency `G`'s `t2` axis
  does not have. The user guide page `docs/guide/kondo.md`, "Third
  order", states that this departs from the paper's eq. 25; the reason
  is in the header comment of `kondospectrumtk/conductance.py` ("Where
  the exchange diagram's log sits") and in `.claude/rules/kondo.md`.
  `twotime.py`'s functions
  are backend-agnostic (they only ever consume discretely-sampled
  `G(t2,tau)` and `Gx(s,tau)` arrays or batches thereof) -- `edtwotimeref.py` supplies
  the same interface via exact ED eigenbasis time evolution, used both
  as the development-time reference this construction was validated
  against and as a fast, exact ground truth for `dmrgtwotime.py`'s own
  test. Since 2026-11-12 `G` is built the other way round: the three bra
  trajectories `exp(+iH tau) Sl|GS>` run once, before the `t2` loop, and
  each branch is overlapped with them, so a `t2` row runs only the three
  trajectories of `Gx` instead of nine. Below saturation this moves the
  term by the TDVP truncation error, not more
  (`docs/audit_2026_11_hole_hunt.md`, finding 11). Since 2026-12-23, when
  the larger of the two steps is a multiple of the smaller one, all these
  states are entries of one trajectory `exp(-iHt) Sl|GS>` per spin
  component (`_one_trajectory_batches`), and the rows serve the other
  grids (`_one_trajectory_grid`). Both diagrams are entries of one
  function S(a,b) of two times with S(b,a) = -conj S(a,b), so each value
  is formed once. For a real H and a ground state that is real up to a
  phase, the states of negative time are the conjugates of those of
  positive time (`_conjugation_factors`), and only one direction is
  evolved. When a term of H skips a site, a step
  close to t=0 is preceded by a subspace expansion (`_needs_expansion`).
  This holds also for a row that comes back to t=0, whose bonds are cut
  there to those of the start.

The grids of these two routes have no default that fits every problem,
and the caller chooses them. The old user guide called them as

```python
eV, dIdV = sc.get_kondo_spectrum(eV, Jrho_s=-0.05, U=0.0, T=0.0, order=3,
               omega0=2e-3, Gamma0=2e-3, mode="DMRG", submode="KPM",
               delta=2e-5, es=es,
               dt2=150.0, n_t2_half=20, dtau=150.0, n_tau_half=20)
```

- `es`: the frequency grid of the dynamical correlator, which may be
  non-uniform. `None` raises `ValueError` (`secondorder_dc.py`). For
  `order=2` it covers the transitions below max|eV|; with `U` not zero
  it covers the whole spin excitation spectrum of the site, plus a few
  `delta` (`potentialdc.py` warns when more than 1e-2 of the sum rule is
  missing). It starts several `delta` below 0, or the elastic line at
  zero energy is cut, and it passes max|eV|; `second_order_dIdV_dc`
  warns on both.
- `delta`, `submode`: the broadening and the method of the dynamical
  correlator; `delta` is 2e-6 when it is not given.
- `dt2`, `n_t2_half`, `dtau`, `n_tau_half`: the two time grids of the
  Kondo term. Any of them `None` raises `ValueError`
  (`dmrgtwotime.two_time_kondo_term_dmrg`). They must resolve the time
  scales 1/omega0 and 1/Gamma0, so the default omega0 and Gamma0 need
  very long grids. Too coarse a grid gives a wrong result with no
  error, so compare with `mode="ED"` on a small chain first.

With `submode="TASK"`, the default on v3, `"python"` and `"julia_live"`,
there is no grid, and any of these keywords raises `TypeError`.

`dmrgtwotime.py` was written against this codebase's existing, verified
DMRG API and validated once a compiled ITensor v3 backend became
available: `G(t2,tau)` matches the ED reference to ~1e-9-1e-10
pointwise, and the swept third-order Kondo term matches a
grid-consistent ED reference to ~1e-10
(`tests/test_kondo_spectrum_dmrgtwotime.py`, skipped automatically when
no compiled `itensor_version=3` backend is available). Getting there
surfaced three real bugs, none of which showed up in the ED-only testing
this module was originally written against:

- `tdvp_step` silently renormalizes its output to unit norm on *every*
  call. `Sj|GS>` (the state each two-time trajectory starts from) is
  generally not unit-norm (`Sj` isn't norm-preserving), so letting that
  renormalization stand discarded the true amplitude at every step --
  confirmed directly, it produced overlaps exactly a factor of 2 too
  large end to end for a state of norm 0.5. Fixed by evolving a
  normalized copy and rescaling every returned checkpoint by the true
  original norm.
- The forward/backward time-stepping loop shared one running `times`
  list, so the "backward" branch kept counting down from the forward
  branch's endpoint instead of from `t=0` -- it never actually reached
  negative times at all. Fixed by walking forward and backward from
  `t=0` independently and merging afterward.
- `twotime.py`'s `t2`-integral used `np.trapz` per chunk, which is
  exactly 0 for a single-point chunk (no width to integrate over) -- and
  DMRG chunks are always single-point (each `t2` checkpoint is its own
  real trajectory), so this silently zeroed the entire third-order Kondo
  term end to end. Fixed with a uniform Riemann-sum accumulation
  (trapezoidal endpoint correction only at the true global first/last
  `t2` points) that is well defined for any chunk size.

A 1-site test chain also hit an unrelated internal ITensor v3 error
(building the Hamiltonian MPO, distinct from the two-site-`dmrg()`
short-chain crash `mode.py`'s ED fallback already guards against) --
chains need at least 3 sites for this feature. The second-order
term (`submode="KPM"`, delta=2e-5) agrees with the exact excited-state
sum to 0.2% at every bias point; the "few tens of percent at
thresholds" it was quoted at until 2026-09-12 was
`secondorder_dc.py`'s own cumulative sum (a whole frequency bin
attributed to one side of a threshold), now a trapezoid rule. The 0.2%
predates the 2026-09-22 KPM broadening calibration (§4.8) and has not
been re-measured against it; the term reads a cumulative integral of
`S(w)`, which the sum rule pins independently of the moment count, so
the recalibration is not expected to move it.

The potential-interference term (`U!=0`, part of `order=3`) is also
supported for `mode="DMRG"`, via `potentialdc.py`: its own `T=0` limit
collapses the excited-state sum to a convolution of the *same* `T=0`
dynamical structure factor against the `F0` kernel instead of `Theta0`'s
cumulative-sum weighting (`Theta0(eV-x)` is a step, integrated
cumulatively; `F0` is not, so this piece genuinely convolves rather than
cumulatively sums) -- so it reuses `get_dynamical_correlator` exactly
like the second-order term above, needing no excited-state enumeration
either, and no new DMRG-side primitive. Verified (`mode="ED"`,
`submode="ED"`) against the excited-state-sum
`conductance.third_order_potential_dIdV` to ~0.07% relative error
(`tests/test_audit_2026_09_24_kondo.py`); a real `mode="DMRG"`,
`submode="KPM"` run through the full public API was tried directly but
found impractically expensive for a routine test -- a single KPM
dynamical-correlator call took ~40s on the development machine even with
a trivially small number of moments, confirmed directly -- so the
`Spin_Chain._get_kondo_spectrum_dmrg` wiring that combines this term
with the other two is instead checked with the three underlying
(expensive) calls monkeypatched out
(`tests/test_kondo_spectrum.py::test_get_kondo_spectrum_dmrg_combines_terms_correctly`).

Two dispatch facts about `get_kondo_spectrum` date from the 2026-09-24
audit (`docs/audit_2026_09_24_hole_hunt.md`). The ED branch reads only
its named parameters and raises `TypeError` on any other keyword,
naming the unknown ones sorted and saying they are `mode="DMRG"`
parameters or misspellings, with no allow-list: it used to take a
`**kwargs` with no consumer, the §4.10 shape, so a misspelled `Jrho_s`
silently removed the whole third-order Kondo peak (finding 11). And
`n_gs>1` on the DMRG branch, the equal-weight average over a degenerate
ground manifold that `mode="ED"` takes by definition (finding 12),
switches each member in with `set_gs()` alone, which hands it to the
session unswept on the next ground-state read, and restores `wf0`, `e0`,
`computed_gs`, the solver key and the session's state as a unit; it runs
on every backend (`"julia_live"`, since 2026-12-26, has no session state to
put back) and accepts only the submodes that read the chain's state.
That is the shape since the 2026-09-24 second-pass audit (findings 13 to
15): finding 12's own fix pushed each member with
`session.set_wavefunction()`, which drops the session's energy cache, so
the next correlator's ground-state round trip re-swept the member, and
the `finally` never restored `e0`. Every submode, KPM included, measures
each member from the member's own energy (the KPM axis moved onto the
state's `e0` with the 2026-09-24 third pass, finding 1), while the KPM
window stays on the Hamiltonian's band edges. On the numerical side the
potential term now integrates with the trapezoid weights of the grid it
is given, where it used the first spacing for every point (finding 13),
and it checks the sum rule `sum_k int S_kk = S(S+1)` on `Spin_Chain`
sites, where `S(S+1) = (d^2-1)/4`, warning when more than 1e-2 of the
weight is missing (finding 14).

`order="LL"` (2026-11-06) is the leading-log resummation of
`kondospectrumtk/leadinglog.py`, a method new in dmrgpy whose
derivation, references and measured checks are in
`docs/new_methods/kondo_leading_log/README.md`. `mode="DMRG"`
goes to `leadinglogmps.py`, described below. Since 2026-11-12 it runs at any
`T`: at `T>0` `leading_log_dIdV` builds a `thermalkernel.ThermalKernel`,
the cutoff kernel averaged over the thermal window of the third order, and
hands it to `_joint_flow` as an argument, so the `T=0` path is the same
code as before (README, section 8).

The flow sums over every intermediate state and multiplies spin operators. The
TASK Krylov space built from `S_k|GS>` does not hold `S^a S^b|GS>`, so the flow
cannot run on a `TaskKondoSpectrum`. `leadinglogmps.leading_log_dIdV_mps` runs
it on the lowest `nstates` DMRG eigenstates (`KeptStates`, an object of the
shape of `KondoSpectrum`), and adds the third order of TASK minus the third
order on the same kept states. So the result is exact at third order, and the
states left out enter only through the logarithms beyond it. The certificate is
the growth of the couplings times the part of the vertex that the kept states
miss, and that part follows from S x S = iS without the states. It warns above
`leadinglog.CUT_TOL` and names `nstates`. v3 and `"python"`;
`tests/test_kondo_leading_log.py`, `tests/test_holes_2026_12_27_imp.py`.

The flow has a device route since 2026-11-12. `_joint_flow` hands it to
`leadinglog_device.joint_flow` when the array backend of pyitensor is JAX
(`leadinglog._on_device()`, which reads `pyitensor.backend` only if it is
already imported, so a NumPy process never pays the import). The route is
a port: `_DeviceFlow` is the right-hand side of `_joint_flow` in jax.numpy
with the same layout of the state, and `_Dop853` is SciPy's DOP853 with the
state on the device, so the two routes give the same numbers to roundoff.
Any change to the equations of `_joint_flow` or `_tip_bracket` has to go
into `_DeviceFlow` as well; `tests/test_kondo_leading_log_device.py`
compares the two routes case by case. `mem_gb` reads
`leadinglog_device.memory_model` on this route, and the budget is capped at
`leadinglog_device.allocator_budget()`, 0.95 of the limit of JAX's
allocator, so a flow that would not fit is cut in chunks instead of failing
with RESOURCE_EXHAUSTED. The tip part takes the block form when the column
form needs `BLOCK_FROM` (3) or more chunks of at most `BLOCK_COLUMNS` (8)
occupied columns each.
Measurements are in the method's README, section 7.
The memory of the device route grows as the square of the number of
states: 13 spins 1/2 at T=0 took about 110 GB on an H200 (109.6 GB in
the model, 108.9 GB at the peak, `leadinglog_device.py`). JAX gives a
process `XLA_PYTHON_CLIENT_MEM_FRACTION` of the card, 0.75 by default,
so such a run sets `XLA_PYTHON_CLIENT_MEM_FRACTION=0.95` in the
environment before Python starts. That variable is the share of the card
JAX allows, while the 0.95 of `allocator_budget()` above
(`ALLOCATOR_SHARE`) is the share of that limit one flow plans for.

Two keywords of `leading_log_dIdV` set the memory and the cost on the
CPU route:

- `mem_gb` (default None): None solves every bias in one flow and warns
  when `leadinglog.memory_model` puts that flow above `usable_memory()`.
  A number cuts the biases in chunks so that one flow stays below about
  `mem_gb` GB, at the cost of solving the couplings again in each chunk,
  and raises when not even 8 biases fit. At T>0 the memory grows with
  the number of columns, which is the number of occupied states, those
  within ln(1/p_cut) kT of the ground state, or of their spin multiplets
  when H has the full spin symmetry (`leadinglog._multiplet_columns`).
  `info["n_columns"]` gives it, and `su2=False` of `leading_log_dIdV` keeps
  every state.
- `sz_blocks` (default None): None runs the flow on the blocks of total
  S^z at T=0 from `SZ_BLOCKS_FROM` = 32 states on, when H conserves S^z
  (no field, or a field along z), with the same result, and the dense
  flow otherwise, with no warning. True asks for the blocks at any size
  and temperature and warns when they cannot run; False is the dense
  flow. The blocks run on the CPU and the real route only. Below 32
  states they cost more than they save, and at T>0 they gain nothing
  (the comment at `SZ_BLOCKS_FROM`).

`e_cut` (2026-12-09) restricts the spectrum before anything else reads
it: `leading_log_dIdV` replaces `ks` by a `_CutSpectrum`, the energies,
populations and spin matrices of the kept states, at its first lines, so
the occupied states, the thermal kernel, the memory model, the device
route, the S^z blocks (through a restricted `eigenbasis_operator`) and the
NaN mask around the stop all see the cut spectrum and nothing below them
changed. The full `ks` is read once more, for the certificate
(`_cut_error`, the third order on both spectra, and `_cut_error_second_order`, the third order on the kept states with the vertex dressed by the dropped ones). With `e_cut=None` nothing
is wrapped, and a cut above the spectrum is not wrapped either
(`tests/test_kondo_leading_log_cut.py`).

### 4.8d Kondo screening on a Wilson chain (`wilsonchain.py`, `kondoscreening.py`)

This is the NRG-MPS method of Stocker and Zilberberg, arXiv:2501.10746,
and it needs no new backend code. `wilsonchain.py` maps a band to a Wilson
chain, logarithmic discretization and then a Lanczos tridiagonalization in
double precision with full reorthogonalization, and `anderson_chain()`
builds a one- or two-level Anderson impurity on a
`Spinful_Fermionic_Chain`, storing its layout as `fc.impurity` and
`fc.channels`. The tridiagonalization reproduces Wilson's closed form for
the flat band to 1e-15 relative down to t_n ~ 1e-12, so the precision of
the coefficients is not what limits the chain length. `kondoscreening.py`
holds the diagnostics, through `KondoScreeningMixin` on both spinful
chains. Every quantity of the paper reduces to an expectation value: with
P^s = n_s(1-n_-s), P^up - P^dn = 2 Sz_imp gives M_imp = 4<Sz_imp^2> and
M_n = 4<Sz_imp Sz_n>, and the projected Schmidt coefficients are the
eigenvalues of the single-occupancy block of the impurity density matrix,
rho_ab = <c^dag_b c_a prod_{c != a,b}(1-n_c)>. So the diagnostics run on
every backend and on `mode="ED"`. On `"python"` and v3 in the site basis
every M_n comes from one sweep of the state (`correlator.sweep_vevs`).

What limits the method is the bond dimension. The exact free-fermion
ground state of a resonant level (U=0, 22 orbitals, Lambda=2, interleaved
up/down sites) needs a bond dimension of 150 to 300 for a discarded weight
of 1e-10, since every energy shell adds its own entanglement. At U=1,
tD=0.2, Lambda=2 and 23 bath sites on v3, maxm=40 gave a spin-symmetry
broken state (Schmidt coefficients 0.97 and 0.25, M_env != -M_imp, the
signature of an unscreened moment), maxm=80 gave M_imp to 2e-5 and the
Schmidt coefficients to 3e-3, maxm=120 the Schmidt coefficients to 4e-5.
The paper's own N=90 at D=100 is out of reach in this sense, but its
correlators converge once the chain reaches below T_K. Two identities are
worth knowing when reading results: M_env = -M_imp holds exactly in any
state with total Sz=0, and in a field M_n is not connected, so the bath's
own Zeeman polarization makes M_env positive. The field is a rigid shift
of the bath bands, eps_n -> eps_n +- B with the zero-field t_n, not a new
discretization of the shifted band. The chain length n per level must be
odd: with n even the ground state has an odd number of electrons (n+1 for
one level, 2n+1 for two, measured in ED), so it is degenerate and one
member of it looks unscreened, and `anderson_chain` warns. Tests are in
`tests/test_kondo_screening.py`.

**The real-space Kondo cloud** (`kondocloud.py`) is the DMRG study of
Holzner et al., PRB 80, 205114 (2009), arXiv:0906.2933, and also needs
no backend code. `anderson_lead(L, ...)` puts the dot on site 0 of a
uniform lead (the paper's eq. 2, coupling sqrt(Gamma t), L sites in
total) on `Spinful_Fermionic_Chain_Native` by default, since at L=40 and
equal maxm on `"python"` it gave a lower energy and a sum-rule error 16
times smaller than the interleaved class, at about twice the time.
`get_kondo_cloud` (on `KondoScreeningMixin`, so on both spinful chains and on
the mixed one, where a spin site can be the impurity: `local_moments`, whose
density matrix is `get_rdm` of that site)
returns <S_d.S_i>, Sigma(x) (eq. 3), xi_a(L) (eq. 5), the moment and
<n_d>; `kondo_temperature`/`kondo_length` are eq. 4. S_d.S_i is built as
Sz Sz + (S+ S- + S- S+)/2, with real coefficients, so the MPO stays real.
The paper writes the lead hopping up to site L but the total spin up to
L-1; we take L sites in total, which is what makes Sigma(L-1) = 0, the
singlet sum rule, exact (checked in ED to 1e-12, and warned about when it
fails). The paper holds N = L for every ed; at ed = -U/2 the unconstrained
ground state is already there, away from it `half_filling=True` sets the
Nf sector. On `"python"` that sector agreed with the unconstrained solve
to L = 30 here, and at L = 40 (native, maxm=64, 10 sweeps) it did not
converge: once it returned E = +47 against -50.01, once it raised that
the state left the sector. So a gate sweep on long leads waits for the v3
port. In a
field the paper's connected zz form is `connected=True`. What limits the
method on `"python"` is again the bond dimension, since a metallic lead
is entangled at every bond: at U=0 and L=8, maxm=100 left the far
correlations 5e-6 off Wick (maxm=256, exact there, gives 1e-8), and at
L=40, U/Gamma=2, xi_0.9 was 14 at maxm=64 and 15 at 80 and 100 (518 s
for maxm=100 and 16 sweeps on a loaded host). The physics check that fits:
xi_0.75 T_K = 1.61 and 1.60 at U/Gamma = 2 and 3, saturated at L = 40 and
60 (maxm=80), against 1.8 from the paper's own xi_0.75 = 29 at
U/Gamma = 5; xi_0.9 T_K = 4.8 at U/Gamma = 2 against the paper's 6.7, at
the edge of its Kondo regime. The two scaling
collapses of the paper are fits and are left to the user. Not
implemented: the SU(2)-symmetric DMRG the paper relies on for L = 500 at
m = 1500. Tests in `tests/test_kondo_cloud.py`.

At `T=` both calls (`get_kondo_cloud` and `get_kondo_screening`) read every
correlator by `vev(T=)`, which keeps one purified state per temperature, and
the singlet sum rule is not checked, since Sigma(L-1) is then
<S_d.S_tot>/<S_d.S_d>. The sweeps over a pure state (`correlator.sweep_vevs`)
are not used there.

### 4.8e Open and renormalized Wilson chains (`wilsonchain.py`)

This is Bruognolo et al., PRB 95, 121115(R) (2017), arXiv:1611.05291. We
found no open-source implementation to mirror, so it is written from the
paper and its supplement.
`open_wilson_chain()` builds the continued fraction of the bath correlator
with the paper's "version 2" windows, the slow window shrinking by Lambda
per site, and returns an `OpenWilsonChain` with the chain (`eps`, `tS`),
the own bath of every site (`tF`, `fast`), the last slow bath (`slow`) and
the static shifts (`dF`, `dS`); `renormalized(n, kind)` gives the C0, C1
and C2 chains of eq. 4. The continuum is represented by a fine star,
`bath_star()`, with `nsub` levels per factor Lambda, each at the harmonic
mean of its interval so that `int A/omega` is exact, and every step of the
continued fraction is then exact algebra on poles: the poles of Sigma_k
are the zeros of G_k, found by a vectorized bisection relative to the pole
on their left (so energies down to Lambda^-nint keep their relative
precision), with weights 1/|G_k'|. As a result the open chain gives the
star's correlator to 1e-11 at any complex frequency, and C2 gives
Re G_bath(0) of the continuum to 1e-10 at every length whenever the
spectrum vanishes at omega=0 (a bosonic omega^s bath, a pseudogap). The
coefficients themselves converge to the continuum ones as 1/nsub (about
1% at nsub=8, compared with nsub=16). With a finite density of states at
the Fermi level a pole of Sigma_k can sit at omega=0 (exactly at 0 on a
symmetric band), so the shifts there are principal values, regularized by
a Lorentzian of width 3 Dmax Lambda^-nint; C2 is then an approximation,
since Im Sigma(0) is not zero. The paper's finite-temperature NRG
averages (TW, GW) are left out: we use its GV scheme, the ground state of
a chain of length N_T, which is what DMRG gives. Its multilevel VMPS for
level flow diagrams and its optimized boson basis are not implemented.

The statistics do not enter the construction. `boson_bath_chain()` gives
the chain of Gamma = 2 alpha wc^(1-s) omega^s, `spin_boson_chain()` and
`oscillator_chain()` put the spin-boson model and the dissipative
oscillator on it as a `Bosonic_Chain`, with the spin as a two-level boson
site (sz = 2N-1, sx = A + A^dag); that is exact and gives the ED
cross-check. `anderson_chain`
takes `kind=` and builds the renormalized chains with sqrt(Lambda) per
site, so that site n has the energy D Lambda^-n/2 on every kind.
`star_levels`/`wilson_chain` accept a one-sided band (emin = 0), which is
the standard Wilson chain of a bosonic bath. On the dissipative
oscillator at alpha=0.1, s=0.4, Omega=1, Lambda=2 (exact chi = 2) the
standard chain gives 1.49 on 2 sites, 1.90 on 12 and saturates at 1.93,
C0 saturates at 1.54, C1 reaches 1.98 on 12 sites, and C2 gives 2 to
1e-10 at every length; DMRG on "python" on a C2 chain matches ED to 1e-8
and the exact value to 4e-6 (8 bosons per site). Tests are in
`tests/test_open_wilson_chain.py`.

### 4.8f A Kondo impurity on a superconductor (`ysr.py`)

`ysr.py` is the first part of `docs/superconducting_substrate_dIdV_plan.md`
(milestones S1 to S3), the composite-operator route of
`docs/kondo_higher_order_plan.md` with a BCS bath. The model is the one of
Zitko, Bodensiek and Pruschke, arXiv:1008.1734. The pairing of an s-wave
BCS band is the identity in the single-particle basis and the same for
both spins, so the Wilson map, one real orthogonal matrix for both spins,
leaves it as a uniform onsite pairing on every chain site; `wilson_chain`
is unchanged and `kondo_chain` adds the term. The Nambu Green function of
the first site agrees with the discretized BCS star to 1e-15, and a static
exchange field binds the classical YSR state at
Delta (1-a^2)/(1+a^2), a = pi rho J S/2, to 5e-4 of Delta at Lambda =
1.5, 2 and 3, once a field v0 on the chain is read as v0/A_Lambda in the
continuum (`ysr.lambda_factor`, Wilson's A_Lambda; without it the YSR
energy is off by 0.3% to 37%). The mesh has a smaller low-energy density
of states than the continuum, so the continuum J is J*A_Lambda on the
chain. The first version of this module had the factor inverted (J/A_Lambda
on the chain, an effective J/A_Lambda^2), which is what made its J=0.2
transition 25 times lower than the paper's; the measured T_K themselves
showed it, since against the nominal rho J their two-loop slope
d ln(T_K/sqrt(rho J))/d(1/rho J) is -1.35, and -1.01 against
rho J/A_Lambda^2. `star_levels`/`wilson_chain` take a twist `z` for z-averaging; z=0
is the old mesh.

The impurity is a native spinful site with a penalty Upen (N_0-1)^2. It
has no hopping, so its charge is conserved exactly and the penalty only
has to lift the empty and doubly occupied states. This choice, and not
`Mixed_Spin_Fermion_Chain`, is what gives the parity sectors: the native
class had Sz quantum numbers when it was made (the interleaved and the mixed
classes have them since 2026-12-24, §4.3a), and with one
electron on the impurity Sz=0 holds the even states of total parity (an
odd bath, which holds the bound quasiparticle of the screened singlet) and
Sz=1 (2*Sz units) the odd ones (an even bath, the free doublet). `subgap_energies` is then two sector solves, no
excited state. Two traps. At Delta=0 the Hamiltonian conserves N too and
an Sz-only solve stays at the N of its start (E=+2.87 instead of -1.70
on 21 sites), so it raises there. And a sector solve can stop in a
metastable state (the singlet plus a free quasiparticle): on a chain that
reaches well below Delta (`reaches_gap`) the two sectors differ by at
most Delta, and a larger difference warns. On a short chain there is no
such bound (ED gives 9.6 Delta at n=5), so the check is off there.
`nrestart` keeps the lowest of several random-start solves.

The physics check is the ratio Delta_c/T_K of the singlet-doublet
transition. Table I of arXiv:1008.1734 gives 3.7 for S=1/2 with Wilson's
T_K. That value is at J=0.2 (rho J=0.1) and Lambda=2, with T_K = 1.16e-5,
so Delta_c = 4.29e-5. It is a value at rho J=0.1, not a limit rho J -> 0.
We measure T_K on the same chain and the same twist z at Delta=0. It
comes from the local susceptibility chi = 2(E0 - E(B))/B^2 of a field B
S^z on the impurity only, in the sector Nf=n+1, Sz=0 (n odd, nsweeps=30),
as T_K = w/(4 chi) with w = 0.4128. The table uses a field B1 between
T_K/12 and T_K/9.5 (T_K/7 at rho J=0.08). Doubling the field gives the
same chi to 2.4e-3 or better. It is 8.3e-4 or better at rho J >= 0.125,
except 1.5e-3 at (0.2, z=0.5). At rho J = 0.08 to 0.1 the differences are
1.3e-3 to 2.4e-3. The one exception is rho J=0.08, z=0.75, where maxm=128
was not enough. There the two fields differed by 1.9e-2, and E(0) was
1.7e-9 above its maxm=160 value, which is twice the field signal. That
T_K is from maxm=160, where the two fields agree to 2.8e-4 (9.191e-7,
against 8.956e-7 at maxm=128). At rho J=0.1, z=0.75, maxm=160 moves T_K
by 1.5e-4 and keeps the 2.2e-3 field difference, so there the difference
is the field itself. At rho J=0.09, z=0.75, maxm=160 moves T_K by
-3.8e-3, and the field difference grows to 5.3e-3. So at rho J <= 0.09
the energy route has a floor of about 1e-11 in E0 - E(B), which is 0.4%
to 0.5% of chi. Delta_c is bisected in ln Delta on the sign of E_ysr =
E_odd - E_even (nsweeps=20), down to a bracket of 1.036 to 1.044, and
then interpolated linearly in ln Delta. A quadratic through the three
nearest points moves it by at most 1e-4 relative. The chain coupling is 2
rho J A_Lambda (D=1), with Lambda=4, maxm=128 and itensor_version=3. At
every Delta scanned the last hopping is below Delta/10. Runs on d22,
except the maxm=160 checks, which ran locally:

    rho J  n(Dc) n(TK)  Delta_c/T_K on one mesh            <Delta_c>  <T_K>      <ratio>
                        z=0    z=0.25  z=0.5   z=0.75
    0.08   30    33     4.283  4.391   4.337   4.319*     3.871e-6   8.93e-7    4.33
    0.09   28    29     4.322  4.349   4.386   4.374      1.687e-5   3.871e-6   4.36
    0.10   26    27     4.406  4.361   4.405   4.448      5.52e-5    1.253e-5   4.41
    0.125  22    25     4.558  4.573   4.510   4.502      4.80e-4    1.058e-4   4.54
    0.15   20    23     4.726  4.711   4.644   4.658      2.10e-3    4.487e-4   4.68
    0.20   20    21     5.031  4.970   5.027   5.059      1.426e-2   2.840e-3   5.02

(* T_K at maxm=160, see above. The averages are arithmetic over the four
twists. The average of the ratios and the ratio of the averages agree to
1e-3, and so do the geometric means.)

The twist moves Delta_c and T_K together. At rho J=0.1, Delta_c goes from
5.285e-5 (z=0) to 5.680e-5 (z=0.5) and T_K from 1.1995e-5 to 1.2896e-5,
both by 7%. The ratio stays between 4.36 and 4.45. You can think of the
twist as a small change of the effective coupling of the mesh, and both
scales follow it. On a single mesh the ratio differs by 1.5% to 2.5% from
one mesh to another, and the z=0 ratio is within 1.2% of the z average
(the worst case is rho J=0.08). The z=0 values reproduce the older table
at its relabelled rho J. At rho J=0.15 we get T_K = 4.30e-4 and Delta_c =
2.03e-3, against 4.27e-4 and 2.02e-3 there. At rho J=0.1 we get Delta_c =
5.285e-5 (z=0) and 5.680e-5 (z=0.5), against 5.29e-5 and 5.681e-5 in the
higher-spin table. So z-averaging raises Delta_c and T_K by 3% to 5% and
leaves the ratio about where it was.

At the paper's point, rho J=0.1, averaged over four meshes, T_K =
1.253e-5 is 8% above 1.16e-5. Delta_c = 5.52e-5 is 29% above 4.29e-5, and
the ratio is 4.41 against 3.7, 19% above. Most of the offset is in
Delta_c, and that part comes from the coarse Lambda=4 mesh. NRG at
Lambda=4 reproduces the rho J=0.1 Delta_c at z=0 and z=0.5 to 2e-4
relative, while NRG at Lambda=2 lands 3% to 5% above the table (see
"Higher spin" below). Averaging over z does not reduce the offset. We did
not separate the 8% in T_K into a part from the mesh and a part from
using the local susceptibility instead of Wilson's chi_imp. "Wilson's
Kondo temperature" below does: T_K(W)/T_K(loc) = 1.116 at rho J = 0.1,
the same on both meshes.

The ratio is not linear in rho J. The six z-averaged points curve upward,
so the extrapolation to rho J -> 0 depends on the fit. A straight line
through all six gives 3.83 (largest residual 0.033). A straight line
through rho J <= 0.15 gives 3.90 (0.019), and one through rho J <= 0.125
gives 3.95 (0.012). A parabola through all six gives 4.10 (0.009). At rho
J = 0.08 and 0.09 the ratio is 4.33 and 4.36, so it flattens. There the
spread between meshes, 1.5% to 2.5%, is larger than the step between
neighbouring points, 0.6% to 1.1%, so these data do not fix the limit; it
is 3.8 to 4.1 by these fits. The earlier 3.74 was a straight line through
rho J = 0.094 to 0.187 at z=0, and a straight line through the four
points 0.10 to 0.20 here gives 3.77. The curvature at lower rho J pulls
that intercept down. So the clean statement is the one at rho J = 0.1:
4.41 against 3.7, with the difference mostly in Delta_c. The O(rho J)
slope is expected in any case, since the local susceptibility is not
Wilson's chi_imp. The two differ at that order. "Wilson's Kondo
temperature" below computes chi_imp: with it the ratio is 3.94 at every
rho J from 0.09 to 0.2, so the slope and the curvature of the ratio come
from the definition of T_K.

Convergence at rho J=0.1, z=0, Delta=5.1096e-5. maxm=192 moves
E_ysr/Delta from 0.0116342 to 0.0116354, a shift of 4e-6 in ln Delta_c,
and n=30 instead of 26 changes it by 2e-10. T_K is 1.19949e-5 at n=27,
1.19896e-5 at n=31 and 1.19956e-5 at maxm=192. Every scan is monotonic in
ln Delta, every point reaches below the gap, and no solve warned. On d22,
one Delta point (two sectors) took 17 to 78 s for n=20 to 30, and one T_K
solve took 47 to 95 s for n=21 to 33, on one core.

Precision is set by the dynamic range. At Lambda=2, J=0.2 and Delta=4e-5
on 38 sites, maxm=64 and maxm=128 differed by 9e-5 in E_odd, twice
Delta, and the two lengths 30 and 38 gave opposite signs. At Lambda=4 on
20 sites maxm=64, 128 and 200 give E_odd-E_even to 5e-7 and 2e-10. So
Lambda=4 is the working choice, with J*A_Lambda.

`get_stm_spectrum` sums the correlators (X, X^dag) at w and (X^dag, X) at
-w over the tip spin; the hole part is evaluated on the increasing grid
-es[::-1]. TASK and CVM agree with ED to 2e-12 to 4e-12 on a 4-site chain
on "python" and v3; KPM is off by 0.16 there (Jackson line shape), and
TASK is 1 to 2 s against 40 to 230 s for CVM, so TASK is the default. The
sum rule is sum_sigma <{X_sigma, X_sigma^dag}> = 3/8 - <S.s_1> at U=0, not
a constant. On the free-doublet side at B=0 any member of the doublet
gives the same spin-summed spectrum. `tip_convolution` is the
superconducting tip at T=0 at lowest order in the tip coupling, so
Andreev processes are out. Since 2026-12-23 the BCS edge of the tip is
integrated exactly on each cell (`_tip_primitives`), with the sample
spectrum interpolated by a cubic spline inside the cell, or by a straight
line where the spline undershoots next to a hard gap. dI/dV is the mean
over one step of the grid. The test is
`tests/test_audit_2026_12_23_nrgside.py::test_tip_convolution_is_the_integral_over_the_bcs_edge`.

#### Higher spin and anisotropy

A spin S > 1/2 is held as 2S native spinful sites, sites 0 to 2S-1, with the bath starting at site 2S. Each site holds one electron through Upen (N_a-1)^2. The sites are bound by a ferromagnetic Hund coupling -JH sum_{a<b} s_a.s_b = -(JH/2)(S_imp^2 - 3S/2). Upen and JH default to 2(D+|J|+|B|+2S|Dz|). The Dz term is skipped at Dz=0, so S=1/2 keeps its old value exactly. The reason for this layout is that Mixed_Spin_Fermion_Chain has no Sz sectors on DMRG. J S_imp.s_0, Dz (S_imp^z)^2 and B S_imp^z are functions of the vector S_imp and commute with S_imp^2. So the spin-S multiplet is an exactly decoupled block, and JH only has to put it lowest (JH S is the gap to S-1). In every solved state, on ED, python and v3, on short chains and on 26-site chains at z=0 and z=0.5, <S_imp^2> = S(S+1) to 1e-14. The S=1/2 path is bit-identical: the Hamiltonian and the tunneling operators match the old module term by term, and tests/test_ysr.py passes unchanged. `fc.impurity` is now a list (`[0]` for S=1/2), the convention of anderson_chain and kondocloud, and kondoscreening already reads it. `tunneling_operators` and `get_stm_spectrum` default to the total spin of `fc.impurity` and to `fc.channels[0][0]`.

The parity bookkeeping changes with S. The impurity carries 2S electrons, so the bath parity is (2Sz - 2S) mod 2. For S=1/2 this means that Sz=0 holds the even states of total parity (an odd bath, which holds the bound quasiparticle, the screened singlet) and Sz=1 the odd ones (an even bath, the free doublet). For integer S the free spin (bath even) sits at even 2Sz and the underscreened S-1/2 state at odd 2Sz, the opposite of S=1/2. `subgap_energies` therefore returns E_free and E_screened (bath even and bath odd), with E_ysr = E_free - E_screened (> 0 screened), which is the old E_odd - E_even for S=1/2. E_even and E_odd stay the literal total-parity minima. With Dz or B nonzero, every 2Sz up to 2S+1 is solved (both signs with B), since the lowest state of a parity can sit at any |Sz| up to S+1/2. The quasiparticle-gap warning compares only the two parity minima, since Dz splits the sectors of one parity by more than Delta.

There is a trap on itensor_version=3. No term of H changes the charge of an impurity site, not even one factor across a bond. So neither the Davidson space nor White's noise term can leave the impurity charges of the starting state. v3's in-sector start is a sum of shuffled copies of one product plan, and `sector_state_plan` prefers state 1 (Emp), so it can leave an impurity site empty. On S=3/2, n=4, sectors 2Sz=0 to 3 came out at <S^2> = 2 and about 5.3 above ED, unchanged for noise 1e-7 to 1e-2 and for 15 or 40 sweeps. S=1/2 and S=1 escaped only by luck of the plan. `_seed_impurity_charge` (v3 only, S > 1/2) first solves with a weak hopping t = 0.1 `fc.band_scale` (the half bandwidth the builder records) between the impurity sites and the first bath site, at maxm 16 and 4 sweeps, and the real solve starts from that state. `_check_impurity_charge` raises once a solved state has weight above 1e-6 outside one electron per impurity site. A cleaner fix belongs in C++: `sector_mps` could randomize the occupation plan or take one from Python.

The checks. ED against DMRG (python and v3, n=4, J=0.6, Delta=0.1) gives every sector energy to 2.4e-12 for S=1 (Dz=0.05) and S=3/2 (Dz=-0.04), and to 1e-8 for S=2 (n=2) in the tests. The STM spectrum with TASK agrees with ED CVM to 3e-11 for S=1, and to 4e-7 for S=3/2 (maxm=60 on 7 sites, slightly truncated). At J=0 the sector differences are exactly the Dz (Sz^2) differences, to 1e-12. Delta_c was found on 26 sites at Lambda=4, chain J = 0.2*A_Lambda (rho J = 0.1, the paper's J=0.2), nsweeps=20, interpolated in log Delta between the two points where E_ysr changes sign:

    S     z=0 (maxm 128)  z=0.5          ratio z=0  ratio z=0.5  ratio averaged  Table I
    1/2   5.29e-5         5.681e-5 (128) 1          1            1               1
    1     8.22e-5         8.990e-5 (192) 1.554      1.583        1.569           1.595
    3/2   1.473e-4        1.510e-4 (192) 2.787      2.658        2.720           2.784
    2     2.736e-4        3.026e-4 (192) 5.177      5.327        5.254           5.351

The ratio is averaged as the sum of Delta_c over the two meshes. The ratio is the clean comparison. In arXiv:1008.1734, H_imp = sum_i J_i S_imp.s_i + D S_imp,z^2 + g mu_B B S_imp,z, with the full spin-S operator and J = 0.2 for all S, so T_K = 1.16e-5 is the same for every S. One mesh moves the ratio by up to 5% (S=3/2), so a single-z value agrees with the table only by chance. The z-averaged ratios are 1.6% to 2.3% below the table, which is inside the paper's 'accurate within few percent'. The absolute Delta_c, averaged over z, is 1.25 to 1.28 times 1.16e-5 times the table for every S. So z-averaging does not remove the offset, and it is mostly the Lambda=4 mesh. An independent NRG check by the reviewer, at Lambda=2, n=44, keep 1000 (checked at 1800), puts every Delta_c 3% to 5% above the table (4.493e-5, 7.089e-5, 1.2341e-4, 2.3885e-4), with ratios 1.578, 2.747, 5.316. That NRG reproduces the DMRG Delta_c above to 2e-4 relative at Lambda=4, at both z. DMRG at Lambda=2 was not converged at maxm=128 (see the precision paragraph above), so the Lambda=2 numbers are NRG only.

Convergence is read off the multiplet partners, which are degenerate at Dz=B=0. At z=0 and maxm=128 they are split by 5e-5 to 1e-4 of Delta for S=1 (with 2Sz=0 always the higher), and by 2e-4 to 4e-4 of Delta for S=3/2 and 2. For S=1, maxm=192 moves E_ysr/Delta by 3e-5 and Delta_c not at all, while at maxm=64 the partners are split by 0.009 Delta. At z=0.5 the spin 3/2 at maxm=128 is not converged: its partners are split by 5e-3 to 1.1e-2 of Delta. At maxm=192 the split is 1.4e-4 to 1.7e-4 of Delta, E_ysr moves by 1.4e-3 Delta and Delta_c by 0.8% (1.498e-4 to 1.510e-4). So every z=0.5 point for S >= 1 uses maxm=192.

The anisotropy check. At Delta = 1.07e-4, on the free side, the S=1 triplet has <(S^z)^2> = 0.861 (M=1) and 0.277 (M=0), against 0.867 and 0.266 in eq. 2 of the paper. The trace rule gives 2.000, and the screened doublet has 2/3, the Wigner-Eckart value, to 1e-7 at maxm=192. A Dz scan at Delta = 7e-5 (screened at Dz=0) gives the ground state Sz=+-1 for Dz <= -0.5 Delta, Sz=+-1/2 at -0.2 Delta (E_ysr = +0.002 Delta) and Sz=0 for Dz >= 0.2 Delta, as in Fig. 2 of the paper. The free splitting moves at 0.532 Dz, against the Hellmann-Feynman value 0.533. In the screened state at Dz = -0.2 Delta the two YSR excitations split by 0.53|Dz|.

Cost per point on d22 (v3, one core, n=26, nsweeps=20). With the host at load 3 to 5: S=1/2 two sectors at maxm=128 take 49 s; S=1 three sectors at maxm=192 take 103 to 105 s; S=3/2 four sectors take 107 to 109 s at maxm=128 and 134 to 135 s at maxm=192; S=2 four sectors at maxm=192 take 130 to 131 s. With other users holding the host at load 11 to 15 the same points took 1.3 to 1.5 times as long. The tests are in tests/test_ysr_spin.py and the example in examples/kondo/ysr_high_spin_anisotropy.

#### Warm-started scans (`ysrtk/subgapscan.py`)

Before this module, a scan over Delta or Dz, and the bisection of Delta_c, called `subgap_energies` at every point. Each call made a deepcopy, solved every sector from a fresh start with the full nsweeps, and on v3 for S > 1/2 ran the seed solve again. `subgap_scan` and `find_transition` instead keep one chain per 2Sz sector for the whole scan. They set H(Delta, Dz) = H0 + Delta P + Dz Q, with Upen and JH fixed at the kondo_chain default for the largest |Dz| of the scan. Each point starts from the states of its neighbour through `set_initial_wf_guess`. On v3, `set_hamiltonian(restart=False)` alone also gives a warm start: on 14 sites one warm sweep is 1e-11 from a full solve, against 3.4 for one cold sweep. On "python" it does not, because pyitensor drops its state when the terms change, so the code takes the explicit route on every backend. A warm state keeps one electron on every impurity site, so the seed is needed only at the first point, and `_check_impurity_charge` still runs at every point. A solve must not be followed by a change of nsweeps: the stored state then no longer answers for the chain's parameters, and `get_gs()` or `vev()` solve again with the full sweep count.

The number of warm sweeps sets the cost. Both backends take the bond dimension of the present state as the floor of the sweep schedule (`Chain::gs_energy` in `mpscpp3/chain_session.h` and `gs_energy` in `pyitensor/chain.py`, `floor_dim` into `make_sweeps_ramped`). A cold start spends half of its sweeps at a bond dimension growing from 10, and these sweeps are cheap. A warm start sweeps at maxm from the first sweep, so nsweeps warm sweeps cost 1.5 times a cold solve. The default is therefore nsweeps_warm = min(nsweeps, max(8, nsweeps//3)) on every backend, returned as `r["nsweeps_warm"]`. The floor of 8 comes from "python". On 4 sites (J=0.6, Lambda=4, maxm=64, nsweeps=15) the S=1 Delta scan at Dz=0.05 is 4.4e-5 off ED with a wrong Sz_ground at 4 warm sweeps, 6.8e-9 off at 6 and 3.6e-11 at 8; the Dz scan is 3.5e-9 off at 6 and 7e-14 at 8. v3 is at 3e-13 in all these cases from 4 sweeps on. "python" mixes no noise into a warm start. v3 does: a state already at maxm takes `make_sweeps`, with the chain's noise of 1e-7 on the first half of the sweeps.

The checks. On 4 sites, every warm sector energy at the default equals ED to 3e-13 on v3 and 4e-11 on "python", and the cold `subgap_energies` to the same precision. This holds for the Delta scans at S=1/2 and at S=1 with Dz=0.05, and for the Dz scan from -0.1 to 0.1 at S=1. On 26 sites (v3, rho J=0.1, z=0, maxm=128, nsweeps=20), nsweeps_warm = 20, 8, 6 and 3 all reproduce the cold sector energies to 1e-12 for Delta from 4.6e-5 to 5.7e-5. `find_transition` from [4e-5, 7e-5] at 6 warm sweeps visits 6 points and gives Delta_c = 5.285318e-5 at z=0 and 5.680299e-5 at z=0.5. Cold solves of the final bracket ends give the same Delta_c (warm_cold 6e-15 and 4e-12). For S=1 at maxm=192 the free partners 2Sz=0 and 2Sz=2 split by 7e-7 to 1.3e-6 of Delta, cold and warm alike. The quasiparticle gap of the warning is computed on the mesh of the chain, and with mesh="zp" it equals `kondo_chain(mesh="zp").qp_gap`. A large jump at a small nsweeps_warm is caught only by `cold_every`. On 14 sites at 2 warm sweeps, Delta from 0.1 back to 0.001 gave E_ysr/Delta = 0.94 to 1.00 against 0.859 cold. A descending scan in steps of sqrt(10) at 2 sweeps left 1.4e-3 at Delta = 0.0032. `cold_every=1` warned at both points in both scans.

Cost on d22, v3, one core, against the cold protocol in the same job. S=1/2, n=26, maxm=128, load 9 to 14: cold 58 to 73 s per point, warm 27 to 40 s at nsweeps_warm=8 (1.8x), 29 to 31 s at 6 and 15 to 16 s at 3. At nsweeps_warm = nsweeps = 20 a warm point costs 84 to 98 s against 57 to 63 s cold. S=1, n=26, maxm=192, three sectors: cold 102 to 126 s at load 7.6 to 10.4, warm 52 to 58 s at 8 (2.0x, load 5) and 32 to 35 s at 5 (load 4.4, so part of that ratio is the load). The 7-point Dz scan of examples/kondo/ysr_high_spin_anisotropy (n=10, maxm=32) takes 68 s cold and 29 s warm at 4 sweeps, at load 5. At the default of 8, the gain is therefore about 2x per warm point on 26 sites. The first point of every scan is solved cold and costs the same as before. Tests are in tests/test_ysr_scan.py, and the example is examples/kondo/ysr_transition_scan.

`nsweeps_warm="auto"` is an opt-in adaptive stop. Each sector is swept in blocks of `WARM_BLOCK` = 2 sweeps, one `gs_energy` call per block after `set_initial_wf_guess(get_gs())` (a call without the guess returns the stored answer and sweeps nothing), with at least two blocks and at most nsweeps sweeps, and it stops once the energy moves by less than `warm_tol` (1e-6 |Delta|) between two blocks. `r["nsweeps_warm"]` is then a list with the largest sweeps over the sectors of each point (None for the cold first point), and `points[i]["sweeps"]` and `points[i]["blocks"]` hold the per-sector sweeps and block energies. On the three scans of `test_ysr_scan.py` (4 sites, cold_every=1, two repeats) v3 used 4 sweeps at every point against 8, with ED to 3.2e-13 and cold to 6e-15 as the fixed default, in half the warm time. "python" used 4 to 8 sweeps and gave ED to 3.3e-12, against 3.2e-13 at the fixed default, in 0.67 to 0.83 of the time; there the 2Sz=0 energy moved by up to 1.4e-4 between the first two blocks. The stop is a difference between blocks, not an error bound, and it was not measured on the 26-site chain that set the fixed default, so the default stays min(nsweeps, max(8, nsweeps//3)). The experiment that would reopen it is the 26-site protocol above with cold_every=1, sweeps and time per point against the fixed 8. `warm_sweeps(nsweeps, True)` now raises instead of returning 1.

#### z-averaged spectrum above the gap (`ysrtk/zaverage.py`)

The question is how to turn the comb of poles that one Wilson chain gives above the gap into the continuum of dI/dV. Following NRG, `zaverage_stm_spectrum` builds one `kondo_chain` per twist z = k/nz. It solves each chain by DMRG and reads the discrete poles from `taskdmrg.get_poles` for the pairs (X, X^dag) at +omega and (X^dag, X) at -omega (`stm_poles`). Then it broadens every pole with the log-Gaussian of Weichselbaum and von Delft, K = exp(-(ln(x/x')/b - b/4)^2)/(b x sqrt(pi)), and averages. The kernel is written from the paper; NRG Ljubljana is GPL-3 and is not copied. Below omega0 it blends into a Gaussian reflected at x=0, with the crossover read at the pole, so every pole keeps its weight to 1e-7.

The gap edge is a change of variables. A pole at |w| > |Delta| is broadened in xi = sqrt(w^2 - Delta^2) and mapped back with |w|/xi. Every Bogoliubov level of the pairing chain is sqrt(e_k^2 + Delta^2), so the kernel then acts on the log mesh it was made for, and no weight leaks into the gap. The obvious alternative, a log-Gaussian in w - Delta, was measured and is 2e4 times worse (8e-2 against 4e-6 at nz=4, b=0.4). Poles with |w| <= |Delta| stay out of the kernel. They are returned per z and added as Lorentzians of half-width `delta_sub`. The sign of Delta is a gauge: `broaden_poles` uses |gap|, and both signs give the same E0 (-1.6321847019), the same subgap poles and the same curve on 5 sites.

The default omega0 is one helper, `_default_omega0`, used by both `bdg_chain_dos` and `zaverage_stm_spectrum`. It is the last hopping of the chain, its energy resolution, capped at Delta != 0 by the smallest xi of the continuum poles. With this cap no continuum pole takes the Gaussian part, the xi density vanishes at xi = 0, and the curve goes to zero at the edge. The earlier default, |t_last| alone, broke on a short chain. There the lowest continuum xi can be below t_last (xi = 0.038 against omega0 = 0.078 on 5 sites at Delta = 0.05), the xi density is then finite at xi = 0, and the map imposes a 1/sqrt(w - Delta) divergence. A grid point within roundoff of Delta then gave 5e5. An explicit larger omega0 still does this, and the docstring says so. On 20 sites the cap moves omega0 from 2.4e-6 to 6.7e-6 down to 2.0e-6 to 5.8e-6, and the curve for xi in [1e-4, 1e-2] is unchanged to 0. So the measurements below stand.

A chain that does not reach below |Delta| (last hopping above |Delta|/10) has no clean subgap window. On 5 sites at J=0.6, z=0.25, E_ysr = 1.1186 Delta, while the lowest bath quasiparticle is at 1.0000 Delta because the odd chain has a zero mode. So classifying against qp_gap does not help. `zaverage_stm_spectrum` warns instead, and returns info["reaches_gap"] (computed with |Delta|, since kondo_chain's fc.reaches_gap was False for Delta < 0 until it took |Delta| too) and info["qp_gap"]. The warning is silent in a plain script, because `algebra/kpmextrapolate.py` installs a global ignore filter at import, so read the info keys. `stm_poles` and `zaverage_stm_spectrum` raise ValueError when `U != 0` comes together with `operators`, since U only builds the default vertices.

Normalization: the z-averaged first-site density of states of the mean-energy mesh is rho/A_Lambda in the bulk, the same A_Lambda as the coupling. So the result is multiplied by A_Lambda (`continuum_norm`). After the scaling each side carries A_Lambda/2 = 0.578 (Lambda=4) against 0.5. Measured on the BdG chain (n=20, nz=1 and 4), this is 0.532 up to xi=1, 0.5775 up to 2 and 0.5776 up to 100. The bulk is right, and the whole excess sits within a factor Lambda of D and above D: this is the band-edge artefact of the top interval [D Lambda^-z, D] (Zitko and Pruschke, arXiv:0810.4765).

Calibration on the BdG chain (Lambda=4, n=20, Delta=1e-3), maximum relative error against the BCS density for xi in [1e-4, 1e-2]: 0.32 (nz=1, b=0.6), 1.2e-2 (nz=1, b=1.0), 1.2e-3 (nz=2, b=0.6), 3.9e-6 (nz=4, b=0.4), 4.9e-9 (nz=8, b=0.3). Hence the defaults nz=4, b=0.4. The log-Gaussian is biased by exp(p(p+1)b^2/4) where the xi density goes as xi^p. That bias is zero for BCS (p=0), but a bound state makes the density vanish as sqrt(w-Delta) (p=2). On a classical spin against the Shiba formula the edge value is high by 1.270, 1.144, 1.034 and 1.015 at b = 0.4, 0.3, 0.15 and 0.1, which is the predicted exp(3b^2/2). Above 1.4 Delta it agrees to 3e-3.

The TASK side is limited by Krylov resolution, not by maxm. At J=0 the TASK poles match the BdG poles to 5e-12 on 6 sites (python and v3). On 20 sites (maxm=128) E0 matches the BdG ground energy to 1e-11, but nkry=100 merges the levels within 1e-6 Delta of the edge: the density for xi in [Delta/10, Delta] is then off by 79%. It is off by 3.8e-4 at nkry=300, and by 2.2e-2 at nkry=100 with cutoff=1e-20 and maxm=256, at 10 times the cost. maxm=256 alone changes nothing.

With rho J=0.15, Delta=1e-3 (singlet) and 4e-3 (doublet), on 20 sites at maxm=128 and nkry=300, the runs give:
- The subgap pole equals |E_odd - E_even| of `subgap_energies` to at most 8.7e-8 absolute (1e-4 relative) on every z.
- Electron and hole subgap weights are equal at U=0.
- missing_weight is at most 1.2e-15.
- E_ysr/Delta ranges from 0.249 to 0.277 over the four z on the singlet side, and from -0.185 to -0.205 on the doublet side.
- nkry=600 leaves one mesh unchanged from 1.3 Delta up and changes it below 1.2 Delta.

On the 10-site chain of the example (rho J=0.2, Delta=0.01, z=0) E_ysr/Delta is 0.11177, against 0.11180 at 14 and 18 sites. So the subgap energy is converged in n there, while the continuum is not: the lowest bath quasiparticle sits at 1.02 to 1.16 Delta.

In the normal state (n=21, nkry=300) the lowest pole of each mesh is at 4e-5 to 6e-5, about T_K/10. The Kondo resonance below about T_K/3 is not resolved, so the unitary value 2/(pi^2 rho J^2) = 4.50 is not tested. nkry=600 on one z reaches 9e-6 at 2.3 times the cost.

An unconverged unrestricted solve can mix the two parities. That shows up as an elastic weight <X^dag><X>, which must vanish for a parity-changing vertex: 5.5e-6 at maxm=48, nsweeps=15 on 10 sites. `stm_poles` drops the elastic term and warns, silently in a script for the reason above, and info["elastic"] carries it.

Cost per z on a shared workstation (load 9 to 18 on 16 cores), 20 sites, maxm=128: GS 32 to 63 s, four TASK correlators 402 to 762 s at nkry=300 (997 s at 600), two sector solves 26 to 46 s. Since 2026-12-23, at U = 0, `ysr.stm_twins` runs two of the four on the free doublet and one on a converged screened singlet. Tests are in `tests/test_ysr_zaverage.py`.

#### The representative-energy mesh (`wilsonchain.py`, `mesh="zp"`)

`star_levels`/`wilson_chain` and `kondo_chain` take `mesh="mean"` (the default, unchanged) or `mesh="zp"`, the representative energies of Zitko and Pruschke, PRB 79, 085106, arXiv:0810.4765. The cut points and the weights stay the same. For the flat band every interval below the top sits at its logarithmic mean, the energy of Campo and Oliveira. The top one, [Lambda^-Z, 1], sits at (1-Lambda^-Z)/ln(Lambda) + 1 - Z, with Z = z for z > 0 and Z = 1 for z = 0 (eq. 36). NRG Ljubljana's nrginit has the same closed form. |dE/dz| equals the weight of each interval to 4e-10 by finite differences, which is eq. 35. A general dos (since 2026-12-19) takes the integral form of that differential equation (appendix B; Zitko, CPC 180, 1271), as the adapt tool of NRG Ljubljana computes it: W(E(x)) = int_x^{x+1} W(eps(x')) dx', W the integral of rho from 0, interval k of twist Z at x = k + 1 + Z. By parts the level of [a, b] solves int_a^E rho = (1/ln Lambda) int_a^b rho ln(b/u) du, plus (1 - Z) times the weight for the top interval, one quadrature and one root per interval (`wilsonchain._zp_level_dos`). A flat dos gives the closed form to 1e-12, and rho(E_k)|dE_k/dz| = w_k to 1e-6 by central differences on a semicircle and on a tilted density of an asymmetric band, where the mean mesh is off by more than 0.1 at the top (`tests/test_wilsonchain_zp_dos.py`). `sharedbath.py` takes a w-dependent nonlocal ratio on this mesh too: the free dimer on the shared metal is 2e-4 of the peak off the continuum at Lambda = 2, against 1.9e-2 on the mean mesh at Lambda = 2 and 6e-3 at 1.5 (`tests/test_shared_bath_nrg.py`). An interval of negative weight raises on both meshes, and a jump of the dos inside an interval (a hard gap) leaves the condition about 7e-3 off there, with IntegrationWarnings; the gap of a superconductor goes on the chain as a pairing. A second reader (Opus) checked the reduction against NRG Ljubljana's integral form taken literally (1e-14) and the condition on deep meshes, bosonic baths and integrable singularities (1e-8 or better). The remainder [0, Lambda^-nint] keeps its level at the mean on both meshes. The default is byte-identical: 256 arrays (Lambda = 1.5, 2, 3, 4, z = 0 to 0.75, n = 1 to 40, an asymmetric band, a non-flat dos) are np.array_equal before and after, and t matches `flat_band_hoppings` to 8.9e-16. The logarithmic mean of [x/Lambda, x] is its mean divided by A_Lambda. So at z=0, the remainder aside, the zp chain is exactly the mean chain with every energy divided by A_Lambda, and `kondo_chain(mesh="zp", J)` at z=0 is `kondo_chain(J*A_Lambda)` in units shrunk by A_Lambda. The two meshes differ only for z > 0, through the top interval. `kondo_chain` stores `fc.mesh`, `fc.dos_factor` (A_Lambda on mean, 1 on zp, the factor the caller applies to J), `fc.J_chain` and `fc.t_last` (|t_{n-1}|, D for n=1).

`ysrtk/zaverage.py` reads both: `zaverage_stm_spectrum` multiplies by `fc.dos_factor` and takes `fc.t_last` for omega0 and for reaches_gap, and `bdg_chain_dos` takes `mesh=`. Before that, `zaverage_stm_spectrum(..., mesh="zp")` ran with no error and was A_Lambda = 1.155 too large at Lambda = 4 (1.1552 on every continuum point, 6 sites, nz=1). Now the J=0 spectrum of the first bath site through TASK equals `bdg_chain_dos` of the same mesh to 3e-10 on both meshes (`tests/test_ysr_mesh.py::test_zaverage_spectrum_takes_the_factor_of_the_mesh`).

What it fixes. The classical YSR energy (80 sites, Delta = 1e-3, JS = 0.3, 0.6, 1.0) with the bare field on zp is within 6e-4 Delta at Lambda = 1.5 and 2, and within 9.0e-4 at Lambda = 3 at z = 0 and 0.5. At the same continuum coupling (v0 bare on zp, v0 A_Lambda on mean) both meshes miss by the same amount per twist. Over 8 twists at Lambda = 4, JS = 1.0, the worst miss is 3.34e-3 Delta on mean and 3.33e-3 on zp, and the 8-twist averages are +3.2e-4 and +5.8e-4. At Lambda = 3 the worst is 8.4e-4 and 1.04e-3. This is the resolution of one coarse mesh, not chain truncation, and the twist average removes it. So the YSR energy does not tell the two meshes apart. What changes is the band edge of the BdG chain (n=20, Lambda=4, Delta=1e-3). The weight per side is 0.50000 on zp with no factor, against 0.57762 on the mean mesh after A_Lambda, at nz = 4, 16 and 64. The broadened density per spin at xi = 0.01, 0.1, 0.5, 0.7, 0.9, 1, 2 is:

    nz=4,  b=0.4   zp   0.5025 0.5000 0.5049 0.4375 0.2917 0.2172 0.0022
                   mean 0.5025 0.5000 0.6561 0.6480 0.3616 0.2358 0.0008
    nz=16, b=0.15  zp   0.5025 0.5000 0.5013 0.4998 0.4127 0.2386 0.0000
                   mean 0.5025 0.5000 0.5281 1.0842 0.2586 0.0823 0.0000
    nz=64, b=0.05  zp   0.5025 0.5000 0.5000 0.5000 0.4992 0.2463 0.0000
                   mean 0.5025 0.5000 0.5000 1.2723 0.2121 0.0245 0.0000

The 0.5025 at xi = 0.01 is the BCS value 0.5|w|/xi. So the mean mesh piles its top levels up at about 0.7 D, while zp stays flat up to the band edge. Near D the curve is set by the kernel: at nz=4, b=0.4 both meshes are smeared over a factor of about 1.5 around D. For xi in [1e-4, 1e-2] both meshes give 0.5 bcs_dos to 1.55e-5, a few 1e-6 relative.

Delta_c and T_K on the new mesh. rho J = 0.1, Lambda = 4, chain J = 0.2 bare on zp (0.2 A_Lambda on the mean mesh), v3, maxm = 128. Delta_c is on 26 sites, with nsweeps 20, a bracket below 1.04 and linear interpolation in ln Delta; the quadratic moves it by at most 3.2e-5 relative. T_K is on 27 sites, with Nf=28, Sz=0, nsweeps 30 and B = 1.2e-6. The fields 1.2e-6 and 2.4e-6 agree to 1.1e-3, 1.1e-3, 3.0e-3 and 1.4e-3 at the four twists. Every point reaches below the gap, every scan is monotonic, and no solve warned. The mean-mesh column is the table above (same n, maxm, fields).

           Delta_c (1e-5)     T_K (1e-5)        Delta_c/T_K
    z      mean    zp         mean    zp        mean    zp
    0      5.285   4.575      1.1995  1.0384    4.406   4.406
    0.25   5.471   4.348      1.2546  0.9968    4.361   4.362
    0.5    5.680   4.082      1.2896  0.9296    4.405   4.391
    0.75   5.649   4.042      1.2700  0.9104    4.448   4.439
    avg    5.521   4.262      1.2534  0.9688    4.405   4.400

The z=0 row is an identity check, not a test. There Delta_c is 4.575062e-5 against 5.285318e-5/A_Lambda = 4.575058e-5, and T_K is 1.038394e-5 against 1.038303e-5. The 8.8e-5 in T_K is the field, since 1.2e-6 on zp is 1.39e-6 on the mean mesh. The evidence is the rows z = 0.25, 0.5 and 0.75. There the ratio differs from the mean mesh by +0.001, -0.014 and -0.009. That is within the run-to-run noise of the susceptibility route. An independent rerun at z = 0.5 with the same parameters gave E(B=0) 1.6e-11 lower, which at E0 - E(B) = 8.0e-9 moves T_K by 0.19% (9.2965e-6 to 9.2787e-6) and the ratio from 4.391 to 4.400. The same rerun gave Delta_c 1.4e-4 higher. So the ratio is the same on both meshes within about 0.2% per T_K solve, and the 4.4 against the table's 3.7 does not come from the mesh. The absolute scales do depend on the mesh. The twist moves the zp scales the other way and further: 4.04 to 4.58 (13%), against 5.29 to 5.68 (7%). This is by construction, since E_1 sweeps the whole top interval as z runs from 0 to 1. The four-twist averages move by the same factor, 0.772 for Delta_c and 0.773 for T_K. On zp the averaged Delta_c, 4.262e-5, lands 0.7% below the table's 4.29e-5, while T_K, 9.69e-6, lands 16.5% below the paper's 1.16e-5. On the mean mesh the same numbers are 30% and 8% above. Both absolute scales shift by 23% between two meshes that are both right at low energy, so these are Lambda=4 numbers, not converged ones. Taken at face value, the zp numbers put the offset of the ratio in T_K rather than in Delta_c. The first suspect is the definition: the local susceptibility with w = 0.4128 is not Wilson's chi_imp, and the two differ at O(rho J). chi_imp was not computed, and neither was a Lambda = 2 run on zp.

Checks. maxm = 192 at z=0.5, Delta = 4.0143e-5 moves E_ysr/Delta from 5.3501e-3 to 5.3635e-3, about 4e-5 in ln Delta_c. At z=0.5 a third field, B = 0.6e-6, gives T_K = 9.243e-6, 5.8e-3 below the B = 1.2e-6 value. At that field E0 - E(B) = 2e-9, so the 1.6e-11 run-to-run noise of E0 is about 1% of it. The smaller field is noise-limited and was not used. One Delta point took 48 to 92 s and one T_K solve 74 to 110 s on d22.

Riders. `bcs_dos` at gamma=0 is now exact: zero for |e| <= |Delta|, |e|/sqrt(e^2-Delta^2) outside, equal to the old 1e-14j form to 1e-9 relative, and 1 at Delta=0. The edge |e| = |Delta| itself gives 0, where the old form gave about 1e5; no caller reaches it. `get_stm_spectrum` with TASK at J_chain = 0 warns (RuntimeWarning, naming mode="ED" and zaverage.bdg_chain_dos). At J=0 the ground state is a product of the impurity and the bath, and the one-site tangent space misses the part of X|GS> that flips the impurity spin and adds a bath electron at once. Measured on kondo_chain(4), Delta=0.1: TASK keeps 1/3 of the ED weight at U=0 (exactly the S^z channel) and 0.405 at U=0.3, the same on python and v3. It is not zero, and not missing_weight=1.

#### Wilson's Kondo temperature (`nrgthermo.py`)

`nrgthermo.kondo_nrg` is a thermodynamic NRG on exactly the chain of `ysr.kondo_chain` at Delta=0, with the impurity a bare doublet; `kondo_temperature` reads T_K from it. It exists because chi_imp cannot come from DMRG at T=0: S^z_tot commutes with H, so a uniform field moves every level linearly and the ground-state energy of a finite chain has no curvature. At B=0 the pass runs on the spin multiplets (Q, 2S) of `nrgsu2` (`_multiplet_shells`), and in a field on the labels (Q, 2Sz) (`_abelian_shells`). Both keep the same states and give the same energies. f_N and S^z_imp are carried in the eigenbasis, with the Jordan-Wigner sign (-1)^Q. The cut is moved up past near-degenerate partners, so that no SU(2) multiplet is split. The thermodynamics at T_N = |t_{N-1}|/beta_bar subtract the free chain of the same N+1 sites, grand canonical at mu=0. Untruncated, it equals ED (`kondo_chain(3).gs_energy(mode="ED")` and the full 128-state spectrum) to 4e-15. At J=0 it gives T chi_imp = 1/4 and S_imp = ln 2 to 1e-15.

Two things are load-bearing on long chains. First, the free-chain levels are grown site by site in their own eigenbasis, dropping the levels above 1e4 omega_N (at most 16 kept at Lambda=4 and 29 at Lambda=2). A dense eigvalsh of the whole chain has an absolute error of about 1e-16 D. Below omega_N of about 1e-13 D this is larger than the signal, and n=60 gave a negative T_K. Second, at B=0 a multiplet has one energy by construction (on the labels (Q, 2Sz) the spectra of the blocks (Q, 2Sz) and (Q, -2Sz) are set equal at every shell). Without this, the roundoff of the first shells splits a free doublet, and the splitting acts as a field once T_N is below about 1e-15 D. With both, T_K(W) at rho J=0.1 is 1.339179e-5, 1.339159e-5, 1.339150e-5 and 1.339143e-5 at n = 40, 50, 60 and 80 (T_N down to 3e-24 D). At J=0 and n=60, T chi_imp stays at 1/4 to 7e-8, and a ferromagnetic J=-0.1 stays free. The iterative levels agree with the dense ones to 3e-11 wherever the dense ones are valid.

Far below T_K, T chi_imp of one shell carries an offset that alternates with the parity of N: +-6.84e-3 at Lambda=4 with beta_bar=0.75, and +-1.44e-3 at Lambda=2 with beta_bar=1.5. `kondo_temperature` therefore takes the mean of the slopes fitted on the even and on the odd shells, which equals the RMP even-odd estimator to 0.03%. The mean intercept is zero in a converged run, and a warning fires when it is above 1% of T chi_imp at the top of the window. At Lambda=2 with keep 800 and beta_bar 0.75 it fires at 34%, where T_K is 5.6% high. With keep 800 and beta_bar 1.5 it is silent, and T_K is within 1.4e-4 of the converged 1.13904e-5 (keep 1600 and 3200). beta_bar = 0.5, 0.75 and 1 agree to 1.4e-3 at Lambda=4. `keep` must be None or a positive integer, and "wilson" and "crossing" warn on a run with B != 0 (B=1.2e-6 moves T_K(W) by +0.16%). chi_loc from the NRG at B=1.2e-6 is 8605.4 against the DMRG 8604 (z=0, mean mesh, rho J=0.1), and the field correction at that B is 3.9e-4.

Over the four-twist table above, T_K(W)/T_K(loc) is 1.090, 1.103, 1.116, 1.151, 1.188 and 1.273 at rho J = 0.08, 0.09, 0.1, 0.125, 0.15 and 0.2. It does not depend on z or the mesh within 0.2%, nor on Lambda within 0.1% (1.118 at Lambda=2 on zp). The ratio of four-twist means Delta_c/T_K(W) is 3.930, 3.943, 3.947, 3.944, 3.942 and 3.945, and 3.938 on zp at 0.1. At rho J=0.08 the mean of the per-twist ratios is 3.975, because the DMRG T_K(loc) is on its floor there: 8.93e-7 against the NRG 9.04e-7. Elsewhere the NRG T_K(loc) is within 0.2% of the DMRG one.

The crossing T chi_imp = 0.0701 sits at T/T_K(W) = 1.034, 1.073 and 1.111 at Lambda = 2, 3 and 4, linear in Lambda with the limit 1 at Lambda=1. The slope is the Lambda-independent T_K: on zp averaged over four twists it is 1.0762e-5 at Lambda=2 and 1.0818e-5 at Lambda=4. The 1.16e-5 of arXiv:1008.1734 follows the prescription of arXiv:0810.4765 (eq. 40 and the text around it), the crossing at 0.07, at Lambda=2. Our Lambda=2 crossings bracket it: 1.112e-5 on zp averaged over four twists, 1.132e-5 on zp at z=0, and 1.177e-5 on the mean mesh with J*A_2. Bare J on the mean mesh gives 7.707e-6, 34% below, which excludes that convention. Read that way, Delta_c/T_cross is 3.83, with Delta_c the Lambda=4 four-twist zp value 4.26e-5, against the paper's 3.7; with the paper's own T_K it is 3.67. Delta_c was not computed at Lambda=2, where the DMRG was not converged at the scale of Delta, so 3.83 assumes that Delta_c depends on Lambda much less than the crossing. So the 4.4 against 3.7 was mostly the definition of T_K: 3.94 is the Lambda-independent ratio, and 3.83 is that ratio in the convention of the NRG table, which leaves about 3%.

Cost on one core, on the labels (Q, 2Sz): Lambda=4, keep 400, n=40 takes 0.4 s; Lambda=2 at keep 1600 takes 25 s. The multiplets of B=0 are faster: 0.42 s against 1.35 s at Lambda=4, keep 400, n=60, and 0.18 s against 0.74 s at Lambda=2, keep 400, n=30. Tests: `tests/test_nrgthermo.py`, 17 tests in 5 s.

#### Spin excitations on a superconductor at second order (`ysrtk/bcsperturbative.py`)

This is milestone S0 of `docs/superconducting_substrate_dIdV_plan.md`,
the experiment of Heinrich, Braun, Pascual and Franke, arXiv:1405.6984.
`second_order_dIdV_bcs(ks, eVs, ...)` takes the KondoSpectrum of
`edkondo.py`, or anything with `e`, `p`, `Sx`, `Sy`, `Sz`, `T` and `kB`.
It reuses `conductance._spin_matrix_elements_squared` and
`_occupied_states`, so the matrix elements and the 2 pi T0^2 prefactor
are those of `second_order_dIdV`. The sign convention is that of
`conductance.py`: t->s is C_ts(eV - eps[f,i]) and s->t is C_st(eV +
eps[f,i]), with C_ts(x) = int rho_t(w) f(w) rho_s(w+x)(1-f(w+x)) and C_st
the same with f and 1-f exchanged. So at Delta=0 the result is Theta(eV -
eps) + Theta(-eV - eps). The code does not assume particle-hole symmetric
densities of states: it computes both correlations, which is what lets
`rho_s=` take a Wilson chain's local density of states. The elastic U
channel is the same kernel at eps=0 with 4U^2. We found no open reference
implementation of this lineshape, and the paper fits peak amplitudes with
rate equations rather than a lineshape formula, so the code is written
from the golden rule.

The normal part of C (x/(1-exp(-x/kT)), and its derivative Theta) is in
closed form. The gap part is computed as C - C_normal: an FFT
cross-correlation on a uniform grid with w=0 on a node, minus the same
correlation with rho=1, then differentiated by `np.gradient` and
interpolated. When both sides are flat this part is skipped, so
Delta_s=Delta_t=0 gives `second_order_dIdV` to 3.6e-15 on 14.8 (S=1 with
a tilted field, U=0.3, T = 0, 1 and 4 K). With the grid forced and no
subtraction, the bare quadrature gives it to 1e-11 at T=0, and to 1.2e-5
and 3.1e-5 relative at 1 and 4 K with de=kT/20. At T=0 the normal part
has a step at x=0, so there the sum is tabulated and interpolated as a
whole. Adding the exact step to an interpolated table left a spike one
grid step wide whenever eV - eps fell on 0. A gap needs gamma > 0: at
gamma=0 and T=0 the two-gap peak is a delta function. The default step is
a twentieth of min(gamma, kT, Delta/20). At gamma/10 the normal-tip
lineshape missed rho_Dynes by 2.0e-3 of the peak, at gamma/20 by 5.7e-4
and at gamma/40 by 1.6e-4, so the error is second order in de.

A kernel from `bcs_kernel` can be passed again as `kernel=` with a new
list of biases. It raises when max|eV| + max|eps| goes past the x range
it was tabulated on, since np.interp clamps silently there (11% off
before the check), and when its kT is not that of the spectrum (6% off
for a 4.8 K kernel on a 1.2 K spectrum). With a callable density of
states and nothing to set a step (no gap, T=0), both public routes raise
and ask for `de`.

The analytic checks: - A normal tip at T=0 gives rho_Dynes(x) theta(x). -
Two gaps at T=0 give a peak at Delta_s + Delta_t of weight pi
sqrt(Delta_s Delta_t)/2 per unit normal step. This is the SIS current
jump, and the peak is a Lorentzian of half-width gamma_s + gamma_t.
Height times 2 pi gamma over that weight is 1.0010 to 1.0049 for
Delta_t/Delta_s = 1, 0.6 and 0.3 at gamma = 5e-4 to 1e-3, converging
linearly. The peak sits at Delta_s + Delta_t to 1e-13 gamma. - The
normal-tip peak scales as gamma^(-1/2), at Delta + 0.60 gamma. - A
superconducting tip agrees with `ysr.tip_convolution` to 2.5e-4 of the peak
(measured with the form of `tip_convolution` before 2026-12-23, a sum over
the grid).

The independent check is a golden rule over explicit Bogoliubov
quasiparticles of a discretized band, for tip and sample. It has
coherence factors u^2 and v^2, quasiparticle occupations f(E_k), the four
creation and annihilation processes, energy conservation broadened into a
Lorentzian of half-width gamma_s + gamma_t, and a histogram of all pair
energies. It shares no code with the module. With unequal gaps (1 and
0.6) at kT=0.15, so that thermal quasiparticles contribute, max|I -
I_brute|/max|I| is 8.3e-3, 4.1e-3 and 2.2e-3 at gamma = 0.02, 0.01 and
0.005, linear in gamma. Inside the gap the two differ by 50%, 24% and 11%
at V=0.4 for the same three gammas. The explicit sum puts the occupation
at the level energy and the Dynes form at the broadened energy, and the
subgap current is where that matters.

Fe-OEP-Cl (S=5/2, D=0.7 meV, Delta=1.35 meV on both sides,
gamma=Delta/100, 1.2 K) gives peaks at 2Delta=2.700 and 2Delta+2D=4.100
meV. The height ratio is 0.884 at U=0 and 0.441 at U=1.15, a U picked to
match the paper's ~0.4. At 4.8 K there are extra peaks at 0 (equal gaps),
at 2Delta - 2D, at |Delta_s - Delta_t| + 2D, and at 2Delta + 4D = 5.5 meV
from the thermally occupied 3/2. A feature at 1.55 meV of 1.7e-3 of the
maximum at 1.2 K is Dynes leakage. The second peak of the paper at 2Delta
+ 4D at 1.2 K comes from current-driven pumping, and it is not here,
since p_i is thermal.

`substrate_relaxation_rates(ks, Jrho_s, Delta_s, gamma_s)` is the
golden-rule rate of the substrate, 2 pi (J rho)^2 (|M|^2/2) int
f(w)(1-f(w-eps)) [rho(w) rho(w-eps) + F(w) F(w-eps)]. F is
`dynes_pair_dos`, the signed anomalous density of states
Re[Delta/sqrt((w+i gamma)^2 - Delta^2)] on the branch where rho > 0,
meaning sign(w) Delta/sqrt(w^2 - Delta^2) outside the gap and 0 inside
it. The F F term is computed by a second
`BCSKernel(subtract_normal=False)`. It is the coherence factor of a
time-reversal odd vertex (case II): with w and w - eps of opposite sign
(pair creation or annihilation) the bracket is rho rho' (1 - Delta^2/(E
E')), and with the same sign (quasiparticle scattering) it is rho rho' (1
+ Delta^2/(E E')), the Hebel-Slichter factor. A callable `rho_s=` on a
superconductor needs `pair_s=` as well, otherwise it raises. The first
version had no F F term: at T=0 and eps=0.5 it gave 0.856 and 0.962 of
the normal rate at Delta = 0.2 and 0.1, against 0.2976 and 0.7732 with
the factor.

The rate is now checked against a direct BCS quadrature in the test file,
in units of the normal-metal rate (S=1 with D=0.5, decay eps=0.5): - T=0:
quad 0, 0.29760 and 0.77317 at Delta = 0.3, 0.2 and 0.1; the module at
gamma=1e-4 gives 0.00047, 0.29797 and 0.77329. - kT=0.1: quad 0.06473,
0.37928 and 0.82807; the module at gamma=1e-4 gives 0.06521, 0.37964 and
0.82816. - An explicit Bogoliubov sum (6000 levels) gives 0.2979 and
0.7655 at T=0, and 0.0645, 0.3794 and 0.8223 at kT=0.1. - The module
converges to the quadrature linearly in gamma. The error is the Dynes
leakage, an absolute amount in units of the normal rate: 0.00188, 0.00094
and 0.00047 at Delta=0.3, T=0 for gamma = 4e-4, 2e-4 and 1e-4, against an
excess of 0.00096 over the quadrature at kT=0.1 for gamma = 2e-4. So the
test tolerance is absolute, not relative to a small thermal rate. - At
kT=0.1 the coherence factor raises the rate below 2Delta by 1.3x (0.0652
against 0.0503 without it, Delta=0.3), and lowers it above 2Delta by 2.2x
(0.3796 against 0.8271, Delta=0.2). - At T=0 the rate goes to zero
continuously at 2Delta = eps: 0.18266, 0.06220, 0.03126 and 0.00628 at
Delta = 0.22, 0.24, 0.245 and 0.249 (quadrature), with the module on top
to the Dynes floor of about 1e-3. - It equals pi (J rho)^2 |M|^2 eps in a
normal metal at T=0, to 1e-14.

Against the many-body route: at J=0, `ysr.get_stm_spectrum` (ED, CVM,
kondo_chain n=4, S=1, Dz=0.15, Delta=0.1, Lambda=4, delta=0.005) equals
this module with `rho_s` the site-0 local density of states of the Wilson
chain, divided by 4 pi. The factor comes from two conventions: ysr's X
carries (sigma.S)/2 and sums the tip spin, giving |M|^2/2 against 2 pi
|M|^2, and ysr's U is twice Ternes' U. The agreement is 1.2e-3 of the
peak, limited by the Lorentzian tails the golden rule cuts at the Fermi
level, with peaks at E_qp + Dz = 0.3175. At finite J, TASK poles on the
same chain (maxm=64, 7 s per J) put the weight-averaged inelastic peak at
0.3155, 0.3123, 0.3068, 0.2961 and 0.2825 for continuum J = 0.02, 0.05,
0.1, 0.2 and 0.4. That is a shift of about -0.1 J, and the peak splits
into two. ED CVM agreed at J=0.02 and 0.05 (0.315, 0.3125) and did not
finish J=0.1 in 1200 s. The total inelastic weight is 0.129 at J=0.02
against 0.124. A pole leaves the gap edge (0.1675) to 0.1674, 0.1669,
0.1649, 0.1554 and 0.1103, with weight 7e-5 to 4.9e-2, of order J^2. This
pole is the YSR state, and the second-order step has nothing there. On 8
sites the positions agree to 0.001 to 0.004 at J=0.02. The short chain
overstates the shift, since its lowest quasiparticle has weight 0.124 on
site 0, while in the continuum a single quasiparticle is extended. TASK
at J=0 itself returns missing_weight=1 and an empty spectrum (product
state). Tests are in `tests/test_ysr_bcs_second_order.py` (20 tests, 13
s), and the example is
`examples/kondo/spin_excitations_on_superconductor`.

#### Width of a YSR peak: the rate model of Ruby et al. (`ysrtk/ysrcurrent.py`)

This is milestone S6 of the plan. `ysrcurrent.py` implements eqs. 1 and 2
(S51, S52) of Ruby, Pientka, Peng, von Oppen, Heinrich and Franke,
arXiv:1502.05048. The model is one YSR level (eps, u2, v2), a BCS tip
with a Dynes width, a tip coupling g = 2 pi t^2 nu_t (`gamma_tip`),
relaxation rates Gamma1 and Gamma2, and a temperature T. The
single-particle current I_s and the Andreev current I_a are returned
separately, in units of 2e^2/h. We found no public code for the paper, so
the module is written from the paper and its supplement. As in the paper,
three things are left out: the t^2 shift of the level, multiple Andreev
reflection, and the frequency dependence of the rates. Because the rates
are constant, a Lorentzian tail carries a current of order Gamma1 g/W at
V=0, with W the integration window. This does not change dI/dV.

The quadrature uses Gauss-Legendre panels on a mesh graded geometrically
towards eps and the four tip edges ±V ± Delta_t. It agrees with scipy
quad to 1e-14. dI/dV is a central difference with a step of 0.02 of the
width of the peak. With a sharp tip edge the maximum of a peak is a cusp
within Gamma1/2 of its threshold, so `peak_heights` adds a scan ten times
finer and refines three times. `ysr.bcs_dos` at gamma=0 adds 1e-14j to w,
which leaves a small density inside the gap. Next to a level with Gamma1
= 1e-7 this added 23% to 58% to the saturated current e Gamma1/(3 hbar).
So `tip_dos` uses the exact BCS density with zero inside the gap when
gamma=0.

The checks, in units of the tip gap, are these: - The linear regime
(g=1e-8, Gamma1=4e-3, Dynes 1e-2) is pi g times the dI/dV of
`tip_convolution` of u2 L(w-eps) + v2 L(w+eps), to 6.4e-5 of the peak
(measured with the form of `tip_convolution` before 2026-12-23). The
difference grows linearly in g. - The threshold values of the supplement
hold: S68 to 1e-5, S71 to 1e-4, and S70 to 1e-3. - With u2/v2
= 0.13, Gamma1 = 1e-3 and Gamma2 = 2.5e-4, alpha+/alpha- is 0.130 at weak
coupling and inverts to 4.82 at g=1e-2. alpha+ beta+ = alpha- beta-
(0.9999) and beta-/alpha+ = Gamma2/Gamma1 (0.2500) hold at weak coupling.
- The Andreev asymptote (v/u)^(10/3) = 30 needs a window between Gamma1
and the hole broadening sqrt(omega_h^3/eps) of regime (iii) (S65, S85).
With Gamma1 = 1e-7 and Gamma2 = 0, alpha+/alpha- is 23.47 at g=1e-5,
against 29.2 from the threshold form S57. Since the maximum lies off the
threshold, the paper allows up to 35% here (S III F). The ratio then
falls to 12.75 at g=1e-3 and 6.58 at g=1e-2, where the hole width
(6.45e-3) has reached omega_e (5.96e-3). With Gamma1 = 1e-3 there is no
window, and the ratio reaches only 4.99 at g=1e-2. This is regime (iii),
not a breakdown of the model at GN ~ 1. - With detailed balance at T=0.1
and eps=0.3, beta-/alpha+ = exp(-eps/T) to 8e-4. At T=0.15 it is 0.9%
lower, because of the thermal quasiparticles of the tip. - A normal tip
gives the Breit-Wigner Andreev peak 4u2v2/(u2+v2)^2 to 2e-5, the same at
both biases.

`gamma_tip_from_GN` inverts by default S89 as printed, GN = 4x/(1+x), so
that the paper's figures can be compared on the same axis. That form is
not bounded by one spin-degenerate channel: it gives 2 at x=1.
`exact=False` is the weak-coupling GN = 2 pi nu_s g, and
`exact="landauer"` is 4x/(1+x)^2, which is at most 1. In x, the two exact
forms differ by 0.25% at GN = 1e-2 and by 2.7% at GN = 0.1. The model
itself holds only at GN << 1.

The normalization of u2 and v2 is this: - On the BdG chain of a classical
spin, A_Lambda times the chain weight of the subgap pole is the residue
of S32. It agrees to 0.07% to 0.5% at Lambda=2 on 40 sites, and to 1% at
Lambda=4 on 24 sites. So `rate_parameters(..., Lambda=)` multiplies by
A_Lambda, the same factor as for J. - For the composite vertex X, the
weights are divided by sum_sigma <{X, X^dag}>/2, read off the sum of all
poles of `stm_poles`. This assumes that the weight of X above the gap is
spread like that of the bare electron, up to O(rho J). - The ratio u2/v2
needs neither factor. - For a doublet excitation the one-level model
misses a degeneracy factor. `detailed_balance` takes `g_ratio`, and the
default of `current` is 1.

`rate_parameters` sums the electron poles (omega > 0) and the hole poles
(omega < 0) within 1e-3 of the gap of the strongest subgap pole. A
tolerance of 1e-6 of the gap, as in the first version, halved u2 and v2
without warning whenever the doublet came out split. A RuntimeWarning
fires in three cases: the gathered poles carrying weight are spread by
more than 1e-6 of the gap, the elastic weight of `stm_poles` is nonzero,
or subgap weight left out exceeds 1e-3 of u2+v2. `E_ysr=` raises when eps
is not |E_ysr|.

The split comes from DMRG. Near the singlet-doublet degeneracy, DMRG can
stop at a mixture of the two parities, and then the subgap poles shift
and split. This happens at random, from the random start. On 8 sites at
J=0.6 A_Lambda (Lambda=4, Delta=0.1, U=0.3), ED gives eps = 0.0190312
Delta. A run at maxm=60 and nsweeps=15 stopped at a mixture: elastic
weight 7.0e-3, and poles at 0.01765 and 0.01833 Delta. These are now
summed, giving u2 = 0.3215 with the split warning, where the old
tolerance gave 0.158. Runs at maxm=30 and nsweeps=6 split by up to 3.4e-3
Delta. That is beyond the tolerance, so u2 is still about half there, but
a warning now says so. nsweeps=40 converged, with eps = 0.0190312 Delta,
u2 = 0.333787 and v2 = 0.196261, and no warning. The example stays at
nsweeps=15, because J=0.8 A_Lambda is far from the transition: the
elastic weight there is 1e-26.

Short chains: the 5-site chain does not reach the gap. At J=0.8 A_Lambda
it gives eps = 0.4808 Delta and u2/v2 = 1.557. The 8-site chain, the
first length that reaches the gap, gives 0.4582 Delta (ED and TASK agree
to 1e-7 Delta) and 1.554. The example and the guide use 8 sites. The test
uses 5 sites, where it checks agreement with ED.

Cost, on one core with BLAS pinned: the 14 tests take 25 s, and the
example 41 s, most of it the TASK poles of the 8-site chain.

#### A ground state of definite parity (`ysrtk/paritystate.py`)

Every tunneling vertex changes the fermion parity, so on a ground state of definite parity the elastic weight is exactly zero. `parity_ground_state(fc)` solves the lowest state of every 2Sz sector of `subgap_energies` (or of `surrogate.sector_energies`) on its own deepcopy, with `_seed_impurity_charge`/`_check_impurity_charge` for S > 1/2 and `_warm_sector_solve`/`_impurity_charge_error` for surrogate chains. It keeps the lowest copy (smallest |2Sz| within 1e-10 max(1,|E0|)), calls `promote_to_dense()` on it and returns that copy, since Index identity is per session. `stm_poles`, `zaverage_stm_spectrum` and `surrogate.get_stm_spectrum` take `parity=` (False, True or "auto", the default since 2026-11-07, see below). `zaverage_stm_spectrum` then skips the plain solve, takes E0 and E_ysr from the sector solves, and fills `info["parity"]`, which is always present (`[]` without parity). The elastic-weight warning of `stm_poles` names `parity=True` as the route. On `mode="ED"` the chain returned is a plain copy, since full ED already has a definite parity and an ED sector would restrict the vertex. All runs below are on d22 with BLAS pinned.

TASK on a promoted state works on both backends. On the 4-site chain of `test_ysr.py` it agrees with ED CVM to 2.6e-11 (v3) and 8.2e-10 ("python"), with elastic weight 0 and missing weight below 7e-16 (run A1). On 8 sites at Lambda=4, J=0.6 A_Lambda, Delta=0.1, U=0.3, maxm=60, nsweeps=15, four plain v3 solves stopped at a mixture. Their elastic weights were 1.2e-2, 9.7e-5, 3.8e-3 and 3.6e-6 of the total, the poles went down to 0.0169 Delta, and u2 ranged from 0.153 to 0.33378. The parity state gave elastic weight 0, one pole per sign at 0.0190312 Delta (ED 0.01903116), and u2 = 0.333787, v2 = 0.196261 with no warning. It took about 9 s, against 7 to 11 s plain (run B1).

On an uncoupled surrogate dimer (L=3, J=0.671, Delta=0.1, J12 = t_b = 0) the odd gap is 1.709e-3 and the in-sector gap 3.42e-3 (ED). Plain solves (maxm=64, nsweeps=20) were 9.4e-5 to 5.2e-4 above the ED energy on v3, with dI/dV off by 1.1e-2 to 4.0e-2 of the peak (7e-5 to 8.8e-4 on "python"). The parity route was 3.4e-12 (v3) and 2.3e-11 ("python") off (run C3). Once the two spins are coupled (J12 = t_b = 0.01), the "python" sector solve used to converge more slowly than the plain one: dI/dV was 1.06e-4 of the peak off at nsweeps=20, against 5.7e-7 plain, with the energy 6.6e-11 above the ED sector energy and the state inside its sector (<Sz^2> - <Sz>^2 = 5.7e-15). The state kept an admixture of about 1e-4 in amplitude (1.4e-8 in weight), almost all on the first excited state of the sector, 4.3e-3 higher; weight times gap plus the truncation floor gives the energy error. The cause was the stop of the local Davidson solves in `pyitensor/dmrg.py`, which stop relative to max(|theta|, max|diag H_eff|). In a sector, H_eff holds the charge penalty lam (Q-q)^2 (lam = 61.8 here, the default strength of the hopping-stage Hamiltonian, since `set_hamiltonian` keeps the cached penalty), so the median stop scale was 2.2e3 against 1.1 on the plain route, and from sweep 14 on every local solve stopped after 2 matvecs. Four measurements separate the candidates: a cold sector solve with no hopping stage gives 7.2e-5; lam = 1 and 5 give 2.3e-5 and 4.3e-5; the penalized MPO at cutoff 0 gives 7.5e-5; 20 Davidson steps per bond give 7.6e-7, and a stop scale of 5 by hand 2.1e-6. `dmrg()` now takes `penalty=`, the MPO that H already contains, carries its environments (bond dimension 3) and takes its diagonal out of the stop scale, as `dmrg_excited` already does; the preconditioner keeps the full diagonal. `Chain.gs_energy` passes it in sector mode only, so plain solves are byte-identical. The median scale is now 2.38, and the parity route is 2.5e-6 of the peak off at nsweeps=20 (energy 5.8e-12 above ED, the truncation floor at maxm=64) and 1.2e-9 at nsweeps=40. One sector solve costs 35 to 38% more, but at equal accuracy the new route is about 1.5x cheaper, since the old one needed 40 sweeps. `tests/test_sector_conservation_python.py::test_the_local_solves_stop_on_the_scale_of_h_not_of_the_penalty` pins the mechanism on a 10-site Heisenberg chain (median scale 1302 before, against 3.48 plain). On "python" the hopping stage of `_warm_sector_solve` hands over a state 0.17 above the sector energy, so there it is a fresh solve at full maxm; it stays because v3 needs it. The other penalized routes had the same stop scale and now take `penalty=` too: `dmrg_excited` (through `_local_ground_state_penalized`, whose preconditioner keeps both the charge penalty and the overlap penalty), `dmrg_generalized` and `cbe.dmrg_cbe` (whose penalty environment of the expanded site is rebuilt after `expand_bond_*`, while the expansion itself keeps the full H). On Heisenberg chains of 6 and 8 sites at Sz=0 and 2 (maxm 40/nsweeps 8 and 64/12, d22, runs B_before and F_fix of the penalty item), the median stop scale of the sector solves went from 240 to 763 down to 1.6 to 6.7, within 1.3x of the plain route, and the mean matvec count per local solve rose by up to 0.9. The three lowest sector energies went from up to 3.6e-11 off sector ED to 4.9e-15, and CBE from up to 1.5e-13 to 4.9e-15. The sector generalized eigenvalue stayed 1.1e-12 to 4.7e-12 off after the stop fix, because `dmrg_generalized` forms it from the compressed penalized MPO (`mps_sum`, at `_BUILD_CUTOFF` then and at `Chain._penalized_cutoff` since 2026-11-14, see `numerical_changes.md`). `Chain.gs_energy_generalized` therefore reports, in a sector only, <H>/<A> of the converged state under the plain H, after `_check_in_sector`, as `gs_energy` does: 1.5e-14 off at most on the Heisenberg chains, and 5.8e-15 on 8-site spinless fermions and 4-site Hubbard chains against dense references (run F_rev). Seeded plain 10-site solves are bit for bit those of before on all four routes (run AB_after4). `set_hamiltonian` used to keep the cached default penalty, so its strength was that of the first Hamiltonian solved on the chain (61.75 from the hopping stage, against 59.41 for the true H of the coupled dimer). It now drops the cached MPO when terms_scale of the new terms differs from the strength it was built at, and keeps an explicit `set_sector_penalty()`. On the coupled dimer the spectrum moved by at most 2.9e-6 (its error against ED went from 2.46e-6 to 2.00e-6 of the peak), at no measurable cost. `tests/test_sector_penalty_scales.py` pins all of this; six of its tests fail on the code before. `Chain.task_dynamical_correlator` and `Chain.task_projected_spectrum` had no callers and are removed.

On 20 sites (rho J=0.15, Delta=1e-3, maxm=128, nsweeps=20, nkry=100) the plain solve was not mixed (elastic 2e-25, E0 equal to the sector E0 to 2e-15). Both routes put the subgap pole 1.0e-5 to 1.1e-5 above |E_ysr| = 2.4865e-4, asymmetric by 1.3e-6 between the bias signs, which is the Krylov size at nkry=100 (run q11, 245 s plain, 220 s parity).

The tangent space of the state matters. For S=1, Dz=-0.05 (n=4) and S=3/2, Dz=-0.04 (n=3) the ground state is a degenerate pair at 2Sz=+-2. A plain solve returns a mixture of the pair, with a larger Schmidt rank. At the chain's cutoff 1e-12 the one-site tangent space of the sector state was 562 and 205, against 786 and 297 plain. Its spectrum was off ED by 8.7e-4 and 4.8e-2 of the peak, in the 2Sz=+1 poles above 0.6, while the subgap pole was exact to 4e-10 (runs D1, q4, q6). ED's own +2 and -2 members give the ED spectrum to 1e-12 (q3), so the state sets this, not the parity. With `fc.cutoff = 0` the tangent space fills the Hilbert space (2870 on v3, 4095 on "python"). The error then drops to 2.6e-7/1.6e-7 (S=1) and 8e-11/2e-10 (S=3/2) on v3/"python" (q5, q6). The plain route was exact on these short chains only because they saturate. `stm_poles` warns when the summed missing weight is more than half of the total, which is the J=0 case. Tests: `tests/test_ysr_parity.py`, with the coupled dimer at nsweeps=20 on both backends.

`parity="auto"` (in `stm_poles`, `zaverage_stm_spectrum` and `surrogate.get_stm_spectrum`) solves the plain state and probes it with `paritystate.parity_mixture`: elastic = sum_X 2|<X>|^2, the elastic weight `stm_poles` adds up, against the sum rule total = sum_X <X X^dag + X^dag X>, two vevs per vertex. `parity_ground_state` runs, on a deepcopy of the solved chain, only when elastic > 1e-6 total (`paritystate.MIXTURE_TOL`, the threshold of the warning), so a trip costs one plain solve plus the sector solves. The result carries "parity_probe" (elastic, total, tripped, E0_plain), and `zaverage_stm_spectrum` keeps one entry per z, with None in `info["parity"]` for a mesh that did not trip. `check_parity` accepts False, True and "auto" only. "auto" is the default since 2026-11-07, by the user's choice; at Delta=0 it never trips, since `parity_ground_state` needs a gap. On the 8-site near-transition chain above (v3, run auto1 of the small item) the probe tripped on four fresh chains of four, at 6.3e-6 to 5.2e-2 of the sum rule, and each gave the single pole at 0.0190312 Delta of `parity=True`, while four plain runs had elastic weights of 1.3e-3 to 6.6e-2 of the pole weight and split poles between 0.0032 and 0.0189 Delta. One call took 11.5 to 12.8 s with auto, 9.2 to 11.0 s with True and 10.8 to 13.7 s with False. On the 20-site chain the probe was 7.5e-25 and cost 0.07 s against 41 s for the solve. On the coupled surrogate dimer it did not trip (9.4e-14 "python", 3.2e-22 v3), and auto was 4.9e-7 and 1.1e-8 of the peak off ED, against 2.5e-6 and 5.0e-9 for True, so on "python" a trip there would cost some accuracy. A constructed mixture (|even> + |odd>)/sqrt(2) of two promoted sector solves, handed over with `set_gs`, pins the probe against the elastic weight of `stm_poles` to 1e-8, and a forced trip (MIXTURE_TOL = -1) pins the layout of `info`.

The cure that does not depend on the cutoff is `pad_bonds` (`pyitensor/task.py`). The tangent space of TASK has dimension sum_l (a_l d_l - b_l) b_l, so a state of small Schmidt rank has a small one, however accurate the state is (arXiv:2510.07279 names the same limit for AKLT-like states and leaves a tangent-space expansion as future work). `pad_mps_bonds` pads every interior bond with zero slices on both tensors, to max(chi, min(D, b_l)), or to b_l for "full", where b_l = min(d_1...d_l, d_{l+1}...d_L) is the structural bound. `mixed_gauge` completes the zero directions with orthonormal vectors, so the state and both gauge relations do not change, and only the space is larger. The padded dimension is computed from the shapes first, and above `task.MAX_PADDED_DIMENSION` = 4e6 the call raises. On "python", `taskdmrg` now calls `task.correlator_poles` and `task.spectrum_from_arrays` directly, with the same arrays the chain methods used; v3 runs the same Python TASK code. With None nothing moves. For the S=1 pair above, "full" takes the error against ED CVM from 8.7e-4 to 4.9e-8 ("python") and 2.6e-8 (v3), and for S=3/2 from 4.8e-2 to 1.6e-9 and 8.9e-12; padding to 16 (a space of 1791) already gives the same error. At J=0 the kept weight goes from 1/3 (U=0) and 0.405 (U=0.3) to ED within 1.4e-14 ("python") and 3.2e-12 (v3). On the 4-site chain of `test_ysr.py`, already exact, padding moves the correlator by 6e-14 or 4e-12, and at cutoff 0 by exactly 0.

The two-site variance is an error bar only without padding or with "full", where it is zero. With an int below the bound the Ritz vectors mix in the arbitrary directions, and the variance grows while the spectrum does not move: on the 4-site chain at `pad_bonds=4` the curve stays within 2e-12 of "full", but the largest pole variance goes from 1e-21 to 1e-4 ("python") and from 2e-12 to 1.3e-3 (v3) (`test_an_int_pad_inflates_the_pole_variances`). On a long chain padding does not help. On `kondo_chain(20, J=0.3 A_Lambda, Delta=1e-3, Lambda=4)` on v3 at maxm 128, nkry=100 puts the subgap pole 1.08e-5 above E_ysr = 2.4865e-4 unpadded, and 4.2e-5 above it at pad 128 (2.35x the time) and 4.3e-5 at pad 256 (15.6x, 2114 s, 1.9 GB). At nkry=300 both unpadded (418 s) and pad 128 (1104 s) reach E_ysr to 5e-9, and pad 128 moves the lowest continuum pole from 1.055 Delta to 1.154 Delta. The QR completion picks directions in the local product basis, which are not chosen from H|GS> and do not respect Sz, so on a long chain they only enlarge the spectrum the Krylov has to resolve. Tests: `tests/test_task_bond_padding.py`, 20 tests in 38 s; the unpadded variance bound of `test_an_int_pad_inflates_the_pole_variances` is 1e-12, because the unpadded variance is rounding that depends on the random start (7e-21 to 3.4e-15 over seeds 0 to 7).

The controlled expansion is `expand_bonds=k` (`TangentSpace.expand` in `pyitensor/task.py`, with `expand_rounds`). Its directions come from the two-site discarded space of two feeds, P^{2perp} B|GS> ("operator") and P^{2perp} H P B|GS> ("krylov", the first Lanczos step); a third, P^{2perp} H|GS> ("hamiltonian", the CBE-DMRG direction), is implemented and off by default, and was checked only for the gauge and the bookkeeping on a random MPS. A first pass measures each feed per bond and drops one whose two-site norm is below 1e-8 of its vector's norm (a 1e-12 cut let v3 rounding in). Then one left-to-right sweep builds the two-site tensor of each bond with the bras expanded and the kets not, stacks the feeds, SVDs them, keeps at most k singular vectors above 1e-8 of the heaviest bond, and appends them as new columns of A_l and new rows of B_{l+1} with zeros elsewhere (after `cbe._orthonormal_complement_columns`). So the state, E0 and both gauge relations do not change. This is the shape of MPSKit.jl's OptimalExpand, with vectors on both sides so that A_l and B_l keep matching shapes. A complex feed on a real gauge is split into real and imaginary parts. Everything runs on the xp namespace (JAX matches NumPy to 3e-15 at nkry=200), the dimension cap is checked before any SVD, combining it with `pad_bonds` raises, and no per-charge SVD blocks are built (the four copies of the 20-site spectrum split by 1.5e-8 at nkry=100 and 1.7e-14 at nkry=300). It is wired through `taskdmrg.get_poles`, `dynamical_correlator`, `ysr.get_stm_spectrum`, and `zaverage.stm_poles` and `zaverage_stm_spectrum`, and the J=0 warnings stay silent with `expand_rounds` >= 2 or `"auto"` (the rounds with Ritz feeds of section 4.8a-task, which the two `zaverage` routes refuse, since they have no single curve to stop on).

On the S=1, Dz=-0.05 sector state of kondo_chain(4) the error against ED CVM goes from 1.63e-3 to 1.26e-11 ("python") and 1.66e-11 (v3) at every k from 1 to 16, at a tangent space of 658 and 621 (against 1791 for pad 16, 3.7e-8); the feeds have rank 1 to 2 above the floor, so the count does not grow with k. A reviewer rebuilt the tangent space by hand from a dense H and found the exact Lehmann sum in the expanded space equal to the full spectrum to 1.75e-14, so the 1e-11 is the Krylov residual at nkry=100; a complex B with A not B^dagger goes from 4.9e-4 to 6.8e-15. The largest pole variance falls with the error (4.2e-2 to 8.7e-5), so it stays an error bar. At J=0 one round brings back the whole weight but leaves the poles 0.39 off, and two rounds at k >= 4 give ED to 3.2e-14 ("python") and 2.8e-12 (v3) at a space of 515 against 1023 for "full" (k=2 needs three rounds). On a converged 4-site chain both feeds are rounding, so nothing moves. The long chain is a negative result. On kondo_chain(20, J=0.3 A_4, Delta=1e-3, Lambda=4), v3, maxm 128 (run long16, one process), k=16 adds 192 directions (298751 to about 391000). At nkry=100 the subgap pole moves from 1.08e-5 to 1.81e-5 above E_ysr at 1.9x the time (1.3x in the reviewer's run); at nkry=300 both reach E_ysr (3.7e-11 and 9.3e-11) at 1.5x the time, and the lowest continuum pole moves from 1.055 to 1.103 Delta. The unexpanded space already holds the YSR state, and what nkry=100 lacks is Krylov convergence, which a larger space cannot give. So `expand_bonds` stays opt-in (None) and is for a tangent space that is too small. The next thing to try on a long chain is on the Krylov side: a filtered or shifted start that targets the gap, or a thick restart. Tests: `tests/test_task_expansion.py`; example `examples/kondo/ysr_task_expansion`.

#### The exact NRG with a gap, Route A (`nrgpairing.py`)

The plan is `docs/nrg_pairing_plan.md`, and the module docstring of
`nrgpairing.py` is the normative statement of the conventions. At
particle-hole symmetry the staggered rotation f^dag_{n up} = (c^dag_{n up}
+ s_n c_{n dn})/sqrt2, f^dag_{n dn} = (c^dag_{n dn} - s_n c_{n up})/sqrt2,
s_n = (-1)^n, turns the uniform pairing into the onsite energy -Delta s_n
of a normal chain. The charge of the c fermions is then conserved, and
the engine of `nrgspectral` and `nrgsu2` runs on that chain with its
labels (Q, 2Sz) or (Q, 2S). The rotation lives in three places, and the
engine itself does not know about it:

- the chain: `rotated_chain` drops the eps_n of a symmetric band (they
  are rounding, and a value above `EPS_ROUNDING` raises) and returns the
  staggered energies and the constant C = Delta sum_n s_n;
- a spin shell: `pairing_shell` puts -Delta on Wilson site 0 and adds the
  vertex at -U, the mirror of the tip;
- a fermion cluster: `nrgspectral.dense_cluster_blocks(sublattice=)`
  rotates H by the local unitary `_rotation` (|0> and |up dn> of each
  orbital to their sum and difference), refuses an H that then changes
  the electron number, builds both spins of every tip and its mirror, and
  records them in `E.frame`, which `fermion_impurity_shell` puts in the
  info of the shell. `cluster_pairing_poles` gives the chain the sign
  opposite to the hybridizing orbital on its first site.

A physical creation operator is a creation plus an annihilation operator
of the c fermions, so every physical spectrum is the half sum of two
engine spectra, one at w and one at -w (`_assemble`, the pairs of
operators of `MIRROR` or of `E.frame`). The cross terms vanish, since
every eigenstate has one charge. The run itself is `_engine`: the route
on multiplets when the shell has the spin symmetry (`_su2_route` with the
conversion behind its decorator, since this route has its own capability
row), else the abelian one.

Three things go into the engine. `env_eps`: a later site keeps |eps~| =
Delta at every scale, so the full density matrix counts it with
(1 + exp(-eps~/T))^2 instead of 4 (`nrgspectral._environment`, read by
both `_discarded_weights`). `gap` and `gap_bins`: the mesh of a gapped
bath, linear inside |w| < Delta and logarithmic in xi = sqrt(w^2 -
Delta^2) outside (`_gap_index`, in `_Collector`, the forward-pass bins of
both `_Lean` and `nrgsu2._poles`). `bound`: the poles between two bound
states of the last shell are the subgap peaks, kept apart and never
binned (`_take_peaks`); on multiplets `bound` reads the energies by
multiplet and the peaks carry the labels (Q, 2S), so `nrgpairing` hands
them out as `final_multiplet` and `initial_multiplet`. Without these
keywords both engines are the code of before to the bit, and on
multiplets the result also holds `levels` in the abelian layout, which
the certificates read.

The public entry is `ysr.get_stm_spectrum(submode="NRG")` on a chain with
a gap. It dispatches to `nrgpairing.chain_stm_spectrum` before the
refusals of the DMRG head, and `chain_model` reads the model from what the
builder recorded (`kondo_chain` with a spin 1/2, `spin_chain_on_metal`
with one spin on one lead in any order, the spins by label), never from a
tolerance on the energies: a band with `wilson_params` takes Route A with
the twists from its z, and a lead given by hand (`wilson=`, no
`wilson_params`) takes Route B on `fc.wilson_chain` itself, once (`nz`
None or 1), whatever its eps_n; any other chain raises and says what it
lacks. Every ysr builder stamps the
MultiOperator it set as `fc._built_hamiltonian`, and
`ysr.check_built_hamiltonian` refuses a chain whose `fc.hamiltonian` is
neither that object nor a MultiOperator with a zero difference to it in
canonical form (`is_zero`, a proof when it says so). `chain_model`, both
heads of `nrgmps.get_stm_spectrum`, `nrgmps.head_tail_poles` and
`nrgmps.twin_chain` call it. The DMRG head solves the chain's own H, but
its hand-over and its tail read the field and the Wilson chain from the
record. The curve is in the chain's own units, as the ED and TASK routes.
At T = 0 the subgap lines are drawn
with the half width `delta_sub`, whose default is that of `delta` on the
ED route (0.02 of the range of es), and `delta=` of the public call is
taken as `delta_sub`. `pairing_spectrum(keep_check=True)`, the default,
runs again at keep/2 (with `keep_check=False`, the same twists) and warns
above `KEEP_SUB_TOL` on the change of the signed mean of E_parity, and
when the parity of the ground state differs between keep and keep/2
(`parity_change`) or between the meshes (`crossing`); the change of the curve
is only reported, since the continuum converges in windows of keep. A
run with no coupling in its arguments (`coupled` in the certificate,
from JK, Jz or tD) has E_sub None and skips the checks of the edge.

Route B (phase 4), for an asymmetric band, potential scattering or a
level at any eps_d, runs on the physical chain with the labels
(Q mod 2, 2Sz): `nrgpairing.routeb_poles`, `routeb_anderson_poles` and
`pairing_spectrum(route=)`, chosen by `pairing_route` from the record of
the call. The engine part is in `nrgspectral` and `nrgthermo`: one helper,
`nrgthermo._shifted`, adds two labels with the first entry modulo 2, and
`_components`, `_block_hamiltonian`, `_carry`, `_site_f` and
`_shell_from_dense` call it; `iterate(delta=)` and
`spectral_poles(delta=)` put the pairing of each added site into the
step, and the modulus is on exactly when delta is given, against a start
shell that records `info["charge_mod"]` (`_shell_from_dense(mod=2)`,
`fermion_impurity_shell(parity=True)`), so a call without delta is the
old code bit for bit. `spectral_poles(env_logz=)` gives the full density
matrix the partition function of each later site at T, of which env_eps
is a special case; Route B passes that of eps_k N + Delta (pair + h.c.).
Its output is that of Route A through `_assemble`, with no mirror and
the drift partner of the same label. `pairing_spectrum(route="auto")`
with `wilson=` whose |eps_n|/|t_n| is above `EPS_ROUNDING` takes Route B
with a warning (`_eps_ratio`, the ratio of `rotated_chain`).

Route B on multiplets (phase 5) is `nrgsu2` with the same modulus: the
labels (Q mod 2, 2S), `nrgthermo._shifted` in `_reduced`,
`_components`, `_block_hamiltonian`, `_site_f` and `_carry`, and the
pairing of a new site as delta times the identity between the
components (l, 0) and (l, 2) of every old multiplet l. The empty and the
doubly occupied site are both singlets, and |up dn> = c^dag_up c^dag_dn
|0>, so no Clebsch-Gordan coefficient and no sign enter; the SPSU2
symmetry of NRG Ljubljana keeps the tables of the normal case without
the charge label for the same reason. `nrgsu2.spectral_poles` takes
`delta` and `env_logz`, `_su2_route` no longer refuses a shell with
`charge_mod`, and the shells of Route B carry the total S^+
(`routeb_shell(spin=)`, `anderson_shell(spin=)`, `_xxz_shell(spin=)`
through `nrgsu2._dense_spin_shell(mod=)`, and
`fermion_impurity_shell(parity=True)` merges Sp with the blocks), so
`su2="auto"` runs multiplets at zero field with the isotropic exchange.
Without delta nrgsu2 is the old code to the bit (300 arrays). Against the
abelian labels: resolvents 2.6e-14 to 9.4e-14 of their largest value,
E_sub 8e-15 Delta, curves 3e-14 of the peak, truncated at keep 100 and
300, at T = 0 and T = Delta/3. Cost on one spin with potential on the
asymmetric band (two twists, T = 0, one core): 0.6 s against 1.7 s at
keep 400, 3.6 s against 13.7 s at keep 1000, and 17.4 s at keep 2000
(the abelian labels were not measured alone there). Binned, with the
stop at Delta/50, the peak memory is 0.17 GB on multiplets and 0.36 GB
on abelian labels at keep 1000; the lean shells of Route B are about
1.9 times those of Route A, the merge of Q into its parity. With raw
poles the memory is the pole lists, several GB at keep 1000. The MPS head with a gap
is phase 7 of the plan (`tests/test_nrg_pairing*.py`).

The other chains of `ysr` on superconducting leads (2026-12-26) take Route
B on the start shell of `ysrtk/metalnrg.py`: `Metal.delta` holds the real
pairing of each of the K chains, `start_shell` puts it on the first site of
each and labels the shell by (Q mod 2, 2Sz), and `nrgpairing._metal_poles`
adds the later sites with `delta=` per site and
`env_logz=site_log_partition(eps, delta)`, on the interleaved step for
K = 2. This serves a spin S > 1/2 with `Dz`, an Anderson level
(`anderson_spin_chain(Delta=)`), two leads with a gap each, and two spins on
one superconductor (`shared=F` with `Delta`), and the chains with a spin
above 1/2 of `spin_chain_on_metal(S=, Dz=)`. `pairing_spectrum`,
`pairing_poles` and `routeb_poles` take `S` and `Dz` too, through
`nrgspectral._heisenberg_cluster`. `chain_model` returns the
`Metal` for these and the keywords of `pairing_spectrum` for spins 1/2 on
one lead, which stay on Route A. An s-wave pairing sum_r c^dag_{r up}
c^dag_{r dn} keeps its form in any real basis of orbitals, so the even and
the odd channel of one metal carry the same Delta. The phase of each pairing
is a gauge also with a level, since a level and its own lead exchange no
charge with the rest. The mesh, the subgap peaks and the broadening of the
continuum read the smallest gap. One normal lead next to a superconducting
one has no gap, so `ysr.get_stm_spectrum` sends it to the route of a metal
(`metalnrg.exact_poles`, logarithmic broadening), where the sites of the
second lead carry their pairing and its chain ends at `GAP_STOP` = 0.02 of
its gap. The adaptive widths go through the pairing: the slope of a level with
the mesh holds only the change of the energies and the hoppings, so the
constant pairing term is taken off (`nrgspectral._pair_times`), and a YSR line
next to a normal metal keeps a narrow width. The bound states below that gap
are found by the total parity: with different gaps a level between the two gaps is part
of the continuum. The average over twists is `_twist_average`, shared with
`pairing_spectrum` (`tests/test_holes_2026_12_26_imp.py`).

A Josephson junction (2026-12-20, the author's request: "different parts
of a cluster coupled to different superconductors") is Route B with a
complex pairing and two or three baths: `nrgpairing.junction_poles`,
`junction_spectrum` and `josephson_current`. Lead c carries
Delta_c f^dag_up f^dag_dn + conj(Delta_c) f_dn f_up on every one of its
sites, Delta_c = |Delta_c| exp(i phi_c). The engine part:

- `iterate(delta=)` and `nrgsu2.iterate(delta=)` take a complex delta
  per site. `_pairing_values` decides the pass once: complex when some
  delta has an imaginary part, or the start shell holds a complex block
  (`_complex_start`, `nrgsu2._complex_su2`); a complex array with zero
  imaginary parts runs the real pass. Every shell of a complex pass is
  marked (`shell.complex`, read by `_shells_dtype`).
- Every adjoint of the engine is written `.conj().T` (the carries,
  `_site_f`, `_without_discarded_pairs`, the backward passes, the Z of
  `_Lean.trim`, `_shell_from_dense`, the conversion `nrgsu2.multiplets`
  and its `_reduced`, `_reduced_rank1`, `_rebuild_error`), and every
  Lehmann weight is `_weight(M, X) = Re[conj(M) X]`. For a real array
  `conj()` and `.real` return the array itself, so the real code is the
  old one to the bit: 170 arrays of Route B, two baths with real
  pairings in the three stores, binned and raw, the normal two-bath
  cluster on both routes and `nrgthermo.kondo_nrg` were equal with
  `np.array_equal` against HEAD, with `MKL_CBWR=COMPATIBLE` (without it
  MKL on the workstation differs from itself in the two-bath runs at
  1e-15). The real part of a weight is the average with the
  time-reversed run, whose spectrum is the same; the imaginary parts
  cancel in the sum of a block, Tr(M^dag M R) being real.
- The disk store writes complex128 as two words (`_Spilled`), and the
  complex pass refuses what it does not serve before any work
  (`_check_complex_route`): operators that keep the fermion parity,
  cross spectra, adaptive broadening and a device.

The junction itself. The start shell is the cluster of
`fermion_impurity_shell(parity=True)` and the first Wilson site of each
lead, written out densely in that Jordan-Wigner order
(`nrgpairing._junction_start`), so that the bond of lead c,
O_c = (i tD_c/2) sum_s (d^dag_cs f_c0s - h.c.), is an observable of the
start shell (`StartShell.obs`, `_shell_from_dense(obs=, c3=)`), and
`spectral_poles` returns Tr(R^0 O_c) by the full density matrix
(`r.expectation`, `_expectation`; on multiplets through
`_abelian_density`). In a stationary state the electrons that tunnel
into lead c are the pairs its condensate takes up, and with the
Hellmann-Feynman theorem <O_c> = dF/dphi_c, the Josephson current in
units of 2e/hbar. Without truncation this is exact for the finite chain;
`tests/test_nrg_junction.py` checks it against a central difference of
the exact free energy at T = 0 and T > 0, two and three leads, both
routes. The currents of all leads add to zero for the exact state; on
a truncated run each shell of the full density matrix commutes with the
truncated H of its shell and not with the hopping into the discarded
states, so their sum is the sum of their errors (2 to 6% of the current
at keep 40 to 390 in the second read, 0.1 to 0.24% for two leads at
keep 1600, 3e-3 for three leads at keep 1600 where the errors were 2 to
9%). `current_sum` reports it and warns above `CURRENT_SUM_TOL`, a
lower bound of the errors; the main check is the run at keep/2 of
`josephson_current` (`CURRENT_TOL`). `cut_ratio`, the lowest discarded energy
of a shell over the largest hopping after it, warns below
`nrgspectral.CUT_RATIO_MIN` where no run at keep/2 was made, and `crossing`
marks the phases where the meshes have ground states of different parity. Both are 0 when the sum or the change
is below `CURRENT_ZERO` (1e-12) of the largest tD, since the exact current
vanishes at the phases 0 and pi, for a phase common to all leads and for
one lead. For a particle-hole symmetric cluster on flat bands
`josephson_current` runs a real pass at any phase. A staggered charge
rotation by pi/2 turns Delta into the pairing Re(Delta) and an onsite
energy -s Im(Delta)(n-1), with s the sign of the site, and the current of a
lead into a real pair operator on its bond. `_charge_signs` decides whether
the rotation exists: it solves for its generator on the start shell and
accepts a residual below `PH_TOL` = 1e-10. Otherwise the complex pass runs.
The spectra with a tip (`junction_poles`, `junction_spectrum`) stay
complex. The sum of the currents vanishes to rounding in one special case
only, one orbital with equal gaps on the pair step. A difference of the
truncated ground energy is no route to the current: at keep 200 E_gs is
0.04 above the exact one (an upper bound, as it must be) and jumps by
1.1e-3 between phases 0.01 apart, where the whole phase dependence is
about 0.02. The chains are those of `impurity_poles` (`_junction_sites`,
pair step for two leads, interleaved for three), the remaining sites go
to the engine with the pairing of their lead and `site_log_partition`
of |delta| per site, and the smallest gap sets the stop, the mesh, the
bound states and the subgap peaks.

Two leads converge slowly in keep at Lambda 2, as two baths do in the
normal cluster: on a free level between two leads (Delta = 0.1,
Gamma = 0.02 and 0.03) the Andreev level was 0.017, 5.2e-3 and 1.6e-3
off BdG at keep 200, 400 and 800, against 8e-4 and 4e-5 at Lambda 4,
keep 200 and 400, both at z = 0. So the junction calls take Lambda = 4.
On the twisted meshes the pair step fails: on the zp mesh at z > 0 the
first hoppings of a chain do not fall (0.59, 0.63, 0.52 at z = 0.25,
against 0.47, 0.26, 0.13 at z = 0), and the pair step cuts 16 times
keep states with no separation of scales. At phi = 2 over z = 0, 1/4,
1/2, 3/4 the Andreev level was 0.3, 26, 11 and 4% off at keep 400 and
0.2 to 3.5% at keep 800 (412 s, 3.1 GB), while the current stayed within
2%. The interleaved step (the twists z and z + 1/4, merged by scale)
gave 0.1 to 3.9% in the level and 0.5% in the current at keep 800, in
24 s, and 0.2 to 2.2% and 0.3% at keep 1600. A doublet level (U = 0.25,
Gamma = 0.03 per lead) converges more slowly in keep on the interleaved
step (its current -1.52e-3, -1.58e-3 and -1.62e-3 at keep 400, 800 and
1600, against -1.62e-3 of the pair step at keep 800, z = 0). So the
junction calls take step="interleaved" for two and three leads and keep
1600 by default (`_junction_sites`), and the pair step stays a choice.
The interleaved step puts chain c at z + c/(2K), so with nz twists
chain 0 sees z + k/nz and chain c those shifted by c/(2K), and only a
multiple of 2K gives every chain the same meshes. The current of a free
level at Lambda = 4 against the continuum (BdG on long chains at Lambda
1.3, four twists): two leads 0.74, 0.20, 0.10, 0.07 and 0.02% at nz =
1, 2, 3, 4 and 6; three leads 0.8, 1.7, 0.06, 0.34 and 0.02% at nz = 1,
2, 3, 4 and 6. So `josephson_current` takes nz = 2 for two leads and 3
for three (nz=None), and `junction_spectrum` 4 and 6, where every chain
sees the same meshes. At its defaults `junction_spectrum` moved the
subgap level by 1e-3 to 3e-3 Delta between keep 1600 and 800 (a free
level at and off its symmetric point, a doublet), against the 1e-4 Delta
of `KEEP_SUB_TOL`, which was measured on one bath, and the in-gap
background was 7e-5 to 2e-4 of the sum rule; so the junction takes its
own bounds, `JUNCTION_SUB_TOL` = 1e-2 Delta (keep 800 moved the level by
2e-2) and `JUNCTION_INGAP_TOL` = 1e-3, and its Andreev levels are good to
about 1% at the default keep. A free level on three leads at the defaults
(nz = 6) warns on both (2.1e-2 Delta and 1.6e-3, the levels of the six
meshes 0.0249 to 0.0290), as it should: three leads are not converged
at keep 1600. Keep 3200 was not measured: two runs of two leads at keep
3200 under a 4 GB cap stopped with no output at 3.6 GB, before their
time limit. The keep check of `josephson_current` also
compares the parity of the ground state at keep and keep/2
(`parity_change`), since near a 0-pi transition the current is small and
a change relative to the largest current does not see its sign. It also
checks that every chain reaches the stop at `stop_gap` times the gap
(`reached`) and warns naming n, except where the current is rounding. The
keep change is taken mesh by mesh and lead by lead: on three leads at
the defaults its mean over the meshes was 0.061, below `CURRENT_TOL`,
while mesh by mesh it is 0.18 (the sum of the currents 0.11), and on two
leads it is 3e-3 (free level) and 0.03 (doublet), which pass. In the user
guide the junction is the page `docs/guide/josephson.md`, split off
`docs/guide/superconductors.md` on 2026-12-28.

### 4.8g Several spins on a superconductor: the surrogate bath (`ysrtk/surrogate.py`)

This is milestone S4 and the surrogate half of S5 of `docs/superconducting_substrate_dIdV_plan.md`. It is the surrogate model of Baran, Frost and Paaske, arXiv:2307.11646, with a Kondo spin in place of their Anderson dot. A flat BCS band enters the impurity only through g(w) = (2/pi) arctan(D/sqrt(Delta^2+w^2))/sqrt(Delta^2+w^2) on the Matsubara axis. L levels with the same gap fit it as sum_l gamma_l/(xi_l^2+Delta^2+w^2), in pairs +-xi_l plus a level at zero for odd L. The fit is the paper's: absolute chi^2 on 1000 points log-spaced in [1e-3 Delta, wc], with wc = D by default. The authors' codes are both MIT licensed: github.com/virgilb91/surrogate_models (ITensors.jl, with the fitted tables) and github.com/emilfrost/fermpy (ED). Neither holds the fit, which was done in Mathematica. `fit_surrogate` uses log parameters and 40 seeded least-squares starts. It gives back their tables at D = wc = 10 Delta to 1e-7 for L = 1 to 8, with the same chi^2 at every L. All levels share Delta, so the star tridiagonalizes into a chain of L sites with uniform onsite pairing. The Nambu Green function of its first site equals the star's to 1e-15, and the onsite energies vanish.

The Kondo map. The local orbital of the surrogate is psi = sum_l sqrt(w_l) a_l, with w_l = pi rho gamma_l. It has the Green function of the continuum at low energy, but its norm is W = pi rho sum gamma_l, so J S.s_psi is J W S.s_{f_1} on the normalized first chain site. W is 0.15, 0.40, 0.66, 0.83 at L = 1 to 4 for D = 10 Delta (0.99 at L = 8). At L = 4 it is 0.25 and 0.03 for D/Delta = 100 and 1000. The reason is that the paper's chi^2 is dominated by w < Delta, where g is largest, so the tail that holds the bandwidth is fitted loosely. We check the map where the answer has no logarithm: the classical YSR energy of a static field v on psi, against the exact continuum solution of 1 = v g(E)(E+Delta) at finite D. At L = 4 and v = 1 it is off by 0.004, 0.011, 0.013 Delta for D/Delta = 10, 100, 1000 (0.02 to 0.05 Delta at v = 0.3 and 3), flat in D/Delta. The potential scattering V is mapped the same way.

The surrogate does not give the Kondo scale. One spin, E_odd - E_even against the Wilson chain of `ysr.py`: D = 1, chain J*A_Lambda, maxm=128, nsweeps=20, n two sites past `reaches_gap`, v3 on d22; surrogate by ED locally; Delta from 1e-4 to 1, four points per decade:

    rho J   Delta_c Wilson (Lambda 4 / 2)   Delta_c surrogate L=1..4
    0.15    2.0e-3   / -                    none (free spin at every Delta)
    0.20    1.39e-2  / 1.18e-2              none
    0.30    0.106    / 0.091                none, none, 0.049, 0.073
    0.45    0.418    / 0.354                0.123, 0.285, 0.323, 0.330

At fixed rho J the surrogate's E_odd-E_even/Delta goes to a constant as Delta/D -> 0 (L = 4: -0.594, -0.204, +0.484, +0.853 at the four rho J). This is the zero-bandwidth behaviour of a level of weight W ~ Delta/D, so the transition sits at a critical rho J of about 0.3 instead of at Delta_c ~ 4 T_K. Wherever Delta << D the surrogate underscreens, at every L. For Delta >= 0.1 D the reference itself moves with Lambda: Lambda=4 and Lambda=2 differ by up to 0.08 Delta there, since A_Lambda is a low-energy correction. Lambda = 1.5 (Delta = 0.1 to 1, n = 15 to 26 sites, d22) moves only 0.003 to 0.02 Delta further from Lambda = 2, so it is the reference there. It was run at one maxm (128) and one length per point, neither varied, and there is no z-averaging. It does not reach the transition at rho J = 0.3, which lies below Delta = 0.1. Against it, the error of L = 4 is at most 0.036, 0.027, 0.039, 0.056 Delta at Delta = 0.1 for rho J = 0.15, 0.2, 0.3, 0.45, and at most 0.010 Delta for Delta >= 0.56. L = 3 is as good at rho J <= 0.2 (0.025) and worse above (0.083, 0.107 at Delta = 0.1). L = 1 and 2 are off by up to 0.53 and 0.29 Delta. At rho J = 0.45, Delta_c is 0.34 at Lambda = 1.5 against 0.330 at L = 4. So the surrogate is a quantitative model for Delta >= 0.1 D at L = 4, and above D/2 at any L >= 2. A fit of the relative deviation |1-g~/g|^2, which keeps W near one, was tried and dropped. It moved Delta_c at rho J = 0.2 to 8.4e-3 at L = 4, but put it 3.5 times low at rho J = 0.15, and it gave E_odd-E_even = 7.6 Delta at L = 3, above the bath's own gap.

Arguments. `surrogate_kondo_chain(N, J, Delta, L=None, D, t_b, J12, B, V, wc, fit=)`: L = None means 2 without a fit and the fit's own L with one. A fit passed in must match Delta, D, and L and wc when they are given, or ValueError is raised; before this check a fit at another gap was taken silently (`test_a_fit_made_elsewhere_is_refused`). `sector_energies(fc, sectors=None)` solves (0, 1) at B = 0, and every 2Sz from -(N+1) to N+1 at B != 0. That is 2N+3 warm-started solves on DMRG. With (0, 1) alone a field put E_odd 0.18 Delta off, since the lowest member of the doublet is at 2Sz = -1 (`test_field_solves_both_signs_of_sz`). `Sz_ground` is the smallest |2Sz| within 1e-10 max(1, |E0|) of E0, the rule of `ysr.subgap_energies`. Exact equality picked 2Sz = 2 on a ferromagnetic triplet whose 2Sz = 0 member was 6e-15 higher (`test_degenerate_multiplet_takes_the_smallest_sz`).

Sector solves. Every spin is a native spinful site with the penalty Upen (N-1)^2, so with N spins 2Sz = N + N_bath mod 2. H conserves the charge of each spin site, and a DMRG solve keeps the charges of its start. The v3 sector start (`sector_mps`, a sum of at most 16 random in-sector product states) had no component with all spins singly occupied at four spins. Both sectors stopped at E = +4.40 (L = 1) and +4.52 (L = 2), and at L = 3 the even sector stopped at +4.21 instead of -1.97. `_warm_sector_solve` first solves with a hopping 0.1 Upen between each spin site and its first bath site, then sweeps the true H from that state. `sector_energies` raises if sum_i <(N_i-1)^2> exceeds 1e-6. With a quarter of the sweeps in the warm stage, the odd sector of four spins at L=1 on v3 ended 1.2e-3 above ED instead of 4.7e-4, so the warm stage gets the full nsweeps. That case also converges slowly on v3 for another reason: it needs 80 sweeps for 3e-13 (maxm 256 at 20 sweeps did not help), while `"python"` reaches 1e-8 at 20. At L=3 the same sector is converged at 20 sweeps (N=4: 4e-13 to 80 sweeps; N=6: 2.9e-10). `"python"` excited states inside a sector (`nstates > 1`) were refused until 2026-12-26, since they ended Upen and 2 Upen above ED, with one or two spin sites at the wrong charge. The excited solves of `"python"` now mix noise into their first sweep and look for the levels of another conserved charge, and the levels agree with ED.

With no hopping between the baths (t_b = 0) each block [spin i, bath i] also keeps its fermion parity, and with J12 = 0 its 2Sz_i, and a DMRG solve keeps the block charges of its first sweeps. The hopping stage of `_warm_sector_solve` binds each spin into a singlet with its bath, so it put every block at 2Sz_i = 0. On the free-spin side of the uncoupled dimer (L = 3, Delta = 0.1, J = 0.6 and 0.65) the even ground state has halves 2Sz_i = +-1, and sector 2Sz = 0 came out 2.6e-2 and 5.3e-3 above ED in 18 and 19 of 20 draws on "python" and 10 of 12 on v3, with the parity of the ground state wrong and no warning. Since 2026-12-18 `_sector_solve` reads the block charges off the terms of H (`_block_coupling`: "none" with no term between blocks, "parity" with terms that move no single electron between them, "charge" otherwise) and chooses them before the solve. On "none" the energy of a sector is the least sum over splits of the 2Sz sector energies of the blocks alone, which ED gives exactly for a block of up to `BLOCK_ED_DIM` states (`_block_energies`, `_best_split`, a min-plus sum over the blocks), and the split is pinned by Upen sum_i (2Sz_i - q_i)^2 in the hopping stage and checked after the solve. On "parity" each assignment of block parities the sector allows is pinned in turn by Upen sum_i (1 - p_i P_i)/2 over all blocks but the last, with P_i the product of (1 - 2 n) over the modes of block i, and the lowest solve is kept. A split is not pinned there, since J12 mixes (1, -1) and (-1, 1). The checks on d22 are in `.claude/rules/kondo.md`; a cold sector solve of such a chain is not covered.

Dimer physics, by ED at L = 3, Delta = 0.1, D = 1, rho J = 0.45 (each spin screened, E_ysr = 0.443 Delta). Against arXiv:1008.1734 section VII: the two S=1/2 states (2Sz=1) stay exactly degenerate at every J12. The singlet of the two atomic spins comes down from 0.886 Delta at J12 = 0 and crosses the Kondo singlet between J12 = 2 and 3 Delta. The paper has 6 Delta at Delta/T_K = 0.86; the surrogate has no T_K, so only the order is comparable. At J12 = 10 Delta the odd states are at 0.944 Delta, near the gap edge Delta of odd L. The ferromagnetic triplet comes down much more slowly (0.28 Delta at J12 = -8 Delta, no crossing yet). At t_b = 0 the crossing is a true crossing for a plain reason: J12 moves no electron, so the parity of each bath is conserved. The Kondo singlet (both baths odd) and the singlet of the atomic spins (both even) cannot mix. Against arXiv:2203.15011: at V = 0 the two odd states do not split under t_b (to 1e-14 at L = 2). In the zero-bandwidth model of that paper, eq. A8, the splitting is t|u^2-v^2|, with u and v the amplitudes on the coupled site. Its eq. A1 would give |u^2-v^2| = 0.995 for V/Delta = 10, while the surrogate, where V enters as V W, gives split/t_b = 0.257. With V = 1, J = 1.5 (E_ysr = 0.290 Delta) the splitting is linear in t_b: 0.0257, 0.0514, 0.1027 Delta at t_b = 0.1, 0.2, 0.4 Delta, 0.2548 and 0.4960 Delta at 1 and 2 Delta. At t_b = 2 Delta the lower state is 0.040 Delta above the ground state, near the singly screened ground state of that paper.

STM. `get_stm_spectrum(fc, es, spin=i)` is `ysr.get_stm_spectrum` with the spin and the first site of its bath. TASK against ED (CVM, itself exact to 3e-11 against a dense Lehmann sum) is 2.8e-8 on the dimer when the ground state is gapped (first excitation 0.65 Delta), on both backends. Near a degeneracy the plain solve that the correlator uses mixes in the other parity: at a gap of 1.7e-3 the v3 energy was 1e-6 off and the spectrum 1.4e-2 of a peak of 7.35.

Chains, v3 on d22: L = 3, J = 1.5, V = 1.0, Delta = 0.1, t_b = 0.05, J12 = 0, nsweeps = 20, maxm = 128. Spectra on 401 points in [-0.5, 0.5] Delta (step 0.0025 Delta) with broadening 0.004 Delta and U = 0.3. The TASK Krylov size nkry has to grow with N. At N = 8 the default nkry = 100 gave six peaks for eight states, some at |eV| differing by up to 0.0125 Delta between the two bias signs. nkry = 300 gave all eight, at the same |eV| on both signs and at both spins, with the lowest on the sector value x. No nkry above 300 was tried. The earlier spectra on a coarse grid (step 0.025 Delta) at nkry = 100 for N = 6 and 8, and their maxm comparison, are withdrawn; N = 6 has energies only.

    N  x=(E1-E0)/Delta  sectors  plain gs  nkry  dI/dV end  dI/dV middle
    4  0.18629          372 s*   59 s      100   226 s      176 s
    6  0.17448          176 s    142 s     -     -          -
    8  0.16951          208 s    173-182 s 300   1712 s     1682 s

(* with nstates = 4 in the odd sector; 102 s for one state per sector.) The even sector agrees with the plain solve to 1e-12 at N = 4 (run 'chain') and 1.3e-12 at N = 8 (runs 'chain_fine' and 'chain_nkry'). The N YSR states form a band, 0.186 to 0.393 Delta at N = 4 and 0.170 to 0.410 Delta at N = 8. At N = 8 the band has the positions of a cosine band of 8 open sites to the grid step. Every state shows at every spin. At N = 4 the end/middle weight ratio is 0.39, 2.6, 2.6, 0.39 (both bias signs, 0.382 to 0.390 and 2.56 to 2.61), against sin^2(k pi/5)/sin^2(2k pi/5) = 0.382, 2.618, 2.618, 0.382 of the open-chain modes. So the lowest state is 2.6 times weaker at the end, not absent there. At N = 8 (end against spin 3) the ratio is 0.14, 2.7, 1.00, 2.3, 2.3, 1.00, 2.6, 0.14, against 0.121, 3.53, 1, 2.35, 2.35, 1, 3.53, 0.121. It agrees to a few percent except for k = 2 and 7 (2.7 against 3.5) and k = 1 and 8 (0.14 against 0.12). The tests are in `tests/test_ysr_surrogate.py`, and the example is `examples/kondo/ysr_dimer_surrogate`.

### 4.8h A spin chain on a superconducting island (`ysr.island_chain`)

`ysr.island_chain(ns, ni, n, ...)` puts a chain of ns spins 1/2 on an island
of ni sites with pairing put by hand, which hops (t_c) onto a normal Wilson
chain of n sites. It uses the encoding of `kondo_chain` with another bath:
one `Spinful_Fermionic_Chain_Native` of ns+ni+n sites. Sites 0..ns-1 hold the
spins as singly occupied penalized sites (Upen (N_i-1)^2, default
2(max(D, |t_island|, |eps_island|, |Delta|, |t_c|) + |JK| + |Js| + |B|)),
then come the island sites, which alone carry the pairing, and then the
Wilson chain. It lives on the native class and not on
`Mixed_Spin_Fermion_Chain` because only the native class has Sz sectors on
v3, `"python"` and ED (see the sectors paragraph of 4.1).

The chain stores the attributes the Kondo tools read:
- `fc.impurity`, the penalized sites.
- `fc.spin = ns/2`. The sector solvers read it as "2*fc.spin penalized
  sites"; it is not the total spin of the chain.
- `fc.tip_spin = ns-1`, the default spin of the tunneling vertex, which
  `impurity_spin` reads first.
- `fc.channels = [island, wilson]`; the vertex takes its electron at
  `channels[0][0]`.
- `fc.bdg_params`, the single-particle problem at JK=0. `fc.qp_gap` and
  `zaverage.bdg_poles` are computed from it, and both BdG helpers take one
  pairing per site, byte-identical for a scalar. `fc.island_gap` is the same
  for the isolated island.

The chain never sets `fc.impurities`, which would route it through the
surrogate code. `subgap_energies` refuses it and `island_energies` takes its
place; the two share the sector loop `_sector_ground_energies`.
`parity_ground_state` gives `E_parity` in place of `E_ysr`. The metal is
gapless, so E_parity is a finite-size level of the Wilson chain and not a
YSR energy, and `fc.reaches_gap` is always False. At eps=0, `fc.qp_gap`
alternates with the parity of ni+n, and it is much smaller when ni+n is odd
(7.5e-3 at ns=4, ni=2, n=7, against 1.0e-1 at n=6), since then a zero mode is
gapped only by its weight on the island. The warning of `island_energies` is
one-sided: it fires only for an even ground state with E_parity > 1.05
qp_gap. An odd ground state bound by the Kondo exchange is about 1.06
qp_gap below the even one on a 5-site chain (ns=2, ni=1, n=2, JK=1), and that
is physics, not a failed solve.

`broaden_poles` takes `gap=0.0` only on island poles, since its xi mapping
assumes a uniformly paired chain; this is documented, not enforced.
`zaverage_stm_spectrum`, `bdg_chain_dos`, `subgapscan` and `surrogate` build
their own chains and never see an island chain.

Every DMRG sector solve of an island chain, on `"python"` as on 3, starts from
the warm stage of `_seed_impurity_charge`, followed by the charge check.
Without the seed, a `"python"` sector solve on 16 sites (ns=4, ni=2, n=10)
stopped with a spin site empty or doubly occupied: the in-sector start of
`pyitensor/sector.py` can drop the configuration with one electron on every
spin site, and no term of H brings it back. `kondo_chain` with S=1/2 on
`"python"` has no seed and could stall the same way on a long chain; not
tested. On `"python"` the restarts of `nrestart` are identical, so `spread`
is 0 there by construction. At Delta=0.02 on 7 sites, `"python"` with 20
sweeps got the ground-state parity wrong with spread 0, and 40 sweeps got it
right (pinned against ED in `tests/test_ysr_island.py`).

On the mean mesh, t_c*sqrt(A_Lambda) stands for the continuum t_c: one
square root, because Gamma = pi rho t_c^2, checked on the width of a
resonant level to 1%. At L=16 (ns=4, ni=2, n=10, maxm 64, nsweeps 16)
`"python"` and v3 agree to 2e-7 in the sector energies; that is agreement
between backends, and both are about 2e-6 above the exact energy at JK=0. TASK
on 16 sites needs nkry of about 300 for lines of width 0.03: 100 steps, the
default until 2026-12-25, were 1.5e-2 of the peak away on both backends.

The cross-check builds the same Hamiltonian on `Mixed_Spin_Fermion_Chain`
(spins as spin sites, no penalty): on two 8-site geometries the ED ground
energies agree to 3e-15, the sector energies of `island_energies` agree with
the mixed chain's ED restricted to total 2Sz to 2e-14, and every DMRG sector
energy (B=0.05, both backends) agrees with ED to 4e-12. The mixed encoding
needs more bond dimension: at ns=2, ni=2, n=4 it stays 4.3e-9 above ED at
maxm 64 from 30 to 60 sweeps and reaches 3.4e-12 at maxm 128, while the
native encoding is at 1e-14, since a fermion location there is two DMRG
sites and the bond between its up and dn modes carries up to twice the
Schmidt rank. STM spectra were not compared across
the encodings: a single-C vertex differs by a Jordan-Wigner string of
(-1)^ns between the two layouts. One thing that differs between the two
sector loops: `_sector_ground_energies` tests `mode == "DMRG"`, while
`paritystate._solve_sector` tests `c.get_mode(mode=mode) == "DMRG"`; they
differ only for a chain routed to ED.

`tests/test_ysr_island.py`, `examples/kondo/spin_chain_on_superconducting_island`.

### 4.8i A spin chain on a metal, with the bath on any spin (`ysr.spin_chain_on_metal`)

`ysr.spin_chain_on_metal(ns, n, site=...)` is a Heisenberg chain of ns spins
1/2 whose spin `site` is Kondo coupled to the first site of a normal Wilson
chain of n sites. It uses the encoding of `island_chain` with no island and
no pairing: one `Spinful_Fermionic_Chain_Native` of ns+n sites, the spins on
sites 0..ns-1 as singly occupied penalized sites, the Wilson chain on sites
ns..ns+n-1. With `site = ns-1`, the default, it is `island_chain(ns, 1, n-1)`
with the island site taken as the first Wilson site and Delta=0, term by
term.

With `site` in the middle the geometry is a T junction: the spin chain is
one line and the Wilson chain hangs from one of its spins. The site order
does not change with `site`. The Wilson chain always comes after all the
spins, and the Kondo term jumps over the spins site+1..ns-1. A site's
position is its label, so `fc.Sz[i]` is spin i for every `site`.

Why this order. An order cannot change a number, only the bond dimension a
number needs, and that is set by the entropy at each cut, where the
entropies of the bonds that are cut add. Three orders were compared on v3
(Js=0.5, JK=1, Lambda=2, 20 sweeps, one BLAS thread):

- linear, the one in the code;
- interleave, the spins 0..site alternating with the reversed Wilson chain,
  so that every term has range 2 at most;
- fold, the reversed Wilson chain, then the spin `site`, then the two arms
  of the spin chain alternating, also range 2 at most.

On 15 spins and 21 Wilson sites with the bath on spin 7, the energy above
the lowest one found:

| maxm | linear | interleave | fold |
|---|---|---|---|
| 32 | 8.0e-4 | 1.9e-2 | 6.8e-4 |
| 64 | 5.2e-5 | 2.7e-3 | 4.1e-5 |
| 128 | 2.4e-7 | 3.5e-4 | 0 |

On 7 spins and 13 Wilson sites with the bath on spin 3, against the energy
at maxm=256 (linear and fold agree there to 1e-11): 9.6e-6, 4.3e-4 and
9.6e-6 at maxm=64, and 9.8e-8, 1.6e-5 and 9.8e-8 at maxm=128. So the
interleave needs about 2 times the bond dimension on 7 spins and between 2
and 4 times on 15, and linear and fold are tied. With the bath on spin 1 of
7, where linear jumps 5 spins, linear and fold are still tied (1.0e-9 apart
at maxm=128).

The total spin of the ground state depends on `site`, and the runs above
are all on one side. On an odd chain the spins of odd index point against
the total spin of the chain, so their exchange with the metal acts as
ferromagnetic, and the ground state is a triplet: S_tot^2 = 2.000 with the
bath on spin 1 of 3 and on spins 1 and 3 of 7 (n odd), against 0.000 on
spin 2 of 3 and of 7, where the metal screens the chain. Spin 3 of 7, spin
1 of 7 and spin 7 of 15 are all triplets. The screened case was run
afterwards, 7 spins and 13 Wilson sites with the bath on spin 2, against
the lowest energy at maxm=128: 1.1e-5, 3.7e-4 and 9.6e-6 at maxm=64, and
5.8e-9, 4.9e-6 and 0 at maxm=128, for linear, interleave and fold. So the
ranking is the same there. The cut between the spins and the Wilson chain
carries 0.83 in that case, and the jumped spin bonds 0.8 to 1.4.

The entropies say why. Every bond of the Wilson chain carries 1.2 to 1.6,
along the whole chain. The cut between all the spins and the Wilson chain
carries 0.51 on 7 spins and 0.66 on 15, and a spin bond 0.4 to 0.7. A
jumped spin bond of the linear order carries 0.7 to 1.3, a cut of the fold
0.7 to 1.3, and a cut of the interleave 1.5 to 2.2, a spin bond plus a
Wilson bond. Do not interleave the Wilson chain with anything.

Checks of the measurement: on ED the three orders give the same energy to
1e-15 and the same dI/dV to 1e-11, and the interleaved order at JK=0
converges to the Heisenberg energy plus the free Wilson chain (1.4e-6 above
it at maxm=128 on 7+13 sites), so no weak channel of the range-2 hoppings
is lost.

Open. Linear and fold are tied in energy, and their dI/dV on the middle
spin was compared once (7+13 sites, maxm=64, TASK with nkry=200, broadening
0.03): equal to 3e-3 of the peak for |eV| < 0.5, to 9e-3 below 0.8, and up
to 9e-2 apart above |eV| = 1. No second nkry was run and the missing weight
was not read, so which one is closer there is not known. That chain has
the bath on spin 3 of 7, a triplet ground state, and the two solves can
stop at different states of the triplet, whose tangent spaces differ; this
is a candidate for the difference and was not tested. The cost of the
linear order grows with the number of spins it jumps, so for a chain that is
mirror symmetric the cheaper of `site` and `ns-1-site` is the larger one;
the builder does not mirror the chain by itself, since that would break
position = label. Only this parameter set was measured: a weaker JK and a
longer Wilson chain were not.

The chain stores what `island_chain` stores, without `fc.island`:
`fc.impurity` (the penalized sites), `fc.spin = ns/2`, `fc.tip_spin = site`,
`fc.wilson`, `fc.channels = [wilson]`, `fc.Delta_sc = 0`. The metal has no
gap, so `subgap_energies`, `island_energies` and `parity_ground_state`
raise on it, and a plain solve gives one state of the ground multiplet (a
singlet, a triplet, or a doublet for ns+n odd, see above). The spin-summed
dI/dV is a scalar under spin rotation, so it is the same for every state
of a multiplet; `test_ysr_spin_chain_on_metal.py` has it to 1e-12 against
ED on the triplet of 3 spins. A gapped bath (Delta != 0) is not offered here: its sector
helpers assume the first bath site is site ns, which this order keeps, but
nothing was tested.

`tests/test_ysr_spin_chain_on_metal.py` pins the reductions, the mirror
symmetry between `site=0` (the Kondo term jumps the whole chain) and
`site=ns-1` (a plain chain), the same junction written by hand in another
site order, and the middle spin against ED on `"python"` and 3 (energy to
1e-14, TASK spectrum to 4e-12 on 6 sites).
`examples/kondo/spin_chain_on_metal_site_resolved`.

### 4.8j The STM spectrum by NRG, with a DMRG head (`nrgspectral.py`, `nrgmps.py`)

Two modules and one dispatch. `nrgspectral.py` is the numerical
renormalization group with the complete basis of discarded states and the
full density matrix, built on `nrgthermo`'s `_components` and
`_block_hamiltonian`: a `StartShell` (every eigenstate of the first shell
by label (Q, 2Sz), f of its last site, the creation-like operators and
their anticommutators), the forward pass `iterate` (with the stop rule at
the fixed point), the backward pass `density_matrices` and the Lehmann sum
`spectral_poles`. By default (`store="lean"`) `spectral_poles` has
`iterate` trim every shell but the last to what the backward pass reads
(`_Lean`: the kept columns of the eigenvectors, the kept-discarded blocks
of the operators, the discarded part of the backward step at T > 0) and
runs its own backward pass on them (`_lean_density`, `_lean_poles`);
`store="full"` keeps every block and is the reference route
(`docs/new_methods/impurity_cluster_nrg/README.md` section 6a). `spin_cluster_shell` builds the exact first shell of ns
spins and the first Wilson site by dense diagonalization (up to 10 spins);
`chain_poles` and `stm_spectrum` run it on a Wilson chain and average
twists, on spin multiplets by default at B = 0 (`su2="auto"`); `curve` and
`thermal_didv` turn poles into a curve at T = 0 and T > 0. `nrgmps.py`
builds a `StartShell` from a DMRG state instead:
`head_state` solves the chain in a sector and promotes it, `Export` holds
the left isometries in a real gauge and contracts any operator of the left
block with the MPO the backend exports (the arrays TASK uses), and
`handover_shell` grades the basis by N and S^z and writes the block
Hamiltonian, f and the tip vertices in it. `head_tail_poles` joins the
tail below the scale of the hand-over with `head_task_poles` (one block
Krylov space of TASK from the four starts) above it, by default with a
cosine fade in log|w| over a factor Lambda on each side of the hand-over
scale (`join_share`, `join="fade"`; `join="cut"` is the step).

`ysr.get_stm_spectrum(fc, es, submode="NRG")` dispatches to
`nrgmps.get_stm_spectrum` before any of the TASK code, and refuses
`site`, `delta` and a `mode`, and `imp` on one Wilson chain: the tip sits on `fc.tip_spin` and the first
Wilson site, and the broadening is the log-Gaussian kernel. The twists
other than fc's are rebuilt by `twin_chain` from what the ysr chains
store: `fc.wilson_chain = (eps, t)` and `fc.wilson_params` (Lambda, D, z,
mesh), both added for this route, `fc.J_chain`, `fc.Js`, `fc.B_imp` and
`fc.tip_spin`. A chain built with `wilson=` by hand has no
`wilson_params` and takes `nz=1` only. Backends: "python" and 3 (the
export and the sector solve); a `julia_live` chain is copied to "python", with
a warning (`twin.session_chain`).

`head="exact"` on spins 1/2 with one Wilson chain is
`nrgspectral.spin_cluster_shell`. Every other normal chain of ysr goes to
`ysrtk/metalnrg.py`: `Metal(fc)` reads the record of the builder (the 2S of
every spin, the levels, the contacts, `fc.lead_mesh`, `fc.shared_metal`),
`start_shell` writes the dense start shell of the spins, the levels and the
first site of each of the K = 1 or 2 Wilson chains, and `exact_poles`
runs `nrgsu2.spectral_poles` when H keeps the total spin and
`nrgspectral.spectral_poles` otherwise. For K = 2 the step is
`"interleaved"`, with the twist z + k/(2K) of channel k, and there is no
stop rule: each chain ends at 1e-12 D. Such a run costs much more than one
chain at the same accuracy, so `keep` is 2000 by default and the first mesh
is run again at keep/2 (`keep_check`), which warns above 5% of the peak. The
start shell is capped at 2048 states.

Spin-orbit coupling (`E=` and `DM=` of the builders, 2026-12-28; the record is
`fc.E_aniso` and `fc.DM`, and `ysr.conserves_sz` reads it). With E the labels
of the exact NRG hold 2Sz modulo 4 (`info["spin_mod"]` of the start shell, and
the pair of moduli of `nrgthermo._shifted`). A DM vector along z is removed by a
rotation of each spin together with its metal (`Metal.angle`), which leaves
an XXZ bond, and `rotate_pairs` puts the phases back on the transverse cross
spectra. `Metal` refuses the chains where no such rotation makes H real: a
vector not along z, two spins on one metal, and E on several spins next to a
DM. The sector tools solve the two fermion parities
(`ysr._set_spin_sector`), and the NRG tail of a DMRG head refuses both terms.

A chain with a spin above 1/2 (`spin_chain_on_metal` and
`anderson_spin_chain` with `S=`, 2026-12-27) is a `Mixed_Spin_Fermion_Chain`
with one site per spin and no penalty (`ysr.spins_are_sites`), on every order
and every kind of lead. `metalnrg.py` also has two more readers of the same
start shell, for every chain it takes. `spin_spectra`
(`ysr.get_spin_spectrum`) puts S^z and S^+ of each spin, or the charge
pseudospin of each level, in the place of the tip vertices and assembles the
curves of `nrgspectral.spin_correlations`, or on superconducting leads those of
`nrgpairing.gapped_spin_spectrum`. `thermodynamics`
(`ysr.get_impurity_thermodynamics`) reads the shells with
`nrgspectral._ShellReader`, the body of `channel_thermo`, minus the free
chains, whose levels are sqrt(xi^2 + Delta^2) with a pairing. The curve at T
(`_ShellReader.curve`) is that of the isolated impurity, read at T itself
(`metalnrg.isolated`, the start shell with no coupling to the metal), plus what
the metal adds. The second part goes, in every family of shells (even or odd, one
chain), through the values of the shells at their own T_N = omega_N/beta_bar and
their first two derivatives in ln T, by the polynomial of degree five between
two neighbours. A level of the impurity then has its own Boltzmann factor, and a
decoupled spin is exact. No shell is read away from its own T_N. Above it the
states cut before it are missing, and below it the levels of the finite chain
freeze out. Both were tried: 0.03 off in S_imp on a plateau with two chains and
keep 2000, and 0.03 in C_imp at the Kondo temperature with Lambda = 4, where
the polynomial is within 3e-4 and 0.003 of the curve at Lambda = 2.
Until 2026-12-27 the rows were joined by lines over a factor Lambda in T:
S_imp of a free spin in a field was 95 percent too high at T = B/5 and
Lambda = 4, equally on all twists.

omega_N/T, which is `beta_bar`, is chosen at every T, the same for all twists
(`metalnrg.beta_bars`). It is 1.5 where the states cut are negligible. Below
Lambda = 2.8 it goes up where they are not, to 3 sqrt(2)/Lambda at most. With 2.1
everywhere at Lambda = 2, a T of 0.3 D was on chains of one to three sites, and C
of a Kondo spin with J = 0.8 was 0.23 off (0.01 now). A different `beta_bar`
on every twist was tried too. It is worse (0.04 at J = 0.8), since the
average over the twists then does not cancel the finite chains.

At high T the curve is that of whole chains (`metalnrg.whole_chains`,
2026-12-28): the longest Wilson chains with at most `FULL_STATES` = 16384
states, none cut, read at T itself, which is allowed since no state is missing.
The error is 0.1 times the change with the last site, plus, with one or two
twists, half of the change with the twists in between (the oscillation of the
mesh: 0.15 in C_imp with one twist at Lambda = 4 and Gamma = 0.3 D). The whole
chains carry every T above the one where the first part is 0.3 `MESH_TOL`, with
a fade over a factor 1.35 (T above about 0.3 D at Lambda = 2 and 0.2 D at
Lambda = 3 for a broad level on one metal). This costs 4 to 8 s for four
twists. There is no upper limit in T. Where the shells end before that error is
reached (two spins 1 with a metal each have one or two sites per metal) the
whole chains start at the end of the shells, and the call warns. `mesh_error`
is low there: on two free levels with a metal each (Lambda = 2) C_imp is 0.18
off for an estimate of 0.08 at 0.45 D, and 0.031 off for 0.024 at D. An
impurity of more than 1024 states on one metal, or 64 on two (a quarter of that
with E or a gap), has no whole chain of two sites, and T above the shells is
refused. With E the estimate leaves out the moment. The shells at omega_N = 1.5
T left 0.02 in C_imp of a level with Gamma = 0.3 D there, which their estimate
had as 0.006, and they refused T above 0.38 D. A chain given by hand and a call
with `beta_bar=` keep the shells.

`mesh_error` (`metalnrg._mesh_error`) is the largest of three estimates, and it
warns above `metalnrg.MESH_TOL`. The first is the change of the curve at
beta_bar/sqrt(2), on longer chains, minus twice their certificates of the states
cut. It holds the finite chains. The second is the change at beta_bar sqrt(2),
on shorter chains with fewer states cut, up to `CUT_REACH` times the
certificates of the curve itself. It holds the states cut from the curve, which
the first one cannot see: C was 0.09 off on one twist with 200 states and no
warning. One twist keeps the log-periodic oscillation of its mesh (0.10 in C at
Lambda = 4), which the lines had smeared, and the average over two twists or
more removes most of it (0.01). The first estimate was up to 3.4 times too small
for it, so with one twist half of the change on shorter chains counts too.
At Lambda = 2 and T of 0.1 to 0.3 D the finite chains ring by up to 0.04 in C
(two twists, keep 500, a level with Gamma = 0.3 D). The longer chains are cut
there, so the two estimates had 0.006. A third one, `RING` = 0.2 times the
largest change on shorter chains within 0.5 in ln T, bounded by the change on
longer ones, covers it: on 41 runs (levels with Gamma of 0.005 to 0.3 D and Kondo
spins, Lambda = 2 to 4, keep 200 to 900, T of 0.002 to 1.5 D) every error above 0.02
had an estimate above 0.02, and two runs with an error below 0.01 had one of 0.04.
The numbers of the 209 runs below are from before this third estimate.
On 209 runs of resonant levels and Kondo spins (Lambda = 2 to 4, one to four
twists, keep 200 to 2000), 98 had an error above 0.02 somewhere in T. It was at
most 2.3 times the largest `mesh_error` over T, and two of them, of 0.022 and
0.023, had no warning. With keep 500 or 600 at Lambda = 2 and T above
0.2 D the estimate can also be five times too large.

Why the hand-over is cut from a sector state. The labels of the tail are
the eigenvalues of N and S^z of the block in the left basis, which are
integers only when the state has a definite total N and S^z; a plain solve
of a degenerate multiplet is an arbitrary member of it. The parity of the
tail's Jordan-Wigner sign is that of N of the whole block, singly occupied
spin sites included, which is the ordering of the backend's own strings.
The measurements behind every default are in
`docs/new_methods/kondo_nrg_mps/README.md` and the rules in
`.claude/rules/kondo.md`.

A fermionic cluster as the impurity. `nrgspectral.py` also takes a
cluster of interacting orbitals as the first shell:
`dense_cluster_blocks` and `fermion_impurity_shell` turn its
eigenstates, labelled (Ne - qref, 2Sz), into a `StartShell` whose f is
the hybridizing orbital d = sum_i v_i a_i, and `impurity_poles` and
`impurity_didv` add the Wilson chain with tD = `bath_hopping(Gamma)`.
These are pure NumPy, with no backend. `nrgclustermps.py` replaces the
exact cluster by an MPS head: `cluster_head_chain` puts the cluster and
the first nh Wilson sites on one `Spinful_Fermionic_Chain_Native`,
`charge_scan` solves it in the sectors Nf = n0 - 1, n0, n0 + 1, each
one `starts` times from a new random start (2 by default: once at the
scan bond dimension and once at `maxm`), keeps the lowest solve of each
sector at `maxm` and takes the lowest sector as the head. Several starts
are needed because a sector solve of such a head has more than one fixed
point: a solve can stop in an excited state of its sector, as far above
its lowest state as the next sectors are. The solves and their spread
are kept in `head_scan`, the spread goes into the warning on the order
of the sectors, and the states at `maxm` are the ones that join the
hand-over basis at T > 0. `handover_shell` writes the start shell in the
left basis of the bond at
the Wilson site k0 through `nrgmps.Export`, and `tail_poles` and
`head_tail_poles` run the tail, with TASK on the head above the
hand-over. `cluster_poles` and `cluster_didv` are the public calls,
parallel to `impurity_poles` and `impurity_didv`. Backends: v3 and
"python"; `julia_live` takes "python" with a warning, and v2, with no sectors,
is refused before the chain is built. The forward pass of the tail can
run on a device: `spectral_poles(device=)` and `iterate(device=)` take
the object of `nrgdevice.get_device` (PyTorch, "torch" or "torch:cpu",
float64), which does the eigh of the blocks, the products of `_carry`
and `_site_f` and, with binned poles, the trim, the backward pass and
the Lehmann sum, while the control flow, the truncation and the lean
store stay on the host. The design and
the measurements are in `docs/new_methods/impurity_cluster_nrg/`
(`README.md` and `mps_gpu_plan.md`).

The exact first shell takes the cluster as matrices in a Fock basis. The
old user guide gave this example, a half-filled Hubbard dimer:

```python
import numpy as np
from dmrgpy import nrgspectral
U, t12 = 1.0, 0.1 # a half-filled Hubbard dimer
Z, a = np.diag([1.0, -1.0]), np.array([[0.0, 1.0], [0.0, 0.0]])
c = [] # c[2i] is orbital i with spin up, c[2i+1] with spin down
for j in range(4):
    m = np.ones((1, 1))
    for o in [Z]*j + [a] + [np.eye(2)]*(3 - j):
        m = np.kron(m, o)
    c.append(m)
cup, cdn = c[0::2], c[1::2]
H = sum(U*(cu.T @ cu) @ (cd.T @ cd) - 0.5*U*(cu.T @ cu + cd.T @ cd)
        for cu, cd in zip(cup, cdn))
H = H + t12*sum(x[0].T @ x[1] + x[1].T @ x[0] for x in (cup, cdn))
E, F, ops = nrgspectral.dense_cluster_blocks(H, cup, cdn, v=0,
                                             tips={"end": 0, "far": 1})
start = nrgspectral.fermion_impurity_shell(E, F, ops, mu=0.0)
es = np.linspace(-0.3, 0.3, 121)
es, didv, info = nrgspectral.impurity_didv(es, start, 0.05, 1e-3, nz=2,
                                           b=0.6, keep=400)
# didv["end_up"] and didv["far_up"]: dI/dV above each orbital
```

The cluster has to fit in memory with all its eigenstates, and the first
cut by `keep` is where the NRG is least accurate, since the cluster
scales and the first Wilson hoppings are not yet separated. The MPS head
avoids both. The keywords of the two routes that the guide no longer
lists:

- `keep0`: the states kept on the start shell. In `impurity_poles` and
  `impurity_didv` the default is None, the whole cluster, and a number
  cuts it there, which is cheaper for a large cluster but drops its high
  states (a `RuntimeWarning` names `keep0` when the dropped states carry
  more than `START_CUT_TOL` of the exchange weight). In
  `nrgspectral.spectral_poles` itself the default is `"keep"`
  (`KEEP0_SAME`), the cut by `keep`.
- `starts` (MPS head): see above. Raise it when a warning says that the
  solves of a sector differ.
- `sector` (MPS head, default None): fixes the sector of the head, an
  int Nf or a pair (Nf, 2Sz) with 2Sz >= 0, counted over the cluster and
  its `nh` Wilson sites. Only its charge neighbours are then scanned. By
  default each twist takes its own lowest sector; give it when two
  twists land in different sectors.
- `k0`, `nh` (MPS head, defaults 2 and 14): the Wilson site where the
  NRG takes over and the Wilson sites in the DMRG head. A later `k0`
  needs a larger `maxm`.
- `info=True` (`cluster_didv`): also returns the checks, the info of
  each twist, `"twist_scatter"`, `"sectors"` and `"converged"`. The
  zero-bias values of the twists should agree; above
  `TWIST_SCATTER_TOL` = 0.05 a warning says whether to raise `keep` and
  `maxm`, or `nz` (or `Lambda`, or give `sector=`).
- `device="torch"` (both routes): needs PyTorch with CUDA (the extra
  `dmrgpy[gpu]`); without them it runs on the host with a
  `RuntimeWarning`.
- `nrgclustermps.didv_from_twists(es, results, T=None, b=0.6)`: the
  second half of `cluster_didv`, the average over the twists of a list
  of `cluster_poles` results, one per twist z = k/nz, in any order. For
  a large cluster each twist takes hours, so the twists can run as
  separate jobs and be averaged afterwards.

`nrgsu2.py` runs the exact-shell route on spin multiplets when the start
shell has the spin symmetry (zero field). Its builders are those of
`nrgspectral` plus the total S^+ between the eigenstates;
`nrgsu2.multiplets` checks the symmetry, raises `SU2Error` (a
`ValueError`) without it, and keeps one highest-weight state per
multiplet with the reduced elements of every operator. `iterate`,
`spectral_poles` and `impurity_poles` are those of `nrgspectral` on the
blocks (Q, 2S), with keep counted in states and the result in the same
`NRGSpectrum`, so the poles of the two routes are equal to roundoff.
Its private helpers in `nrgspectral` (`_truncate`, `_Collector`,
`_last_omega`, `_later_hoppings`, `_logsumexp`, `_without_discarded_pairs`)
are shared, so a change of the truncation, of the mesh rule or of the stop
rule there goes into `nrgsu2` too. The stop by `stop_omega` needs omega_N
and every later hopping at or below it (`_later_hoppings`), since the
hopping of a weakly coupled bath is small while the chain after it is not.
Not offered: the device and the storage modes
"full" and "disk".

`nrgspectral.impurity_poles` and `impurity_didv` take it by default since
2026-12-18, and `chain_poles` and `stm_spectrum` since 2026-12-23,
`su2="auto"`. The exact head of `nrgmps.get_stm_spectrum` keeps the abelian
route. The shell carries the total S^+ as `StartShell.Sp`:
`dense_cluster_blocks` returns its E as a
`ClusterEnergies`, a dict with the attribute `Sp`, and
`fermion_impurity_shell` takes it from there or as `Sp=`, so the calls
of the public builders need no change. `_su2_route` decides: no `Sp`,
or a shell that fails a check of `nrgsu2.multiplets` (a field), is the
abelian route with no warning; a shell with the symmetry and a keyword
of `spectral_poles` that `nrgsu2` does not serve (`_SU2_SERVED`:
`device`, `store` other than "lean", `shells`, `flip=False`) is the
abelian route with one `RuntimeWarning`; anything
else converts once and runs `nrgsu2.impurity_poles`, which computes
`start_cut` itself, so the abelian copy of it never runs on that route.
`su2=True` raises where "auto" falls back, and `su2=False` is the old
code path. `impurity_didv` decides once and hands the `SU2Start` to
every twist. The result has `su2` (the route). Its `spectrum` and
`labels` are those of the abelian route on every route:
`nrgsu2.member_spectrum` expands each multiplet of the last shell into
its members, (Q, 2Sz) in sorted order, the energies of each label in
ascending order. On the route on multiplets `flip` is None, `store` is
"lean", and `nkept_multiplets` and `checks` are there too. A test of
the abelian internals (the carry, the sliced products, the device) has
to pass `su2=False`, or it compares the multiplets with themselves.
The derivation, the checks and the timings are in
`docs/new_methods/su2_nrg/README.md`. One, two and three baths take
the route on multiplets alike.

The flip average of the abelian route. `fermion_impurity_shell` and
`_flip_symmetric` average the spectra of 2Sz and -2Sz only when the spin
flip is a symmetry of the shell with all its bath orbitals. `_flip_defect`
compares moments of $|M|^2$ over the energies, for the bath orbitals, their
combination and its products, with those of the flipped ones, and
`FLIP_BATH_TOL` = 1e-8 is the bound. So it needs no grouping of degenerate
levels, and it does not see a common phase. Equal spectra of 2Sz and -2Sz
are not enough: in a staggered field they are equal by a flip that also
exchanges two orbitals (`tests/test_audit_2026_12_23_nrgflip.py`).

Several baths. A `StartShell` holds the annihilator of each bath
orbital, `F`, `F2` and `F3` (`nrgspectral._baths` lists them, and
`channels` counts them). `dense_cluster_blocks(v2=, v3=)` and
`fermion_impurity_shell` build them, and `impurity_poles` takes Gamma
as a pair or a triple. Each bath is its own Wilson chain. Two chains
take either step, the step of 16 states ("pair", the default) or the
interleaved NRG with a cut after every site; three chains take only the
interleaved step, which is also the default there (`_default_step`).
The interleaved chains have the twists `channel_twists(z, K)` and
`merge_chains` merges any number of them by scale: the next site is the
one of the live chain with the largest incoming hopping, the lowest
channel on a tie. `iterate` reads the channel of each site from a list.
The new site's annihilator carries the sign (-1)^Q of the old shell,
the annihilator of the last site of each other live chain is carried as
O x 1, and a chain whose last site is behind is dropped, so its
annihilator is no longer carried (`nrgsu2.iterate` does the same on
multiplets). `n` may be one length per chain on the interleaved step,
for instance `n=(n, n, n3)`: the short chain is the first n3 sites of
the long chain at its twist, so every shell before its last site is the
one of the full run, and after it the run goes on with the other
chains. The bath of that orbital is then a finite chain, with discrete
levels below about D Lambda^(-n3/2). The measurements are in the
section "Three baths" of `docs/new_methods/impurity_cluster_nrg/`.

Adaptive broadening (`docs/adaptive_broadening_plan.md`, after Lee and
Weichselbaum, PRB 94, 235127), the default of `impurity_didv`,
`stm_spectrum`, `shared_bath_didv` and `nrgmps.get_stm_spectrum` since
phase 5 (`adaptive="auto"`). Every pole gets its own
log-Gaussian width b_k = max(b clip(r), min(b, max(b_min, omega0/|w|))),
from its sensitivity r = |dE/dx|/|w|, x = z ln(Lambda): a pole that
follows the mesh has r = 1 and keeps b, a pole that physics pins moves
less with the twist and is narrower. Three pieces carry it.

- The slopes. `wilsonchain.wilson_chain_dz` gives the derivatives of a
  chain in x (z = 0 taken as z = 1 from below, a z within the step of 1
  from below too, every other twist central). `iterate(dz=, seed=)`
  carries dH/dx through the shells on the abelian route
  (`_shell_slopes`): in the product basis it is the kept block of the
  previous shell plus the site terms, written as
  BD + diag(deps N - c h0) + c H with c = dt/t, so only the product of
  the kept block with the eigenvectors is of the size of the block. Each
  shell gets d = <a|dH/dx|a> of all its states, centered on its ground
  state and averaged over (Q, 2Sz) and (Q, -2Sz) at B = 0, and the kept
  block U_K^T dH/dx U_K goes to the next shell. A start shell that holds
  a Wilson site takes the seed deps_0 N_0 (`_start_slopes`).
  `impurity_poles`, `chain_poles` and `channel_poles` build dz and seed
  from their chains (`_chain_derivatives`, `_site_dz`, `_merge_dz` for
  the interleaved plan), or take `wilson_dz` with `wilson`.
- The cells. `_Collector(cells=True)` splits each frequency bin into
  `R_BINS` geometric bins of r clipped to [`R_MIN`, `R_MAX`], kept sparse
  by integer key (`_Cells`): sum W, sum |W|, sum |W| ln|w| and sum |W| ln r.
  A cell is one pole at the |W|-weighted mean of ln|w| with r the
  |W|-weighted mean of ln r, so all r = 1 gives r = 1 exactly, and summed
  over r the cells hold the bins of the fixed route. `cell_set` gives the
  cells of a block pair, which its operators share, as they share `index`
  on the fixed route. By default it is a `_CellPoles`, and a numba loop
  (`cell_sum` of `ysrtk/cellkernel.py`) adds the poles to a dense table of
  the collector, which `_Cells.flush` turns into keys and sums. With
  `CELL_LOOP = False`, or on a mesh with a gap, it is the `_CellIndex` of
  `cell_index`, the NumPy route, with the same bins. `_Lean` bins the
  discarded pairs at T > 0 in the forward pass with the slopes of their shell (`cells=True`), and `absorb` maps
  the cells of a growing collector onto the mesh. Without dz, or without
  adaptive, every collector is the fixed one and the route is that of
  before bit for bit.
- The kernel. `zaverage.broaden_poles` takes one b per pole, and then
  `_half_line_density` sums each pole only over the points within
  `KERNEL_CUT` of its widths (`_sparse_half_line_density`, in chunks of
  `SPARSE_ENTRIES`), with the entries of the fixed kernel at the width
  of that pole, its crossover h included; `_half_line_kernel` keeps one
  width, and from `NUMBA_ENTRIES` points times poles on it is summed
  within the same cut (`sparse_sum` of `ysrtk/sparsekernel.py`, the same
  loop as for one width per pole), equal to the full kernel to rounding.
  `_tip_convolution` sorts the poles by width into grids of step 2^j T/64,
  j = 0 to 4, each summed by `_grid_convolution`; a sum below `THERMAL_SPLIT`
  entries uses one grid. `broaden`, `thermal_didv`, `curve` and
  `curves` take `sens` and `b_min` (`adaptive_widths`); `curves` takes the union of the pairs
  (omega, sens). `thermal_didv` convolves every pole with -f' below
  the cut max(`THERMAL_FAR`, `NARROW_FLOOR`/b) T (`_thermal_cut`, 240 T at
  b = 0.15), where the fixed kernel is at least `NARROW_FLOOR` = 36 T wide;
  the continuum of a gapped bath has the same cut, counted from the gap
  (`nrgpairing._thermal_continuum`). Above the cut only
  the poles with b_k < b that are narrower than that kernel at the cut
  are convolved (`_narrow_poles`), at the biases
  near them (`_near_narrow_poles`), on the union of the windows of those
  biases (`_tip_convolution`), and reads the other poles as they are; such
  a pole is off at its own peak by at most about (pi^2/3)(T/width)^2,
  2.5e-3 at `NARROW_FLOOR` = 36. A pole narrower than `THERMAL_LINE` steps
  of the grid of T/64 enters as W(-f'(w-V)), W its weight (`_line_poles`),
  only when no share of it is wider than `THERMAL_SPAN` T. At omega0 = T/4
  and the usual b there is none. With r = 1 everywhere it is the fixed
  kernel bit for bit.

`impurity_didv`, `stm_spectrum` and `nrgmps.get_stm_spectrum` take
`adaptive` and `b_min`, and the first two `keep_check` (the curve at
keep against keep/2, reported; that run takes no certificates, by the
private keyword `_certify=False`). `adaptive="auto"`, their default, is
`adaptive_route`: adaptive for nz >= 2 where the route carries the
slopes, and the fixed kernel for one twist (the ysr route at its default
nz = 1) and on the DMRG head of `nrgmps.get_stm_spectrum`, whose TASK
rules are not measured at production sizes. It is also the fixed kernel, with no warning, where adaptive
broadening is not defined, a gapped bath (`gap`, `bound`) and the pairing
of Route B (`delta`), and with one warning naming `adaptive` where the
route cannot carry the slopes: `device`, `shells`, and a chain given by
hand without its derivative (`wilson` without `wilson_dz`).
`info["adaptive"]` of the two nrgspectral functions says which ran; the
ysr route returns no info. An odd nz runs adaptive with no comb, since
the comb needs two halves, and warns once asking for an even nz. The
default nz is 16 for `impurity_didv` and `shared_bath_didv` and 8 for
`stm_spectrum`, twice the old ones, since at nz = 8 and 4 the comb of a
narrow line stays above `COMB_TOL` at the default keep (0.107 on a
resonant level at -50 Gamma, keep 2000, and 0.078 on a Zeeman-split
Kondo peak, keep 400), and the curve really moves that much with nz; at
twice the nz it is 0.027 and 0.033. Their certificates are
`_adaptive_checks`: the comb of the halves at 2b, which under adaptive
replaces the comb at b of `impurity_didv`, `narrowest`, `negative`,
`slope_ambiguity` and the checks of the chain derivatives, with `alpha`
= b nz/ln(Lambda). At T > 0 the halves of the comb are broadened without
the Fermi function of the tip, at the omega0 of the curve: -f' only
averages, so that comb bounds the comb of dI/dV, and it saves a second
tip convolution of every twist, which was 44% of a default call at
T > 0. `narrowest` reads the poles narrowed below `NARROW_PINNED` b only
(a pole of about the fixed width below the spacing of es is the fixed
kernel's too, and a pole narrowed to between b/2 and b is not seen),
with a width of at least `TIP_FWHM` T at T > 0 with the tip, the full
width of -f', and T without it, and reads nothing on an es of one point.
`nrgclustermps.cluster_didv` keeps `adaptive=False` by default, since its
adaptive curve was not measured at production sizes.

Phase 3 took the slopes through the other routes.

- Multiplets. `nrgsu2.iterate(dz=, seed=)` carries dH/dx by multiplet
  (`nrgsu2._shell_slopes`). dH/dx is a spin scalar with dQ = 0, so in the
  coupled basis of a block (Q, 2S) its old part is the reduced kept block
  on the diagonal components (l, a), and its site part is that of H with
  the derivative coefficients, the same BD + diag(deps N - c h0) + c H
  as on the abelian route, with no new coefficient and no flip average.
  The seed of a spin cluster is the abelian seed read on the
  highest-weight member of each multiplet (`nrgsu2._start_slopes`).
  `nrgsu2._Lean` bins the discarded pairs in cells and `nrgsu2._poles`
  gives every pole of a pair of multiplets one r. `su2="auto"` takes
  adaptive (`_SU2_SERVED` no longer holds it), and `nrgsu2.impurity_poles`
  and the two- and three-bath dispatch of `impurity_poles` build the
  derivatives of their chains on this route too.
- The disk store. `_Lean.trim` puts the slopes and the cells of each
  shell into its file (`_Spilled` takes int64 arrays for the keys), and
  `_lean_poles` reads them back (`_shell_slopes_of`). On every store the
  cells of a shell are summed at the end of its trim, so the pending
  groups of the shells do not wait for the Lehmann sum.
- Several baths. Nothing changed in the code: the derivatives of each
  chain at its twist go through `_site_dz` and `_merge_dz` as in phase
  1, and the tests pin the pair step, the interleaved step, a chain that
  ends, a wrapped twist and a bath at zero coupling.

Not served, by refusal or by a fall-back with a warning: the device (the
host route; no PyTorch is installed where the device route could be run,
so a device collector with cells was not built), a gapped bath and its
subgap peaks (`gap=`, `bound=`), and a pairing on Route B (`delta=`).

The TASK side (phase 4). A TASK pole gets the Hellmann-Feynman slope of
its Ritz energy, <alpha|dH/dx|alpha> - <GS|dH/dx|GS> (`task.ritz_slopes`):
the Ritz vectors are formed on the backend from the Krylov store,
Y = U^T Q, dH/dx is applied to them in stacks by `apply_many_flat`, and
the diagonal is read off, one application per Ritz vector. dH/dx is the
MPO of the derivatives of the Wilson chain (`nrgmps.chain_derivative`,
the derivatives from one `wilson_chain_dz` of the whole chain at its
twist, `nrgmps.chain_dz`), summed over the baths of a chain of several
(`nrgmps.bath_derivative`, fc.channels: the builders store
`wilson_params` only when every bath is one chain at one twist), used
as the backend builds it, not compressed. A Ritz vector is not an eigenstate of H and the tangent
space moves with x through the ground state, so the slope differs from
that of the level by a term of the order of the residual of the full H:
the Krylov residual, which the gate reads, and the part of H|y> outside
the tangent space, which the truncation of the head leaves and nothing
reads (r of a Zeeman pole 0.274 at the full bond dimension, 0.455 at
half of it, with the Krylov space exhausted). The Krylov residual is
that of `block_krylov(residual=True)` on the heads, and |beta u[m-1]| on
the Lanczos route (`lanczos(tail=)`, `poles(info=)`), beta the norm the
last step leaves outside the space. So the width of a TASK pole is gated
(`zaverage.task_sensitivity`, `TASK_RULE = "gate"`, the author's pick):
a pole whose residual, in the variable of the kernel, is below
`GATE_WIDTHS` = 5 of its adaptive widths, 5 b_k x, takes its r, every
other pole keeps b. The residual is the energy spread of the Ritz
vector, which scales with the band and not with the pole: at one width
the gate held the Zeeman step of TASK alone at the fixed curve up to
nkry 300 (the plan, "Phase 4, measured"). The rules "floor" (the width
at least the residual) and "pure" are kept for the measurement of the
plan only.

- TASK alone. `taskdmrg.get_poles(derivative=)` returns `slope` and
  `residual` (`session_poles(terms_d=)`, `correlator_poles(Wd=)`), and
  `zaverage.stm_poles(slopes=True)` and
  `zaverage_stm_spectrum(adaptive=True, b_min=)` read them. Above a gap
  the kernel acts in xi = sqrt(w^2 - Delta^2), so r = |w dw/dx|/xi^2
  (`pole_sensitivity`), xi^2 formed as (|w| - Delta)(|w| + Delta); where
  its error, 2|w| dw with dw the larger of the rounding
  `POLE_ROUNDING` max|w| and the Ritz residual of the pole (`residual=`),
  is above `XI_SENS_TOL` of xi^2, the pole takes r = 1, the value at the
  edge, where every pole follows the mesh in xi. Subgap poles stay
  Lorentzians.
- The heads. `nrgmps.task_inputs(derivative=)` adds `Wd`, the arrays of
  dH/dx, and `task_poles_from_inputs` then gives the slope of every pole
  whose Ritz vector carries weight (`SLOPE_WEIGHT`), NaN for the others,
  which take r = 1. `handover_shell(dH=)` of both modules contracts the
  block matrix of dH/dx of the Wilson sites 0..k0 in the hand-over basis
  and rotates it as the block Hamiltonian (`_shell_from_dense(dH=)`,
  `StartShell.D`); `_start_slopes` starts from it. It enters the rules of
  the joined and union bases as (dH, +1): a sum of charges and hoppings
  is invariant under the spin flip at any field.
  `nrgmps.head_tail_poles(adaptive=True, b=)` and
  `nrgclustermps.head_tail_poles(adaptive=True, wilson_dz=)`, with
  `tail_poles`, `cluster_poles` and `cluster_didv`, slice one derivative
  of the whole chain for TASK, the block and the tail; `dz` and `seed`
  are built there and refused as keywords, and `cluster_poles` sets
  `wilson_dz` itself.
- The join and the curves. Every pole keeps its raw r and its residual
  under its share (0 for a tail pole): `sens` and `residual` on the spin
  route, `sens_by_operator` and `residual_by_operator` on the cluster
  route. The gate is applied where the poles are broadened at b
  (`nrgmps.get_stm_spectrum`, `stm_spectrum`, `_didv_from_twists`, the
  certificates of `_phase_b`). At T = 0 those certificates read the curves
  with omega_N of the tail and the floor min(FLOOR omega_N, 0.1 omega_k0)
  (`_read_scales`). `window_sens` is the |W|-weighted
  geometric mean of r of the tail and of the TASK poles in the window of
  the join (`nrgmps.window_sensitivity`), a certificate with no reference
  and no bound. The gate and the widths read one b_min, the one the call
  broadens with (`_gated`, `_curves`, `stm_spectrum`, `cluster_didv`).
- The Krylov stop. An adaptive call reads its stop (`_TaskStop`, the
  stop of the cluster route and the observer of the spin route) at its
  own b and b_min in place of `CHECK_B`, on the adaptive curve: the
  poles of each check at the r of their slopes through the gate. The
  slopes of a check are formed only from the first check at which the
  fixed curve passes tol on (`_TaskStop(adaptive=True)`;
  `task_poles_from_inputs` hands the stop a function that forms them,
  and `block_krylov(stop_store=True)` the store it reads), so a check
  before costs what it did. The observer of the spin route, which stops
  nothing, forms them at its last two checks only (`slopes_from`). The
  fixed curve moved by 1.3e-4 between checks where the adaptive one
  moved by 2e-3 to 1.8e-2. The stop broadens with the omega0 of the
  result, never one read from the poles (`_TaskStop(omega0=)`, required
  with adaptive): `_task_args` passes T/4 at T > 0 and the last shell
  of the tail at T = 0 (the tail is solved in phase A), `head_tail_poles`
  of the spin route the same, and a direct `tip_task_poles` or
  `head_task_poles` with no omega0 the last hopping of the head
  (`_last_hopping`, `t_last` in the saved inputs). `_change_text` words
  an adaptive change read at one check only.
- The edge. After the gate, no pole at or above
  `zaverage.EDGE_HOPPINGS` times the largest hopping of the Wilson chain
  of the head is narrowed (`task_sensitivity(edge=)`): the stop takes it
  from its hmax, the results carry it as `task_edge` (phase A of the
  cluster route, `head_task_poles` on the spin route) for `_gated`,
  `didv_from_twists`, `stm_spectrum` and `get_stm_spectrum`, and
  `zaverage_stm_spectrum` takes it from the chain. The lines there are
  unresolved groups whose signed slopes cancel, and their residual
  overlaps that of right poles, so the gate cannot tell them apart (the
  plan, "Phase 4, measured"). `krylov["edge"]` and
  `krylov["edge_share"]` (the weight share above the edge with r < 1)
  are information. With it the test dimer stops at 35 to 50 blocks,
  1.2e-5 to 8.1e-5 off 120 blocks at every energy.
- The keys and the deferred route. The key of a TASK result
  (`_tip_task_key`) carries ("slopes", b_min, omega0) when the inputs
  carry the derivative arrays, appended only then, so that the key, the inputs and
  the pending object of a call without adaptive are those of before. The
  inline cache of `tip_task_poles` adds a digest of the terms of the
  derivative (`_operator_digest`): with the flag alone a second
  derivative on one head got the slopes of the first. The phase dict
  holds `adaptive`, `dz`, `b_min` and `task_edge` only with adaptive,
  as the pending object holds the constants of the slopes, the gate and
  the widths (`_FINISH_ADAPTIVE`, with `GATE_WIDTHS`, `EDGE_HOPPINGS`
  and `KERNEL_CUT`) only then. An adaptive call on a head without
  derivatives (a chain given by hand, no `wilson_dz`) warns,
  saves no arrays, and finishes with r = 1 on every TASK pole and a
  second warning.

#### The spectral function of a spin (`spin_spectrum`, `impurity_spin_spectrum`, 2026-12-20)

The exact-shell NRG computed the spectra of operators that change the
fermion parity, the tunneling vertices, whose spectral function is that
of the anticommutator. A spin keeps the parity, and its spectral
function is that of the commutator,

    chi''(w)/pi = sum_ab (p_b - p_a) |<a|O|b>|^2 delta(w - E_a + E_b),

with the two halves, the correlation functions

    S_{O^dag O}(w) = sum_ab p_b |<a|O|b>|^2 delta(w - E_a + E_b),
    S_{O O^dag}(-w) = sum_ab p_a |<a|O|b>|^2 delta(w - E_a + E_b).

How the code tells the two kinds apart. An operator is even when the
charge part of its shift is even (`nrgspectral._even`, shift[0] % 2,
or the dQ of an `nrgsu2.SU2Start`). There is no flag on the
`StartShell`: shells are copied by hand in several places
(`_shell_with_spin`, `impurity_poles`, `nrgsu2.impurity_poles`,
`nrgpairing`), and a flag lost on the way would silently give the
anticommutator back. The forward pass does not depend on the kind: an
operator of the first sites is carried as O x 1 with no sign, which is
right for both, since the Jordan-Wigner sign sits on f of the new site.

The Lehmann sum. Every weight of the full density matrix is
M*(M R_in + R_out M). For an odd operator the code line is the one of
before. For an even one the two products are kept apart
(`_halves`): the particle half M*(M R_in), the hole half M*(R_out M),
and the commutator, their difference (the paragraph after the next one has the
exception), each in its own collector
(`_sums`), on the last shell, on the kept-discarded and
discarded-kept blocks of the trimmed shells, and on the
discarded-discarded pairs that `_Lean.trim` bins in the forward pass at
T > 0 (M^2 x_b, M^2 x_a and their difference). chi'' is NOT formed
from S(w) by detailed balance: the full density matrix holds
p_a = e^{-w/T} p_b pole by pole on the discarded pairs only, and the
kept-discarded pairs carry the off-diagonal R^n.

There is one exception since 2026-12-27, the kept-discarded pairs with
|w| < T (`_near_pairs`, `_balance`). The weight of a discarded state is
e^{-E/T}, and that of a kept state comes from the later shells and holds their
hoppings, a relative difference that falls with omega_n/T, 1e-2 on the model
below. So P - H of such a pair does not vanish with w, and W/w grows as T/w. A
dense spectrum has no such pair at small w, since the kept state is below the
cut and the discarded one above it. The cut however goes through a multiplet
that the labels do not hold (a free chain at half filling has many, split by
the truncation by 1e-5 to 1e-3 T) and through a doublet
split by a weak field. The static charge susceptibility of a level at U = 0
(Gamma = 0.005, T = 0.02, Lambda = 3, keep 300) was 9.10 for 5.52, all of the
excess on such pairs of four shells, and that of a level with U in a field of
T/1000 was 44 percent too large. These pairs take the weight (P + H) tanh(w/2T),
the same for two Boltzmann factors, whose error stays of the relative size of
the violation. A wider `zero_cut` was measured too: 1e-3 T is enough at
Lambda = 3, but at Lambda = 2 (keep 600) it leaves 6.29 for 5.52, where the
weight above gives 5.53. The halves, their sum rules and T = 0 do not change.

For a Hermitian operator
(S^z) the commutator is odd pole by pole and its w = 0 bin is exactly
zero. The result gives the commutator as `by_operator[name]`, the halves
as `parts[name]` ({"particle", "hole"}), their sums as `half_totals`,
and their exact values `half_rules` (Tr R0 O^dag O and Tr R0 O O^dag on
the start shell, `_half_rules`). `total` counts both halves, so `total`
against `sum_rule` is the sum rule of the anticommutator, as for a tip.
`omega, weight` sum the commutators; the halves stay out of it. Odd
operators are bit for bit those of before: 27 calls (lean, full and disk
storage, raw and binned poles, T = 0 and T > 0, adaptive, one and two
baths, abelian and multiplets, three curves) gave the same arrays with
`np.array_equal` before and after the change.

Where it is offered. A spin lives on a shell of spins only: `operators=
"spin"` of `spin_cluster_shell` and `cluster_shell` (both modules, "Sz"
and "S+" of the spin under the tip), and `fermion_impurity_shell(spins=)`
with the blocks of `dense_cluster_blocks(spins=)` (name + "_Sz" and
name + "_S+", the sum of the spins of the orbitals named, with the
anticommutators formed before the window). `impurity_didv` and
`stm_spectrum` refuse a shell of spins, since they apply the factor of
the spin sum, the tip convolution and the floor of a tip to every
operator. `spectral_poles` (both modules) refuses an even operator on a
gapped bath (gap, bound, delta, or a shell of nrgpairing), and runs it
on the host with a warning when a device is asked for, since the device
route of the Lehmann sum was not written for it.

On multiplets (`nrgsu2`). An even operator is the component q (0 or +1,
doubled 0 or 2) of a rank-1 tensor operator: `multiplets` reduces it by
`_reduced_rank1` (S' = S - 1, S, S + 1, read at the member pair of the
largest Clebsch-Gordan coefficient, since for rank 1 the pair M' = S'
can have a zero one), checks the rebuild by Wigner-Eckart, and records
`rank` = 2 on the SU2Start. `_carry(kr=2)` takes three steps of S and
`carry_coef` (old_coef at any rank, checked against Edmonds 7.1.7 in the
test), and a pole of a pair of multiplets carries (2S_out+1)/3 times its
reduced weight (`_pole_factor(out, 2)`), since sum_{M M'} <S M; k q|S'
M'>^2 = (2S'+1)/(2k+1) for every q. The rank-1/2 calls are those of
before. Raw poles of the two routes agree to 2e-13; binned, a small pole
on the edge of a bin can fall on either side on the two routes (4e-8 of
the resolvent at T > 0), so they are compared by raw poles or curves.

The curves. `spin_curve` is `curve` without the tip; at T = 0 below the
floor it holds A/w at its value at the floor, A(w) = A(sign(w) floor)
|w|/floor, the linear chi'' of a screened spin, where `curve` would hold
A and draw a plateau (an open pick for the author, see the record).
`spin_spectrum` (a spin cluster, through `chain_poles(operators="spin",
su2=)`) and `impurity_spin_spectrum` (a shell of spins) average the
twists and return the components zz, pm, mp and total = zz + (pm + mp)/2
of kind "chi" (the commutator) or "S" (the particle half, and mp the
hole half of S^+ at -w), the pairs of `get_spin_spectral_function`, with
the comb, `static`, `curie`, `elastic` and `half_rules`.
`spin_spectrum` takes b = 0.3 by
default, half that of `stm_spectrum`: the log-Gaussian puts a curve
that goes as w^p too high by exp(p(p+1)b^2/4) (4.8f), so a linear chi''
by exp(b^2/2), 4.6% at b = 0.3 and 20% at 0.6; the Korringa-Shiba ratio
of a Kondo spin at rho J = 0.2 read 0.82 and 0.94 at the two, a step of
1.146 for the predicted 1.145. adaptive is False by default: the
"negative" certificate of `_adaptive_checks` does not hold for an odd
curve.

The curve at T > 0 (`_thermal_spin_curve`). The kernel of
`ysrtk.zaverage` reflects its Gaussian part at w = 0 so that each pole
keeps its weight on its half line, which a tip needs. For a commutator
that put a step at w = 0 (an odd pair at +-p gives +-2W G(p) on the two
sides), and the integral of A/w over the curve diverged. At T > 0 a
spin curve keeps the log-Gaussian part of that kernel and replaces its
Gaussian part by one that is not reflected, over the whole axis: on W/w
for the commutator, with the curve w times it, and on W for a half. So
the commutator is odd for an odd set, zero at w = 0, and smooth through
it also for pm and mp alone in a field (a reflection per side left a
kink there, as the second read found), and its integral of A/w is sum
W/w pole by pole; a half is continuous at w = 0 and keeps its weight.
For an odd set the Gaussian on W/w is the reflected one. Measured on a
Kondo spin (rho J = 0.1, nz 8, keep 400) by the integral of A/w over
the curve against sum W/w: 1.25 and 2.33 with the reflected kernel on W
at T = T_K and 10 T_K, 0.91 and 0.63 with an unreflected Gaussian on W
(which loses the weight of the poles below T, where the quasi-elastic
part sits), and 1.000 with W/w; the price is a spectral weight on w > 0
above sum W, by 0.6% and 7.6%. Kramers-Kronig is the sum rule of chi'',
the spectral weight is not. Within about 2 omega0 the shape is the
kernel's: far above T_K the true quasi-elastic peak of chi''/w is far
narrower than omega0 = T, and the curve near T is the Gaussian of its
weight; a smaller omega0 keeps that bump lower. The crossover h is read
from `zaverage.crossover`, the expression of `_half_line_kernel`; a
change goes into both. The sum is chunked by `GAUSS_ENTRIES`.

The degenerate pairs (`zero_cut`, `degenerate_weight`, `_curie`).
Pairs closer than `ZERO_CUT` min(omega_N, T) (omega_N at T = 0), the
w_min below which the binned poles share the bin at w = 0, have no
commutator weight, but they are the Curie part of the isothermal
susceptibility, chi = sum W/w + (sum p_b |<a|O|b>|^2 - <O>^2)/T, with
the first sum over the other pairs. <O> is Tr R0 O from the diagonal
blocks of the stored S^z (`_means`, `means` on the result); the first
version took it as (<S^+ S^-> - <S^- S^+>)/2 from the halves of S^+,
which a projected or cut shell breaks in a field (the ground doublet of
three spins kept by project=2 gave 63.0 for 2.96, and a false warning of
a free moment at T = 0). The cut stays ZERO_CUT omega_N at T = 0 also
with a wider deg_tol: a cut at deg_tol omega_N would drop from static the
pairs of a member of the ground manifold and a state just above it,
which carry weight, while ZERO_CUT only leaves the pairs inside the
manifold split by more than it out of curie and elastic. `static` returns that at T > 0, and
the curve holds the same weight as w (C/T) G(w), the limit w -> 0 of
those poles, so its integral of A/w is `static` exactly. Without the
term a free spin (JK = 0) gave chi = 0 binned and rounding noise raw
(82.7 at T = 1e-3, where (p_b - p_a) of two states split by rounding is
rounding itself), for 1/(4T); with it 1/(4T) to 1e-15. On the Anderson
level (U = 5 Gamma) it is -d<S^z>/dB of the field response to 1.2e-3
at T = 1e-4 and 6e-4 at 1e-3; at T = Gamma/5 to 0.3% at keep 1200, where
the sum over the poles is the converged side (9.558 at keep 400, 9.556
at 1200, while the field response moved from 10.21 to 9.59). At T = 0
`static` is the Kubo part, the susceptibility of a screened spin, and a
weight of the degenerate pairs above `CURIE_TOL` = 1e-3 of the particle
half warns as a free moment. Below it the weight is the share of the
impurity in the ground doublet of a finite chain of odd total spin,
which falls with the length (4e-5 on two spins and 9 Wilson sites); a
first version made it inf at any weight and warned there. `elastic` is
the weight of the degenerate pairs in the halves, the line at w = 0 of
kind "S", which its T = 0 curve does not hold. Against the same states
diagonalized by hand, a cluster decoupled from the metal in a field
gives the isothermal value to the cut of the shells, which takes the
bath states of the two members of a doublet unevenly (5e-6 at keep 200,
4e-13 at keep 800).

What was checked (`tests/test_nrg_spin_spectrum.py`). The commutator
and both halves against dense ED in a field and at T > 0, on spin
clusters of one to three spins and on two spins of a Hubbard dimer
(2e-14 and 1e-13 of the resolvent), and the components zz, pm and mp of
both kinds against the pairs (S^-, S^+) and (S^+, S^-) formed from the
dense eigenstates. The static susceptibility at T > 0 (a free spin and
the field response above) and the curve of chi'' at T > 0: odd, zero at
w = 0, linear below T, pm = 2 zz, and the integral of A/w equal to
`static`. The decoupled tail, truncated from
the last coupled shell on, against the short chain (1e-15), in the three
storages, and the binned halves. Each half against its exact value at
small keep, to roundoff. The route on multiplets against the abelian
one, by raw poles and by the public curves. The static susceptibility
from the poles against -d<S^z_d>/dB of an Anderson level in a field
1e-3 Gamma, on a singlet ground state (n odd): 9e-6 at U = 0, where both
are the chi of the free level on the same chain, 3% above the flat-band
1/(2 pi Gamma), and 9e-5 at U = 5 Gamma at keep 600; the sum moves by up
to 3e-3 between keep 300 and 2000, not monotonically. The Korringa-Shiba
relation of the symmetric Anderson level at U = 8 Gamma,
chi''(w)/(pi w) -> 2 chi(0)^2 (Shiba, Prog. Theor. Phys. 54, 967; in
the form of cond-mat/9912396 and cond-mat/0509296, checked at U = 0 by
hand). Read off the curve and divided by exp(b^2/2), the lift of the
kernel, the ratio is 0.947, 0.978 and 0.989 at Gamma/D = 0.05, 0.02 and
0.01 (U = 8 Gamma, keep 400, from w = 1e-4 to 1e-2 T_K), the same at
b = 0.3 and 0.15: the relation is that of a wide band, and the deficit
is about Gamma/D. That is also what the exact chi of the free level on
the chain gives at U = 0 (3% above 1/(2 pi Gamma), so 2 chi^2 is 5% above
the slope). At U = 0 the ratio is poor below w = 1e-7 at keep 300 (an
absolute error of about 1e-4 of the peak, which the division by w makes
visible). A Kondo spin obeys the relation only as rho J -> 0, a
correction of the finite band and not of keep: with the lift removed
the ratio is 0.79, 0.84, 0.90 and 0.92 at rho J = 0.2, 0.15, 0.1 and
0.075 (b = 0.3, nz = 8), and at rho J = 0.2 the same at keep 400 and
1000. Mesh by mesh, the T_K of chi_loc from the poles of a
Kondo spin is that of nrgthermo.kondo_temperature(definition="local")
to 3e-4 (2.7276e-3 against 2.7269e-3 at rho J = 0.2, z = 0).

#### An underscreened spin 1 (`tests/test_nrg_underscreened_spin.py`, 2026-12-20)

Item 5 of `docs/nrg_spectral_quantities_plan.md`: no new code, a test
and `examples/kondo/underscreened_spin_one_nrg`. The model is two spins
1/2 with a ferromagnetic Js, kept to their triplet by `project=3`, with
one of them on the metal: in the triplet that spin is exactly S/2 of the
spin 1, so it is the spin-1 Kondo model with J = JK/2. One channel
screens half of the spin 1, and a moment 1/2 stays, coupled
ferromagnetically to the metal with a coupling that flows to zero as
1/ln of the scale. On an odd chain the ground state is a doublet, and
the projection theorem gives S = g S_tot with g = 4/3 - 2p, p the
weight of conduction spin 3/2, so the Curie weight of S^z/2 at T = 0 is
(2/3 - p)^2/4 (checked by dense ED to 2e-16). It reaches 1/9 only at
strong coupling (9C = 0.998 at JK = 40). At finite J it falls with the
scale of the last shell as 1/ln, to a limit that depends on J (9C =
0.694 at Jc = 0.8, 0.626 at 0.4, from fits that predict the next point
to 1e-5, where 1/x^2 and 1/x^(1/2) miss by 8e-4). So the 4/9 of the
plan's first guess is the strong-coupling value, not the T = 0 limit.
On an even chain the moment and the zero mode of the rest of the chain
make a triplet, and C is 2/3 of the doublet value; the default n = 40
of `spin_spectrum` is even, which its docstring now says. At T > 0,
9 T chi is 1.3% and 0.8% above the T = 0 value at the scale T (T = 1e-6
and 1e-12) and falls with T, but it does not meet the T = 0 law at
x = ln(1/T): it stays 0.006 to 0.011 above it down to T = 1e-20, and
four twists lower it by 1e-3 only. That offset is open. The free-moment
warning fires for the spin 1 and not for a screened spin 1/2, whose
Curie weight is 6e-23 of its <(S^z)^2>.

#### The spectral function of a charge pseudospin (`impurity_charge_spectrum`, 2026-12-20)

The charge of a level and its pairs are a second pseudospin, eta^z =
(n - 1)/2 and eta^+ = c^dag_up c^dag_dn, summed over a set of orbitals.
Both keep the fermion parity, so they take the commutator and its two
halves exactly as a spin does (the section above), and the charge
susceptibility d<n>/dmu is 4 times the static susceptibility of eta^z.
The form is the author's pick of 2026-12-20 (the pseudospin, with the
components zz, pm, mp and total of a spin, over names of the charge),
so the orbital pseudospin of item 4 of
`docs/nrg_spectral_quantities_plan.md` can take the same form.

Builders. `dense_cluster_blocks(charges={name: orbitals})` gives
{name: {"etaz", "eta+"}} next to the spins of `spins=` (a name in both
raises), and `fermion_impurity_shell(charges=)` makes the operators
name + "_etaz" (shift (0, 0)) and name + "_eta+" (shift (2, 0)) through
the same `_spin_shell_ops`, which reads the shift of each component from
`PSEUDOSPIN_SHIFTS`. The curve helpers (`spin_names`, `_spin_poles`,
`_moment`, `_curie`, `_static`, `_elastic`, `_spin_average`) take the
pair of suffixes, `SPIN` = ("Sz", "S+") by default and `ETA` =
("etaz", "eta+"), and `impurity_spin_spectrum` and
`impurity_charge_spectrum` share one body,
`_impurity_pseudospin_spectrum`. The identity part of eta^z changes no
pole; it enters the means, so `curie` (weight - <eta^z>^2) and
`elastic` are those of eta^z itself.

On multiplets. eta^z and eta^+ commute with the total spin, so they are
spin scalars, operators of rank 0, and eta^z has the shift of S^z. So
`multiplets` reads the rank of an even operator with s = 0 off its
blocks: the rebuild of rank 0 first (one element per pair of
multiplets of equal S, the same for every member), and rank 1 if that
fails. A nonzero operator passes at most one of the two, since the
q = 0 component of rank 1 goes as M on a multiplet; one that is neither
(n_up = n/2 + S^z) fails both and takes the abelian route under "auto".
The rank goes to `SU2Start.rank` (0), to the pole factor of `_poles`
and `_Lean.trim` (`_pole_factor(out, 0)` = 2S_out + 1), and to `_carry`
(one step of S, `carry_coef` exactly 1 at rank 0, which the Clebsch-
Gordan sum gave to 2e-16). `_reduced_rank1` and `_rebuild_error` serve
k2 = 0 as they are. No flag is needed: a lost rank would make the
rebuild fail, and "auto" would take the abelian route, which is slower
and right.

What was checked (`tests/test_nrg_charge_spectrum.py`). The commutator
and both halves of eta^z and eta^+ of one orbital and of both orbitals
of a Hubbard dimer away from half filling, in a field and at T > 0,
against dense ED of the dimer and three Wilson sites. Rank 0 on
multiplets, next to a spin of rank 1 on the same shell, against the
abelian route, untruncated and truncated at T = 0 and T > 0 (5e-14 of
the resolvent); with the rank-0 pole factor set to that of rank 1,
nine cases of four tests fail. The particle-hole map of the down spin,
c_dn -> -c_dn^dag on the level and (-1)^n c_dn^dag on the Wilson sites,
keeps the chain when eps_n = 0 and takes eta^z to S^z and eta^+ to S^+
up to a sign. It takes the level eps_d n + U n_up n_dn to the symmetric
level at -U in the local field (2 eps_d + U) S^z, so a level away from
its symmetric point maps to a field and not to a shifted level. The raw
poles of the pseudospin of an attractive level (U = -0.3, eps_d = -0.1,
on multiplets) are those of the spin of the repulsive level in that
field (abelian) to 4.5e-14 untruncated and 3e-12 at keep 200, at T = 0
and T > 0, and the public curves, static, curie and elastic agree to a
bin edge. The Kubo sum of eta^z against -(1/2) d<eta^z>/d eps_d by the
NRG at two level energies: 4e-4 at U = 5 Gamma, eps_d = -Gamma, and
1.3e-4 at U = -5 Gamma, eps_d = Gamma, at keep 600. The spin and
tip routes are those of before: 336 arrays of raw and binned poles (spin
and tip shells, chain and dimer, abelian and multiplets, T = 0 and
T > 0) equal with `np.array_equal`.

Not done. The Fermi-liquid relation of Yamada and Yosida between the
spin and charge susceptibilities and the linear coefficient of the
specific heat needs that coefficient, and `nrgthermo` gives the
thermodynamics of a spin impurity (`kondo_nrg`, `channel_thermo`), not
of a fermionic cluster. A charge on a gapped bath is refused as a spin
is (`_check_even_route`).

The Curie weight of a truncated run at T > 0 converges with keep, not
to rounding. At JK = 0, T = 0.03 and Js = 0.3, the Curie weight of
S^z_tot/N of the dimer (exactly <(S^z_tot)^2>/N of the isolated dimer,
4.54e-5) is exact untruncated (1e-14) and 7.1% and 1.7% low at keep 200
and 1000 on 12 Wilson sites. At keep 200 it is 1.5% low at T = 0.1 and
0.34% low at T = 0.3, so the thermal population of the triplet comes out
low by percents below T of about Js/3. The total static susceptibility
is low by the same factor and its pole part is zero to rounding, so no
weight moved from the Curie part into the poles: it is the population
of states discarded early in the run, whose free energy the full
density matrix takes from the truncated shell, and it falls with keep.
A quantity set by such a small population (here e^-10) shows it; the
static susceptibility of one spin of the same dimer is right to 4e-4
at keep 200. Seen by the second read of the cross spectra, measured
here, recorded as a convergence property, not changed.

#### The spectral function of an orbital pseudospin (`impurity_orbital_spectrum`, 2026-12-20)

Item 4 of `docs/nrg_spectral_quantities_plan.md`, in the form of the
charge pseudospin. The pseudospin of two orbitals a and b is
tau^z = (n_a - n_b)/2 and tau^+ = sum_s c^dag_as c_bs, which moves an
electron from b to a with its spin. Both keep the charge and the total
spin, so their shift is (0, 0) and they are spin scalars, rank 0 on
multiplets, which `multiplets` reads off their blocks as for eta. The
builders are `dense_cluster_blocks(orbitals={name: (a, b)})` and
`fermion_impurity_shell(orbitals=)`, with the components "tauz" and
"tau+" (`TAU`, `PSEUDOSPIN_SHIFTS`); `fermion_impurity_shell` reads every
entry of spins=, charges= and orbitals= by its components
(`_pseudospin_entries`). One thing is new: tau^+ keeps the labels, so
its mean <c^dag_a c_b> is not zero on a cluster whose orbitals hop, and
the Curie weight of pm is (weight of the degenerate pairs -
|<tau^+>|^2), with the mean from `_means` (it is 0 for S^+ and eta^+,
which change the labels, so their numbers do not move).

What was checked (`tests/test_nrg_orbital_spectrum.py`). The commutator
and both halves against dense ED of a Hubbard dimer and two Wilson
sites, in a field and at T > 0. Two degenerate orbitals, each on its own
bath of the same coupling, with an interaction (U/2) N (N - 1) of the
total charge, have the SU(4) symmetry, of which the total spin of the
two orbitals and tau are generators of the same norm: tau^z and tau^+
have the poles of S^z and S^+ to 4e-16 untruncated, 2e-14 at keep 200
on two chains cut after each pair of sites, and 5e-13 on multiplets at
T > 0; a splitting of the orbitals moves them apart (1.8e-4 of the
largest resolvent at a splitting of 0.3). The static susceptibility of
tau^+ at T > 0 on the dimer decoupled from the metal, where <tau^+> is
not zero, against the isothermal one of the dense eigenstates to 1e-9;
without the mean in the Curie weight that test fails. On two baths the
curves of this cluster are far from converged at keep 400: on one twist
the orbital susceptibility is 51.3, 47.6, 67.1, 65.1, 64.8 and 66.2 at
keep 200, 400, 600, 1200, 2000 and 4000 (Lambda = 4; it settles at 65
within about 2% from keep 600 on), and 8.8, 40.4 and 39.4 at keep 400,
600 and 1200 (Lambda = 2), while tau and S stay equal at every keep and the
two routes agree to every digit. The SU(4) identity holds on the pair
step only: step="interleaved" gives the second chain another twist,
and S and tau then differ by 3.9 of the scale untruncated. At keep 400, Lambda = 4 and nz = 8 the comb
was 0.1 of the peak, also at b = 0.6, likely the same truncation; a scan
at keep 2000 and 4000 was not run (the remote machines were down).

#### Cross spectra of two spins, and S(q, w) (`spin_correlations`, 2026-12-20)

The cross spectrum of two operators A and B that keep the fermion parity
and change the labels by the same shift (S^z of two spins, or S^+ of
two spins) is asked for by `spectral_poles(pairs=[(A, B), ...])` on both
routes. The weight of one operator in the full density matrix is
M*(M R_in) for the particle half and M*(R_out M) for the hole half
(the section on the spin above). For a pair it is MA*(MB R_in), the
Lehmann form of Tr[rho A^dag(t) B], averaged with (B, A)
(`_cross_halves`). Where R is diagonal (the last shell, the discarded
states) the two are the same. Where it is not (the kept block of a
trimmed shell) the full density matrix leaves a choice: the energy of
a pole can be that of the state on the A side or on the B side. Both
forms are bilinear; the average is the symmetric one, the only one
that stores one curve per unordered pair, and with it the spin of two
orbitals, S_all = S_0 + S_1, has the weights of S_0 and S_1 plus twice
the cross weights, pole by pole, also truncated and on multiplets. With
the one-sided form that identity fails
(`test_spin_of_two_orbitals_is_the_sum_of_their_spins`). The second
read measured the two one-sided forms 1.6e-3 of the peak apart on two
spins at keep 150, against a keep error of 6e-2 there, and the result
is symmetric in A and B, as the exact one is for real operators and a
real H. The cross sums are kept apart in their own collectors
(`xcols`) on the last shell, on the kept-discarded and discarded-kept
blocks of the trimmed shells (lean and disk storage, from the stored
blocks of A and B), on the discarded-discarded pairs that `_Lean.trim`
bins at T > 0, and in `_poles_full`. The result gives `cross`,
`cross_parts`, `cross_totals` and `cross_rules` (Tr R0 A^dag B and
Tr R0 B A^dag on the start shell); `by_operator`, `total` and the sum
rule are those of the operators as before, and a call without pairs is
the same to the bit (336 arrays, as in the charge section). The weights
have both signs, so `pairs` is refused with adaptive broadening, whose
cells and "negative" certificate read one sign; the comb of the fixed
kernel reads |A| and serves them. On multiplets the two operators of a
pair are the same component q of two tensor operators of the same rank,
so a pole carries the factor of one of them, sum_{M M'} <S M; k q|S'
M'>^2 = (2S'+1)/(2k+1), times the product of the reduced elements; a
pair of two ranks is refused, since its cross spectrum vanishes at zero
field.

The public calls. `spin_cluster_shell(operators="spins")` (both modules)
gives S^z and S^+ of every spin of the cluster, "s<i>_Sz" and
"s<i>_S+", and `spin_correlations` (the author's pick of 2026-12-20)
runs `chain_poles` with all pairs (`spin_pairs`) and returns the curves
of every pair (i, j), i <= j, with the components of a spin, and static,
curie and elastic per pair: the curve helpers read a pair through
`_PairView`, which presents the cross sums as the spectra of one spin,
with <S^z_i><S^z_j> in place of <S^z>^2 in the Curie weight.
`structure_factor` sums them into S(q, w) with cos(q(x_i - x_j)) and the
factor 2 of (j, i). `impurity_spin_spectrum(cross=True)` does the same for
the spins of a fermionic cluster, in `info["cross"]`.

With a gap (2026-12-26). `spin_spectrum(Delta=)` and
`spin_correlations(Delta=)` go to `nrgpairing.gapped_spin_spectrum`, at
T = 0 on the symmetric band. The rotation of Route A mixes only the bath
orbitals and commutes with the spin of each of them, so S^z and S^+ of a
spin of the cluster are the same operators in the rotated frame, and the
spectrum is that of the normal rotated chain, with no mirror. A spin keeps
the fermion parity, so its continuum begins at E_sub + Delta, the lowest
state of the other parity plus one quasiparticle, and not at Delta. In a
field S^z is conserved too, so S^z, S^+ and S^- have a threshold each, from
the lowest state of the other parity that one quasiparticle joins to the
final S^z (`_spin_threshold`, `info["edges"]`). The edge
is known only after the run, so the poles are binned on a fine mesh in |w|
(`SPIN_BINS`), and `_gapped_spin_curves` broadens them in
xi = sqrt((w - E_sub)^2 - Delta^2), the energy of that quasiparticle on the
Wilson mesh. Below the edge only lines between bound states of one parity
are left (a Zeeman or an anisotropy splitting, two spins); weight there on
no level of the last shell is an error and warns. The checks are the dense
Hamiltonian with the pairing on a short chain, and on a truncated one the
static susceptibility of the poles against -d<S^z>/dB
(`tests/test_holes_2026_12_26_imp.py`).

What was checked (`tests/test_nrg_spin_correlations.py`). The
commutator and both halves of every pair of two and three spins on a
metal, in a field and at T > 0, against dense ED. A decoupled tail
truncated from the last coupled shell on against the short chain
(1e-12 of the resolvent), in the three storages, and the totals of the
binned halves at T > 0; its kept R is diagonal, so it does not see the
side a pair takes R from. The identity S_all = S_0 + S_1 + 2 S_01 on a
Hubbard dimer at keep 120, truncated, at T = 0 and at T = 0.05, where
5% of the weight is off the last shell, raw and binned, in a field
(abelian) and on multiplets (1e-12); the same identity on the public
curves, static, curie and elastic of `impurity_spin_spectrum(cross=True)`
through `structure_factor`. The static of a pair in a field at T > 0
against the dense isothermal one, which needs <S^z_0><S^z_1> in the
Curie weight. Multiplets against the abelian route. The comb of a pair
warns (its first version raised on the tuple key). At JK = 0 the total
spin commutes with H, so the poles of S(q = 0, w) cancel and at T = 0
its curve is zero at every w (1e-12 of the peak, truncated too; at
T > 0 the curve holds the Curie line of the thermal triplet), and at
q = pi the singlet of a dimer gives chi = 1/Js
per spin; at keep 200 it is 2.9e-4 off, since the chain states of the
singlet and of the triplet are cut in different bases (1e-14
untruncated).

### 4.8k Several spins on the metal, and an Anderson level (`ysr._chain_on_metal`)

`spin_chain_on_metal(ns, n, site=[...])` with a list of spins and
`anderson_spin_chain(ns, n, site=...)` share one builder,
`ysr._chain_on_metal`. With `site` an int, `spin_chain_on_metal` keeps its
old code path term for term, so nothing of 4.8i moves. With a list, every
spin of the list has its own Wilson chain (independent baths), Kondo
coupled by `JK` (a number or one per spin) or, in `anderson_spin_chain`,
an Anderson level that hops onto it by `tD`, with `ed` and `U` on the
level and no charge penalty there; the other spins stay penalized. The
positions are no longer the labels: `fc.spin_sites[i]` is the site of
spin i, `fc.contacts` the spins of the list, `fc.impurities` their sites
and `fc.bath_sites` their chains (the names of `ysrtk/surrogate.py`),
`fc.channels = fc.bath_sites`, `fc.penalized` the charge-frozen spins and
`fc.anderson` the levels. `fc.wilson` is set only with one chain, which
is what `nrgmps._layout` reads, so the NRG route refuses several chains
through its own check and `ysr.get_stm_spectrum` raises before it.

`_metal_layout` holds the orders: `"linear"` (all chains after all
spins), `"comb"` (each chain after its spin, as `surrogate.py`) and
`"sides"` (the chains of each half of the chain stacked on its end,
reversed on the left). The default for several chains is `"sides"`
(`ysr.METAL_ORDER`), measured in section 2 of
`docs/new_methods/chains_on_metal/README.md`: at JK = 0.3 it is the
lowest energy at maxm 64 and 128 with 2, 3 and 4 chains, and at JK = 0
it lands on the exact energy, where comb stalled 0.177 and 0.36 above it
(two-site DMRG does not build a spin bond that jumps an uncoupled chain);
comb led only at JK = 1 with 3 and 4 chains. An explicit `order="comb"`
with a contact of zero coupling warns.

The tip. `_default_site(fc, site, imp)` takes the first site of the chain
of the tip spin when the chain has several (`fc.bath_sites`) and raises
for a spin with none; with one chain it is `channels[0][0]` as before, so
`island_chain`, `kondo_chain` and the single-spin chain do not move. This
also fixes `ysr.get_stm_spectrum(fc, es, imp=fc.impurities[k])` on a
surrogate chain with several spins and no `site=`, which took the first
spin's bath for every spin (`surrogate.get_stm_spectrum` always passed
`site=` and was right). On a site of `fc.anderson` the vertex is
`d^dag_s + q f^dag_{0 s}` (`q=` in `tunneling_operators` and
`get_stm_spectrum`), and `U=` raises there, as `q=` does on a Kondo spin.

TASK with several chains. Each chain keeps its own charge, so the
Schmidt basis of a block holding a whole chain has that charge only, and
the one-site tangent space cannot hold "an electron added to the chain
and its spin flipped" across such a block. Only the linear order with
the tip spin first puts the tip's chain right after a block of spins and
nothing else; there nothing of X^dag|GS> is missing (up to 15 Wilson
sites measured), while sides misses 62% and 95% of it at 15 and 21.
`get_stm_spectrum` on a chain of `_chain_on_metal` with several Kondo
chains (`fc.contacts`, so the surrogate BCS baths are not concerned):
plain TASK raises before any solve unless `fc.order == "linear"` and the
tip is `fc.impurities[0]`, linear tip-first warns, and with
`expand_bonds` the call runs in any order but reads the missing weight
of every vertex from the same call (`return_poles=True,
variance=False`) and raises above `MISSING_RAISE` = 0.1 of the sum rule.
Levels (`fc.anderson`) warn only. The J = 0 warning, which recommends 4
and 2, is not given on several chains. `tunneling_operators` refuses an
`imp` that is not in `fc.spin_sites`, and `_default_site` a list `imp`
when there are several chains.

The NRG route takes one Anderson level in the linear order:
`nrgmps.head_state` solves Nf = n0-1, n0 and n0+1 (`Nf="auto"`, the default
with a level, since away from ed = -U/2 the ground state need not be at
half filling) and checks the charge of `fc.penalized` only, `q` goes
through `handover_shell`, `head_tail_poles`, `head_task_poles` and
`get_stm_spectrum`, `twin_chain` rebuilds an `anderson_spin_chain`, and
`head="exact"` raises, since `spin_cluster_shell` holds spins only. The
measurements are in `docs/new_methods/chains_on_metal/README.md` and the
tests in `tests/test_ysr_chains_on_metal.py`.

Leads that differ, and superconducting leads (2026-11-20). With `site` a
list, `D`, `Lambda` and `Delta` of `spin_chain_on_metal` are a number or
one value per contact (`_per_contact`), so `site=[0, ns-1]` in the sides
order is a spin chain between two different semi-infinite leads. Every
contact gets `wilson_chain(n, Lambda[k], (-D[k], D[k]), z, mesh)`, one
chain per distinct metal, and `Delta[k]` is the uniform onsite pairing of
`kondo_chain` on every site of chain k (real only, and a complex one
raises: exchange moves no charge in or out of a lead, so the phase of a
pairing is a gauge, f -> exp(i phi/2) f on that lead), and
`anderson_spin_chain` takes the same `Delta`. The int `site` path is untouched and raises on a nonzero `Delta`
or a per-lead `D`/`Lambda`. Per-lead values are stored as `fc.lead_Delta`,
`fc.lead_D`, `fc.lead_Lambda`, `fc.lead_chains` and `fc.lead_qp_gap`. The
scalars the other tools read keep their type: `fc.Delta_sc` is the
largest |Delta[k]| (the consumers compare it with 0), `fc.qp_gap` and
`fc.t_last` the smallest of the leads, `fc.dos_factor` that of the leads
when they share Lambda (it depends on Lambda and the mesh only), and
`fc.wilson_chain` and `fc.wilson_params` those of the leads when all are
the same metal; otherwise None (of the tools that take these chains, only
the NRG route reads them, and it takes one chain with no pairing). `subgap_energies` and
`paritystate.parity_ground_state` assume one impurity on the first
sites, `ni = 2*fc.spin` of them, and seed and check the charge there.
Since 2026-12-26 they also take a chain of spins on one superconductor
(`ysr.one_superconductor`: one lead under one spin or one level), where the
total parity is the only one. There they seed and check the charge on `fc.penalized`, and
the hopping of the seed goes to `fc.bath_sites[0][0]`. Two spins with
`shared=` are refused: the sector solve on their two channels stops in a
local minimum that depends on the start, 3e-3 apart on 14 sites.
With several leads a 2Sz sector does not fix the parity of each lead, so
both raise, as does on every chain of `ysr.on_metal_leads(fc)`
`surrogate.sector_energies`, which reads any chain with `fc.impurities` as
a surrogate one. `on_metal_leads` is true for every such chain except one
impurity with one chain after it: `spin_chain_on_metal(1, n, site=[0])`, which
is `kondo_chain` term for term, and `anderson_spin_chain(1, n)`, a level whose
charge is free, so that only the 2Sz sector is fixed and the charge is not
checked. There `subgap_energies`,
`parity_ground_state` and the TASK STM spectrum agree with ED on v3 and
`"python"` with pairing (1e-7, 1e-7 and 1e-4 of the peak). The int `site`
path refuses Delta. Energies resolved by the parity of each lead are not
implemented. `ysr.refuse_dmrg_on_paired_leads` raises for
`fc.Delta_sc != 0` on such a chain unless the call resolves to ED
(`fc.get_mode(mode=mode)`) or is the TASK route of 2026-12-26 below; `ysr.get_stm_spectrum`, `zaverage.stm_poles`
and `surrogate.get_stm_spectrum` call it before any solve, since
`stm_poles` reaches TASK without `get_stm_spectrum` (found by the
read-only review of 2026-11-20). The measurement: on 2 spins with 3 Wilson sites per lead at maxm 256, TASK with
`expand_bonds=8, expand_rounds=3` was 3e-4 to 6e-4 of the peak off ED in
the sides order on both backends (1e-8 at Delta = 0), and plain TASK with
the tip first in the linear order 1.6e-3 on `"python"` and 0.89 on v3,
with the ground state exact to 8e-13 and an elastic weight of 1e-25, so
the cause is in the TASK space and not in the state. On 2026-12-26 the v3
number did not come back, and on another set of couplings the linear order
stopped in an excited state, 0.036 above the ground state, in 9 of 12 solves
on both backends (maxm 64 and 256), while the sides order was exact in all
12. So `get_stm_spectrum` runs TASK on paired leads in the sides order only,
and only with `expand_rounds="auto"`, whose rounds go on until the curve
stops moving: below 7e-5 of the peak off ED, where 3 rounds left up to 7e-3.
It checks the missing weight, and an elastic weight above
`paritystate.MIXTURE_TOL` warns, since it means a mixture of two parities.
`stm_poles` and the surrogate route have no curve to stop on and still raise.
With a single lead (`ysr.one_superconductor`) `get_stm_spectrum` runs TASK in
both orders, also without `expand_bonds`, where it enlarges a tangent space in
doubt by itself (`_remedy`). `stm_poles` does not, and raises there too: in a
field its one-site space misses the final states where a spin away from the
lead changes, 5e-3 of the peak on 2 spins, with the whole sum rule there.
The same review found five older defects, fixed the same day. (1)
`zaverage.stm_poles` skipped the several-bath TASK rules of
`get_stm_spectrum` also at Delta = 0; both now call
`ysr.bath_task_guard` before any solve and `ysr.check_missing_weight`
after. (2) The comb warning fired only with several contacts and also
for an uncoupled chain after the last spin, which no bond jumps; it
fires now for any uncoupled contact before the last spin. (3)
`get_stm_spectrum` passed `return_poles=`/`variance=` twice into the
correlator (a `TypeError`); it returns the curve only and refuses both
by name. (4) The ED correction vector solved the same system at +delta
and -delta; `edtk/dynamics.py::solve_cv_pair` solves it once, the same
to the last bit. (5) On ED a degenerate lowest level was represented by
one arbitrary member; `get_stm_spectrum(ground_level=None)` averages
over it (`_ed_ground_level`, `GROUND_LEVEL_TOL` = 1e-9 relative), which
also needed `EDchain.e0 = None` at construction, since `lowest_energy()`
read an attribute the fermion and spin ED objects never set.
`tests/test_ysr_chains_on_metal.py`
pins the refusal of the DMRG STM routes, one superconducting lead
against `kondo_chain`, the decoupled limit
against the Heisenberg chain plus two BdG chains with different Delta, D
and Lambda, a reordered `site` list in every order, the sign of one
pairing, and DMRG against ED on v3 and `"python"`.

How to check TASK on several Kondo baths. `ysr.bath_task_guard` refuses
plain TASK unless the tip spin is the first of `site=` in
`order="linear"`, and its refusal and its warnings name the other route,
`expand_bonds=8, expand_rounds=3`. That result is checked against a
stronger expansion or against `submode="CVM"` with
`fc.cvm_solver="variational"`, the check the warnings name. After the
solve `ysr.check_missing_weight` raises when the TASK space still misses
more than `MISSING_RAISE` = 0.1 of the sum rule of the tip vertices.

#### Two spins on one metal (`spin_chain_on_metal(site=[a, b], shared=F)`, 2026-12-19)

Before, every spin on the metal had its own Wilson chain, so a common metal
and the RKKY coupling through it were not in the model. `shared=F` puts two
spins on one normal metal through its even and odd channels, the split that
`sharedbath.py` uses for the cluster NRG: with e_k = e_-k the bath seen by r1
and r2 is two independent continua of densities rho (1 +- F(w)), and the
orbital under spin i is psi(r_1,2) = (sqrt(N_+) f_{+,0} +- sqrt(N_-)
f_{-,0})/sqrt2 exactly, for any JK_i. `ysr._shared_metal_chain` builds it
(the old builders are untouched): the Kondo term of spin i is JK_i S_i .
s(r_i), the spin density of that orbital (`_orbital_spin`), and
`tunneling_operators` puts the tip electron into the same orbital
(`fc.metal_orbitals`). A function F needs the zp mesh for a general density
of states (the zp-mesh entry above), where the twist average carries 1 +- F
exactly. The order is "sides" only: the even chain on the left end, reversed,
the odd one on the right. On a dimer with 13 Wilson sites per channel
(Lambda = 3, zp, F of a 1D metal at kF R = 2, JK = 0.8, v3) sides is
converged to 2e-4 at maxm 32, while both channels interleaved after the spins
were 4e-2 above it at maxm 32 and 2e-3 at maxm 128, at Js = 0 and 0.3, since
every cut of an interleaved chain carries both channels; interleaved was
dropped. Plain TASK raises on this chain (`bath_task_guard`, not measured);
`expand_bonds` runs with the check of the missing weight. The sector tools
(`on_metal_leads`), the NRG submode (one spin on one chain) and
`surrogate.get_stm_spectrum` (bath i under spin i, which put the tip electron
on one channel head, found by the second reader) refuse it, and a tip on a
spin off the metal raises. Checks (`tests/test_ysr_shared_metal.py`): two
spins on an open lattice of 4 sites, written on the lattice and through the
exact Lanczos chains of its two channels, agree in the lowest energy of four
(Nf, 2Sz) sectors to 1e-10 with unequal JK, Js and a field (channel weights
off by 0.2 move them by 2.2e-3); there N_pm = 1, so a star metal of two
energies with standing waves (Fbar = 0.16, N_pm = 1.16 and 0.84) checks the
weights: 7e-15 in energy and 1.8e-9 of the peak in the dI/dV under each spin
with U = 0.3, and the weights swapped move the energies by 2.5e-2. F = 0 is
two independent metals in energy and dI/dV; F = 1 couples both spins to one
orbital; a constant F given as a function gives the same chains; DMRG on v3
and "python" equals ED to 5e-15 over three starts, and TASK with
expand_bonds the ED dI/dV to 1.4e-13 of the peak, on 6 sites; v3 and
"python" agree on 18 sites over two starts each. The second reader (Opus)
derived the split independently: it needs real F (e_k = e_-k) and equal
local densities of states at both points, and is exact for any JK_i, Js
and B. With Js = 0 the correlation
<S_1.S_2> through a 1D metal (JK = 0.4, 8 sites per channel, maxm 64) is
+0.20, -0.53, +0.22 and -0.54 at kF R = 1, 2, 3 and 4, converged in maxm to
3e-3. Since 2026-12-26 `Delta` makes the metal a superconductor: every site
of both channels carries the same Delta, checked against the lattice with
the pairing written on its sites
(`tests/test_holes_2026_12_26_imp.py`), and the exact NRG runs on it. Not in
it: three or more contacts, and spin-orbit coupling in the bath (the matrix Wilson chain of
`docs/nrg_ljubljana_methods_plan.md`).

### 4.8l ESR-STM spectra (`esrstm.py`, `esrtk/`)

`get_esr_spectrum` is a mixin, `esrstm.ESRSpectrumMixin`, on `Spin_Chain`
and both spinful fermion chains, as `get_kondo_spectrum` is; it reads only
`Sx/Sy/Sz` of the sites, the Hamiltonian and, on DMRG, the session. The
method is the plan of `docs/esr_stm_plan.md`, where the choice of the
method and the derivation are: the steady state of the driven master
equation between eigenstates (the rate equation with Lorentzian drive rates
where the lines are resolved, and one linear system for the coherences of
lines closer than their width), the Korringa relaxation of eq. 42 of
arXiv:2606.27830 through every site, and a readout made of the change of
the populations read through D (DC part) and the coherences read through
the RF modulation of the conductance (homodyne part). The author's picks
of 2026-11-20 are recorded there: Korringa rates with thermal populations
(polarized-tip rates left for later), V = D = m.S_tip by default, a
guide page of its own (`docs/guide/esr-stm.md`), and `f_ref` required:
T1 and T2 are those of a free spin 1/2 with Zeeman frequency `f_ref`, and
a reference that followed the window (its centre, the first version) made
every rate depend on the window, 2 to 8% on a line of a 6-site chain.
`drive=` and `detection=` must be Hermitian (`chain.is_hermitian`); the
DMRG route fills both matrices by conjugation.

The pieces:

- `esrtk/spectrum.py` builds an `ESRSpectrum` (energies, V, D and the
  Korringa kernel K[m,n] = sum_k w_k sum_a |<m|S^a_k|n>|^2) on the states
  up to `emax` above the lowest. On ED it is the full eigenbasis
  (`edkondo.eigenpairs`, real for a real H) up to `algebra.maxsize`, and the
  lowest eigenpairs of the sparse H from eigsh above it (`_low_states`, the
  rule of `krylovkondo.low_states`); on DMRG it is the `nstates` lowest
  states of `get_excited_states` (orthogonalized and rediagonalized in their
  span there), and the energy variance of each state from
  `vev.energy_variance`. Every one-site operator (V and D by default, and
  the 3n/2 spin operators of K) is read from one sweep per pair of states
  on v3 and `"python"`: `_PairTraces` keeps, for each pair, the overlap
  with the legs of each site open (`site_traces`, a d x d matrix per
  site), and `local_operator` reads the d x d matrix of the operator off
  its MPO as the partial trace over the other sites. Equal to `aMb` to
  1e-15, and 6 to 7 times faster on 10 and 14 spins. An operator on
  several MPS sites (the S of a spinful fermion spans two spin-orbital
  sites, a drive on two sites) takes an overlap with an MPO built once
  (`StaticOperator`, 1.7 times faster per element than `aMb` with a
  MultiOperator, which builds the MPO on every call). K is built per site from S^z and
  S^+, real for real eigenvectors.
- `emax` is h(f_max + `lineshape.WINDOW_MARGIN` widths of a free spin)
  plus kT ln(1/p_cut): the populated states and those a line in the
  window reaches. The states above, which the upper state of a line
  reaches only by a thermal upward rate, are left out, so p_cut is also
  the accuracy of the DC part: 1.3e-4 at p_cut=1e-4 and 1.8e-8 at
  p_cut=1e-8 against a converged curve on 10 spins (J = 240 GHz,
  T = 1.2 K). The default is 1e-6 (the author's pick of 2026-11-21, it
  was 1e-8): 29 states instead of 56 there, 45 instead of 100 on 12
  spins, for a DC part 1.1e-5 to 1.2e-5 of its peak off instead of about
  1e-7. The first version kept a second kT ln(1/p_cut), 6.6 times
  more states at the default p_cut for nothing the default accuracy needs;
  the 1% window dependence it was added for was the homodyne tail below,
  not the relaxation (zooming onto a line moves the DC part by 1.7e-5 on
  6 spins with one term). On mode="ED" the margin is counted in the
  power-broadened width of the strongest line, `lineshape.band_margin`:
  WINDOW_MARGIN sqrt(1 + xi^2)/(pi T2), with xi^2 = (4 pi rabi ||V||)^2
  T1 T2. This is an estimate, with ||V|| from power iteration on the ED
  matrix of V. In free-spin widths, a saturated line just above the band
  leaves (1 + xi^2)/(4 WINDOW_MARGIN^2) of its peak in the window, 5.0e-2
  at xi = 14 and T = 0. The kept band also follows the drive.
  `Lines._carrying` estimates which kept states carry population above
  p_cut, either thermally or through a driven pair, which moves
  s/(2(1+s)) of its source, s its saturation at the closest frequency of
  the window. `esrstm._ed_band` then sets emax to h(f_max + band) above
  the highest of them and rebuilds until it stops rising, one pass per
  photon. Without it a spin 1 at 50 mK lost the rung |0> to |+1>, 4.3e-2
  at the default drive and 50% at rabi = 0.05. The DMRG eigenstate route
  follows the drive in the same way among the `nstates` states it solved
  (`esrstm._mps_band`), and its band ends just below the highest of them,
  whose level may be incomplete. It does not solve more states, since these
  cost solves. It warns when it keeps less than `BAND_WARN` = 0.5 of
  band_margin above the highest state that carries population, which is a
  tail up to 1.1e-3 of a line, or a missing line when negative.
  It raises when its highest state is below the band of a free spin; that
  guard is only as good as the order in which the excited-state solver
  finds states. When the solved states are all those of the space
  (`spectrum.SolvedStates.complete`, against `excited.space_dimension`, and
  linearly independent)
  there is nothing to miss, and it neither raises nor warns. The ED Krylov
  route follows the drive too (`follow=` of `ed_krylov_spectrum`), up to
  `algebra.maxsize` states, with the accuracy of the eigenstate route on
  spins 1 to 5/2 and on chains of 4 to 10 spins. Above that size it keeps
  the free-spin band: on 12 spins, following the states above p_cut filled
  3861 of the 4096 states with final states still loose, for a curve that
  is 2.6e-6 of its peak off without it. The DMRG Krylov route keeps the
  free-spin band too, since each photon more would need its own tangent
  spaces. Both warn by the same rule. T1
  and T2 are those of the tip spin: the Korringa scale is divided by
  `site_weights[site]` when it is positive (`rates.korringa_scale(weight=)`),
  so only the ratios of the weights matter, and a tip weight of 0 keeps the
  scale of a site of weight 1.
- The homodyne part of a line is dispersive, with a 1/detuning tail, so a
  sum over the kept states depends on where `emax` ends: it moved by 1e-2
  (6 spins) to 4e-2 (12 spins) of the DC line when the window was zoomed
  onto a line. `lineshape.homodyne_taper` multiplies every coherence by 1
  up to `HOMODYNE_INNER` = 15 widths from its resonance and 0 beyond
  `WINDOW_MARGIN`, a smoothstep in between, on the rates and on the
  Floquet route alike (there element by element at the detuning
  w - (w_a - w_b), which also removes the counter-rotating elements and,
  at the detuning w, the population oscillations of the diagonal, a
  third-order term). The width is `Lines.hom_unit`, the larger of a free
  spin's 2/T2 and the power-broadened width 2 gamma sqrt(1 + s) of the
  line, s = -w_p K_pp at resonance (xi^2 of the Bloch formula), with gamma
  and s those of the whole line when several pairs make it up
  (`coupled.Coupled.gam_line`, `near`): in
  free-spin widths, a line at xi = 22 was cut where its Bloch homodyne
  part is still 65% of its peak (a review of 2026-11-21).
  The zoom then moves the homodyne part by 1e-11 to 4e-5 of the DC peak.
  The far dispersive background is left out by choice (picked for the
  author on 2026-11-21): it needs every state up to the exchange scale and
  the counter-rotating terms, and experiments subtract a smooth
  background.
- `submode="KRYLOV"` (`spectrum.ed_krylov_spectrum`, ED only, opt-in)
  takes as eigenstates the populated ones and every state below the
  window, up to max(kT ln(1/p_cut), the window bottom). It adds one block
  Krylov space from V|m> for every populated m (the pattern of
  `krylovkondo.block_krylov`), and a closing block Krylov space from
  S^z_k|n>, S^+_k|n>, S^-_k|n> and V|n> of those states and of the
  converged final states of the window lines. That closing space starts
  from the vectors themselves up to `CLOSE_WIDTH` = 128 of them, and from
  128 random combinations above. It stops when its Ritz states up to emax,
  and the lowest one above, are converged to `RITZ_TOL` of a free-spin
  half width, and H is then diagonalized in the span of everything. The
  closing stage is a loop: a kept state that the drive populates and that
  is not yet in the span of the starts (`SEED_WEIGHT`) starts it again, with
  the residuals of the Ritz states below the new `emax`, one pass per photon.
  Without the closing stage a tip moment along the field (H and V
  conserving Sz_tot) kept only the Sz_tot sector of the populated states:
  2 of the 4 states of the dimer, and a line -5.0 times the eigenstate one
  (2026-11-21 hunt, findings 1 to 3). `_ed_guard` then checks the closure.
  For each final state n of a window line it takes the part of W|n>
  outside the kept states, where W is one of six witnesses of the Korringa
  operators (the operators themselves up to two sites, random combinations
  whose mean |<m|W|n>|^2 is K[m,n] above), and the same part of V|n>.
  Each part is resolved in energy by six Lanczos steps of H. The guard
  raises, naming submode=None, when the part below emax takes more than
  `GUARD_TOL` = 1e-6 of the relaxation rate out of n, or of |V|n>|^2.
  The relaxation needs one common basis: a two-level Bloch line per
  transition, which separate spaces would give, was 46 to 61% of the peak
  off. The final states of the lines in the window (|V_nm|^2 p_m above
  `LINE_TOL` of the strongest, |E_n - E_m| in the window) must have a
  residual below `RITZ_TOL` of a free-spin half width or the call raises;
  the other Ritz states are kept as relaxation partners, which halves the
  space against asking every state below emax to converge. Against the
  eigsh route, measured before the closing stage: 3.2 times faster on 16
  spins at J = 30 GHz, T = 0.05 K (5 to 10 populated states of about 100
  kept), but 0.45 times on 16 spins at J = 240 GHz, T = 1.2 K (80% of the
  kept states
  populated, each one seeding a block), hence opt-in, not a default
  (picked for the author on 2026-11-21). A full MPS Krylov space does not
  carry over: it needs 3 to 4 vectors per eigenstate it replaces.
- On DMRG, `submode="KRYLOV"` (`spectrum.mps_krylov_spectrum`, v3 and
  `"python"`) runs that Krylov space in the one-site tangent space of each
  populated state instead (`pyitensor/task.py`'s `TangentSpace` and
  `block_krylov` from P V|m>, nkry steps, 600 by default), where its
  vectors are cheap. The `nstates` lowest DMRG states must reach every
  populated state and every state below the window: those are the
  relaxation partners of the upper states, and without the one empty
  state at 10 GHz of a 14-spin chain the widths were 5% off. The window
  lines of each populated state (relative to its own strongest line) must
  have a tangent-space residual below `RITZ_TOL` of a free-spin half
  width, or the call raises. Their Ritz vectors become MPS of twice the
  bond dimension (`_tangent_to_mps`, the bond saying whether the tangent
  tensor is already placed) truncated to `maxm` by a sum; H is
  diagonalized in the span of them and the low states through the overlap
  matrix (linearly dependent directions, from two populated states
  reaching one final state, dropped at 1e-10), and the eigenstates up to
  `emax` are read from their coefficients on that basis
  (`_sum_spectrum`, the basis an `mpssum.MPSBasis`, see 4.12): V, D, K
  and the norms from the pair traces the overlap matrix already needed,
  sigma from the pairs of (H - E0)|b_a> formed exactly. A state whose
  sigma the pairs cannot give to `SIGMA_TOL` = 0.1 of itself, or whose
  uncertainty reaches the edge of the degeneracy test or of a line range
  of `_line_finals` (`_sigma_fallback`), is contracted and measured with
  `vev.energy_variance` as before, with no warning (the count is
  `sigma_fallback` on the spectrum object; the author's pick of
  2026-12-02, since a state converged to rounding always takes it). When
  the closure guard runs (`_sector_blocked`) every eigenstate is
  contracted and read by `_states_spectrum`, the code of the eigenstate
  route, as before 2026-12-01, since the guard needs the states as MPS
  and its columns between them. The basis also holds the converged Ritz
  states between the window bottom and `emax`, as relaxation partners:
  with the window-line states alone a chain without a tip field in H, where
  V never reaches the singlets and quintets, was 4.3e-5 of the peak off on
  10 spins, and 1.1e-6 with them, for 15% more time (on 14 spins with a
  tip field 1.1e-6 in 488 s against 3.3e-7 in 328 s). A partner that
  copies the vectors already in the basis, with more than `COPY_WEIGHT` =
  0.9 of its weight in the span of those within `ritz_tol` of its energy,
  is dropped (`_drop_copies`): the tangent spaces of the populated states
  reach the same eigenstates, so 52 of the 60 partners of that 14-spin
  chain were copies, many of them poorly converged, and they left the
  common eigenproblem ill-conditioned, with V and D of the ground state
  3e-6 off. Without the copies the 14-spin chain is 1.6e-7 off in 216 s
  (1.1e-6 in 306 s with them, on the same states), and the 10-spin chain
  without a tip field 4.8e-7. Every copy there had a weight of 0.994 or
  more, and every partner kept had no vector near its energy. An energy
  test alone would merge two levels closer than `ritz_tol`, and a test on
  the largest single overlap would drop both members of such a pair when
  a tangent space returns them rotated, so the span decides. The populated states
  are handled one at a time, so only one Krylov store, about 0.5 GB on 14
  spins at `nkry`=600, is alive. Their energy errors sigma are kept for the
  states below the window and the final states of lines read in the window
  (`lineshape.READ_MARGIN` half widths around it, reached give or take
  the error): above the margin the basis does not span every eigenstate,
  and those eigenstates are mixtures with errors of 0.1 to 2 GHz on 12
  spins, which in the degeneracy tolerance made a "level crossing". The
  position warning reads the same lines on every route, and `return_poles`
  reports the measured errors of every state (`sigma_measured`). On ED the
  Ritz states above `emax` whose residual reaches below it are tested and
  kept as well. A drive with terms
  on two MPS sites (the spin of a spinful fermion on two spin-orbital
  sites) starts from P V|m>, which can miss a part of V|m>, so the tangent
  space is then checked and enlarged as for the Kondo spectrum
  (`_drive_space`), and the call raises when a part stays outside. On 14
  spins at J = 30 GHz, T = 0.05 K it agrees with ED to 1.6e-7 of the peak;
  the speed against the eigenstate route is in the plan's Krylov
  section. There is no closing stage on DMRG: seeding the tangent-space
  Krylov space with S^a_k|n> needs a start block of 3 vectors per site and
  final state, each with a store of nkry steps. `_mps_guard` runs the same
  check with MPS when H conserves a charge of the site types that S^+_k
  changes, or the total spin along any axis (`_sector_blocked`), where whole
  sectors of partners are out of reach of the tangent spaces. The axis is
  found by `_conserves_a_spin_axis`: the vectors [H, S^a_tot]|r> on a random
  MPS |r>, applied exactly, have a real null combination n when
  [H, n.S_tot] = 0. Before, a field and a tip along x skipped the guard,
  and the curve of 4 spins was 5.3 times its peak off. On 6 to 10 spins
  with a transverse tip field, where nothing is conserved, the same check
  finds no missing partner.
- On a fermion chain the kept DMRG states can lie in two charge sectors.
  The charge is conserved by H and by every spin operator, but the matrix
  elements between two sectors come out at 1e-8 to 1e-6 and not at zero, and
  that joined the two blocks of the relaxation. `spectrum._Charges` holds the
  charges of the kept states: `_separate_charges` rotates the states to
  definite charges in their span, and `_states_spectrum` and
  `_sum_spectrum` set to zero every element of V, D and K that the charge
  of its operator forbids. A drive that moves charge keeps its elements, and
  still raises. With a pairing term in H the charge is the parity of the
  electron number (`PARITY`, the product of the `F` of every fermion site).
  A block of another origin (a site with `site_weights` 0 that is
  decoupled from the others) is not separated.
- `esrtk/rates.py`: the Korringa rates, their scale from `T1` (a free spin
  1/2 at `f_ref`), the pure dephasing rate from `T2`, the relaxation of the
  whole density matrix (`Relaxation`), and the
  resolvent G of the relaxation of the populations. `Relaxation` has one
  jump operator per site and spin component, L[m, n] =
  sqrt(w_k s(E_n - E_m)) <m|S^a_k|n>, not split between
  pairs of eigenstates, so a flip of another spin moves the coherence of the
  tip spin to its partner line and does not end it. It is a Lindblad form
  (positive), a coherent term of the size of a rate keeps the Gibbs state
  exactly stationary, and it agrees with the full Redfield equation to 1e-7
  on two spins, for an exchange from zero to 100 line widths. s(x) is
  g phi(x), and between levels closer than a few line widths, the diagonal
  included, it is the local noise at zero frequency that gives T2. `ESRSpectrum.site_operators`
  gives the matrices of S^z_k and S^+_k it needs. G is block diagonal over
  the blocks the
  relaxation connects (`rates.blocks`): S does not move charge, so the
  charge sectors of a fermion chain are blocks, and each keeps its thermal
  weight. A drive that connects two blocks raises.
- `esrtk/lineshape.py`: `Lines` holds the driven pairs (inside the window
  and its margin, connected by V, reached from a populated state) and
  solves the steady state at each frequency in the cheaper of two forms
  (`PAIR_COST`). `solve_states` is one linear system of the size of the
  kept states, (L(w) - R1) p = p0 with R1 = R - pi 1^T on every block of
  the relaxation (`rates.shifted_generator`), 3e-11 of the peak off the
  null vector of the dense R + W. From `ITER_FROM` = 128 states up the
  system is solved by iteration from the populations without the drive
  (`iterate_states`), and a point where the iteration does not contract
  goes to `solve_states`. `solve` works on the pairs. Those whose
  saturation parameter is above `SAT_TOL` are solved exactly (the Woodbury
  form of (R + W) p = 0, with the far pairs entering it at first order in
  their rates, K_NF w_F (y0_F + K_FN w_N y_N)), and the others at first
  order with the populations the saturated ones leave. Its DC part agrees
  with the dense null vector to 1e-8 at strong drive, and the population
  differences, which the homodyne part reads, to 5e-8 (the far-far coupling
  is dropped, about their number times SAT_TOL). It is the cheaper form
  when few pairs saturate and many states are kept. The driven pairs are
  those of the window, so a zoom can change the form of a point, which then
  moves by the error of the pair form. For one spin 1/2 both are the Bloch
  steady state to roundoff. These forms are used when no two lines are
  coupled by the relaxation.
- `esrtk/coupled.py`: the steady state when lines are coupled. `Coupled`
  looks for the links, a transfer rate t between two pairs split by delta
  with |t|/|gamma + i delta| above `LINK_TOL` = 1e-4 (1e-3 above 256 states;
  bounded by the rates first, then computed), and adds the coherences between two levels that the
  rates do not resolve (`LEVEL_TOL`) and those of two photons between two
  lines in a row at one frequency. When it finds none of these, `Lines`
  solves the rate equation as before (`trivial`). Otherwise the populations
  and the kept coherences are one sparse real linear system in the
  rotating-wave approximation, solved directly up to `DENSE` unknowns and by
  GMRES above (`krylov.py`, 2 to 8 steps on 6 to 10 spins). A free spin next
  to 1 to 5 others is the Bloch line to 4e-13, and the DC part is 4e-5 to
  1e-3 of the peak off the Floquet solution on 2 to 6 spins.
  The search for the links and the solves cost below 1 s for 201 frequencies
  up to 6 spins, 10 s on 8, about 1 minute on 9 and 5 minutes on 10 (1024
  states, 1 to 3 GB). The rate equation alone took 0.2 s on 8 and 30 s on 10.
- `esrtk/floquet.py`: the driven master equation of the density matrix with
  the same relaxation, solved in Floquet harmonics without the
  rotating-wave approximation and with every element of the density matrix
  (`method="floquet"`, ED only, up to 64 kept states). It is the reference
  of the two above, and its DC part agrees with a dense superoperator to
  1e-12. The relaxation is applied by matrix products and the system solved
  by GMRES: about 5 ms per frequency on 4 spins, 30 ms on 5 and 0.15 s on 6,
  where the sparse LU of the first version took 0.2 s on 4 and 16 s on 5.

Two rules. An exact degeneracy (DEG_TOL of the width of the kept spectrum,
plus sigma_n + sigma_m on the DMRG route, where two Ritz energies are only
known to that) between states coupled by V, D or K, with one of them
populated or reached, raises, because the populations inside the level depend on the
basis the eigensolver picked. A near degeneracy is not refused, since the
coherence between the two levels is then kept, and `method="floquet"` is the
check for close lines. And no TASK, KPM or
correction vector: at the temperatures of the experiments (1 K against
10 to 30 GHz) the excited states are populated, the tangent space of the
ground state does not hold the transitions out of them, the DC part needs
<n|D|n> of the final states, and line widths of 1e-8 eV need poles with
an analytic line shape. `tests/test_esr_stm.py` pins the Bloch formula,
the power-broadened width, the steady state of `lindblad.py` in the
rotating frame, Floquet against the rates on a dimer, the angle
dependence of the DC amplitude, the singlet to T0 line, the four lines of
the Yang et al. dimer, the zero-field raise, the sparse ED route, DMRG
against ED on `"python"` and v3, the incomplete-manifold raise, a
Hubbard atom with its charge blocks on both spinful chains, `f_ref`
against a moved window, the saturated solve against the dense rate
equation, and the raises on a drive across charge blocks, on a relaxation
with two stationary states, on a non-Hermitian drive and at zero field on
DMRG.

### 4.9 TDZ / complex-time-evolution dynamical correlator

`tdz.py` implements `submode="TDZ"` (Cao, Lu, Stoudenmire & Parcollet,
"Dynamical correlation functions from complex time evolution",
arXiv:2311.10909): instead of evolving along the real-time axis
(`submode="TD"`, `timedependent.py`), it evolves along a complex-time
contour `z(t,alpha0)`, whose negative imaginary part damps high-energy
content as the simulation proceeds, keeping the MPS bond dimension
needed for a given accuracy much smaller than under real-time evolution
alone. The true real-time correlator is then recovered order by order
via a perturbative Taylor expansion in `alpha0` around the simulated
contour (`_reconstruct_real_axis`, hardcoding the paper's own explicit
n<=4 Appendix-B formulas). Each order needs only a fixed set of
precomputed overlap targets (`{H^n(B|GS>)}`, built once via repeated
`toMPO`/`StaticOperator` application, independent of t) plus pure scalar
contour integrals -- no new tensor-network machinery beyond a single new
per-step propagator primitive:

- **`itensor_version` 3 or `"python"`, `tevol_method="TDVP"`** (the
  paper's own setup): a single two-site-TDVP step with a *complex* time
  argument -- `pyitensor/tdvp.py`'s Krylov-exponentiation core
  (`_lanczos_expm_multiply`) was already fully generic to complex
  coefficients with no changes needed; `mpscpp3/chain_session.h`'s
  `Chain::tdvp_step` (moved from a private helper to a public method and
  widened from `double dt` to `Cplx dt`) simply forwards to the vendored
  `TDVP/tdvp.h`, which documents its own time argument as natively "real,
  imaginary, or complex". Forwarding it correctly turned out to need one
  more thing than the widening, and it is the subject of the paragraph
  below.
- **`itensor_version=2`** (mpscpp2 has no TDVP at all): a single
  MPO-Taylor step, `Chain::evolve_taylor_step` in both
  `mpscpp2/chain_session.h` and `mpscpp3/chain_session.h` (the latter as
  a cross-check / non-TDVP alternative), built on the existing
  `evoloperator()` Taylor-expansion of `exp(z*H)` (also mpscpp2-only,
  now widened from a real `dt` to a complex `z` throughout, including
  `pyitensor/chain.py`'s own `_evoloperator`) -- the pre-existing
  deliberately-reproduced "z^3/6 multiplies H2 not H3" quirk (see
  CLAUDE.md) is unaffected by this widening.

**`DoNormalize` is set from `dt`, not hardcoded** (2026-09 audit, finding
#7). `exp(-i H dt)` preserves the norm only for *real* `dt`; along a
complex-time contour the decay of `||psi||` **is** the physics — it is
precisely the damping the reconstruction above inverts.
`Chain::tdvp_step` used to pass `{"DoNormalize",true}` unconditionally,
so on `itensor_version=3` every complex step was rescaled back to unit
norm and the damping was deleted. It now passes `dt.imag()==0.0`. This
changed numbers: at the audit's own configuration (n=4, Heisenberg +
`0.3*Sz`, `es=linspace(-20,20,4001)`, `delta=0.1`) the audit recorded
v3's `submode="TDZ"` spectral function integrating to **0.340842**
against the exact sum rule
`int S(w) dw = <Sz0 Sz0> = 0.25`; re-measured after the rebuild it
integrates to **0.249508** — the same value `itensor_version="python"`
has always given, and the same value v3 itself gives with
`tevol_method="MPO"`, which routes around `tdvp_step` entirely. (That
`"MPO"` control is what pinned the cause here rather than in `tdz.py`'s
shared reconstruction; all four combinations — v3/`"python"` x
`"TDVP"`/`"MPO"` — now read 0.249508.) Any recorded `itensor_version=3`
`submode="TDZ"` spectrum from before this is ~36% too heavy and is not
comparable.

Two pieces of earlier recorded reasoning are superseded by that, and are
kept here rather than deleted because both were plausible. The 2026-08
audit's finding #10 attributed the residual TDZ inaccuracy to `tdz.py`'s
own reconstruction — but that reconstruction is shared Python code and
`"python"` was already getting the right answer through it, so the
reconstruction was never the culprit. And finding #9's "Where a fix goes"
explicitly advised *against* flipping this flag, "since `tdz.py`'s
complex-time path and `metts_vev` depend on its current semantics". That
is exactly backwards for the `tdz.py` half — the complex-time path is the
one thing forced normalization cannot survive — and a no-op for the
`metts_vev` half: both imaginary-time call sites already follow every
step with their own explicit `phi /= sqrt(innerC(phi,phi).real())`, so
they are unaffected by which way the flag goes (and are now safe from
underflow over a long beta besides). The real-time callers
(`quench_tdvp`, `evolve_and_measure_tdvp` and their `_gse` siblings) pass
a real `dt` and restore the input norm themselves, so they are unaffected
too — their restore now also absorbs the small truncation drift that
forced normalization used to mask.

The forward state takes a global subspace expansion before each of the
first two complex-time steps when a term of H skips a site and a bond of
B|GS> is below full (`tdz._start_expansion_steps`, TDVP, AUTO and TDVP_CBE
on v3, `"python"` and `julia_live`), with its own counter rather than
`tdvp_gse_sweeps`: from Cdag_0|GS> of a `Spinful_Fermionic_Chain` the
two-site steps never opened the first bond, and TDZ was 0.79 of the peak
off on 6 sites, 2.6e-5 after (2026-12-18b audit).

Current scope: only the "greater" branch of the correlator is simulated
along the contour (the same simplification `submode="TD"` already
makes), fed into the same windowing and frequency stage as `"TD"`
(factored out into `timedependent._fourier_transform_correlator` so both
submodes share it, and since the 2026-09-24 audit's finding 7 evaluating
the damped sum directly at each requested frequency rather than
interpolating an FFT grid of spacing about `1.05*delta`, which is what
the 3.31e-02 TDZ residual once attributed to the contour was; the contour's
own share is about 1e-06 at a large delta, see the next paragraphs) and
then into the same Lehmann assembly
(`timedependent.lehmann_density_from_one_sided`, see §4.8), which is
what supplies the `t<0` half and turns the one-sided transform into the
density. The backward half comes from the adjoint pair on the *same*
contour rather than from the paper's own second run at
`alpha0 -> -alpha0`, which is affordable because the contour's damping
of each Lehmann term is real and pair-independent.

The error of the expansion back to real time is set by $\alpha_0DT/2\pi$,
with D the energy of the lines and T the total time, and not by $\alpha_0$
alone. So at a fixed angle a smaller delta loses the lines at high energy.
The default `alpha0` is therefore the smaller of 0.1 and the cap of
`tdz._default_alpha0`, and the size of the last order is checked against
`LAST_ORDER_TOL` = 3e-2, with a warning that names `alpha0`. On 6 sites the
default call is 2.7e-3, 2.6e-3 and 2.2e-3 of the peak off at delta 0.1,
0.05 and 0.025, where it was 2.9e-3, 1.4e-2 and 1.0e-1 at the fixed angle.

The time step of TD and TDZ follows the lines too
(`timedependent.time_step`). The default is `DEFAULT_DT` = 0.1, halved
until dt times the energy scale of the excitations of the pair
(`excitation_reach`) is at most `REACH_PHASE` = 1, and until dt times
`delta` is at most `DELTA_PHASE` = 0.05. The second one keeps the damping
sampled when the lines lie low against `delta`. A given `dt` that is too
long for them is used and warned. `REACH_PHASE` was measured on one
truncated chain only. With `factor` above 1 the series is interpolated by a
cubic spline of spacing exactly dt/factor. Before, the lines were shifted,
5.6e-2 of the peak at `factor=10`, and it is 2.4e-3 now at every factor
(`tests/test_audit_2026_12_23_spectral2.py`).

`"TEBD"` and `"MPO"` (`itensor_version=2` always takes the latter) are of
second order, and their error is not that of TDVP. A line at energy R is
c dt^2 R^3/delta of the peak off, with c up to 0.026 for TEBD on five short
chains and 0.07 on 36 sites, and up to 0.036 for the Taylor step. The Taylor
step also grows the states at the top of the band, by exp(nt (W dt)^4/8) with
W the band width. `time_step(integrator=)` halves the default `dt` until the
first is below `STEP_ERROR` and the exponent below `STEP_GROWTH`, and warns
about a given `dt` that is far above them. W costs two ground states, for the
Taylor step only.

### 4.10 Where "silently wrong" was structurally possible

The 2026-08 audit (`docs/audit_2026_08_hole_hunt.md`) found that most of
this codebase's silent-wrong-answer bugs shared one shape: **a dispatch
decision taken before the information that should inform it**. The
architecture now guards each of those points, and they are worth knowing
as a class, because new code can reintroduce any of them.

- **A short circuit ahead of a cache key.** `gs_energy()`/`get_gs()`
  returned on `computed_gs` alone, before `groundstate.gs_energy_single()`
  and its send-cache -- which correctly keys on
  `maxm`/`nsweeps`/`cutoff`/`noise`/ramp/sector -- was ever entered, so a
  convergence ramp over `sc.maxm` on one chain returned the first energy
  every time. The key now lives in `groundstate.solver_key()`, is recorded
  on the chain when a state is stored, and `groundstate.gs_is_current()`
  is what the short circuit tests. A state injected via `set_gs()` or
  `set_initial_wf()` is not current until `gs_energy_single()` has handed
  it to the session (`groundstate.mark_injected`; before the 2026-09-24
  second-pass audit it was "returned unconditionally" on the Python side
  only, and every DMRG correlator measured the session's own solved
  state instead, findings 11 and 12). `get_gs()` kept a copy of the short
  circuit ahead of `wf0=` after `867e2b4` fixed `gs_energy()`'s, so a solved
  chain ignored `get_gs(wf0=x)`; both now test the same condition, and a
  keyword that should bypass one must bypass the other (2026-09-25,
  get-gs-wf0). That condition, `groundstate.stored_answer_holds(self,
  kwargs)`, is itself the short circuit inverted since the 2026-09-25b
  pass: the stored answer comes back only for a call it already answers,
  a current state with no `wf0=` and, on the session backends, nothing
  but `reconverge=False`/`None`, `maxde=None` and `maxdepth=` (on
  `julia_live`, nothing at all), and every other call goes to the solver,
  which reads the keyword or raises on it under its own signature exactly
  as on a chain that is not current; `get_excited(n=1)` follows. Written
  the other way round, "current and no `wf0=`", it returned before any
  other keyword was read, so a misspelled `wf=x` or `reconverg=False` was
  swallowed on a solved chain and raised on a fresh one, `maxde=` came back
  unrefined ($-4.1431954920$ against $-4.2580352072$ on a 10-site chain at
  `maxm=3`), `reconverge=True` did not sweep, and on a non-Hermitian chain
  `gs_energy(H=H2)` answered with the stored energy of H (2026-09-25b
  record, finding 5). `reconverge=False` and `maxdepth=` alone stay on the
  stored answer on purpose: for a state taken as it was set the session has
  no energy of its own, so its `gs_energy(skip_dmrg=True)` would sweep it.
  `julia_live`, which has no session, marks an injected state
  the same way and takes it in `groundstate._gs_energy_julia()`, whose
  `get_gs_dmrg()` always solves and clears the stale Link prime level of a
  supplied start; it records a solver key since the 2026-09-25b pass, where
  a `maxm` ramp on one chain used to return the first energy every time
  (-3.194321 at `maxm` = 2, 4 and 16 on an 8-site Heisenberg chain, against
  `"python"`'s -3.186822, -3.371801, -3.374933). Every injected state is
  normalized once, where it becomes the chain's, by
  `groundstate.unit_copy()`: `mark_injected()` stores the unit-norm copy,
  and so do the `wf0=` copies of `gs_energy_single()` and
  `_gs_energy_julia()` and `_take_injected_state()`, and a norm of zero or
  not finite raises `ValueError`. Normalizing at injection rather than in
  each reader is the point: `e0`, the session's `vev()` and the fluctuation
  divided by $\langle x|x\rangle$ while KPM, CVM, TD, TDZ, ROOTN,
  `evolve_and_measure()` and, on ED and `julia_live`, `vev()` did not, so
  one state was read at two normalizations (2026-09-25b record, finding
  1). The explicit `wf=` of `evolve_and_measure`/`evolution_ABA` is left as
  given. The two
  non-Hermitian entry points, `nhdmrg.gs_energy_nhdmrg()` and
  `gs_energy_generalized_nhdmrg()`, record H as sent
  (`_record_hamiltonian_sent()`), as the Hermitian `gs_energy_generalized()`
  now does through `send_hamiltonian()`: before, `ground_state_on_session()`
  found H missing at the first correlator and re-solved over the solve's
  state, a second solve after a plain one and a lost state after a
  generalized one (2026-09-25, generalized-cache).

- **A precondition tested ahead of the dispatch it should qualify.**
  `dynamics.get_dynamical_correlator()` tested Hermiticity *before*
  branching on `submode`, so a non-Hermitian Hamiltonian silently routed
  every submode to the explicit CVM resolvent. The check is now
  per-submode: KPM and CVM/CVM\_explicit have genuine non-Hermitian
  implementations, EX/maxent are backend-agnostic and pass through, and
  everything else raises. On ED the tables of `resolver.py` say it. The
  `julia_live` branch had already been fixed this way and is what the
  others now follow.

- **An `else` branch doing two jobs.** Each `tevol_method` dispatch chain
  ended in a bare `else` that ran the legacy MPO-Taylor integrator. That
  branch is the documented fallback for a backend without TDVP
  (`itensor_version=2`), and it was also catching every misspelling.
  `timedependent.check_tevol_method()` now validates the *name* up front
  at all three dispatch sites (`evolution_dmrg_DC`,
  `evolve_and_measure_dmrg`, `tdz.py`); backend capability still falls
  back exactly as before.

- **`**kwargs` with no consumer.** `kpmdmrg.dynamical_correlator_moments`
  absorbed every unknown keyword; its sibling submodes always raised.
  Solver parameters are chain attributes, never call arguments, so
  anything unrecognized now raises `TypeError`.

- **Resolution done in the branches instead of before them.** The
  documented string form of `name=` (`"ZZ"`, `"cdc"`, ... plus `i=`/`j=`)
  was understood only by whichever submodes happened to call
  `operatornames.str2MO` themselves. It is now resolved once in
  `Many_Body_Chain.get_dynamical_correlator`, which is also the only
  object that *can* resolve it -- an `EDchain` has no `Sx`/`Sz`/`C`
  attributes of its own.

Two `mpscpp3` entries belong to the same audit and are specific to
QN-conserving (`set_conserved_sector`) mode:

- `Chain::reduced_dm` flattened the density matrix with `rho.visit()`,
  which enumerates only the **stored** blocks; with QN-carrying indices
  that is a handful of 1x1 blocks rather than the full `dim*dim`, and
  `bindings.cc` copied that short vector into an uninitialized array. It
  now reads the elements explicitly by index (`eltC(rho,s(a),prime(s)(b))`,
  the convention `op_charge()` documents), and the binding size-checks.
- `Chain::sector_terms` validated each term's **net** charge only, so a
  net-neutral term could still pile an impossible charge onto a single
  site (`Cdag_0 C_1 Cdag_0 C_1`, which the four-point correlator produces
  routinely) and abort the process inside AutoMPO. It now also composes
  each site's own factors: an identically-zero product drops the term
  (matching ED), and a charge the site cannot carry raises
  `std::invalid_argument` -- catchable, unlike ITensor's own `Error()`.

**The 2026-09 audit** (`docs/audit_2026_09_hole_hunt.md`, 36 confirmed
findings) supplied six more entries. Two are fresh instances of patterns
already listed above -- which is the main thing *they* teach: a pattern
being guarded at the site where it was found does not retire it -- and
four are patterns this list did not have.

- **A second `**kwargs` with no consumer.**
  `Many_Body_Chain.gs_energy_fluctuation(**kwargs)` accepted the whole
  API's kwargs and forwarded none of them, so
  `gs_energy_fluctuation(mode="ED")` returned the DMRG number
  byte-for-byte while `sc.mode="ED"` on the same chain returned a
  different one -- i.e. the documented way to cross-check a convergence
  diagnostic against the exact solver silently did not. The kwargs now
  reach both `vev` calls, and `npow=` is rejected by name (the method
  defines the power itself).

- **A third `**kwargs` with no consumer.** `Many_Body_Chain.__init__
  (**kwargs)` handed every keyword to `initialize()`, which reads none, so
  every model constructor dropped its settings and `Spin_Chain(sites,
  maxm=50)` ran at `maxm=30`. Keywords are now checked by
  `sites.check_settings()` before any session is built and assigned after
  `initialize()`, all of them, `mode` included, so that a constructor keyword
  is exactly an assignment made afterwards. Applying `mode` first was tried
  and is the wrong shape: a chain built at `mode="ED"` then had no session
  to go back to. `rootndmrg.dynamical_correlator` had the same `**kwargs`,
  which swallowed `i=`/`j=` of a string name on the lower-level route and a
  misspelled `nkry` (2026-09-25, init-kwargs and rootn-ij).

- **A second instance of "resolution done in the branches", this time
  via an override.** `Parafermionic_Chain` carried its own
  `get_dynamical_correlator`, which was the base method's two branches
  verbatim *minus* the two things the base method does before them:
  `mode = self.get_mode(mode=mode)` and `operatornames.str2MO`. It was
  the only model-class override in the tree skipping either. So an
  enforced `self.mode="ED"` — and every DMRG→ED fallback `mode.py` makes
  on its own — was ignored and the call went to DMRG regardless, which on
  `itensor_version=3` reached `Chain::kpm_dynamical_correlator` with
  `have_H_` false, where ITensor's `Error()` calls `abort()`: the user's
  whole process died with `SIGABRT`, uncatchable from Python. The fix was
  **deleting** the override rather than patching `get_mode()` into it —
  there was nothing else in it, and deletion fixed the `name="ZZ"`
  resolution facet in the same stroke. An override that reproduces a
  dispatcher's branches is a dispatcher that will drift.

- **A stale type test.** `mpsalgebra.applyoperator`/`summps` selected
  their ED branch on `type(wf)==np.ndarray`, which no ED route has
  produced since `EDchain.get_gs` started returning an
  `edtk.edchain.State`. Both branches were therefore dead and every ED
  call fell through to a bare `raise` ("RuntimeError: No active exception
  to reraise"). `applyinverse`, in the same file, had already been
  updated to test `State` and was the in-file proof that the convention
  had moved. The lesson is narrower than "use `isinstance`": a branch
  keyed on a *representation* has to be revisited when the representation
  changes, and nothing makes that happen automatically. These primitives
  now resolve the backend from the wavefunction's own type
  (`mpsalgebra.wavefunction_mode`) and treat an explicit `mode=` as a
  consistency check rather than a switch, since for them the wavefunction
  *is* the backend.

- **Validate the attribute, not just the argument.**
  `mode.py::resolve_mode` checked the `mode=` call argument against the
  two legal strings and returned `self.mode` unchecked, so
  `sc.mode = "ed"` made `get_gs()` fall off the end of its `if`/`elif`
  and return `None`. And the check sat *after* the automatic ED
  fallbacks, so validating `self.mode` where it is read would not have
  been enough either: on a 2-site `itensor_version=3` chain, or one with
  no compiled extension, the fallback returns `"ED"` before that line is
  ever reached -- exactly the chains where the wrong solver is hardest to
  notice. Both names are now validated at the top of the function, before
  any fallback can return, against `mode.VALID_MODES` via
  `mode._check_mode`. Worth knowing alongside it: the pure algebra
  primitives (`overlap`, `aMb`, `random_state`, `reduced_dm`,
  `compute_entropy_single`) deliberately call `resolve_mode` rather than
  `get_mode` -- they need to see the automatic ED fallbacks, but not
  `get_mode()`'s conserved-sector guard, which is about *which ground
  state answers a solve* and not about an inner product between two
  states the caller already holds.

- **A convention with no normative statement, so five implementations
  each picked the formula its own algebra made cheap.** This is the new
  pattern, and it is the same defect one level up: not a dispatch taken
  before the information that should inform it, but a dispatch with no
  definition behind it at all. `get_dynamical_correlator` promised that
  every `submode` returns the same quantity, while `submode="KPM"` (a
  Chebyshev expansion of the spectral density, which has no notion of a
  retarded resolvent), `submode="ED"` (an explicit Lehmann sum), `cvm.py`
  (a correction-vector linear solve) and `algebra/rootn.py` plus its MPS
  twin `rootndmrg.py` (a fractional resolvent, once each on the ED and
  the DMRG side) each returned whichever of the complex Lehmann density
  and $-\frac{1}{\pi}\mathrm{Im}\,G^R$ came out of its own formulation -- and
  the two differ by
  $\sum_n \mathrm{Im}(M_n)(\omega-D_n)/(\pi[(\omega-D_n)^2+\delta^2])$ in
  the Lehmann weights $M_n = \langle 0|A|n\rangle\langle n|B|0\rangle$
  (poles $D_n$, broadening $\delta$), i.e.
  they coincide exactly whenever every $M_n$ is real and diverge only
  when one is not. $A \neq B^\dagger$ is *not* the discriminant: a real
  Hamiltonian with real operators has real $M_n$ either way (measured,
  4-site Heisenberg, `mode="ED"`, $A=$ `Sz[0]`, $B=$ `Sz[1]`:
  `submode="ED"` and `submode="CVM"` agree to 6.6e-15 on a peak of
  0.42). Where the weights *are* complex the gap exceeds the correlator
  itself -- 0.5746 against a peak of 0.4257 on the 4-site
  complex-hopping fermionic chain `cvm.py`'s own comment records.
  Nothing was locally wrong anywhere; what
  was missing was one place saying which quantity the library returns.
  That place is now `src/dmrgpy/dynamics.py`'s module docstring; §4.8
  above records the resolution, and every submode implementation points
  at it. The same shape turned up twice more on 2026-09-22, which is why
  it is worth recognizing rather than remembering: `submode="TD"`/
  `"TDZ"` returned the one-sided transform their own algebra produced
  rather than the density, and `delta` meant three different widths
  under `submode="KPM"` depending on which route answered. Both were
  resolved the same way as this one, by a normative statement plus a
  single shared implementation
  (`timedependent.lehmann_density_from_one_sided`,
  `algebra/kpm.py::polynomials_for_broadening`) rather than by
  correcting each route in place.

- **A two-field switch with no rollback, i.e. a dispatch left
  *inconsistent* rather than taken too early.**
  `setup_cpp`/`setup_python`/`setup_julia` assigned
  `self.itensor_version` and only then called `initialize()`, so a raise
  in `initialize()` left the new version label sitting beside the
  previous backend's `self._session`. Everything keying on the session
  then kept answering correctly off the stale one
  (`gs_energy(mode="DMRG")`) while everything keying on
  `itensor_version` -- `tevol_method`'s "TDVP only on
  `itensor_version==3`", `__deepcopy__`'s
  `cppext.get_backend(self.itensor_version)` -- acted on a backend the
  chain never actually reached. The fix has the same shape as the rest of
  this list: decide first, publish afterwards. `_switch_backend`
  snapshots all three fields and restores them if `initialize()` raises
  (§4.3).

- **A tolerance with units.** Two thresholds were absolute where the
  quantity they judged was not: the Hermiticity probe's $10^{-4}$ on an
  unnormalized norm, so the Hermitian/non-Hermitian dispatch depended on
  the units the Hamiltonian was written in, and the pure-Python MPO
  builder's relative cutoff measured against a dead identity channel, so a
  small enough operator was compressed away (2026-09-24 third pass,
  findings 12 and 13). Both now judge a scale-free quantity. The same pass
  found `gs_energy_fluctuation()`'s $\langle H^2\rangle-\langle H\rangle^2$
  truncated at `maxm`, the error of a small difference of two large numbers
  set by an unrelated parameter (finding 7); it subtracts
  $\langle H\rangle$ first now.

**The 2026-09-25b hunt** (`docs/audit_2026_09_25b_hole_hunt.md`, 29
findings over `e7b1196` and one found during its fix pass) found mostly
fresh instances of patterns listed above, next to sites where those
patterns had already been guarded, which is the lesson the 2026-09
entries already drew.

- **A tolerance with units, seventeen more times.** The relative term
  cutoff of `e7b1196` let an operator or a Hamiltonian written in small
  units reach code that had never seen one, and seventeen findings are a
  quantity in absolute energy units further down that then decides
  something: CVM's `cvm_tol` and its two early exits, the $A^\dagger=B$
  gate of `CVM_explicit`, the non-Hermitian CVM/INV and the variational
  CVM solver (removed where it could only refuse a correct answer, and
  decided by `canonical.is_dagger_pair` first and a relative
  `is_zero_operator` second where it picks the solver), the ED deflated
  eigensolver's windows (§4.3), ROOTN's Lanczos breakdown, the thermal
  anneal's step and early return, NH-DMRG's tie window and certificate,
  VUMPS's residual reference, v3's Arnoldi stops, the KPM same-vector
  test and the C++ solver scale read off the raw term list (§4.4). Each now
  judges a quantity read from the operator it is about, or runs the solve
  at unit scale, and several of the new scales are capped at one
  ($\min(1,u)$, $\min(1,\lVert A\rVert)$) so that the test is the old one,
  byte for byte, at ordinary units.
- **A dispatch reading the wrong party's information.** `resolve_mode`
  let a chain's `mode="DMRG"` override a call's `mode="ED"`, although the
  call cannot tell an explicit `"DMRG"` from its own default (§4.3,
  finding 3).
- **A short circuit ahead of the keywords, and a route with no keyword
  consumer.** `stored_answer_holds` inverts the first (above, finding 5).
  On every route that resolves to ED, `gs_energy()` passed none of its
  keywords on, so `gs_energy(wf0=x, reconverge=False)` left the ED ground
  state on the chain and a misspelled keyword was swallowed (finding 2);
  `gs_energy()` and `get_gs()` now read them through one helper,
  `groundstate.ed_ground_state()`, and `Fermionic_Chain.gs_energy()`'s own
  ED branch, a third entry point that dropped them the same way, delegates
  to the base class.
- **A precondition tested where the missing thing is first touched.** A
  chain with no Hamiltonian failed with an error naming whatever first
  touched the `None` (`'NoneType' object has no attribute 'get_dagger'`).
  `groundstate.require_hamiltonian()` raises the `ValueError` of
  `get_hamiltonian()` instead, from `Many_Body_Chain.is_hermitian`, which
  every DMRG reader probes first, and from `Many_Body_Chain._ed_reader()`,
  through which the ED readers take the ED object (finding 6).
- **A value with two meanings.** `e0` after `gs_energy_generalized()` was
  $\lambda$ to some readers and the state's energy to others (§4.5,
  finding 8), and on `julia_live` also the KPM window's lower edge, which
  the `mark_lower_edge()` mark now decides (§4.6, finding 10).

### 4.11 The capability table and the experimental mark (`capabilities.py`)

Which backend can do what is written once, as data, in
`src/dmrgpy/capabilities.py`. Each row is a `Capability`: a key, the
section of `ROADMAP.md` it belongs to, one status per backend of
`BACKENDS` (v3, `"python"`, `"julia_live"`), the public chain methods it
accounts for, whether it is experimental, and the tests of its validation
gate. The statuses are `"yes"`, `"partial"`, `"no"`, `"na"` and
`"untested"`. A call whose status is `"no"` raises
`capabilities.REFUSAL`, which is `NotImplementedError` on every backend.

`ROADMAP.md` shows the same table to a reader, with a note per row. The
notes are written by hand and stay there. Only the three status cells
belong to the table. Each row of `ROADMAP.md` starts with a hidden tag,
`<!-- cap:key -->`, that joins it to its row in the code.

Three tests keep this true.

- `tests/test_capabilities.py` checks the bookkeeping. A row of
  `ROADMAP.md` without a tag fails, a key without a row fails, and a
  status cell that differs from the table fails. Every public method of a
  chain class must be in the `methods` of a row, in `INFRASTRUCTURE`
  (methods that compute no physics), or in `UNLISTED` (methods with no row
  yet). So a new public method cannot land without a status per backend.
- `tests/test_capability_conformance.py` checks what a cell claims. A
  probe is one small public calculation of a capability. Where the status
  is `"yes"` or `"partial"` the probe agrees with its reference, which is
  the same probe on a chain pinned to ED, or an exact number where ED has
  no route. Where the status is `"no"` the probe raises `REFUSAL`. Each
  probe first checks that the chain really resolves to DMRG, so a silent
  fallback to ED cannot make a cell pass. A probe checks one instance of
  its row, on 4 to 6 sites, and not everything the row names.
- Three sets can only shrink, and the tests pin their sizes: `UNLISTED`,
  `GRANDFATHERED` (below) and `NO_PROBE`, the rows that have no probe yet.

A cell that disagrees with its probe is not settled by an edit of the
table. It goes into `KNOWN_DISAGREEMENTS` of the conformance test with its
reason, as a strict xfail, until the code is fixed or the author decides.
A cell that fails in a fraction of the runs goes into `KNOWN_UNSTABLE`
with the measured rate, as an xfail that is not strict, since random
starts stay random. The cells of `julia_live` are compared at ten times
the tolerance of the probe, since every solve there starts from a random
MPS.

**The tables that choose a method (`resolver.py`).** On `mode="ED"`,
`get_dynamical_correlator` finds its method in two tables. A `Kernel` is one
method: the submodes it answers to, the conditions it needs, the keywords it
takes, and the function that computes the curve. A `Reduction` turns a call into
a simpler one, for example a pair that leaves the sector into the same pair on a
chain without it. `resolve()` applies the reductions in their order, checks the
keywords and `delta` before any solve, and gives a `Route`, and `Route.run()`
builds the chains and calls the kernel. A new method on ED is one function and
one record. DMRG still goes through the `if` statements of `manybodychain.py`,
`dynamics.py`, `thermalmps.py` and `sectorpair.py`, and the tables describe it
too, with a test that they agree (`tests/test_resolver.py`). The plan, and what
was measured, is in `docs/method_resolver_plan.md`.

**The experimental mark.** The validation gate of a new physics method is
agreement with ED at small size on at least two models, and with a second
MPS backend at a larger size, in the tests. A row is in one of three
states:

- experimental (`experimental=True`): its entry points carry the decorator
  `@capabilities.experimental("key")` and warn once per process with
  `capabilities.ExperimentalWarning`. A row that is reached by a keyword
  or a setting (a submode, `cvm_solver`) has no method of its own, so the
  branch that runs it calls `capabilities.warn_experimental("key")`, and
  the conformance test checks that its probe warns;
- stable with a gate: `gate=` names the tests that meet the gate, and the
  test checks that they exist;
- grandfathered: the row existed on 2026-12-01, when the gate was
  introduced, and is stable without naming its tests.

A new row goes in `_ROWS_SINCE_GATE` and is never grandfathered, so it is
experimental until its gate tests are written down. The row is the only
switch. A method graduates by one edit of the table (`experimental=False`
and its `gate=`), and the decorator stays where it is and becomes silent.
`reset_experimental_warnings()` makes every row warn again, for a test.

The first rows added after the gate, both stable with their gate tests, are
`algebra.mps_sum` (`mps_sum`, `tests/test_mpssum.py`) and `gap.charge`
(`get_charge_gap`, which was in `UNLISTED` until 2026-12-06). The gate
of `gap.charge` is the charge gap against ED restricted to the sectors on
three fermion chains (spinless, native spinful, interleaved spinful) in
`tests/test_audit_2026_12_06_misc.py`, and `"python"` against v3 at 14
sites in `tests/test_audit_2026_12_06_leads2.py`. Both leave `julia_live`
as `"untested"`: the code path is there and was not run.

How to add a public method: put its name in the `methods` of an existing
row, or add a row to `_ROWS_SINCE_GATE` with a status per backend, add
the matching row with its tag to `ROADMAP.md`, decorate the entry point
when the row is experimental, and give the row a probe in
`tests/test_capability_conformance.py`.

What the table does not do yet.

- The dispatch sites still test `itensor_version` by hand. The table
  states what they do and the probes check it, but the table does not
  drive them.
- The coverage test sees the chain classes only. An entry point that is a
  function of a module (`ysr`, `infinitechain`, `timedependent`) or a
  method of a class that is not a chain (`Thermal_Spin_Chain`) can land
  without a row. `Capability.functions` exists to list such entry points,
  and no test forces it.
- A new method can still be hidden by a new name in `INFRASTRUCTURE`, in
  `UNLISTED` or in the `methods` of a grandfathered row only by raising
  `MAX_NAMES_OUTSIDE_THE_GATE` in the test, which is an edit that a
  review sees.

### 4.12 The uncontracted sum (`mpssum.py`)

`mpssum.MPSSum` is a sum of states, sum_a c_a |b_a>, kept as its list of
pairs and never contracted into one MPS, so nothing is truncated to
`maxm`. `chain.mps_sum(states, coefs)` builds one; `MPSBasis(chain,
states).sum(c)` and `x.with_coefficients(c)` put several on one basis.
The states are those of the chain: MPS of v2, v3, `"python"` and
`julia_live`, or ED vectors, one kind per basis.

- **What it computes.** `overlap`, `matrix_element`, `expectation`,
  `norm`/`norm2` from the pair elements <b_a|O|b_b>, kept on the basis
  (the Gram matrix and one matrix per operator, each filled only where a
  sum needs it), so the sums on one basis share them. A one-site
  operator on v3 and `"python"` is read off the pair traces
  (`PairTraces`, one sweep per pair for every one-site operator, moved
  here from `esrtk/spectrum.py`, which re-exports it); anything else is
  one `StaticOperator.aMb` per pair, the MPO built once; ED stacks the
  vectors. `+`, `-` and a scalar act on the coefficients, a sum of two
  bases is their union with the known blocks copied, an operator times a
  sum applies it to every state (truncated as `op*psi` is), and
  `contract(method=)` is the session's `sum_mps_weighted` over the states
  with a coefficient (`"exact"` is never a default); v2 and `julia_live`
  sum pairwise. `method` has one vocabulary, `CONTRACT_METHODS` (None,
  `"exact"`, `"pairwise"`, `"densitymatrix"`), checked before the
  dispatch: an unknown name is a `ValueError` on every backend, and a
  known name a backend has no route for is `capabilities.REFUSAL`
  (`MPSBasis.contract_methods()`: `"pairwise"` on v3, `"densitymatrix"`
  on `"python"`, `"exact"` where `has_exact_sum()`, every name on ED).
- **Cancellation.** The pairs are exact against truncation, not against
  cancellation. Each pair element is rounded at about `ROUNDOFF` sqrt(L)
  = 8 eps sqrt(L) times the norms of its two states (times the scale w of
  the operator on the span), L the number of sites, so a quadratic
  quantity carries the estimate
  `ROUNDOFF sqrt(L) w sum_a |c_a|^2 ||b_a||^2`. On the sum x = (b - a)/eps,
  b = a + eps c, the norm from the pairs loses the digits twice (2e-8 at
  eps = 1e-4), the exact direct sum once, and a linear quantity <c|x>
  once with either. Measured on d22 (v3 and `"python"`, 30 seeds and eps
  = 1e-2 to 1e-6), the error of that norm was 0.86 to 1.08 eps
  sum|c|^2|b|^2 in median and at most 4.06 times it, so 8 eps, twice the
  worst case; one overlap of two random MPS rounds at 0.05 to 0.57 eps,
  near-parallel pairs worse. When b is an exact sum, a canonical MPS, the
  error grows with L: at most 3.8 sqrt(L) eps sum|c|^2|b|^2 from 8 to 100
  sites on both backends (31 eps at L=100 on `"python"`), hence the
  factor sqrt(L) since 2026-12-06.
  Above `tol` (relative, `TOL` = 1e-8 by default, one keyword per object
  and per call) a norm or an expectation value switches to the exact sum
  with nothing truncated (`MPSBasis.exact_sum`: maxm lifted to the sum of
  the bond dimensions of the states, cutoff 0, restored after) and warns
  naming the switch, where the
  backend has an exact sum (ED, `"python"`, v3 outside a sector) and the
  sum holds at most `EXACT_SUM_MAX` = 16 states; otherwise it returns the
  pair value with a warning that states the estimate. `info=True`
  returns the dict (`error`, `relative_error`, `tol`, `fallback`,
  `truncation_error`, `terms`; `truncation_error` is 0 on the fallback
  and None elsewhere). A bilinear quantity of two different sums only reports its
  estimate.
- **Where it pays.** At a bond dimension that truncates, the uncontracted
  sum is exact to rounding where the contracted one is not: on 8 and 10
  spins at chi = 2 to 4 (random MPS, Heisenberg eigenstates, the ESR
  Krylov basis with its eigenvectors, K = 2 to 38 states) the pair route
  gave the norm, <H>, <Sz_0> and an overlap to 1e-16 to 2e-15, against
  1e-3 to 0.9 for the sum contracted to `maxm` = chi. At the bond
  dimensions where the ESR route is used (10 to 14 spins, `maxm` 16 to
  64) the two agree to the truncation error of the contraction, and the
  gain is speed, on `"python"` at every size measured and on v3 only
  while the bond of H|b_a> is capped by the Hilbert space (see below).
- **The ESR Krylov route** (4.8l) reads its eigenstates from their
  coefficients (`spectrum._sum_spectrum`) instead of contracting each of
  them at `maxm`. Its sigma needs (H - E0)|b_a> with nothing truncated,
  since the density-matrix applications floor at 1e-8 of the result:
  `_exact_apply` contracts the MPO and MPS site arrays, makes one exact
  QR sweep from the left and reads them back by `mps_from_site_arrays`
  (v3's makes one sweep from the right only, and without the left one
  its h_a kept twice the bonds), and G2 = <h_a|h_b> costs N^2/2
  overlaps. Measured on d22 on one core, at a load of about 11 on 16
  cores from other jobs, so the times move by tens of per cent between
  runs: the call on the same DMRG states before and after, in one process
  (`chain(n, tip=True)` of `tests/test_esr_stm.py`, 12 states from DMRG,
  the excited-state solve included): 14 spins at `maxm=64`, 889 s to
  206 s on `"python"` (the contraction was 699 s) and 180 s to 115 s on
  v3 (63 s); 12 spins at `maxm=32`, 191 s to 70 s on `"python"` (119 s)
  and 25 s to 20 s on v3 (5 s). The read itself is 24 s ("python") and
  18 s (v3) at 14 spins, almost all of it the pairs of h_a. These sizes
  have the bond of h_a capped by the Hilbert space (64 and 128). Where
  `maxm` limits it, the bond of h_a is the MPO bond times `maxm`, and on
  v3 the read loses: 20 spins at `maxm=32` and `nkry=1500` (531 basis
  states, 149 eigenstates, h_a of bond 160), the call takes 1287 s
  against 1040 s with the contraction, since sigma costs 735 s (89 s of
  exact applications and 646 s for the 141 000 overlaps of G2) where the
  contraction cost 426 s; V, D, K and the norms are 29 s either way.
  Both reads end in the same degeneracy error at that size, so no curve
  was compared there. G2 from two MPO layers through the operator set
  (4.13) is not cheaper, 5.57 ms per pair against 4.66 ms, and its sigma
  is 3 to 12 times less accurate. On `"python"` the read wins where
  `maxm` limits too: 12 spins at `maxm=8` (h_a of bond 40), 4.4 s
  against 140 s. The read is used on both backends at every size, the
  author's pick of 2026-12-02, so that v3 and `"python"` take one route
  and raise in the same cases. The curves
  moved by 2.7e-8 and 2.6e-8 (14 and 12 spins, `"python"`), 1.9e-8 and
  4.2e-8 (v3) of the peak, the contraction error. Against the exact
  variance of the same uncontracted eigenstate from dense vectors, sigma
  read from the pairs was within 2e-6 (8 spins, `maxm=8`, "python") and
  1.6e-3 and 2.8e-2 (10 spins, `maxm=16`, v3 and "python", the largest
  on states with sigma near 2e-5 GHz) of it, where the contracted state
  was off by 0.49, 18 and 1.2 times. No state took the
  sigma fallback there; on 8 spins at a saturated `maxm=16` 3 to 4 of 16
  did, since their variance is below the floor of the pairs. Under
  `backend.set_backend("jax")` on the RTX A2000 every step of the object
  agrees with NumPy to 4e-14 on the same states (300 times slower at 8
  spins, small operations on a device), and the ESR route to 2.3e-10 of
  the peak (58 times slower).
- Tests: `tests/test_mpssum.py` (ED on a spin and a fermion chain,
  `"python"` against v3 on 16 spins, the shared pair elements, the
  estimate on the cancelling sum, the fallback, `contract`), the probe
  `algebra.mps_sum` of `tests/test_capability_conformance.py`, and the
  ESR tests in `tests/test_esr_stm.py`.

### 4.13 The operator set: a sum of MPO terms kept as a set (`pyitensor/mposet.py`, `mpscpp3/operator_set.h`)

We will now see the machinery for an operator that is never compressed
into one MPO. An operator set is

$$O = \sum_k c_k\, W_k^{(n_k)} \cdots W_k^{(2)} W_k^{(1)} + s,$$

a sum of terms, each a coefficient $c_k$ times a product of MPO layers
with the first layer acting first, plus a number $s$. The sum and the
products are never formed, so $O$ is the operator it says it is to
round-off at any size and cutoff. The coefficients and the number are
plain numbers outside the tensors, so a new frequency or a new shift
changes no environment.

The reason for this is that compressing a sum or a product of MPOs at the
DMRG cutoff truncates relative to a Frobenius norm over the whole Hilbert
space, which says nothing about the error on one state. The squared
operator $(H-c)^2+\eta^2$ of the variational correction vector, built that
way, lost its positivity from 16 sites on a Kondo chain and was $-355\,\eta^2$
off on 44 sites; compressing $H^2$ alone and keeping $-2cH$ and the number
outside moved the failure to about 44 sites ($-21.7\,\eta^2$) but did not
remove it (`docs/known_issue_ddmrg_compressed_operator.md`).

What the two implementations give, with the same surface:

- `OperatorSet` (`"python"`) and `opset::OperatorSet` (v3): `add(coef,
  layers)`, the scalar, `term_matrix_elements(a, b)` (the values of each
  product without coefficients, and $\langle a|b\rangle$) and
  `matrix_element(a, b)` $=\langle a|O|b\rangle$, by one environment walk
  per term with nothing truncated.
- The environments of a two-site sweep, one tensor per term, all built
  against the same bra piece (`extend_left`/`extend_right`/
  `right_environments` on `"python"`, `extend` on v3), and the local
  two-site action, $\sum_k c_k P_{k,\mathrm{eff}} v + s v$
  (`two_site_matvec`, `product`).
- On the session of both backends: `operator_set_matrix_element(terms,
  scalar, a, b)` with `terms` a list of `(coef, [MPO, ...])`,
  `hamiltonian_mpo()` and `build_operator(terms)` to get the MPOs, and
  the two routes built on it below. `julia_live` and v2 do not have it.

Layers of one product get their site legs at prime levels
$p_k\to p_{k+1}$ with $p_0=0$, $p_n=1$ and $p_k=100+k$ in between, and
fresh links (sim on `"python"`, links primed by $1000+k$ on v3), so the
same MPO can appear twice in one term ($HH$) without its legs meeting, and
the last layer ends at prime level 1 as a single MPO does. A single layer
is kept as it is. ITensor's own `LocalMPOSet` sums MPOs lazily in the same
spirit, and `mpscpp3/TDVP/tdvp.h` uses it for a set of MPOs, but it has
no coefficients, no number, no product of layers and no
$\langle a|.|b\rangle$, so the environments are built by hand, as
`Chain::implicit_factor` does.

The cost: a two-layer term carries $D^2$ MPO channels in its environments
for an MPO of bond dimension $D$, and the local action contracts the two
layers one after the other, about $D/2$ times cheaper than one MPO of bond
dimension $D^2$ would be. On the Kondo chain ($D=6$) a matrix-vector
product of $HH-2cH+s$ costs about 3 times that of the compressed MPO of
$(H-c)^2+\eta^2$ on 16 and 20 sites at bond dimension 32 on `"python"`.
A sweep of the correction vector costs 3 to 4 times the old route on
`"python"` and 9 to 10 times on v3 (12 sites at bond dimension 32: 4.4 s
to 39.7 s on v3, 12.3 s to 38.0 s on `"python"`). Everything stays in
real arithmetic. The cause is the number of channels: v3's AutoMPO gives
H a link of dimension 8 in the middle of this chain, so the two-layer
term carries 64 channels, where the compressed MPO of $(H-c)^2+\eta^2$ had
10. One local action costs 16.3 ms against 0.66 ms at bond dimension 21
to 24 (12 times the multiply-adds, which also run at half the rate), and
the four contractions with the layer tensors take 11.8 ms of it; the
number of local iterations is the same (3261 against 3200 per sweep).
The old v3 route was fast BLAS on a small operator, while `"python"`'s
old route was dominated by overhead, which is why the factor is 9 on v3
and 3 on `"python"`. Most of the 64 channels are linearly dependent; an
exact reduction (deparallelization, Hubig et al., PRB 95, 035129) would
remove them without a truncation relative to the Frobenius norm, and is
not done.
On `"python"` every array comes from `backend.xp()` and nothing is written
in place, so the set runs on the GPU: on d22's card, `set_backend("jax")`,
a matrix element and two correction vectors on 8 sites agree with NumPy to
2e-11 and 1e-13.

**The variational correction vector** is the first consumer
(`cvm_solver="variational"`, `pyitensor/ddmrg.py`,
`Chain::ddmrg_correction_vector`). Its $M$ is the set
$HH - 2cH + (c^2+\eta^2)$, $c=E_0+\omega$, whose local action is
$P(H-c)^2P+\eta^2\geq\eta^2$ by construction, with $P$ the projector on the
tangent space of the state. Its right-hand side $b=-\eta B|GS\rangle$ is
applied exactly (`exact_apply_mpo` on v3, and in a sector the
density-matrix apply at cutoff $10^{-16}$), so the functional of any state
is not below its exact minimum and the weight is not above the exact one.
The start is $b$ (or the previous frequency's vector) made left-canonical
and truncated to `cvm_maxm` on the way back to site 1, the same on both
backends. `cvm.py` reads `ddmrg_operator_check()` once per call, the
values of $HH$ and $H$ on the ground state from the set and from $H$
applied without truncation, and raises at any frequency where
$\langle GS|M|GS\rangle$ is off by more than $\eta^2/10$ plus $10^{-10}$ of
the terms that cancel. The local conjugate gradients stop at a relative
residual of $10^{-10}$ or at `cvm_local_maxiter` iterations (default 200),
and the route warns when solves of its last sweep end at the cap;
`info=True` returns the counts, the smallest curvature, $W$ per sweep and
the cost. The sweeps stop when no local solve of the last one ended at the
cap and $W$ moved in it by at most the larger of $10^{-6}|W|$ and a tenth
of the mean truncation loss of a half sweep. `cvm_nsweeps` (6) is the
largest number of sweeps. Sweeps that end there with $W$ still moving by
more than a tenth of `cvm_weight_tol` warn. `info` gives the change as
`last_change`, and `converged` is False. The rule is written three times, in
`ddmrg._settled`, in `Chain::ddmrg_correction_vector` and in
`mpsjulialive/ddmrg.jl`. The unit scale `hscale_up_` of the old v3 route is gone: no
absolute threshold of ITensor is met here.

Its weights near a pole are too low at a fixed `cvm_maxm`, and this is the
functional, not the sweep. At the minimum over MPS of bond dimension
`cvm_maxm` the functional is above its exact minimum, so the weight is a
lower bound, and near a pole the missing part converges slowly in the bond
dimension. Against ED on the Kondo chain (two spins, $\eta=0.02$,
$\omega=0.3$, `cvm_maxm=32`) it is 8% low on 12 sites, 31% low on 14 sites
and 46% low on 16 sites, and raising `cvm_local_maxiter` to 2000 does not
change it: on 14 sites no local solve ends at the cap and the weight is
still 31% low. The direct solve at the same bond dimension is 1% and 3%
off on 12 and 14 sites (the section on the direct solve of the resolvent).
So the cap warning says only that local solves stopped early, and the
route carries a certificate of its own since 2026-12-02: the functional the
two-site truncations lose, half the sum over the updates of the last sweep
of $W$(after the split) $-$ $W$(after the local solve), relative to $|W|$
of the returned state, which is the lost weight relative to the returned
weight. It costs two products with the local operator per update. Above
`cvm_weight_tol` (default $10^{-2}$) a `RuntimeWarning` names `cvm_maxm`
and points to `submode="CVM_explicit"`, and `info=True` returns it as
`truncation_loss`, with `b_norm_lost`, the part of $\lVert B|GS\rangle\rVert^2$
that the density-matrix apply of a v3 sector loses (0 elsewhere, where $b$
is exact). Against ED on the Kondo chain its ratio to the true relative
error of the weight is 0.99 to 1.55 for errors below 0.2 on 8 to 14 sites,
and up to 27 above (the table is in
`docs/known_issue_ddmrg_compressed_operator.md`).

**The next consumers**, not converted yet, are the scalar shifts that are
still folded into an MPO by a compressed sum:

- the conjugate gradient of `cvm_solver="cg"`, `cvm_dynamical_correlator`
  (`zId - H` on both backends, `pyitensor/chain.py` and `chain_session.h`):
  its BiCGSTAB
  applies the MPO to whole MPS, so it needs an apply of a set
  ($\sum_k c_k W_k x + s x$ as an exact direct sum) rather than the
  environments;
- the KPM rescaling, `_scaled_hamiltonian` and
  `_scaled_hamiltonian_gs_anchored` (`pyitensor/chain.py`) and their v3
  counterparts: $(H-a)/b$ is one term and a number, and the Chebyshev
  recursion applies it to MPS, so it needs the same apply;
- the old Taylor routes `_custom_exp` and `_evoloperator`, which sum the
  identity, $H$ and the compressed $H^2$: a set of $I$, $H$ and $HH$
  would be exact, but these routes are kept as they are on purpose
  (`.claude/rules/cpp-backend.md`, the reproduced quirks).

On `julia_live` (`mpsjulialive/ddmrg.jl`) the environments carry two layers of
the MPO of $H-E_0-\omega$, which is the same operator without a compression.

### 4.14 The direct solve of the resolvent (`cvmexplicit.py`, `pyitensor/resolvent.py`, `Chain::resolvent_correlator`)

We will now see how `submode="CVM_explicit"`, and since 2026-12-23
`submode="CVM"` by default, computes the correlator at one frequency on
`"python"` and v3. The correction vector $y$ solves

$$(z-H)\,y = B|GS\rangle,\qquad z=E_0+\omega+i\eta,$$

and $G=\langle GS|A\,y\rangle$. The correlator of `dynamics.py`'s
convention is $C_{AB}=i(G^R-G^A)/2\pi$. For a Hermitian $H$ and an adjoint
pair, $A=B^\dagger$ proven by `canonical.is_dagger_pair`, $G^A$ is the
conjugate of $G^R$, so one solve per frequency gives $C=-\mathrm{Im}\,G^R/\pi$.
A pair that is not adjoint takes one solve too when complex conjugation
$K$ in the site basis maps the problem onto itself
(`cvmexplicit.conjugation_symmetry`): $KHK=H$, $KAK=s_AA$, $KBK=s_BB$ from
the canonical form (`canonical.conjugation_sign`: real coefficients, and
names with a known real or imaginary matrix, `Sy` imaginary), and a state
real up to a phase (real site arrays, or $2\epsilon\leq$ a tenth of
`cvm_weight_tol` with $1-|\langle K\,GS|GS\rangle|=2\epsilon^2$). Then
$G(z^*)=s_As_B\,\overline{G(z)}$ and $C=i(G-s_A s_B\overline{G})/2\pi$, with
the stop on the complex $G$, as for two solves: for such a pair
$\mathrm{Im}\,G$ has zeros, and a stop on it took one sweep more and moved
the weight by up to $8\times10^{-4}$ at `cvm_maxm=16`. Measured on a
12-site Heisenberg chain and a 10-site interacting fermion chain against
the two solves the route replaces: the same sweeps and certificates, the
numbers equal to $5\times10^{-11}$ of the peak, and half the time. Every
other case takes the two solves, at $+i\eta$ and $-i\eta$.

The solve is a two-site sweep on a complex MPS $y$, the same sweep as the
implicit steps (`implicit._galerkin_sweep` with $a_0=z$, $c_0=-1$). At bond
$(i,i+1)$ the two-site tensor solves $z\theta-H_\mathrm{eff}\theta=P[b]$,
with $H_\mathrm{eff}$ from the environments of $H$ alone and $P[b]$ from the
overlap environments $\langle y|b\rangle$. No MPO of $z-H$ is built and
$b=B|GS\rangle$ is never compressed: $B|GS\rangle$ and $A^\dagger|GS\rangle$
are applied exactly to the chain's own state, at its own `maxm`. The
bond dimension of $y$ is `cvm_maxm`. The start is $b$ made canonical and
truncated to `cvm_maxm`, or the solution at the frequency before when the
two are neighbours, $|z-z'|\leq\eta$ with $\mathrm{Im}\,z$ of the same
sign, and that solution passed its certificate (`resolvent.warm_neighbour`
and `resolvent.certified`). When a term of $H$ skips a site and a bond of
the cold start is below full, the start takes one global subspace
expansion after the truncation, which would remove it, since a two-site
sweep never opens the first bond of $C^\dagger_0|GS\rangle$ on a
`Spinful_Fermionic_Chain` (0.78 of the peak off on 6 sites before,
2026-12-18b audit); `applyinverse`'s sweep takes the same one before its
first sweep. A warm solve that ends without its
certificate is done again from $b$, so a number that is not certified is
always the one of a cold start: where `cvm_maxm` is short the warm start
moved the weight by up to 3% (20 sites, `cvm_maxm=30`, $\omega\approx2.5$)
and saved no time. On the certified part of a dense grid it saves a third
of the time at the same weights to $10^{-6}$. For a Hermitian $H$ the local problem is solved
by Lanczos on $H_\mathrm{eff}$ with the Galerkin solution in the Krylov
space (`implicit.lanczos_fom`, the full orthogonalization method,
residual $|\beta_kc_k|\leq\epsilon|b|$ with $\epsilon=10^{-6}$
`cvm_weight_tol` within $[10^{-10},10^{-8}]$, `resolvent.local_tolerance`;
a fixed $10^{-10}$ moved nothing the sweeps read and cost 15% to 30% more).
It keeps its Krylov vectors up
to $2^{28}$ bytes (`implicit.FOM_BASIS_BYTES`, `fom_basis_bytes()` on v3)
and sums the update from them; past the cap it drops them and repeats the
recurrence, which gives the same vector to the bit at twice the products
with $H_\mathrm{eff}$. For a
non-Hermitian $H$ it is restarted GMRES(30), with a cap of 1000 products.
At equal weights on 12 sites, at `cvm_maxm` 32 and 48, near a pole
($\omega=0.3$) Lanczos took 190 products with $H_\mathrm{eff}$ per local
problem and 23 s and 28 s per frequency, GMRES(30) 252 products and 34 s
and 40 s; away from it ($\omega=0$) GMRES was faster, 2.7 s and 4.2 s
against 4.4 s and 7.7 s, measured when Lanczos still paid two passes.
On 8 and 10 sites
the two take the same time. The cap of 300 products the old route gave
GMRES ended 32 to 54 of about 100 local solves near the pole on 12 sites.
$\mathrm{Im}\,z\neq0$ keeps every local problem regular.

The solve is not variational. At a bond dimension too small for $y$ the
weight can come out too high, 3.5 times the exact one on 12 sites at
`cvm_maxm=8`, as well as too low. So the route carries a certificate per
frequency, and two numbers make it:

- The sweeps stop after at least two once the requested quantity changes
  by less than a tenth of `cvm_weight_tol` between two sweeps ($\mathrm{Im}\,G$
  for one solve, $G$ for two), or after `inverse_nsweeps`. Above that a
  `RuntimeWarning` names `inverse_nsweeps`. The change between sweeps
  says nothing about the bond dimension.
- 100 times the sum of the discarded weights of the two-site splits of the
  last sweep estimates the relative error of the weight from the bond
  dimension. Above `cvm_weight_tol` (default $10^{-2}$) a `RuntimeWarning`
  names `cvm_maxm`. Against ED on the Kondo chain of
  `ysr.spin_chain_on_metal` (two spins, $\eta=0.02$, $\omega=0.3$ and 0) the
  estimate is 1.1 to 49 times the true error on 8 to 14 sites at `cvm_maxm`
  4 to 64, and below it only once, 0.9 times an error of $1.4\times10^{-8}$,
  which is the error of the ground state. On 16 sites at `cvm_maxm=64` it
  is 330 to 2000 times the error, so there it only says that the bond
  dimension may be short.

The weights are returned either way, and `info=True` returns per frequency
the weight per sweep, the discarded weight, the estimate, the last change,
the sweeps, the local solves, those at the cap, the products with $H$ and
the seconds.

What this replaced, `applyinverse` on $z\mp i\eta-H$, had four defects on
`"python"`. `implicit.linear_solve` returned the iterate of smallest
residual of the whole vector, the start included, and its start was the
right-hand side itself: when the first sweep raised the residual the caller
got $B|GS\rangle$ back and the weight was exactly 0 (8 sites at `maxm` 4
and 8, 12 sites at `maxm` 8 and 16). It stopped at the first sweep that
did not lower the residual by a tenth, and the residual is not a measure
of the weight: 0.36 of $|b|$ on 12 sites at `maxm=32` where the weight is
right to 0.9%. The solved vector had the chain's `maxm`, shared with the
ground state, and $B|GS\rangle$ was truncated to it. On v3 it was
BiCGSTAB, which did not return in 14 minutes on 12 sites.
`linear_solve` keeps its residual rule for the other callers of
`applyinverse`, but returns a swept iterate unless the start already meets
the tolerance.

Against ED, with the ground state at `maxm=64` and 40 sweeps
(`docs/direct_correction_vector/dx.py`, logs `dx*.log` there; the local
solvers in `lsolver.py` and `ls*.log`, the GPU check in `gpu.py`),
relative error of the weight:

| sites | `cvm_maxm` | $\omega=0.3$ | $\omega=0$ |
|---|---|---|---|
| 8 | 4 | $-8.4\times10^{-1}$ | $-5.8\times10^{-1}$ |
| 8 | 8 | $+6.3\times10^{-2}$ | $-2.5\times10^{-3}$ |
| 8 | 16 | $-1.4\times10^{-8}$ | $+1.2\times10^{-8}$ |
| 10 | 8 | $-1.4\times10^{-1}$ | $-9.2\times10^{-2}$ |
| 10 | 16 | $-8.4\times10^{-5}$ | $-6.3\times10^{-6}$ |
| 12 | 32 | $+1.0\times10^{-2}$ | $-7.0\times10^{-4}$ |
| 12 | 48 | $+4.3\times10^{-6}$ | $-2.1\times10^{-7}$ |
| 12 | 64 | $+9.1\times10^{-8}$ | $-3.8\times10^{-8}$ |
| 14 | 32 | $-3.1\times10^{-2}$ | $-7.2\times10^{-4}$ |
| 14 | 48 | $-1.7\times10^{-3}$ | $-1.3\times10^{-5}$ |
| 14 | 64 | $-5.1\times10^{-5}$ | $-5.0\times10^{-7}$ |

v3 gives the same numbers to $4\times10^{-7}$ of the weight on every row,
which is the difference of the two ground states. These are the numbers
of the NumPy prototype of the same sweep on the ED ground state. On 16
sites at `cvm_maxm=64` and $\omega=0.3$ the weight is $-3.4\times10^{-5}$
and $-1.7\times10^{-4}$ off ED on `"python"` with 40 and 80 ground-state
sweeps, and $-2.1\times10^{-4}$ and $-2.5\times10^{-4}$ on v3, all with a
warning (estimate $6.9\times10^{-2}$): at this bond dimension the
truncated solve moves by $10^{-4}$ with the ground state itself, so the two
backends agree to that spread and not to the solver tolerance. v3's
ground state there is less converged ($E_0$ $7\times10^{-8}$ and
$9\times10^{-7}$ above `"python"`'s).

Seconds per frequency on one core of d22, the ground state excluded
($\omega=0.3$, then $\omega=0$):

| sites | `cvm_maxm` | `"python"` | v3 |
|---|---|---|---|
| 12 | 32 | 18, 3.7 | 32, 6.8 |
| 12 | 48 | 22, 6.0 | 39, 10 |
| 12 | 64 | 26, 5.9 | 46, 11 |
| 14 | 32 | 10, 3.8 | 18, 7.2 |
| 14 | 48 | 23, 8.0 | 43, 13 |
| 14 | 64 | 40, 10 | 70, 25 |
| 16 | 64 | 470 | 1070 |

The old route took 33 s and 78 s per frequency at `maxm` 32 and 64 on 12
sites on `"python"` ($\omega=0.3$, two solves), and did not return in 14
minutes on v3. v3 is about 1.8 times slower than
`"python"` here at the same number of products with $H_\mathrm{eff}$
(within 15%), with both on OpenBLAS. The cause is not measured. One
candidate is the MPO: the largest link of $H$ is 6 on `"python"` and 8 on
v3 for this chain (the operator set above). Storing the real tensors of
$H$ as real did not change the time (19 s against 18 s on 14 sites), so
it was left out. On `"python"` every array of the route comes
from `backend.xp()` and nothing is written in place: on d22's card,
`set_backend("jax")`, the weights on 8 and 10 sites agree with NumPy to
$3\times10^{-9}$, the difference of the two ground states, at 56 to 70
times the time of one core at this size, compilation included. The old route gave exactly 0 on 8 sites at $\omega=0.3$ and
`maxm` 4 and 8.

The inputs it reads are checked before any solve, the same on both
backends (`cvm.check_resolvent_call`, also run by
`dynamics.get_dynamical_correlator` ahead of the ground state): `delta`
positive, `inverse_nsweeps` an integer of at least 1 (0 returned exact
zeros with `converged=True`), and `cvm_maxm` `None` or an integer of at
least 1 (0 meant no cap on `"python"` and raised on v3). A frequency with
no sweep is `converged` only when its right-hand side or its bra has zero
norm. `submode="CVM"` takes this solve by default (`cvm_solver="direct"`)
wherever `cvmexplicit.applies`. In a conserved sector of v3 and `"python"` it
runs on a copy without the sector (`sectorpair.dense_resolvent`). v2,
`julia_live` and compiled operators take the global conjugate gradient, with a warning on
`"python"` and v3, and `cvm_solver="cg"` asks for it by name. `cvm_solver`
is checked the same way (`"direct"`, `"cg"` or `"variational"`), and the
variational route warns once per chain when it hands a pair it cannot take
to the conjugate gradient. That solver warns once per curve, with its
worst frequency and the number of frequencies that did not converge, and
nothing is remembered between calls. On `"python"` it runs in
float64 when H, B and the ground state are real. In the check behind this
default the direct solve gives 0.63892941 and the conjugate gradient
0.61918812, for an exact 0.6389294136
(`tests/test_audit_2026_12_23_resolvent.py`).

`submode="CVMimag"` (`cvm.dynamical_correlator_analytic_continuation`)
takes its 20 resolvent values from the same session method,
`resolvent_correlator`, with the relative tolerance
`cvm.CONTINUATION_TOL` $=10^{-10}$ and the stop on the complex $G$, and
from `applyinverse` at that tolerance with a sector, a compiled operator,
v2 or `julia_live` (once-per-chain warning where that is BiCGSTAB). The
Pade continuation from $40\delta$ amplifies the error of its inputs: from
BiCGSTAB at `cvm_tol` $=10^{-5}$ (inputs $5\times10^{-6}$ off) the curve
was 0.38 of the peak off ED on the 6-site Heisenberg chain at
$\delta=0.05$ and 0.61 on a 6-site interacting fermion chain; from the
sweeps (inputs $10^{-13}$ to $2\times10^{-12}$ off) it is 0.037 to 0.061
and 0.03 to 0.07, against 0.034 and 0.045 from the exact inputs. A pair
that is not proven adjoint takes the second continuation of the real-time
routes, $C=(F[(A,B)]+\overline{F[(B^\dagger,A^\dagger)]})/2$ with
$F=iP/\pi$. There are two certificates, relative to the peak, and the
call warns when either is above `cvm.CONTINUATION_SPREAD` $=0.1$. The
spread is the median over the 20 points of how far the curve moves when
that point is left out of the fit; it sees noisy inputs. The largest
leave-one-out move is not a certificate: one left-out point can put a
spurious pole of the fit next to the axis (2.3 against a true error of
0.07). The spread does not see the bias of the grid. At $\delta=0.1$ the
20 points sit at $\mathrm{Im}\,z=4$, above the band of the Heisenberg
chain, and with exact inputs the 8-site curve is 0.16 of the peak off
with a spread of 0.013; from the sweeps 7 of 8 runs were 0.21 to 0.28
off and silent. The bias is the largest distance between the returned
curve and the continuation through the 20 points together with 20 more
at `cvm.CHECK_HEIGHT` $=20\delta$, in that order (a 40-point continued
fraction is order sensitive in floating point). It differs from the
returned curve in the height of its lowest points and in its number of
points, and it doubles the solves; the solves at $20\delta$ take longer,
so the call took 1.9 to 3.2 times as long on 12 to 20 sites (v3 at 20
sites: 18 s for the main grid, 39 s for the second). Over 140 runs of the
sweeps on `"python"` and v3 (Heisenberg $S^z_0$ on 6, 7 and 8 sites,
$S^z_3$ in a field, the pair $(S^z_3,S^z_5)$, interacting fermions
$(C_1,C_1^\dagger)$ on 6 and 8 sites, $\delta=0.05$ and 0.1) it was
above 0.1 on all 77 curves more than 0.1 off (0.101 to 2.8, 0.3 to 6
times the error) and below it on 61 of the 63 others (0.101 on a curve
0.092 off, 0.27 on one 0.072 off). On 6 sites the combined continuation
is exact to $10^{-3}$ and the bias equals the error. Two cheaper estimates
failed on perturbed exact inputs: the second grid alone missed 2 of 83
curves above 0.1 (0.07 on a curve 0.31 off, where the 20 points over
$[-3,8]$ are too few for the poles at either height), and the lower half
of the main grid, at no cost, read 0.02 on a curve 0.155 off. The
returned curve stays the one of the 40$\delta$ grid, whose height is the
author's open pick; on the 8-site Heisenberg and fermion runs at
$\delta=0.1$, where the returned curve was 0.14 to 0.31 off, the combined
continuation was 0.017 to 0.08 off in 31 of 32 runs and 0.36 in one, and
the continuation of the second grid alone 0.02 to 0.14 in 31 and 0.52 in
one. On 10 sites at $\delta=0.05$ the
route is out of reach for this grid: 0.7 of the peak off on `"python"` and
6.6 to 7.1 on v3, with inputs converged to $10^{-12}$ and the certificate
at 0.74 to 0.96, so every call warns (the old route was 0.64 to 0.94 off
there, silently).

The two certificates do not see a correction vector truncated by
`cvm_maxm`: truncation biases the values of both grids smoothly and in the
same way, so the two continuations agree and leaving one point out moves
nothing. On a 10-site XXZ chain ($J_z=2$, $(S^z_0,S^z_0)$, $\delta=0.2$) the
curve is 0.66 of the peak off ED at `cvm_maxm=3` and 0.23 at 4, with a
spread below 0.014 and a bias below 0.05 on `"python"` and v3, against
0.15 to 0.16 off untruncated, where the call warns on the bias. So the call
also reads the certificate of its inputs, `estimated_error` (100 times the
discarded weight of the last sweep, 14.4 and 0.56 there, $2\times10^{-10}$
untruncated), by the rule of `CVM_explicit`, `cvmexplicit.truncated`: a
warning naming `cvm_maxm` when it is above `cvm_weight_tol` at any input
point, and the largest in `info["truncation"]`. At `cvm_maxm=8` the
estimate is $1.4\times10^{-3}$, the curve is 0.19 to 0.2 off, near the
untruncated floor, and the call stays silent. An `es` of zero width
raises `ValueError` before the ground state (`cvm.check_continuation_grid`,
also in `check_resolvent_call`): the 20 points coincide and the fit is
0/0, which returned a NaN curve with spread and bias 0.0. A curve that is
not finite now reads NaN in both certificates and warns.

### 4.15 Biorthogonal real-time evolution (`biorthogonalevolution.py`)

We will now see how `evolve_and_measure_biorthogonal` is built. It returns
<L(t)|O|R(t)>/<L(t)|R(t)>, with R evolved under H and the ket L under
H^dagger, both from the start state. This is the independent scheme of
arXiv:2609.15099: each state is evolved by the chain's two-site TDVP step
with its own truncation. The coupled cross-Gram scheme is not built.

- One Python loop serves v3 and `"python"`. It calls
  `self._session.tdvp_step(H, psi, dt, 2, 50, 0)`, or on v3
  `tdvp_arnoldi_step(H, psi, dt, 50)` when H is not Hermitian, with
  two MPOs, H and H^dagger, built once from the MultiOperator
  (`get_dagger()`). The left ket is evolved forward. This is not the transposed left state of
  NH-DMRG.
- When a term of H skips a site and a bond of the start is below full, R
  and L each take the expansions of `timedependent.StartExpansion`, with
  their own operator, H for R and H^dagger for L.
- The last argument of `tdvp_step` is `normalize=0`. v3's step normalizes
  after a real dt by default, which is right only for a Hermitian H, and
  `tdvp_arnoldi_step` never normalizes. The loop puts
  each state to unit norm itself and accumulates the logarithm of the
  factor, since the norm change is physics here.
- The certificate is the drift of <L|R>, which the exact evolution
  conserves. It warns above `EPS_WARN` = 1e-3 (`BiorthogonalDriftWarning`).
  It measures the truncation only: a time-step error acts as a changed
  H', and evolving R with H' and L with H'^dagger conserves <L|R> too.
- When `MultiOperator.is_hermitian()` proves H Hermitian, L is R and one
  state is evolved.
- The route follows the state (`wavefunction_mode`). An ED state goes
  through `EDchain.state_vector`, so a state of another sector is
  refused, and both vectors are evolved with `expm_multiply`.
- `julia_live` takes the two-site steps of `tdvp.jl`
  (`mpsjulialive/timedependent.py::mps_stepper`), which also run
  `evolution_DC` of a non-Hermitian H. v2 raises `NotImplementedError`.

The measured checks are in `docs/biorthogonal_tdvp_plan.md`.

### 4.16 The many-body density of states (`manybodydos.py`)

We will now see how `get_dos` is built. It returns
rho(E) = (1/D) sum_n delta(E-E_n), the normalized trace of delta(E-H),
by KPM averaged over random states. Its row `spectrum.many_body_dos` is
experimental by the author's pick of 2026-12-15, with its gate tests in
`tests/test_many_body_dos.py`.

Two routes give the trace on DMRG. On a spin chain the default is the
purified trace (`method="purification"`, `_moments_purified`): a chain of
2N sites with the physical spins on the even sites and an ancilla of the
same spin after each, the state |I> = prod_i sum_s |s>|s>/sqrt(d_i) built
exactly from site arrays (`mps_from_site_arrays`, bond dimension d inside
a pair and 1 between pairs), and H moved onto the even sites by a remap
of the indices of its terms. The reduced state of the physical sites is
I/D, so <I|T_k(H~)|I> is the exact moment, and one recursion replaces
the draws. The remap acts on the terms of `to_terms()`, where the
Jordan-Wigner strings are explicit, so they act on the physical sites only
and the route holds on every chain. The other chains take the random states
by default (`method="random"`, `_moments_dmrg`).

In a conserved sector the purified trace is the default on every chain, and
the random one is refused. The start is P_q|I>, with q the charge of the
physical sites, normalized (`_pairs`): a bond between two pairs holds the
charge that the sites right of it still have to carry, and the weights are
the numbers of states of those sites. The doubled chain is dense and has no
sector. So the axis is the one of the whole band, from a clone without the
sector: on the band of the sector, the rounding of a truncation in another
sector would grow as cosh(k arccosh x) outside [-1, 1]
(`tests/test_holes_2026_12_24.py`).

Measured against ED at 12 sites and against the free-fermion moments of
the XX chain at 20, on v3 at delta=1.0 (`docs/many_body_dos_improvements.md`
has the options this came from): the purified trace at `kpmmaxm=64` is
6e-5 off ED on the Heisenberg chain at 12 sites in 1 s, 2e-5 off the
free-fermion moments at 20 sites in 3 s, where 10 random draws are 1e-2
off in 37 s; on the J1-J2 chain (J2=0.5) at 12 sites 2.4e-3 in the
moments and 1e-4 of the peak in rho. At 20 sites the purified trace at 64
takes 4 to 8 s, ten random draws 48 to 113 s. The doubling gap
understates the moment error on J1-J2 by about 6 at 12 sites, and at 20
sites the moments moved by 1.5e-2 from 64 to 128 with a gap of 9e-4, but
rho by 5e-4 of its peak only. The gap compares the first half of the moments
only. On 117 random chains (3 to 9 sites, `kpmmaxm` 16 to 64, single runs)
the largest moment error was 2.9 times the gap in the median, 7.2 at the 90
percent quantile and 20 at most. So `info["certificate"]` is
`MOMENT_FACTOR` = 20 times the gap, and the call warns above `MOMENT_TOL` =
8e-3. With `kpmmaxm` left at its default the vectors get the full bond of
the chain when that is at most `EXACT_BOND` = 128, and nothing is truncated.

At delta=0.5 the purified trace needs more: rho off by 0.11% of its peak
at `kpmmaxm=64` on the Heisenberg chain at 10 sites (ED), 0.2% between 64
and 128 at 16 and 20 sites, and 0.9% at 64 on J1-J2 at 12 sites (ED),
1.5% between 64 and 128 at 16; `kpmmaxm=128` brings all of them to
0.07% to 0.2%, at 28 to 62 s. The doubling check fires at every 64 there.
The default `kpmmaxm` stays `maxm` on this route as on every KPM route,
by the author's pick of 2026-12-15, so the default call warns there and
the guide says to set `kpmmaxm=128` at 16 to 20 sites. `nsamples` and
`state_maxm` given to a call that takes the purified trace raise
TypeError, since nothing reads them there.

The Chebyshev axis is fixed once per call, from the band edges that
`lowest_eigenvalue` gives for H and -H, mapped onto [-0.9, 0.9]
(`BAND_FRACTION`). Every draw then shares one axis, so the moments can be
averaged; `get_distribution` rescales per call and cannot be averaged this
way. The number of moments is `polynomials_for_broadening`, so `delta` is
the calibrated broadening of every other KPM route, and the moments are cut
to that number.

Each draw is `random_mps()` inside `truncation_override(self, state_maxm)`,
and its moments come from `general_kpm_moments_cpp_ext` with the chain's
`kpm_accelerate`. The average of |r><r| over these draws is I/D at any
bond dimension: the site tensors are complex Gaussian on `"python"` and
Haar real orthogonal isometries on v3 (`randomCircuitMPS`), a law
invariant under a unitary, or on v3 a real orthogonal, rotation of any one
site; the sum `wfr + 1j*wfi`, the truncation and the normalization keep
that, and since the defining representation of O(d) is irreducible, only
the identity commutes with every product of one-site rotations. This
was checked on the dense eigenbasis at 8 to 12 sites, chi2 about 1 over 59
moments at bond dimension 1 to 64 on both backends. The spread of one draw
is larger than for a dense random vector, 2 to 6 times at m=1 from 8 to 12
sites at the band centre, more in the tails, so the standard error over
the draws is returned (`info=True`) and warned above `STAT_TOL` = 5% at
the peak, naming `nsamples`.

The truncation of the Chebyshev vectors at `kpmmaxm` is the error that
draws do not remove. T_k(H)|r> gains entanglement as a state evolved to a
time of about k/W; on the XX chain of 24 sites the moments follow the exact
free-fermion ones up to an order of about 6, 18 and 30 at `kpmmaxm` 32, 64
and 128. The KPM warnings of each draw are caught and summarized into one
`DOSWarning` (on the purified route the gap of its one recursion): the
largest doubling gap times `MOMENT_FACTOR` above `MOMENT_TOL`, and the
draws whose first two moments miss <r|r> and the MPO bracket <r|X|r>,
computed here per draw as `check_kpm_first_moments` does. Both set `converged=False` and enter the
certificate, since a recursion cut down to a single delta function passes
the doubling check with a gap of 1e-14. A `state_maxm` at or above
`kpmmaxm` would be cut by the first Chebyshev step, so it falls back to
`kpmmaxm//8` and warns. With `kpm_accelerate` off there is no doubling gap,
and the result is warned as uncertified.

Where the defaults certify, measured on the Heisenberg chain on v3 with 3
draws (the doubling check below 1e-3): `kpmmaxm=64` at both `delta` 0.5
and 1.0 up to 12 sites only, and from 16 sites it fails (2e-3 to 1.3e-2);
`kpmmaxm=128` passes at 16 sites for both and at 20 sites for `delta=1.0`
(cost 77 s for 3 draws), and misses at 1.2e-3 to 1.3e-3 at 20 sites with
`delta=0.5` and at 24 sites for both. The default `delta=0.5` therefore
asks for more than the default `kpmmaxm` gives beyond about 12 sites, and
the result is warned there.

`method="random"` is refused in a conserved sector: its random start (`sector_mps`) is
a sum of product states of the sector, not rotation-invariant, so its
average is not the identity of the sector. On ED the operators are already
restricted to the sector. ED takes the full spectrum up to `ED_FULL_DIM` =
4096, one dense solve per symmetry block and in real arithmetic when H is
real, and complex Gaussian vectors with the sparse recursion above it. On
12 sites the blocks take the call from 20.6 s to 0.28 s. v2 and `julia_live`
are refused before any solve, as
are an unknown `kernel`, `delta`, `nsamples` and `state_maxm`; the
Hermiticity probe comes after them.

### 4.17 Sums by a random sketch (`pyitensor/sketch.py`, `mpscpp3/sketch.h`)

The successive randomized compression of Camano, Epperly and Tropp
(arXiv:2504.06475) truncates a sum of terms c_i K_i|x_i>, each K_i an MPO or
the identity, without forming any of them:

1. Left to right, the sum is contracted with random product states, 1.5
   chi of them and at least chi+10. Each term costs one line of the sweep.
2. Right to left, a QR of the samples gives an isometry per site, and the
   sum is projected on it. This is a state of bond dimension 1.5 chi.
3. Left to right again, an SVD cuts it to chi with the usual rule of
   `maxm` and `cutoff`.

The cost is linear in the bond dimension of the MPO and in the number of
terms, where the density matrix is quadratic in both. No small weight is
squared, so a sum that cancels is found to the rounding of its terms. Step
3 is in the method for recursions: without it each KPM step would carry the
error of the sketch itself.

The random vectors are uniform on a sphere and not Gaussian, since the norm
of a product of Gaussian vectors spreads over orders of magnitude on a long
chain.

One public call carries one generator over all the sketches it makes,
seeded with 0 at its start (`Chain.begin_sketch_stream`,
`sketchstream.py`). So the same call repeats to the bit, and the steps of
a recursion draw different random states. With seed 0 at every step the
draw is the same at every step, and where `maxm` cuts the error of the
sketch is correlated from step to step. The Taylor anneal of a thermal
state on 10 spins (J1-J2-J3 Heisenberg, `maxm=24`, T=0.05) then ended 1.60
times (`"python"`) and 1.45 times (v3) further from ED than the density
matrices, and with one generator per call it ends 1.06 and 0.98 times. The
calls that open the stream are the anneal, the root steps of ROOTN and its
Krylov basis, and the MPO routes of real-time evolution and of
`exponential()`, on v3 also `TDVP_GSE`. KPM, NH-KPM and BiCGSTAB carry a
generator of their own per recursion. A single apply, sum or product
outside such a call keeps seed 0, and so do the norms that certify a
result (the residual of a linear solve, the residuals of CLIK-MPS).

**Where it runs.** `compress_method="auto"` (the default) takes it where it
is faster: always in KPM, NH-KPM and BiCGSTAB, and from the sizes
`SKETCH_APPLY_BOND`, `SKETCH_SUM_STATES` and `SKETCH_PRODUCT_BOND`
(`pyitensor/mpsalgebra.py`, `chain_session.h`) for one apply, one sum and
one MPO product. On v3 that last size is 1, so every MPO product takes the
sketch: `nmultMPO` was 3 to 15 times slower for the bond dimensions of 4 to
80 that a threshold of 100 sent to it, with the same answer to 1e-13, and
TDZ with `tevol_method="MPO"` on 20 sites, `nt=40`, went from 5.1 s to
3.5 s. `"sketch"` takes it at every size and `"deterministic"`
never. The setter sends the value to the session, and
`sites.initialize` and `__deepcopy__` send it to a new one, since most of
these operations have no entry of their own that would.

30 sites, bond dimension 128, one core, density matrix against sketch:

| operation | `"python"` | v3 |
|---|---|---|
| apply, MPO bond 5 | 2.6 s, 1.2 s | 0.97 s, 0.38 s |
| apply, MPO bond 11 | 14.2 s, 2.3 s | 3.7 s, 0.78 s |
| sum of 2 states | 0.70 s, 0.74 s | 0.38 s, 0.25 s |
| sum of 4 states | 1.44 s, 1.05 s | 1.17 s, 0.34 s |

On a Heisenberg chain of 100 sites (v3, `kpmmaxm=48`, delta=0.4) a KPM
curve took 49 s against 116 s, and differed from the one at `kpmmaxm=96` by
4.7e-4 of the peak against 6.6e-4.

Whole calculations: a KPM curve on v3 (24 sites, `kpmmaxm=64`) goes from
10.3 to 4.7 s with first neighbors and from 87.5 to 14.2 s with all-to-all
couplings, and a thermal state of 14 sites from 15.5 to 8.9 s. Real-time
evolution with the subspace expansion gains 3 to 7%, since TDVP itself
dominates.

**Real arithmetic** (`"python"` on NumPy). The solves return a real state in
complex arrays, and the MPO of a real H has imaginary entries on single
sites (the two S_y of S_y S_y). `sketched_sum` takes the phase out of every
state, brings every MPO to a real gauge once (`_real_mpo_form`, kept on the
MPO), and runs in float64 when the ratios of the coefficients are real too.
The phase goes back to the last site. One sum takes 2 to 3 times less. The
exact sum of BiCGSTAB does the same (`sum_many_real`), and since its x stays
real the residuals do too: (H-z)x = b on 20 spins with range 3 at `maxm=40`
takes 17 s against 23 to 33 s, with the same residual.

**Conserved sectors.** A sketch mixes the charges of the directions it
drops, up to 1e-3 of the weight in one step where `maxm` cuts. On
`"python"` every sketched sum of a sector is therefore projected on the
sector of its first state (`Chain._sketched_sum`, `Grading.sector_of`,
`Grading.project`): applies, sums, BiCGSTAB, ROOTN, KPM and NH-KPM. A
result with more than `SKETCH_LOSS_MAX` = 1e-2 of its weight outside, that
of a charged operator without a stated target, is formed by the
deterministic route instead. The charge is then exact to rounding, and the
error is that of the density matrices. A t-V chain of 20 sites with range 3
at `maxm=40` applies H in 59 ms against 545 ms, and ROOTN on 10 sites at
`maxm=24` takes 9.0 s against 42.7 s (spins) and 34.2 s (fermions).
BiCGSTAB on 16 sites at `maxm=40`, 0.7 below the band, takes 17 s against
35 s (spins) and 22 s against 64 s (fermions), with a residual of 4e-4
against 1.5e-3. A sum
takes the sketch from 4 states (`SKETCH_SUM_STATES_SECTOR`). The subspace
expansion, CLIK-MPS and the MPO products have no projection and stay
deterministic there. Two things were tried on `"python"` and dropped: a sketch
inside the charge blocks for every sum (as `blockkpm.py` does for KPM) is
slower than the dense one with the projection up to a bond dimension of 64 and
equal at 100, and one number of samples per bond gains less than 2%.

On v3 the states of a sector are sketched inside their charge blocks
(`mpscpp3/qnsketch.h`). The random vectors stay the product states of the
dense sketch: contracted with the sites left of a bond, one of them gives each
state of the bond the component of its own charge, so the same product states
sample every charge. The QR and the eigenvalues are per charge, the weights
of all charges are cut together, and the charge is exact with no projection.
A charge gets 1.5 times its dimension in samples, at least 5 more, and one
that keeps too many of them is doubled and the pass is done again. The result
has its centre and its flux on the last site, so `sum_states` brings two
states to one gauge before ITensor's `sum()`. Terms of different charge take
the density matrices. The products of MPOs, the subspace expansion and the
norms of CLIK-MPS stay deterministic in a sector there.
Three things were tried and dropped. The sum of x in BiCGSTAB with one sample
per direction is slower (30 spins, `maxm=40`: 15.5 s against 3.2 s) and its
residual is larger (5.9e-4 against 3.9e-4), so x stays with `sum_states`. One
sketched sum in place of an apply and a sum in the steps of the
non-Hermitian filter gains 14% of the solve. The sums of the purification of
excited states are 6 to 7% of the call.


**The evolution by its Chebyshev expansion** (`mpsalgebratk/chebexp.py`).
With x = (H-e)/w, e and w the middle and the half width of the band,
exp(i t H) = exp(i t e) sum_n (2 - delta_n0) i^n J_n(t w) T_n(x). The vectors
T_n(x)|psi> come from the recursion of KPM, each one sketched sum
(`Chain.combination`, sum_k (a_k H + b_k)|x_k>, on both sessions), and the
result is one more sum. A step takes |t| w up to 4. J_n falls faster than
exponentially beyond n = |t| w, so T_n is truncated at 1e-2 times the cutoff
divided by the square of the largest coefficient from n on, between the
cutoff and 1e-4. Without this the last vectors, the most entangled ones, cost
more than all the others. J1-J2 chain of 20 spins (J2 = 0.3) on v3, one core,
one run each with a given band, time and error against 4 times the `maxm`:

| `maxm`, t | 8 factors per step (before) | Chebyshev |
|---|---|---|
| 24, 1 | 4.4 s, 6.7e-4 | 0.86 s, 8.0e-4 |
| 24, 3 | 5.4 s, 6.7e-3 | 1.4 s, 7.6e-3 |
| 60, 1 | 23.8 s, 3.9e-5 | 2.0 s, 1.0e-5 |
| 60, 3 | 85.6 s, 1.6e-4 | 20.6 s, 1.4e-4 |

With the two solves of the band, as `exponential(-1j*t*h, wf)` runs, `maxm`
60 takes 5 to 6 s against 19 to 26 s at t = 1, and 12 s against 70 s at
t = 3.

`evolve_WF` takes one recursion for all the times inside a step. 41 times up to
t = 4 on the same chain at `maxm=60` take 22 to 41 s against 106 to 115 s. A real or
complex exponent keeps the factors: exp(tau H) of a low state with tau > 0
grows, and it amplifies the truncations of the vectors along the steps, up to
1e-3 of the result on 8 sites against 2e-8 with the factors. The anneal of a
thermal state was tried too. With |tau| w of 0.5 per step it has the same
accuracy, 1.5 times faster on v3 and slower on `"python"`, so it was left.
v2 has no such sum and keeps the factors.

**On a device** `kpmdevice.py` has its own kernels (`_sketched_step`), one
per site. The last sweep carries the metric of the left part, so nothing is
divided by a small Schmidt value, which single precision needs.

**The residual of a linear solve.** `check_bicgstab` and the two-site solver
(`inverse_solver="sweep"`) measure ||A x - b||. Formed exactly it costs the
cube of the bond dimensions of A and x together, and with long-range
couplings this was 70 to 90% of the whole solve. The sketch compresses
A x - b to a weight of 1e-3, shared by the bonds, and reads its norm
(`implicit._residual`, `Chain::residual_with`). The norm is low by less than
1% (0.04% at 20 and at 100 sites; at 1e-3 per bond it was 4% low at 100),
and it has no floor next to a level, as the exact one. Whole solves on
20 sites at `maxm=60` with a shift of 1 below the band:

| solver, couplings | `"python"`, before and now | v3, before and now |
|---|---|---|
| BiCGSTAB, range 4 | 15.5 s, 12.0 s | 8.5 s, 3.8 s |
| BiCGSTAB, all-to-all | 23.7 s, 11.6 s | 21.6 s, 3.9 s |
| sweeps, range 4 | 24.7 s, 7.0 s | 13.8 s, 2.3 s |

**BiCGSTAB where `maxm` limits the solve.** A sketch drops its weight in
random directions, and A amplifies these by the bandwidth, where an SVD
drops mostly weight at low energy. So the solution x is summed exactly and
truncated by SVDs, and only the other vectors are sketched. The recurrence
also starts again from b - A x as long as the true residual halves.
Heisenberg chain on v3, `maxm=32`, shift 1 below the band, relative residual
and time:

| sites | `"deterministic"` | all sketched | x exact, with the restart (now) | `inverse_solver="sweep"` |
|---|---|---|---|---|
| 30 | 2.2e-3, 6.4 s | 3.8e-3, 0.7 s | 1.8e-3, 2.3 s | 5.6e-4, 1.1 s |
| 50 | 4.8e-3, 16.6 s | 1.4e-2, 2.4 s | 5.9e-3, 5.2 s | 2.0e-3, 2.2 s |
| 100 | 1.1e-2, 46.5 s | 6.9e-2, 3.6 s | 2.4e-2, 18 s | 7.0e-3, 4.9 s |

The sweeps are the better solver here, in time and in residual.

**Krylov spaces of global MPS.** The local Krylov loops (the Lanczos of
DMRG, the exponentiator of TDVP, `lanczos_fom`, the GMRES of the sweeps,
TASK, the Krylov-Schur of NH-DMRG) act on tensors of fixed bond dimension
and truncate nothing, so the sketch has nothing to replace there.
`submode="ROOTN"` builds a Krylov space of whole MPS
(`rootndmrg._lanczos_basis_mps`). A Lanczos step reads
c_i = <q_i|H q_k> as overlaps and forms H q_k - sum_i c_i q_i as one call
of the session's `sum_mps_weighted`, twice (classical Gram-Schmidt with a
second pass), where the pairwise route truncated once per term, about 13
times per step at `nkry=20`. One pass left the basis non-orthogonal by
4e-2; two give 2.0e-3, against 3.7e-3 for the pairwise density matrices.
The final combination is one sum too, and the first of the N root steps,
which starts from B|GS> at every frequency and for both signs of eta,
builds its basis once per correlator, once per Krylov dimension.
`"deterministic"` keeps the pairwise route. On 14 sites with
couplings of range 4 (v3, `maxm=40`,
N=8, one frequency, the three routes timed in one series) one frequency
took 178.5 s with the density matrices, 58.6 s with the sketched apply
and pairwise sums, and 56.2 s now at `nkry=20`, and 58.8, 12.9 and 9.0 s
at `nkry=8`. Most of the gain is the sketched apply. Which route is
closer to ED depends on the frequency. At the one frequency timed above,
at `nkry=20`, the three are 1.4%, 1.2% and 0.3% from ED. On 12 spins at
`maxm=24`, on both backends, the one sum is about 2 times further from ED
than the pairwise sums at the peak and 3 to 5 times closer in the tail;
the sketch itself moves neither. On ED every frequency starts from the same
B|GS>, so the root steps of all of them run in one Krylov space of small
vectors (`algebra/rootn._SeedSpace`), as long as its basis is below 1 GB
and not close to the full space.

**The residuals of CLIK-MPS.** With `exact_residuals=True` the residual
of a Ritz vector, ||sum_i c_i (G - lambda)|rho_i>||, is the norm of one
sketched sum of all the terms (`clik.sketched_residuals`,
`Chain::combination_norm`), compressed to `RESIDUAL_WEIGHT` as the residual
of a linear solve. Before, it was read off the matrix of G^dag G in the
Krylov basis, a difference of numbers of order ||G||^2 with a floor near
1e-8 of it. On v3 that matrix comes from a truncated MPO product, and it
was wrong: on all-to-all XXZ chains (`maxm=32`) the smallest residual was
7% to 12% low at 10 spins, 40% high at 12 and 6% low at 16. The residual
is the part of G r outside the span of the Krylov states, so it needs more
bond dimension than they have, and with no limit the sketch grows to the
whole rank of the Hilbert space (61 of 64 on the middle bond at 12 spins).
The sum is therefore capped at `RESIDUAL_RANK` = 4 times `maxm`, and the
norm is a lower bound, low by the weight the cap drops. At 16 spins on
`"python"` the cap of 4 `maxm` is 0.05% low against the residual formed
without truncation, 2 `maxm` is 2% low and `maxm` alone 14% to 18% low.
Putting the dropped weight back recovers only part of this (2% becomes
1.2%), since most of the loss is in the range of the sample, so it is not
done. The residuals of all the Ritz vectors of one basis come from one
call (`Chain::combination_norms`, `mpsalgebra.sketched_sum_norms`). The
states and G are converted to arrays once, and the first sweep of the
sketch, which draws the random states and reads no coefficient, runs once
per size of the sketch for all the vectors. Each vector then meets the
same random states as in a call of its own, so the residuals are the same
to the bit. The sketch of a residual starts at the cap, on both backends
(`start_full` in `sketch.h`, `guess=None` in `sketch.py`), and so does the
residual of a single vector (`combination_norm`), which keeps the two
equal. Starting at a guess and doubling spent about half of the time in
sketches of 59 and 118 states, too small for a sum capped at 128 and
drawn again at twice the size. We timed it on d22, one core, on
all-to-all XXZ chains at `maxm=32`. On v3 the residuals of 12, 16 and 20
spins took 30 s, about 310 s and about 600 s with one call per vector,
9.7 s, 125 s and 295 s with one call for all the vectors, and 11.4 s and
69 s at 12 and 16 spins with the start at the cap (22.7 s and 131 s
before it, in the same series). At 16 spins the peak memory went from
0.91 GB to 0.65 GB. On `"python"` they took 19 s, about 180 s and about
420 s with one call per vector, 10 s, 113 s and 298 s with one call, and
12.4 s at 12 spins with the start at the cap (23.8 s before it, in the
same series). The times with one call per vector at 16 and 20 spins are
the time of one vector, measured on two or three, times the number of
vectors. The start at the cap draws other random states, so the
residuals moved by the error of the sketch: at most 7e-5 of their value
at 16 spins on v3 (the smallest, 2.45e-3, by 5e-6), in both directions,
and by 4e-11 at 12 spins, where the cap is above the rank. As a
reference, the matrix of G^dag G took 78 s at 16 spins on v3 on the same
machine. We keep the sketch on v3 anyway, since that route gives a wrong
certificate. On `"python"` the matrix of G^dag G is the slow route, 434 s
at 12 spins in an earlier measurement. What is left is the second sweep,
the matrix products of each term with the sample, once per vector.
`"deterministic"`, a sector and `julia_live` keep the matrix of G^dag G,
with its error (`tests/test_krylov_spectrum.py`).

**Where it does not help.** `CVM_explicit`, `inverse_solver="sweep"`, DMRG
and TDVP form no MPO-MPS product. The other applies with no truncation at all (the right-hand sides of the
resolvent, the variances) stay exact. The subspace expansion of METTS takes the
sketch on v3 and keeps the exact apply on `"python"`, where it is at most 9%
of a sample. KPM with `kpm_energy_truncate` takes the sketch in the steps from t_2 on. Its
t_1, and t_0 on `"python"`, keep the density matrices, since the window check
compares them at 1e-4 with vectors applied in the same way. On v3 the two
start vectors go through `apply_mpo`. The sketch costs some accuracy there: on
20 sites at `maxm=32` the filtered curve is 1.0e-2 (J2=0.3) and 2.0e-2 (J2=0)
of the peak off, against 4.7e-3 and 7.3e-3 with the density matrices, which is
the error of plain KPM at that `maxm`. At `maxm=48` the two are equal (9e-3
and 1.2e-2). At |x| near 1, the edge
of the Chebyshev window, the error of the sketch is larger, where a
correlator has no weight. Tests: `tests/test_sketched_sum.py`.

### 4.18 States exchanged between backends, chains and storages (`mpsinterop.py`)

Since 2026-12-19 a state may meet a chain other than the one that made it:
a chain on another backend (v3, `"python"`, `julia_live`), another session
of the same backend (a copy, a chain built the same way, the same chain
after `setup_python()` or `set_conserved_sector()`), or another storage (a
conserved sector or dense sites). Every entry point that receives a state
converts it exactly, with no warning, into a state of the chain it reaches
(plan and decisions in `docs/mps_interop_plan.md`). Before, a v3 state on a
`"python"` chain raised `TypeError`/`AttributeError`, a sum across chains
raised `ValueError`, and the overlap of a QN state with a dense one crashed
the process inside `innerC`.

Two helpers decide the storage:

- `mpsinterop.native(chain, wf)` is for an operator of the chain: the state
  on the chain's current site set, its sector sites when a sector is set.
  `vev(wf=)`, `aMb`, `applyoperator`, `A*wf` with a MultiOperator or an MPO,
  `applyinverse`, `exponential`, `set_gs`/`set_initial_wf`/
  `gs_energy(wf0=)` (through `groundstate.mark_injected` and
  `_take_injected_state`), `evolve_and_measure(wf=)`, the biorthogonal
  evolution, the imaginary-time evolution, the static correlator sweep,
  the correlation matrix with `wf=`, the four-point tensor, the bond
  entropies, the general KPM moments (`get_distribution(wf=)`), the `wf0=`
  of the ROOTN resolvent and `vev(wf=)` on `julia_live` call it.
- `mpsinterop.common(chain, *wfs)` is for an operation between states:
  `overlap`/`dot`, `summps` (`+`, `-`), `scale_mps`, `conjugate_mps`,
  `mps_sum`, `hadamard_product`. The result is in the chain's
  sector when every operand is in it, and dense otherwise, so no weight is
  lost and nothing is refused. An `MPSSum` holds its basis in one storage:
  `MPSBasis.union` and `cross` put the states of two bases through
  `common` together (`mpssum._one_storage`), since `s.mps_sum([ws]) + x`
  with a sector `ws` and a dense `x` met two storages in the session's
  overlap and raised; the pair elements already computed stay, as the
  conversion is exact.

What a state is comes from its handle and never from `wf.MBO`, which names
the chain that made it, not where the handle lives now: `kind(wf)` reads the
type (the pybind MPS of mpscpp3 or mpscpp2, `pyitensor.mpscontainer.MPS`, a
Julia `jlmps`), `Chain.mps_site_set` (v3 and `"python"`) and `mps_on_sites`
(Julia) whether the site indices are the session's current set (0), its
dense set while a sector is set (1, a promoted state) or foreign (-1), and
`in_sector_storage` whether they carry charges. A native state costs one
such check and is returned as it is. Whether the chain is in a sector is
`_sector_on_session`, what the session holds, never `conserved_sector`,
which also names a quantity only ED targets (Nf alone on a chain with spin
and fermion sites in mode ED on `julia_live`, whose session stays sector-free).

The extension must be rebuilt after this change
(`python install.py --extension-only`). An old v3 `.so` has no
`Chain::mps_site_set`, and then `_site_set` takes every v3 handle as
native to the chain: a state of another session or storage goes to the
session unconverted, which is the abort in `innerC` this section removes.
The behaviour is left as it is, since the check cannot be made without the
method; dmrgpy warns at import when the `.so` is older than its
sources.

The routes, cheapest first. A state of another v3 session is relabelled
with ITensor's `replaceSiteInds`: `promote_mps` for dense storage and the
new `Chain::relabel_sector_mps` for the same sector (it checks the QN
blocks and the total QN, and throws for another sector, which then takes
the graded route below and so gets its weight measured). A dense state of
another `"python"` session goes by `sector.promote_chain`. Everything else
goes through the site arrays, which every backend exports in the basis of
its site types (`export_arrays`; v3 has a module-level `mps_site_arrays`,
so a state whose session is gone is still read): dense onto the dense sites
(`mps_from_site_arrays(dense=True)`, also while a sector is set), or graded
into the sector.

The import into a sector runs `pyitensor/grading.py` on a throwaway graded
site set of the chain's site types: `Grading._reshape(...,
renormalize=False, uncapped=True)` sweeps right with block SVDs (every bond
state gets a definite charge of the block left of it), drops the entries of
the last tensor off the target charge and sweeps back block by block.
`uncapped=True` matters: the right split of a state of mixed charge has up
to (number of charges) times more Schmidt vectors than its bonds, and the
cap at the old bond dimension dropped weight inside the sector (0.22 of it
for a Heisenberg ground state plus S^x_0 of it, 8 sites). The weight
outside is read directly, `Grading.last_outside`, the norm of the dropped
entries over the norm of the whole last tensor, because 1 - <in|in>/<psi|psi>
is limited by the cancellation and by the gauge of the input (1.7e-11 for
a state whose weight outside is 6e-21). It is refused above
`SECTOR_IMPORT_TOL` = `grading.LOSS_TOL` = 1e-6 of the norm squared, with a
`SectorWeightError` (a `ValueError`) that names the weight, and projected
silently below; `project=True` (`chain.import_mps`) keeps the part inside
at any weight. The rounding of a norm squared, 8 eps sqrt(L), was the first
bound and is the wrong scale: a dense ground state solved at a maxm that
truncates is out of its sector at the level of its truncation, since the
dense SVD mixes the charges inside a degenerate group. Measured on J1-J2
chains, three solves each: 1e-28 to 2e-23 at 24 sites and maxm 8 or 16,
1e-17 to 2e-13 at 40 sites and maxm 12, at 60 sites and maxm 16 4e-11 to
6e-11 on v3 and 8.8e-8 on `"python"`; `julia_live` at 24 sites and maxm 16
up to 1.3e-8 in 10 solves. These chains had a small field that lifts the
multiplets. Without it, the plain Heisenberg chain at the default maxm 64
had 3e-12 to 1e-11 outside at 40 sites and 1.9e-9 to 3.2e-8 at 100 sites,
so it enters; at maxm 12 it had 1e-5 to 1e-4 at 40 sites and up to 4.7e-3
at 100 sites (the variational state mixes the singlet with the
triplets), and such a state raises. The import sweep is cut at the
chain's `cutoff`, at most a tenth of the bound over the bonds, and capped
at max(input bond, `maxm`) per bond: the Schmidt vectors of a leak, and
at cutoff 0 those of rounding, sit on every charge of a bond, and kept all
they took a 100-site state at maxm 64 from bonds of 64 to 699 and 4 GB
(now 66, 0.3 GB and 4 s), and a 40-site state at maxm 32 and cutoff 0
from 32 to 299 (now 32, with 1-F at 2e-16). What the cut and the cap drop
in the forward sweep counts as weight outside (`Grading.last_outside`),
so the read is an upper bound and a leak cannot hide in them. States a backend
holds in a sector (a solve, an operator applied, a sum, TDVP steps, at a
maxm that truncates) were at most 1.2e-19 off it. On `"python"` the graded
state is
the native one. v3 and `julia_live` build the QN tensors from the graded
arrays (`Chain::mps_from_graded_arrays`, `arrays.jl`'s
`mps_from_graded_arrays`): for every bond state the Python side gives a
witness (a, b), a state of the bond to its left and a site state whose
charges add up to its left charge, and the QN is computed from the site
QNs with the library's own arithmetic, so no quantum number names cross the
bridge. The links follow ITensor's `MPS::init_tensors` (the charge right of
the bond, arrow Out on the tensor left of it), every nonzero element is
checked against its block before it is set (a throw, not ITensor's abort),
and one sweep to site 1 refactors every link, so the arrows are those of
every other state of the session, which `sum` relies on (`plussers` takes
the arrow of one operand).

Five more things.

- A state of another site list (another model or size) raises
  `ValueError` (`check_sites`, by the site labels of `wf.MBO`); a state
  with no chain raises too. The arrays and `innerC` check only dimensions,
  so a spin-1/2 chain and a spinless fermion chain of the same length
  contracted before.
- A backend switch carries the ground state as a warm start
  (`_switch_backend`, `_state_to_carry`, `_carry_state`; the author's pick
  of 2026-12-19): the site arrays of a current or pending state are read
  before the switch, and after `initialize()` succeeded the state is
  imported (into the sector when one is set, projected) and marked with
  `mark_injected(..., reconverge=True, supplied=False)`, the mark of
  `set_initial_wf_guess()`. The next read sweeps from it, so the answer
  and its certificate are the new backend's own, and a comparison of two
  solvers on one chain needs no `restart()`. Measured on J1-J2 (20 sites)
  and a t-V chain (16 sites, dense and Nf=8), v3 to `"python"` and back at
  maxm 64: within 1e-13 of a cold solve, converged from the first sweep,
  where the cold one takes 4 to 5 sweeps (1 to 2 in the sector). A
  target with no bridge (v2, a fallback to ED) drops it with a
  `RuntimeWarning`.
- v2 has no array bridge: a v2 state meeting another backend or session,
  and any foreign state on a v2 chain, raise `NotImplementedError`.
- `load_state` on a chain with a sector returns the dense state on the
  chain's dense sites, and `set_gs` takes it into the sector.
- The backstops stay: `require_sites`, `_check_wf_sites`, and a guard in
  `Chain::overlap_mps` that throws for a QN state against a dense one or
  for other site dimensions.
- On `julia_live`, `MPO*wf` and `A*wf` (`mpsjulialive/mpo.py`, which the
  MPS product goes through) convert the state to the MPO's chain first, so
  a v3 state or a Julia state from before `set_conserved_sector()` meets
  an MPO of the same sites; `overlap_aMb_dmrg` converts both states on
  every backend before it picks a branch, since a Julia state on a v3
  chain took the Julia branch and raised AttributeError.
- A backend switch clears `gs_certificate` with the ground state
  (`_reset_dmrg_state`): it named the old backend's sweeps.
- `copy()` and the pickle of a v3 chain carry the state of the chain
  (`groundstate.held_state`/`hold_state`): solved, set by hand, promoted out
  of a sector or a generalized eigenvector, with its energy, certificate,
  warnings and the left state of a non-Hermitian pair. It is a pending mark of
  `mark_injected` with one more entry, the record of the solve. The next read
  takes it unswept, and when the solver key changed before that read the chain
  sweeps from it, as its original does. `clone()` and `copy.deepcopy()` leave
  the state out, on purpose: the library calls them for a solve of another
  Hamiltonian or sector.

Tests: `tests/test_mps_interop.py` (ED and the dense vectors of the states,
on a spin, a spinless and a native spinful chain; a fresh interpreter runs
every method that takes a state on the state of a copy and of another
sector, so that an abort fails the test), and the conformance probe
`state.interop`.

### 4.18b Several observables along one evolution

A session loop of `evolve_and_measure` measures one operator. For a list,
`timedependent._stepwise` runs the same loop one step at a time and reads the
state between the steps with `correlator.sweep_vevs`, one sweep for all the
operators it serves, and one MPO for each of the others. The expansions of the
start (GSE, CBE) run in the first steps only, as for a single operator. A
single operator keeps the loop of the session. julia_live takes one evolution
per operator.

### 4.19 Thermal averages of any chain on DMRG (`thermalmps.py`)

`vev(O, T=T)` on v3 and `"python"` measures the purified state
$|\Psi\rangle=e^{-H/2T}|I\rangle$ on a doubled chain, with a site and its
ancilla in turn. $|I\rangle$ is `manybodydos._pairs`, the exact state of
infinite temperature for every site type, projected on the conserved sector
when one is set. The evolution is that of `Thermal_Spin_Chain`
(`thermal.anneal`, or the implicit steps at low T by the same count). The
operators go to the physical sites with their strings explicit
(`doubled_operator`).

In a sector the state needs a projection during the evolution. Rounding puts
a weight of 1e-32 in the other sectors, and it grows as
$e^{(E_{sector}-E_0)/T}$. `_projector` reads the charge of the physical sites
by the sweep of `blocks._forward` and keeps the part of the sector, every
`PROJECT_EVERY` Taylor steps.

The certificate is `cut_weight`: at a bond that is full, the `maxm`-th Schmidt
weight times `maxm`, as an estimate of what was left out. The last weight does
not serve, since the projection on a sector splits the states of a bond by
charge and leaves more than `maxm` of them, the last ones empty.
Above `CUT_TOL` the call warns naming `maxm`. The last state of a chain is
kept in a weak dictionary, so a copy or a pickle does not carry it. Measured
on six kinds of chain, the averages agree with the exact trace to 1e-5 or
better at `maxm=80`.

**A non-Hermitian H** (`thermal_pair`). Here
$\mathrm{Tr}[e^{-H/T}O]=\langle L|O|R\rangle$ with $|R\rangle=e^{-H/2T}|I\rangle$
and $|L\rangle=e^{-H^\dagger/2T}|I\rangle$, two evolutions. The steps are those of
`anneal` with the band of `mpsalgebra.general_band`, which bounds the norm of H
minus its center. The state $e^{-H/T}|I\rangle$ against $|I\rangle$ needs one
evolution, but that overlap falls exponentially with the size. The certificate
is the amplitude cut from the two states over their overlap: the errors are of
first order here, where a Hermitian H gives second order. The density matrix of
a site is $\mathrm{Tr}_\mathrm{rest}|R\rangle\langle L|$, from the four Hermitian ones of
$|R\rangle+i^k|L\rangle$ (`densitymatrix._nh_thermal_dms`). It is not Hermitian, so
the mutual information at T>0 refuses a non-Hermitian H.

**Spectra and quenches of a non-Hermitian H at T>0.** The correlator is
$G(z)=\mathrm{Tr}[\rho A(z-[H,\cdot])^{-1}B]
=\langle L|A(z-\mathcal L)^{-1}B|R\rangle/\langle L|R\rangle$ with
$\mathcal L=H-H^T$. It is the Hermitian one for a Hermitian H, it obeys the sum
rule of `vev(A*B, T=T)`, and for T to 0 its bra is the left ground state, that
of `get_gr` and of the KPM at T=0. CVM and EX at T=0 take the conjugate of the
right ground state, so they do not join, as the averages. The two states go to
the methods as one, $|W\rangle=|R\rangle|\uparrow\rangle+|L\rangle|\downarrow\rangle$
on a chain with one spin 1/2 more (`nh_pair`, the construction of
`fermionchain._paired_chain`), where $\langle L|X|R\rangle=\langle W|XS^-|W\rangle$.
The resolvent of a v3 chain runs on a `"python"` chain, whose sweeps use the
charge blocks of $\mathcal L$.
A quench evolves W under h, so $\rho(t)=e^{-iht}\rho\,e^{ih^\dagger t}$, with its
trace kept. On ED `edtk/nhthermal.py` sums over the eigenstates of the symmetry
blocks, and solves a Sylvester equation in the Schur basis for a block next to an
exceptional point. The moments of `get_dynamical_correlator_moments` stay
refused, since the non-Hermitian KPM has other ones at each frequency.

**Spectra at T>0** (`thermal_correlator`). The purified state is a zero mode
of $L=H-H^T$, with $H^T$ on the ancillas, and $L$ is $E_m-E_n$ on
$|m\rangle|n^*\rangle$. So the thermal correlator is an ordinary one of the
doubled chain, with $|\Psi\rangle$ as its ground state of energy zero, and the
submodes run as they are. `_mirrored` writes $H^T$ term by term, with the
conjugate of each matrix. On the complex contour of TDZ the negative
frequencies grow, and the series back to real time is worse for them, so its
default angle is half the one of T=0. CVMimag is served by `CVM_explicit`, with
a warning, since the continuation does not resolve the lines of a thermal
state. SECTOR is refused, since it sums over the lowest states of the target
sector. EX does not use $|\Psi\rangle$: `dcex.thermal_correlator`
takes the `nex` lowest states of the chain as initial and final states, on DMRG
and ED, and warns when the weight of the highest one is above
`THERMAL_WEIGHT_TOL`. TASK works in the tangent space of $|\Psi\rangle$. The
largest error against ED was 1.5e-3 of the peak at T=0.2J and 7.5e-2 at T=J
(8 spins, `maxm=60`, delta=0.1J), and `TaskPoleWarning` came in the second
case. ROOTN solves for each frequency and is the slowest. In a sector only the state
carries it, and the doubled chain has none, so A and B can change the charge.

**Spectra at T>0 on ED** (`edtk/thermaldynamics.py`). In the eigenbasis of H
the operator $L$ is diagonal, and $B|\Psi\rangle$ is the array
$\sqrt{p_n}\langle m|B|n\rangle$, so a submode of T=0 runs on the doubled space
at the cost of one array operation per step. `Ensemble` holds the thermal
states, of the sector when there is one, and the final states, of the full space
when the pair changes the charge. INV, CVM, `CVM_explicit`, CVMimag, TASK and
ROOTN are the exact Lorentzian sum of `submode="ED"`. TDZ is TD without linear
prediction, since an exact evolution needs no contour. The same three names
work on ED at T=0, for one state. ROOTN with `nkry=` runs its recursion.
KPM takes the moments $\sum_k M_kT_j(x_k)$ of the poles on the window of the
DMRG route, by one cosine transform (`chebyshev_moments`). TD runs
`timedependent.dynamical_correlator` on `Doubled`, a stand-in of an `EDchain`.

**A local quench at T>0** (`evolution_ABA(T=)`). The doubled A acts on
$|\Psi\rangle$, which is then not a zero mode, and the evolution is the one of
`evolve_and_measure(T=)`. An A or B that changes the charge leaves the sector:
at T>0 the doubled chain has none, and at T=0 `sectorpair.without_sector`
moves the state to a copy of the chain without it. ED places the thermal
states of the sector in the full space.

**The limit T to 0 on a degenerate level** is
`get_dynamical_correlator(manifold=True)` (`dynamicstk/groundlevel.py`). It
sets each member of `get_gs_manifold` on a copy of the chain and averages the
curves with equal weights. The members are kept per chain with the key of the
solver settings, and an overlap between them warns. `dex=` takes the levels
with an excitation energy below it instead (`groundlevel.levels_below`), the
average that `mode="ED", submode="ED"` makes off the full spectrum.

**`get_krylov_spectrum` in a sector** uses the same projection
(`thermalmps.sector_projector`) after each step, on a copy of the chain without
the sector, from two random states of the sector. A charge penalty in the
generator does not work: a TDVP step also evolves backward, where the penalty
grows, and the run overflows.

## 5. Backend performance: v3 vs the pure-Python backend

The pure-Python backend (`itensor_version="python"`) trades raw speed for
zero build dependencies. The tables below were originally measured with
`numba` explicitly opted in (`pyitensor.kernels.USE_NUMBA = True`); the
*default* path (`USE_NUMBA = False`) has since been rewritten to
precompute its own contraction plan once per bond/Lanczos-or-Krylov loop
rather than re-deriving it on every matvec call (see `pyitensor/
kernels.py`'s module docstring, "plain path" section), so it now performs
comparably to these numba-opted-in numbers for ground-state DMRG (spot-
checked directly: within ~10% of the §5.1 table below at n=8-20) without
any opt-in at all. `USE_NUMBA` is not just unnecessary now but frequently
counter-productive: re-measured directly, an independent-chain workload
(each chain starting from its own random MPS, e.g. a parameter sweep)
never reaches a stable steady state with numba on, because each chain's
own random start produces a different bond-growth trajectory and hence
different contraction shapes to compile every time -- see `kernels.py`'s
own docstring for the full, current measurements and guidance (numba is
now only ever worth opting into for a single long-running TDVP/METTS-like
session, and even there the win is modest, ~10%, not a large one).
Absolute times below will vary by machine and load, but the qualitative
trends should hold.

**These `python` columns predate the MPO builder rewrite (§4.5).** They
were measured while `to_mpo` was still the O(L^4) concatenate-and-compress
construction, which at these sizes was a large and *growing* share of each
`python` timing (64% of a `gs_energy` call at L=40, 95% at L=100). The
`v3` columns are unaffected -- ITensor builds its own MPOs. So the
`python` numbers below, and every ratio derived from them, are an upper
bound that gets looser as n grows: the true present-day gap is smaller
than the tables say, and the trend of the ratio growing with n is partly
an artifact of the builder rather than of block sparsity alone. They have
not been re-measured (the host was under heavy unrelated load when the
builder was rewritten, so a re-measurement would have been worse than no
measurement). Treat them as historical until re-run.

One correction pushes the other way, and only on the rows that apply an
MPO many times (§5.2's KPM table, and the TDVP/METTS discussion in §5.3):
the 2026-09 audit's fix to `mpsalgebra._apply_chain` (§4.5) made every
`applyMPO`/`nmultMPO` on this backend build the exact product before
truncating, which is more expensive than the truncate-as-you-go sweep
these numbers were taken with. So for those rows the two corrections act
in opposite directions and the net is not known without a re-run; for the
§5.1 ground-state table, which applies no MPO outside the DMRG sweep
itself, the upper-bound reading above still stands.

### 5.1 Ground state energy (Heisenberg spin-1/2 chain)

| n  | v3 (s) | python (s) | ratio (python / v3) |
|----|--------|------------|----------------------|
| 8  | 0.10   | 0.16       | 1.6x  |
| 12 | 0.38   | 0.51       | 1.3x  |
| 16 | 0.66   | 1.12       | 1.7x  |
| 20 | 1.09   | 2.44       | 2.2x  |
| 24 | 1.58   | 4.06       | 2.6x  |
| 28 | 1.84   | 6.93       | 3.8x  |
| 30 | 2.57   | 10.84      | 4.2x  |
| 32 | 2.80   | 14.20      | 5.1x  |

The ratio grows with system size: v3 benefits from real ITensor's
QN-block-sparse tensors, which `pyitensor`'s dense NumPy tensors don't
have even with numba JIT acceleration on the hot matvec loop. For quick,
small-system exploratory work the pure-Python backend is quite
competitive (1.3–2x); for production-size chains (n ≳ 30) expect it to be
several times slower.

### 5.2 KPM dynamical correlator (`⟨Sz₀(t)Sz₀(0)⟩`, Heisenberg chain)

| n  | v3 (s) | python (s) | ratio |
|----|--------|------------|-------|
| 6  | 0.19   | 0.35       | 1.8x  |
| 8  | 0.39   | 1.58       | 4.0x  |
| 10 | 1.11   | 4.54       | 4.1x  |
| 12 | 3.63   | 8.17       | 2.2x  |

Dynamical correlators are generally worse for the Python backend than
plain ground-state DMRG (2–4x vs 1.3–2.6x at comparable n): KPM performs
many moment-recursion sweeps at a fixed, comparatively large bond
dimension (`kpmmaxm=50` by default at the time, vs `maxm=30` for ground
states; since 2026-12-06 the default is `maxm`), so
the missing block-sparsity cost is paid on every sweep rather than
amortized. Systems around n≈30 were not benchmarked to completion here —
extrapolating from this table, expect a KPM correlator run at that size
on the pure-Python backend to take on the order of minutes or more.

### 5.3 Other calculation types (single-run timings, n=6–8)

| Calculation | v3 | python | ratio |
|---|---|---|---|
| Excited-state gap (TFIM, n=8) | 0.41s | 2.35s | 5.7x |
| Hubbard ground state (3 sites) | 0.04s | 0.11s | 3.1x |

TDVP-based workloads (real-time evolution, and METTS finite-temperature
sampling in particular) are a materially different, larger gap than the
ground-state/KPM numbers above, because they call the same effective-
Hamiltonian matvec thousands of times more per run (many time steps x
many Lanczos/Krylov iterations x many METTS samples, vs. a handful of
DMRG sweeps) -- see `examples/finite_temperature/
backend_timing_metts_dynamical_correlator/main.py`, which measures this
directly (dynamical METTS, n=10: v3 ~9s vs. python ~51-59s for
nsamples=10-40, a 5-6x gap after the matvec-planning and Lanczos-
bookkeeping fixes referenced above -- it was ~13x before them).

### 5.4 Practical guidance

- Use `itensor_version="python"` for quick prototyping, CI/environments
  without a C++ toolchain, or small systems (n ≲ 20) where the 1.3–2x
  overhead doesn't matter.
- `USE_NUMBA`/`USE_JAX` (both off by default, see §5's note above) are
  no longer needed to get the numbers above -- the default path already
  precomputes its own contraction plan. Opting into `USE_NUMBA` is only
  ever worth it for a single long-running TDVP/METTS-like session (same
  matvec shapes recurring many times within one run), and even there the
  win is modest (~10%); it's actively counter-productive for independent-
  chain workloads like parameter sweeps (see `kernels.py`'s own
  docstring for the measurements behind both claims).
- For production-size chains, dynamical correlators, TDVP/METTS
  workloads, or anything performance-sensitive, compile the C++
  extension (`python install.py`) and use `itensor_version=2` or `3`.
- `examples/groundstate/backend_timing_gs_energy/main.py` reproduces the n=8..20
  rows of the §5.1 table directly against the current codebase and
  current machine (n=24..32 aren't included, to keep the example fast to
  run); `examples/finite_temperature/
  backend_timing_metts_dynamical_correlator/main.py` does the same for
  the TDVP/METTS gap discussed in §5.3 — re-run both rather than trusting
  these numbers verbatim on a different setup.


## GPU: the `pyitensor` array backend

`itensor_version="python"` has a second, orthogonal axis: *which array
library* its ITensors are made of. `pyitensor/backend.py` selects it
process-wide.

```python
from dmrgpy.pyitensor import backend
backend.set_backend("jax")     # or "numpy" (the default)
print(backend.device_info())   # e.g. "jax: cuda:0"
```

This is a device axis, not a new backend: `set_backend` changes nothing
about dispatch (`mode.py` still decides DMRG vs ED, `cppext` still decides
which compiled extension backs `itensor_version in (2,3)`), only what
`ITensor.array` is. The compiled C++ backends and the ED path are
unaffected.

The design rests on one measured constraint: **arrays must stay on the
device**. A single host->device->host round trip for one two-site tensor
costs *more* than the contraction it feeds above modest bond dimension
(22.0 ms vs 8.3 ms at chi=1024 on an H200), so any design that converts
per call loses however fast the device is. Consequently:

* there is exactly one conversion point in the engine, `ITensor.__init__`
  (via `backend.asarray`), and everything built from a converted array
  stays put;
* host round trips are confined to three O(1)/O(chi) places -- the
  Lanczos/Krylov alpha/beta coefficients (`dmrg.py`'s ground-state solver
  and `tdvp.py`'s time propagator, whose k x k projected matrices and
  convergence tests are host work by design), the singular-value vector
  `svd.py`'s truncation rule branches on, and measurement results;
* almost everything else needed no namespace at all, because the
  operations this engine performs on tensor data are ndarray *methods*
  (`.transpose`, `.reshape`, `.conj`, `@`), identical on NumPy and JAX.

Three places did need explicit work, and each is a trap worth knowing:

* **NumPy free functions on a device array are a trap -- and not one
  trap but three, depending on the function.** JAX arrays implement no
  `__array_function__`. What happens instead is decided per function,
  measured with NumPy 2.5.3 / JAX 0.11.1 (2026-09-16): functions NumPy
  implements by calling the object's own same-named method
  (`np.transpose`, `np.reshape`) *stay on the device*; functions it
  implements itself (`np.einsum`, `np.diag`, `np.linalg.norm`) fall back
  to `__array__` and **silently copy the whole tensor to the host**, per
  call, with no error; and `np.take` does either, by argument -- a list
  index copies to the host, while an integer index reaches the method
  with NumPy's own `mode="raise"`, which `jnp.take` does not implement,
  and **raises**. That last case is what kept `idmrg.py` (never ported
  to this module) from running on any device until it was switched to
  `bk.xp().take`. Which bucket a function lands in is an implementation
  detail of NumPy that can move between versions -- `kernels.py`'s
  planned matvec was recorded silently transferring through
  `np.transpose` on the NumPy/JAX pair the port was built with, which
  the versions above no longer do -- so the rule does not
  change: use ndarray methods or `backend.xp()`, never `np.<fn>` on
  tensor data. `jax.transfer_guard_device_to_host("disallow")` is how to
  check a calculation for the silent kind (see
  `docs/gpu_cpu_performance.md`'s device-compatibility section).
* **JAX arrays are immutable**, so `mpsalgebra.py`'s direct-sum block
  write goes through `backend.setblock`, which mutates in place on NumPy
  and returns a new array on JAX. Callers must use the return value.
* **XLA compiles a kernel per (operation, shape)**, and DMRG mints a new
  shape whenever a bond dimension changes, so a cold run pays a large
  one-time compile tax (measured: 672 compilations, 18.4 s of a 29.1 s
  run). `backend.set_pad_bonds(K)` freezes every bond at K to collapse
  that shape zoo; it appends zero singular values after truncation, so
  the represented state is unchanged. It applies to *MPS* bonds only
  (`mpscontainer._Chain._pad_bonds`, True on `MPS` and False on `MPO`,
  via `backend.pad_bonds_suspended`): an operator is built once by
  `mpobuilder.to_mpo` and keeps its bond dimension for the whole run, so
  there is no shape churn there to collapse, while padding it would
  inflate the MPO bond `w` that every environment tensor carries and that
  the two-site matvec's dominant O(chi^3 d^2 w) term is linear in.
  `to_mpo`'s own compression sweep goes through the same `svd()`, so this
  exemption is what keeps it out -- before it existed, `set_pad_bonds(60)`
  took a next-nearest-neighbour Hamiltonian's MPO from bond dimension 8 to
  60, which on a 6 GB consumer card was the difference between a padded
  `maxm=60` ground state running and not (see
  `docs/gpu_cpu_performance.md`'s consumer-GPU section, and
  `tests/test_pad_bonds_mpo_exemption.py`). Since the 2026-09-24 audit
  (`docs/audit_2026_09_24_hole_hunt.md`, finding 16) the one-site TDVP
  route is exempt too: a one-site method does not truncate between its
  steps, and `qr_split` completes a padded zero direction into a live
  basis vector that it then populates, which made a padded `TDVP_GSE`
  one-site TDVP on the manifold of bond dimension K rather than its
  Krylov expansion. `Chain.global_subspace_expand` and
  `Chain.tdvp_step(num_center=1)` run under `pad_bonds_suspended()`, and
  `quench_tdvp_gse`/`evolve_and_measure_tdvp_gse` strip the padding once
  at trajectory entry (`_strip_bond_padding`, on the evolved state only,
  keyed on the state rather than on the flag since the 2026-09-24
  second-pass audit's finding 18);
  `Chain.tdvp_step` itself never strips, since `submode="TDZ"` carries
  its wavefunction between calls, so a TDZ run at `tdvp_gse_sweeps=0` is
  the one case still started padded.

**The dispatch floor, and the two knobs against it.** Eager dispatch has
a per-call floor (~0.35 ms on an H200, against ~0.07 ms for the same
kernel under `jax.jit`), which is why the device cannot win below
chi ~ 120 whatever the hardware. `backend.jit(fn, static_argnums)`
registers a *hot composite* -- a function whose array arguments are
traced and whose shapes are static -- and returns a wrapper that runs it
under `jax.jit` when jitting is on and calls it directly otherwise, so
the NumPy path is the plain Python function and does not change. Four
composites are registered, covering everything the engine does per
Lanczos iteration:

| composite | eager dispatches | where |
|---|---|---|
| planned matvec chain | 3-4 per step, 8-12 per call | `kernels.py::_matvec_chain` |
| contraction (transpose+reshape+matmul) | 5 | `tensor.py::_contract_matmul` |
| Gram matrix + `eigh` + descending sort | 5 | `svd.py::_gram_spectrum` |
| Lanczos recurrence / block reorthogonalization | 3 / 2 per basis vector | `dmrg.py` |

`backend.set_jit()` decides whether they compile: `"auto"` (the default)
turns jitting on exactly when `set_pad_bonds` is set, `True`/`False`
force it. The tie to padding is not a convenience -- `jax.jit` traces
once per input *shape*, and DMRG mints a new shape at every bond
dimension (the same trap `kernels.py` documents for numba), so without
padding the compile count can rise instead of falling. `backend.
compilations()` reports how many kernels the registered composites have
traced, which is the number padding exists to collapse.

`make_matvec` additionally refuses its two opt-in host paths (the numba
contractor, the fused-einsum one) whenever `backend.is_device()`: both
convert per call, so either would reinstate exactly the round trip the
port exists to remove.

Dispatch is not the only device cost the engine has to manage;
*synchronization* is the other, and it binds hardest on the long, small-
operation loops that time evolution is made of. JAX dispatch is
asynchronous, so the host runs ahead enqueueing kernels while the device
works -- and every `bk.to_host()` drains that queue. Two places therefore
deliberately trade extra arithmetic for fewer stalls, both device-only so
the NumPy path is untouched:

* `tdvp.py`'s Krylov exponentiator keeps its alpha/beta on the device and
  brings a block of them home per checkpoint instead of two per
  iteration, *speculating* past its own stopping point and then rolling
  back to the exact Krylov dimension the per-iteration loop would have
  chosen -- so the returned vector is identical, and only a few matvecs
  are wasted. `tdvp.set_krylov_defer_sync()` forces or disables it.
* `mpsalgebra.BatchedBras` prepares a fixed family of bra MPS once
  (transposed, conjugated, zero-padded to a common per-bond width) so
  that many overlaps against one evolving ket come from a single batched
  sweep. `tdz.py`'s complex-time correlator uses it for its n_max+1
  phi^(n) overlaps per step; `tdz.set_batched_bras()` switches it off.
  Backends without `Chain.batched_bras` fall back to a loop over
  `overlap()`.

`svd()` follows the same rule: only the O(chi) spectrum comes home (the
truncation rule is data-dependent branching, which belongs on a host), it
comes home once rather than twice, and the diagonal S tensor is built from
the device-resident spectrum rather than from `np.diag()` of the host copy
-- the latter was an O(chi^2) transfer per factorization, i.e. per bond
per half-sweep per sweep.

Sampling methods inherit all of the above rather than needing their own
port. METTS (`pyitensor/metts.py`) is the case worth stating, because
what remained after TDVP, `dmrg.py`'s environments, `svd.py` and
`mpsalgebra.inner` were resident was a single loop: the collapse sweep
that turns each evolved sample back into a product state. It is O(n)
small operations per sample against thousands inside the evolution, but
it was host-bound in the silent way -- `np.sum`/`np.abs` applied to a
device array pull the whole (d, chi) amplitude block home, once per site,
per collapse, per sample, and nothing raises. The sweep now runs in the
active namespace and only the O(d) conditional-probability vector comes
back, because the multinomial draw it feeds is data-dependent branching
and belongs on a host; the collapsed-prefix amplitude stays resident.

One consequence is user-visible: `metts_vev`/`metts_dynamical_correlator`
accept an `njobs>1` that fans independent Markov chains over worker
processes, and those workers are started with `spawn` -- so each
re-imports `pyitensor` with the default NumPy backend instead of
inheriting the parent's device. That combination now raises rather than
running, on the same principle as `set_backend` itself: a GPU run that
quietly became a CPU run is worse than a failure.

Measured speedups, the crossover, the primitive-by-primitive table and the
benchmarking pitfalls are in `docs/gpu_cpu_performance.md`; the port's
design history is in `docs/pyitensor_gpu_port_plan.md`.

The same switch moves one calculation outside pyitensor to the device: the
leading-log Kondo flow (`kondospectrumtk/leadinglog_device.py`, see the
STM/Kondo section, 4.8c). It is a whole-flow port for the same reason as above, since the
state of the flow is up to 20 copies of 8 d^2 numbers and must not cross
the bus per step. Its scalars (the step control of DOP853, the stop of the
flow) and the tables of the thermal kernel stay on the host.

### The band edges of the `julia_live` KPM window

`mpsjulialive.dynamics.band_edge` solves the upper edge (a cold solve of
-H at min(maxm, 20) and min(nsweeps, 5)) and, for a state not marked as
the lower edge, the lower one, once per Hamiltonian, and keeps them on the
chain in `_julia_band_edges`, keyed on the Hamiltonian object and the
conserved sector; `restart()` drops it. This is what the `"python"`
session does with `_bandwidth_max` and `_bandwidth_min`. Before
2026-12-16 every KPM call solved the edges again from a random start, and
repeated calls on one state differed by up to 1.6e-3 of the peak on 30
sites at Sz=0. The excited states take the same cached upper edge for
their penalty weight.

### The KPM recursion on a device: one truncation per step

The host recursion makes T_{k+1} = 2 H T_k - T_{k-1} in two truncations, an
apply and a sum, each with one eigh per site. On a card this has the wrong
shape. An eigh of a small matrix costs 8 to 13 ms there (128 and 256, RTX
A2000), more than on one CPU core, and the products between two eighs are
too small to pay for their dispatch. `pyitensor/kpmdevice.py` and
`mpsjulialive/kpm_device.jl` do the same recursion in another way:

- **One density-matrix pass per step.** The left environments of the
  direct sum are its three blocks, <Hx|Hx>, <y|Hx> and <y|y>, and one
  backward sweep truncates the sum itself, with one eigh per site. The
  truncation is the same in kind (`kpmmaxm`, and `kpmcutoff` relative to
  the weight of the result), so the moments agree with the host ones to
  the truncation and not to rounding.
- **The eigh where it is faster.** Both places are timed once per matrix
  size and the faster is kept, so the choice follows the card and the CPU
  in use. Do NOT replace this by a fixed rule taken from one card. The
  eigh is in double precision always, also when the products are not.
- **Padded, jitted kernels (`"python"`).** Every product of a site is one
  `jax.jit` kernel, and the bonds are padded with zeros to a power of two,
  at most `kpmmaxm`. `set_pad_bonds` is not read. The recursion starts one
  size above its first vector, since H|v> outgrows |v>, and the ends of the
  chain take two smaller sizes; both keep the number of compiled shapes
  low. `backend.set_compile_cache(folder)` is JAX's persistent cache. The autotuner of XLA is
  off for these kernels (`_COMPILER_OPTIONS`), since it compiled for
  minutes.

`backend.set_kpm_backend("jax")` moves only this recursion and keeps the
chain under NumPy. It is the way to use a card for a correlator:
`set_backend("jax")` also runs the ground state and the band edges there,
as small eager kernels that compile for minutes. Both take the same
recursion. `backend.set_kpm_precision("single")` and
`device.set_precision("single")` put the products in single precision, for
a card with slow double precision; the default is double on every card.
The step is the sketch of section 4.17 by default, with these same
padding and eigh rules, and the density-matrix pass above under
`compress_method="deterministic"`. The non-Hermitian KPM of `"python"` runs
here too (`nh_moments`). `kpm_energy_truncate` has no kernels, and
a chain that asks for it under `set_kpm_backend("jax")` runs under NumPy
with a warning. Tests: `tests/test_kpm_device_recursion.py`, on the CPU,
and `tests/test_julia_live_gpu.py` on a card.

### The `julia_live` KPM recursion on CUDA.jl

`itensor_version="julia_live"` has its own device switch,
`mpsjulialive/device.py`, with the verb of the other two
(`device.set_backend("cuda")`, `"cpu"` the default). It moves one thing:
the Chebyshev recursion, reached through the two wrappers
`_kpm_moments_full`/`_kpm_moments_accelerated` of `mpsjulialive/dynamics.py`,
which both the dynamical correlator and `general_kpm_moments` (the
cross-sector channels of `kpmsector.py`, `get_distribution`) call.
`device.kpm_operands` copies the scaled MPO and the first vectors to the
card with `Adapt.adapt(CuArray, x)`, which keeps Float64 or ComplexF64
(`CUDA.cu` would make them single precision), and `kpm_device.jl` takes
their site tensors as plain arrays and runs the recursion of the next
section on them. It names no CUDA type, so the same code runs on `Array`,
which is how it is tested without a card. Only the moments come back. The
ground state, the band edges, the exact first moments and the sector
windows stay on the CPU. With the switch off the same code runs on the
CPU, and the recursion of `kpm.jl`, an apply and a sum per step, is taken
only where `kpm_moments_supported` refuses the operands, a conserved
sector above all.

H written with Sy has ComplexF64 tensors although H is real. `real_mpo`
and `real_vector` bring such an MPO and a state that is real up to a phase
to real tensors, which costs four times less in the products. `real_mpo`
refuses a bond whose real span is smaller than its dimension, as
`chain._real_mpo` does, and the state is taken as real only when
1-|sum_i psi_i^2|/<psi|psi> is below 1e-13; otherwise the recursion is
complex.

`CUDA.allowscalar(false)` is set, so a CPU-only path would raise; none
did.

Three things are load-bearing.

- **CUDA.jl is not in `juliapkg.json`.** It is large and useless without a
  card. `set_backend("cuda")` loads it from the environment of juliacall
  and raises ImportError with the `juliapkg.add` line when it is missing,
  and RuntimeError when `CUDA.functional()` is false. On Julia 1.10.3
  CUDA.jl 6.x crashes while precompiling CUDACore, and CUDA 13 dropped the
  V100, so the Triton environment pins CUDA.jl 5.11 and the 12.6 runtime
  (`CUDA.set_runtime_version!(v"12.6")`). - **Julia must handle its own
  signals.** Julia raises segmentation faults on purpose for its GC
  safepoints; juliacall leaves Julia's handlers off by default, and with
  CUDA.jl loaded a 30-site recursion died with "Segmentation fault (core
  dumped)" twice. The same run in pure Julia, and under juliacall with
  `PYTHON_JULIACALL_HANDLE_SIGNALS=yes`, ran through. juliacall reads the
  option once, at its first import, from `-X juliacall-handle-signals`
  first and the variable otherwise, and accepts only the exact strings yes
  and no. So `set_backend("cuda")` sets the variable when juliacall is not
  in `sys.modules` and neither is given, accepts an exact yes, raises
  RuntimeError for anything else, and once juliacall runs reads
  `juliacall.CONFIG["opt_handle_signals"]`, the value Julia started with.
  When it fails before Julia starts, it removes the variable again. The
  cost is that Ctrl-C no longer raises KeyboardInterrupt in that process.
  CPU sessions never set it. - **A sector stays on the CPU.** QN block-
  sparse tensors run on the card and give the same moments (1.3e-13 of the
  peak with fixed windows), but a 30-site Sz=0 recursion at `kpmmaxm` 128
  took 1186 s on a V100 against 101 s on one core, and the CPU sector run
  also beats the dense run on the card (144 s with real tensors).
  `kpm_operands` keys on `ITensors.hasqns` of the MPO and keeps such a
  recursion on the CPU with a `DeviceFallbackWarning`. This was picked on
  the night of 2026-12-16 by an agent standing in for the author, on the
  principle that an input out of reach falls back and says so; the author
  has not seen it yet. If a block-sparse path on the card later beats the
  CPU, the rule moves then.

The non-Hermitian KPM (`nonhermitian/kpm.py`, `nhkpm.jl`) has no GPU route
and warns with the same `DeviceFallbackWarning` while the switch is on.
`set_backend("cuda")` copies one small tensor to the card before it
returns, so a broken copy fails there and not inside a correlator; a
card it cannot use (no working GPU, or a Julia already running without
its signal handlers) raises `DeviceUnavailableError`, a RuntimeError, and
a failed switch leaves the CPU selected. A Julia error of the two `kpm.jl`
recursions or of the copy to the card, the moment bound included,
reaches the caller as RuntimeError, on the CPU too, since 2026-12-16
(`device.julia_error_as_runtime`, with the whole Julia message and the
JuliaError as its cause); it was a `juliacall.JuliaError` before. The
other Julia calls of a KPM call (the exact first moments, the overlaps of
`general_kpm_moments`, `nhkpm.jl`) still let a JuliaError through.

The timings are in `docs/gpu_cpu_performance.md`, section on `julia_live`.

## 6. Directory reference

| Path | Contents |
|---|---|
| `src/dmrgpy/` | the Python library |
| `src/dmrgpy/manybodychain.py` | `Many_Body_Chain`, the shared base class |
| `src/dmrgpy/infinitechain.py`, `pyitensor/idmrg.py`, `mpscpp3/chain_session.h` | `Infinite_Many_Body_Chain` and infinite DMRG (iDMRG), pyitensor + ITensor v3 (energy density, static correlators and local gap on both) |
| `src/dmrgpy/multioperator.py`, `multioperatortk/` | backend-agnostic operator representation |
| `src/dmrgpy/mode.py`, `cppext.py` | DMRG/ED and backend dispatch |
| `src/dmrgpy/mpscpp2/`, `mpscpp3/` | vendored ITensor C++ (v2, v3) + pybind11 bindings |
| `src/dmrgpy/pyitensor/` | pure-Python ITensor-v3-subset reimplementation |
| `src/dmrgpy/mpsjulialive/`, `mpsjulia/` | Julia/ITensors.jl backend modules |
| `src/dmrgpy/edtk/`, `pyfermion/`, `pyspin/`, `pyboson/`, `pyzn/` | exact-diagonalization backend |
| `src/dmrgpy/gaussianbasis.py`, `gaussianmpstk/basis.py` | The Gaussian basis of an impurity model (`get_gaussian_basis`, arXiv:2212.09798): the unitary V of the Fishman-White circuit of a reference correlation matrix, run per run of rotated modes from its far end toward the fixed modes (a run between two fixed modes raises), with the gates on the fixed modes dropped, so V is the identity there; each spin on its own when the reference does not mix them. `GaussianBasis.rotate` rewrites a MultiOperator term by term, collecting the terms that share their other factors into a vector or matrix rotated in one product, and refuses a term with more than two C/Cdag on rotated modes or another name there. Backend-agnostic: the result is an ordinary MultiOperator. `Fermionic_Chain.set_gaussian_basis(basis, H)` sets the rotated H and keeps `fc.gaussian_basis` and `fc.site_hamiltonian`; `Many_Body_Chain.set_hamiltonian` sets both to None, so a basis never outlives its Hamiltonian, and `get_kondo_screening` rotates the bath `Sz` only when the chain keeps one. `GaussianBasis.natural_basis` measures `<f_r^dag f_s>` on the chain, takes it back to the original modes (V^dagger Lambda' V) and builds a new basis of the original modes, with the spin-mixing block of the measured matrix dropped when the parent keeps the spins apart (a DMRG state carries 1e-8 to 2e-4 of it, above the 1e-12 at which `_rotation` would mix the spins). `wilsonchain.anderson_chain(basis="gaussian")` builds its reference from the levels below the Fermi level (occupation 1/2 at zero), per spin. The measured gains against the site basis are in `docs/gaussian_basis_comparison/README.md` |
| `src/dmrgpy/gaussianmps.py`, `gaussianmpstk/` | Gaussian states as MPS (`get_gaussian_state`, Slater determinants and BdG ground states): the Fishman-White circuit of Givens and Bogoliubov rotations from the (generalized) correlation matrix (arXiv:1504.07701, after ITensorGaussianMPS.jl), applied as two-site gates on the site arrays, which go in and out of v3, `"python"` and `julia_live` through the bridge of `mpsalgebratk/hadamard.py`; ED builds a Slater determinant directly and a BdG state as the ground state of its parent Hamiltonian |
| `src/dmrgpy/mpsinterop.py` | States exchanged between backends, chains and storages (section 4.18): `native()` for an operator of a chain, `common()` between states, `import_mps`, the import of a dense state into a sector by the block SVD sweep of `pyitensor/grading.py` |
| `src/dmrgpy/statefile.py` | States on disk (`wf.save`, `Many_Body_Chain.save_state`/`load_state`): one `.npz` file per state, with a JSON header (format version, kind, site list, sector, writing backend) and either the site arrays of the MPS, as `mps_site_arrays` exports them with no change of gauge or norm, or the ED vector. It goes in and out through the array bridge of `mpsalgebratk/hadamard.py`, so a file written on v3, `"python"` or `julia_live` loads on any of the three; a sector state is stored as its dense form, and on a chain with a sector it loads on the dense sites, from where `set_gs` takes it into the sector (section 4.18). v2 has no array bridge and raises. An ED state keeps the conserved sector it was solved in. A chain with no sector, or with another one, writes it on its own space (`EDchain._from_sector`), and raises `ValueError` when it has weight outside of the sector of the chain. A chain with `mode="ED"` reads an MPS as an ED state (`densitymatrix.ed_state`). Written through a temporary file and `os.replace`, read with `allow_pickle=False` |
| `src/dmrgpy/v3sweep.py` | static profiles and two-point values on `itensor_version=3` by one NumPy sweep over the site arrays of the state (4.4) |
| `src/dmrgpy/kpmdmrg.py` | Kernel Polynomial Method dynamical correlators |
| `src/dmrgpy/nonhermitian/kpm.py` | non-Hermitian KPM dynamical correlator (NHKPM.jl port, ED + itensor_version=3) |
| `src/dmrgpy/tdz.py` | complex-time-evolution dynamical correlator ("TDZ", arXiv:2311.10909) |
| `src/dmrgpy/wilsonchain.py`, `kondoscreening.py` | Wilson chain of a band, open and renormalized Wilson chains (arXiv:1611.05291), Anderson and spin-boson impurities on them, and the NRG-MPS screening diagnostics (arXiv:2501.10746) |
| `src/dmrgpy/ysr.py`, `ysrtk/`, `nrgthermo.py` | a Kondo spin on a superconductor (YSR states and their STM spectra, see 4.8f and 4.8g), and Wilson's Kondo temperature from a thermodynamic NRG on the same Wilson chain |
| `examples/` | 100+ self-contained example scripts (also the regression suite) |
| `examples/backend_comparison/`, `v2_VS_v3_*` examples within each theme folder | backend-vs-backend correctness comparisons |
| `examples/groundstate/backend_timing_gs_energy/` | backend-vs-backend timing comparison |
| `installtk/` | build-requirement checking and ITensor/extension compilation |
| `docs/` | this document (`development.md`), the user guide sources and the audit records |

## 7. Further reading

- `README.md` — installation quick-start and further usage examples
  (static correlators, CFT central charge, bond-dimension convergence).
- `CLAUDE.md` — a more detailed, implementation-level architecture
  reference (written for AI coding assistants working in this
  repository, but equally useful to a human maintainer diving into a
  specific subsystem).
- Tutorials linked from `README.md` cover many-body quantum magnetism,
  correlated fermionic systems, and tensor-network methods more broadly.
