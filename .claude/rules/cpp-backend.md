---
paths:
  - "src/dmrgpy/mpscpp2/**"
  - "src/dmrgpy/mpscpp3/**"
  - "src/dmrgpy/cppext.py"
  - "src/dmrgpy/mps.py"
  - "src/dmrgpy/multioperatortk/staticoperator.py"
  - "src/dmrgpy/v3sweep.py"
  - "tests/test_audit_2026_09_25b_cpp.py"
  - "tests/test_audit_2026_12_23_interop9.py"
  - "tests/test_audit_2026_12_23_metts9.py"
  - "tests/test_audit_2026_12_23_cpp10.py"
  - "tests/test_audit_2026_12_23_edge10.py"
  - "tests/test_audit_2026_12_23_sector12.py"
  - "tests/test_audit_2026_12_23_sectors14.py"
  - "tests/test_audit_2026_12_23_constant16.py"
  - "tests/test_v3_local_product.py"
  - "tests/test_audit_2026_12_25_v3.py"
  - "tests/test_audit_2026_12_25_v3solver.py"
---

# The in-process pybind11 extension (the C++ DMRG backend, v2 and v3)

This is the section CLAUDE.md used to carry as "In-process pybind11
extension"; it loads when a file under `mpscpp2/` or `mpscpp3/` is read or
edited. The vendored ITensor copies under `mpscppN/ITensor/` are upstream
code and are not read or modified here; the dmrgpy-owned C++ is
`chain_session.h`, `bindings.cc`, `check_task.h`, `get_sites.h` and
`mo_terms.h` in each `mpscppN/`, plus `mpscpp3/TDVP/`, `mpscpp3/tebd.h`,
`mpscpp3/fastlocal.h` (the local products of DMRG and TDVP)
and `mpscpp3/cbe.h` (controlled bond expansion, a port of
`pyitensor/cbe.py`: dense indices only, so `reject_sector`; its TDVP
local steps are Lanczos `applyExp` for a Hermitian H and `arnoldi_exp`
otherwise, chosen by `cbe::mpo_is_hermitian` as `cbe.py` chooses them;
it also holds `arnoldi_exp` and `tdvp_arnoldi_step`, two-site TDVP with
Arnoldi local steps, which `cliksession.py`, `evolve_and_measure_tdvp` and
the biorthogonal evolution use for a non-Hermitian generator, since the
Lanczos `applyExp` does not converge on a Lindbladian nor at a strong loss;
and `direct_sum_right_canonical`, the exact direct sum of MPS or MPOs).

`mpscpp2/bindings.cc` and `mpscpp3/bindings.cc` each compile a pybind11
extension module (`mpscpp2/_dmrgcpp*.so` and `mpscpp3/_dmrgcpp*.so`, built
by the `pybind` target in each backend's own `Makefile`) that runs DMRG
entirely in-process against its own vendored ITensor copy: no task files, no
operator files, no subprocess, no temp directory. `mpscpp3` is a
line-by-line port of `mpscpp2` to the ITensor v3 API (IQTensor/IQIndex
merged into a single ITensor/Index type with QN blocks living on the Index;
see the porting-notes comment at the top of `mpscpp3/chain_session.h` for
the full v2 to v3 API mapping) exposing the identical `Chain` class and
Python surface, not an independent reimplementation. There is no
file-based/subprocess design for either version; that was removed entirely
from `mpscpp2`, and `mpscpp3` never had one.

Both `mpscppN/Makefile`s list `$(wildcard *.h)` among the extension's
prerequisites. Without that, editing `chain_session.h`, where the actual
DMRG implementation lives, leaves `make pybind` reporting "Nothing to be
done" while the `.so` keeps the old code, which is a confusing way to test a
change that was never compiled. A C++ change is not tested until `make
pybind` has rebuilt the `.so` and the test ran against the rebuilt one.
`python install.py --extension-only` is that rebuild with the compiler of
the last full install, and `make pybind` by hand reads the same compiler
from `build_config.mk` (2026-11-22). The `pybind` target stamps
`build_info.json` with a hash of `bindings.cc` and of the headers in the
folder, `extra/` and `TDVP/`, and `cppext.py` warns at import when that hash
is not the one of the sources (`.claude/rules/install.md`). The prerequisites
of the target are the same set of files, so add a new header folder to both
`LOCAL_HEADERS` and `buildinfo.SOURCE_GLOBS`.

## The session and its pieces

- **`cppext.py`** lazily imports whichever compiled extension a chain needs
  and caches whether it loaded (`get_backend(version)`/`available(version)`,
  `version` is `2` or `3`). It imports numpy before the extension, and
  this is load-bearing (2026-11-14): the extension links the libstdc++ of
  its compiler, the first libstdc++ a process loads is the one it keeps,
  and on Triton (scicomp-python-env with gcc) the compiler's is older than
  the environment's, so loading the extension first made every later
  `scipy.optimize` import fail with `CXXABI_1.3.15 not found`, and with it
  `import dmrgpy` as the first import of any script
  (`tests/test_warnings_reach_scripts.py` caught it there). numba's
  `libllvmlite.so` failed the same way, and a worker that `spawn` starts
  for `metts_vev`/`metts_dynamical_correlator` with `njobs>1` begins with
  exactly that import (`dmrgpy.pyitensor.metts`), so every worker died and
  the pool waited forever: the `njobs=4` tests of `test_metts_vev.py` and
  `test_metts_dynamical_correlator.py` hung there for more than 1.5 h, and
  the two files pass in 87 s and 38 s with numpy first.
- **`mpscppN/chain_session.h`**'s `Chain` class is the stateful, in-process
  session: one `Chain` instance per `Many_Body_Chain` (held as
  `self._session`, created in `sites.py::initialize` whenever
  `itensor_version in (2,3)` and the corresponding extension is available),
  with a method per DMRG task (`gs_energy`, `vev`, `apply_operator`, KPM/CVM
  dynamical correlators, `correlation_matrix`, `reduced_dm`,
  `excited_states`, time evolution, ...), built directly against ITensor's
  `AutoMPO`/`MPS`/`MPO` APIs. `check_task.h`, `get_sites.h` and `mo_terms.h`
  are the only other `mpscppN/*.h` headers it depends on; everything else it
  needs is self-contained in `chain_session.h`.
- **`mpscppN/mo_terms.h`** and `MultiOperator.to_terms()`
  (`multioperator.py`) convert a `MultiOperator` into a plain list of
  `(coefficient, [(opname, site), ...])` tuples that `Chain` turns directly
  into an ITensor `HTerm`/`AutoMPO`.
  The Jordan-Wigner strings are explicit (`A`, `Adag`, `F`), with one
  exception since 2026-11-22: the Hamiltonian of a v3 session on a chain
  of spinless fermion sites whose hoppings and pairings would carry more
  than `groundstate.NATIVE_STRING_FACTORS` = 10000 `F` factors keeps the
  names `C`/`Cdag` of those two-fermion terms (`to_terms(native_strings=)`,
  decided by `groundstate.native_strings`), and ITensor's AutoMPO, for
  which a name starting with `C` is fermionic, threads their strings.
  svdMPO keys its partial terms by their whole operator string, so an
  explicit string of span s costs it about s^2: 90 s against 18 s for the
  32020 terms of a Gaussian-basis Hamiltonian on 128 orbitals. The switch
  is for the whole Hamiltonian (a mixture splits the MPO channels), the
  parity-odd and four-fermion terms keep explicit strings (a bare `C`
  needs its string from site 1, the pitfall of the `julia_live` port), and
  so does every other operator and the real-time routes, whose TEBD splits
  terms into bonds. Do NOT lower the threshold to take every fermion
  Hamiltonian: below it every v3 MPO is built as before, to the bit
  (`tests/test_native_fermion_strings.py`).
- **The `cpp_handle` pattern**: `mps.py::MPS` and
  `multioperatortk/staticoperator.py::StaticOperator` both carry an opaque
  `cpp_handle` attribute holding the pybind11-wrapped ITensor object living
  in C++ memory. These classes have no other representation now, so
  `cpp_handle` is always set for `itensor_version in (2,3)` chains (it is
  `None` only for objects that were never meant to touch the C++ backend,
  e.g. `mpsjulialive`'s own `MPS`/`MPO` classes are separate types
  entirely). On a `StaticOperator` it is a property: it builds the MPO again
  from the recipe of the operator when the session or its site set changed
  (`.claude/rules/session.md`).
- Because `cpp_handle` objects have no pickle/deepcopy support,
  `MPS.copy()`/`StaticOperator.copy()` use a shallow `copy.copy()` (never
  `deepcopy()`). `Many_Body_Chain.__deepcopy__` never copies `_session`
  directly (a live C++ session has no well-defined "copy" semantics);
  instead it builds a fresh `Chain` for the clone when the original had one,
  which is what `clone()`/`bandwidth()`/`lowest_eigenvalue()` rely on.
- **Both backends can be loaded in the same process** (needed for anything
  that directly compares `itensor_version=2` against `=3`, e.g. the
  `v2_VS_v3_*`-named examples in each theme folder, or
  `examples/dynamical_correlator/dynamical_correlator_v2_VS_v3`) only
  because `mpscpp3/bindings.cc` registers its pybind11 types with
  `py::module_local()`. Without it, `mpscpp2` and `mpscpp3` define their
  own, ABI-incompatible `Chain`/`MPS`/`MPO` C++ types (same unqualified,
  unnamespaced names, different vendored ITensor copies), and libstdc++'s
  cross-DSO RTTI equality falls back to comparing the mangled type-name
  string, not the address, so pybind11 (keyed on `std::type_index`) sees
  the exact same "type" already registered the moment both extensions are
  imported into one process, and aborts with `generic_type: type "Chain" is
  already registered!`. `module_local()` keeps mpscpp3's registration in a
  module-scoped table instead of the shared global one, avoiding the
  collision regardless of import order (confirmed both ways). This is
  applied only on the mpscpp3 side; mpscpp2 is untouched and still uses the
  ordinary global registration.

## Scale, thresholds and reproduced quirks

- **Both backends hand ITensor their operators at unit scale.** Three
  thresholds inside ITensor are absolute (svdMPO's `Cutoff` of 1e-13 on
  squared singular values, its 1e-14 coefficient skip, Davidson's 1e-10
  residual below which a Krylov direction is randomized), so `build_mpo()`
  goes through `mo_terms.h`'s `to_mpo_unit()` (`unit_scale_up` is the
  factor) and every `dmrg()` on the Hamiltonian through
  `solver_hamiltonian()`, both at the power of two that
  brings a largest coefficient below 1 into [1,2), divided back exactly; at
  a largest coefficient of 1 or more they run the unscaled code byte for
  byte, and `set_hamiltonian_mpo` resets the scale to 1. The session's
  `hscale_up_` is the factor `to_mpo_unit()` actually applied to the merged
  AutoMPO (its `up_out`), not a maximum over the raw terms, which cancelling
  duplicates made wrong (2026-09-25b finding 28). A new MPO built from an
  AutoMPO, or a new `dmrg()` call, should go through the same two, or it
  reintroduces the small-units failure (2026-09-25 record, item 2). A
  hierarchy inside H is covered by `to_mpo_unit()` too.
  `bond_cutoff_args()` lowers svdMPO's absolute `Cutoff` by m^2, floored
  at (1e-14)^2, with the terms merged by operator string. m is the smaller
  of two ratios to the largest coefficient. The first is the strongest
  coefficient crossing the weakest bond (2026-11-14), which keeps the
  channels of the offset, field and weak-link cases and of the 30-site
  Wilson chain. The second is the weakest multi-site coefficient strictly
  between 1e-14 and `WEAK_TERM_TAU` = 1e-5, whatever else crosses its
  bonds (2026-11-21 audit, finding 18: a weak link in a ring, a small XY
  part on an Ising chain, a chain jumped by a strong term). A term crosses
  the bonds from `bond_span_start()` to its last site.
  `bond_span_start()` is its leftmost site that is not Jordan-Wigner
  strings cancelling in pairs (F, Fup, Fdn, each an even number of times),
  so the paired strings of native spinful sites no longer count (finding
  19). A parity-odd term keeps its string. With m = 1 the caller's `Args`
  come back untouched. The v3 site arrays of the eight reference chains
  of `tests/test_audit_2026_11_21_mpo_cutoff.py` (Heisenberg, XX,
  dimerized, J1-J2, 1/r^2, Hubbard, native Hubbard and an NRG head) are
  the same to the bit before and after the 2026-11-21 rebuild; on v2 this
  holds by reading only. The window is a rule per term, not a blanket
  cutoff, but it reaches long power-law tails. On v3, where the realified
  S+S- carries J/2, a 1/r^2 chain enters it from 225 sites and a 1/r^3
  chain from 38. On v2 and `"python"` they enter from 318 and 48 sites.
  These sizes are by reading. Do NOT edit the vendored svdMPO for this,
  and do NOT pass a smaller `Cutoff` to every build: a blanket cutoff
  stops the compression of long-range MPOs whose singular values decay
  smoothly.
  Davidson's absolute 1e-10 is still below it; the ground-state tests at
  s = 1e-7 next to an O(1) term pass at their tolerance anyway.
- **NH-DMRG is not a `dmrg()` call.** It is unit-scaled once, at the Python
  entry in `nhdmrg.py`, for all three session backends, so do NOT add a
  second scale inside `Chain::nhdmrg`.
- **NH-DMRG's Ritz tie window** is `1e-6*(max Re - min Re) +
  100*eps*max|ev|`, compared with `<=`, identically in `pyitensor/nhdmrg.py`
  (`_select_ritz`, `_ritz_order`) and in both `arnoldi_select_kbest` and
  `nh_ritz_order`; keep the spellings identical. Its certificate divides
  by `c + |E - e_id|`.
- **The NH-DMRG sweep works with the transposed left state** (2026-11-15
  audit, finding 3): `nhdmrg_one_sweep` (v3) and v2's inline sweep solve
  the left block against `conj(HA)` = H^T with the target anchored to E,
  conjugate psil on the way in and out (v3) or once at the end (v2), and
  scale the pair to <psil|psir> = 1 in `nh_biorthonormalize`. Their
  local solver is `nh_krylov_schur`, the thick restart of
  `pyitensor/nhdmrg.py`; `arnoldi_smallest_real` stays as it was for
  iDMRG. Do NOT go back to the adjoint left state inside the sweep: the
  shared isometry then has to hold r and conj(r) for a complex-symmetric
  H, and the sweep stopped at a non-eigenpair.
- **`Chain::vx_lanczos_ground_state`'s residual reference** `max(1,|lambda|)`
  is capped by the Hamiltonian's own unit, its largest non-identity
  coefficient, so that it holds in small units and next to an offset
  (2026-09-25b finding 24); the `"python"` VUMPS has the same cap.
- **`verbose` v2/v3 runs print the solver scale**, one line before the solve.
- **Pre-existing bugs in the original design are deliberately reproduced,
  not fixed**, in both `chain_session.h`s (see comments at the call sites
  for details): `evoloperator()`'s z^3/6 term multiplies `H2` instead of the
  computed `H3`; the old file-based backend's `"noise"` tasks.in key was
  actually read back as `"moise"`, and `"tevol_fit"` was written but
  `"tevol_fit_td"` was read, making that fitting branch unreachable. Both
  are reproduced as hardcoded values rather than silently "fixed". If
  ITensor results look numerically "close but not exact" to a hand
  derivation, check here before assuming a porting bug. The hole-hunt
  process treats these three as out of scope by construction.
- **Still unedited after the 2026-09-25 rebuild**: the
  `vx_deterministic_start` comment in `mpscpp3/chain_session.h`, recorded as
  open by the 2026-09-24 audit, is left to a pass that rebuilds.

## `mpscpp3`-specific behaviour

- **The session's own `maxm_` is 64, the chain's default.** It was left at
  30 when `Many_Body_Chain.maxm` went to 64, so a fresh v3 session
  truncated MPS sums and StaticOperator products at 30 (<wf|H^2|wf> 7.2%
  low on 12 sites). Python sends the chain's values before every use
  (`mpsalgebra.push_sweep_params`, `.claude/rules/mps-algebra.md`); keep
  the two defaults equal anyway. v2's `maxm_` is still 30, v2 being frozen
  (`test_audit_2026_12_10_kpm_session.py`).
- **Every site is built with `ConserveQNs=false` by default**
  (`mpscpp3/get_sites.h`), and `Chain`'s DMRG starting state is an actual
  `randomMPS(sites_,maxm_)`, not a plain product state (`chain_session.h`'s
  `default_mps()`). This is not cosmetic: v2's own plain `MPS(sites_)` (no
  `InitState`) ends up, in practice, performing an unconstrained search of
  the full Hilbert space rather than one pinned to a single total-Sz or
  particle-number sector, confirmed by cross-checking against the compiled
  v2 extension with a symmetry-breaking field term, where v2 correctly finds
  a fully-polarized ground state. ITensor v3 is stricter about
  QN-conserving tensors needing a well-defined flux from the start, and a
  naive port (QN on, product-state start) gets DMRG permanently stuck at
  that starting product state's energy (DMRG trapped at an exact
  eigenstate, reproducible even with a large noise term) instead of raising
  an error. Turning QN off and starting from an actual random MPS reproduces
  v2's real behavior at the cost of the QN block-sparsity speedup for
  `itensor_version=3`: a genuine performance and memory tradeoff of this
  backend, not a bug to "fix" later. Note the "permanently stuck"
  observation is specific to the all-first-basis-state product start it was
  measured with: that state (all spins up) is the unique state of its own
  Sz=N/2 sector, so no noise term can move it and its energy is the correct
  answer for that sector. It says nothing about QN mode from a non-trivial
  in-sector start, which is what the opt-in sector mode below actually does.
- **An Sz sector of electrons on spinless modes takes more noise.** There
  (`sector_spins_`, `Spinful_Fermionic_Chain` and
  `Mixed_Spin_Fermion_Chain`) every hopping skips a site, and only
  ITensor's noise term brings a charge that is missing on two neighboring
  bonds into the bonds. The default noise 1e-7 is of the order of the
  weights that `maxm` discards, so the charge was cut again: 12 orbitals at
  Nf=10, Sz=-6 and `maxm=40` stopped 7e-4 above the native chain, and 20
  orbitals at half filling and `maxm=80` 1.2e-4, also after 30 sweeps, with
  no warning. `open_spin_charges` puts at least 1e-4 in the first half of
  the sweeps of a fresh ground state and of the excited states. Do NOT drop
  it. The twin on `"python"` is `qndmrg.MIX_WEIGHT`
  (`test_interleaved_sz_sector.py::test_twelve_orbitals_agree_with_the_native_chain`).
- **Opt-in conserved-sector (QN) mode.**
  `Many_Body_Chain.set_conserved_sector(Nf=6)`/`(Sz=0)`/`(Nf=8,Sz=0)` (off
  by default, no-args clears it) confines the whole calculation to one
  quantum-number sector: `Chain::set_conserved_sector` rebuilds `sites_`
  via `SpinX(site_types,conserved)` with QN-carrying indices and drops
  everything built on the old site set. The same public API (including
  `promote_to_dense`/`promote_mps`) is also implemented by
  `itensor_version="python"`, by a different mechanism (dense storage with
  a charge grading on the site indices plus a charge penalty on the
  variational solves, see `pyitensor/sector.py`'s module docstring and the
  pure-Python-backend section of `docs/development.md`), and by
  `mode="ED"` by a third (`edtk/edchain.py`: a conserved charge is diagonal
  in the ED product basis, so a sector is a set of basis states and every
  assembled operator is restricted to that submatrix; `promote_to_dense`/
  `promote_mps` are deliberately not part of it, since an ED re-solve is
  cheap). Everything below is v3-specific. It pays off with size, and only
  with size: measured through the Python API on Heisenberg chains, sector
  against dense is 0.6x (n=20, maxm=60), 2.0x (n=40, maxm=100), 4.2x (n=60,
  maxm=200), since block sparsity scales and its per-block bookkeeping does
  not. Do not quote a single speedup number. Three ITensor behaviors shape
  the implementation, each confirmed directly and none of them a clean
  failure:
  - `randomMPS(SiteSet)` refuses to guess a sector under QNs and
    `randomMPS(InitState,m>1)` does not exist here (`mps.cc`), so the start
    state is a normalized `sum()` of random in-sector product states
    (`sector_mps`), with the per-site assignment coming from an exact DP
    over reachable partial charges (`sector_state_plan`; greedy dead-ends
    on a Hubbard chain at fixed `Nf` and `Sz`). The draws are seeded by a
    base that is new for every session of the process
    (`sector_seed_base_`), so new chains no longer share one start, and
    the product states enter with random coefficients (an equal-weight sum
    can be an exact eigenstate a sweep never leaves). Half of the product
    states permute the plan and half are drawn from the sector, stratified
    by the charges the sites carry and the sector does not fix
    (`sector_state_arrangements`, `sector_uniform_arrangements`), as on
    `"python"`; at most 48 distinct ones. A fresh sector solve in
    `gs_energy` runs at the full `maxm` from its first sweep, without the
    bond-dimension ramp, as `excited_states` always did. No local solve
    leaves a charge H conserves and the sector does not fix, and
    ITensor's noise term is made of H, so the first sweeps decide the
    value of such a charge. The permutations alone never reach a singly
    occupied site at even Nf on native spinful sites (a Hubbard chain in
    a field at n=4, Nf=4 stayed 0.02 to 0.75 above sector ED, no
    warning). The mixed start under the ramp stopped the uncoupled
    surrogate dimer of `test_ysr_parity.py` at 2Sz=0 in a wrong S^z
    split, 3.4e-3 or 0.235 above ED with no warning, in 5 of 8 starts,
    and in 0 of 18 at full `maxm`. Do NOT drop either half of the start,
    and do NOT put a fresh sector solve back on the ramp. Measured and
    not kept: two solves keeping the lower energy (passed the dimer in
    16 of 16 draws, through the permutation start at least where the
    mixed start alone fails, at about twice the cost by construction,
    not timed cleanly), a ramp from the
    bond dimension of the start (dimer 2 of 10 wrong), a full start
    under the ramp (4 of 10), noise held over the ramp (4 of 10), and a
    random part in the first local tensors as `"python"`'s
    `_noisy_start` (nothing measurable). Still open
    (`tests/test_sector_start.py`, xfail): at n=6, Nf=5, U=2, B=1,
    2Sz=-5 and 2Sz=-3 are 3.3e-4 apart, and 8 of 26 draws were more
    than 2e-5 off after 20 sweeps, each with a convergence warning.
    Neither the start nor the full `maxm` is a guarantee: with onsite
    terms only, 17 of 200 draws ended in a wrong block, silently. So the
    Python layer compares the solve, warm or cold, with the lowest
    product state of the sector, and sweeps again from it when the solve
    is above (`groundstate.check_product_bound`,
    `.claude/rules/session.md`, `test_audit_2026_12_23_sector12.py`).
  - Building a non-QN-definite operator (`Sx` on Sz-conserving sites)
    fails inside `ITensor::set`, and AutoMPO fails on a
    flux-violating term even when its coefficient cancels exactly ("Index
    does not contain given QN block"), which is why the
    `Sx*Sx+Sy*Sy+Sz*Sz` Heisenberg Hamiltonian needs `mo_terms.h`'s
    `expand_xy_terms`+`combine_terms` normalization here rather than being
    left to AutoMPO, and why `op_charge()` infers an operator's charge from
    its dense matrix elements instead of building it on QN indices. Every
    terms-to-MPO path routes through `mpo_from_terms`/`ampo_from_terms` so
    the check covers `vev`/correlators/KPM vertices too; both are
    pass-through when no sector is set, keeping the default path
    byte-identical.
  - An error of ITensor is a `RuntimeError` since 2026-12-25 (see
    `itensor_error.h` below); `chain_session.h` and `get_sites.h` throw
    `std::invalid_argument`/`std::runtime_error` of their own before it.
  Python side: the sector lives on the chain, is re-applied wherever a
  session is rebuilt (`sites.py::initialize`, `__deepcopy__`), is part of
  `groundstate.py`'s send-cache key, and `mode.py` raises on DMRG with
  `itensor_version=2` or `"julia_live"`, the two backends with no quantum
  numbers, rather than letting one of them answer with the global ground
  state; falling back to ED (missing extension, short chain) is correct,
  since ED restricts to the sector itself. `tests/test_sector_conservation.py`
  cross-checks every sector against ED restricted to that sector. Note the
  reference must restrict (the charge operator is diagonal in the ED basis,
  so a sector is a submatrix), not filter full-spectrum eigenvectors by
  <N>: sector-degenerate eigenvalues come back as arbitrary superpositions.
- **`applyMPO()` does not restore the standard unprimed physical index** the
  way v2's `exactApplyMPO`/`fitApplyMPO` implicitly did. It just contracts
  whichever leg of the MPO happens to match the input MPS's own (possibly
  already-primed) physical index, so the next `sum()` of two
  independently-produced results can hit a hard
  `ITensor::operator+=: different index structure` abort. Every MPO application in
  `mpscpp3/chain_session.h` goes through a private `apply_mpo()` wrapper
  that always calls `.noPrime("Site")` on the result before returning,
  restoring that invariant globally instead of patching individual call
  sites. Likewise, `nmultMPO(A,B)` (used to build `H*H` for
  `custom_exp()`/`evoloperator()`) requires `nmultMPO(A,prime(B))` when `A`
  and `B` share the same physical indices (any two operators built on the
  same chain always do), where v2 tolerated the unprimed form directly, and
  the result's output leg then needs `.mapPrime(2,1)` to get back to the
  standard single-application convention before it can be summed against
  any other operator (see `mult_mpo()`'s comment, and ITensor v3's own
  `unittest/mpo_test.cc` "nmultMPO" section, which documents exactly this
  usage).
- **`Chain::bicstab` takes the sketch by default** (`bicstab_sketch`,
  2026-12-17, the author's pick; `docs/development.md` 4.17). Under
  `compress_method="deterministic"` it **applies and sums exactly** without
  a conserved sector (2026-11-21, the author's pick): `exact_apply_truncated` and
  `exact_sum_truncated` form the product or the direct sum with nothing
  truncated (`exact_apply_mpo`, `exact_sum_right_canonical`) and truncate
  once by `position(N,args)`, as `"python"`'s `_bicstab` does. The
  density-matrix `applyMPO` and the pairwise `sum()` have a floor of order
  1e-8 ||A|| ||x||, so next to a level the old recurrence stopped at 0.62
  where this one converges (`test_v3_bicgstab_recurrence_converges_next_to_a_level`).
  The exact helpers are dense only, so a sector keeps the old body,
  `bicstab_truncating`. Where `maxm` limits the solve it costs 2 to 4
  times more and diverges in the same cases as the old one, so the
  divergence under truncation is not from the route of the apply; going
  back to the old routes only brings the floor back.
  `cvm_dynamical_correlator` (v3 `submode="CVM"` with
  `cvm_solver="cg"`, no longer the default since 2026-12-23) takes the same
  recurrence.
- **`applyExp` has an absolute error goal**, so a METTS sample is evolved
  at unit norm under H minus the energy of the state
  (`Chain::metts_tdvp_step`). Do NOT give it H with a large constant
  (`test_audit_2026_12_23_pytdvp.py::test_metts_average_does_not_see_a_constant`,
  `.claude/rules/thermal.md`). The energy is a number in the local product
  (`fastlocal::tdvp`), not a second MPO.
- **A new `dmrg()` or `tdvp()` on the Hamiltonian goes through
  `fastlocal::dmrg` or `fastlocal::tdvp`.** The second returns no energy
  (`ComputeEnergy=false`). Do NOT loosen `IDENTITY_TOL` (1e-13): a channel
  read as the identity is dropped from the products
  (`test_v3_local_product.py`).
- **The factors of a term are sorted by site before terms are collected**
  (`mo_terms.h`'s `sort_by_site`, v3 only), with the fermionic sign, so
  that Sy_j Sx_i and Sx_i Sy_j are one term and what breaks the charge of a
  sector cancels; the same rule is in `pyitensor/sector.py`
  (`test_audit_2026_12_23_models.py::test_dzyaloshinskii_moriya_term_in_a_sector`).
- **A recursion of sketched operations carries one generator.**
  `apply_mpo`, `sum_mps_weighted`, `mult_mpo` and the companions of
  `global_subspace_expand` draw from `sketch_stream_` between
  `begin_sketch_stream()` and `end_sketch_stream()` (`sketch_rng`), and
  from a generator of seed 0 of their own outside; `exponential_apply`,
  `quench`, `evolve_and_measure` and the two `TDVP_GSE` evolutions open
  it with `SketchStream`. Every MPO product takes the sketch
  (`SKETCH_PRODUCT_BOND` = 1). The rule and the numbers are in
  `.claude/rules/pyitensor.md` (`test_audit_2026_12_18b_sketch.py`).
- **A state of another site set never aborts.** A state
  whose site indices are not those of the operator it meets (another
  chain, a deepcopy, another sector, the same sector set again) aborted
  the process inside ITensor (`findIndex`, applyMPO's `Error()`). The
  session methods that take a ket check it first with `require_sites`
  (against `sites_`, or against the MPO they are given) and throw
  `std::invalid_argument`: `vev`, `apply_operator`, `apply_pure_operator`,
  `overlap_aMb` and `overlap_aMb_operator` (ket only), `exponential_apply`,
  `residual_norm`, `set_wavefunction`, `tdvp_step`, `tdvp_cbe_step`,
  `tdvp_arnoldi_step`, `evolve_taylor_step` and every
  `evolve_and_measure*`. The check refuses only states that share no
  site index with the operator, which abort today. `overlap_mps` checks
  the two states against each other (`same_qn_blocks`): `innerC`
  replaces the site indices of the bra by those of the ket, checking only
  dimensions, and a QN state against a dense one crashed the process
  there (2026-12-19). A new method that takes a ket calls
  `require_sites`. `"python"` raises the same message from
  `_check_wf_sites`. Since 2026-12-19 these are backstops: the Python
  layer converts a state of another session or storage before it reaches
  the session (`mpsinterop.py`, `session.md`), and v3 has the pieces it
  uses, `mps_site_set`, `relabel_sector_mps`, `mps_from_graded_arrays`
  (QN tensors from graded arrays with one witness per bond state, links
  as `MPS::init_tensors` makes them, refactored by one sweep so their
  arrows match every other state, which `sum` needs),
  `mps_from_site_arrays(dense=True)` and the module functions
  `mps_site_arrays` and `mps_has_qns` (2026-12-10 audit,
  `test_audit_2026_12_10_low.py::test_a_state_of_another_site_set_is_converted_or_refused`,
  `tests/test_mps_interop.py`). `set_hamiltonian_mpo` refuses an MPO of
  other sites in the same way
  (`test_audit_2026_12_23_metts9.py::test_v3_session_refuses_an_mpo_of_other_sites`),
  and the Python layer moves the MPO to the session first
  (`groundstate.own_hamiltonian`).
- **Plain `inner()` throws on complex MPS/MPO** ("Cannot use inner(...) with
  complex MPS/MPO, use innerC(...) instead"), unlike v2's `overlap()` (which
  just silently returns the real part regardless). Since `MOTerm::coef` is
  always `Cplx`, any MPO/MPS built from Python-supplied terms is
  complex-typed even when every coefficient's imaginary part is exactly 0;
  confirmed directly, the KPM dynamical correlator path aborted here in
  `same_mps()` until every "Re[<x|y>]" use in `chain_session.h` was changed
  to `innerC(...).real()`.
- **Real-time MPS evolution defaults to TDVP.** `mpscpp3/TDVP/` (vendored
  from ITensor's own TDVP repo, see its `README.md`) provides a proper
  two-site TDVP integrator, wired into `chain_session.h` as
  `Chain::quench_tdvp()`/`Chain::evolve_and_measure_tdvp()` (via the private
  `tdvp_step()` helper) alongside the pre-existing `Chain::quench()`/
  `Chain::evolve_and_measure()`, which apply a hand-rolled 2nd-order Taylor
  expansion of `exp(-i dt H)` as an MPO (`evoloperator()`) instead.
  `Many_Body_Chain.tevol_method` (`manybodychain.py`, default `"TDVP"`)
  picks between them in `timedependent.py`'s `evolution_dmrg_DC()`/
  `evolve_and_measure_dmrg()`; every one of those dispatches tests
  `itensor_version in (3,"python")`, so `"TDVP"` applies on the C++ side
  only at `itensor_version==3` (mpscpp2 has no `TDVP/` and no `_tdvp`
  methods at all), and any other combination silently falls back to the
  MPO-Taylor path, which remains the only option for `itensor_version=2`.
  `Chain::tdvp_step` takes `DoNormalize` from the step (`dt.imag()==0.0`),
  not hardcoded: forcing unit norm after a COMPLEX-time step deletes exactly
  the decay `tdz.py`'s `submode="TDZ"` contour is built on, which is what
  made v3's TDZ return too much spectral weight (the 2026-09 audit measured
  36% too much, 0.340676 against an exact 0.25, finding #7; the post-fix
  0.249473 re-measures, the "before" figure does not now that the extension
  has been rebuilt). The rule is right for a Hermitian H only: a
  real-dt step under a non-Hermitian H changes the norm by physics, so
  `tdvp_step` takes `normalize=` (-1 the rule above, the default; 0
  never; 1 always), and the biorthogonal evolution
  (`biorthogonalevolution.py`) passes 0, since its certificate needs the
  norms (`test_biorthogonal_evolution.py`). `tdvp_arnoldi_step`, which it
  takes for a non-Hermitian H outside a sector, never normalizes. The
  default `"TDVP"` is the two-site algorithm (`NumCenter=2`), which grows
  bond dimension via SVD like two-site DMRG; one-site TDVP runs after a
  global subspace expansion (`TDVP_GSE`, CLIK-MPS, the METTS expansion).
- **The global subspace expansion is dmrgpy's own** (`gse_add_basis` and
  `gse_bond_step` in `chain_session.h`, since 2026-12-10): a copy of
  `TDVP/basisextension.h`'s `addBasis()` with a noise floor against
  the unprojected norm, a second projection and a
  certificate, the same construction as `pyitensor/gse.py`. The vendored
  file stays unmodified and `addBasis()` is no longer called; its
  rounding-noise directions changed the state near an eigenstate. The
  rule and the numbers are in `.claude/rules/dynamics.md`
  (`test_audit_2026_12_10_gse.py`).
- **`evolve_and_measure_*` loops restore the input norm `norm0` after each
  step**, as every `quench_*` loop always did; v3's copy scales by
  `norm0/nrm` rather than calling `MPS::normalize()`, which fails below an
  absolute 1e-20 (2026-09-26 review); the helper is `restore_norm` in
  `cbe.h`, which leaves a zero state as it is.
- **On QN indices the expansion stops at a Krylov vector that is zero.** A
  zero state has no block, and the apply throws "IQTensor has no blocks". This
  is an eigenstate under H - <H>, or a hopping that goes one way. The bound is
  1e-15 of <H^2>, the rounding of the density matrix of the apply; at 1e-26 the
  call still threw. The test is
  in `gse_add_basis`, for every caller; do NOT move it into the evolution loops,
  since the split route and TDZ call the expansion themselves
  (`test_audit_2026_12_23_constant16.py::test_expansion_of_an_eigenstate_of_a_sector`,
  `::test_expansion_of_a_hopping_that_goes_one_way`).
- **`Chain::global_subspace_expand` never truncates the expanded state
  by a sweep.** The directions it adds carry zero weight in the state, so
  any SVD of it keeps the nonzero part of a bond and completes it by
  arbitrary vectors, not by the Krylov ones. A `Cutoff=0` sweep dropped
  them altogether next to a site pinned to one basis vector (2026-09-24
  third pass, finding 14); a sweep at `MaxDim=maxm`, `Cutoff=-1`,
  replaced them (2026-12-18b follow-up: v3 TD of an end orbital trapped
  at 8 sites). So `gse_add_basis` caps each enlarged bond at `maxm`
  inside the sweep, as `pyitensor/gse.py`'s `bond_maxdim`
  (`test_audit_2026_12_18b_start.py`, the two `maxm` tests).
- **The two-site `dmrg()` fails below 3 sites** (a `SIGABRT` before
  2026-12-25, "LocalOp is default constructed", an internal check in
  `itensor/mps/localop.h`), for any chain with fewer than 3 physical sites
  and independent of physics type. `mode.py` routes `itensor_version==3`
  with `self.ns<3` to ED for that reason; see CLAUDE.md's "Running /
  verifying changes".
- **The iDMRG and VUMPS helpers in `chain_session.h`** (`idmrg_*`, `ic_*`,
  `vx_*`, `vms_*`) are covered in `.claude/rules/infinite-chain.md`, which
  loads together with this file when `mpscpp3/chain_session.h` is edited.
  The public excitations of a v3 infinite chain run in Python on its
  exported state, not in `vumps_excitation_*`.
- **Static profiles and pairs on v3 go through one NumPy sweep**
  (`v3sweep.py`, reached from `correlator.sweep_vevs`, since 2026-12-06):
  the site arrays are read once with `mps_site_arrays` (after
  `promote_mps` in a sector), and the walk is that of
  `pyitensor/chain.py`'s `sweep_measure`, strings and signs included, by the
  same kernel (`sweep_values`) since 2026-12-23. It
  made `get_magnetization()` 34x and a row of `get_correlator` 16x faster
  at 100 sites, maxm=128, at rounding level (1e-15) against the per-term
  vev. The one-site matrices come from the pyitensor site types, whose
  storage is (in, out), so they are transposed; do NOT take them from a
  one-term v3 MPO, which was off by order one in the prototype. A site
  type outside `SERVED_CODES` (the parafermions) and a name the pyitensor
  site type lacks keep the per-term route
  (`tests/test_v3_sweep_vevs.py`). The export (`bindings.cc`'s
  `tensor_to_array`, behind `mps_site_arrays` and `mpo_site_arrays`) reads
  dense storage in one strided pass at the offsets `eltC()` computes, with
  the strides of the tensor's own IndexSet, so the arrays are the same to
  the bit; any other storage keeps the `eltC()` route. At 100 sites the
  export went from 0.157 s to 0.002 s (2026-12-06).
- **An error of ITensor is a `RuntimeError` on v3** since 2026-12-25.
  `itensor_error.h` takes the place of the vendored `util/error.h`, whose
  `Error()` calls `abort()` and ends Python with the session. It has to be the
  first ITensor include of `bindings.cc`. It is a backstop: dmrgpy's own C++
  does not call `Error()`, it throws `std::invalid_argument` for a wrong
  argument and `std::runtime_error` for a call out of order, with a message
  that names the input, and Python checks the public input first, so that every
  backend raises the same exception
  (`test_audit_2026_12_23_cpp10.py::test_idmrg_refuses_what_it_cannot_solve`).
  A method that a throw can leave half way drops its half made state, as
  `Chain::gs_energy` does
  (`test_audit_2026_12_25_v3.py::test_bad_bond_leaves_the_session_alive`). Four
  functions of the library (named in the header) still call `abort()`. v2 is
  unchanged.
- **The sum of two MPOs is an exact direct sum and one SVD truncation**
  (`Chain::sum_mpo`, `cbe::direct_sum_right_canonical`), after the norm of
  both operands is put on site 1. Do NOT go back to ITensor's `sum()`, whose
  squared weights lose the difference of two close operators
  (`.claude/rules/mps-algebra.md`). The shift of the scaled H of KPM and
  H - lambda*A of the generalized solvers go through it too, and so do omega + E0 - H
  of the CVM and H - E of `metts_expand`, since they can cancel a constant of H
  (`test_audit_2026_12_25_cppdelta.py::test_kpm_moments_next_to_a_constant`,
  `test_holes_2026_12_27_core.py::test_conjugate_gradient_next_to_a_large_constant`). In a conserved sector the direct sum is
  `sector_direct_sum`, and `sum()` stays only when the links of the two
  operands run in different directions.
  Both are cut at the larger of `maxm_` and `mpomaxm_`, never at `maxm_`
  alone, which cut the step operator of `tevol_method="MPO"`. v2 still cuts
  at `maxm_`, which is open.
- **A sum of states goes through `sum_states`.** In a conserved sector a
  zero state has tensors with no charge, and ITensor's `sum()` then stops
  the process ("div(T1) must equal div(T2)"). `sum_states` leaves such a
  state out (`state_vanishes`), and `bicstab_truncating` ends when a
  residual is exactly zero
  (`test_audit_2026_12_23_edge10.py::test_a_zero_state_in_a_sector`). It also
  brings the link arrows of the states to one direction (`arrows_differ`,
  `common_arrows`), since `sum()` stops the process on arrows that differ, as
  the energy truncation of KPM leaves them
  (`test_audit_2026_12_23_levels18.py::test_energy_truncation_of_kpm_in_a_sector`).
- **`cbe::mpo_is_hermitian` can read a Hermitian H with large couplings as
  non-Hermitian** at its tolerance of 1e-12: couplings multiplied by 1e3 at
  100 sites, and by 1e5 at 20 and 60 sites. The answer stays right and the
  steps are the slower Arnoldi ones. A constant of 1e4 does not do it. Open.
- **`correlation_matrix_sweep` builds its closing blocks once**, with the
  centre on site 1, since the sites right of the centre do not change
  during the sweep. A pair then costs one fold and one matrix product
  (`test_audit_2026_12_23_cpp10.py::test_correlation_matrix_of_free_fermions`,
  `test_v3_correlation_matrix_sweep.py`).
- **A sector where some sites carry none of its charges** (N_f alone on a
  chain with spins, `neutral_index` in `get_sites.h`) takes a noise of at
  least `groundstate.NEUTRAL_NOISE` = 1e-5. At the default 1e-7 the sweeps
  stopped 3.6e-4 above the ground state in 5 of 7 runs on 12 sites at
  `maxm=80`, silently
  (`test_mixed_nf_sector.py::test_both_backends_agree_at_a_larger_size`).
- **An excited solve of a sector starts slow on v3.** H may conserve a charge
  that the sector does not fix. With `dmrg_niter_` = 4 Davidson steps the first
  bonds settle for one value of it while the environments are still random, and
  no later sweep leaves it. `Chain::excited_start` makes the start orthogonal
  to the states found and takes four sweeps with one Davidson step. Do NOT
  raise the steps there (20 and 40 steps still missed levels), and keep the one
  extra solve that checks the order of the levels: without it 1 of 370 hard
  solves still missed one
  (`test_audit_2026_12_25_v3.py::test_levels_of_a_sector_with_one_more_charge`).

- The local solves of v3 DMRG have a preconditioner, the diagonal of H
  (`fastlocal::ground_state`). ITensor's `davidson()` has its own commented
  out, so a wide local spectrum (many bosons, a charge penalty, a large U) left
  15 sweeps up to a full gap above ED. The first sweep of a random start stays
  on `davidson()` (`PreconditionFrom`), and so does the slow start of
  `excited_start`: with the preconditioner there 7 of 290 starts of the
  Anderson chain left a frozen spin in the wrong charge, against 0 of 290
  without. A converged start takes one random vector, because it is what brings
  v3 out of an eigenstate with the wrong value of a conserved charge. An
  excited state takes 20 products with a stop of 1e-8 (`excited_niter_`,
  `excited_residual_`): with 5 the upper levels of Hubbard chains were up to
  5e-3 off (`test_audit_2026_12_25_v3solver.py`).
  Its sweeps end when two in a row change nothing and go on without noise when
  the last one still moved (`QuietStop`), as in `dmrg._PenalizedSchedule`.
  When the diagonal terms of H are far larger than the others, that diagonal is
  taken in turned link states (`turned_link`, the counterpart of
  `_LargeTermBases` of `pyitensor/dmrg.py`): a transverse field mixes values of
  Sz in the bond states, and P Sz^2 is then off the diagonal
  (`test_holes_2026_12_28_core.py::test_odd_spins_under_a_penalty_in_a_transverse_field`).
  A new solve that calls `fastlocal::dmrg` or `cbe::dmrg_cbe` passes `Turn`,
  and one of `pyitensor` runs inside `_stops_on_moving_terms` and hands
  `_bases_for(H)` to its sweeps
  (`test_holes_2026_12_28_core.py::test_other_solvers_of_odd_spins_under_a_penalty`).
