# Exchangeable MPS across backends and storages

Plan, 2026-12-19. The aim, in the author's words: the `"python"` and v3
modes are compatible, so that a ground state from one is used in the other,
and states from v3, from `"python"`, from a sector or from dense storage
can be summed and compared, in memory.

## 1. What happens today

Probe on master (f32f1f00), 8-site Heisenberg chain, maxm 32:

```
v3 dot v3 other chain            -> 1.0000000000000004
v3 dot python                    -> TypeError, overlap(): incompatible function arguments
python dot v3                    -> AttributeError, '_dmrgcpp.MPS' object has no attribute 'A'
vev on python chain with v3 wf   -> AttributeError
python + v3                      -> AttributeError
v3 sector dot v3 dense           -> exit 139, segmentation fault in Chain::overlap_mps
```

Three facts decide the design.

- A state names its chain in `wf.MBO`, but the chain may have changed its
  session since (`setup_python()`, `set_conserved_sector()`), so the MBO
  says nothing about where the handle lives. What decides is the handle:
  its type (the pybind MPS of mpscpp3, `pyitensor.mpscontainer.MPS`, a
  Julia `jlmps`, the pybind MPS of mpscpp2) and its site indices.
- Two v3 sessions of the same model do not share index identities
  (`SpinX(site_types)` mints new ids). `v3 dot v3 other chain` works only
  because ITensor's `innerC` replaces the site indices of the bra by those
  of the ket, which checks the dimensions and nothing else. A spin-1/2
  chain and a spinless fermion chain of the same length contract there.
  The same replacement between a QN state and a dense one is the
  segmentation fault.
- The site arrays (`mps_site_arrays`, `mps_from_site_arrays`) are in the
  basis of the site types, which v3, `"python"` and `julia_live` share
  (`tests/test_state_file.py`). The exporter makes QN blocks dense on every
  backend, and the importers build dense links only.

## 2. Decisions

The seven decisions of the brief, from the package principles:

1. **Automatic and exact.** Every entry point that receives an MPS converts
   it when it is foreign (another backend, another session, another
   storage), with no warning. One helper on the chain returns an MPS native
   to it.
2. **A mixed operation goes to the common representation**: the sector when
   both operands are in the same sector, dense otherwise.
3. **Dense to sector** where the chain has a sector and the operation needs
   sector storage (set_gs, an initial guess, an explicit request, and every
   operator the chain builds, see decision 9): a sweep of block SVDs, with a
   refusal that names the weight outside the sector, and a keyword to
   project instead.
4. **A backend switch keeps the stored ground state**, converted exactly.
5. **Same site list required**; a state of another site list raises.
6. **Backends**: v3 and `"python"` in full, `julia_live` best effort, v2 a
   clear error.
7. **No process abort.**

Decisions taken here:

8. **The tolerance of decision 3 is the rounding of a norm squared**,
   `8 eps sqrt(L)` relative to <psi|psi>, the estimate MPSSum uses
   (`mps-algebra.md`). A weight below it changes no number computed from
   the state. The weight outside is read directly, as the norm of the
   entries off the charge blocks of the last tensor, not as 1 - <in|in>,
   which is limited by the cancellation. Measured on D22: dense ground
   states solved on v3 and `"python"` (J1-J2 Heisenberg at 8 to 40 sites,
   maxm 32 to 64, native Hubbard at 6 sites) have 1e-26 to 6e-21 of their
   weight outside their sector, far below the bound; 1 - <in|in> was up to
   1.7e-11 for the same states.
9. **An operator of a sector chain is built on its sector sites**, so every
   entry point that applies one (vev, aMb, applyoperator, `A*wf`, the
   static correlators, the entropies) takes the state in the sector, by the
   import of decision 3. A state with weight outside the sector raises
   there, naming the weight (pick 1 below).
10. **Storage is read off the handle.** A foreign state is in a sector when
    its site indices carry charges (QN indices on v3 and `julia_live`,
    graded indices on `"python"`). "The same sector" is then decided by the
    data: the state is graded with the charges of the chain, and it is in
    the sector when the weight outside is below the bound of decision 8;
    otherwise the operation goes dense. The target value a source chain had
    is not trusted, since the chain may have changed it.
11. **The routes.** A native state (this session's current site set) is
    returned as it is, at no cost. A state of another v3 session goes by
    ITensor's `replaceSiteInds` (`promote_mps` for dense, a relabel of the
    QN blocks for the same sector). Everything else goes by the site
    arrays. Dense to sector runs `pyitensor.grading` in NumPy on both
    backends; v3 then imports the graded arrays with their link charges by
    a new `Chain::mps_from_graded_arrays`, which assembles QN tensors with
    no SVD and checks every element against its charge block.
12. **The backend switch** reads `pending`, `current` and `supplied` and
    exports the state before the switch, as `promote_to_dense` does, and
    after `initialize()` succeeded imports it (into the sector when one is
    set) and marks it with `mark_injected(..., supplied=supplied)`. The next
    read takes it unswept with e0 = <wf|H|wf> on the new backend, and a
    solved state stays "not supplied", so SECTOR does not refuse it. Its
    certificate is gone (a set state has none). A target with no array
    bridge (v2, a fallback to ED) drops the state, with a warning.
13. **v2**: a v2 state meeting another backend or session, and any foreign
    state meeting a v2 chain, raises `NotImplementedError` naming the
    array bridge. A state with no chain (`MBO=None`) raises ValueError,
    since there is no site list to check.
14. **`load_state` on a sector chain** returns the dense state on the
    chain's dense sites instead of refusing; `set_gs` then imports it into
    the sector.
15. **Backstops stay.** `require_sites`, `_check_wf_sites` and a new guard
    in `Chain::overlap_mps` (QN against dense, or other dimensions, throws
    `std::invalid_argument`) keep a session call that bypasses the Python
    layer from aborting.

## 3. The entry points

From `grep -rn "\.cpp_handle\|\.jlmps"` in the Python layer, the hand-offs of
a caller's state:

- `mpsalgebra`: `overlap`, `overlap_aMb`, `summps`, `applyoperator`,
  `applyinverse`, `exponential`, `scale_mps` (so `dot`, `aMb`, `+`, `-`,
  `A*wf` and `x*wf` of `mps.py`);
- `multioperatortk/staticoperator.py`: `A*wf` and `A.aMb(a,b)` with an MPO;
- `vev.py`: `multi_vev` (`vev(wf=)`), `energy_variance`, `power_vev`;
  `correlator.py`: the sweep of `get_correlator(wf=)`;
- `groundstate.py`: `mark_injected` (`set_gs`, `set_initial_wf`,
  `set_initial_wf_guess`), `set_gs`, `gs_energy(wf0=)`;
- `entropy.py`: the bond and site entropies; `densitymatrix.py`;
- `mpssum.py` (`mps_sum`), `mpsalgebratk/hadamard.py`;
- `statefile.save_state`: exports with the state's own backend;
- `manybodychain._switch_backend`.

The routes that only pass states the session produced itself (KPM, CVM,
TDZ, the excited states) are not touched.

## 4. The sector import

Given site arrays of a state (any backend, any storage) and a chain in a
sector Q:

1. Build a `"python"` MPS on a graded site set of the chain's site types
   and conserved names, centre on site 1.
2. Sweep right: split each centre tensor by the charge of its rows (left
   link label plus site charge) with `grading.block_svd`, nothing cut but
   exact zeros. Every bond state then has a definite left charge.
3. On the last site, read the weight of the entries whose charge is not Q.
   Above the bound of decision 8, raise naming it (or, with `project=True`,
   drop them and keep the norm of the rest). Then sweep back block by block
   to the centre.
4. `"python"`: the graded state is the native one. v3: the graded arrays and
   the left charge of every bond state go to `mps_from_graded_arrays`. For
   each bond state the Python side gives a witness (a, b), a state of the
   left link and a site state whose charges add up to it, so C++ computes
   the QN of every block with ITensor's own arithmetic and needs no names.
   The links follow `MPS::init_tensors` (right charge, arrow Out on the
   left tensor), elements are set only inside their block, and one sweep
   to site 1 lets ITensor refactor every link.

## 5. Order of the work

1. C++: graded import, dense import onto `dense_sites_` while a sector is
   set, a classifier of a handle against the session, module-level export,
   the relabel of a QN state of another session, the guard in
   `overlap_mps`. Rebuild.
2. `"python"`: the same session functions.
3. `src/dmrgpy/mpsinterop.py`: classify, convert, the common representation,
   the sector import.
4. The entry points of section 3, then the backend switch.
5. `tests/test_mps_interop.py`, the tests of the touched files.
6. Capability row, user guide, `docs/development.md`, rule files,
   `docs/numerical_changes.md` for what no longer raises.

## 6. Picks for the author

1. A state with weight outside the sector, on a sector chain, in vev, aMb
   or `A*wf`:
   - raise naming the weight, and point to `import_mps(wf, project=True)`
     or `promote_to_dense()` (implemented);
   - measure it on a dense clone of the chain, which costs a second session.
2. The bound on the weight outside a sector when a state is imported:
   - `8 eps sqrt(L)` of the norm squared, the rounding of a norm
     (implemented);
   - `grading.LOSS_TOL` = 1e-6, the bound of a solved sector state, which
     accepts a dense state with a visible leak.
3. A backend switch to a target with no array bridge (v2, ED fallback):
   - drop the state with a warning (implemented);
   - raise, so the switch does not happen.
