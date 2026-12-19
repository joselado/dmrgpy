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
   Changed by the author on 2026-12-19, after the build: the state is the
   warm start of the new backend's next solve, not its solved state, so
   that a comparison of two solvers on one chain stays honest without
   `restart()` (decision 12).
5. **Same site list required**; a state of another site list raises.
6. **Backends**: v3 and `"python"` in full, `julia_live` best effort, v2 a
   clear error.
7. **No process abort.**

Decisions taken here:

8. **The tolerance of decision 3 is `grading.LOSS_TOL` = 1e-6 of the norm
   squared, not the rounding of a norm.** This departs from the brief, on
   measurements. The rounding of a norm squared, 8 eps sqrt(L) (the
   estimate of MPSSum), was implemented first. It refused the main use
   case: a dense ground state solved at a bond dimension that truncates is
   out of its sector at the level of its truncation, since the dense SVD
   mixes the charges inside a degenerate group. Measured on D22, J1-J2
   chains, three solves each: 1e-28 to 2e-23 at 24 sites and maxm 8 or
   16, 1e-17 to 2e-13 at 40 sites and maxm 12, and at 60 sites and maxm 16
   4e-11 to 6e-11 on v3 and 8.8e-8 on `"python"`; `julia_live` at 24
   sites and maxm 16 up to 1.3e-8 in 10 solves, and the 6-site probe chain
   2.2e-14. These chains have a small field that lifts the spin
   multiplets. Without it, the plain Heisenberg chain at the default
   maxm 64 had 3e-12 to 1e-11 outside at 40 sites and 1.9e-9 to 3.2e-8 at
   100 sites (v3 and `"python"`, two solves each), and 7e-9 in energy at
   maxm 128, so a ground state at the default settings enters a sector
   with a margin of 30 at 100 sites. At maxm 12 it had 1.1e-5 to 1e-4 at
   40 sites and 8e-4 to 4.7e-3 at 100 sites: at a small bond dimension
   the variational state mixes the singlet with the triplets. Such a
   state raises, and `project=True` takes it; the projection lowers its
   energy (by 1.3e-6 of -44 at 100 sites and maxm 64). The import sweep
   is cut at the chain's cutoff, since the Schmidt vectors of the leak sit
   on every charge of a bond: kept all, they took the bonds of that state
   from 64 to 699 and the memory to 4 GB (now 66, 0.3 GB and 4 s). States a backend holds in a sector (a solve, an operator
   applied, a sum, TDVP steps, at a maxm that truncates) were at most
   1.2e-19 off it. 1e-6 is the bound the package already holds a state of
   a sector to (`Grading.grade`, `rebase_sector_mps`, the settle of a
   `"python"` sector solve), and a state of mixed charge is far above it
   (0.2 for a ground state plus S^x_0 of it). The weight is read
   directly, as the norm of the entries off the charge blocks of the last
   tensor, not as 1 - <in|in>, which is limited by the cancellation (1e-11
   where the weight is 1e-21). See pick 2.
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
12. **The backend switch** exports the stored state before the switch
    when it is current or pending, and after `initialize()` succeeded
    imports it (into the sector when one is set, projected, since it is
    only a start) and marks it with `mark_injected(..., reconverge=True,
    supplied=False)`, the mark of `set_initial_wf_guess()`. The next read
    sweeps from it on the new backend, with the new backend's sweep check,
    and SECTOR does not refuse it while it is pending. A state set with
    `set_gs()` before the switch is a start too; `set_gs()` after the
    switch reuses a state as it is. A target with no array bridge (v2, a
    fallback to ED) drops the state, with a warning. The first build took
    the carried state unswept (the mark of `set_gs()`); the author picked
    the warm start on 2026-12-19. Measured on D22 with the default 15
    sweeps at maxm 64, J1-J2 at 20 sites and a t-V chain with
    next-neighbor hopping at 16 sites (dense and Nf=8), v3 to `"python"`
    and back: the warm solve is within 1e-13 of the new backend's cold
    solve, and within its tolerance (7e-8) from the first sweep; the cold
    solve needs 4 to 5 sweeps dense and 1 to 2 in the sector.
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
- `entropy.py`: the bond entropies (the site and pair entropies go
  through `vev(wf=)`);
- `mpssum.py` (`mps_sum`), `mpsalgebratk/hadamard.py`;
- `statefile.save_state`: exports with the state's own backend;
- `manybodychain._switch_backend`;
- found later by reading: `evolve_and_measure(wf=)`, the biorthogonal
  evolution, `evolve_imaginary_time`, `get_correlation_matrix(wf=)` and
  the four-point tensor, the general KPM moments (`get_distribution(wf=)`),
  the `wf0=` of the ROOTN resolvent, `vev(wf=)` on `julia_live` and the
  algebra of a `julia_live` state.

The routes that only pass states the session produced itself (the
dynamical correlators, CVM, TDZ, the excited states) are not touched.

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
2. The bound on the weight outside a sector when a state is imported.
   Measured with no field at maxm 30, three solves each: the Heisenberg
   chain had up to 5.4e-9 outside at 24 sites and 2.6e-8 to 1.1e-7 at 40
   sites, the J1-J2 chain at J2=0.5 below 1e-22; at the default maxm 64,
   1e-11 at 40 sites and up to 3.2e-8 at 100 sites; at maxm 12, 1e-5 to
   5e-3.
   - `grading.LOSS_TOL` = 1e-6 of the norm squared, projected silently
     below it (implemented; accepts every dense solve measured at maxm 30
     and above, the closest 1.1e-7, and refuses maxm 12);
   - the same bound, with a warning naming the weight above the rounding of
     a norm, 8 eps sqrt(L) (a truncated dense solve would warn on every
     call that takes it);
   - the rounding of a norm, 8 eps sqrt(L), as the brief asked (refuses a
     dense ground state at 40 sites and maxm 12, 2e-13);
   - above 1e-6, project with a warning naming the weight instead of
     raising (a dense solve of a Heisenberg chain with no field at maxm
     12 has 1e-5 to 5e-3 outside, and would enter the sector with a
     warning instead of raising).
3. A backend switch to a target with no array bridge (v2, ED fallback):
   - drop the state with a warning (implemented, picked by the author on
     2026-12-19, with the warm start of decision 12 and picks 1 and 2 as
     built);
   - raise, so the switch does not happen.
