# Plan: package-wide improvements

This plan records the package-wide suggestions of the review of
2026-12-01. Two of them were done on that day: the capability table
in code with its conformance test, and the experimental mark for new
methods (`src/dmrgpy/capabilities.py`, `docs/development.md` 4.11). The other
ones are recorded here, so that they can be picked up later. Each item
says what is missing, what was measured, what to do, and what was not
verified.

All numbers below are from the tree of 2026-12-01 (`f74e7587`).

## The observation behind the items

The package has many rules and no machine that enforces them. The twelve
audit records hold 200 numbered findings. The count per hunt does not go
down: 21, 36, 16, 18, 18, 30, 7, 11, 17, 22. The last hunt found 22
findings over 158 commits. So the hunts measure how fast holes are
created, and not how many remain.

The kind of finding changed with time. In 2026-08 the findings are mostly
holes of the interface, a keyword that is ignored or a dispatch that falls
through. In 2026-11-21 they are in the methods added since the hunt
before (ESR-STM, the Krylov Kondo route, NRG, the non-Hermitian levels)
and in combinations of two features (METTS with a backend, a conserved
sector with the correlation matrix). Since 2026-08-01, 74 commit subjects
start with "Add" and 28 with "Fix".

This classification is from the titles of two records and from word
counts over the 200 titles. The findings were not read one by one.

## Items that enforce the rules by a machine

### 1. Run the tests on every push

The only CI is the build of the guide (`.github/workflows/guide.yml`).
The 254 test files run only when somebody starts them. The ED backend and
`itensor_version="python"` need no compiler, so a plain GitHub job can
run the suite on them with `pytest tests -k "not julia_live"`, restricted
to the tests that do not need the C++ extension.

Not verified: the wall time of the suite. It decides between one job and
two tiers (a fast subset on every push, the rest every night).

### 2. The cached failures

On 2026-12-01 the pytest cache of the main checkout listed 24 tests that
failed in their last run. Four of them passed on that day, when their
files were run for the experimental mark:
`test_kpm_energy_truncation.py::test_local_krylov_projection_is_stable_in_dK`
and the three of `test_ysr_chains_on_metal.py`. The other 20 were not
rerun, so some can be stale too. They are the first thing to rerun before
a test CI is switched on:

- `test_audit_2026_09_25_construction.py::test_mode_at_construction_keeps_the_session[Thermal_Spin_Chain]`
- `test_audit_2026_11_26_leads.py`: `test_ed_get_operator_refuses_an_unknown_type`, `test_lower_level_route_refuses_sites_next_to_a_pair[CVM]` and `[ROOTN]`
- `test_four_point_correlator_spinful_native.py::test_fold_is_the_default_for_native_spinful_python`
- `test_idmrg_window_fermionic.py::test_itensor_version3_matches_the_python_backend`
- `test_idmrg_window_v3.py`: `test_td_dynamical_correlator_public_api_refuses_v3`, `test_td_dynamical_correlator_v3_eshift_insensitive_to_evolution_maxdim`
- `test_infinite_chain.py::test_excitation_energies_rejects_entangled_ground_state`
- `test_infinite_chain_tools.py::test_overlap_distinct_states_below_one`
- `test_kondo_task_convergence.py::test_a_pole_with_no_residual_is_an_eigenvalue_of_the_larger_space`
- `test_kpm_energy_truncation.py::test_local_krylov_projection_is_stable_in_dK`
- `test_lindblad.py::test_stiff_lindbladian_takes_tdvp_substeps`
- `test_nh_excited_states_repair.py`: `test_generalized_recursive_states_are_eigenvectors`, `test_shift_invert_states_are_eigenvectors`
- `test_sector_conservation.py` and `test_sector_conservation_python.py`: `test_ed_and_other_backends_refuse_rather_than_answering_globally`
- `test_vumps.py`: `test_tfim_energy_improves_with_bond_dimension`, `test_tfim_matches_exact_free_fermion_energy[4]`
- `test_vumps_v3.py`: `test_gs_method_vumps_correlator_not_implemented`, `test_gs_method_vumps_vev_not_implemented`
- `test_ysr_chains_on_metal.py::test_two_baths_task_against_ed` with `[linear-3]`, `[linear-python]` and `[python]`

### 3. A random test against ED every night

Small random Hamiltonians (4 to 8 sites, random couplings, a random site
type, with and without a conserved sector), every public observable, each
backend against ED. This is one lens of a hole hunt that runs every
night. It finds the combinations of two features, which were a large part
of the hunt of 2026-11-21. No test uses `hypothesis` or another random
generator of models today.

It does not find a wrong prefactor in a method that has no independent
reference. For those the rule of two models and a second backend stays.
It needs item 1 to run on.

### 4. Release often, and run the examples before a release

The last tag is `v0.1.2` of 2026-09-06, and 444 commits came after it.
`pyproject.toml` says 0.1.3 since 2026-11-17, with no tag. So a pip user
has the numbers from before most fixes of `docs/numerical_changes.md`.

The 33 GitHub issues are almost all "how do I compute X", or an import
error. This is what the 336 example scripts answer, and nothing runs them
automatically. A smoke run of the examples (each script runs to the end
with a non-interactive matplotlib backend) belongs in the release steps.

## Items outside the present principles

### 5. Validation at the size the package exists for

Almost every test compares with ED, so it runs at ED sizes. By a rough
grep, 2 of the 254 test files loop over 40 sites or more. The three open
size bugs of `docs/audit_2026_11_15_hole_hunt.md` (between 56 and 80
sites at `maxm=128`) were found by a benchmark and not by a hunt.

Exact references exist at any size: free fermions, the XX chain, the
transverse-field Ising chain, the Bethe energy of the Heisenberg chain. A
weekly job on Triton at 100 sites and `maxm=128` against them, on every
backend, turns the size principle into a test.

### 6. Warning classes and a strict mode

The principles rely on warnings: a fallback warns, an uncertified result
warns, a solve that did not converge warns. In a Slurm array of 200 tasks
nobody reads stderr, so there the warning is silent in practice.

The library has 75 `warnings.warn` calls and 90 `print(` lines. The ED
fallback of `mode.py` is a print, so it cannot be caught or tested. Two
prints are debug leftovers (`algebra/inverse.py:16`,
`timedependent.py:889`). Before 2026-12-01 the package defined no warning
class; `ExperimentalWarning` is the first one.

What to do: one base class `DmrgpyWarning` with `ConvergenceWarning`,
`FallbackWarning` and `UncertifiedWarning`, every print that is a warning
moved to them, and a strict mode that turns them into exceptions. A job
script then needs one line,
`warnings.simplefilter("error", dmrgpy.ConvergenceWarning)`.

### 7. The provenance of a number

There is no `dmrgpy.__version__`. Random starts stay random, and a public
result changes at once with no keyword for the old numbers. So a number
in a paper has no record of the commit, the backend, `maxm` and the seed
that produced it.

What to do: `dmrgpy.__version__`, and one method of the chain that
returns a dict with the version, the commit when it is a checkout, the
backend and how it was built (`buildinfo.py`), the settings of
`sites.SETTINGS` and the seed. It is saved next to the data.

### 8. The horizon of the backends

The default backend is built on ITensor C++ v3. Upstream develops the
Julia version, and the C++ version is in maintenance. This statement is
from memory and was not verified on 2026-12-01.

In this package new algorithms land on `"python"` first, and `ROADMAP.md`
says that it overtook v3 on several workloads. Each feature is still
written two or three times: the `chain_session.h` headers and their
helpers are about 18k lines of C++, and `mpsjulialive/` has 6k lines of
Julia. The question is for a horizon of five years and does not change
the tiers of today: which backend is the reference implementation, and
when v2, which is frozen, gets a removal date. Not verified: the present
ratios of v3 against `"python"` in `benchmarks/output/results.json`.

### 9. People

All 1399 commits are by the author. The knowledge is in `CLAUDE.md` (881
lines), the rule files (2.7k lines) and the audit records (72k lines,
beside 75k lines of Python), and these are written for an agent. There is
no contributing guide, and `docs/development.md` has 8829 lines. A
student who wants to add a model has no entry point.

On the user side the guide has 17 topic pages and no reference list of
the 97 methods of `Many_Body_Chain`.

What to do: a short contributing page (how to add a model, a method, a
test, and which checks run), and a reference page of the public methods
generated from the docstrings and from the capability table.

### 10. A shorter `CLAUDE.md`

`CLAUDE.md` is read in full by every session. Many of its "do NOT" rules
already have a test that pins them. Such a rule can become one comment at
the code site that names the test, and one line in an index of findings
that is generated from the records (id, area, test). `CLAUDE.md` then
keeps the build, the architecture and the principles.

## Leads of the first conformance run

The first run of `tests/test_capability_conformance.py`, on 2026-12-01,
has probes for 42 of the 71 rows. It left six leads, counting the noise
of `submode="SECTOR"` on `julia_live` below. None is fixed. The
first three are recorded in the test itself.

- `submode="CVM"` on `julia_live` returns the spectrum with a random
  overall sign. On a 6-site XXZ chain, 3 runs of 6 gave minus the ED
  spectrum, right to 6e-9 in size, for `name=(Sz[0],Sz[0])` and for
  `name="ZZ"`. The cause is not diagnosed. One thing to check first: a
  second solve of the ground state from a new random start inside
  `cvm._cvm_sweep_params`, which would give a bra and a ket that differ
  by a sign (the comment in `cvm.dynamical_correlator_ddmrg` describes
  this trap for the variational route). The cell is an xfail that is not
  strict (`KNOWN_UNSTABLE`).

- `kpm_energy_truncate=True` at the default `kpm_scale` gives a spectrum
  2.8e-2 off ED, 12% of the peak, on a 6-site XXZ chain at `delta=0.2`,
  with no warning. v3 and `"python"` agree with each other to 1e-4, so
  the two backends share it. This is the open
  `docs/known_issue_kpm_energy_truncation_window.md`. The cell is a
  strict xfail (`KNOWN_DISAGREEMENTS`), and the option carries the
  experimental mark since that day.
- `submode="CVM_explicit"` on v3 failed in 3 runs of 59 on the same
  chain: BiCGSTAB diverged twice (relative residual 1e3 and 1e47, a
  `RuntimeError`) and one spectrum was 2.5e-4 off. At 6 sites `maxm=40`
  truncates nothing, so this is not the divergence under truncation that
  is already open. `"python"` passed 7 runs of 7. The cell was an xfail
  that is not strict (`KNOWN_UNSTABLE`). Since 2026-12-02 the cell is the
  direct solve of the resolvent and no BiCGSTAB runs there. On
  2026-12-10 it passed 2000 runs in one process on the workstation, 1000
  on Triton and 60 separate pytest processes on Triton, always 2.6e-9 or
  1.2e-9 off ED, so the entry was removed. The probe reaches only the
  cold start of one solve per frequency: its grid step 0.3 is above
  `delta=0.2`, so no warm start, and `(Sz0,Sz0)` is an adjoint pair.
- `timedependent.evolve_and_measure(sc, ...)` on a chain pinned to ED
  (`sc.mode="ED"`) with the default `mode=` raises
  `AttributeError: 'State' object has no attribute 'cpp_handle'`. The
  function reads its own `mode=` and never resolves the mode of the
  chain. With `mode="ED"` in the call it agrees with DMRG.
- `sc.trace(M)` and `sc.toMPO(M)` on an operator that is already an MPO
  raise `AttributeError: 'StaticOperator' object has no attribute
  'to_terms'`. `M.trace()` is the call that works.

On `julia_live` the cells are compared at ten times the tolerance of the
probe, since every solve there starts from a random MPS. With this, 39
of its 41 cells pass, and the other two are the unstable ones. The spread seen was up to 2.4e-6 on
the energy of a 4-site Bose-Hubbard chain (five runs). On
`submode="SECTOR"` four runs were 2.3e-6, 7.6e-6, 6.6e-5 and 1.3e-4 off
ED, where v3 and `"python"` stay below 1e-5, so that cell is in
`KNOWN_UNSTABLE` too.

A probe checks one instance of its row and not the whole row. The probe
of the higher sites runs a spin-1 chain and a Bose-Hubbard chain, and not
S=3/2 to 5/2 or the parafermions of the same row. The rows of the
complex-time evolution and of `submode="TDZ"` share one probe.

The 29 rows without a probe are listed in `NO_PROBE` of the test with
the reason. Most of them are the infinite chain (10 rows) and methods
that need their own small model (Kondo, ESR-STM, NRG, the Gaussian
states, the four-point correlator, the thermal purification).

## Order

Item 1 comes first, since items 3 and 5 need a place to run. Item 2 is
its precondition. Items 6 and 7 are small, about a day each, and they
protect every calculation that already runs. Item 5 is the one that finds
wrong numbers.
