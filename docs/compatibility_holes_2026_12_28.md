# Compatibility holes, the night of 2026-12-28

This is the third night of the search of `docs/compatibility_holes_2026_12_26.md`.
A compatibility hole is a combination of a calculation with a backend, a mode, a
temperature, a conserved sector or a site type that raises, is ignored or gives a
wrong number, although the pieces for it exist. Every call that changed is in
`docs/numerical_changes.md`, and the tests are in `tests/test_holes_2026_12_28_*.py`.

## How it was done

Seven agents took one part of the code each: ground and excited states, dynamical
correlators, time evolution and thermal states, infinite chains, impurities, static
observables on every kind of chain, and `julia_live`. Each one wrote the code and its
tests on a branch of its own. A second agent read each branch again and compared it with
references of its own. A sweep called every public method on ED, v3 and `"python"`, on
non-Hermitian chains in a sector, on chains in a sector and with complex couplings.
The full suite was not run, only the tests of the parts that changed.

The sweep ran on master and on the joined tree (184b738c, before the certificate of a
large penalty and the check of `nsweeps`). Of its lines, 67 that raised or disagreed on
master are gone, and no new disagreement with ED appeared. The 20 new lines are thermal
spectra and one spectral function of non-Hermitian chains that reach the time limit of the
sweep, where master raised at once, and `get_heff` with dependent operators, which every
solver refuses now.

## What was filled

| Part | Now runs | Reference |
|---|---|---|
| Non-Hermitian spectra | `get_spectral_function`, `get_spin_spectral_function` and `get_dynamical_correlator` with the default keywords, which take the resolvent and warn; KPM without `E_max=` | dense Lehmann sums, ED at 10 sites |
| Kondo spectra | `get_kondo_spectrum` in a sector of fixed Sz, at every order | the weighted sum over the sectors is the thermal spectrum |
| Ground and excited states | `dmrg_method="CBE"` for excited and non-Hermitian solves (two-site DMRG, with a warning), non-Hermitian levels of a space of a few states | ED |
| Time evolution | METTS on chains of fermions, bosons and clocks with the default basis, a list of operators in the biorthogonal evolution, the final state of `evolve_and_measure` on ED | ED, dense matrices |
| Infinite chains | `get_site_entropy`, `get_pair_entropy`, `get_mutual_information`, `get_string_correlator`; the readers of a cell with sites of different kinds; VUMPS on a cell shorter than the period of the state | free fermions, the AKLT chain |
| Impurities | transverse anisotropy (`E=`) and Dzyaloshinskii-Moriya coupling (`DM=`) in the builders of `ysr`, the spin spectrum on a superconductor at T > 0, the thermodynamics at any T, the Kondo cloud and the screening at a temperature | dense matrices, free fermions |
| Every kind of chain | the spin, density and pairing readers, `get_rdm` of a list of sites, the entropies at T > 0, states read across sectors, random product states | dense matrices of 13 kinds of chain |
| `julia_live` | `info=True` in `evolve_and_measure`, a non-Hermitian H at T > 0 in both evolutions, TEBD beyond first neighbors (TDVP, with a warning) | ED |

## Wrong numbers that were found on the way

These calls gave a number with no warning, and the number was wrong.

- Solves under a large penalty P(Q-q)^2, or a very large U. The sweeps mixed in the
  states of the bonds. At P of 1e5 to 1e6 the lowest level of a non-Hermitian chain was 0.9
  to 5.6 off, and `gs_energy_generalized` was 0.45 off on v3 and 6 on `"python"`.
  `get_excited` on v3 was 1e-2 off, and `get_nh_levels` as much at P = 1e3 already.
- An H given by `toMPO()` in a conserved sector: up to 1.3 above the ground state.
- `get_kondo_spectrum` and `get_esr_spectrum` of a non-Hermitian H on ED read one triangle
  of H. They raise now.
- `submode="EX"` left out states that matter: 14 percent of the peak for a Hubbard chain at
  T = 0.1, and half of the peak with a loss. It warns now and names `nex`.
- `get_heff` with operators that the levels cannot tell apart. ED refused them, and DMRG
  returned random couplings, 65, 21231 or -848 for the same call.
- `evolve_and_measure`, `evolution_ABA`, `exponential` and `evolve_WF` under a loss: the
  norm falls and the truncation error grows. An average of four bosons was 0.57 off.
- `get_impurity_thermodynamics` and `get_spin_spectrum` answered for the old H after
  `set_hamiltonian()`. The specific heat of a broad level above 0.3 D was 0.043 off with an
  estimate of 0.006.
- `summps` of two close states of an infinite chain: 2e-6 off in an average.
  `apply_operator` kept one of two ordered states.
- On `julia_live`, `get_charge_gap()` after `set_gs()` gave -0.7227 for 1.0127, and a loss
  of 0.01 on one site of 100 in a sector was taken as Hermitian. `nsweeps=0` gave E = 0.

## What the reviews found

These errors were in the new code of the night, or in old code next to it. They are
repaired, each with a test.

- `gs_energy()` on v3 with the penalty written in `Cdag*C` and not in `N`: 0.2 to 0.7 off
  for six fermions at P = 1e6.
- A penalty that is not diagonal, P(Sx_tot-m)^2, is 0.6 to 3 off on v3 at P = 1e6, also
  before the night. It is not repaired, but it warns now.
- `get_excited(n=3)` of the same H times 1e4: rounding made the small matrix look
  non-Hermitian, and the levels were 2 to 3 hoppings off. For a non-Hermitian chain under
  P = 1e6 the sixth level came in place of the third.
- `get_nh_levels()` with a loss at P = 100: 2e-2 off in 1 of 6 chains on v3 and 2 of 7 on
  `"python"`.
- `get_spectral_function(kernel="jackson")` of a chain with a loss was 6.6 off for a peak
  of 0.378.
- `get_spin_spectrum` with a Dzyaloshinskii-Moriya coupling on one of two bonds had the
  wrong sign of a static value. With `E=Dz` and a spin 3/2 the Curie constant was zero.
- The error estimate of an evolution with a uniform loss was 1.6e-10 for an error of 0.04.
  Rounding mixes the sectors, and it is counted now.
- A metal on an infinite chain of one site tried longer and longer cells, up to 256 sites.
  `excitation_energies` replaced the stored ground state.
- The density matrix of a long block at T > 0 took 15 GB for nine spins (by its formula),
  and takes 0.28 GB.
- `random_product_state` of a `Spinon_Chain` had empty and double sites.
- METTS on bosons with more than 16 levels was refused.

The time evolution with a loss was made cheaper: the growth is counted in the sector of
the state. Twelve fermions with a uniform loss take 5.2 s, where one run takes 5.1 s and the
first version took 10.7 s.

## Left open

The list is in `.claude/rules/audits.md`.
