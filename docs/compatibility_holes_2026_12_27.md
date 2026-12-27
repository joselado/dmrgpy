# Compatibility holes, the night of 2026-12-27

This is the second night of the search of `docs/compatibility_holes_2026_12_26.md`.
A compatibility hole is a combination of a calculation with a backend, a mode, a
temperature, a conserved sector or a site type that raises, is ignored or gives a
wrong number, although the pieces for it exist. Bugs that were met on the way were
repaired too. Every call that changed is in `docs/numerical_changes.md`, and the
tests are in `tests/test_holes_2026_12_27_*.py`.

## How it was done

Eight agents took one part of the code each: ground states, non-Hermitian chains,
finite temperature, sectors, infinite chains, impurities, `julia_live` and real
time. Each one wrote the code and its tests on a branch of its own. A second agent
read every branch again and compared it with references of its own. The branches
were then joined, and the places where two of them met were checked by hand. The
full suite was not run, only the tests of the parts that changed.

## What was filled

| Part | Now runs | Reference |
|---|---|---|
| Sectors | every combination of the charges, with two new names: `Ps`, the parity of the spin steps, and `Nexc`, the number of excitations of spins and bosons; boson sites on `Mixed_Spin_Fermion_Chain`; products of many `Sx`; EX and KPM moments of a pair that changes the charge | dense blocks (137 random cases on v3), free fermions and BdG at 10 to 20 sites |
| T > 0 | the same submodes on ED and DMRG, METTS in a sector, `dex=` up to 512 states on ED, a chain of spinons | Lehmann sums, a dense Markov chain |
| Non-Hermitian at T > 0 | CVM, KPM, `get_gr`, `get_distribution`, `get_spectral_function`, quenches, `get_rdm(T=)` | dense matrices, free fermions at 10 and 12 sites |
| Infinite chains | the sum of ordered states (`summps`), couplings of any reach at T > 0 and in a quench, a non-Hermitian H, and the readers `get_structure_factor`, `get_rdm`, `get_counting_statistics`, `get_free_energy`, `set_filling`, `get_spectral_function` | free fermions, BdG |
| Real time | a Hamiltonian h(t) in `evolve_and_measure`, an estimate of the error of `dt` and `maxm`, a list of pairs and one `delta` per frequency in the correlators | an ODE solver, ED |
| Impurities | the leading logs on DMRG, Kondo and ESR spectra of spins with bosons, larger spins and a single-ion anisotropy on a metal, the spectrum of a spin, the thermodynamics and the anomalous spectrum of the chains of `ysr` | ED, one spin alone at a large `keep` |
| `julia_live` | the readers of an infinite chain, all the charges of the other backends, `CBE` in a sector, biorthogonal evolution, correlation matrices in one sweep | ED, `"python"` |

## Wrong numbers that were found on the way

These calls gave a number with no warning, and the number was wrong.

- `gs_energy()` on `"python"` cut couplings next to a large diagonal term out of
  the operator: 3.4e-4 off for eight spins under a penalty of 1e4. For two sites of
  very anharmonic bosons it gave 250 to 1000 for an energy close to zero.
- `get_excited()` on `"python"` under a large penalty: up to 2.8e-3 off at 1e6 and
  0.36 at 1e7. At a penalty of 4e3 one level was up to 1.6e-2 off, since the weight
  of the overlap with the lower states followed the penalty.
- `submode="CVM"` on v3 depended on a constant in H, 0.14 off at 1e7.
- `gs_energy_generalized()` with a non-Hermitian H that does not commute with A
  gave a higher level in 2 of 20 random chains on `"python"` and 1 of 12 on v3.
- The KPM of two different operators did not say when `maxm` cut the vectors.
- `get_charge_gap()` in a sector of `Nb` next to `Nf` dropped `Nb`.
- `get_spectral_function(T=)` and `get_spin_spectral_function(T=)` on DMRG had the
  line of the Jackson kernel, 0.38 of the peak from the Lorentzian of ED.
- The correlation entropies of a chain of spinons at T > 0 were taken in the space
  with empty and double sites.
- `gs_energy()` of a non-Hermitian infinite chain gave a real energy, -1.630 for
  -1.732-0.640i.
- A Lindblad evolution was 7e-4 off at a small `maxm`.
- Two spins on one metal in the NRG at `shared=0` had a false exchange, which took
  the Kondo peak away.
- On `julia_live` a long chain in a sector started from a domain wall: 120 sites at
  Sz = 0 ended at -38.0 for -52.99.

## What the reviews and the merge found

These errors were in the new code of the night, or in old code next to it. They are
repaired, each with a test.

- `evolve_imaginary_time` of a start in three neighboring charge sectors ended in
  the middle one with no warning, 0.951 for -0.494 on six fermions. The operator
  that holds the sectors was negative there.
- `gs_energy()` of a non-Hermitian infinite chain ended in the false vacuum in half
  of the calls: an Ising chain in the field $-10^{-3}+0.2i$ gave -1.0616-0.1931i
  for -1.0636+0.1931i. It compares twelve random starts now.
- `get_spectral_function(T=, submode="KPM")` of a non-Hermitian chain summed two
  densities of the complex plane taken at two points. It raises now. The parts of a
  spectral function with one `delta` per frequency were read with the array in the
  wrong order.
- On `julia_live` a sector of both parities (`Pf=1, Ps=0`) stayed in the block of one
  electron, -0.449 for -2.472 on three Hubbard sites.
- `evolution_DC` of a Hamiltonian given as an MPO raised, and the thermal average of
  a non-Hermitian chain of spinons too.
- A two-body loss is zero in a sector with one particle and acts on the particle that
  `C^dag` adds. The routes at T > 0, `get_gr` and two submodes on ED asked for a
  Hermitian H in the first sector only, and were wrong by the size of the curve. Most
  of this is older than the night.
- The impurity specific heat of a resonant level at `Lambda=2` was 0.33 off at the
  default reading temperature of the shells. It is within 0.02 now, and the states that
  `keep` cuts have a certificate for the specific heat too.
- The spin spectrum on two superconductors of different gaps had a continuum inside
  the gap of the lead of the spin. Such a chain raises now.
- The operator of `"python"` lost the fields of order 1 next to a penalty of 1e6 when
  no term moves anything between two sites, 0.58 off on eight spins.
- `gs_energy(reconverge=True)` with the filter on `julia_live` returned the energy of
  the state that was set before.
- `get_excited(n=4)` on `"python"` skipped a level under two penalties that share a
  spin, up to 0.36 off, in 6 of 40 solves of four models that show it. The states
  that pay nothing are joined only through states that pay, and a sweep of two sites
  does not cross between them. None is skipped now, and v3 skipped none in 150 solves.
- On `julia_live` a solve in a sector could end above the lowest product state, 0.09
  for nine fermions with weak hoppings. It is compared with that state now, as on the
  other backends.
- Imaginary time from a start with small weights in other sectors, such as a spin
  tilted by 0.01, left them out in silence. It warns now, and names the weight.
- METTS in a sector took an H that is Hermitian there and has a loss in the sector
  that a pair of operators reaches. It raises now.
- A drive h(t) with `tevol_method="MPO"` lost its warning of the norm, 9e-3 off at
  dt = 0.05.
- The search of `gs_energy_generalized` for a lower level followed the badly converged
  high Ritz values first, and missed the lowest one in 5 of 98 solves of one chain.
- `submode="TD"` with `mode="ED"` raised in a conserved sector.
- `applyinverse` by sweeps in a sector dropped a part of the operator that leaves the
  sector, when it was small.
- After `evolution_dmrg_DC` a v3 chain could not be copied.
- `get_spin_spectrum` at T = 0 kept every pole in memory, 2 GB at a quarter of the
  default `keep`. The poles are binned now.

## Checks of the new methods at temperatures and sizes of use

The specific heat and the spectra of the impurity were compared with the exact
resonant level, and chi'' of a level at T = 0.01 agrees within 7 percent of it from
`keep=600` on. At `keep=200` it is four times too large at small frequency, with a
warning that names the twists and not `keep`.

## Left open

The list is in `.claude/rules/audits.md`.
