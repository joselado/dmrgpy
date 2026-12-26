# Compatibility holes, the night of 2026-12-26

A compatibility hole is a combination of a calculation with a backend, a mode, a
temperature, a conserved sector or a site type that raised, was ignored or gave
a wrong number, although the pieces for it exist. In this night such holes were
searched and filled. Every call that changed is in `docs/numerical_changes.md`,
and the tests are in `tests/test_holes_2026_12_26_*.py`. This page says how the
search was done, what each part was checked against, and what is open.

## How it was done

A script went over chains of spins, spinless fermions, electrons on two sites
and on one, spins with electrons, bosons and parafermions. Each one was a plain
chain, a chain in a sector, at finite temperature, non-Hermitian or with complex
couplings. It called every public method on ED, v3 and `"python"`, and listed
the calls that only one of them answers and the numbers that differ.

Six agents took one part of the code each, and wrote the code and its tests. A
second agent read every part again and compared it with matrices of its own. The
full suite was not run, only the tests of the files that changed.

At the end the script ran on the code before the night and on the new one, for
nine kinds of chains, plain, in a sector and non-Hermitian. Apart from the
changes in the ledger, ED and `"python"` give the same numbers, and those of v3
moved by at most 8e-4 of the peak, as its random starts do. The exception is
`get_dos` of fermions and bosons, an average over random states, where two runs
of v3 on 4 or 5 sites differ by 10 to 20 percent, before and after.

## What was filled

| Part | Now runs | Reference |
|---|---|---|
| ED | the submodes of the correlators at T > 0, moments and distributions at T > 0, `dex=` on every submode but SECTOR, operators and H given by `toMPO()`, `CVM_explicit`, `maxent` | Lehmann sums, about 330 random cases |
| Sectors | the fermion parity `Pf` of a chain with pairing, alone or with `Sz`, and the clock charge `T` of parafermions, on v3, `"python"` and ED | dense matrices restricted to the sector, BdG at 60 sites (2e-10) |
| `julia_live` | thermal averages and correlators, `get_dos`, `get_nh_levels`, `get_gr`, the resolvent sweeps, evolution in a sector | ED and `"python"` |
| Infinite chains | terms on any number of sites, every reader on VUMPS and iDMRG for any cell, correlators and correlation length at T > 0, overlap of two backends | free fermions, BdG (2e-6), rings on ED |
| Open and non-Hermitian | two-time correlators of a Lindblad chain, a thermal start, steady states in a sector, thermal averages, imaginary time and generalized eigenvalues of a non-Hermitian H on both solvers | dense Lindbladians and matrices |
| Impurities | NRG and TASK spectra of larger spins, of an Anderson level and of several leads on a superconductor, the dI/dV of a warm sample on DMRG, the Kondo cloud of a local moment | ED, NRG against TASK, free fermions |
| Real time | `TDVP_GSE` and `TDVP_CBE` of an electron on an empty chain | the exact evolution of one particle |
| Operators | products of `toMPO()` whose factors change the charge, in a sector | ED in the sector |

## Wrong numbers that were found on the way

These calls gave a number before, with no warning, and the number was wrong.

- `get_distribution(A=, B=)` at T > 0 on DMRG gave 0.604 for an exact 0.25.
- `submode="maxent"` on ED counted the energies from the wrong level, 0.432 for
  0.248.
- `get_spectral_function()` with pairing in a Zeeman field shifted the curves of
  the two spins by +0.3 and -0.3, since the chain has no particle number.
- `gs_energy()` on `julia_live` ended up to 4.6e-3 too high, with too few local
  steps.
- An electron on an empty chain of 8 sites never arrived at the other end with
  `TDVP_GSE` and `TDVP_CBE`, and with the default method at `cutoff=0` on
  `"python"`.
- `evolve_imaginary_time(mode="ED")` of a non-Hermitian H was 0.08 off in <Sz>
  at long times.
- A thermal average on DMRG in a sector did not warn when `maxm` was too small.
- `get_kondo_spectrum(submode="TASK")` at T > 0 missed an occupied state that the
  spin under the tip does not reach, 5 percent of the peak off ED for an Ising
  coupling to the neighbour.
- `get_correlation_length(T=)` of an infinite chain at high T could be zero for a
  finite one, for example 0.228 sites for an Ising chain in a field at T = 20.
- `gs_energy_generalized()` with a non-Hermitian H on 2 sites of v3 left the
  averages of the ground state of H, 0.401 for 0.581.
- The steady state of a Lindblad chain in a sector of Nf, when Sz is conserved
  too, depended on the random start on DMRG (0, 0.57 or 1 for the density of one
  spin). It warns now, as on ED.

Two changes of the night broke calls that worked. The new parity sectors took the
noise floor of v3 away on a Kondo chain at fixed Nf, and 12 sites ended 3.6e-4
too high. The tests that were there before found it. The new blocks of the
infinite chains refused a thermal state with one long coupling per cell. One of
two agents that read the whole diff again, only for such cases, found it. Both
are repaired and have a test.

`submode="SECTOR"` also failed at random before, for a ground state that is a
doublet: <Sz> rounded to a charge that no state has. It takes the nearest sector
with states now.

## Left open

- **Electron on an empty chain.** The default TDVP on an interleaved chain of
  electrons is 1 to 4 percent off at `dt=0.1` (8 sites), linear in `dt`, with
  no warning. At ordinary fillings it is exact to 1e-9. `TDVP_GSE` gives 1e-4.
- **Thermal correlators.** The KPM of two different operators at T > 0 on DMRG
  has no check of its truncation (1.4 percent off at 12 fermions with
  `kpmmaxm=60`). ED refuses TDZ, TASK, CVMimag and SECTOR at T > 0. `dex=` stops
  at 32 states, with a warning.
- **Distributions.** Without `scale=`, `get_distribution` takes a window of 10 on
  ED and the band of X on DMRG. The lines at the edges of the band are then
  sharper on DMRG, and the curves differ by up to 39 percent of the peak (5
  spins, `delta=0.1`). At one `scale=` they agree to 1e-3. Which default both
  should take is a question for the author.
- **Sectors.** The parity of a chain of spins and bosons needs a new name of the
  charge, a question for the author. v2 and `julia_live` have no `Pf` and no
  `T`. The sector tests stop at 8 sites, and one BdG chain at 60.
- **Imaginary time.** The default grid (`nsteps=4`) is 2e-3 to 4e-3 off at
  tau = 1.1, and 1e-4 to 2e-4 with `nsteps=16`.
- **Impurities.** With the tip on the superconducting lead of a normal and a
  superconducting one, a YSR line has the right weight and energy and the width
  of a line on a metal. `shared=` is still refused with a gap, and spins larger
  than 1/2 in `spin_chain_on_metal` were not started. TASK on two
  superconducting leads did not finish on 14 sites of v3.
- **Open systems.** With `maxm=24` on 8 sites of v3 the two-time correlators are up
  to 5.8e-3 of 0.24 off, with a warning. Spectra and quenches from a thermal state
  of a non-Hermitian H are refused, and so is METTS in a sector.
- **Infinite chains.** A thermal state or a quench refuses couplings that reach
  over more than 64 states, and takes minutes close to it. Far below the gap of
  an ordered chain (T = 0.05) a thermal state can come out ordered, by rounding.
  The order parameter is then wrong and the call warns. `julia_live` with
  terms on three sites was not run.
