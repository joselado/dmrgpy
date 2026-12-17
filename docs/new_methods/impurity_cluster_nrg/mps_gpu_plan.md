# The cluster NRG with an MPS head, and on the GPU: plan

This is a design, written on 2026-12-11. Nothing of it is implemented.
It answers two requests: the impurity-cluster NRG of this folder should
also work with an MPS, and it should also run on the GPU. Every choice
that a quick measurement can decide has that measurement next to it.
The probes ran on synthetic clusters only and are not in the repository,
so each measurement gives its parameters. The section "What we could not
measure" lists what is still open.

## 1. What limits the cluster NRG today

There are three limits, and they are not of the same kind.

The first is the diagonalization of the cluster, stage A. For a five-site
two-orbital cluster at dn = 6 it took 6.6 h and 5 GB, with sectors of up
to 63504 states. Six or seven sites are out of reach.

The second is the truncation right after the cluster. On a five-site
two-orbital cluster, with shell 0 kept whole, the zero-bias dI/dV did not
converge with keep up to the largest keep the memory allows. It moved up
and down with keep, at Lambda = 2 and at Lambda = 3. The values of the
single twists scattered strongly inside one run. The diagnostic `ecut_next` of shell 1 was close to 1 there, meaning
that the highest kept energy was at the next hopping. So the separation
of scales fails at the first cut, where a shell of 4 times the cluster is
cut to keep.

The third is the time of `iterate` at keep 3000 to 8000, which the
section "The GPU" profiles.

The second limit changes the priority. A faster stage A or a faster
`iterate` does not help a curve that does not converge. So the central
question of this plan is the following. Can an MPS head of the cluster
plus the first Wilson sites, which picks its basis by entanglement and
not by energy, give a curve that converges? And how do we test that it
did?

## 2. Three routes with an MPS, and the one we take

**Stage A by DMRG.** The lowest states of every cluster sector come from
DMRG in place of the exact diagonalization, and the rest of the route
stays. We do not take it, for two reasons. The result is the same shell 0
as today, so the cut of shell 1 is the same, and the second limit stays.
And the route needs every state of the window in every sector, with the
matrix elements of the bath orbital between all of them, while the
overlap-penalty DMRG costs one solve per state and one penalty per lower
state. Our probe of its cost (the lowest 4, 8 and 16 states of one sector
of a six-orbital cluster on v3) did not finish in five minutes and was
stopped, so we have no number for it.

**The whole chain as an MPS.** The cluster and the full Wilson chain are
one MPS and the spectrum comes from TASK. We do not take it. The measured
facts of `docs/new_methods/kondo_nrg_mps/README.md` hold here too: TASK
does not resolve the curve below about T_K/3, it is a T = 0 method, and
its cost grows as chi^3 per pole.

**An MPS head and an NRG tail.** The cluster and the first nh Wilson
sites are a fermionic MPS, solved by DMRG in (Nf, Sz) sectors. The left
basis of the ground state at a bond inside the Wilson chain, graded by
charge, becomes the start shell of the NRG. The tail is the unchanged
`nrgspectral.spectral_poles`. This is the route of `nrgmps.py` for spin
heads, and we take it. It removes stage A, and it replaces the cut of
shell 1 by a cut that the entanglement of the ground state chooses.

## 3. The head

**The model.** The head Hamiltonian is

    H = H_cluster - mu N_cluster
        + tD sum_i v_i sum_s (a^dag_{i s} f_{0 s} + h.c.)
        + sum_n eps_n n_n + sum_n t_n sum_s (f^dag_{n s} f_{n+1 s} + h.c.)

with v the real coupling vector of the section "The coupling vector" of
the README, tD from `bath_hopping`, and eps, t the first nh sites of the
Wilson chain of the twist. One orbital or a real combination of orbitals
is the same code: v has one or several nonzero entries.

**The chain.** A `Spinful_Fermionic_Chain_Native` of no + nh sites. The
cluster orbitals are the first no sites and the Wilson sites follow. The
orbital with the largest |v_i| sits next to the Wilson chain, so that the
strongest hybridization is a first-neighbor term. The order of the other
orbitals is the caller's (`order=`). We did not measure other orders.

**The input.** The cluster comes as a function `hcluster(fc, pos)` that
returns the cluster Hamiltonian as a MultiOperator on the chain `fc`,
with orbital i on site `pos[i]`. The exact route takes eigenstates, which
is what the MPS route avoids, so the two routes cannot share the input.

**The sectors.** The head solves the sectors Nf = n0 - 1, n0, n0 + 1
around the filling n0 = (cluster electrons) + nh, with 2 Sz = Nf mod 2,
at a small bond dimension, and then the lowest one at `maxm`. This is
`nrgmps.head_state` with a charge scan added.

**The backends.** v3 and `"python"`, both through
`set_conserved_sector`. v2 has no sectors and is refused. `julia_live` is
not in the first version.

**The fermion signs.** They are not rebuilt by hand. Every operator of
the hand-over shell is a block matrix of the backend's own MPO in the
left basis (`nrgmps.Export.block_matrix`): the block Hamiltonian, the
annihilators of the last block site, and the tip operators with their
strings inside the block. The start shell is then
`nrgspectral._shell_from_dense` with Q the charge of the block.

**The real gauge.** The cluster is brought to its real gauge first, with
the orbital phases of the section "The real gauge" of the README, and
the head refuses a cluster that has none. A real H gives a real state on
`"python"` (`backend.real_arithmetic`), and `nrgmps.real_gauge` makes the
v3 state real. The measured residual of the imaginary part was 0 in every
probe.

**What is reused.** From `nrgmps.py`: `Export` (`block_matrix`,
`overlap`, `flipped`), `real_gauge`, `block_charges`, `graded_basis`,
`_joined_basis`, `block_hamiltonian`, `spin_flip_matrix`,
`lost_wilson_bonds`, and the TASK machinery of `head_task_poles`. From
`nrgspectral.py`: `_shell_from_dense`, `spectral_poles`, `curve`,
`thermal_didv`, the lean and disk stores.

**What is new.** The head chain of a cluster with a coupling vector, the
charge scan, the tip operators a^dag_u of any orbital in the block, the
enriched hand-over basis and the union over sectors of the next section,
the certificates of the section "How we test convergence", and the public
calls.

## 4. The hand-over basis

The hand-over is at the Wilson site k0. The block is the cluster plus the
Wilson sites 0 to k0, and its basis is the left basis of the head state
at that bond. We measured three choices.

- **Plain.** The left Schmidt basis of the ground state, chi = maxm
  states. For a doublet it is not closed under the spin flip, and it is
  poor: 3 to 26% of the peak at chi = 256 (measurement M2).
- **Joined.** The union with the basis of the spin-flipped partner,
  `_joined_basis`, about 2 maxm states. This is the default of `nrgmps`
  and it converges with chi (M2).
- **Enriched.** The union of the joined basis with a^dag_{u s}|l> and
  a_{u s}|l> for the tip orbital u and both spins, orthonormalized
  through the Gram matrix and cut at 1e-3 of its largest eigenvalue. It
  holds a^dag_u|GS> exactly, so the sum rule of that tip is complete in
  the tail. About 10 maxm states before the cut.

A fourth choice is prototyped and not measured: the union over the
ground states of several sectors. It matters when a second sector lies
within a few T of the lowest one, as in measurement M3, since the thermal
state then lives in both.

**What replaces window, dn and keep0.** Nothing of the cluster is cut by
energy or by charge: the MPS holds every cluster state. The three knobs
of the head are `maxm` (the bond dimension of the head, which sets chi),
`k0` (the hand-over site) and `nh` (the Wilson sites of the head). The
tail keeps its `keep`. The `start_cut` check has no meaning here and is
replaced by the certificates of the section "How we test convergence".

**Where to hand over.** Early, at k0 = 2. The measurements say why. The
tail resolves only what lies below the hand-over scale w_join = t_k0. A
late hand-over leaves the dynamics inside the block to the basis, which
holds them poorly: at maxm = 128 the error below w_join/2 in M3 is 9% of
the peak at k0 = 2, 28% at k0 = 4 and 37% at k0 = 6. The head still needs
sites beyond k0 to fix the basis, and all probes used nh = 12 to 14.

**Above the hand-over scale.** With the joined basis the tail holds only
0.25 to 0.75 of the sum rule, and the upper part of the curve must come
from head poles, as in `nrgmps` (`head_task_poles`, `join="fade"`). With
the enriched basis at k0 = 2 the tail alone gave the whole curve of the
bath orbital to 1.2% of the peak in M2, where the reference itself moves
by 0.8%. The default is the author's pick (section "The author's picks").

**Temperature.** The head is a ground state, so the basis is a T = 0
choice. The tail does the full density matrix at T as today. The
condition of `nrgmps` stays: T far below w_join/Lambda.

**The twists.** Each twist has its own Wilson chain and so its own head.
The head of a twist starts from the state of the previous one.

## 5. Measurements

All runs are on one core of a laptop (Intel Core Ultra 5 225U), D = 0.5,
Lambda = 2, the zp mesh, T = 4e-4, one twist, broadening b = 0.5. The
synthetic clusters have energies at the eV scale times 0.25.

**M1. The signs, mu and the coupling vector are exact.** We took the
whole block as the hand-over basis, with no truncation, and compared the
resolvent with the exact-shell route at keep = None. The clusters are the
dimer and the trimer of `tests/test_impurity_cluster_nrg.py`, with pair
hopping and Hund exchange, each with three coupling vectors (one orbital,
another orbital, a combination), at T = 0 and T = 0.03, with the
hand-over at k0 = 0 and 1. Of the 48 comparisons the largest deviation is
1.7e-11 on `"python"` and 1.5e-12 on v3, and the sum rule holds to 1e-12.

**M2. The joined basis converges with chi.** A Hubbard cluster of four
orbitals with random real hoppings, a doublet, removal edge 0.04 below
the Fermi level, Gamma = 0.02. The head has 14 Wilson sites and the tail
keep is 1500. The reference is the exact-shell route at keep 3000, which
differs from keep 1500 by 0.8% of the peak. The error of the tail below
w_join/2, tip on the bath orbital, in units of the peak:

| k0 | w_join | chi 128 | chi 255 | chi 490 to 512 |
|---|---|---|---|---|
| 2 | 0.208 | 8.9% | 0.3% | 0.1% |
| 4 | 0.120 | 30% | 2.5% | 0.1% |
| 6 | 0.063 | 46% | 13% | 0.7% |
| 8 | 0.032 | 9.7% | 3.8% | 2.1% |

For a tip on the far orbital the error at the largest chi is 5.1%, 1.6%,
0.8% and 1.4%, against 2.4% of uncertainty of the reference. The
enriched basis at maxm = 128 gave a tail weight of 1.000 and an error
over the whole curve of 1.2% (k0 = 2), 2.1% (k0 = 4) and 7.5% (k0 = 6),
against 3.5%, 4.8% and 15% for the joined basis. One v3 sector solve of
the 18 sites took 77 s, 111 s and 173 s at maxm 64, 128 and 256, and a
tail 16 to 20 s.

**M3. A cluster on which a small keep fails.** One correlated orbital on
a band of four orbitals, 1024 states, with mu in the middle of the two
charge gaps. Its add and removal edges are at 0.003, so two charge
sectors compete: in the head the singlet of Nf = 16 is the ground state
and the doublet of Nf = 17 lies 5e-4 above. Gamma = 0.03. The exact-shell
route with shell 0 whole:

| keep | `ecut_next` of shell 1 | A(0) | error of the curve |
|---|---|---|---|
| 100 | 1.13 | 4.30 | 45% |
| 150 | 1.37 | 4.86 | 35% |
| 200 | 1.53 | 6.39 | 23% |
| 400 | 2.11 | 7.28 | 11% |
| 600 | 2.50 | 7.54 | 3.7% |
| 900 | 3.04 | 7.72 | 1.7% |
| 1200 | 3.46 | 7.67 | 1.8% |
| 2400 | 4.92 | 7.74 | reference |

The error is the largest deviation of the curve of the bath orbital from
the reference below 0.1, in units of its peak. So the reference is good
to about 2%, and a first cut with `ecut_next` between 1 and 1.5 is wrong
by 20 to 45%. This is the regime of the cluster of section 1. The curve
here approaches the reference from below. We did not reproduce a value
that moves up and down with keep.

The head route on the same cluster, 12 Wilson sites, hand-over at k0 = 2,
basis of the ground state:

| tail keep | exact shell | head, maxm 128 | head, maxm 256 | `ecut_next` of the first cut |
|---|---|---|---|---|
| 100 | 4.30, 45% | 6.21, 30% | | 2.9 |
| 200 | 6.39, 23% | 7.17, 16% | 7.59, 14% | 3.4 |
| 400 | 7.28, 11% | 7.50, 12% | 7.55, 7.3% | 4.9 |
| 1200 | 7.67, 1.8% | 7.57, 9.4% | 7.70, 2.2% | 10.3 |

Each entry is A(0) and the error of the curve. The last column is for
maxm 256 (2.9 is for maxm 128). At k0 = 4 and maxm 256 the entries are
7.44 and 15%, 7.68 and 10%, 7.75 and 7.3%.

We read three things from it. The head route converges to the reference
in maxm and in keep: 2.2% at maxm 256 and keep 1200, which is the
accuracy of the reference. At a small keep it is better than the exact
shell, mostly at zero bias (2% against 17% at keep 200), because its
first cut is at a lower scale and at a higher `ecut_next` (3.4 against
1.5). And it does not remove the need for keep: the error of the curve
at keep 200 to 400 is 7 to 16%, only 1.5 times below the exact shell. The
head also has its own error, the one of chi, which is 9% at maxm 128 and
is not seen by `ecut_next`.

## 6. The answer to the central question, as far as we have it

On the synthetic cluster the head gives a curve that converges, and it
moves the first cut out of the regime where the scales are not separated.
It is not a cure by itself. We expect the cluster of section 1 to go from
`ecut_next` near 1 to between 2 and 3 at the same keep, and M3 says that
this is the edge of convergence (11% at 2.1, 3.7% at 2.5, 1.7% at 3.0),
not the inside. Whether that cluster converges is decided by the
certificates below on the cluster itself, and no synthetic test can
promise it.

The head also gives one piece of information that the exact shell cannot.
The DMRG energies of the sectors of the head are variational and do not
depend on any NRG cut. If the lowest sector changes from twist to twist,
the scatter of the twists is a property of the discretized model, and
keep cannot cure it. In M3 two sectors are 5e-4 apart, which is the
situation where this happens.

## 7. How we test convergence of the head route

There is no reference on a large cluster, so the route certifies itself.
A result is returned with these five numbers in `info`, and it warns,
naming the keyword to raise, when one of them is above its bound.

- `basis_change`: the largest change of the curve between the hand-over
  basis at maxm and the one at maxm/2, in units of the peak. It is the
  check of chi. In M3 it is at least 7% between maxm 128 and 256, which
  says rightly that maxm 128 is not converged. Keyword: `maxm`.
- `handover_change`: the same between k0 and k0 + 1 below w_join/2. It
  costs one more tail and no head. Keyword: `maxm`, since a later
  hand-over needs a larger chi.
- `ecut_next` of every shell of the tail, with the bound that M3 gives:
  below 3 the result is warned. Keyword: `keep`.
- The tail weight of each tip against its sum rule. With the enriched
  basis it must be 1. With the joined basis it says how much of the
  curve the head poles have to carry.
- The scatter of the twists at zero bias, the standard deviation over
  the mean, together with the lowest sector of each twist. A scatter
  with one sector says keep or maxm. A scatter with a change of sector
  says Lambda or the number of twists.

The bounds of the first, second and last are not calibrated. Their
calibration on the synthetic clusters of M2 and M3 is the first task of
the implementation after the route works.

## 8. The GPU

**Where the time goes.** One operator, 36 shells, a six-orbital Hubbard
cluster of 4096 states with shell 0 whole, one core:

| keep | total | block eigh | `_carry` | `_site_f` | trim | Lehmann | backward | block H |
|---|---|---|---|---|---|---|---|---|
| 1500 | 21 s | 10.1 | 4.1 | 1.4 | 2.6 | 2.1 | 0.5 | 0.4 |
| 3000 | 90 s | 40.9 | 19.2 | 7.6 | 10.6 | 8.2 | 2.6 | 1.0 |
| 6000 | 529 s | 244.5 | 124.4 | 47.1 | 52.0 | 40.1 | 17.4 | 3.4 |

At keep 6000 a shell has 24011 states in 79 blocks. The largest blocks of
a late shell are 1826, 1467, 1467, 1447, 1447 and 1212, the largest of
the run is 1866, and the sum of d^3 is about 2.8e10 per shell. The
eigensolver is 46% of the time, the two transforms U^T M U are 33%, and
the binning inside trim and Lehmann is 7%. Peak memory was 1.33 GB with
the disk store.

**Two host gains come first.** `_carry` and `_site_f` build a dense
d x d matrix that is zero outside four k x k blocks and then form
U^T M U. The same result from row slices of U is 1.5 to 1.9 times faster
for `_carry` and 9.5 times for `_site_f` (d = 1000 and 2000, deviation
3e-15). At keep 6000 this is about 90 s of the 529 s, on any machine,
with no device.

**Threads.** On the laptop, 12 threads against one give 1.5 for the
eigensolver at d = 3000 (7.4 s to 4.9 s) and 3.6 for the products (28 to
99 GFLOP/s). This is a laptop, and a workstation will do better. It is
the cheapest speedup, and it must be weighed against running the twists
in parallel, one core each, which is what the runs do today.

**What goes to the device.** First the block eigh and the transforms of
`_carry` and `_site_f`, which are 79% of the time. The host keeps the control flow, the
energies, the truncation, `_components` and the lean store. The H blocks
are assembled on the host and sent, and the eigenvalues come back. The
arrays go through `backend.xp()` with an explicit float64, since
`backend.asarray` makes complex128 outside `real_arithmetic()`. In-place
writes become concatenations or `backend.setblock`. JAX runs eagerly,
since the block shapes change from shell to shell. The sums of the trim,
the Lehmann sum and the backward pass follow in a second phase. One shell needs under 1 GB on
the card at keep 6000, and the lean store stays on the host or on disk,
so the 12 GB budget of the host is not touched.

**The verdict for an A2000-class card in float64: it does not pay.** We
could not run the benchmark, since the workstation with the card did not
resolve by name from here, at every attempt. The verdict rests on what
is measured already. This card does float64 at about 1/64 of float32,
about 180 GFLOP/s in a 4096 x 4096 product in an earlier measurement of
this project. `docs/gpu_cpu_performance.md` records that on it dense
float64 products are slower than six cores of its own host. The products
are a third of our time and the eigensolver is half of it, and on the
H200 below the eigensolver gains 6 times less than the products. So we
estimate no gain against the 12 threads of that host, and at most a
factor 2 against one core. This is an estimate, not a measurement.

**The card class for which it pays.** A card with float64 at full rate
(V100, A100, H100, H200). `docs/pyitensor_gpu_port_plan.md` measured on an
H200, in complex128 at dimension 1024, a factor 121 for eigh and 688 for
products against one core, and 27 and 166 against eight cores. Our blocks
are 1000 to 1900 in real float64, the same regime. The first phase is
79% of the time, so the total gain is bounded near 5 until the second
phase moves too.

**Single precision is the one way a small card could pay.** We emulated
a float32 eigensolver, with every product in float64, at keep 1500. The
curve changed by 5e-7 to 1.6e-6 of the peak and the sum rule by 1e-8. The
ground energies of the shells moved by 2e-8, which is 4e-3 of the scale
of the last shell at T = 4e-4 and 1.8e-2 at T = 0. So it would need a
float64 refinement of the eigenvalues in the late shells. It is an
option behind the gate below, not part of the first port.

**The gate.** Before any device code of the NRG is kept, the probe of
this plan runs on the card: eigh and U^T B U in float64 and float32 at
d = 500, 1000, 2000 and 3000, against one core and 12 threads of the
same host. The port goes on only for a card that wins the eigh.

**The gate on a V100, 2026-12-11.** Triton job 22223688 on dgx9, a
Tesla V100-SXM2-16GB with a Xeon E5-2698 v4 at 2.2 GHz, float64:

| d | eigh V100 | eigh 1 core | eigh 5 cores | U^T B U V100 | U^T B U 1 core |
|---|---|---|---|---|---|
| 500 | 0.0066 s | 0.037 s | 0.025 s | 0.0004 s | 0.013 s |
| 1000 | 0.016 s | 0.226 s | 0.113 s | 0.0011 s | 0.098 s |
| 2000 | 0.060 s | 1.42 s | 0.72 s | 0.0049 s | 0.754 s |
| 3000 | 0.156 s | 4.63 s | 2.18 s | 0.015 s | 2.53 s |

So the card wins the eigh, 24 times one core and 12 times five cores at
d = 2000, and the products 75 to 150 times: the gate passes. float32
gains only 1.5 times on the eigh of this card, so the port stays in
float64. One twist of the six-orbital cluster on the host of the card:
62 s at keep 3000, 322 s at keep 6000 on one core (eigh 181, `_carry`
55, `_site_f` 5 after step 1 of section 13, trim 39, Lehmann and
backward 39) and 205 s on five cores. With the eigh and the transforms
on the card we estimate about 100 s for a twist, and about 30 s once the
trim and the Lehmann sum move too.

The library is not the one this plan assumed. JAX compiles every
operation once per array shape, also when it runs eagerly: the first
eigh at a new size cost 0.14 to 0.18 s against 0.006 to 0.016 s for the
second, the first row slice 0.05 s. A shell has 79 blocks and hundreds
of slices of new shapes, so the compiles cost more than the work, unless
every block is padded to a few sizes. PyTorch 2.8.0+cu128 of
`scicomp-python-env/2025.2` runs on the V100 (sm_70 in its build) with no
compile: its first call costs what the second does, and its kernels
match JAX to a few percent.

**Phase 1 on a V100, 2026-12-11.** `device="torch"` of
`nrgspectral.spectral_poles` (`nrgdevice.py`): the block eigh and the
products of `_carry` and `_site_f` on the card, the rest on the host.
Triton job 22224453 on dgx17, one twist of the six-orbital cluster at
T = 4e-4 (36 shells):

| keep | host | V100 + 1 core | curve, card against host | card memory |
|---|---|---|---|---|
| 3000 | 53.7 s (1 core) | 24.5 s | 2.0e-14 of the peak | 0.15 GB |
| 6000 | 279.9 s (1 core) | 90.5 s | 1.3e-14 | 0.30 GB |
| 10000 | 622.1 s (5 cores) | 296.9 s | 6.1e-15 | 0.77 GB |

The kept states of every shell are the same and the shell energies
agree to 2e-15. At keep 6000 the eigh goes from 158 s to 16 s and
`_carry` from 47 s to 2 s; what is left is the trim and the Lehmann
sum on the host, 34 s each, and at keep 10000 they are 237 s of the 297
s. So phase 2, the sums of the trim, the Lehmann sum and the backward
pass on the card, is what the next factor needs. The host memory, 13.5
GB at keep 10000, is now the limit, not the card.

**Phase 2 on a V100, 2026-12-11.** With binned poles the trim, the
backward pass and the Lehmann sum run on the card too. Triton job
22225752 on dgx9, the same twist, the host poles of job 22224453 as
reference:

| keep | host | V100 phase 1 | V100 phase 2 | curve, card against host | card memory |
|---|---|---|---|---|---|
| 3000 | 53.7 s (1 core) | 24.5 s | 24.3 s | 1.4e-14 of the peak | 0.20 GB |
| 6000 | 279.9 s (1 core) | 90.5 s | 41.6 s | 1.2e-14 | 0.70 GB |
| 10000 | 622.1 s (5 cores) | 296.9 s | 88.9 s | 9.4e-15 | 1.8 GB |
| 14000 | | | 190.8 s (disk store) | | 3.4 GB |
| 20000 | | | 907.5 s (disk store) | | 6.5 GB |

So a twist at keep 10000 is 7 times faster on the card than on five
cores. At keep 6000 the eigh on the card is now 16 s of 42 s, and the
block Hamiltonians, assembled on the host, grow to 48 s at keep 20000.
The disk store on the Lustre scratch is slow to read back: at keep 20000
the Lehmann sum and the backward pass took 524 s of 908 s, against 17 s
at keep 10000 with the lean store. A local disk or the lean store with
more host memory (13.6 GB at keep 10000) is the next thing to try for
large keep.

The convergence in keep of this cluster, the curve of the bath orbital
against keep 20000: 0.42% of the peak at keep 10000 and 0.40% at keep
14000. The difference does not fall between 10000 and 14000, so either
keep 20000 is itself off by about 0.4%, or there is a floor of that size
that keep does not remove (one twist only). We have not settled which.

## 9. Order of implementation

1. The two host gains of `_carry` and `_site_f`. No interface changes.
   The test is equality with today's shells to 1e-12.
2. The head route with the tail only: the head chain, the charge scan,
   the hand-over shell with the plain and the joined basis, in a new
   module next to `nrgmps.py`. Tests M1 and M2.
3. The enriched basis and the union over sectors, with `basis=` as the
   keyword. The measurement of the union on M3 comes here.
4. The certificates of section 7, `info=True`, and their calibration on
   M2 and M3. The twists with a warm start.
5. The public calls, parallel to `impurity_poles` and `impurity_didv`,
   the capability row and the documentation.
6. A size ladder as a Slurm job: 5, 6 and 7 orbitals, with the exact
   shell where it converges. Then the cluster of section 1, by the
   author.
7. The forward pass on the device through `backend.xp`, after the gate
   of section 8.

## 10. Tests and gates

- **ED on two models.** The whole-block hand-over against the exact
  shell at keep = None on the dimer and the trimer of the existing tests,
  as in M1, to 1e-9. And a truncated head against the exact shell on the
  four-orbital Hubbard cluster and on the Anderson-like cluster, as in M2
  and M3, to the bound that the certificates state.
- **A second backend.** Every one of these on v3 and on `"python"`, and
  the two against each other on a cluster of six orbitals, where the
  exact shell is slow.
- **Random starts.** The head tests run over several seeds and assert on
  the spread, not on one seed.
- **The capability row.** A new row, `stm.nrg_cluster_mps`, experimental
  until it names these tests. The functions are module functions, so the
  row lists them by hand in `Capability.functions`.
- **Uncertified results.** A result whose certificate is above its bound
  is returned with a warning that names `maxm`, `keep` or the twists. It
  is never refused and never silent.
- **NumPy against JAX.** The device forward pass against the NumPy one on
  the CPU build of JAX: every shell energy to 1e-10 of its scale and the
  poles to 1e-9, in float64. The tests do not need a card.
- **No full suite in an agent.** Each step runs its own tests and those
  of the files it touched.

## 11. The author's picks

1. What comes first.
   - The head route, steps 1 to 5: it is the only item that can change
     whether the curve converges.
   - The host gains and threads only: about 1.2 times faster at once, no
     new method.
   - The device port first: no gain on the A2000, a large one on a
     full-rate card.
2. The default of the hand-over basis.
   - Enriched, at k0 = 2, tail only: the whole curve from one NRG, and a
     complete sum rule; chi near 10 maxm, and 66 to 92 s to build at maxm
     256 in the prototype.
   - Joined, with TASK on the head above w_join: the route of `nrgmps`,
     already tested for spins; TASK costs chi^3 per pole and is T = 0.
   - Both, with the enriched basis as the default and TASK as its check.
3. The states that fix the basis at T > 0.
   - The ground states of every sector within 10 T of the lowest.
   - Always the three sectors of the charge scan.
   - The lowest sector only, as measured here.
4. The device.
   - Wait for the gate on the card, then decide.
   - Port now and measure on a full-rate card.
   - Drop the device for the NRG and keep threads.

## 12. What we could not measure

- The card. The workstation did not resolve by name, so there is no
  number of ours for eigh or products on it.
- The scatter of the twists, on the exact shell and on the head, on a
  synthetic cluster. The probes were written and not run.
- The union over sectors of the hand-over basis, on M3, where the second
  sector is 5e-4 above the first and T is 4e-4. It may explain the 9% of
  maxm 128.
- A value that moves up and down with keep. M3 fails at a small keep,
  but from one side.
- The order of the orbitals inside the cluster, and a chain order against
  a folded one.
- The cost of stage A by DMRG.
- The head beyond five orbitals, with several orbitals per site, and the
  time of the head on `"python"`. Only its exactness is measured there.
- TASK on a fermionic cluster head. It is measured for spin heads only.
- Why the float32 eigenvalues lose accuracy relative to the late shells.

## 13. Checkpoint, 2026-12-11 at 13:30

The work continues on the branch `night/cluster-mps-head`, in the
worktree `dmrgpy-wt-mps-head`. The branch is `night/cluster-mps-gpu`
(keep0, the lean and disk stores, this plan) with master merged in. None
of it is merged into master or pushed.

**The author's picks** of section 11, given on 2026-12-11:

- Pick 1, what comes first: the head route, steps 1 to 5.
- Pick 2, the default basis: joined, with TASK on the head above w_join,
  the route of `nrgmps` (`head_task_poles`, `join="fade"`).
- Pick 3, the states that fix the basis at T > 0: always the ground
  states of the three sectors of the charge scan.
- Pick 4, the device: not asked, since the card did not resolve by name.
- Runs: every test and probe of this work goes to Triton, not to the
  local machine and not to d22.

**Done.**

- Step 1, `996a2895`: `_carry` and `_site_f` from row slices, with
  `test_sliced_carry_and_site_f_equal_the_dense_products` in
  `tests/test_impurity_cluster_nrg.py`. Not run yet.
- Steps 2 and 3, `5e6c92d1` and `8d64a57d`: `src/dmrgpy/nrgclustermps.py`
  (`cluster_head_chain`, `sector_state`, `charge_scan`, `handover_shell`
  with `basis="plain"|"joined"|"enriched"` and `states=`, `tail_poles`,
  `applied`) and `tests/test_nrgclustermps.py`, 19 tests, which passed
  locally in 132 s before the pick of Triton. The whole-block hand-over
  equals the exact-shell route to 1.5e-11 on v3 and `"python"`. The
  enriched basis holds the tip sum rule to 2.4e-14 on an exact head, and
  1 - 5.4e-6 at maxm 24. A truncated joined basis at maxm 24, k0 = 1, is
  5.6e-2 of the peak off below w_join/2 and 0.19 over the whole curve,
  which is what TASK on the head has to carry.

**Notes from the implementation.** `order[j]` is the orbital on site j,
the inverse of the prototype. The enriched Gram cut is tol^2 = 1e-6 of
the largest eigenvalue. "joined" on a 2Sz = 0 head was the plain basis
until 2026-12-13; it is closed under the flip since then, because a
truncated 2Sz = 0 head is not an eigenstate of R (audit_2026_12_13).
At k0 = 2 a head of 5 Wilson sites leaves too short a tail (73% and 40%
off), so the tests use k0 = 1. The seeds 0 to 7 give the same head on
these small clusters, so the spread over random starts is not exercised.
v3 sector solves were twice as slow as `"python"` on these heads.

**Next, in order.**

1. Run the tests on Triton. The tree is ready at
   `$WRKDIR/calculations/dmrgpy-mpshead/tree` (a copy of the built
   `dmrgpy-night1210/base` with the branch files synced at `996a2895`'s
   content). Its v3 `.so` is from an older `chain_session.h`, so the job
   rebuilds it: `worker.sbatch` there (4 cores, 16G, 8 h, the default
   partition; `sbatch --test-only` gave an immediate start) builds with
   `install.py --extension-only --build-only`, touches `READY`, and holds
   the cores for `srun --jobid` steps until `$W/STOP`. It was NOT
   submitted: ask the author first. Re-sync the branch before running
   (`git ls-files -z | rsync -a --from0 --files-from=- ./ host:tree/`),
   and use `pytest -p no:importnb` there. The files to run:
   `test_impurity_cluster_nrg.py`, `test_nrgspectral.py`,
   `test_nrgmps.py`, `test_nrgclustermps.py`.
2. Pick 2 in code: `DEFAULT_BASIS = "joined"` is already the constant;
   add the head poles above w_join with `head_task_poles` and the fade
   join of `nrgmps.head_tail_poles`, for a fermionic cluster head (TASK
   on such a head is not measured yet, section 12).
3. Pick 3 in code: `tail_poles` joins the ground states of all three
   sectors of `charge_scan` into the hand-over basis by default (today
   `states=None`). `charge_scan` must then return the three states, not
   only the lowest.
4. Steps 4 and 5: the certificates of section 7 with `info=True`, their
   calibration on M2 and M3 (the drivers `conv2.py`, `keepscan.py`,
   `headscan.py` of the prototype session, in
   `/tmp/claude-3291340/s/977626655777/scratchpad/night/cluster-mps-gpu/`,
   are copied to `$WRKDIR/calculations/dmrgpy-mpshead/prototype/` on Triton, and the probes of the head agent to `agentB_probes/` there), the public calls next
   to `impurity_poles` and `impurity_didv`, the capability row
   `stm.nrg_cluster_mps`, the README of this folder and the guide.
5. A second read of `nrgclustermps.py` by a reviewer agent that did not
   write it (Fable if the fermion signs are in question).
6. The size ladder of step 6 as a Triton job, then a larger cluster, by the author.

## 14. Checkpoint, 2026-12-11 evening

On master, not pushed: steps 1 to 5 and phases 1 and 2 of the device
port (merges 768e4965 and adad4a7d), the fixes of the Fable review
(be406602), the twist scatter in units of the peak (cce22319), TASK read
once per head and the v3 against "python" test (ffae89a8, a680c710).

**Measured today.** v3 against "python" on the trimer with an 11-site
head: head energies to 3.1e-9, curves to 0.7% and 1.3% of the peak.
The device route: section 8. TASK on an exact cluster head is the exact
route to 5e-11.

**Running on Triton at this checkpoint.**

- The calibration of the certificates on M2 and M3 (worker 22226863,
  steps cal_*): about 27 min per point at maxm 64 with every check; it
  may not finish inside the 6 h of the worker, and each point prints a
  JSON line in `out/cal_*.log`.
- The full suite without julia_live (array 22228477, 5 tasks, in
  `full/`), with the guide snippets in task 0.
- The size ladder of step 6 (branch `night/cluster-ladder`, scripts in
  this folder): the exact route of 5, 6 and 7 orbitals on a V100 (job
  22228663, with the keep series 10000 to 28000 of the 0.4% question) and
  the head route at maxm 128 and 256 (array 22228664). The six clusters
  are doublets. `ladder_compare.py runs` reads the results.

**Open.** The bounds of the certificates and of the twist scatter are
not calibrated. A head with S >= 1 gets a basis closed under the flip
but not under SU(2) (the author's decision). The host memory (13.6 GB
at keep 10000) and the block Hamiltonians on the host limit the device
route; the DMRG head is not on the card.

## 15. Checkpoint, 2026-12-12 morning: toward 20 orbitals

The aim of the night was a head route that works for a Hubbard-like chain
of up to 20 orbitals. What changed in the code, each with its test and a
ledger entry:

- The cluster can be given as a `Spinful_Fermionic_Chain_Native` of its
  orbitals with the Hamiltonian set, or as its MultiOperator
  (`cluster_from_operator`).
- At T > 0 the basis joins the lowest state of the head's charge at
  2Sz + 2 (`spin_states`): without it a dimer with J = 0.01 was 0.10 to
  0.15 of the peak off the exact route, 0.03 to 0.04 with it.
- The charge scan goes on past its edge (`SCAN_EXTEND` = 3), and the scan
  states that join at T > 0 are the head's Nf - 1 and Nf + 1.
- The head orders the cluster by `graph_order`: the index order or its
  reverse, whichever puts the neighbours of the bath orbital nearer to it.
  Over three starts per order at maxm 128, a doped 10-orbital chain with
  the bath on its end orbital has a truncation error 20 times smaller,
  and a 20-orbital one is 5.7e-3 lower in energy. A fold around a middle
  bath orbital was 5e-2 higher and is not used. One sector solve of a
  20-orbital head varies by 5e-3 from start to start at maxm 128, so a
  comparison of two settings needs several starts.
- `didv_from_twists` averages twists solved as separate jobs.

What the gates against the exact cluster NRG gave, with the bath on the
tip orbital, T of order 1e-3 of the cluster scale and 8 twists (errors in
units of the peak, against the spread of the exact route over keep):

| cluster | maxm | error | exact spread | minutes per twist |
|---|---|---|---|---|
| 6 orbitals, Ne 6 (triplet) | 128 | 0.060 and 0.043 | 0.065 and 0.085 | 25 to 30 |
| 8 orbitals, Ne 8 | 256 | 0.066 (end) | 0.088 | 85 |
| 10 orbitals, Ne 9 | 256 | 0.058 and 0.026 | 0.041 and 0.049 | 90 to 150 |

At 10 orbitals and maxm 256 every certificate of every twist passed. At
20 orbitals (one hole) one twist is not converged at maxm 256: on an
interior bath orbital `basis_change` fell from 0.365 at maxm 128 to
0.134 at maxm 256, at 4.2 hours and 12 GB on one core; on the end bath
orbital with the reversed order it fell from 0.41 to 0.070, at 2.9 hours
and 12 GB, with the charge of the head the same at both maxm. The heads mix
spin multiplets, as weakly coupled end spins make them nearly
degenerate. BLAS threads do not shorten a sector solve (1, 4 and 8
threads gave 510, 626 and 642 s at maxm 256), so the cost is one core per
twist, and a run of every orbital at 8 twists is hundreds of core hours.
Measurements at maxm 512 are running. The open questions are whether
maxm 512 converges the 20-orbital heads, and whether the Krylov cut of
the cluster (a design is in the session notes, not in this folder) can
replace part of the head where the end spins are spectators.

## 16. TASK on the card, in two stages

We will now see how the twists of a large cluster put TASK on a GPU while
the rest stays on one core each. On a 20-orbital head at maxm 256 with
the certificates off, TASK is about half of a twist (4127 s of 8435 s and
4983 s of 9984 s, two twists). The rest is the head, the charge scan, the
hand-over and the tail, which the card does not speed up (a JAX head
sweep on an H200 was 7 to 10 times slower than v3 on one core). TASK
itself on the H200, 182 Krylov vectors with the compressed H: 27 s at
maxm 256 and 40 s at maxm 512, against 8.3 s and 51 s per vector on one
core, with the eigenvalues equal to 1e-14. So the card gains about 70 at
maxm 256 and over 200 at maxm 512 on TASK, and the twist is bounded by
the factor 2 that the other half leaves. The split pays most at maxm 512,
where TASK on one core is hours per spin.

**Two stages.** Nothing in the CPU part needs the TASK poles: the tail,
the tail of the head at maxm/2 (`basis_change`) and the tail at k0 + 1
(`handover_change`) are independent of them. So:

1. A CPU array, one task per twist: the head, the scan, the hand-over,
   the tails, and the export of every TASK input (the site arrays of the
   state, H compressed and the starts, the sum rules, e0), into one
   pending file per twist. With `info=True` there are two heads per
   twist, the head and `_half_state(c)`, and both are exported.
2. One GPU job: for every pending file, TASK with its Krylov stop on the
   card, then the join and the certificates, and the same result
   `cluster_poles` gives inline. The join and the certificates are
   seconds, so a third CPU stage would break the rule of 30 minutes per
   task.

**The seam is the arrays.** `task_poles` reads the chain only for the
export (`_session_arrays`) and the sum rules, and `_TaskStop` only for
the largest Wilson hopping. So the export and the Krylov run become two
functions, the inline route calls both, and the deferred route saves the
first and runs the second elsewhere. `_task_run`, `_merge_krylov`, the
certificate and the warnings are the same code on both routes. Saved
inputs carry the key of the TASK cache (u, nkry, tol, the join, T, b,
the head energy, maxm), and the finish refuses a mismatch, since poles
stopped for another join would be joined silently. The e0 guard of
`tip_task_poles` runs on the card side as well.

**What is checked.** On NumPy the deferred route equals the inline one
to the bit. On JAX the Krylov entries differ from NumPy far above
rounding once Ritz pairs converge (`.claude/rules/kondo.md`), so a run
can stop one check earlier or later: there the curves are compared, and
must agree well within `TASK_TOL`. `task_poles` with `stop=` and
`compress_h=True` runs on JAX's CPU device in the tests before any card
job.

**Cost.** At maxm 256 a pending file is about 110 MB per head. With the
stop the production heads should end near 25 blocks (52 vectors), so a
twist is about a minute on the card with the compiles, and 76 twists
about one to two hours of one GPU. The dense Krylov store at maxm 512
fit the H200; its peak card memory is read from the job, and the store
of allowed entries waits until a card of 80 GB has to hold maxm 512.

## 17. TASK as kernels on the A2000, 2026-12-17

We measured one twist of the 10-orbital Hubbard head at maxm 128 on the
d22 workstation (RTX A2000, i5-12600K, BLAS on one thread). The twist
costs 648 s on one core: the 11 v3 sector solves take 435 s, the
half-head solves 150 s and TASK 181 s. So the card can only take the
TASK part, and the v3 solves stay on the processor.

The finish of the pending TASK (`finish_task`) gives these times.

| route | time | curve off NumPy |
|---|---|---|
| NumPy, one core | 177 s | 0 (to the bit) |
| NumPy, six threads | 71 s | rounding |
| JAX float32, eager, cold | 1632 s | 8.7e-7 of the peak |
| JAX float32, eager, warm cache | 35 s | 8.7e-7 |
| JAX float32, kernels, cold | 143 s | 9.0e-7 |
| JAX float32, kernels, warm, same twist | 20 s | 9.0e-7 |
| JAX float32, kernels, other twist (z=0.5) | 140 s | 1.0e-6 |
| JAX float32, padded kernels, cold | 109 s | 1.2e-5 |
| JAX float32, padded kernels, other twist (z=0.5) | 32 s | 3.7e-6 |
| JAX float32, padded kernels, warm, same twist | 22 s | 1.2e-5 |

The eager route compiled 1267 small kernels (reshape, dot_general,
transpose) for 1632 s. The kernels of `_device_kernel` compile 162 for
125 s, and most of that is the fused apply of H (39 s) and the
projection of an operator (24 s). XLA's autotuner is off, as for KPM:
with it the first fused apply sat for more than 18 minutes at 0% use of
the card. The cache does not carry from one twist to the next. The bonds
of the two twists differ by one state at a few sites (127 against 128),
and a kernel compiles once per shape. So the kernels now run on copies
of the gauge tensors whose bonds above 16 are padded with zeros to a
multiple of 16, with the tangent vectors scattered in and gathered out
(`KERNEL_BOND_STEP`). The rows "padded kernels" in the table are this
route. The second twist then compiles for 7.5 s and takes 32 s, and an
apply costs 3% more than unpadded. The curve of the padded rows is
1.2e-5 of the peak off NumPy and not 9e-7, because the float32 driver
now builds the environments in float32 rather than casting the float64
ones; a float32 switch in the library should cast.

The float32 rows above come from a driver that runs the apply on float32
copies (`finish2.py` on d22), before single precision was in the
library.

**Single precision in the library.** `backend.set_task_precision("single")`
runs the two stacked applications of P(H-E0)P in float32 on the device
and nothing else: the operands that do not change are built in double
and cast once, the image comes back in double, and E0 is subtracted
there. The gauge sweeps, the environments, the starts, the Krylov store
with its two Gram-Schmidt passes, the projected matrix and its eigh stay
in double. Default is double, and NumPy ignores the setting.

What single precision spoils is the projected matrix, not the basis. On
the 4-orbital head at maxm 48 (18 sites, |E0| = 3.5) the basis stays
orthonormal to 3.3e-15 in both precisions, while each application of H
is off by 5.9e-7 of the vector and the entries of the projected matrix
by 1.8e-8 rms; the curve moves by 1.4e-6 of its peak, and the poles by
at most 2e-7. The entries two blocks or more above the diagonal are zero
for an exact Hermitian application, so their rms is a free measure of
that error: 9e-17 in double, 2.1e-8 in single. Divided by the width
b lo of the narrowest line of the curve of the Krylov stop, it estimates
the change of the curve. With a constant C added to H, which moves E0
and not the spectrum, the error grows as eps32 |E0 + C|, and on the
4-orbital head and the dimer head of the tests the estimate was 1.2 to
7.5 times the true change of the curve, from C = 0 (2.8e-7 to 1.4e-6 of
the peak) to C = -10^4 (5.6e-4). Every single TASK run checks itself
that way (`nrgmps._single_precision_check`, the dict `p["precision"]`)
and warns, naming `set_task_precision("double")`, above a tenth of the
tolerance of the stop, 3e-4 of the peak. On the dimer head the estimate
crosses the bound near C = -10^3 and the true change between C = -3000
and -10^4, so the warning comes first. At C = 0 the 10-orbital head reads
2.4e-6 against its bound of 3e-4.

On the A2000, the finish of one twist of the 10-orbital head at maxm 128
(both heads, info=True, a fresh kernel cache per precision, BLAS on one
thread):

| route | cold | other twist (z = 0.5) | warm | kernels, compile (cold) | curve off NumPy |
|---|---|---|---|---|---|
| NumPy, one core | 180 s | | | | 0 |
| JAX float64 | 117 s | 48 s | 36 s | 172, 82 s | 2.3e-14 (z = 0.5: 1.9e-14) |
| JAX float32 | 94 s | 30 s | 21 s | 174, 74 s | 3.7e-7 (z = 0.5: 5.7e-7) |

The other twist loads 167 to 169 kernels and compiles them in 7 s. Warm,
float32 is 1.7 times faster than float64 and 8.5 times faster than
NumPy; both stop at the same blocks (45 and 45; 55 and 55 at z = 0.5) and
warn the same way. The library route in float64 is faster than one
core here too. In the warm float32 run, with a synchronization after
each call, the applications of H take 6.3 s of 21 s, the
projections of rows 4.9 s and the gauge of the stacks 3.2 s, all in
double but the first. So on this card the rest of TASK in double, not
the apply, is what is left.

The same timing ran on one V100 of Triton (16 GB, `gpu-v100-16g`, job
22371413, 27 min) with the driver `task_precision_timing.py`, in a job
script that stays machine-local like the other job scripts of this
folder (`task_precision_v100.sbatch`). NumPy ran on one core of the
same node (Xeon E5-2698 v4). The head at maxm 256 is another solve of
the same model (s10m256), so its NumPy run is the reference there:

| route | maxm 128 cold | maxm 128, z = 0.5 | maxm 128 warm | maxm 256 cold | maxm 256 warm | curve off NumPy |
|---|---|---|---|---|---|---|
| NumPy, one core | 163 s | | | 1093 s | | 0 |
| JAX float64 | 30 s | 22 s | 17 s | 45 s | 32 s | 3.4e-14 (256: 2.5e-14) |
| JAX float32 | 29 s | 21 s | 16 s | 41 s | 27 s | 7.2e-7 at z = 0.5 (256: 5.0e-6) |

Each cold run compiles 136 to 192 kernels in 14 to 15 s, 5 s on the
other twist. On this card float64 runs at half the float32 rate, so
float32 gains only 3 to 15%, against 1.7 times on the A2000. What
matters here is the card itself: warm, TASK in float64 is 10 times
faster than one core at maxm 128 and 34 times at 256, where it was 1089
s of a twist of 1866 s. Every single-precision run read its estimate at
1.5e-6 to 2.1e-6 of the peak, under its bound of 3e-4, and none warned.
So float32 is for cards with slow float64 (the A2000 and other
workstation cards), and on a V100 or a data-centre card float64 is the
choice.
