# BUG integrators for a dissipative generator: plan and first checks

This note asks whether a basis-update and Galerkin (BUG) integrator should
replace two-site TDVP where dmrgpy evolves an MPS under a non-Hermitian
generator, the vectorized Lindbladian of `Lindblad_Chain` and the branches
of CLIK-MPS. It gives the method, the papers it rests on, a prototype on
plain arrays with its checks against exact evolution, and the order in
which we would build it. Nothing here is in `src/` yet.

**Status (2026-12-09).** The prototype is in `prototype/`. The midpoint
BUG step never diverged, at one step per snapshot, on any stiff
Lindbladian below, real or complex step, where two-site TDVP diverged
at one and often two steps. Where BUG is really exercised (bases
smaller than the full bond, a small representability floor), its error
at one step per snapshot is 4e-3 to 4e-4 and does not grow with the
decay rate, while TDVP needs more steps the stiffer the generator: at
dephasing 50 two TDVP steps are 80 times more accurate than one
midpoint step, at dephasing 200 it takes four TDVP steps to match it.
So BUG pays only on strongly dissipative generators, and only if one
midpoint step costs less than the TDVP steps it replaces, which the
prototype cannot measure.

**Decision (the author, 2026-12-09).** Shelved. The substep gate of
`clik.py` stays, since it already gives two-site TDVP the accuracy, and
BUG stays documented here as an option for strongly dissipative
generators. The plan below is what we would do if it is picked up again.

## The question

Two-site TDVP is a projector splitting. After the forward step of each
bond pair it evolves the bond matrix backward in time, by
$e^{+\tau G_\mathrm{eff}}$ for a step $e^{\tau G}$. For a Hamiltonian
this is harmless, since $e^{-iHt}$ is unitary in both directions. For a
Lindbladian $\mathcal{L}$ it is not: a backward step amplifies every
direction that decays at a rate $R$ by $e^{\tau R}$, and the truncation
and Krylov errors of the step ride on those directions.
`docs/clik_mps_lindblad_plan.md` measured this on the stiff 3-site
Bose-Hubbard Lindbladian of `tests/test_lindblad.py` (rates up to 186 at
$\kappa=10$). One TDVP step of 0.5 per snapshot is 0.86 off ED in the
occupations, and the gate of `pyitensor/clik.py` repairs it by doubling
the number of TDVP steps until two counts agree. On the 5-site check of
the CLIK paper the record ran five forced TDVP steps per snapshot,
before the gate existed, in 3955 s. That record
already named BUG as the principled fix and left it for later.

What we want is an integrator with no step backward in time, so that a
dissipative flow can only contract what it is given.

## The method

We will now see the two BUG steps of Kapas et al. for an MPS in the mixed
gauge $|\psi\rangle = A_1\cdots A_n\, C\, B_{n+1}\cdots B_N$, the core
$C$ on an inner bond. The generator is any MPO $G$, so that one step is
$e^{hG}$ (for real time $G=-iH$).

The first-order (augmented) step has three parts.

1. **Basis update, left part.** We move the core to the left end. Then,
   site by site from the left, we form the one-site tensor $K_i(t_0)$ in
   the bases already updated, evolve it with the one-site effective
   generator for the full step, $K_i(t_0+h) = e^{hG_i}K_i(t_0)$, and take
   an orthonormal basis of the span of both, $[K_i(t_0), K_i(t_0+h)]$,
   along the right bond. The right environments of these local steps are
   those of the old state. The right part is the mirror image, and the
   two parts are independent.
2. **Galerkin step.** We rotate the old core into the new bases,
   $\tilde C = O_A\, C\, O_B^T$ with $O_A$ and $O_B$ the overlaps of the new
   and the old bases, and evolve it with the zero-site effective
   generator over the full step.
3. **Truncation.** An SVD of the new core and sweeps outward bring the
   bonds, now up to twice their size, back to `maxdim` and `cutoff`.

Every local step goes forward in time. Only the core step changes the
state; the basis updates only choose the space it is evolved in. For a
Hamiltonian the step keeps the norm and the energy up to truncation, and
it is first order in $h$.

The midpoint step is second order. It first takes an augmented step of
$h/2$ without truncation, then updates the bases from that half-step
state with a step of $h/2$, which gives bases of up to four times the bond
dimension. The core of $t_0$ is rotated into them, evolved over the full
step $h$ and truncated. The half step only chooses the space.

Two details are needed in an MPS version whose half-step state comes
back from an SVD sweep, as ours does (Kapas et al. keep the predictor
state not truncated, at twice the bond dimension). Both follow
Propositions 1 and 2 of Frohlich et al., and the prototype measured that
both matter.

- **The midpoint bases keep the old basis explicitly.** Kapas et al.
  rotate the core of $t_0$ into the bases built from the half-step state.
  When the half-step state comes back from its SVD sweep, the span of its
  bonds no longer contains the old basis, so the rotation loses norm: the
  energy of an 8-site Ising chain drifted by $3\times10^{-4}$ and its norm
  by $4\times10^{-5}$ at $dt=0.05$. We now stack the old left-canonical
  tensors, written in the new bases, with $K(t_0)$ and $K(t_0+h)$ at every
  site, the explicit retention of Frohlich et al. With it the norm holds
  to $10^{-11}$. This is their Proposition 2: the transport of the core
  keeps the norm exactly when the new basis contains the old one.
- **The first-order step keeps the old basis too, but the midpoint
  predictor does not.** Their Proposition 1 says that the span of
  $K(t_0)$ contains the old basis only when the core has full rank. After
  a subspace expansion it has not. Retention took the first-order step on
  the stiff physical start from 0.74 to 0.11 off the exact flow. Inside
  the predictor of the midpoint step it made the coherence start worse,
  $10^{-15}$ to $8\times10^{-5}$. We do not know why yet.

Each block is normalized before the rank cut of the stacked basis, since
a decaying state of norm $10^{-14}$ and a retained basis of norm 1 cannot
share one relative cut. The cut is an SVD, not a QR: a QR completes a
rank-deficient stack with arbitrary vectors, which `clik.py` found to
leak out of a conserved sector.

## Papers

- K. Kapas, D. Sulz, C. Verhoeven, M. A. Werner, O. Legeza and C. Lubich,
  arXiv:2609.12848, the augmented and midpoint BUG for MPS in this gauge,
  benchmarked against two-site TDVP on 2D lattices and a long-range
  chain. Read in full.
- M. Frohlich, R. M. Milbradt, M. Eigel, A. Sander, R. Wille and
  C. B. Mendl, arXiv:2608.16994, BUG as canonical MPS sweeps with the core
  at an end, the conditions for retention of the old basis (their
  Propositions 1 and 2) and the first-order error bound for the
  uncompressed scheme. Read the method and the propositions.
- G. Ceruti, C. Lubich and D. Sulz, SIAM J. Numer. Anal. 61, 194 (2023),
  the rank-adaptive BUG for tree tensor networks. Cited through
  arXiv:2609.12848, not read.
- G. Ceruti, L. Einkemmer, J. Kusch and C. Lubich, BIT Numer. Math. 64
  (2024), the midpoint BUG for matrices. Cited, not read.
- D. Sulz, C. Lubich, G. Ceruti, I. Lesanovsky and F. Carollo, Phys. Rev.
  A 109, 022420 (2024), BUG for long-range open quantum systems on tree
  tensor networks, the only dissipative application we know of. Cited,
  not read.

## The checks

The prototype runs on plain arrays (`prototype/bug.py`). It takes the
MPO of the generator from dmrgpy (`task.mpo_arrays`) and is compared with
the exact flow of the dense generator and with `pyitensor/tdvp.py`'s
two-site `tdvp_step`. Every error is the distance of the state vector to
the exact one, largest over the snapshots. Each script runs from
`prototype/` with BLAS on one thread (`MKL_NUM_THREADS=1
OMP_NUM_THREADS=1`), and the output of every run quoted here is in
`logs/`.

**A Hermitian chain.** The Ising chain $4\sum S^zS^z + 0.9\sum\sigma^x +
0.4\sum\sigma^z$ from a domain wall, evolved to $t=1$
(`check_tfim.py`). At 12 sites and `maxdim=16`:

| dt | BUG | midpoint BUG | two-site TDVP |
|---|---|---|---|
| 0.2 | 0.23 | 1.2e-2 | 3.7e-6 |
| 0.1 | 2.6e-2 | 1.6e-3 | 6.0e-6 |
| 0.05 | 6.0e-3 | 2.4e-4 | 1.3e-5 |
| 0.025 | 2.1e-3 | 6.6e-5 | 2.4e-5 |

Both BUG steps keep the norm to $10^{-9}$ and the energy to every printed
digit. The midpoint step converges at least as fast as $dt^2$. Two-site TDVP is far more
accurate per step on this short-range chain, as Kapas et al. also find
at large steps. The BUG error is not due to the product start: started
from the exact state at $t_0=0.05$ or $0.2$, it is the same
(`check_warm.py`). So for Hermitian real time we have no case for BUG at
these sizes.

**The stiff Lindbladian.** The 3-site Bose-Hubbard chain with two bosons
and the dissipators of `tests/test_lindblad.py`, six snapshots of
$dt=0.5$, from the physical state $|110\rangle\langle110|$ and from the
coherence $|110\rangle\langle011|$ (`check_lindblad.py`). The first three
snapshots start with the global subspace expansion of `clik.py` for
every integrator, since no one-site or two-site sweep can move a product
state on the doubled chain. "xk" is k steps per snapshot.

| $\kappa$, maxdim, start | BUG x1 | midpoint x1 | midpoint x4 | TDVP x1 | TDVP x2 | TDVP x4 | TDVP x8 |
|---|---|---|---|---|---|---|---|
| 10, 64, physical | 0.11 | 1.2e-6 | 1.7e-5 | 4e21 | 229 | 0.31 | 1.5e-3 |
| 10, 64, coherence | 2.1e-2 | 1e-15 | 2e-15 | 3e25 | 21 | 2.1e-2 | 9.3e-4 |
| 1, 64, physical | 0.12 | 2e-13 | 2e-13 | 8.7e-3 | 1.4e-3 | 1.8e-4 | 2.1e-5 |
| 10, 8, physical | 0.96 | 0.69 | 0.96 | NaN | 7e117 | 1.7e3 | 0.99 |

Two readings. Two-site TDVP diverges on the stiff generator at one and
two steps per snapshot even where nothing is truncated by `maxdim`, so
the cutoff of 1e-12 or the Krylov error of the local exponentials,
amplified by $e^{\tau R}$ with $\tau R$ up to about 46, is enough. The
midpoint BUG never diverged in any run. But on 3 sites its numbers are
not a measure of its accuracy: its bases of up to four times the bond
dimension cover the whole middle bond (27) at every `maxdim` of the
table, so its core step is the exact flow up to the Krylov tolerance.
The same holds for 4 sites at `maxdim` 32 or more (middle bond 81).

**Where BUG is really exercised.** `check_floor.py` takes cases where
four times `maxdim` is below the full middle bond, and prints the
representability floor, the error of the best truncation of each exact
snapshot to `maxdim`. The cleaner case is a 6-site spin-1/2 XXZ chain
($J_z=0.5$, a field $0.3\sum S^x$) with decay $\sqrt2 S^-$ and strong
dephasing $\sqrt{50}S^z$ on every site, so the doubled chain has local
dimension 2 and a full middle bond of 64. From the Neel state
$|\psi\rangle\langle\psi|$, six snapshots of 0.5:

| maxdim (floor) | BUG x1 | midpoint x1 | midpoint x2 | TDVP x1 | TDVP x2 | TDVP x4 |
|---|---|---|---|---|---|---|
| 8 (4.6e-7) | 4.7e-3 | 3.6e-3 | 5.4e-4 | 92 | 4.6e-5 | 4.5e-6 |
| 12 (1.5e-8) | 4.7e-3 | 3.6e-3 | 5.4e-4 | 81 | 5.2e-5 | 4.5e-6 |
| 8, complex step | 4.4e-3 | 3.7e-3 | 5.4e-4 | 2.2 | 3.2e-5 | 4.0e-6 |

The complex step is $z=0.5\,e^{-0.2i}$, as on a branch of CLIK. Wall
times are 0.4 to 0.9 s for BUG and 0.8 to 1.9 s for TDVP, too short and
from two different codes to compare. In matvecs of the effective
generator, a midpoint step costs about 1.7 times a first-order one.

The BUG errors do not move between `maxdim` 8 and 12, so they are
errors of the time step and not of the truncation. TDVP at one step per
snapshot diverges again, also on the complex branch. From two steps per
snapshot on it is 10 times more accurate than the midpoint BUG at two,
and from four steps on 100 times. The coherence start decays to a norm
of $10^{-7}$ within the first snapshot here, so its errors (all below
$10^{-7}$ in absolute terms) say nothing.

**Stiffer.** At four times the dephasing ($\sqrt{200}S^z$, `maxdim=8`,
floor 7.6e-9) the balance shifts. TDVP fails at one step per snapshot
(NaN in the SVD), diverges at two (2e39), and is 2.8e-4 at four and
5.0e-6 at eight. The midpoint BUG is 4.2e-4 at one step (4010 matvecs)
and 3.7e-4 at two, the first-order BUG 8.6e-4. So the BUG error at one
step per snapshot does not grow with the rate (it fell from 3.6e-3 to
4.2e-4 here, since the fast modes simply decay inside the Galerkin
step), while the number of TDVP steps the gate must add grows with it.
At rate 200 one midpoint step matches four TDVP steps. Whether that is a
saving depends on the cost of one midpoint step against four TDVP steps
in the same code, which the prototype cannot tell.

The 3-site Bose-Hubbard case on the complex step gives the same picture
as on the real one: TDVP 5e18, 205, 0.29 and 2.9e-3 at 1, 2, 4 and 8
steps, the midpoint BUG 1.2e-6 at one step, with its bases again
covering the full space.

**4 sites of Bose-Hubbard at `maxdim=16`.** Here four times `maxdim`
(64) is below the full middle bond (81), and the floor of the physical
start is 3.3e-5, so the state is representable. Still every integrator
is far off: BUG 0.95 and 0.82 at one and two steps per snapshot, the
midpoint BUG 0.77 and 0.61, TDVP a NaN and 4e127 at one and two steps,
then 0.60 and 0.54 at four and eight. Since more steps do not help
either integrator, the failure is not of the time step. We read it as a
failure to reach the right subspace from the expanded product start:
three global subspace expansions of order 3 at `maxdim=16`, then local
updates on a chain whose every coupling is next-nearest. This is open
for both integrators and was not looked into further (the coherence
start of this case did not finish within the run).

## What it does not contain

- No implementation in `src/`, no test, no v3 or Julia port.
- The complex step was run on one angle only, $\alpha=0.2$.
- No conserved sector: the prototype is dense. Whether the SVD cut keeps
  the charge where the QR of one-site TDVP leaked was not measured.
- No timing at a size where it means something. At 3 sites the times are
  under 2 s for every integrator.
- The cause of the worse coherence result with retention inside the
  midpoint predictor is unknown.
- The failure of every integrator on 4 sites of Bose-Hubbard at
  `maxdim=16`, with a floor of 3.3e-5, is not understood. Whether the
  public route `Lindblad_Chain.get_spectrum` meets it was not run. We
  infer that it does not return a wrong number silently: the trace of
  the TDVP states was about 0.5 off there, and the trace meter of
  `clik.py` rejects a step that moves it by more than 1e-2 of its norm,
  so the gate would refuse or keep doubling the steps.

## The plan

1. **`"python"` first** (`pyitensor/bug.py`), on the one-site and
   zero-site effective operators and the Arnoldi exponential that
   `tdvp.py` already has, with the array namespace of
   `pyitensor/backend.py` so that it runs on the GPU. The midpoint step
   with retention as above, `maxdim` and `cutoff` as in TDVP.
2. **The measurement that decides.** The same code base for both
   integrators, so that cost compares: matvecs and wall time of one
   midpoint step against the TDVP steps the gate of `clik.py` chooses,
   at equal error, on the stiff Bose-Hubbard and the dephasing XXZ
   Lindbladians at 6 to 10 sites, at two or three decay rates. Then the
   5-site check of the CLIK paper at $dt=0.5$, against its record of
   3955 s with five forced TDVP steps per snapshot.
3. **Only if step 2 shows a saving**: an `integrator=` choice in
   `clik._step`, chosen by the stiffness, with the gate of
   `evolve_branch` kept as it is, since it tests the flow and not the
   integrator. Tests on ED for two models, and against v3 TDVP at a
   larger size.
4. **v3**, as a port of the same steps in `mpscpp3/chain_session.h`,
   checked against `"python"` at 10 to 20 sites. Julia after that, best
   effort.

## Decisions for the author

- Whether to build step 1 and 2 at all, given that the gain is limited
  to strongly dissipative generators.
- If it is built and pays, whether CLIK picks it by the stiffness of the
  generator or the user picks it by a keyword.
- Whether to expose it for Hermitian real time (`tevol_method="BUG"`).
  Two-site TDVP was 3 times (at dt=0.025) to 3000 times (at dt=0.2) more
  accurate than the midpoint BUG in every Hermitian run here, so the
  answer from these data is no.
