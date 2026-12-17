# How many states does a spin multiplet hold in the MPS head?

We will now see how much an SU(2)-symmetric MPS head would cut the bond
dimension of the cluster NRG with an MPS head (`nrgclustermps.py`). This
is a measurement only, the author's pick of 2026-12-17, and nothing in
`src/` changed. The script is `head_multiplets.py` in this folder.

## Correction of the same night

A second measurement of 2026-12-17 on the same head (d22,
`/l/ladovj1/agents/bchange/run/`) refutes the guess at the end of this
note, that the joined directions carry `basis_change`. The certificate
comes from the NRG tail at |w| 0.09 to 0.18, where the peak sits just
below the fade. With the head alone the plain basis is exactly SU(2)
closed and still gives 0.236, and the joined, R-averaged and JOIN_TOL
variants all give 0.22 to 0.24. The bond is the wall after all: the
curve moves by 0.19 of the peak from maxm 128 to 256, while the energy
at 128 is within 2e-7 of 512. So `basis_change` at 128 under-reads the
error, since the heads at 64 and 128 share one error that only 256
removes. The record is in `../impurity_cluster_nrg/README.md`.

## The question

The cluster NRG with an MPS head solves the cluster and the first 14
Wilson sites as one fermionic MPS, by v3 DMRG in (Nf, 2Sz) sectors, and
hands the left basis at the Wilson site k0 to an exact NRG tail. On the
10-orbital Hubbard head at maxm 128 the certificate `basis_change` reads
0.071 to 0.082, above its bound of 0.05, so the bond dimension of the
head is the wall. An abelian MPS counts its bond in states. An SU(2) MPS
counts it in multiplets, so it keeps the same span with fewer bond
indices. The question is the exchange rate: how many states does one
multiplet hold, at the bonds that set the cost of the head and in the
hand-over basis at k0?

## The model and the measurement

The model is that of the twist driver `twist3.py` of the speed study on
d22: ns orbitals in a chain with U = 0.6, t = 0.3 and -U/2 (n_up + n_dn)
on each orbital, the bath on orbital 0 with Gamma = 0.02, the Wilson
chain of 40 sites at Lambda = 2, D = 0.5, z = 0 on the zp mesh, 14 of
them in the head, k0 = 2, and v3. The head has ns + 14 sites, the
cluster first in the order of `graph_order` (orbital 0 on the last
cluster site), so bond j is the cut after site j, the bonds 0 to ns - 2
are inside the cluster, and the hand-over bond is ns + 2 (12 for ns =
10). The head is solved by `sector_state` in its sector, one start;
the runs with the union below solve the three charges once each and
take the lowest.

At each bond we take the left basis of the state as the hand-over takes
it, the left isometries of `nrgmps.Export`, and grade it by (Q, 2Sz).
The block spin is S^2 = S^- S^+ + (S^z)^2 + S^z of the sites 0 to j, a
`MultiOperator` whose MPO comes from the backend and is contracted with
the left isometries, as the block Hamiltonian is
(`Export.block_matrix`). The reduced density matrix of the block comes
from the right environments of the same isometries, so it lives in the
same basis. In each (Q, 2Sz) block we diagonalize the projected S^2,
assign each eigenvector the nearest allowed S, and then diagonalize the
density matrix inside each S space. This gives every state of the bond
a spin S and a Schmidt weight w. The number of multiplets is the sum
of 1/(2S+1) over the states, which is an exact count when the span is
closed. The ratio states/multiplets is the number we want. Its weighted
form is 1/sum_i w_i/(2S_i+1), the same ratio seen by the Schmidt
weight. The span is closed under the block spin when the eigenvalues of
the projected S^2 are S(S+1). As a second measure we give the part of
S^- of the basis that leaves the span, Tr P S^+ (1-P) S^- P over
Tr P S^+ S^- P, plain and weighted by the density matrix.

The head chain is particle-hole symmetric: the onsite term is
U(n_up - 1/2)(n_dn - 1/2) up to a constant, the chain is bipartite, and
the Wilson energies are zero to 6e-17. So it also conserves the
pseudospin, the charge SU(2) with eta^+ = sum_i (-1)^i c^dag_{i up}
c^dag_{i dn}. We measure its block I^2 the same way, inside each S
space, and give the count of SU(2) x SU(2) multiplets as a side result.

## The head state

| ns | maxm | sector (Nf, 2Sz) | E0 | <S^2> | truncerr |
|---|---|---|---|---|---|
| 10 | 64 | (24, 0) | -6.81272173 | 9.5e-7 | 6.1e-7 |
| 10 | 128 | (24, 0) | -6.81272823 | 2.6e-8 | 1.2e-8 |
| 10 | 256 | (24, 0) | -6.81272843 | 1.7e-11 | 8.5e-11 |
| 10 | 512 | (24, 0) | -6.81272843 | 3e-19 | 9.7e-13 |
| 6 | 128 | (20, 0) | -4.60362846 | 2.9e-9 | 2.7e-9 |
| 6 | 256 | (20, 0) | -4.60362848 | 2e-19 | 8.5e-12 |

At maxm 128 the charges Nf = 23 and 25 lie 3.69e-3 above the head on 10
orbitals (and 3.69e-3 on 6), and the lowest state of (24, 2) lies
7.38e-3 above. The head is a spin singlet. Its density matrix commutes
with the block S^2 to 2e-7 (the norm of the commutator relative to the
two norms) at every bond at maxm 128, so its Schmidt spectrum comes in
spin multiplets. truncerr is the largest discarded weight of the last
sweep.

## The Schmidt spectrum bond by bond

On 10 orbitals at maxm 128 the bonds 0 to 2 are exact (4, 16 and 64
states in 3, 10 and 35 multiplets). From bond 3 on the bond is at maxm:

| bond | block | states | multiplets | states per multiplet | weighted | weight in S = 0 | max \|S^2 - S(S+1)\| | per SU(2) x SU(2) multiplet |
|---|---|---|---|---|---|---|---|---|
| 3 | 4 orbitals | 128 | 58.0 | 2.21 | 1.16 | 0.75 | 3e-7 | 4.27 |
| 4 | 5 orbitals | 126 | 61.0 | 2.07 | 1.56 | 0.29 | 1e-4 | 4.07 |
| 5 | 6 orbitals | 128 | 59.0 | 2.17 | 1.16 | 0.75 | 7e-3 | 4.20 |
| 6 | 7 orbitals | 124 | 60.0 | 2.07 | 1.55 | 0.29 | 5e-3 | 4.13 |
| 7 | 8 orbitals | 128 | 62.0 | 2.07 | 1.13 | 0.78 | 1e-3 | 4.00 |
| 8 | 9 orbitals | 126 | 60.7 | 2.08 | 1.56 | 0.29 | 1e-3 | 4.15 |
| 9 | the cluster | 128 | 60.7 | 2.11 | 1.02 | 0.97 | 0.11 | 4.15 |
| 10 | + W0 | 128 | 59.0 | 2.17 | 1.34 | 0.50 | 2e-3 | 4.41 |
| 11 | + W0..W1 | 128 | 60.7 | 2.11 | 1.12 | 0.78 | 9e-4 | 4.19 |
| 12 | + W0..W2, k0 | 128 | 59.0 | 2.17 | 1.34 | 0.50 | 2e-3 | 4.41 |
| 13 | + W0..W3 | 128 | 63.0 | 2.03 | 1.16 | 0.74 | 2e-2 | 4.16 |
| 14 | + W0..W4 | 128 | 59.0 | 2.17 | 1.34 | 0.49 | 6e-2 | 4.41 |
| 15 | + W0..W5 | 128 | 63.0 | 2.03 | 1.16 | 0.73 | 4e-3 | 4.16 |
| 16 | + W0..W6 | 128 | 59.0 | 2.17 | 1.34 | 0.49 | 7e-3 | 4.41 |
| 17 | + W0..W7 | 128 | 62.0 | 2.07 | 1.16 | 0.73 | 5e-3 | 4.22 |

The multiplets near the cut have S = 1 to 2, and they set the
unweighted ratio. The weight sits in the singlets and the doublets:
S = 0 and S = 1/2 hold 0.94 or more of it at every bond, and inside the
cluster a block of an odd number of orbitals has about 0.7 of it in
S = 1/2. Note that several bonds hold 124 or 126 states at maxm 128, and
that most multiplet counts are integers. The v3 sweep does not cut
inside a group of Schmidt values that agree to 1e-3 of the last kept one
(`RespectDegenerate` of the ITensor truncation, on by default in
`dmrg`), so the abelian head already keeps whole multiplets at most
bonds, and the span of its kept states is closed to the precision of the
column of S^2. Where the count is fractional (bonds 8, 9 and 11), part
of a multiplet was cut.

The ratio grows slowly with maxm. On 10 orbitals, at the bonds 3 to 17:

| maxm | states per multiplet | bond 5 | bond 7 | bond 9 | bond 12, k0 | weighted | per SU(2) x SU(2) multiplet |
|---|---|---|---|---|---|---|---|
| 64 | 1.90 to 2.04 | 2.03 | 2.00 | 1.97 | 1.93 | 1.0 to 1.56 | 3.6 to 4.1 |
| 128 | 2.03 to 2.21 | 2.17 | 2.07 | 2.11 | 2.17 | 1.0 to 1.56 | 4.0 to 4.4 |
| 256 | 2.10 to 2.23 | 2.21 | 2.14 | 2.16 | 2.23 | 1.0 to 1.56 | 4.4 to 4.7 |
| 512 | 2.10 to 2.30 | 2.29 | 2.27 | 2.22 | 2.27 | 1.0 to 1.56 | 4.5 to 5.0 |

At maxm 512 the bonds are 198 to 510 states, cut by the cutoff 1e-12
rather than by maxm. The weighted ratio does not move with maxm, since
it is set by the leading Schmidt states. On 6 orbitals the numbers are
the same: 2.07 to 2.17 at maxm 128 over the bonds 3 to 13 (128 states
in 59 multiplets at k0, bond 8), and 2.08 to 2.23 at maxm 256 (254 states
in 114 multiplets at k0).

## The hand-over basis at k0

`handover_shell` takes the "joined" basis by default: the plain left
basis, and the directions of the left basis of the flipped partner
R|GS>, R = exp(-i pi S^y_tot), that lie more than `JOIN_TOL` = 1e-3
outside it. At T = 4e-4, the temperature of the twists, `states="auto"`
also joins the heads of Nf - 1 and Nf + 1 and the lowest state of
(Nf, 2S + 2) with their flip images and members ("union" below). The
multiplet count of a basis whose span is not closed has no meaning, and
it is in brackets.

| ns | basis | maxm | states | multiplets | max \|S^2 - S(S+1)\| | S^- outside | worst direction | weighted |
|---|---|---|---|---|---|---|---|---|
| 10 | plain | 64 | 64 | (33.2) | 0.89 | 0.14 | 3.1 | 2.6e-6 |
| 10 | plain | 128 | 128 | 59.0 | 1.9e-3 | 2.4e-4 | 0.011 | 9.5e-8 |
| 10 | plain | 256 | 254 | 114.0 | 1.4e-3 | 2.3e-5 | 1.7e-3 | 5.4e-11 |
| 10 | plain | 512 | 474 | 209.0 | 2.8e-8 | 8.5e-11 | 3.0e-8 | 1.8e-14 |
| 10 | joined | 64 | 120 | (53.9) | 2.1 | 0.53 | 3.9 | |
| 10 | joined | 128 | 208, 216 | (83.8, 88.1) | 2.7, 2.2 | 0.59, 0.56 | 8.9, 5.4 | |
| 10 | joined | 256 | 288 | (129.3) | 1.5 | 0.076 | 2.6 | |
| 10 | joined | 512 | 474 | 209.0 | 1.3e-10 | 1.2e-11 | 1.4e-9 | |
| 10 | union, T = 4e-4 | 128 | 747 | (292.0) | 2.2 | 0.37 | 5.0 | |
| 6 | plain | 128 | 128 | 59.0 | 7.1e-4 | 2.0e-4 | 0.011 | 4.4e-9 |
| 6 | joined | 128 | 166 | (73.0) | 1.0 | 0.23 | 2.9 | |
| 6 | union, T = 4e-4 | 128 | 504 | (204.9) | 2.1 | 0.25 | 5.0 | |
| 6 | plain | 256 | 254 | 114.0 | 2.2e-10 | 1.8e-12 | 3.3e-10 | 4.9e-15 |
| 6 | joined | 256 | 254 | 114.0 | 3.8e-11 | 7.3e-13 | 6.5e-11 | |

The two numbers at maxm 128 on 10 orbitals are two solves of the head.
"S^- outside" is the trace average. "worst direction" is the largest
||(1-P) S^- v||^2 over the unit vectors v of the span, in absolute
units: for comparison, ||S^- v||^2 is 2 for the member M = 0 of a
triplet. The weighted column is the part of S^- of the head state that leaves
the span, read with its density matrix: 2.6e-6 at maxm 64 and 1e-7 at
128, so even where the plain basis cuts a multiplet, the cut part
carries almost no weight.

The plain basis at maxm 128 is closed: 128 states in 59 whole
multiplets. The joined basis is not. For a singlet head R|GS> is |GS>
up to the truncation, and its left basis lies inside the plain span to
at most 9% in amplitude per direction (0.089 at maxm 64, 0.091 at 128,
0.054 at 256, 2.4e-4 at 512, measured as the singular values of the
overlap of the two bases, label by label). That is the size the worst
direction of the plain span allows: at maxm 128 the plain span is closed
in the trace average, but its worst direction has 0.011 of S^- outside,
an amplitude of 0.1, and the rotation by pi takes such directions out
of the span. Many of them are more than `JOIN_TOL` outside, so the
joined basis takes them: 56 more states at maxm 64, 80 and 88 at 128,
34 at 256, none at 512. They are slices of multiplets cut at the edge of the plain
span, and with them the S^2 eigenvalues are off S(S+1) by up to 2.7 and
more than half of S^- of the basis leaves the span. The same holds for
the union of the twists. On 6 orbitals at maxm 256 the head is exact to
1e-11, the flipped partner is inside to 2e-5, and the joined basis is
the plain one.

## What an SU(2) head with the same number of multiplets matches

We sort the 474 states of the maxm 512 spectrum at k0 by Schmidt weight
and count the multiplets they fill (a multiplet cut at the end counts in
part). The discarded weight is 1 minus the weight of the states kept,
read off this spectrum. Sorted this way, K multiplets span exactly what
the abelian head of m(K) states spans, so 2.2 is a factor at equal
span.

| abelian states | multiplets they hold | discarded weight |
|---|---|---|
| 64 | 33.0 | 4.3e-7 |
| 128 | 59.0 | 4.3e-8 |
| 256 | 116.0 | 2.0e-10 |

| SU(2) multiplets | states they hold | discarded weight |
|---|---|---|
| 32 | 60 | 5.3e-7 |
| 64 | 136 | 1.9e-8 |
| 96 | 216 | 5.5e-10 |
| 128 | 276 | 9.3e-11 |

Inside the cluster, at the bonds 5, 7 and 9, 128 multiplets hold 279,
274 and 276 states, with discarded weights of 2.9e-11, 6.2e-11 and
4.1e-12, against 1.6e-8, 1.9e-8 and 1.1e-9 for 128 states. So an SU(2)
head of maxm 128 multiplets keeps the span of an abelian head of maxm
274 to 279, and its discarded weight at k0 is below that of the abelian
maxm 256. The discarded weight of the abelian maxm 256 needs 116
multiplets.

An SU(2) truncation keeps the multiplets of largest weight (2S+1)w
instead, which can only lower the discarded weight at fixed K. Sorted
that way, 128 multiplets hold 282 states at k0 (discarded weight
8.1e-11) and 285, 280 and 285 at the bonds 5, 7 and 9. So in discarded
weight, 128 multiplets match an abelian maxm of at least 274 to 279,
and of 280 to 285 with the SU(2) rule.

## What we measured, and what it means

The head of the twists is a spin singlet, on 6 orbitals as on 10, and
its Schmidt spectrum comes in spin multiplets at every bond. At the cut
a multiplet holds 1.9 to 2.2 states at maxm 64 to 128 and 2.1 to 2.3 at
maxm 256 and 512, inside the cluster and at k0 alike. The number grows
slowly with maxm, because the multiplets at the cut have S = 1 to 2,
while the weight sits in singlets and doublets (weighted ratio 1.0 to
1.6 at every maxm). The abelian v3 head already cuts by whole
multiplets, so its plain hand-over basis at maxm 128 is 59 multiplets,
closed under the block spin to 2e-3 in S^2. The default joined basis is
not closed: on a singlet head it adds 80 to 88 directions that lie only
1e-3 to 9e-2 outside the plain span.

So an SU(2) head buys a factor of about 2.2 in the bond for the same
span: 128 multiplets keep what an abelian maxm of 274 to 279 keeps (280
to 285 when it keeps the multiplets of largest weight), with a
discarded weight at k0 below that of the abelian maxm 256. A sweep
costs the cube of the bond, so this is roughly 10 times less work in the
dense algebra, before the cost of the recoupling coefficients, which we
did not measure. We also did not measure whether an abelian head at
maxm 256 to 285 brings `basis_change` below 0.05: this note gives the
exchange rate, not the cure. An SU(2) head would hand over whole
multiplets by construction, so the joined directions would be gone. At
particle-hole symmetry the charge SU(2) gives another factor of about 2
(4.0 to 4.4 states per SU(2) x SU(2) multiplet at maxm 128), but a
chemical potential, a doped cluster or an asymmetric band breaks it.

## How to run it

Each run solves the head and prints one JSON line per stage. It writes
`OUT.npz` with the spin, pseudospin, labels and Schmidt weight of every
state of every bond, which `curve` reads back. It ran on d22 through the
queue, on one core with BLAS on one thread. The head at maxm 512 takes
151 s to solve, and the five runs of the second batch (maxm 64 to 512)
took 9.4 minutes together, with at most 1.2 GB.

```bash
export MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python head_multiplets.py 10 128 ns10m128 union  # 3 sectors, the union at T > 0
python head_multiplets.py 10 512 ns10m512        # the head sector only
python head_multiplets.py curve ns10m512.npz 5 7 9 12
```
