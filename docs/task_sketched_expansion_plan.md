# Plan: an expansion of the TASK tangent space by a random sketch

In the following we see how far `submode="TASK"` goes at modest bond
dimension (`maxm` 8 to 64) on chains with couplings beyond the first
neighbor, what limits it, and how to enlarge its tangent space with
directions chosen by a random sketch. The note first gives the measured
numbers, then what others have done, then the algorithm with its cost and its
certificates, and at the end a verdict and the decisions that are left
to the author. No code in `src/` or `tests/` was written. The
measurements were made with scratch scripts on top of
`pyitensor/task.py`.

The two goals are a dynamical correlator that (1) stays cheap when the
Hamiltonian has terms beyond the first neighbor (J1-J2 chains, the
interleaved `Spinful_Fermionic_Chain`, long-range hopping), and (2) is
stable at modest bond dimension. KPM fails the second goal, since its
Chebyshev vectors need a bond dimension that grows with the moment index.
TASK keeps the bond dimension of the ground state by construction, so it
is the natural candidate.

## Where TASK stands at modest bond dimension

All curves are $\langle A\,\delta(\omega-H+E_0)\,B\rangle$ at
`delta=0.1` on `es` from -0.5 to 6 (261 points). The error is the largest
difference to the exact curve, relative to the peak of the exact curve.
The ground states are solved with the default `cutoff=1e-12`, so that
`maxm` is the truncation at these sizes. The models are the Heisenberg chain (the control), the
J1-J2 chain with $J_2=0.3$, and the Hubbard chain at $U=2$ and half
filling on `Spinful_Fermionic_Chain`, where every hopping skips a site.
The operators are $S^z$ of a middle site and of the end site, and
$c^\dagger_\uparrow$ of a middle orbital and of the end orbital.

### 12 sites: the expansion fills the Hilbert space

Here both backends run, `"python"` and v3, against an
exact Lehmann sum by full diagonalization (4096 states, checked against
the ED correction vector to 4e-10). `nkry=200`. The two backends agree in
every cell to the accuracy of their two ground states, so one number is
given, and both where they differ. The middle operator:

| model | `maxm` | plain | `pad_bonds=2 maxm` | `expand_bonds=8`, 2 rounds | `expand_bonds=16`, 2 rounds | largest pole spread, plain |
|---|---|---|---|---|---|---|
| Heisenberg | 8 | 0.28 | 0.12 | 0.12 | 0.12 | 0.30 |
| Heisenberg | 16 | 9.7e-2 | 6.2e-4 | 2.2e-5 | 2.2e-5 | 0.19 |
| Heisenberg | 32 | 9.5e-6 | 1e-9 | 9.6e-8 | 1.8e-9 | 7.0e-3 |
| J1-J2 | 8 | 0.27 | 0.18 | 0.14 | 0.14 | 0.28 |
| J1-J2 | 16 | 3.7e-2 | 7.6e-3 | 1.7e-3 | 1.1e-5 | 0.26 |
| J1-J2 | 32 | 2.7e-4 | 3e-9 | 1.8e-5 | 3e-9 | 8e-2 |
| Hubbard | 8 | 0.21 | 0.13 | 0.15 (v3), 0.16 | 0.15 (v3), 0.17 | 0.70 |
| Hubbard | 16 | 4.4e-2 (v3), 3.9e-2 | 3.3e-2 (v3), 2.2e-2 | 3.5e-2 (v3), 2.3e-2 | 3.5e-2 (v3), 2.4e-2 | 0.35 to 0.40 |
| Hubbard | 32 | 3.2e-4 | 4e-5 | 3.9e-5 (v3), 3.4e-5 | 4e-5 | 5.1e-2 |

The end operator is easier on the spin chains (2.3e-2, 1.3e-3 and 9e-6
plain on J1-J2) and the same on the Hubbard chain (0.32, 7e-2 to 8e-2 and
2e-4). `missing_weight` is at rounding on the spin chains, as it must be for a
one-site operator. On the Hubbard chain it is at rounding except for the
middle orbital at `maxm=16`, which misses 1e-4 of the weight on v3 and
3e-7 on `"python"` (3.5e-5 at 16 sites on `"python"`). The first is
above the 1e-6 of the warning. A fermion operator is exact in the tangent
space only when the kept spaces of the state have a definite parity,
and a truncated dense solve keeps that only up to its own error. One
round of `expand_bonds` brings it to 1e-11. One call takes 0.7 to 3 s on v3 and 1 to 7 s on `"python"`, with
the variance of every pole.

Three things are to be read from this table.

- At 12 sites the expansions are exact for a trivial reason. The space
  has 4095 states, and at `maxm` 16 and 32 the expanded tangent space
  has 3806 to 4095 of them. So these sizes cannot say whether an
  expansion works. This is what the note of 2026-11-07 saw as "exact on
  short chains".
- At `maxm=8` nothing helps on the Heisenberg and J1-J2 chains with the
  expansion of the code, which stops at 0.12 to 0.14. Its two feeds,
  $B|\mathrm{GS}\rangle$ and $H\,P B|\mathrm{GS}\rangle$, are then inside
  the space and it adds nothing more (on v3 the tangent space stays at
  1435 states), while the poles are still wrong.
- On the Hubbard chain at `maxm` 8 and 16 nothing helps at all. The
  ground state itself is 3.3e-2 and 4e-3 above the exact energy there.

### 16 sites: three limits, measured one by one

At 16 sites the space has 65535 states and the tangent spaces 700 to
17000, so an expansion has to choose. Here every vector is still a dense
array, which gives three exact numbers that no MPS route gives: the exact
curve (Lanczos of 400 steps from the exact ground state), the floor of
the state (the exact spectrum of $B$ applied to the truncated state, with
the exact $H$), and the full residual
$\lVert(H-E_0-\omega_\alpha)|\alpha\rangle\rVert$ of a pole. The runs are
on `"python"`, one exported state per `maxm`, and every variant on that
state. The expansions add at most 8 directions per bond and round.
"Code" is `expand_bonds=8` with two rounds. "Ritz" is the expansion of
this plan with exact vectors (see "The algorithm"), fed by the heaviest 8
Ritz vectors, with the selection inside the two-site complement or at
any range. The tangent dimension is in brackets.

| model, operator | `maxm` | floor of the state | plain | code, 2 rounds | Ritz, two-site, 3 rounds | Ritz, any range, 3 rounds | Ritz, any range, sketched |
|---|---|---|---|---|---|---|---|
| Heisenberg, mid | 8 | 4.9e-3 | 0.34 [703] | 0.22 [3647] | 2.6e-2 [7167] | 1.7e-2 | 2.6e-2 |
| Heisenberg, mid | 16 | 1.5e-4 | 0.25 [2303] | 7.1e-2 [7167] | 2.3e-3 [9919] | 2.2e-3 | 2.7e-3 |
| J1-J2, mid | 8 | 1.5e-3 | 0.38 [703] | 0.17 [4415] | 3.5e-2 [7167] | 3.3e-2 | 2.8e-2 |
| J1-J2, mid | 16 | 3.7e-5 | 9.5e-2 [2303] | 6.5e-2 [7167] | 1.3e-2 [9919] | 8.7e-3 | 1.6e-2 |
| J1-J2, mid | 32 | 1.5e-7 | 5.0e-2 [7031] | 1.4e-2 [13055] | 1.1e-3 [16575] | 9.4e-4 | 1.1e-3 |
| J1-J2, end | 16 | 5.9e-5 | 4.6e-3 [2303] | 4.0e-3 [7167] | 2.7e-4 [9919] | 1.7e-4 | 3.6e-4 |
| Hubbard, mid | 8 | 0.35 | 0.30 [703] | 0.24 [4415] | 0.29 [7167] | 0.30 | 0.30 |
| Hubbard, mid | 16 | 8.6e-2 | 0.15 [2303] | 8.6e-2 [7167] | 8.7e-2 [9919] | 8.6e-2 | 8.6e-2 |
| Hubbard, mid | 32 | 7.1e-4 | 2.3e-2 [7167] | 9.1e-3 [13055] | 1.7e-3 [16575] | 1.2e-3 | 1.5e-3 |
| Hubbard, end | 32 | 1.7e-3 | 9.2e-3 [7167] | 5.1e-3 [13055] | 1.7e-3 [16575] | 1.6e-3 | 1.6e-3 |

**The first limit is the ground state.** On the interleaved Hubbard
chain the ground state at `maxm` 8 and 16 is 6.5e-2 and 1.0e-2 above
the exact energy, and the exact spectrum of that state is already 0.35
and 0.086 of the peak off. We call this the floor of the state. It is
the limit of every expansion, since TASK takes the state as given, and
the expansions go to it from either side: at `maxm=16` they all end
within 0.02 of it, and at `maxm=8` they sit between 0.20 and 0.30, below
it, and move up with more rounds. So where the state is the limit a
round can make the curve worse (the end orbital at `maxm=16`: 6.3e-2
after two rounds and 7.7e-2 after three). On the spin chains the floor is below 5e-3
from `maxm=8` on. The floor follows the energy error of the state, but
not by one factor: it is 5 to 10 times that error on the Hubbard chain
(6.5e-2, 1.0e-2 and 1.0e-4 at `maxm` 8, 16 and 32) and 10 to 150 times
on the spin chains (1.6e-4 to 1.8e-4 at `maxm=8`, 1e-6 at 16).

**The second limit is the tangent space, and it is not special to
couplings beyond the first neighbor.** A middle spin of the
nearest-neighbor Heisenberg chain is 0.25 off at `maxm=16`, where the
floor of the state is 1.5e-4. The J1-J2 chain is 0.095 off there, and still
0.050 off at `maxm=32`. So raising `maxm` converges slowly: from 16 to
32 the tangent space grows three times and the error halves. This is the
spinon continuum, which a one-site change of the ground state does not
hold, as the TASK paper says for the Haldane-Shastry chain.

**The expansion of the code helps by a factor of 1.2 to 3.5.** Its feeds
are the start vector and the first Krylov step only.

**What moves the error is the feed, not the range.** When the expansion
is fed by $H|\alpha\rangle$ of the Ritz vectors that carry the curve,
and repeated, the error falls by 7 to 110 relative to plain TASK
wherever the state is not the limit. Against the code at the same
number of rounds and the same tangent dimension it is 1.35 to 10 times
smaller (J1-J2 at `maxm=16`, two rounds, [7167]: 6.5e-2 for the code,
4.8e-2 and 2.0e-2 for the Ritz feeds; Heisenberg there: 7.1e-2 against
1.5e-2 and 7.1e-3), and a third round gains another 2 to 7. At equal tangent dimension
it also beats a larger `maxm` there: J1-J2 at `maxm=16` with two rounds
[7167] is 2.0e-2 (any range) and 4.8e-2 (two-site), against 5.0e-2 for
plain `maxm=32` [7031]. Where the state is the limit it is the other
way: the Hubbard chain at `maxm=16` expanded to [7167] stays at 8.6e-2,
and plain `maxm=32` [7167] gives 2.3e-2. Selecting at any range against
the two-site complement gains a factor of 1 to 2.5 on the spin chains
and 1 to 1.4 on the Hubbard chain at `maxm=32`.

**The sketched selection is close to the exact one.** Over 5 seeds
(J1-J2, middle site, `maxm=16`, $k=8$) the selection by $k+p$ random
product states gives, after two rounds, 3.7e-2 to 4.8e-2 with $p=2$,
2.9e-2 to 4.0e-2 with $p=10$ and 3.3e-2 to 4.9e-2 with $p=24$, where the
exact SVD gives 3.0e-2. After three rounds it gives 1.5e-2 to 2.9e-2
with $p=2$ and 1.3e-2 to 1.5e-2 with $p=10$, where the exact SVD gives
1.3e-2. So $p=10$ is enough, more does not help, and the spread over
the seeds is 10 to 15 percent of the error. Two fresh solves of the same
ground state differ by more than that (2.0e-2 and 3.0e-2 for the exact
SVD after two rounds). On the Hubbard chain at `maxm=32` the
five seeds give 4.0e-3 to 4.2e-3 with $p=10$ after two rounds, where the
exact SVD gives 3.3e-3, and 1.4e-3 to 1.6e-3 after three, where it gives
1.1e-3.

**`missing_weight` is not the limit here.** It is at rounding for every
one-site operator. For the bond operator $S^z_iS^z_{i+1}$ at `maxm=8` it
is 1.5e-2 of the connected weight, and one round of the code brings it
to 1e-14.

### Does TASK have the gap of the 2026-12-18b hunt

That hunt found that a two-site update never opens a bond across a term
that skips a site. TASK has no such trap in its recursion: it applies
the whole MPO of $H$ inside the tangent space of the ground state, whose
bonds are those of the ground state and not of $B|\mathrm{GS}\rangle$.
The record of that hunt has TASK at 4e-12 on the chain where the sweeps
failed. Two things of TASK are two-site only, though, and both read a
term that skips a site only in part.

- The certificate. The two-site variance is the part of
  $H|\alpha\rangle$ in the complement of two neighboring sites. A term
  on sites $l$ and $l+2$ also puts weight on the complement of three
  sites. We compared the square root of the two-site variance with the
  full residual of the 8 heaviest poles of plain TASK:

  | model | `maxm` 8 | `maxm` 16 | `maxm` 32 |
  |---|---|---|---|
  | Heisenberg | 0.64 to 0.96 | 0.83 to 0.99 | not run |
  | J1-J2 | 0.65 to 0.95 | 0.85 to 0.96 | 0.94 to 0.98 |
  | Hubbard, interleaved | 0.53 to 0.72 | 0.48 to 0.71 | 0.68 to 0.83 |

  The low numbers of the Hubbard chain at `maxm` 8 and 16 are not only
  the skipped site. The variance of the state itself is 0.23 and 0.04
  there, it enters the full residual of every pole, and the difference
  between the full and the two-site number of a pole is 0.4 to 2.7 times
  it. At `maxm=32` the variance of the state is 5.6e-4 and the
  difference of the heavy poles is 2 to 9 times larger, so there the
  two-site number does miss weight of the pole, and it reads 0.7 to 0.8
  of the full one. The cleanest view is the ground state: its two-site
  variance holds 98 to 99 percent of its full variance on the Heisenberg
  chain, 78 to 97 percent on J1-J2 and 68 to 80 percent on the
  interleaved Hubbard chain. So the spread that `TaskPoleWarning` reads
  is low by 10 to 30 percent when terms skip a site, and by more on a
  poor state. Every plain cell of the
  12-site table that is more than 2e-2 off still warns. One kind of cell
  is silent, and for another reason: on the Hubbard chain at `maxm=16`
  on v3, `expand_bonds=16` with two rounds is 3.5e-2 off with a largest
  spread of 0.09 and no warning. There the poles are good eigenstates
  and the state is the limit, which no pole variance sees (see "The
  certificates").
- The expansion. `TangentSpace.expand` takes its directions from the
  two-site complement. In the measurements above the selection at any
  range gained at most a factor of 1.4 on the Hubbard chain, so this gap
  costs little.

### The lead of 2026-11-07: Krylov-limited on long chains

That note said that `expand_bonds` is exact on short chains and gives no
help on long ones, read as a limit of the Krylov space. The first half
is the saturation seen above. The second half was measured on a subgap
pole of a 21-site Wilson chain, which has to be resolved to 1e-5 of the
gap. It does not hold for a lattice chain at `delta=0.1`: on 24 sites
`nkry` 100 and 300 give the same curve in every row of the next table,
and the curve moves with the tangent space.

### 24 sites

The J1-J2 chain of 24 sites, $S^z$ of the middle site, on v3 on one
core. The reference is exact: a Lanczos of 300 steps on the dense vector
of 2^24 entries, with $H$ applied as it is, from the ground state of
`maxm=200` (the same code agrees with the Lehmann sum at 12 sites to
3e-9, and its curve moves by 2e-5 from 200 to 300 steps). "Ritz" is here
a scratch patch of `TangentSpace.expand` that takes the Ritz vectors as
more feeds of its two-site SVD, so it is the code path of step 1 of "The
order of the work", with no dense vector and no sketch. The tangent
dimension is in brackets, then the time of the expansion plus the final
recursion. `nkry=300`; with `nkry=100` every plain and `expand_bonds`
cell is the same to two digits. The rows of `maxm` 16 and 32 and the
extra rounds of `expand_bonds` below ran on a second workstation with
no core pinning, the row of `maxm=64` and the `cutoff=0` runs on D22. So
times compare inside one row, and between `maxm=64` and `cutoff=0`.

| `maxm` | plain | `pad_bonds=2 maxm` | `expand_bonds=16`, 2 rounds | Ritz, $k=8$, 3 rounds | Ritz, $k=16$, 3 rounds | Ritz, $k=16$, 5 rounds |
|---|---|---|---|---|---|---|
| 16 | 0.122 [4285], 4 s | 0.107 [15359], 10 s | 8.8e-2 [31165], 22 s | 7.4e-2 [22589], 30 s | 4.6e-2 [52861], 67 s | 1.1e-2 [107259], 201 s |
| 32 | 8.9e-2 [15227], 12 s | 7.6e-2 [53247], 43 s | 7.3e-2 [52987], 96 s | 4.4e-2 [41435], 113 s | 3.2e-2 [77755], 132 s | 7.3e-3 [141115], 361 s |
| 64 | 4.6e-2 [40350], 25 s | 3.9e-2 [180223], 220 s | 3.2e-2 [93182], 77 s | 1.8e-2 [78766], 100 s | 1.2e-2 [125470], 157 s | 3.7e-3 [203870], 415 s |

What we read from it:

- Plain TASK is 12, 9 and 4.6 percent off at `maxm` 16, 32 and 64. At
  `cutoff=1e-12` it cannot do better by `maxm`: the bonds of the state
  stop at 63, so a larger `maxm` gives the same tangent space. The
  ground state is not the limit here (its energies at `maxm` 16, 32 and
  64 agree to 6e-6).
- With `cutoff=0` the bonds follow `maxm`, and plain TASK keeps
  converging. This is the control that needs no new code:

  | `maxm`, `cutoff=0` | plain, `nkry=100` |
  |---|---|
  | 96 | 2.3e-2 [106463], 43 s |
  | 128 | 1.4e-2 [178685], 83 s |
  | 192 | 6.6e-3 [355966], 209 s |

  The ground states take 14, 24 and 56 s more. So one percent at 24
  sites is reached today by `cutoff=0` and `maxm` 128 to 192, in two to
  four minutes.
- The public call warns in every one of these cells: `TaskPoleWarning`
  flags 20 to 38 of the 44 to 55 lines it checks, with spreads up to
  0.35. So nothing here is silent. The warning names the right cure, a
  larger tangent space, and today no keyword delivers it: `pad_bonds`
  and `expand_bonds` gain a factor of 1.1 to 1.4.
- With Ritz feeds and five rounds the error is 1.1e-2, 7e-3 and 4e-3,
  from every one of the three ground states, in 3 to 7 minutes.
- More rounds of `expand_bonds=16` do not do the same. With three and
  five rounds it gives 7.8e-2 [48223] and 7.1e-2 [75906] at `maxm=16`,
  6.4e-2 [77755] and 5.4e-2 [141115] at `maxm=32`, and 2.9e-2 [125681]
  and 2.2e-2 [204145] at `maxm=64`. At the same rounds and about the
  same dimension the Ritz feeds are 1.7 to 7 times better.
- At equal tangent dimension the order of the directions is: the Ritz
  feeds first (1.1e-2 at 107259, 7.3e-3 at 141115, 3.7e-3 at 203870),
  then the Schmidt directions of the state at `cutoff=0`, 2 to 3 times
  worse (2.3e-2 at 106463, 1.4e-2 at 178685), then those of
  `expand_bonds` and `pad_bonds`, 5 to 7 times worse than the Ritz feeds
  (5.4e-2 at 141115, 3.9e-2 at 180223). Up to about 4e4 states the Ritz
  feeds and the Schmidt directions tie (4.4e-2 at 41435 from `maxm=32`,
  4.6e-2 at 40350 for plain `maxm=64`).
- At equal time the Ritz feeds and plain TASK at `cutoff=0` are close.
  The Ritz runs took 157 s for 1.2e-2 and 415 s for 3.7e-3, the plain
  runs 83 s for 1.4e-2 and 209 s for 6.6e-3. The Ritz runs used
  `nkry=300` for the last recursion and 150 inside the rounds, and
  `nkry` does not move the curve here, so their time can come down by
  about two. This was not timed.
- The error is set by the size of the tangent space, about one percent
  at 1e5 states, which is bonds of 100 to 140. At 16 sites the same
  accuracy took 1e4 states. So what stays modest is the bond dimension
  of the ground state, not that of the space of the excitations.

`CVM_explicit` at `cvm_maxm=128` on 12 frequencies of this chain did not
end in 38 minutes on one core and was stopped, so there is no number for
it. A KPM curve at `kpmmaxm=128` took 89 s, but its Jackson line is not a
Lorentzian, so its largest difference to the exact curve (0.39 of the
peak) says nothing about its accuracy.

The interleaved Hubbard chain of 12 orbitals (24 sites), $c^\dagger_\uparrow$
of a middle orbital, has no exact reference. Two large tangent spaces built in two ways
stand in for it: plain TASK at `maxm=128` [178615] and `maxm=64` with
Ritz feeds, $k=16$ and three rounds [141567]. They agree to 2.3e-3 of
the peak. Both are TASK, so this is a check of convergence and not an
independent reference. The energies of the three states are 8.9e-4 (`maxm=32`) and
2.8e-5 (`maxm=64`) above the one of `maxm=128`. Distance to the plain
`maxm=128` curve:

| `maxm` | plain | `expand_bonds=16`, 2 rounds | Ritz, $k=8$, 3 rounds | Ritz, $k=16$, 3 rounds |
|---|---|---|---|---|
| 32 | 7.1e-2 [15359], 10 s | 4.3e-2 [53247], 42 s | 3.2e-2 [41663], 51 s | 2.0e-2 [78079], 98 s |
| 64 | 3.0e-2 [53247], 41 s | 1.7e-2 [107519], 98 s | 1.2e-2 [92223], 143 s | 2.3e-3 [141567], 233 s |

On this chain a larger `maxm` does keep enlarging the tangent space
(the bonds are at `maxm` up to 128), and the plain call at `maxm=128`
takes 203 s, as much as the rounds at `maxm=64`. So here the two ways
to a tangent space of 1.5e5 states cost the same and give the same
curve.

## What the code has today

- `pad_bonds` pads every bond with the arbitrary completion of a QR. It
  is exact on a short chain with `"full"`. With an int it inflates the
  pole variances and it slowed the Krylov convergence on a Wilson chain.
- `expand_bonds=k` with `expand_rounds` (`TangentSpace.expand`) adds at
  most $k$ columns to $A_l$ and $k$ rows to $B_{l+1}$ per bond, from an
  SVD of the two-site tensors of $P^{2\perp}B|\mathrm{GS}\rangle$ and of
  $P^{2\perp}H\,b$, with $b=PB|\mathrm{GS}\rangle$. A third feed,
  $P^{2\perp}H|\mathrm{GS}\rangle$, is there and off. The state, $E_0$
  and both gauge relations do not change, and the pole variances stay an
  error bar. Each feed costs one two-site variance, and the SVD is of a
  $\chi d\times F\chi d$ matrix for $F$ feeds.
- `missing_weight` and `TaskPoleWarning` are the two numbers of the
  error bar (`.claude/rules/dynamics.md`).
- Controlled bond expansion for DMRG and TDVP is in `pyitensor/cbe.py`
  and `mpscpp3/cbe.h`, with the shrewd selection of its paper. The
  global subspace expansion is `pyitensor/gse.py` and `gse_add_basis`.
  Both act on a state that is being optimized or evolved. Neither is
  used by TASK.
- The sketch of `pyitensor/sketch.py` and `mpscpp3/sketch.h` compresses
  a sum of MPO-MPS products with random product states. Its kernels work
  on plain site arrays, which is also what TASK works on.

## What others have done

Every entry was found by a search on 2026-12-19 and says how far it was
read.

- **TASK.** Kovalska, von Delft and Gleis, arXiv:2510.07279 (version 2
  read in HTML). The tangent space is the one-site one. The error bar is
  the two-site variance, and the text says that the full variance is
  hard to evaluate. The section on generalizations of its supplement (S-1.6)
  names two and builds neither: excitations on $n$ sites, at a cost of
  $\chi^3d^nD_W$, and an "expanded projector" made of isometries with
  enlarged bonds, for states of low entanglement such as AKLT, which the
  authors expect to be the better of the two. The expansion of this plan
  is that second one. Their lattice runs use 500 to 3000 multiplets (198 for
  an impurity model), so the paper says little about modest bond
  dimension. Its public code, MPSKitTaSK.jl (Apache 2.0, README read),
  names no expansion.
- **Controlled bond expansion.** Gleis, Li and von Delft,
  arXiv:2207.14712 (DMRG) and arXiv:2208.10972 (TDVP), already mirrored
  in `cbe.py`.
- **The randomized SVD in place of it.** McCulloch and Osborne,
  arXiv:2403.00562 (read in HTML). They take the range of the expansion
  tensor by multiplying it with a random matrix of $k+p$ columns, with
  $p=10$, at a cost of $d\,D_W\,k\,\chi^2$, and one QR. They argue that
  the projection on the complement of the second site is not needed, and
  that an expansion before the update fails for long-range couplings
  where a mixing after it works. The reply of Gleis, Li and von Delft,
  arXiv:2501.12291 (abstract read), accepts the randomized SVD and keeps
  the projection. For TASK the projection has a plain meaning, see "The
  algorithm".
- **The tangent space and beyond.** Haegeman, Osborne and Verstraete,
  arXiv:1305.1894 (abstract), and Osborne and McCulloch,
  arXiv:2408.17117 (abstract), which extends the excitation ansatz to a
  larger support and to several particles. White, arXiv:2509.06241
  (search summary only), an excitation ansatz built on finite-size DMRG
  in a non-orthogonal gauge. Schmidt and Carusotto, arXiv:2607.05269
  (abstract): the tangent space of a finite MPS can be complete in one
  particle-number sector and deficient in another, read off the Schmidt
  ranks per sector. Yang and coworkers, arXiv:2611.23975 (abstract): the
  Chebyshev recursion inside the tangent space of a tree network. It
  shares the projection of TASK, so it does not remove the second limit
  above.
- **Randomized range finders on MPS.** Camano, Epperly and Tropp,
  arXiv:2504.06475, the sketch of `sketch.py`. Al Daas and coworkers,
  arXiv:2110.04393 (abstract): randomized rounding of tensor trains,
  with the largest gain for a sum of them. Two later papers on adaptive
  and linear-scaling sketches of tensor trains, arXiv:2511.03598 and
  arXiv:2603.11009, are known to us from the search summary only.
- **Code to mirror.** MPSKit.jl (MIT) has `OptimalExpand`, which the
  expansion of the code already follows, and `RandExpand`, which adds
  random directions of the two null spaces and does not look at $H$.
  ITensorMPS.jl has `expand` with `alg="global_krylov"`, the subspace
  expansion of Yang and White that `gse.py` mirrors. block2 is GPL and
  names no bond expansion in its README. The DMRG module of TeNPy (module page read) has
  a mixer and no controlled or randomized bond expansion. We found no code, of any license, that expands a tangent
  space for a spectral function. So there is nothing to mirror beyond
  what `task.py` and `sketch.py` already follow.

## The algorithm

The idea is the following. A vector that TASK needs and does not hold
has a part outside the tangent space. At every bond this part is a
matrix between the left sites and the right sites. Its leading left
singular vectors are the columns that $A_l$ lacks, and its leading right
singular vectors are the rows that $B_{l+1}$ lacks. We do not form the
matrix. We multiply it with a few random product states and take the
range of the samples. The vectors that we feed are the residuals of the
Ritz vectors that carry the curve, and we repeat.

### What is outside the tangent space

Let $K_l$ be the projector on the kept space of the sites up to $l$, the
span of $A_1\dots A_l$, and $R_l$ the projector on the kept space of the
sites after $l$, the span of $B_{l+1}\dots B_N$. The discarded space of
site $l$ is $\mathcal D_l=K_{l-1}\otimes 1_l-K_l$. These projectors
resolve the identity,

$$1=|\mathrm{GS}\rangle\langle\mathrm{GS}|+\sum_{l}\mathcal D_l\otimes 1_{>l},$$

and each term splits in two with $R_l$. The part
$\mathcal D_l\,\phi\,R_l$ of a vector $\phi$ is its tangent tensor at
site $l$. The rest,

$$M_l(\phi)=\mathcal D_l\,\phi\,(1-R_l),$$

is outside the tangent space, at any range, meaning that

$$\sum_l\lVert M_l(\phi)\rVert^2=\lVert(1-P-P_{\mathrm{GS}})\phi\rVert^2 .$$

The two-site complement that the code uses is the part of $M_l$ whose
right factor is discarded at site $l+1$ and kept beyond it. A term of
$H$ that skips a site puts weight in the rest. There is a mirror form
$N_l(\phi)=(1-K_l)\,\phi\,\mathcal D'_{l+1}$ with the discarded space of
the right isometries. The left singular vectors of $M_l$ are the new
columns of $A_l$ and the right singular vectors of $N_l$ are the new
rows of $B_{l+1}$.

Removing $R_l$ is the projection that McCulloch and Osborne drop for
DMRG. Here it has a plain meaning: the weight in $\mathcal D_l\,\phi\,R_l$
is already a tangent vector, so a direction chosen for it adds nothing
that the feed asks for.

### What is fed

- $O|\mathrm{GS}\rangle$ for every start operator ($B$, and $A^\dagger$
  for a pair that is not adjoint). This is the feed that brings
  `missing_weight` to zero. It is in the code.
- $H|q\rangle$ for tangent vectors $q$. The code feeds $q=b$, the first
  Krylov vector. The new feed is the Ritz vectors $|\alpha\rangle$ of
  the lines that carry the curve, the same poles that the variance check
  reads (`taskdmrg.checked_poles`; the 8 heaviest in our runs). The part of
  $H|\alpha\rangle$ outside the tangent space is the residual of the
  pole, so this feed adds the directions in which the heavy poles are
  not yet eigenstates. This is the step of a Davidson iteration, made on
  the space and not on one vector.

Each feed is scaled by the norm of its part outside the space, and a
feed below `EXPANSION_FLOOR` of its vector is dropped, as today.

### The sketch of one feed

A feed is an MPO applied to a ket. The ket is the state in its
mixed-gauge form or a tangent vector, which is an MPS of bond dimension
$2\chi$ with the site tensors $\begin{pmatrix}A_l&T_l\\0&B_l\end{pmatrix}$.
In the layout of `sketch.py` this is one term $(W,x)$.

1. Draw $k+p$ random product states on the chain, with
   `sketch.random_states`. They are real when the tangent space is in a
   real gauge.
2. Sweep from the right with `sketch.left_site` on the mirrored arrays.
   This gives, at every bond, the feed contracted with the random states
   on the sites to its right: an array of $k+p$ samples, the ket bond
   and the MPO bond.
3. Sweep from the left. At bond $l$, `sketch.carried` and
   `sketch.sample` give the samples
   $Y_l=\phi\,\Omega_l$ in the basis (kept left space of bond $l-1$) x
   (site $l$), with the bra already expanded on the bonds before $l$.
   Subtract the part along the kept right space, which is the one-site
   image $y_l$ of the feed times the overlaps of $B_{l+1}\dots B_N$ with
   the random states. Project out the columns of $A_l$, twice.
4. Stack the samples of all the feeds side by side and take a thin SVD.
   The $k$ leading left singular vectors above the floor are the new
   columns $U_l$. Then `sketch.project` with the isometry
   $[A_l,U_l]$ gives the left carry of the next bond.
5. The mirror sweeps give the new rows $V_l$ of $B_{l+1}$. For these
   the exact basis is on the right and the sketch on the left, which is
   the orientation of `sketch.py` as it is. The sweeps for $U_l$ use the
   same kernels on the mirrored chain.

This is the range sweep of the sketch with one change: the new isometry
is not the $Q$ of the samples alone, it is the old isometry with the new
columns next to it. A direction added on bond $l$ is seen at bond $l+1$
through the expanded bra, as in the code, and this is what lets a
direction that spans three or more sites enter.

**How many samples.** $k+p$ per feed, with $p=10$, the value of
`sketch.OVERSAMPLING_MIN` and of McCulloch and Osborne. It is not the
$1.5\chi$ of the compression, since we want $k$ directions and not the
whole range. Measured above: $p=2$ is 1.2 to 2.2 times worse than the
exact SVD, $p=10$ is 1.0 to 1.45 times, and $p=24$ gives little more.

**The random states.** One generator per public TASK call, seeded with
0, as the rule of `.claude/rules/pyitensor.md` asks: a call repeats to
the bit, and the rounds of one call draw different states.

### The expanded basis

The new directions enter exactly as in `TangentSpace.expand`:

- $A_l\to[A_l,U_l]$ and $B_{l+1}\to[B_{l+1};V_l]$;
- $B_l$ gets zero columns, $A_{l+1}$ zero rows, and $C_l$, $C_{l+1}$
  zeros.

$U_l$ is orthogonal to $A_l$ after two projections and a QR, so
$[A_l,U_l]$ is an isometry to rounding, and the same for the rows. The
state has zero weight on the new directions, so the state, $E_0$ and
both gauge relations do not change. The old tangent space is inside the
new one: the part of an old $T_l$ along $U_l$ becomes a tensor at site
$l+1$ on the new rows, which is orthogonal to $A_{l+1}$ because that has
zeros there.

The Krylov recursion is then the one of today, in a fixed vector space
with an orthonormal basis. The sketch decides which directions are
added and nothing else. So the recursion is exact inside the expanded
space, the weights of an adjoint pair stay positive, their sum can only
grow, and a bad draw costs accuracy and never correctness. The real
gauge is kept by real random states, and a complex feed on a real basis
is split in its real and imaginary parts, as today.

### Rounds and the stop

1. Round 1: the feeds of the code, $O|\mathrm{GS}\rangle$ and $H\,b$.
2. Round $r>1$: a Lanczos of `nkry` steps in the current space, the Ritz
   vectors of the lines that carry the curve, and the expansion fed by
   them.
3. Stop when the curve on `es` moved by less than a tolerance between
   two rounds, when a round adds nothing, at the cap of rounds, or at
   `MAX_PADDED_DIMENSION`.

Each round adds up to $k$ to every bond, so after $R$ rounds the bonds
are $\chi+Rk$ at most.

## The cost

$N$ sites, bond dimension $\chi$ of the state, local dimension $d$, MPO
bond dimension $D_W$, $k$ directions and $p$ extra samples, $F$ feeds
per round.

| step | cost |
|---|---|
| one application of $P(H-E_0)P$ (today) | $N(\chi^3dD_W+\chi^2d^2D_W^2)$ |
| one two-site feed of the code | $N(\chi^3d^2D_W+\chi^2d^3D_W^2)$ |
| the SVD of the code, per round | $N\chi^3d^3F$ |
| the sketches of one feed, two sweeps | $N(k+p)\,\chi\,d\,D_W(\chi+D_W)$ |
| the exact left carry and the one-site image of one feed | $N\chi^3dD_W$ |
| the SVD of the samples, per round | $N\chi d\,F^2(k+p)^2$ |

So a sketched feed costs about one more application of $H$, and what
depends on the samples is quadratic in $\chi$ and linear in $D_W$ as
long as $D_W<\chi$. Against the two-site feed this gains a factor of
about $d$, and the term $\chi^2d^3D_W^2$ goes away, which matters for
$d=4$ and for a long-range MPO at small $\chi$.

At modest bond dimension this is not where the time goes. A round runs
`nkry` applications of $H$ in a space whose bonds have grown, and $F$ is
about 10. On the 24-site chain at `maxm=32` and $k=16$ the expansions of
five rounds, with their four intermediate recursions, took as long as
the final recursion of 300 steps (182 s and 179 s on one core, against
12 s for the plain call), because the bonds grew from 32 to at most 112
and the tangent space from 15227 to 141115. The honest cost of the
method is that of a TASK at bond dimension $\chi+Rk$. What it buys is
that these bonds are chosen for the excitations. At 24 sites this is
worth a factor of 2 to 3 in the size of the tangent space against the
same bonds from the ground state at `cutoff=0`, and about nothing in
time.

## The certificates

There are three numbers to give the user, and two of them are new.

- **`missing_weight`**, as today. Round 1 brings it to rounding.
- **The change of the curve between the last two rounds**, relative to
  its peak. In the 16-site runs, over the 48 pairs of rounds where the
  state is not the limit, the change from round $r$ to $r+1$ was 0.30 to
  1.3 times the error of round $r$, with a median of 0.81 (J1-J2:
  5.4e-2 for an error of 6.2e-2, 1.2e-2 for 2.0e-2, 2.7e-4 for 4.1e-4).
  So the error of round $r$ is at most about 3 times the change, and the
  returned curve of round $r+1$ is better than that. This is the
  certificate that says the expansion is enough. On the 24-site chain
  the change from round 3 to round 5 was 0.92 to 1.06 times the error of
  round 3, for the three ground states. The Krylov stop of the cluster
  route (`TASK_TOL`) has the same shape.
- **The floor of the state.** The change between rounds does not see it:
  on the Hubbard chain at `maxm=16` the change falls to 9e-3 while the
  error stays at 8.5e-2 (a ratio of 0.1 to 0.5 in the cells where the
  state is the limit). The expansion can compute what is needed:
  the part of $H|\mathrm{GS}\rangle$ outside the tangent space, the
  third feed of the code, whose norm is the residual of the state. A
  lowest Ritz energy below zero is a second, free sign, since it proves
  a state below $E_0$ (the cluster route reads it already). We have no
  rule yet that turns the residual of the state into a bound on the
  curve: in the 16-site cells the floor is 5 to 150 times the energy
  error of the state. This has to be measured before it warns, and until
  then the honest check is a second call at a larger `maxm`.

The pole spread stays, with two remarks. The largest spread of a heavy
pole did not follow the error in the expanded runs (it stays between
0.13 and 0.35 while the error falls by 10 to 100), so it cannot say
that the expansion is enough. And the two-site variance reads low when
a term skips a site, by 10 to 30 percent in our runs. The full residual
of a pole can be had in two ways: exactly, as
$\lVert H\alpha\rVert^2-\lVert PH\alpha\rVert^2-|\langle\mathrm{GS}|H|\alpha\rangle|^2$
with $H$ shifted by $E_0+\omega_\alpha$, at $N\chi^3dD_W^2$ per pole,
or as the norm of the sketched samples, which is linear in $D_W$. The
second one was checked on the dense vectors of 16 sites (12 heavy
poles of the J1-J2 chain at `maxm=16`, 3 seeds): the squared residual
read from the norms of the samples is 0.65 to 2.0 of the exact one with
5 samples, 0.87 to 1.09 with 20 and 0.91 to 1.09 with 80. On the
Hubbard chain at `maxm=32` it is 0.93 to 1.21 with 20 samples. So the 18
samples that the expansion draws for a fed pole also give its squared
residual to about 20 percent.

## Conserved sectors

TASK works on dense arrays on every backend, and the expansion of the
code has no charge blocks. With an exact SVD of a feed of definite
charge this mixes only degenerate directions. A sketch mixes more: the
random states have no charge, so the samples of two left charges are
correlated and their singular vectors mix the charges. The tangent space
is still a valid one and the poles are still variational, but $PHP$ then
connects the sectors, part of the added dimension is wasted and a
multiplet can split.

The cure is cheap because the rows of the samples keep their charge: the
feed is block diagonal in the charge of the left block. So we cut the
sample matrix in its row blocks, take one SVD per block, and order the
singular values over the blocks. This needs the charge of every state of
a bond. `"python"` in a sector has it in its grading, and v3 holds it in
its QN indices. For dense storage it can be computed from the charge
operator on the bond. The first version can run without blocks,
as the code does today, and the blocks come when a symmetric chain shows
a split multiplet.

## The three backends and the GPU

- **`"python"`, v3 and `julia_live` are one code.** TASK is
  `pyitensor/task.py` on exported site arrays for all three, so the
  expansion is written once, in Python, next to `TangentSpace.expand`.
  `mpscpp3/sketch.h` is not needed: there is no TASK in C++ to call it.
  `julia_live` gets it through `mpsjulialive/arrays.jl` as it gets
  `expand_bonds` today, and one test there is enough.
- **The kernels of `sketch.py` that are reused**: `random_states`,
  `left_site`, `carried`, `sample`, `project` and `_qr`, on the site
  arrays and on their mirror. `compress_sum_norms` gives the sketched
  norm of a residual. New code is the block form of a tangent vector,
  the two projections, the stacking of the feeds and the rounds.
- **The array namespace.** Every new function takes `xp = backend.xp()`
  once, moves nothing to the host but the singular values and the small
  matrices, and writes no array in place. The random states are drawn on
  the host from a NumPy generator and moved once, as `sketch.py` does.
  The QR and the SVD of the samples are small ($\chi d$ by $F(k+p)$) and
  run on the host, like the gauge sweeps.
- **The device kernels.** `TangentSpace.expand` drops the padded kernels
  (`_Padded`) after an expansion, so the recursion in an expanded space
  runs eager on a device today. The expanded arrays are in gauge, so the
  padded copies can be rebuilt after the last round (zero padding is
  exact, and nothing is padded before `mixed_gauge`). The sketch sweeps
  go inside `_device_kernel` with the bonds in buckets of
  `KERNEL_BOND_STEP`, and the number of samples is fixed per call, so a
  kernel compiles once.

## The tests

Physics only, each against a reference computed in the test.

- **ED, two models, 14 to 16 sites** (dense Lanczos reference): the
  J1-J2 chain at `maxm=16` and the interleaved Hubbard chain at
  `maxm=32`, where plain TASK is several percent off and the state is
  not the limit. The expanded curve is within a bound taken from the tables above
  with a margin, over 3 seeds of the sketch, and three times the change
  between the last two rounds is above the true error of the round
  before.
- **The invariants**: the state and $E_0$ do not move, the sum of the
  weights of an adjoint pair does not fall from round to round, and a
  chain whose bonds are saturated does not move at all.
- **The floor**: there is no rule yet to test. Until there is one, the
  test is the limit itself: on the Hubbard chain at `maxm=16` the curve
  of a call at `maxm=32` is further away than the certificate of the
  rounds, which pins that this certificate is not an error bound.
- **A second backend at about 30 sites**: v3 against `"python"` on a
  J1-J2 chain of 28 sites at `maxm=32`, the two curves within the sum of
  their two certificates (full suite only, with a 16-site case in the
  default suite).
- **A paper benchmark**: the Haldane-Shastry chain of the TASK paper,
  with $1/r^2$ couplings, whose spectrum is known exactly and whose MPO
  is long-range, at a `maxm` far below the 700 multiplets of the paper.
  It tests both goals at once. It is the heavy test and goes to the full
  suite.

The 12-site cases are not tests of the expansion, since there it fills
the space.

## The order of the work

0. **The baseline, with no new method.** The text of `TaskPoleWarning`
   and the guide say `cutoff=0` and a larger `maxm` first. The same
   24-site table is run at 32 and 48 sites, for the J1-J2 and the native
   and interleaved Hubbard chains, against the split real-time evolution
   as the reference. It says how the tangent space that one percent
   needs grows, and whether step 1 is worth its code.
1. **Ritz feeds in the two-site expansion of the code.** `expand()`
   already takes a tangent vector as a feed (the "krylov" feed), so this
   is a list of vectors and a loop of rounds in `correlator_poles` and
   `spectrum_from_arrays`. It was run as a scratch patch for the 24-site
   table. It gives the whole gain measured at 24 sites and needs no
   sketch.
2. **The certificate of the rounds and the floor of the state**, with
   the measurement that calibrates the floor on more than five cells.
3. **The sketched selection at any range**, checked against step 1 on
   the same states: same error within the spread of the seeds, lower
   cost at $d=4$, and the gain of the range on the spin chains.
4. **The full residual of a pole** next to the two-site variance, and
   the decision whether `TaskPoleWarning` reads it.
5. **Charge blocks**, the device kernels, the guide lines and the row of
   the tests in `capabilities.py`.

Steps 1 and 2 are for Opus. Step 3 holds one derivation that is easy to
get wrong, the carry with the expanded bra on mirrored arrays, and its
review goes to a second agent that gets the code and not this note.

## Can this reach the two goals

**The first goal, cheap beyond the first neighbor: by its cost formula
TASK has it already, and we did not measure it.** One Krylov step is one
application of the MPO inside the tangent space,
$N(\chi^3dD_W+\chi^2d^2D_W^2)$, with nothing two-site in it. It is
linear in $D_W$ while $dD_W<\chi$, and the second term leads beyond
that, which is the case of a long-range MPO at small `maxm`. Every run
of this note has an MPO bond of 8, so a chain with long-range hopping is
still to be timed. The expansion adds about one application per feed.
What a term that skips a site changes for sure is the bond dimension
that the state needs, as on the interleaved chain.

**The second goal, stable at modest bond dimension: in part, and
neither the sketch nor the expansion is what decides it.**

- What decides the error, wherever the state is good, is the size of
  the tangent space. One percent at a bulk site takes about 1e4 states
  at 16 sites and 1e5 to 2e5 at 24 sites, bonds of 100 to 190, whether
  the space is built from the Schmidt directions of the state or from
  Ritz feeds. The directions of `expand_bonds` need more: they are still
  2 to 5 percent off at 1.4e5 to 2e5 states. So what can stay modest is the bond dimension of the
  ground-state solve, not that of the space of the excitations.
- The cheapest way to such a space needs no new code: `cutoff=0` and a
  larger `maxm`. On the 24-site J1-J2 chain it gives 1.4e-2 in 83 s and
  6.6e-3 in 209 s, where the default `cutoff=1e-12` stalls at 4.6e-2
  for every `maxm` from the default 64 on, with a warning. The warning of TASK names a smaller cutoff
  already. This is the baseline that any expansion has to beat.
- The expansion with Ritz feeds beats it by a factor of 2 to 3 in the
  number of tangent vectors, and by about nothing in time. It is 1.7 to
  7 times better than more rounds of `expand_bonds`, which stall. So it
  is worth building for three cases: a chain long enough that the memory
  of the Krylov basis or `MAX_PADDED_DIMENSION` is the limit, a state
  whose bonds cannot be raised (a state that was handed in, a promoted
  sector state, a product state, the cases `expand_bonds` was made for),
  and a ground-state solve that is itself the expensive step. It is not
  a new level of accuracy.
- The sketch is one step further from deciding anything. Its selection
  is close to that of the SVD (1.0 to 1.45 times its error), it reaches
  beyond two sites (a factor of 1 to 2.5 on the spin chains at 16
  sites), and it costs about $d$ times less per feed. At these bond
  dimensions the selection is a small part of the time.
- How the size of the space grows beyond 24 sites was not measured.
  From 16 to 24 sites it grew by ten, faster than $N^2$, and the cap
  `MAX_PADDED_DIMENSION` of 4e6 is then close. This is the real limit
  for a continuum: at a resolution `delta` every eigenstate that carries
  weight needs its own directions, in any tangent space.
- Where the state is the limit, no expansion helps, and a round can
  move the curve away from the exact one. On the interleaved Hubbard
  chain at `maxm` 8 and 16 the spectrum of the truncated state is itself
  35 and 9 percent off at 16 sites. The cure is a larger `maxm`, or
  sites that hold both spins (`Spinful_Fermionic_Chain_Native`), where
  an older TASK measurement had 8e-3 against 3.5e-2 at equal `maxm`
  (`.claude/rules/kondo.md`). The certificate of the rounds does not see
  this limit.

**Which route would beat it.** For a line or a few lines on top of a
gap (a magnon, a bound state, a subgap state) nothing needs to: this is
where the tangent space is small and right. For a broad continuum at a
small `delta` on a long chain, a method whose cost does not follow the
number of eigenstates in the window is the better one. That is the
real-time evolution, where the bond dimension follows the time
$1/\delta$ and not the level count, with the split step for the terms
beyond the first neighbor, and `CVM_explicit` for a few frequencies with
its own certificate, at a cost that was above 38 minutes for 12
frequencies in our one test. A sensible division is TASK, plain at
`cutoff=0` or with rounds, at the sizes measured here and for sharp
lines at any size, and the time evolution for continua on long chains.
The 32 to 48 site benchmark that would draw this line needs the split
evolution as its reference, so it is the first joint test of the two
routes.

## Decisions for the author

Each item is a pick list. The first option is the one we would take.
Items 2 to 7 are open only if item 1 goes beyond its first option.

**1. What to build.**

- The text of step 0 now, and the Ritz feeds in the two-site expansion
  with the certificate of the rounds: inside the `maxm` of 16 to 64 that
  was asked for it is the only route that reached one percent at 24
  sites (1.1e-2 from `maxm=16`, where plain TASK stays at 4.6 to 12
  percent), with 2 to 3 times fewer tangent vectors than `cutoff=0`,
  for about a hundred lines in `task.py`. In time it only ties with
  `cutoff=0`, on the one model that was timed.
- The text of step 0 only, and the benchmark at 32 to 48 sites decides
  the rest: one percent at 24 sites today with no new code, but at
  `cutoff=0` and `maxm` 128 to 192, outside the range that was asked
  for, and with 2 to 3 times more tangent vectors.
- All the steps of "The order of the work": also the sketched
  selection at any range, for a measured gain of 1 to 2.5 on the spin
  chains and a cheaper feed at $d=4$.

**2. How it is asked for.**

- `expand_bonds=k` keeps its meaning and `expand_rounds="auto"` runs
  the rounds with Ritz feeds until the curve stops moving: no new
  keyword, and the old calls do not move.
- A new keyword `expand_tol` for the stop, with `expand_rounds` as the
  cap: the tolerance is explicit, as the package rule on tolerances
  asks.
- Ritz feeds for every `expand_rounds` above 1: simplest, and every
  result with `expand_rounds=2` or more changes, with an entry in the
  ledger.

**3. Whether it runs unasked.**

- Opt-in, and `TaskPoleWarning` names it as the cure: no result changes
  and no call gets slower.
- When the pole check flags a line, TASK runs the rounds and warns
  naming the switch: the default is then converged where the tangent
  space is the limit, at 17 to 50 times the time of the plain call for
  five rounds, and where the state is the limit a round can move the
  curve away from the exact one.

**4. What `TaskPoleWarning` reads.**

- The two-site variance as today, and the change between rounds as the
  certificate of an expanded call: nothing moves for plain calls.
- The full residual in place of the two-site variance: a spread that is
  not low by 10 to 30 percent when terms skip a site, at a cost
  quadratic in $D_W$ per checked pole, or linear with the sketched norm,
  and more calls warn.

**5. The floor of the state.**

- Measure a rule for the floor first, then warn naming `maxm` above
  it: honest, and the cure is a keyword the user knows.
- Also relax the state inside the expanded space (a Rayleigh-Ritz step
  on the state plus its tangent space): it may lower the floor without a
  larger `maxm`, and it is a new method with its own validation.

**6. Conserved sectors.**

- No blocks in the first version, as `expand_bonds` today: least code,
  and a split multiplet is possible.
- Row blocks from the start: the tangent space keeps the charge, and it
  needs the bond charges on all three backends.

**7. The paper benchmark.**

- The Haldane-Shastry chain of the TASK paper at modest `maxm`: a
  long-range MPO and an exact spectrum.
- The Heisenberg chain of 64 sites of the same paper at fixed momentum:
  nearest-neighbor only, and it needs a momentum-resolved start vector.
