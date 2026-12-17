# Polynomial methods for the shells of the NRG

This folder is a feasibility study, not a method of the library. We ask
whether a polynomial method can replace the full block `eigh` of the
exact-shell NRG of `src/dmrgpy/nrgspectral.py`. The candidates are the
kernel polynomial method (KPM), density-matrix purification (SP2) and
Chebyshev-filtered subspace iteration (ChFSI). The answer is no, at the
sizes we measured, on one core and on the RTX A2000 of D22. The KPM of
the discarded poles is accurate, and the low rank of the density matrix
makes it cheap in vectors. Still, at best it ties in cost with the
exact work it would replace, and it adds an error.
Two exact savings came out on the way (see "Exact savings"). The
larger one is a tridiagonal route that never forms the discarded
eigenvectors. It saves 22 to 28% of the `eigh` of the two-channel step,
and nothing for one channel. No library file changed.

## Where the time goes

Let us first see what a shell costs. As a reference we take the hub
cluster of `../impurity_cluster_nrg/ladder.py`: six orbitals, one tip,
$\Gamma=0.02$, $D=0.5$, $\Lambda=2$, 40 Wilson sites, at $T=0$ and
keep 3000. One core of D22 (i5-12600K, BLAS on one thread) runs the
lean `spectral_poles` in 35.4 s, with 1.26 GB stored. The block `eigh`
takes 23.1 s of it (65%), and `_carry`, the change of basis of the
operators, 7.0 s (20%). Building the blocks and the site operators
takes 1.1 s, and the backward pass with the poles about 4 s.

A shell holds about 12000 states in about 70 blocks (Q, 2Sz). The
largest blocks have dimension 760 to 970, and about a quarter of each
block is kept. One shell costs 0.56 s of `eigh` and 0.17 s of carry.
So the target is the `eigh`. It does two jobs. It gives the kept
states, which the next shell is built from, and it gives the
discarded states, which carry the poles of the shell. We split the
question in the same way:

- (a) the kept states without the full `eigh`: SP2 or ChFSI, then an
  `eigh` inside the kept subspace;
- (b) the poles of the discarded states by a KPM, without their
  eigenvectors;
- the two-channel step, with 16 local states, where only 1/16 of the
  states are kept and the polynomial methods should do best.

## The poles of one shell as a Green's function

We now write the $T=0$ contribution of one shell $n<N$ in a form a KPM
can evaluate. In a block, $|k\rangle$ are the kept eigenstates and
$|d\rangle$ the discarded ones, with energies $E_k$ and $E_d$. At
$T=0$ the full density matrix of shell $n$ lives on its kept states
only, $R^n=\sum_{kk'}R_{kk'}|k\rangle\langle k'|$ with
$\mathrm{Tr}R^n=1$. This is the structure of `_lean_poles`. For a tip
operator $X$ the electron part of the shell is

$$A^e_n(\omega)=\sum_k\sum_d \langle k|X^\dagger|d\rangle
\langle d|XR^n|k\rangle\,\delta(\omega-E_d+E_k),$$

and the hole part is the same with the roles of the two blocks
exchanged. The last shell takes every pair and stays exact.

The key step is that the sum over $d$ is a Green's function of the
block Hamiltonian $H$ restricted to the discarded space. With
$P_D=1-P_K$ and $P_K=\sum_k|k\rangle\langle k|$,

$$A^e_n(\omega)=\sum_k \langle k|X^\dagger P_D\,
\delta(\omega+E_k-H)\,P_D X R^n|k\rangle ,$$

since $H$ commutes with $P_D$. This needs the kept eigenvectors only,
meaning that the discarded eigenvectors are never formed. The Chebyshev
expansion of the delta function on the whole block spectrum
$[E_{\min},E_{\max}]$ (Weisse et al.) gives the moments

$$\mu_m^k=\langle\varphi_k|T_m(\tilde H)|\chi_k\rangle,\qquad
\varphi_k=P_DX|k\rangle,\quad \chi_k=P_DXR^n|k\rangle .$$

The interval must hold the whole block, kept states included, since a
kept state outside it makes $T_m$ grow without bound.

There is one recursion per $k$ in this form, about 3000 per shell. The
way we avoid this is by the low rank of $R^n$. We write
$R^n=\sum_r p_r|v_r\rangle\langle v_r|$ with $p_r\ge 0$. Then
$\chi_k=\sum_r p_r\langle v_r|k\rangle\,\psi_r$ with
$\psi_r=P_DX|v_r\rangle$, and the recursion runs on the $\psi_r$ only.
At each step we take the overlaps with every $\varphi_k$, one product of
size (block dimension) times (kept states) per vector. Cutting the
$p_r$ below `rcut` is the only approximation besides the number of
moments $M$. It drops a weight of at most $\sum_{p_r<\mathrm{rcut}}p_r$
times $\Vert X\Vert^2$.

The pole energy is $E_d-E_k$, so each $k$ has its own shift. We do not
shift the expansion. The KPM gives a density in $x=\omega+E_k$ on the
$2M$ Chebyshev nodes $x_j$, and we read it as pseudo-poles at
$\omega_j=x_j-E_k$ with weights $W_{jk}=\sum_m C_{jm}\mu_m^k$, a
discrete cosine transform. These pseudo-poles go into the binning and
the log-Gaussian broadening of `nrgspectral` unchanged. The weight
$\mu_0^k$ is exact.

The kernel matters. With the plain truncation the pseudo-weights
oscillate in sign and reach small $|\omega|$. There the log-Gaussian of
width $b|\omega|$ amplifies them roughly as $1/|\omega|$, and the error
does not converge in $M$. On the Anderson level it is 0.1 to 10 times
the peak of a shell, and 6% of the total peak with every shell at
$M=64$. The Jackson kernel makes the weights positive, and the error
converges.

## Accuracy against the number of moments

We compare the broadened curve of a shell by KPM with the curve of its
exact poles, both log-Gaussian with $b=0.5$. The error is the largest
difference over $\omega$, in units of the peak of that shell. The
"total" error puts every shell $n<N$ by KPM and the last shell exact,
in units of the peak of the total curve. At the same bins, the sum of
the exact shell curves equals `spectral_poles` to 2e-16.

Note that the binning of `nrgspectral` at 200 bins per decade has its
own error, 1e-3 to 5e-3 of the peak of a shell, measured against ten
times more bins. At 2000 bins per decade it is 1e-4 to 5e-4. We compare
at 2000 per decade, so that we see the KPM and not the bins. At the
default 200 per decade the total error stops at 2e-3 to 2.4e-3 from
$M=128$ or 256 on, which is the binning, and $M=64$ adds to it: 3.0e-3
on the Anderson level and 5.3e-3 on the hub at keep 3000.

Shell $n$, Jackson kernel, `rcut` = 1e-6 (error in units of the peak of
the shell):

| model, keep | shell | $M=64$ | $M=128$ | $M=256$ | $M=512$ |
|---|---|---|---|---|---|
| Anderson, 800 | 30 | 3.9e-3 | 1.2e-3 | 6.8e-4 | 4.7e-4 |
| hub, 1200 | 10 |  | 8.4e-4 | 1.1e-4 | |
| hub, 1200 | 30 |  | 1.3e-3 | 4.9e-4 | |
| hub, 3000 | 3 | 2.9e-2 | 2.8e-3 | 1.9e-3 | |
| hub, 3000 | 15 | 3.0e-3 | 9.1e-4 | 3.7e-4 | |
| hub, 3000 | 30 | 2.6e-3 | 8.3e-4 | 3.7e-4 | |

The large error of shell 3 at $M=64$ is at $|\omega|$ = 3e-4 of the
scale of the shell, far below its weight. In units of the total peak it
is 3e-5.

Every shell by KPM, in units of the total peak:

| model, keep | $M=64$ | $M=128$ | $M=256$ | rank of $R^n$ per shell at `rcut` = 1e-6 |
|---|---|---|---|---|
| Anderson, 800 | 1.4e-3 | 6.7e-4 | 2.9e-4 | 47 on average |
| hub, 1200 | 3.5e-3 | 8.3e-4 | 3.0e-4 | 62 on average, 108 at most |
| hub, 3000 | 2.9e-3 | 8.0e-4 | 1.4e-4 | 62 on average, 108 at most |

So $M=128$ gives 1e-3 of the total peak, and $M=256$ gives 1.4e-4 to
3e-4. The
cut of $R^n$ costs nothing that we can see. At keep 3000 and $M=128$,
`rcut` = 0, 1e-8 and 1e-6 give 8.1e-4, 8.1e-4 and 8.0e-4, with 2755, 122
and 62 vectors per shell. Treating the eight lowest discarded states of
each block exactly, as a guard, changes nothing. For scale, in shells
15 and 30 at keep 3000 the weight of the shell sits at 10 to 16
$\omega_n$, the cut at 11 $\omega_n$ and the top of the block at 17
to 18.5 $\omega_n$, so the expansion covers a window only somewhat
wider than the weight.

## (a) The kept states without the full `eigh`

The question is whether the kept states of a block are cheaper to get
than all its states. We timed, on the three largest blocks of shells
2, 3, 15 and 30 at keep 3000 (dimension 756 to 968, 213 to 274 kept,
gap at the cut 2e-4 to 2e-3 of the spread):

- SP2 purification, the trace-correcting choice of Niklasson, to
  idempotency, then an `eigh` in the kept subspace: 40 to 53 products,
  0.8 to 1.4 s, 10 to 14 times the `eigh` of the block. One of two
  blocks with the same spectrum did not settle in 200 steps.
- ChFSI (Zhou et al.), filter degree 8 or 16, a guard of 10% more
  vectors, Rayleigh-Ritz on the filtered space, with the structured
  apply below: 100 to 217 applies, 0.7 to 2.0 s, 7.5 to 17.5 times the
  `eigh`. The residual reaches 1e-11 of the spread, and the energies
  agree to 1e-15.
- the subset `eigh` of SciPy (`driver="evr"`, the kept states only):
  1.2 to 1.3 times the full `eigh`.
- `eigvalsh`, no vectors at all: 0.45 to 0.47 of the `eigh`. The
  reduction to tridiagonal form alone (the blocked `dsytrd`) is 0.32 of
  it, and that is the floor of any exact route through a tridiagonal
  form.

The structured apply is the block Hamiltonian as its diagonal plus the
hopping blocks through the old $f$. It holds half of the entries of the
dense block (nnz/$d^2$ = 0.50, not 1/4), so it is only 1.6 times faster
than a dense product per vector, and only in batches of 32 vectors. One
vector at a time is 5 times slower per vector.

As a result (a) is a no-go on one core. The gap at the cut is small
against the spread, so both methods need many products. With a quarter
of the block kept, each product is a large part of the work of one
divide-and-conquer `eigh`.

## (b) The discarded poles by KPM

What does the KPM replace? It needs the kept eigenvectors and nothing
else of the `eigh`. So we pair it with the cheapest exact route to the
kept states, the kept-only part of the tridiagonal route of "Exact
savings": the blocked reduction, every eigenpair of $T$, and the back
transformation of the kept vectors. This takes 0.43 to 0.44 s per
shell, against 0.58 to 0.59 s for the `eigh` (shells 15 and 30). The
exact rival of the KPM is then the rest of that route, the overlaps
$Z_D^T(Q^TV)$, 0.18 s per shell. After a full `eigh` the rival would
be the discarded part of the carry instead. We timed three exact
variants of `_carry` at keep 3000: the full carry, 0.17 to 0.18 s; the
kept-kept blocks only, 0.022 s; and the exact $T=0$ carry, the
kept-kept, kept-discarded and discarded-kept blocks but never
discarded-discarded, 0.104 to 0.110 s. The last one agrees with the
slices of the full one to 2e-16, so this rival is 0.084 to 0.086 s.

The KPM costs, per Chebyshev step and per block, one structured apply
to the vectors of that block (electron and hole together), and the
overlaps with $X|k\rangle$ of the neighbouring block, which we cost as
an apply of a $k\times d$ matrix. `cost.py` builds this from the
measured apply time of each block to 1 and to 32 vectors, and from the
ranks of $R^n$ per block at `rcut` = 1e-6. The low end of each range
below charges every vector the cost per vector of a batch of 32. The
high end takes the apply time linear in the number of vectors between
1 and 32, which is closer to blocks with 2 to 10 vectors.

| shell (keep 3000) | vectors | rival after `eigh` | rival after the kept-only route | KPM $M=64$ | $M=128$ | $M=256$ |
|---|---|---|---|---|---|---|
| 3 | 184 | 0.086 s | not measured | 0.18 to 0.24 s | 0.36 to 0.47 s | 0.72 to 0.94 s |
| 15 | 138 | 0.084 s | 0.18 s | 0.14 to 0.20 s | 0.28 to 0.40 s | 0.56 to 0.81 s |
| 30 | 108 | 0.084 s | 0.18 s | 0.11 to 0.16 s | 0.22 to 0.33 s | 0.45 to 0.66 s |

Against the fair rival, 0.18 s, the KPM at $M=128$, the accuracy of
1e-3 of the total peak, costs 1.2 to 2.2 times more. At $M=64$ it costs
0.6 to 1.1 times the rival, so it ties at best, and its error is 1.4e-3
to 3.5e-3 of the total peak at fine bins, and 5.3e-3 on the hub at the
default bins. A tie in cost with an added error of the size of the
binning is not a gain. So (b) is a no-go on one core.

## The two-channel step

We now take the case where the polynomial methods should do best. In
a two-channel NRG the step adds two Wilson sites, 16 local states, and
keeps $K$ of $16K$ states. `step16.py` builds it from a dumped shell of
the hub at keep 3000: the kept states cut to $K$, a second channel by
a random orthogonal rotation of the first $f$, and two sites
$c_A=c\otimes 1$, $c_B=P\otimes c$ with the parity string $P$. The
structured block holds 0.26 to 0.29 of the dense entries, not 1/8, and
about 1/12 of the largest block is kept.

| $K$ | states | largest block, kept | `eigh` of the step | `eigh` of the block | ChFSI, structured | SP2 |
|---|---|---|---|---|---|---|
| 750 | 12016 | 868, 73 | 0.60 s | 0.090 s | 0.155 s (1.7x) | 0.98 s (11x) |
| 1500 | 24064 | 1622, 134 | 3.5 to 3.7 s | 0.51 s | 0.78 to 0.87 s (1.5 to 1.7x) | 6.8 s (13x) |

ChFSI is much closer to the `eigh` here than for one channel, as
expected, but it is still slower, 1.5 to 1.7 times. The ratio does not
fall with $K$, because at a fixed kept fraction both scale as $d^3$.
The dense apply is 2 to 2.6 times slower than the structured one, so
without the structure ChFSI is 3.4 to 4.3 times the `eigh`. So (a) on
the two-channel step is also a no-go on one core, by a smaller margin.

For (b) on the step we have no density matrix, since the step is
synthetic. We borrow the total rank of a one-channel shell at keep
3000, 54 or 92, and spread it over the labels of the step in proportion
to their kept states. The fair rival is again the overlaps of the
tridiagonal route, which are cheap when few states are kept: 0.067 s
at $K=750$ and 0.38 s at $K=1500$. The KPM at $M=64$ costs 0.08 to 0.32
s and 0.19 to 0.58 s, and at $M=128$ twice that. The window is also
wider than for one channel: the top of the spectrum of the step sits
at 2.8 to 3.0 times the cut energy, against 1.6 for one channel, so as
an estimate the
same error needs about 1.8 times more moments. Only the most optimistic
case, $K=1500$ at $M=64$ with rank 54, comes out below the rival, at a
number of moments that is likely too small there. So (b) is a no-go on
the step too.

## What a card changes

We measured the RTX A2000 of D22 against one core, with JAX at
`default_matmul_precision("highest")` (no TF32), at the block sizes of
the study (`card.py`). Gain of the card over one core:

| $d$ | `eigh` float64 | `eigh` float32 | product float64 | product float32 | apply to 8 vectors, float64 |
|---|---|---|---|---|---|
| 868 | 1.1 | 4.4 | 1.9 | 18 | 2.3 |
| 1622 | 1.9 | 7.4 | 1.9 | 31 | 4.4 |
| 3000 | 3.2 | 13 | 2.7 | 45 | 5.2 |

The ratios often quoted for this card, 95 for float32 products and 10
for the float32 `eigh`, hold for larger matrices. At the blocks of an NRG shell the
card gains less, and in float64 it gains roughly nothing.

- SP2 in float32 needs 44 to 47 products: 0.029 s at $d=868$ and 0.11
  s at $d=1622$. The float32 `eigh` of the same card takes 0.022 s and
  0.074 s, so SP2 loses on the card too. Both would need a float64
  refinement. As an estimate, float32 rounding over a gap of 1e-3 of
  the spread leaves an error of order 1e-4 in the kept subspace.
- ChFSI in float64 gains what the dense apply gains, 2.3 to 4.4. For
  the two-channel step at $d=1622$ this gives 0.45 to 0.5 s, against
  0.29 s for the float64 `eigh` of the card and 0.51 s for the `eigh`
  on one core. With the structured apply it might reach the `eigh` of
  the card, not beat it.
- (b) on the card gains at most the 2.3 of the apply to few vectors at
  these sizes, and its exact rival, which is made of products, gains
  1.9. The ratio of the two stays about where it is on one core.

The better use of a card is the exact float64 `eigh` on a card with
float64 units. A V100 takes 0.06 s for $d=2000$ (a number measured
before this study, not by us), against about 1.0 s on one core (0.51 s
at $d=1622$, scaled as $d^3$). That is about 17 times, with nothing to
approximate.

## Finite temperature

At $T>0$ the density matrix of a shell also has weight on its
discarded states, and the discarded-discarded pairs carry poles. Both
need the discarded eigenvectors, or a second KPM for
$e^{-\beta H}$ on the discarded space, which we did not prototype.
`thermal.py` measures where this matters, on the hub at keep 1200 and
$T=4\times10^{-4}$. The discarded weight of the full density matrix is
below 1e-8 for the 20 shells with $\omega_n\ge 2.5\,T$ (of 36). It is
5e-6 at $\omega_n=1.8\,T$, 1e-2 at $0.9\,T$, 0.2 at $0.2$ to $0.4\,T$,
and it falls again below (8e-3 at $0.055\,T$, 6e-5 at $0.014\,T$). So
above about $2.5\,T$ the shells are as at $T=0$, and below it they need
the discarded states. This does not change the decision, since the
$T=0$ route is already a no-go.

## Go or no-go

- (a), SP2 or ChFSI for the kept states, one channel: no-go. On one
  core they cost 10 to 14 (SP2) and 7.5 to 17.5 (ChFSI) times the
  `eigh` of a block at keep 3000. On the A2000 float64 is too slow, and
  float32 SP2 loses against the float32 `eigh` of the same card.
- (b), KPM for the discarded poles: no-go on cost, go on accuracy.
  $M=128$ with the Jackson kernel and $R^n$ cut at 1e-6 gives 1e-3 of
  the total peak, below the error of the default binning, with 54 to 92
  directions of $R^n$ per shell. Paired with the kept-only tridiagonal
  route, it replaces the exact overlaps, 0.18 s per shell, at 0.22 to
  0.40 s for $M=128$ and 0.11 to 0.20 s for $M=64$. At best a tie, with
  an added error.
- The two-channel step: no-go, by a smaller margin. On one core
  ChFSI with the structured apply is 1.5 to 1.7 times the `eigh`, at
  $K$ = 750 and 1500 alike. On the A2000 in float64 it only matches
  the `eigh` of one core, and the card's own `eigh` is faster. (b)
  with borrowed ranks costs 0.5 to 5 times its exact rival at $M=64$,
  and more at the moments the wider window needs. The exact
  tridiagonal route of "Exact savings" saves 22 to 28% of the step
  instead.

What we did not measure: a KPM at $T>0$; a real two-channel NRG, with
its own density matrix (the step is synthetic and its ranks are
borrowed); a timed KPM code with the structured apply over a whole
shell (the cost of (b) is a model built from measured parts); SP2 and
ChFSI run on the card (their card times are the measured products
times the counts of one core); and the V100 number.

If speed of the shells is the aim, we suggest the two exact routes
below first: the restricted carry at $T=0$, and the tridiagonal route
for two channels. After that, an exact float64 `eigh` on a data-center
card, batched over the blocks of a shell.

## Exact savings

Two exact changes came out of the profile. Neither one approximates
anything.

The first is the $T=0$ carry, `carry_t0` in `blocks.py`. At $T=0$ the
poles need the kept-kept, kept-discarded and discarded-kept blocks of
the operators, never the discarded-discarded one. The restricted carry
takes 0.105 s of the 0.17 s of the full one, and agrees with it to
2e-16. This is about 2.6 s of the 35 s of a keep-3000 run (7%). At
$T>0$ it applies to the shells with $\omega_n$ above about $2.5\,T$.
Since 2026-12-17 it is in `nrgspectral` and `nrgsu2` at $T=0$
(`kept_next` of `_carry`), see `.claude/rules/kondo.md`.

The second is the tridiagonal route, `tridiagonal_route` in
`blocks.py`. It forms $H=QTQ^T$ by the blocked `dsytrd`, every
eigenpair of $T$ by divide and conquer (`dstevd`), the kept vectors
$QZ_K$, and the discarded overlaps as $Z_D^T(Q^TV)$. Here $V$ holds the
$2k$ vectors $XU_K$ of one tip operator, from the two neighbouring
blocks. The discarded eigenvectors are never formed. The energies agree
with `eigh` to the last bit, the kept vectors have a residual of 1e-16,
and the Gram matrix of the overlaps agrees to 1e-15. We compare its
time with the `eigh` plus the same overlaps $U_D^TV$, summed over the
blocks of a step:

| step | `eigh` + overlaps | tridiagonal route | ratio |
|---|---|---|---|
| one channel, keep 3000, shell 15 | 0.645 s | 0.635 s | 0.99 |
| one channel, keep 3000, shell 30 | 0.637 s | 0.625 s | 0.98 |
| two channels, $K=750$ | 0.646 s | 0.501 s | 0.78 |
| two channels, $K=1500$ | 3.89 s | 2.80 s | 0.72 |

The saving is the back transformation of the discarded vectors, which
the `eigh` does and this route does not. So it pays when the kept
fraction is small: for two channels, with 1/12 of the largest block
kept, and not for one channel, with 1/4. Each further tip operator adds
$2k$ columns to $V$, and the saving is gone at 4 to 5 operators. Note
that SciPy's `dsytrd` runs unblocked by default (`lwork` = $n$), 1.8
times slower, so the workspace must come from `dsytrd_lwork`. At $T>0$
the shells below about $2.5\,T$ need the discarded vectors and keep the
`eigh`.

## Files

- `common.py`: the two models, the chain, a timed copy of the forward
  loop that can dump shells, the exact poles of one shell and the KPM of
  one shell (`shell_kpm`, `kpm_part`).
- `profile_shells.py`: the profile of a run and the dumps of chosen
  shells.
- `accuracy.py`: the KPM curves against the exact ones, per shell and
  for all shells, with the diagnostics of each shell.
- `blocks.py`: the structured block, SP2, ChFSI, the subset `eigh`, the
  tridiagonal route, the restricted carry and the timers.
- `timing.py`: the timings on a dumped shell.
- `step16.py`: the synthetic two-channel step.
- `cost.py`: the cost model of (b).
- `card.py`: the card against one core.
- `thermal.py`: the discarded weight of each shell at $T>0$.
- `data/`: the measured numbers. `accuracy_*.json` holds the KPM
  errors (Anderson at 2000 bins per decade, its 200-bin run in
  `accuracy_anderson_k800_bins200.jsonl`, and the headlines of the hub
  at keep 3000 in `accuracy_hub_k3000_head2000.json` and
  `accuracy_hub_k3000_head200.json`), `solvers_*.json` and
  `step16_solvers_*.json` the SP2 and ChFSI timings, `timing_*.json`
  and `step16_hub_*.json` the block timings with the carry variants and
  the tridiagonal route, `cost_hub_k3000.json` the model of (b),
  `card_a2000.jsonl` and `thermal_hub_k1200_T4e-4.jsonl` the printed
  output of `card.py` and `thermal.py`. The dumps of shells (`*.pkl`,
  about 225 MB) are not committed. `profile_shells.py` makes them
  again.

Every run used one core with BLAS on one thread, through the queue of
D22. The scripts take `PYTHONPATH` pointing at `src/` of this checkout.

## Papers

- Weisse, Wellein, Alvermann and Fehske, the kernel polynomial method,
  Rev. Mod. Phys. 78, 275, doi:10.1103/RevModPhys.78.275.
- Weichselbaum and von Delft, the full density matrix NRG, Phys. Rev.
  Lett. 99, 076402, doi:10.1103/PhysRevLett.99.076402.
- Niklasson, SP2 purification, Phys. Rev. B 66, 155115,
  doi:10.1103/PhysRevB.66.155115.
- Zhou, Saad, Tiago and Chelikowsky, Chebyshev-filtered subspace
  iteration, J. Comput. Phys. 219, 172, doi:10.1016/j.jcp.2006.03.017.
