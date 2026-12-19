# Spin control of the cluster head

This note answers four questions on `src/dmrgpy/nrgclustermps.py` at master
6520e42f: what the spin contamination of the head is, how to control the spin,
which short run decides, and what the author has to pick. I ran no code of the
repository and no calculation. I read
the code, the rules and the numbers of the measurement on the cluster. Where a statement
is reasoning and not a measurement, I say so.

Arm D refuted the ranking of my earlier design
(`docs/new_methods/impurity_cluster_nrg/reproducible_head_design.md`). I
predicted that half heads built by a path would agree within 0.05. They do not.
One reason is visible in arm A: the path itself is not reproducible. Of six
paths of (32,0) at maxm 128, four agree (energy within 7e-5, <S^2> 0.99 to
1.04) and two do not (3.6e-4 and 9.4e-4 higher, <S^2> 1.22 and 2.13). Arm D
kept the full head and rebuilt the four half states of the shell. With a
success rate of 2/3 per path, four clean half states have a probability of
about 20%, and the rate was measured at maxm 128, not at the half maxm of 32
and 64, where I expect it to be lower. So arm D was a weak test of the path,
whatever the mechanism is.

One number of the brief is not consistent. A state with 2Sz = 1 has
S(S+1) = 0.75, 3.75 or 8.75, never 6. So the clean value for o13 in (33,1) is
0.75 (doublet) or 3.75 (quartet). I use these below.

## Question 1: what the spin contamination is

### The evidence says near-degenerate multiplets, not truncation of a pure state

Three facts from the measurement, and one argument.

- The top of the triplet is measured directly. The sector (32,2) holds only
  S >= 1, and at maxm 256 it lies within 4e-4 of (32,0). So a triplet lies
  within 4e-4 of whatever (32,0) found, plus the truncation error. The energy
  of the head still falls by 8.1e-4 from maxm 128 to 256, so the solver cannot
  resolve this splitting.
- A contamination of order one costs almost no energy. H commutes with S^2, so
  the energy of a state is the sum of the weights w_S of its spin components
  times their energies. The four good paths have <S^2> = 1.0, so between one
  sixth of their weight (all of it in a quintet) and one half (all of it in a
  triplet) is outside the singlet, and they are within 1e-3 of the best
  energy known. This needs a second multiplet within a few 1e-3. Truncation of
  a pure singlet cannot do this: it mixes other spins with a weight of the
  order of the discarded weight, which moves <S^2> by 1e-2 or less.
- <S^2> falls too slowly with maxm for truncation: 1.86 to 1.50 for o1, 2.37
  to 2.09 for o10, 3.17 to 2.84 for o13, for a doubling of maxm.

### The mixture is not random. The solver selects a broken-symmetry state

A random mixture of a singlet and a triplet would fill 0 < <S^2> < 2. The
four good paths sit at 0.99 to 1.04, and they have the lowest energies. The
value 1 is the equal mixture of |S> and |T0>, which is the product state
"up, down" of two spins 1/2. You can think of it as follows. A singlet of two
distant spins adds ln 2 of entanglement on every bond between them. The
product state does not. At a fixed maxm the product state has the smaller
truncation error, and this gain (of the order of 8e-4 at maxm 128) is larger
than the singlet-triplet splitting (4e-4 or less). So DMRG at finite maxm
converges to the product state. The truncation is the cause, but the result
is a mixture of multiplets, so the two readings of the brief are one
mechanism.

For N free moments in a collinear product state, <S^2> = N/2 + Sz^2. This
gives 1.0, 2.0 and 2.75 for N = 2 (Sz = 0), N = 4 (Sz = 0) and N = 5
(Sz = 1/2). The measured values at maxm 128 are 1.0 (paths of o1), 2.09 (o10)
and 2.84 (o13). This is three points and it can be a coincidence. If it holds,
<S^2> = 2.09 of o10 is not a triplet, and o10 and o13 have several multiplets
of the same S in play (N = 4 has two singlets and three triplets). No control
of Sz or S^2 separates two singlets. I come back to this in the limits.

What a start decides is then: the orientation of the product state ("up,
down" or "down, up", which are R images, the case of 763cfda5), and whether
the solve stops above it in a state with more contamination (1.22, 2.13, and
2.5 to 5.8 at maxm 32).

### How basis_change can read the mixture

R = exp(-i pi S^y_tot) acts as (-1)^S on a state with 2Sz = 0. So (1 + R)/2
and (1 - R)/2 project on even and odd S. The union that is closed under R
holds the left supports of psi + R psi and psi - R psi. So for a (32,0) head
the span of the union holds the singlet part and the triplet part separately,
for any mixing angle. This closure was already in place at T > 0 in arm D. So
the angle alone does not move the span. I see four channels that are left.

1. The share of the bond dimension. The left basis of the head is the top
   maxm Schmidt vectors of the mixture. A head with <S^2> = 1.86 has 7% of its
   weight in the singlet, and the directions of the singlet are cut first. So
   the quality of each multiplet in the basis follows the angle.
2. The rounded S. `multiplet_members` rounds S from <S^2>. The boundaries are
   0.75 and 3.75 for integer S, 2.0 and 6.0 for half-integer S. The rounding
   sets the number of members and the sector of `spin_states` (2S + 2). A
   (32,0) head with <S^2> = 1.0 to 1.86 is read as a triplet: it builds S^+
   psi and solves (32,4). The run at maxm 256 had (32,2) as its spin sector,
   so, if that run already stepped from the measured S, its head was read as
   a singlet. Cold solves at maxm 32 with <S^2> up to 5.8 are read as
   quintets and solve (32,6). The (33,1) head of o13 at 3.17 and 2.84 is read
   as a quartet and solves (33,5). Two things follow, and they are not the
   same. The half shell has the sectors of the full shell (`_phase_a` solves
   each joined state again in its own sector), so between full and half, and
   between the repeats of arm D, only the number of members changes: each
   half state rounds its own S. The sector of the spin state changes only
   between two independent full heads, so it acts on the scatter between
   twists and between runs. Both are discrete cuts.
3. TASK runs on the one mixed state. The sum over both tip spins is a spin
   scalar, so the singlet-triplet cross terms vanish and TASK gives
   w_S A_S + w_T A_T. Above the hand-over scale (0.1) I expect A_S and A_T to
   agree, since the splitting is 1e-4. I did not check it.
4. Starts that differ by more than the angle (the stuck states of arm A).

R does not separate a doublet from a quartet in (33,1). Still o1 and o13
scatter alike. So channel 1 through R is not the main one, and channels 2
and 4 act on both.

### How to tell the readings apart

From numbers that are already on disk, if the runs kept their info, at no
cost:

- Compare `mixing` (in `info["su2"]`) with `nrgmps.truncation_weight` (from
  the kept `head_sweeps`). Leakage by truncation is of the order of the
  discarded weight. A mixing of 0.07 to 0.5 next to a weight of 1e-4 is a
  mixture of multiplets.
- Read <S^2> of the (32,2) states. No low partner exists there, so its
  distance to 2 is the pure truncation part.
- List, for every head and half head of arm D, the rounded S, the number of
  members and the sector of the spin state. If large basis_change values go
  with a change of this set, channel 2 is confirmed.
- Read where in |w| each maximum of the change sits: below w_join/Lambda it
  is the tail, above Lambda w_join it is TASK.

With one cheap run (step 0 below, minutes on the workstation), on six cold
starts of o1 in (32,0) at maxm 32 and 64:

- The local profile <Sz_i>. It is exactly zero in any state of one spin at
  2Sz = 0. A product state shows +1/2 and -1/2 on two regions, and it shows
  where the two moments sit against the hand-over bond.
- <psi|R|psi> against 1 - <S^2>. They agree for a mixture of one singlet and
  one triplet. A difference means more than two multiplets.
- The 2 x 2 overlap between span{psi_a, R psi_a} and span{psi_b, R psi_b} of
  two starts (`Export.flipped`, `nrgmps._mps_inner`). Two singular values
  near 1 mean that the starts differ only by the angle.
- With the spin term on, the rise of <H>. A rise of about the truncation
  gain means that the truncation selected the broken state. No rise means an
  accidental mixture.

## Question 2: the design of spin control

### The proposal: one solve per multiplet, at its top, with g S^- S^+

Options (a) and (b) of the brief combine into one. Every state of the shell is
solved in the sector 2Sz = 2S, with

    H' = H + g S^-_tot S^+_tot,   g > 0.

In a sector S^2 = S^- S^+ + M(M + 1), so this is g S^2 up to a constant. The
term vanishes on a state with S = M and raises a state of spin S > M by
g [S(S+1) - M(M+1)], which is 2g for the triplet in (32,0). It commutes with
H when H is SU(2) symmetric, so no eigenstate changes. The singlet and the
triplet are then separated by 2g and not by 1e-4. The quartic form
g (S^2 - S0(S0+1))^2 is never needed, since a top state is the lowest spin of
its sector. I do not propose it: its MPO is S^4, far wider, and it is
available on v3 only as an MPO product.

The shell is by labels, as in the earlier design, and S is the label:

- center Nf0 even: (Nf0, 0), (Nf0, 2), (Nf0 - 1, 1), (Nf0 + 1, 1);
- center Nf0 odd: (Nf0, 1), (Nf0, 3), (Nf0 - 1, 0), (Nf0 + 1, 0).

So the caveat "only if the target S is known" goes away. Both (32,0) and
(32,2) join, each solved with the full maxm, and the tail orders them. Each
multiplet has its own bond dimension, which removes channel 1. S of a state is
2Sz/2 of its sector, never a rounding, which removes channel 2: the lower
members come from S^- as today, and their number is fixed.

The certificate is free: leak = ||S^+ psi||^2 = <S^2> - S(S+1) >= 0, the
number that `multiplet_members` already computes. The bare energy is
<H> = E' - g leak.

The value of g. It has to beat the gain that the broken state has from the
truncation, which is of the order of the energy gain of one doubling of maxm:
4.2e-3 at maxm 32 to 64. I propose g = 4 |t[nh-2]|, 0.022 here, and the run
checks 0.08. The norm of the term is g (n/2)(n/2 + 1) = 306 g on 34 sites, so
g should stay where 306 g is of the order of the bandwidth of H or below, or
the local solves need more iterations. g must stay above 1e-5 of the largest
coefficient, the window of `bond_cutoff_args`.

The MPO. S^- S^+ is the sum over i, j of
(c^dag_{i dn} c_{i up})(c^dag_{j up} c_{j dn}), about 1200 terms on 34 sites.
Each factor is one site and parity even, and each term keeps Nf and Sz, so it
is legal in a v3 sector. `_ladder(c, +1)` and `_ladder(c, -1)` already build
the two factors. The form with Sx and Sy of the `set_hamiltonian` docstring
must not be used: Sx aborts in a v3 sector, and "python" takes no MPO
Hamiltonian. As a MultiOperator the term works on v3 and on "python" alike.
The MPO bond is that of H plus 2 (one channel for a pending S^+, one for a
pending S^-). I could not read the bond of H; the lead reads it from
`mpo_site_arrays`. The only measured cost is that of the C++ comment, 1.4
times per sweep at 12 orbitals for the three-channel form.

### What reads H after the solve, and what has to change

The state must leave the solve with the bare H on its chain. These are the
readers.

- `nrgmps.block_hamiltonian` reads `c.hamiltonian.op` for the block H of the
  hand-over. With H' on the chain it would put g S_block^2 into the start
  shell without a word.
- TASK reads the H of the session (`_session_arrays`). With H' its poles move
  by g times a number that depends on the spin of the final state (for g S^2:
  0.75 g from a singlet, 1.75 g and -1.25 g from a triplet), so the shift
  cannot be taken out afterwards.
- `nrgmps.lost_wilson_bonds` reads `fc.hamiltonian.to_terms()`.
- `head_source` is the chain before the solve. `_half_state`, `scan_states`
  and `spin_states` solve from it, so they would solve without the term.

The swap, inside `sector_state(..., spin=g)`: solve H' in the sector, read
E' and the leak as the vev of S^- S^+ (legal in the sector; an S^+ MPO alone
is refused there, so `multiplet_members` cannot give it before the
promotion), keep the sweep record with the bare energy E' - g leak, promote
to dense, take `wf = c.wf0`, call
`c.set_hamiltonian(h_bare)` and `c.set_gs(wf)`. By the docstrings of
`groundstate.set_gs` and `mark_injected`, the next read hands the state to
the session unswept with e0 = <wf|H|wf>. I read this and did not run it. The
lead checks it first on a 6-site head: the energy after the swap equals
E' - g leak to 1e-10, and the overlap with the state before is 1.
`head_source` keeps the bare H, and the chain records
`head_spin = dict(g, S, leak)`, which `_half_state`, `scan_states` and
`spin_states` pass on.

On "python" there is a second way, which I did not design in detail. A sector
solve there already minimizes H plus the charge penalty and reports <H>, with
`Chain.H` left bare (`Chain._penalized`, `dmrg(penalty=)`). The spin term can
go into that sum, and then no swap is needed. v3 has no such slot in what I
read: its sector is held by the indices and the session has one H. I propose
the swap on both backends, so that they take one route.

Three guards are keyed on the energy, and all three must see the bare <H>:

- `E0_TOL` of TASK: 1e-7 of max(|E0|, tD), about 3e-7 here. With E' in
  `head_energy` it raises as soon as g leak is above 3e-7. This is good: the
  guard catches a swap that was forgotten.
- `HEAD_ENERGY_TOL` of `nrgmps._sweep_record`: the kept record counts only
  while `c.e0` equals its energy to 1e-9. So `keep_sweep_record` is called
  with the bare energy, or every head has a truncation bound of zero and
  `real_export` refuses it.
- The cache keys with `head_energy` (`_tip_task_key`, `_head_multiplet`, the
  key that `finish_task` checks).

Other code it touches: `charge_scan` (the keyword, and every comparison of
energies on the bare <H>), `multiplet_members` and `_head_multiplet` (S from
`head_spin` when present; the rounding stays for a head without it),
`spin_states` (the step is to 2Sz + 2 of the label), `_check_cluster` (a
proof of [H, S^+_tot] = 0; a cluster that keeps the flip and breaks SU(2),
such as XXZ, passes today and must refuse `spin=`), the rule on the members
in `kondo.md`, a ledger entry, and tests against ED on two small heads.

### The options, one by one

(a) Top members and labels, no term. Code: `spin_states`,
`multiplet_members`, the shell. Cost per twist: none. It removes channel 2. It
leaves (32,0) a start-dependent mixture, so channels 1 and 4 stay.

(b) The term g S^- S^+, with (a). Cost per twist: each of the eight solves
costs (w_H + 2)/w_H more per sweep, and perhaps more local iterations. I
estimate 1.1 to 1.25 times the twist of today, not measured. Risks: the swap
(above); a singlet across two distant moments needs twice the bond dimension
of the product state on the bonds between them, so at equal maxm the pure
head is worse there; <H> rises by up to the truncation gain, which is
expected and not a defect; stuck states that are not spin excitations stay.

(c) Projection after the solve. For 2Sz = 0 the projector is (1 +- R)/2, and
the union already has it at T > 0. For 2Sz = 1 it is a polynomial in S^- S^+,
bond times 4 per factor. The projected state has up to twice the bond
dimension, so TASK on it costs up to 8 times more. Compressed back to maxm it
is no longer stationary for H. A floor on the weight of a component is a new
discrete cut. So I propose (c) as a diagnostic (w_even = (1 + <R>)/2), not as
the head.

(d) SU(2) symmetric tensors. Neither the vendored ITensor v3 nor `pyitensor`
has non-abelian symmetries. It is a new tensor backend and it is out of reach
tonight. It is the complete answer, since it also gives each multiplet the
full bond dimension at the cost of one member.

The four certificates (I take basis_change, handover_change, task_missing and
ecut_next_min, the ones that the joined basis checks; tail_weight is for the
enriched basis only):

| | basis_change | handover_change | task_missing | ecut_next_min |
|---|---|---|---|---|
| (a) | less scatter if channel 2 leads, same level | same | same | same |
| (b) | reproducible if each (Nf, S) has one low multiplet; the level can rise | can rise at equal maxm | can rise, warns naming maxm | same keep; chi of the union changes |
| (c) | no change at 2Sz = 0 and T > 0 | same | same on the mixed state | same |
| (d) | the reference, not estimated | not estimated | not estimated | same |

A warning for (b): a reproducible but larger basis_change is a possible
outcome. It would be honest, since it compares a pure state at maxm with a
pure state at maxm/2.

### The limits of spin control

- Several multiplets of one S inside the resolution (o10 and o13 if the
  N/2 + Sz^2 reading holds). The term selects the spin and not the multiplet.
  The fallback is to join the k lowest states of each sector, so that the
  span is defined even when each state is not. It costs k times the solves,
  and TASK on one member of a manifold is again start dependent. I do not
  design it before the run.
- o10 at maxm 128 has a reproducible change of 0.84 to 0.87. This is a level
  and not a spread. It is the order of the head (three links across every
  bond of the second arm), and spin control does not touch it.
- The thermal weights. T = 4.5 K has to be compared with the spread of 4e-4
  in the units of the run, which I do not know. If kT is not far below it,
  both multiplets of Nf0 carry weight and both must be in the shell, as
  proposed. The spin partners of the charge neighbours, (Nf0 - 1, 3) and
  (Nf0 + 1, 3), are then populated too, and the shell does not hold them.

## Question 3: the deciding run

Step 0, on the workstation, minutes. Six cold starts of o1 in (32,0) at maxm
32 and 64, and one (32,2). Print the energy, <S^2>, <R>, the profile <Sz_i>,
the truncation weight, and the 2 x 2 overlap of the spans. Then the same six
with g = 0.022, and the rise of <H>.

Step 1, on the cluster, v3, z = 0, T = 4.5 K, keep 3000, 30 sweeps, maxm 32 and
64, four repeats, `sector=` fixed. Every repeat solves its full shell again,
unlike arm D, so the run also sees the scatter between full heads. One task
per orbital (o1, o13, and o10 as the control), one core, BLAS pinned. Each
task has about the size of an arm D task (8 head solves per repeat and arm,
two tails with TASK), so it is above 30 minutes; the lead groups by the arm D
timings.

- K0, control: today's route, cold.
- K1, the spin sector by label, on the heads of K0: `su2="auto"` as in K0,
  and `states=` given as the chains of `scan_states(c)` plus
  `sector_state(source, Nf0, 2Sz + 2)`. The keywords are public and
  basis_change comes from the library. K1 differs from K0 only in the spin
  sector, and it shares the charge neighbours and their half solves with K0.
  It costs one more full solve, one half solve and the tails. Do not use
  `su2=False` here: it also drops the |1,0> member of the pure
  (Nf0, 2Sz + 2) state, which is the split that the closure removes.
- K1b, S by label, no term: K1 with the members counted from the label. This
  is option (a). It needs the hook below with g = 0.
- K2, spin control: the shell above with g = 0.022, and g = 0.08 at maxm 32.
  This needs the hook in the library (`spin=` in `sector_state`, passed by
  `_half_state`; S by label), a small change on a branch. basis_change
  must not be rebuilt in a driver (`kondo.md`), so the hook comes first.
- K2 also runs TASK on the (Nf0, 2) state, to compare with TASK on (Nf0, 0)
  above the join.

The deciding number is the largest distance between the curves of two
repeats at equal maxm, with the tail part and the TASK part apart. It does
not need a half head. At maxm 32 the half head is at maxm 16, where g = 0.022
can lose against the truncation gain, so basis_change at 32 is read with the
leak of every half state next to it. Also read, per orbital and maxm: the
spread of the energies, the leak of every state, and basis_change of each
repeat.

| outcome | what it looks like | what it means |
|---|---|---|
| labels cure it | K1b curves of repeats within 0.05, basis_change values within 0.05 of each other (K0: 0.2 to 0.8) | the rounded S was the channel; (a) is enough |
| spin control cures it | K1b scatters; in K2 leak < 1e-2, energies within 1e-5 (cold: 0.04 to 0.10 at maxm 32), curves of repeats within 0.05, basis_change equal within 0.05 and falling from 32 to 64 | adopt (b) |
| reproducible, large | K2 repeats agree within 0.05, basis_change stays above 0.3 | honest truncation: maxm, the order of the head, or (d) |
| same S, several multiplets | K2 leak small, energies still spread above 1e-4, curves apart | join k states per sector |
| g too small | leak of order one at g = 0.022 and small at 0.08 | raise g |
| TASK cares | TASK on (Nf0, 0) and (Nf0, 2) differ by more than 0.05 above the join | TASK needs an average over the shell |

For o10 I expect the level near 0.85 in every arm, and only its spread can
change.

## Question 4: the picks

1. The spin of a shell state.
   - "S is the label 2Sz/2 of the sector": no rounding, a fixed set of
     sectors.
   - "S is rounded from <S^2>, as today": keeps the rule of 2026-12-11.
2. The spin term.
   - "g S^- S^+ on every head solve when SU(2) is proven, g = 4 |t[nh-2]|":
     pure states by default.
   - "opt-in keyword `spin=`": nothing moves for existing results.
   - "leave it out, labels only": no new code in the solve.
3. The shell at the head charge.
   - "(Nf0, 2Sz) and (Nf0, 2Sz + 2) always": both multiplets with full maxm.
   - "the head and its measured spin state, as today".
4. Several multiplets of one S (if the run shows them).
   - "join the k lowest states of each sector": a defined span, k times the
     solves.
   - "accept it and report the spread between starts".
   - "change nh to move the level off the Fermi energy".
5. A reproducible but larger basis_change.
   - "keep the bound 0.05 and raise maxm".
   - "add the spread between starts as its own certificate and read both".
6. SU(2) symmetric tensors.
   - "not now".
   - "plan it as its own project".

## Step 0, measured (2026-12-13)

Four cold solves of one sector per orbital, v3, 30 sweeps, at maxm 64 and
128, on the 20-orbital head with 14 Wilson sites:

| orbital, sector | maxm | energies of the four starts | <S^2> |
|---|---|---|---|
| o1, (32, 0) | 64 | -3.29517, -3.28931, -3.28860, -3.28864 | 2.49, 2.07, 2.94, 2.91 |
| o1, (32, 0) | 128 | -3.29803, -3.29798, -3.29801, -3.29805 | 0.99, 1.00, 0.97, 1.10 |
| o10, (34, 0) | 64 | -3.27113, -3.26695, -3.28144, -3.27138 | 4.21, 3.42, 2.38, 3.96 |
| o10, (34, 0) | 128 | -3.28668, -3.27632, -3.27698, -3.27763 | 1.72, 3.07, 3.02, 2.88 |
| o13, (33, 1) | 64 | -3.29345, -3.29505, -3.29326, -3.29490 | 3.00, 3.07, 1.73, 3.01 |
| o13, (33, 1) | 128 | -3.30032, -3.29864, -3.29946, -3.30032 | 1.90, 2.86, 2.83, 1.91 |

Two different things happen. For o1 at maxm 128 the four starts agree
to 6e-5 in energy, <S^2> is close to 1, the states overlap by about 0.2,
and the spans of {psi, R psi} of two starts agree to 3e-3 to 5e-2: this
is one broken-symmetry state and its flip image, which the closure of
the hand-over under R already takes care of. For o10 and o13 the starts
land in orthogonal states (overlaps below 1e-3, spans of {psi, R psi}
orthogonal too) whose energies differ by up to 1e-2 at maxm 128, above
the last hopping of the head (5.6e-3). These are different local minima
of the sector solve, not a mixture of the members of one multiplet. So
a spin term does not address the spread of o10 and o13: the lever there
is the minimization itself (more starts with the lowest kept, or warm
paths, which gave a spread of 9e-4 at maxm 128 on o1), and the spin term
stays an option for the singlet-triplet choice of o1 only.

A first try at the minimization, on a smaller head (4 orbitals on 14
Wilson sites, sector (17, 1), maxm 32, v3, 30 sweeps): ten sweeps with a
random field that keeps S^z, then twenty without it, reach the lowest
state in 23 of 30 starts, and the plain solve in 23 of 30, so that field
is not the lever either.

## Hartree-Fock starts, measured (2026-12-19)

The question was whether a Slater determinant of a Hartree-Fock solution
is a better start of a sector solve than a random MPS. The start is made
without new code in the library: the Fock operator of an unrestricted,
collinear Hartree-Fock solution in the sector is solved by DMRG in the
same sector, and the interacting solve starts warm from that state
(`_solve_sector(start=)`). The Hartree-Fock loop uses Fermi smearing
annealed from 1e-2 to 1e-5, and its result is the aufbau Slater of the
last Fock operator. The prototype (`hf.py`, `hfstart.py`, `proxy.py`)
is in the project folder on Triton, not in dmrgpy.

| head | random starts | Hartree-Fock starts |
|---|---|---|
| M2, 4 orbitals, (17, 1), maxm 32 | lowest state in 23 of 30 | 8 of 9; the miss came from a higher Hartree-Fock solution |
| synthetic Hubbard, 10 orbitals, (23, 1), maxm 32 | lowest state -5.25187 in 1 of 10, spread 0.097 | the lowest Hartree-Fock solution lands on -5.25187 (overlap 1.000) |
| 20 orbitals, o10 (34, 0), maxm 64 | -3.2814 to -3.2670 | -3.2703 to -3.2372, the lowest E_HF gives -3.2372 |
| 20 orbitals, o13 (33, 1), maxm 64 | -3.2951 to -3.2933 | -3.2957 to -3.2892 |

The 20-orbital rows hold the starts that had finished when this was
written: five of six on o10 and four of six on o13, the four lowest E_HF
of each. The other starts finish in the Triton job 22396847.

On the small heads the Hartree-Fock solutions are few, every seed of the
annealed loop reaches the lowest one, and each start stays in the basin of
its Hartree-Fock solution. So ranking by E_HF picks the lowest state, and
the U=0 Slater determinant is a poor start (-5.116 on the 10-orbital
head). On the 20-orbital head every seed converges to a different
Hartree-Fock solution, with local moments of about 0.49, so these are
different magnetic patterns. Their order in E_HF does not follow the order
of the final energies, and on o10 the starts end above the random ones.
The likely reason is that the correlated state of the head is far from
any symmetry-broken Slater determinant (<S^2> of 2 to 4 in these
sectors), so Hartree-Fock does not tell the basins apart there. A single
Hartree-Fock start is not the lever at 20 orbitals. Several of them, with
the lowest DMRG energy kept, cost the same as random starts and are not
better than them on these two orbitals.
