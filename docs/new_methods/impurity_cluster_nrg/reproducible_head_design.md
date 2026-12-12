# A reproducible head for the cluster NRG with an MPS head

This note answers four questions on `src/dmrgpy/nrgclustermps.py`: why
`basis_change` scatters from run to run, what the head should be so that it
does not, which short measurement decides between the mechanisms, and what
the design costs. Nothing was run on the cluster for it. I read the code and
the rules, and I ran two snippets of a few seconds: the Wilson chain of the
head, and a warm start on an 8-site Hubbard chain. Everything else is
reasoning on the numbers that were given to me, and I say where I am not
sure.

## What basis_change compares today

The name "half head" is misleading. `_half_state` does not make a smaller
chain. It solves the same 34 sites again, in the same sector, at `maxm//2`,
with one call of `sector_state`. This is one cold solve from one random
start, with its warnings switched off, and with none of the protections of
`charge_scan` (the starts, the retries of `again()`, the lowest solve kept).
At T > 0 every state that joins the basis is solved again in the same way,
so the certificate rests on four unprotected solves: the head, Nf - 1,
Nf + 1 and (Nf, 2Sz + 2). The last one, from `spin_states`, is one start
also at the full maxm.

The module docstring already says that such a solve is not safe at small
bond dimension: on the cluster M2, 3 of 8 starts of one sector at maxm 32
stopped 7e-3 above the lowest state. So `basis_change` at maxm 64 compares the
result with four solves of the kind that the charge scan was built to
protect against. It measures the truncation plus the start noise of four
solves, and the second part is larger.

## The energy scales of the head

For Lambda = 2, D = 0.5, z = 0 and the zp mesh, `wilson_chain` gives the
hoppings 0.273, 0.208, 0.161, 0.120, 0.087, 0.063, 0.045, 0.032, 0.022,
0.016, 0.011, 0.0080, 0.0056, 0.0040. The last hopping inside a head of
nh = 14 is t[12] = 5.6e-3. The hand-over shell at k0 = 2 has the scale
t[1] = 0.208, so TASK enters above about 0.10.

The single-particle levels of the 14 Wilson sites alone are at
+-3.7e-3. With the Wilson site 0 taken out (bound to the bath orbital, a
phase shift of pi/2) the 13 sites left have one level at exactly zero and
the next ones at +-7.3e-3. For the other lengths: nh = 13 gives 0 and
1.0e-2 free, +-5.2e-3 without site 0; nh = 15 gives 0 and 5.2e-3 free,
+-2.6e-3 without site 0. The twists z = 1/8 to 1/2 give the same pattern
with scales 1.4 to 1.8 times larger.

The four half heads of o1 at maxm 128, (32,0), (33,1), (32,2) and (31,1),
lie within 4e-4. This is ten times below the level spacing that a head of
14 sites has. A set of sectors (N-1, doublet), (N, singlet), (N, triplet),
(N+1, doublet) that close together is what one level at the Fermi energy
gives, empty, singly or doubly occupied, next to a spin 1/2 that is not
screened at the scale of the head (the weakly coupled end spins that
section 15 of `mps_gpu_plan.md` mentions). I take this as a hypothesis,
not as a fact: it fits the "without site 0" spectrum and it fits the jump
of the chosen Nf by two between maxm 64 and 128, but nobody measured it.

Against this, the energy of the full head of o1 still falls by 8.1e-4 from
maxm 128 to 256 (same sector), and by 4.2e-3 from 32 to 64. So the
truncation error of the energy at maxm 256 is about twice the whole spread
of the four sectors. The order of the sectors inside this set cannot be
resolved at any maxm we can pay for, 512 included.

## The mechanism, ranked

**First, (a), the solves do not reach the lowest state of their sector.**
In the repeats only the half solves change, since the full head and the
sector are fixed. One sector at one maxm ends 1.3e-2 apart at maxm 32 and
0.1 to 0.3 apart at maxm 16. The rules file gives 5e-3 at maxm 128. The
truncation gain of one doubling is 4.2e-3 at 32 and 8.1e-4 at 128. So the
start noise of a solve is 3 to 6 times the quantity that `basis_change`
is supposed to measure, at every maxm from 32 to 128. This alone accounts
for a spread of 0.3 to 3.5 between repeats.

What I read in the code agrees. A fresh v3 sector solve runs flat at full
maxm from the first sweep, with a noise of 1e-7 on the first half of the
sweeps only (`make_sweeps`, since `floor_dim = maxm` in sector mode). At
maxm 32 the discarded weight is far above 1e-7, so this noise term adds
nothing that survives the truncation. There is no subspace expansion in
the ground state solve. The states it stops in are known from M2: mixed
spin, one particle-hole pair of the Wilson levels of the head above the
lowest state.

The numbers say stuck, not slow. Every production solve ends its 30 sweeps
with a last-sweep change of 1e-7 to 1e-5, while two starts differ by 5e-3
at maxm 128. At that rate 500 more sweeps would not close the difference.
So more sweeps and an energy stop do not make the head reproducible. What
can is the start: several starts where they are cheap, and a warm path up
in bond dimension. Arm A of the measurement checks this reading.

**Second, (b), the lowest sector of the head is not defined.** This is
real and it does not go away with maxm. The floor of o1 is 0.073 and
0.113 at maxm 256 and 0.093 at 512, so it does not fall. Two solves of one
twist that land in (32,0) and (33,1) differ by 0.062. The chosen Nf of o1
is 34, 34, 32, 32 with maxm, and for o13 and o10 it never settles. A flip
of the head sector changes three things in the code: the state TASK runs
on, the set that joins the basis (Nf +- 1 and (Nf, 2Sz + 2) follow the
head, so (32,0) brings (31,1), (33,1), (32,2) and (33,1) brings (32,0),
(34,0), (33,3)), and the number of SU(2) members. Mechanism (b) also feeds
(a): a singlet and a triplet 1.5e-4 apart in the sector 2Sz = 0 mix in a
ratio that the start decides, and each one then gets a start-dependent
part of the bond dimension.

**Third, (c), discrete cuts in the hand-over and the tail.** The dimer
shows it: energies equal to 1e-7 and curves 3.6e-2 apart, with 2200
against 2199 poles on v3. Two outcomes from one state is a cut that falls
on one side or the other. I did not find which one, and I do not want to
guess. The candidates in the code are: the Gram cut of `_union_basis`
(`ENRICH_TOL`^2), `MEMBER_CUT` of `_schmidt_left`, the number of members
from the rounded S in `multiplet_members`, the cut of `_truncate` (it
moves past partners within 1e-8 only, and a truncated head splits a
multiplet by more than that), `DEG_TOL` = 1e-4 omega_N for the T = 0
ground manifold, and maxm cutting through a degenerate Schmidt multiplet.
This was measured only at maxm 32 and keep 200, so its size on the
production runs is not known. It is a floor of the order of the bound
0.05, not the source of the spread of 0.3 to 3.5. One half of the v3 datum
I cannot explain: only the first call of a process differs, and the later
calls agree to 4e-11. So on v3 the start of the first solve of a process
is not the start of the later ones, and the later ones are not random in
the way the repeats assume.

A separate point is the interior orbitals. Their `basis_change` of 0.26
to 0.81 at maxm 256 is in part honest truncation. With the bath on o10,
`graph_order` puts both neighbours of o10 ten sites away, so every bond of
the second arm is crossed by three links: its own chain, the hopping
o9-o10 and the hopping o10-o11. No reproducible solve removes this.

## The design

### The head is a fixed shell, not the lowest sector

The hand-over is at k0 = 2 and the tail solves the Wilson sites from 3 on
again. So the head does not have to tell the tail which state is lowest.
It only has to give a left basis at the bond no + k0 that holds the low
states. The tail then orders them itself, down to site n - 1.

So the head should be a fixed set of states, as NRG keeps a shell, chosen
by labels and not by an energy comparison: the center (Nf0, S0), its
charge neighbours Nf0 - 1 and Nf0 + 1 at their lowest spin, and
(Nf0, S0 + 1). These are the four states that the T > 0 route already
joins. Two things change.

- The set is the same at every T. Today `states="auto"` joins none at
  T = 0. This is pick 3 of `mps_gpu_plan.md` section 11 and the rule "none
  at T = 0" of `_auto_states`, so it is a pick for the author.
- The center comes from `sector=` in production, one value for all twists
  of an orbital, taken from one pilot twist. Without `sector=` the scan
  decides as today and warns when the order is within its error. An
  energy window for the set would bring a new cut and I do not propose it.

TASK runs on the center only. Above 0.10 the spectrum should not depend
on whether a level at 4e-4 is occupied, but I did not check this. The
measurement reads the tail part and the TASK part of the curve apart.

This respects the rules of `sector=` in `kondo.md`: the decision is
skipped, the per-sector protections and the two charge neighbours stay.

### Each state is solved on one path of growing bond dimension

Every state of the shell is solved on one chain, in its sector, before
`promote_to_dense`, in stages maxm/8, maxm/4, maxm/2, maxm.

- At the lowest stage several random starts are solved (4 to 8, they cost
  almost nothing), and the lowest is kept. Their spread is recorded.
- Each next stage starts from the state of the stage below, on the same
  chain, so the Index set is the same. I checked this on an 8-site
  Hubbard chain in the sector (8, 0), on v3 and on "python": raising
  `maxm` and reading the energy again, or `set_initial_wf_guess` of the
  held state, sweeps from that state. The first sweep starts at its
  energy, and the bond dimension ramps from that of the state to the new
  maxm over half of the sweeps (16, 20, 25, 32, 32, 32 for 6 sweeps). The
  docstring records that a stuck state of maxm 32 comes down when it is
  swept at maxm 64, which is the reason for this order. Warm sector
  solves have two precedents in `kondo.md`: `ysrtk/subgapscan.py`, whose
  floor of 8 warm sweeps comes from "python", and
  `surrogate._warm_sector_solve`.
- Each stage sweeps in blocks until the energy changes by less than
  1e-3 |t[nh-2]| per sweep (5.6e-6 here), with `nsweeps` as the cap and a
  warning that names it. Many solves of today already meet this, so the
  stop is a guard and not the cure. `GS_SWEEP_TOL` is not touched. The
  library warning of every head solve stays unless the author picks
  otherwise.
- Two independent paths are taken up to maxm/2. The lower one goes on to
  maxm.

In the code this is a new option of `sector_state` (or a function next to
it), and `charge_scan` calls it for every sector, so the scan becomes the
lowest stage. It needs the author to change the rule of the starts in
`kondo.md` and in the docstring of `charge_scan`: today the solves at
maxm are each "from a new random start", and `SCAN_STARTS`, `again()` and
`recheck()` are built on that. On the path the starts are at the bottom,
the lowest is still kept, and a solve can no longer end above its scan.
The rule that a fresh sector solve runs at full maxm (`chain.
SECTOR_FULL_MAXM`, `session.md`) is about fresh solves, and the lowest
stage is one: it runs flat at its own maxm. The stages above are warm
starts, which ramp, as every warm start does today. The reason of that
rule is a charge that H conserves and the sector does not fix, chosen too
early at a small bond dimension. Here that is the total spin S, so the
author should read the path against that rule. This is why I add the next
point.

**Spin control (optional, I am not sure of it).** Each state is solved at
2Sz = 2S, where it is the top member of its multiplet, and
`multiplet_members` builds the lower members with S^-. This is what the
code does for (Nf, 2Sz + 2). It does not help the singlet in 2Sz = 0 when
a triplet is 1.5e-4 away from it. A term g S_tot^2 in the head Hamiltonian,
with g of the order of t[nh-2], would separate them without changing any
eigenstate. The C++ comment of `set_hamiltonian_mpo` describes this use,
but I found no Python helper for it. TASK must run with the bare H, so
the term has to be removed after the solve with the state kept, which
touches the `E0_TOL` guard. It also assumes [H, S^2] = 0. I would first
measure whether the scatter follows <S^2> of the head (it is already in
`info["su2"]`).

**Noise.** On v3 the chain's `noise` can be raised on the low stages. On
"python" the rule is not to widen `_noisy_start`. So the design does not
rest on noise. It is one arm of the measurement.

**Warm starts across twists.** I do not propose them. The state is lost
in `copy.deepcopy`, and `mps_from_site_arrays` refuses a sector session
on v3 and on "python" (`reject_sector`), so a warm start into the sector
session of another chain is new code. One
twist per job would also end. And a common start makes the errors of the
twists correlated, which `twist_scatter` cannot see.

### Two certificates in place of one

- `basis_change` reads a half state that comes from a path. The first
  version is an independent path to maxm//2 on its own chain, with the
  starts at its lowest stage. `_half_state` only has to call it, and
  nothing else changes: the chain has its own sweep record, energy and
  maxm.
- The second version is nested: the half state is the maxm/2 stage of the
  path of the full state, so nothing is solved for it and the start
  cannot enter. That state is an MPS of the sector session, so the half
  head has to be made as host data: an `nrgmps.Export` from `promote_mps`
  of it and the TASK inputs of `_head_task_inputs`. Four things are
  needed, and I read the signatures only: a `wf=` argument of `Export`;
  the sweep record of the maxm/2 stage for `real_export`, since with the
  record of the last stage the state can be refused and `basis_change`
  becomes inf; its own pair (energy, maxm) for the TASK key that
  `finish_task` checks; and `_su2_exports` taking the members from that
  export. I would do it only if the first version leaves a spread.
- `start_change` is new: the change of the curve between the two
  independent paths at maxm/2, with their energy spread in units of
  t[nh-2]. It warns naming `starts`. The package rule is that the spread
  of random starts is reported, and a nested check alone would hide it.

A large `start_change` then says that `basis_change` cannot be read. A
small one with a large `basis_change` says maxm. I would also record the
energy at which each maximum sits. A change of a public number goes to
`docs/numerical_changes.md`.

For (c) I propose nothing before the measurement finds the cut.

### A lead for interior orbitals

For a bath on an interior orbital, reversing only the second arm (o0..o9,
o19..o11, o10) leaves one long hopping, and each bond of that arm is
crossed by two links in place of three. This is not the fold that was
measured and refused, since the two arms are not interleaved. It changes
the rule of `graph_order`. I did not measure it.

## The deciding measurement

All at maxm 32, 64 and 128, v3, z = 0, with `sector=` fixed (32 for o1).
A sector solve of 30 sweeps at maxm 256 is about 510 s (section 15 of the
plan). I take from it 64 to 128 s at maxm 128, 8 to 32 s at 64 and 1 to
8 s at 32. Every task is one core with BLAS pinned. The energies alone
cannot decide, since the dimer has equal energies and different curves,
so arm D reads the curve.

**Arm D, the curve, which decides.** The 4-repeat jobs again, o1, o10 and
o13, with the same full head, and the half states built by the path (4
starts at maxm/8, then warm to maxm/4 and maxm/2). No library change is
needed: `_half_state` reads `c.head_half[(c.maxm//2, c.nsweeps)]`, so a
driver can fill it for the head and for each joined state with a chain
made as `sector_state` makes it (the sweep record kept by
`nrgmps.keep_sweep_record`, then promoted, with `head_sector` and
`head_energy`). One task per orbital holds maxm 64 and 128, 4 repeats by
the path and 4 cold ones as the control: per task 2 full heads (8 sector
solves), 64 half solves and 18 tails with TASK. The author has the run
times of the earlier 4-repeat jobs; these take about twice as long.

- (a): the four numbers of the path agree within about 0.05 and fall
  with maxm, while the cold ones scatter as before.
- (b): they agree, but stay near 0.06 to 0.1 for o1 at every maxm.
- (c): they still scatter by about 3e-2 or more with half energies equal
  to 1e-6.

**Arm A, energies only (no tail, no TASK), o1 and o10.** For the sectors
(32,0) and (33,1): 8 cold starts with 120 sweeps and the sweep record
kept (task A1: 48 solves of 120 sweeps, 1.3 to 3 hours); the same with
noise 1e-4 (task A2, the same size); and 8 paths each (in task A3). All
four sectors by 4 paths at nh = 13, 14 and 15 (48 paths, also in task
A3). Read the spread of the energy and <S^2>, and tag the first solve of
each process, since on v3 it differs from the later ones on the dimer.

- (a), stuck: the cold spread stays near 1e-2 and 5e-3 at sweep 120, and
  the paths agree to below 1e-4 at or below the lowest cold solve.
- (a), slow: the cold spread closes between sweep 30 and 120.
- (b): the paths agree in energy, <S^2> of (32,0) scatters between 0 and
  2, and the sector gaps go from below 4e-4 at nh = 14 to about 5e-3 at
  nh = 13 and 2.6e-3 at nh = 15. If they do, nh = 13 is a cheap way to
  give the head a defined center.

**Arm B, the shell (in task A3, at maxm 128).** The curve with the center
(32,0) and with (33,1), each with the set of today and with one common
set: 4 tails with TASK. Under (b) the tail parts agree with the common
set and differ by about 0.06 with the sets of today.

**Arm C, the cuts (in task A3).** One solved head, the hand-over and the
tail repeated five times with `check_basis=False`, then keep, `tol`,
`su2` and the degeneracy tolerance moved a little: about 13 tails. Under
(c) the curve jumps on an identical state. The dimer case runs locally in
minutes: the first call of a process against the later ones, with chi,
the kept states per shell, S2, the members and the size of the ground
manifold of both outcomes printed.

Task A3 is then 64 paths (about 1 minute each), 4 tails with TASK and 13
tails, which I estimate at 1.5 to 3 hours. This makes 9 tasks: three of
arm D, and A1, A2, A3 for each of o1 and o10.

## The cost per twist

In units of one 30-sweep sector solve at maxm. Today, at T > 0 with
starts = 2 and `sector=` given: three solves at maxm, one spin state, and
four half solves at 1/8 to 1/4 each. This is 4.5 to 5 units. The free
scan adds two solves from the recheck, which fires whenever the gap is
below the gain, as it is here: 6.5 to 7 units. DMRG is about half of a
twist, and TASK is the other half.

The design, per state: the low stages 0.03 to 0.1, two paths at maxm/2
0.1 to 0.2, and the last stage 0.4 to 1.0. For four states this is 2 to 5
units, 0.4 to 1.1 of the DMRG part of today with `sector=`. TASK gains
one run at maxm/2, about 12%, and there is one more tail. So a twist
costs 0.75 to 1.1 of today, and less than that against the free scan.
The number I do not know is the sweeps of the last stage from a warm
start. With the S^2 term the sweeps cost about 1.4 times more (the
figure of the C++ comment at 12 orbitals, not measured here).

## Picks for the author

1. The shell at T = 0: join the four states at every T, or keep "none at
   T = 0".
2. The starts: several at the lowest stage and warm stages above, or a
   new random start for every solve at maxm as today.
3. `basis_change`: nested on one path with `start_change` beside it, or
   the cold solve of today.
4. The spin term g S_tot^2: measure first, or leave out.
5. nh: keep 14, or the length that arm A shows to have no level at the
   Fermi energy.
