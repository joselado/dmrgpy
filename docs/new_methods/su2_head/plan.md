# An MPS head on spin multiplets for the cluster NRG: the plan

This is a plan, not code. It is the author's pick of 2026-12-17, and
the author decides afterwards whether it is built and how far. Nothing
under `src/` or `tests/` changed for it. A few small measurements on d22
were made for it, and one check of a formula. They are in the sections
"What nrgsu2 already has" and "The honest comparison". The count of
multiplets on the head is a second measurement of the same day,
`docs/new_methods/su2_nrg/head_multiplets.md` (commit 81a97029 on the
branch `worktree-agent-a9f9e5a680a531eb9`, not merged here).

What do we want? The cluster NRG with an MPS head
(`src/dmrgpy/nrgclustermps.py`) solves the cluster and the first Wilson
sites as one MPS in sectors of the charge and of the spin projection,
$(N_f, 2S_z)$. At zero field the Hamiltonian commutes with the total
spin, and the head does not use it. A multiplet of spin $S$ is then
carried as $2S+1$ states on every bond. We want a head that keeps one
vector per multiplet, in sectors $(N_f, S)$, as `src/dmrgpy/nrgsu2.py`
does for the exact shells of the tail.

What do we find? The design below is complete, and the bottom line is
that we do not recommend building it now.

- The object is a block-sparse MPS of `pyitensor` whose blocks are
  labelled by $(Q, 2S)$ and whose tensors are reduced matrix elements.
  ITensor v3 has no non-abelian symmetry, so this is a `"python"` route.
  Its first stage is a solver of one head sector, about 2000 lines,
  that hands the state back as the dense graded MPS of the session.
- The gain depends on one ratio, $r$, the states per multiplet on the
  bonds of the head. It is measured now: $r = 2.0$ to 2.3 on the
  10-orbital head, inside the cluster and at the hand-over alike. So
  128 multiplets hold the span of 274 to 279 states.
- At $r = 2.2$ the arithmetic of a sweep drops by 3 to 4.5. But the
  arithmetic is not what the head pays for at these sizes. Against the
  abelian block sweep that `pyitensor` already has, the head on
  multiplets gains a factor 1.2 to 1.8 per sector solve between 128
  and 512 states. This does not pay for 2000 lines.
- The larger gain is elsewhere, and it is cheap. The abelian block
  sweep (`pyitensor/qndmrg.py`, off by default) with a small start is
  2.5 to 5 times faster than v3 on the sector solve we timed, at the
  same energy. Its start state, built at the full bond dimension, was
  hiding this: it takes 127 s of a 152 s solve at `maxm=256`.
- The other things the head on multiplets gives, a hand-over basis of
  whole multiplets and a state of exact spin, have cheaper routes for
  the heads measured so far. They are in the section "What the head on
  multiplets buys at r = 2.2, and the cheaper alternatives".
- The plan becomes worth building if the 20-orbital clusters are shown
  to need 1000 states or more after those steps, or if the mixing of
  spins on long clusters is shown to move the curve.

## Correction of the same night

This plan took two premises from the count of multiplets: that the
bond of the head is not what limits it, and that the wall is the
certificate or the join. A measurement made after it (d22,
`/l/ladovj1/agents/bchange/run/`) refutes both. On the 10-orbital head
the curve moves by 0.19 of the peak from maxm 128 to 256, the join
moves it by 0.02 at most, and `basis_change` at 128 under-reads that
error by about a factor of two. A larger bond does move the result, so
the gain of a cheaper bond, from the block sweep or from multiplets, is
worth more than this plan assumes. Its verdict on stage 1 should be
read again with that in mind.

## Where the head stands today

The head is the cluster plus the first `nh` = 14 Wilson sites, a
`Spinful_Fermionic_Chain_Native`, solved by v3 DMRG in $(N_f, 2S_z)$
sectors (section 9a of `../impurity_cluster_nrg/README.md`, and
`mps_gpu_plan.md` there). The left basis of the state at the Wilson
site `k0` is the start shell of an exact NRG tail (`_union_basis`,
`handover_shell`). TASK on the head gives the spectrum above
`w_join`. `basis_change`, the curve at `maxm` against `maxm/2`, is the
certificate of the truncation.

Three numbers set the problem.

- On the 10-orbital Hubbard chain at `maxm=128`, `basis_change` is 0.071
  to 0.082, above its bound of 0.05. At `maxm=256` every certificate
  passed, at 90 to 150 minutes per twist. On 20 orbitals `maxm=256` is
  not enough (0.07 to 0.13), at 3 to 4 hours and 12 GB per twist.
- The parts of one twist at `maxm=128` on one core are 435 s for the 11
  v3 sector solves, 150 s for the half heads of `basis_change` (62 s
  since the warm half) and 181 s for TASK.
- The heads of long clusters mix multiplets. On 20 orbitals four starts
  of one sector gave $\langle S^2\rangle$ between 0.97 and 1.10 at
  `maxm=128`, in a sector where a singlet and a triplet lie within 4e-4
  of each other.

The tail already has its SU(2) form. `nrgsu2` is 5.0 and 6.1 times
faster than the abelian tail on the six-orbital cluster at keep 3000
and 6000, with 2.7 to 3.4 times less memory, and the same poles to
1e-13 (`../su2_nrg/README.md`). It has no hand-over from a DMRG head,
because an abelian head gives a basis whose members are not exact
multiplets under truncation.

The count of multiplets of the same day adds three facts
(`head_multiplets.md`). The 10-orbital head is a spin singlet, and its
energy at `maxm=128` is within 2e-7 of the one at 512. The v3 sweep
does not cut inside a group of degenerate Schmidt values, so its plain
basis at `k0` is already 59 whole multiplets at `maxm=128`. And the
default joined basis is not closed under the spin: it adds 80 to 88
directions, which differ from solve to solve.

## The object: an MPS on multiplets

We will now see what is stored, how the fermion sign enters, and how
the Hamiltonian of a cluster becomes a matrix product operator of
irreducible tensor operators.

### Labels, reduced tensors and the Clebsch-Gordan structure

A bond carries multiplets. A label is $(Q, 2S)$, two integers, the
charge and the doubled spin of the block of sites to the left of the
bond, as in `nrgsu2`. The bond holds $m_{QS}$ multiplets of each label,
so it stands for

$$D = \sum_{Q,S} (2S+1)\, m_{QS}$$

states of the abelian head. The ratio $r = D / \sum m_{QS}$, the states
per multiplet, is the number that the gain depends on.

A site tensor is written with the Wigner-Eckart theorem. The site has
three multiplets, $a = 0$ (empty), $a = 1$ (the doublet) and $a = 2$
(double occupancy). Every tensor couples the left bond with the site,
the left bond first:

$$A^{[a\mu]}_{(l M_l),(r M_r)} = \langle S_l M_l;\, s_a \mu\,|\,S_r M_r\rangle\;\tilde A^{a}_{l r} .$$

Only the reduced tensor $\tilde A$ is stored, as a dict of dense
matrices `{(left label, a, right label): array (m_l, m_r)}`. The
Clebsch-Gordan coefficient is never stored. It enters through one
recoupling coefficient per contraction, which is a number that depends
on the spins of the labels only. You can think of the storage as the
one of `pyitensor/qndmrg.py`, with the charge key replaced by the pair
$(Q, 2S)$ and with a table of numbers in front of every block product.

The left vacuum has the label $(0, 0)$. The right end of the chain has
one label, $(N_f, 2S)$ of the sector, with one multiplet. So the target
sector is a boundary condition, and the MPS stands for the whole
multiplet of the head at once. This is the convention of McCulloch,
with left and right exchanged, because the NRG tail grows to the right
and needs the labels of the left block.

Three rules follow from the Clebsch-Gordan coefficients.

- **Left-orthonormal.** $\sum_{l,a} \tilde A^{a\dagger}_{lr}\tilde
  A^{a}_{lr} = 1$ for each right label. There is no weight. The matrix
  of eigenvectors of an NRG shell in `nrgsu2` is such a tensor.
- **Right-orthonormal.** $\sum_{a,r} \frac{2S_r+1}{2S_l+1}\, \tilde
  B^{a}_{lr}\tilde B^{a\dagger}_{lr} = 1$ for each left label. The
  weight is the one of the backward pass of `nrgsu2` (`_factor`).
- **Schmidt weights.** A singular value $s$ of the center matrix of a
  label $(Q, S)$ stands for $2S+1$ equal Schmidt values. Its weight in
  the norm, in the discarded weight and in the entropy is $(2S+1)s^2$.

A vector of the sweep is the list of its blocks, each multiplied by
$\sqrt{2S+1}$ of its label and flattened. Its Euclidean scalar product
is then the scalar product of the states. So the Davidson solve of
`pyitensor/dmrg.py`, the block Krylov of `pyitensor/task.py` and the
noise of a start act on it without knowing about the symmetry.

Where does the state go when a part of the code needs a dense MPS? The
reduced MPS expands to the dense graded MPS of `pyitensor/grading.py`
by multiplying every block with its Clebsch-Gordan coefficients, for
one member $M$ of the head multiplet. The expansion is exact, it costs
nothing against a sweep, and its bonds have $D$ states. It is how the
first stages reuse the abelian code, and it is the reference of every
test.

### What nrgsu2 already has

`nrgsu2` is an exact-shell NRG, and an NRG step is a left-orthonormal
MPS tensor. So a large part of the algebra is there.

- `cg`: the Clebsch-Gordan coefficients in exact fractions, cached.
- The site: the multiplet tables `_LOC_N`, `_LOC_S2`, and the reduced
  elements of $c^\dagger$ from `nrgthermo._CLOC`, with the sign of the
  doubly occupied state.
- The three coefficients of one step, `hop_coef`, `new_coef` and
  `old_coef`. They are the three special cases of the one coefficient
  that an MPS needs, see below.
- The conventions: the labels, the coupling order, the reduced element
  $\langle S'\|T\|S\rangle$ without a factor $\sqrt{2S'+1}$, and the
  parity $(-1)^{Q}$ of the block that a site operator passes.
- `SU2Start`, the start shell in multiplets, and the whole tail:
  `iterate`, the lean storage, the density matrix, the poles.
- `SU2Error`, and the habit of the module: every coefficient is a sum
  of Clebsch-Gordan coefficients at one member, and a test compares it
  with its closed form.

What is missing is the general coefficient. An MPO channel that
arrives from the left with rank $k_1$ meets a site operator of rank
$k_2$, and the two leave coupled to rank $k$. Between the coupled
states $|(l a) S\rangle$ and $|(l' a') S'\rangle$ this is

$$\langle (l'a')S'\|[L^{k_1}\times W^{k_2}]^{k}\|(la)S\rangle = \sqrt{(2S_{l'}+1)(2s_{a'}+1)(2S+1)(2k+1)}\begin{Bmatrix}S_l & s_a & S\\ k_1 & k_2 & k\\ S_{l'} & s_{a'} & S'\end{Bmatrix}\langle l'\|L\|l\rangle\,\langle a'\|W\|a\rangle ,$$

with a 9j symbol (McCulloch, eqs. 33 and 34, whose normalization of
the reduced elements is the one of `nrgsu2`). `old_coef` is the case
$k_2 = 0$. `new_coef` is the case $k_1 = 0$ times
$\langle a'\|c^\dagger\|a\rangle$. `hop_coef` is the case
$k_1 = k_2 = 1/2$, $k = 0$ times $\sqrt2\,\langle a'\|\tilde
c\|a\rangle$, since $\sum_q f^\dagger_q c_q = \sqrt2\,[f^\dagger
\times \tilde c]^0$. We checked this for the plan, with the
Clebsch-Gordan coefficients of `nrgsu2.cg` and the 9j symbols of SymPy:
the formula against the sum over Clebsch-Gordan coefficients on 3353
cases with left spins up to 3 and ranks up to 1 (largest difference
6e-16), and the three coefficients of `nrgsu2` against their cases for
left spins up to 4 (0, 2e-16 and 3e-16). So the whole sweep needs one
function, `couple(...)`, written as `nrgsu2` writes its three: the sum
over Clebsch-Gordan coefficients is the definition, and the 9j form is
the test.

A second coefficient belongs to the center. The effective Hamiltonian
is a sum of scalar products of a left part and a right part of rank
$k$, and between center tensors it carries a 6j symbol in the spins of
the two sides. It is the case $k = 0$ of the same formula.

### The spinful site and the Jordan-Wigner sign

The site is the native spinful site of the head chain, with the basis
and the operators of the `"python"` session. Its reduced operators are
not typed by hand. Each 4 x 4 site matrix is projected on the
irreducible site tensors, with the site $S^+$ fixing the phase of the
doublet, as `nrgsu2._reduced` does for a shell, and it is rebuilt as a
check (`_rebuild_error`). So the sign inside a site, the one that gives
$\langle 2\|c^\dagger\|1\rangle = -\sqrt2$, is that of the backend and
there is no sign to choose.

The pieces a site matrix can have are few. The site has three
multiplets, so a site operator has rank 0, 1/2 or 1: the scalars (1,
$n$, the double occupancy, the pair operators, the parity $F$), the
spinors ($c^\dagger$ and $\tilde c$, with $\tilde c_q = -2q\,c_{-q}$
as in `nrgsu2`) and the spin $\mathbf S$.

The Jordan-Wigner sign between sites needs nothing new. The terms come
from `MultiOperator.to_terms()`, the form the `"python"` backend
reads, where the string is written out as factors $F$ on the sites it
passes. $F = (-1)^n$ is a scalar of the site, with the reduced
elements $(1, -1, 1)$ on the three multiplets. So a hopping is a
spinor on one site, scalars $F$ in between, and a spinor on the other
site, and the fermion order is the order of the sites of the backend.
The block matrix of $c^\dagger_p$ of the last block site then carries
the parity of the whole block to its left, which is the convention of
the $F$ of `SU2Start`.

### The Hamiltonian as irreducible tensor operators

The cluster comes as `hcluster(fc, pos)`, a MultiOperator, and the head
chain adds the Wilson sites. How does a sum of products of `Cdagup`,
`Cdn`, `Nup` and so on become a sum of scalars? In four steps, all on
coefficients, with no state involved.

1. The factors of a term on one site are multiplied into one site
   matrix. Each site matrix is written as a sum of pieces, each one
   component $q$ of one irreducible site tensor of rank $k$. `Cdagup`
   is one piece, `Nup` is two ($n/2$ and $S^z$), $F$ is one.
2. The terms are expanded and collected by the tuple of their site
   tensors. A group holds an array of coefficients over the components
   $(q_1, \dots, q_n)$.
3. The array is recoupled from left to right with Clebsch-Gordan
   coefficients, into intermediate ranks $j_{12}, j_{123}, \dots$ and
   a total rank. This is an orthogonal change of basis of the
   coefficients. For a Hamiltonian that commutes with the total spin
   all the weight is at total rank 0. The norm of what is left at
   another rank, in units of the largest coefficient of $H$, is the
   measure of the broken symmetry, and above 1e-12 the route is left
   (the section "What the head on multiplets cannot do"). This check
   is exact algebra, so it does not need the looser bound of the flip
   check of the abelian route.
4. Each group and each path of intermediate ranks is one term of a
   finite-state machine, as in `pyitensor/mpobuilder.py`. A channel of
   the machine is a partial product with a definite charge and a
   definite rank. The coefficient sits on the last transition, and
   equal terms sum, the two rules of the builder. The machine is then
   compressed inside the blocks of equal charge and rank, as
   `qndmrg._compress` does inside the blocks of equal charge.

The result is a reduced MPO: one reduced matrix
$\langle a'\|W\|a\rangle$ per pair of channels, with the ranks of the
two channels and of the site tensor. A hopping needs the channels
$c^\dagger$ and $\tilde c$, where the abelian MPO needs four. An
operator that is not a scalar has the same form with its rank at the
right end: the tip operator $a^\dagger_u$ is a reduced MPO of rank 1/2
and bond dimension 1, and $S^+_{\rm tot}$ would be one of rank 1.

What does this cover? Hoppings, the Hubbard term, density-density and
Hund terms, pair hopping, and a general two-body term on four sites,
whose intermediate ranks are 0, 1/2 and 1. The steps are general in
the number of sites of a term.

## The algorithms of the head

For each algorithm we say what changes from the abelian code and what
is new.

### Two-site DMRG in a sector (Nf, S)

The sweep is the one of `qndmrg.py` with three changes.

- The two-site tensor is one matrix per label of the middle bond. Its
  rows are the pairs (left label, first site multiplet) that couple to
  that label, and its columns the pairs (second site multiplet, right
  label), with the weight of the right-orthonormal form on the
  columns. The split is an SVD per label.
- The effective Hamiltonian is, for every MPO channel $b$ of the
  middle bond, a product $L_b\,\Theta\,R_b^{T}$ from a source label to
  the labels that the rank of $b$ reaches, times the coefficient of the
  center. The environments are updated with `couple(...)`. The abelian
  code has the same sum with one target per channel.
- The truncation reads the singular values of all labels together,
  each with the weight $(2S+1)s^2$ and counted $2S+1$ times, through
  `svd._truncate`. So `maxm` counts states, as `keep` does in `nrgsu2`,
  and the two heads keep the same states where the abelian cut keeps
  whole multiplets. A cut never splits a multiplet, so the kept states
  can be below `maxm` by up to $2S$.

What stays is the schedule, the Davidson solve of `dmrg.py` called
through the module, its stops, and the sweep record. The rules of
`.claude/rules/pyitensor.md` and `session.md` apply as follows.

- **The noise.** The noise of `_noisy_start` is mixed into the Davidson
  start of the first sweep of a fresh start only, from a generator of
  the module that is reseeded per call. It is added to the flat vector,
  so its relative weight means what it means in the dense sweep. A
  random reduced block is a symmetric perturbation: it cannot leave the
  sector $(N_f, S)$, and it reaches every block of the two-site tensor.
- **The start.** A product state is not a state of definite spin, so
  the start of `sector.sector_mps` has no direct form here. The start
  is a random reduced MPS on the labels that both ends of the chain can
  reach, in a window of charge and spin around a plan, with real
  coefficients for a real $H$, brought to the right-orthonormal form
  first. Its purpose is the one of the rule: the start must have weight
  in every charge that $H$ conserves and the sector does not fix. The
  two-site update opens new labels on a bond from the labels of its
  neighbours, as it does in v3. The gate of this rule is in the
  stages. The start is drawn on the labels directly, with no truncated
  sum of product states, so it does not have the cost of the abelian
  start that the section "The constant of pyitensor, measured" shows.
- **The full bond dimension.** A fresh solve runs at the full `maxm`
  from its first sweep, with no ramp (`chain.SECTOR_FULL_MAXM`).
- **The certificate.** The energy change of the last sweep is checked
  against `GS_SWEEP_TOL` of the scale of $H$, the solve warns naming
  `nsweeps` or `maxm`, and the record is kept.
- **Real arithmetic.** $H$ is real, the Clebsch-Gordan coefficients
  are real and the start is real, so the sweep is in float64.

What is new is the scan over the spin. An abelian solve at
$2S_z = N_f \bmod 2$ finds the lowest state of any spin. A solve of
$(N_f, S)$ finds only that spin. So the charge scan becomes a scan
over $(N_f, S)$: for each of the three charges, the two lowest spins
at the scan bond dimension, and one more spin while the lowest one
sits at the upper edge, as `SCAN_EXTEND` does for the charge. The
solve at `maxm` and the recheck of a close order follow the rules of
`charge_scan`. The second spin of the head charge is the state that
`spin_states` joins at $T > 0$ today, so it is not an extra solve
there.

### The left basis and the block operators at k0

`nrgmps.Export` gives the left isometries of the state, and
`block_matrix(op, p)` contracts an MPO through the block. On multiplets
the same two things exist in reduced form. The left basis at the bond
$p$ is the list of labels with their $m_{QS}$, and the block matrix of
an operator is its left environment at $p$, a dict
`{(out label, in label): matrix}`, built with `couple(...)`. The check
that the MPO is the identity to the right of the block stays.

Three steps of the abelian hand-over are not needed any more.

- `graded_basis`, which diagonalizes $N$ and $S^z$ in the left basis
  to find the labels. The labels are in the storage.
- The joined basis and the flip $R = e^{-i\pi S^y_{\rm tot}}$. A basis
  of whole multiplets is closed under every rotation.
- `multiplet_members`, which builds $(S^+)^k|{\rm GS}\rangle$ for a head
  of $S \ge 1$, with its measure `mixing` and its warnings. The MPS is
  the whole multiplet, and its left bases are those of all members.

The union with other states stays: at $T > 0$ the ground states of the
neighbouring charges and the second spin of the head charge join the
basis. It is `_union_basis` per label: the overlaps of the left bases
are left environments of the identity, the Gram matrix is cut at
`ENRICH_TOL` squared, and there are no flip images. The enriched basis,
with $a^\dagger_u$ and $a_u$ applied to the left basis, needs the
product of a spinor with a multiplet of vectors and comes last.

### The hand-over into the tail of nrgsu2

The block Hamiltonian in the left basis is one symmetric matrix per
label. Its eigenvalues are the energies of `SU2Start`, and its
eigenvectors rotate the reduced block matrices of $c^\dagger_p$ and of
the tip operators, which become `F` and `ops`. The start goes to
`nrgsu2.spectral_poles` with the tail chain, as `tail_poles` calls
`nrgspectral.spectral_poles` today.

`nrgsu2` needs three small changes.

- An `SU2Start` that was not converted from an abelian shell: today
  `_result` reads the sum rule from the abelian anticommutator and from
  the members of the conversion. The reduced anticommutator of a tip is
  the identity per label, with the weight $2S+1$.
- `keep0=None` for a start that the entanglement has chosen, which is
  already the default of `impurity_poles`.
- The refusals: `device=` and `stop_tol=` of the tail do not exist in
  `nrgsu2`. The route refuses them with a message that names the
  abelian head.

The hand-over that the README of `nrgsu2` lists as missing is this one.
Its obstacle there, members that are not exact multiplets, does not
exist for a head on multiplets.

### TASK with a spinor tip operator

TASK needs $P\,a^\dagger_{u}|{\rm GS}\rangle$ in the one-site tangent
space of the head, and $P H P$ on it. There are two routes, and the
plan uses both, one after the other.

The first route is the abelian TASK on the expanded state. The head on
multiplets is expanded to its member $2S_z = N_f \bmod 2$ and set as
the state of the `"python"` session. `nrgmps.task_inputs`, the Krylov
stop, the join and the certificates run as they are. The cost is the
one of today at equal states, and the state is real, so the run is in
float64. Nothing new is derived.

The second route is TASK on multiplets. The state $a^\dagger|{\rm
GS}\rangle$ has another charge and another spin than the head, and an
MPS with the target at its boundary cannot hold two sectors (McCulloch
makes this point for the correction vector). The way out is that a
tangent vector has one center tensor, and the center can carry the
quantum numbers of the excitation:

$$|T\rangle = \sum_l A_1 \cdots A_{l-1}\; T_l^{[k=1/2,\,q=\pm1]}\; B_{l+1}\cdots B_L ,$$

with the $A$ and $B$ of the head and a center $T_l$ that is a tensor
operator of rank 1/2 and charge $\pm 1$ between the labels of its two
bonds. What is new:

- The center of rank $k$: its blocks connect a left label and a right
  label whose spins differ by 1/2. For a head of spin $S_0$ it holds
  both total spins $S_0 \pm 1/2$ at once. $H$ does not mix them.
- The gauge condition $A^\dagger T = 0$ per label of the row space.
- The projection of the start: the left environment of the reduced MPO
  of $a^\dagger_u$, which has rank 1/2, times the center of the head.
- The apply of $P H P$: the environments of a ket with a center of
  rank 1/2 carry the rank of the MPO channel coupled with the rank of
  the excitation. This is a second family of coefficients, a product
  of a 6j and a 9j symbol.
- The weight of a pole: the reduced weight times $(2S'+1)/2$ over the
  members of the head, as `_pole_factor` of `nrgsu2`.

What is reused: `task.block_krylov`, which reads the tangent space
through `flat`, `unflat`, `gauge`, `gauge_many`, `batch_size` and
`apply_h_many_flat`, then `_task_dict`, `_TaskStop`, the join and the
certificates. The run is one block Krylov space per charge direction
for both spin components, where the abelian route makes one per spin
and averages. `pad_bonds` and `expand_bonds` are not offered on this
route.

### basis_change

The certificate keeps its meaning, the curve at `maxm` against
`maxm/2`, both counted in states, and its bound. The half head is
built as the warm half of 2026-12-17: the full state is cut to
`maxm//2` states by an SVD sweep with the weights above, and swept
`_half_sweeps(nsweeps)` times at `maxm//2` in its sector, with no
noise. Two things are simpler. The state lives in arrays of the
module, so there is no `rebase_sector_mps` and no site index to
relabel. And the cut cannot split a multiplet. The half head keeps its
own sweep record, energy and `maxm`, which are the key of a deferred
TASK.

One thing has to be said. At equal states the abelian head has the
larger variational space, since it may break the symmetry. So
`basis_change` of the two heads at equal `maxm` need not agree, and
the comparison of the stages is against the exact route, not between
the two certificates.

### The real gauge

The tail is real. The abelian `"python"` head comes in a complex
gauge, and `real_gauge` and `real_export` bring it back with a bound
from the truncation. On multiplets the state is real by construction,
since nothing in the sweep is complex for a real $H$. `real_residual`
and `real_dropped` are 0, and the bound from the sweep record is not
needed. A cluster with complex coefficients is refused, as today.

### The deferred TASK

With the first route of TASK nothing changes: `task="defer"` saves the
arrays of the expanded head, and `finish_task` runs on any backend of
`pyitensor`, with the kernels of 2026-12-17 on a card.

With TASK on multiplets the pending object holds the reduced blocks,
their labels and the coefficient tables, all host arrays and plain
values. `PENDING_VERSION` goes to 2, and `finish_task` reads the kind
of the saved inputs. The key (cap, tolerance, join, $T$, head energy,
`maxm`) and the saved constants stay.

### The GPU rule

Every new function takes its array namespace from `backend.xp()`,
moves host data at one entry point, and writes with `setblock` and
`setrow`. It is checked under `backend.set_backend("jax")` against
NumPy on a small head.

Two honest limits. The DMRG sweep stays on the host: its blocks change
shape at every truncation, and on a device every new shape is a new
kernel (the eager TASK compiled 1267 kernels for 1632 s on the A2000).
Its docstring says so, as the rule asks. And the blocks on
multiplets are small: at 128 states a label holds a few multiplets, so
a card has nothing to gain there. The step that can gain is the apply
of TASK on multiplets at 512 states or more, a fixed list of block
products repeated for every Krylov block. It is written as stacked
products over blocks padded to the bond step of `task._Padded`, so that
it compiles once. The abelian TASK of the 10-orbital head takes 22 to
32 s on the A2000 with such kernels in float32, against 177 s on one
core, so this is the step where a card pays. On multiplets the blocks
are $r$ times smaller, and the gain of the card has to be measured
again.

## The honest comparison

We will now see what the head on multiplets gains, first as a formula
in $r$, then with the measured $r$, and against which constant of
`pyitensor`.

### The gain of the blocks, as a formula

The arithmetic of a sweep is a sum over the blocks of a bond of the
cube of their size, and its memory the sum of the squares. A multiplet
of spin $S$ sits in the $2S+1$ abelian blocks $|S_z| \le S$. So

$$G_3 = \frac{\sum_{Q,S_z}\big(\sum_{S\ge|S_z|} m_{QS}\big)^3}{\sum_{Q,S} m_{QS}^3},\qquad G_2 = \frac{\sum_{Q,S_z}\big(\sum_{S\ge|S_z|} m_{QS}\big)^2}{\sum_{Q,S} m_{QS}^2} .$$

$G_3$ is the gain in arithmetic and $G_2$ the gain in memory. The
number of MPO channels drops out: a reduced channel of rank $k$ makes
$2k+1$ products where the abelian MPO has $2k+1$ channels. With the
counts $m_{QS}$ of a bond both numbers follow with no model.

In terms of $r$ alone there is a range. If all multiplets of a charge
have one spin, $G_3 = G_2 = r$. If the spins are spread, both grow
faster. We have two calibrations.

- The shells of the six-orbital cluster of `../su2_nrg/README.md` at
  keep 3000 (job 671 on d22): $r = 2.72$ to 2.86 on the 34 shells
  after the cluster, $G_3 = 8.5$ to 10.3 and $G_2 = 4.7$ to 5.3. This
  $G_3$ is the factor 9 to 10 that `nrgsu2` reports.
- A model with $m_{QS} \propto (2S+1)\,e^{-S(S+1)/2\sigma^2}$, integer
  spins on even charges and half-integer spins on odd ones. It gives
  the numbers of the shells at their $r$, and at $r = 2.2$ it gives
  $G_3 = 4.5$ and $G_2 = 3.1$.

### The measured ratio

The count on the 10-orbital head (`head_multiplets.md`, v3, the sector
$(24, 0)$, a spin singlet) gives these numbers.

- States per multiplet on the bonds 3 to 17: 1.90 to 2.04 at
  `maxm=64`, 2.03 to 2.21 at 128, 2.10 to 2.23 at 256 and 2.10 to 2.30
  at 512. Inside the cluster and at `k0` it is the same. The 6-orbital
  head gives 2.07 to 2.17. So $r$ is about 2.2 and grows slowly.
- The weight sits in low spins: 0.94 or more of it is in $S = 0$ and
  $S = 1/2$. The multiplets at the cut have $S = 1$ to 2, and they set
  $r$.
- 128 multiplets hold the span of 274 to 279 abelian states, with a
  discarded weight at `k0` of 9.3e-11, against 4.3e-8 for 128 states.
  The span of 256 states needs 116 multiplets.
- The head here is also particle-hole symmetric, and counting
  multiplets of spin and pseudospin together gives 4.0 to 4.4 states
  per multiplet. A chemical potential, a doped cluster or an asymmetric
  band breaks this, so the plan does not use it.

So at $r = 2.2$ we take $G_3$ between 3 and 4.5 and $G_2$ about 3. The
counts $m_{QS}$ are in the saved arrays of that measurement, and the
exact $G_3$ of the head follows from them with the formula above. We
did not compute it.

### The constant of pyitensor, measured

How much slower is `pyitensor` than v3 on this problem? We timed one
cold solve of the sector $(N_f, 2S_z) = (24, 0)$ of the 10-orbital
Hubbard head ($U = 0.6$, $t = 0.3$, the bath on orbital 0, 14 Wilson
sites, $z = 0$), 20 sweeps, one core on d22, BLAS on one thread (jobs
672, 677, 683, 686, 688 and 693). "Block" is the abelian block-sparse
sweep of `pyitensor/qndmrg.py`, which is off by default and was turned
on in the driver script.

The first runs gave 8.7 s, 28.3 s and 154.8 s for the block route at
`maxm` 64, 128 and 256, so it seemed to lose to v3 from 256 states on,
with 3.0 GB against 0.15 GB. A profile showed where the time goes: 128
of 141 s are in the start state. `sector.sector_mps` sums $4m + 8$
product states and truncates the sum to the bond dimension $m$, and
the sector solve asks for $m$ = `maxm`. This costs the cube of `maxm`
before the first sweep. For the next runs the driver script capped the
bond dimension of the start at 64, and left the sweeps at the full
`maxm` from the first one.

| `maxm` | v3 | block, start at `maxm` | of which the start | block, start at 64 | of which the sweeps | v3 / block |
|---|---|---|---|---|---|---|
| 64 | 38.6 s | 8.3 s | 2.6 s | 8.3 s | 5.4 s | 4.7 |
| 128 | 56.7 s | 26.7 s | 17.4 s | 11.2 s | 7.8 s | 5.1 |
| 256 | 90.7 s | 151.9 s | 126.7 s | 26.2 s | 18.6 s | 3.5 |
| 512 | 150.6 s | not run | | 60.1 s | 39.8 s | 2.5 |

The last column is v3 against the block route with the start at 64.
The energies of the block route with the small start, minus those of
v3, are -4.5e-7, -4.7e-9, -8.6e-11 and 3e-12. At 256 the small start
and the full start end at the same energy to 1e-14. The block route is
within 1e-8 of its final energy after 2 sweeps at every `maxm`, v3
after 6 to 11 at 64 to 256. The peak memory of the process was 0.15 GB for v3 at
512, 3.0 GB for the block route with the full start at 256, and
0.63 GB for the block route with the small start at 512.

What does this say?

- `pyitensor` is not slower than v3 here. Its block sweep is 2.5 to 5
  times faster per sector solve, once the start is small.
- The sweeps of the block route grow by 1.4, 2.4 and 2.1 per doubling
  of `maxm`. This is far from the cubic law. At these sizes the blocks
  are small, and the time is the bookkeeping of many small products,
  not their arithmetic.
- v3 grows by 1.5 to 1.7 per doubling, for the same reason.

These are single runs of one sector with one seed, with other jobs on
the host. They fix the times to about 10%, and they do not say how the
small start does on other sectors. The start rule of the package is
guarded by its own tests, and a small start has to pass them over many
draws before it is used.

### The cost model and the table in r

The head on multiplets is a block sweep with about half the labels and
with blocks $r$ times smaller. Its time for the solve above is

$$T_{\rm SU(2)}(M, r) \simeq T_{\rm fix}(M) + \frac{T_{\rm arith}(M)}{G},\qquad G_2 \le G \le G_3 .$$

$T_{\rm arith}$ is the part of the abelian block sweeps that grows
with the blocks. We take it as the sweep time minus 4.5 s, our reading
of the 5.4 s at 64 states, where the blocks are tiny. $T_{\rm fix}$ is
the rest: the start, the MPO, the expansion and the bookkeeping of the
sweeps. The recoupling adds terms to the bookkeeping and fewer labels
remove some, so we leave it unchanged. The table gives the model at
equal states, so at equal span.

| $r$ | $G_2$ | $G_3$ | 128 states | 256 states | 512 states | gain at 256 | gain at 512 |
|---|---|---|---|---|---|---|---|
| 1.5 | 1.5 | 1.5 | 10 s | 21 to 22 s | 48 to 49 s | 1.2 | 1.2 to 1.3 |
| 2.0 | 2.6 | 3.4 | 9 s | 16 to 18 s | 35 to 39 s | 1.5 to 1.6 | 1.6 to 1.7 |
| 2.2 | 3.1 | 4.5 | 9 s | 15 to 17 s | 33 to 36 s | 1.6 to 1.7 | 1.7 to 1.8 |
| 2.5 | 4.0 | 6.6 | 8 to 9 s | 14 to 16 s | 30 to 34 s | 1.7 to 1.8 | 1.8 to 2.0 |
| 3.0 | 5.7 | 11.3 | 8 s | 13 to 15 s | 28 to 31 s | 1.8 to 2.0 | 1.9 to 2.2 |
| 4.0 | 10.2 | 26.7 | 8 s | 13 s | 26 to 28 s | 1.9 to 2.1 | 2.1 to 2.3 |
| block, abelian, measured | | | 11.2 s | 26.2 s | 60.1 s | | |
| v3, measured | | | 56.7 s | 90.7 s | 150.6 s | | |

The entries are seconds for one sector solve of 20 sweeps. $G_2$ and
$G_3$ are those of the model distribution at each $r$. The gains are
against the abelian block route with the small start.

For which $r$ does the head on multiplets win at equal accuracy?
Against v3 it wins for every $r$ of the table, but so does the abelian
block route, and most of the factor is the block route. Against the
abelian block route it wins for every $r$ above 1 in this model, by a
factor that stays below 2.3 up to $r = 4$ at these sizes. The factor
is bounded by the fixed part, which the symmetry does not reduce. Only
where the arithmetic is most of the time, at 1000 states or more, does
the gain go to $G$: 3 to 4.5 in time and about 3 in memory at
$r = 2.2$.

In memory the abelian block route needs 0.63 GB at 512 states, so
memory decides nothing at the sizes of today.

Three caveats. The table is one sector solve. A twist has 11 of them,
more with the scan over the spin, and a TASK of 181 s that the first
stages do not touch. The fixed part of 4.5 s is a reading, not a
measurement. And nothing here is measured on the 20-orbital head,
whose sector solves are the ones that take hours on v3.

### What the head on multiplets buys at r = 2.2, and the cheaper alternatives

We will now say plainly what the 2000 lines of the first stage buy for
the heads measured so far.

- **In time**: a factor 1.2 at 128 states, 1.6 to 1.7 at 256 and 1.7
  to 1.8 at 512, per sector solve, over the abelian block route. The
  scan over the spin takes part of it back, since it makes 1.5 to 2
  times the solves.
- **In bond**: at equal time about 1.7 times the states once the
  arithmetic leads, and less than that today.
- **In the hand-over**: a basis of whole multiplets by construction.
  But the count shows that v3 already cuts whole multiplets, so its
  plain basis at `maxm=128` is closed (59 multiplets). What is not
  closed is the default joined basis, which adds 80 to 88 directions
  that change from solve to solve.
- **In the state**: an exact spin. On the 10-orbital head the abelian
  state is already a singlet to 2.6e-8 in $\langle S^2\rangle$. The
  mixing was seen on 20 orbitals only.

So at $r = 2.2$ stage 1 is not worth building now. The same count
shows that the energy of the head at `maxm=128` is within 2e-7 of the
one at 512 while `basis_change` reads 0.07, so the wall may be the
hand-over or the certificate and not the bond. A head with more states
per second is then not the cure. The cheaper steps we see, in the
order we would take them:

- **The abelian block sweep with a small start**, for the sector
  solves of the head. Measured: 2.5 to 5 times faster than v3 on one
  sector, at the same energy. It needs a cap on the bond dimension of
  the start, the start gates of `test_sector_start.py` over many draws
  with that cap, and the measurement on more sectors and on 20
  orbitals. About 100 to 200 lines with its tests. One thing has to
  come with it. The truncation of `"python"` does not keep the members
  of a degenerate group together, as v3 does, so its plain basis would
  not be closed. The cut needs the same rule, a few lines in the split
  of the block sweep.
- **A closed hand-over basis from the abelian head.** For a singlet
  head, the plain basis in place of the joined one, or a basis closed
  under the block spin: the block $S^2$ is diagonalized in the left
  basis and cut multiplets are dropped or completed. This is being
  measured by a separate agent now, and we did not measure it. About
  100 to 200 lines.
- **The tail of nrgsu2 from the abelian head.** When the hand-over
  basis is closed, `nrgsu2.multiplets` converts its shell, and the tail
  runs on multiplets with the gain of `../su2_nrg/README.md`. The plain
  basis of v3 is closed to 2e-3 in $S^2$ at 128 states. Whether this is
  enough for the conversion is not measured. Up to 150 lines.
- **The spin of a long cluster**, if it is shown to move the curve: the
  tools of `../impurity_cluster_nrg/spin_control_design.md`, which do
  not need a new engine.

When does the head on multiplets come back? When a cluster is shown to
need 1000 states or more after these steps, where the gain is 3 to 4.5
in time and 3 in memory. Or when the mixing of multiplets on long
clusters is shown to limit the curve and the cheaper tools fail. The
design above is written so that it can be started then.

## What the head on multiplets cannot do, and the fall-back

The route is taken only when the recoupling of the Hamiltonian leaves
nothing outside rank 0. In every other case the abelian head runs, and
a warning names the switch and the term that caused it, by the rule of
the package. The abelian head then applies its own rules.

- **A field, $B \ne 0$.** A Zeeman term is the component $q = 0$ of a
  tensor of rank 1. The route falls back. The abelian cluster head
  refuses a cluster that breaks the spin flip, so there the call ends
  with that refusal, and the spin route of `nrgmps` is the one with a
  field.
- **Spin-orbit coupling.** A hopping that depends on the spin has a
  part of rank 1. The route falls back. The abelian head takes it only
  if $H$ is real, keeps $S^z$ and keeps the flip.
- **A cluster that breaks the spin flip.** It also breaks SU(2). The
  route falls back and the abelian head refuses it (`FLIP_TOL`).
- **A cluster that keeps the flip and breaks SU(2)**, an XXZ or Ising
  coupling. The route falls back and the abelian head runs. This is
  the case where the fall-back gives a result.
- **The spin route with a free head of $S \ge 1$.** `nrgmps` with
  `su2="auto"` joins the members of such a head. Its chains have
  impurity sites with a charge penalty, a composite tip vertex, and
  often an anisotropy or a field. The plan covers the cluster route
  only, and the spin route keeps its abelian head.

Also outside the route: the enriched basis before its stage,
`pad_bonds` and `expand_bonds` of TASK on multiplets, the device route
and `stop_tol` of the tail, two bath channels, and v3 or `julia_live`
as the solver.

## The stages

The stages apply if the head is built, now or after the cheaper steps
of the section "What the head on multiplets buys at r = 2.2, and the
cheaper alternatives". Each stage is useful alone. The lines are
estimates for `src/`, with `qndmrg.py` (900 lines) and `nrgsu2.py`
(1180 lines) as the scale. The
gates follow the rule of the package: agreement with ED at small size
on two models, and with the abelian head, the second MPS backend, to
rounding where both are exact. The two models are the Hubbard dimer
and the Hund dimer of the tests of `nrgclustermps`, whose head at
$N_f = 6$ is a triplet.

**Stage 1. One head sector on multiplets, handed back dense.** About
2000 lines: the coefficient and the reduced site operators (300), the
reduced MPO from a MultiOperator with its SU(2) check (600), the
reduced MPS, its canonical forms, the split and the expansion (450),
and the two-site sweep with its start, noise, record and certificate
(650). It comes after the abelian block sweep with the small start,
which is its reference in time. The solver sets the expanded state
on the `"python"` session of the head chain, as `qndmrg.sector_gs`
does, so
`handover_shell`, the abelian tail, TASK and `basis_change` run on it
unchanged. What it gives alone: the energy and the exact spin of every
sector, so the order of a singlet and a triplet 4e-4 apart; a head
with no contamination in the abelian route; and the time of a sector
solve on multiplets, which replaces the model of the comparison by a
number. Gates:

- The reduced MPO, expanded, is the dense MPO of `"python"` as a
  matrix on chains of up to five sites, to 1e-13, for the two models
  and one term on four sites. One refusal per mechanism: a field, a
  spin-dependent hopping, an Ising coupling.
- The coefficient against its 9j form on every case up to spin 6, as
  the test of `nrgsu2` does for its three.
- The energy of every sector $(N_f, S)$ against ED restricted to that
  sector, on the two models, at saturation to 1e-10.
- The expanded state against the abelian head at saturation: the
  energy to 1e-10 and the curve of `cluster_poles` to the rounding of
  the tail. Below saturation, the discarded weight of the sweep
  against the dense SVD of the expanded state.
- The start rule, over many draws: a Kondo spin at $\Delta = 0$, whose
  impurity occupation is conserved, and a dimer of two uncoupled
  halves, whose spins are conserved separately, against ED of the
  sector.

**Stage 2. The hand-over on multiplets and the tail of nrgsu2.** About
450 lines: the reduced block matrices, the union per label, the direct
`SU2Start`, and the three changes of `nrgsu2`. It gives the tail at
the speed of `nrgsu2` and the basis without the join and the members.
Gates:

- The poles against the route of stage 1 followed by
  `nrgsu2.multiplets` on its abelian shell, to 1e-10 of the peak.
- A whole-block head against the exact-shell route of `nrgsu2`, the
  test of `test_whole_block_handover_is_the_exact_route`, on the two
  models.
- The sum rule of a tip, and at $T > 0$ the union with the second
  spin, on the dimer with $J = 0.01$ of the tests.

**Stage 3. The route in `cluster_poles`.** About 600 lines: the scan
over $(N_f, S)$ with its starts and its recheck, the warm half head,
the certificates, the fall-backs with their warnings, the keyword, the
deferred TASK of the expanded head, the capability row, the README and
the ledger. TASK is still abelian. Gates:

- The curve against the exact route on the 6-orbital cluster, inside
  the spread of the exact route over keep, as the gates of
  2026-12-12.
- The 10-orbital head at 128 and 256 states: `basis_change`, the time
  of a twist and the memory, next to the abelian head.
- One fall-back per mechanism, each with its warning.
- The warm half head the same to the bit in two calls.

**Stage 4. TASK on multiplets.** About 1100 lines: the tangent space
with a center of rank 1/2, the second family of coefficients, the
fused apply, the interface of `block_krylov`, the pending object of
version 2 and the padded products. It removes the dense TASK, the last
step that costs as the abelian route. Gates:

- The resolvent against dense ED on the two models with a short Wilson
  chain, at saturation, to 1e-10.
- The curve against the abelian TASK on the expanded state of one
  head, a singlet and a doublet. The two tangent spaces are the same
  space, so the converged poles agree. The curves are compared, never
  the Krylov entries.
- NumPy against JAX on a small head.

**Stage 5. What is left.** The enriched basis (250 lines), the timing
of TASK on a card at 512 states or more, and two bath channels with
the two-orbital site of `nrgsu2`.

Stages 1 to 3 are about 3050 lines and stages 1 to 4 about 4150, plus
tests of about a third of that.

## Risks, ranked

1. **The gain is small at the measured ratio.** At $r = 2.2$ and up
   to 512 states the model gives a factor 1.2 to 1.8 over the abelian
   block sweep, because the time is bookkeeping and not arithmetic. The
   recoupling adds bookkeeping. If it adds more than we assume, the
   factor goes to 1. The first thing stage 1 measures is the time of a
   sweep on multiplets on the head of the table.
2. **A sign or a factor in the recoupling.** The coefficient of the
   center, the weights of the right-orthonormal form and the second
   family of TASK are where two derivations can differ. The defence is
   the one of `nrgsu2`: every coefficient is defined by a sum over
   Clebsch-Gordan coefficients, tested against its closed form, and
   every contraction is tested against the dense one on the expanded
   state.
3. **The sector solve still has local minima.** On 20 orbitals the
   starts of one sector land in orthogonal states up to 1e-2 apart
   (`spin_control_design.md`, step 0). Those are not mixtures of the
   members of one multiplet, so the symmetry does not remove them. The
   starts, the retries and the spread of `charge_scan` stay.
4. **The scan over the spin.** It makes 1.5 to 2 times the sector
   solves of a twist, and it can order two spins wrongly when their
   gap is below the gain of the truncation. The recheck is the one of
   the charge scan, and at $T > 0$ both spins join the basis.
5. **The start and a hidden conserved charge.** A block sweep
   conserves every charge of $H$ exactly, and this is why `qndmrg` is
   off by default. The random reduced start has weight in every block,
   but the gate over many draws decides, not the argument.
6. **The truncation by multiplets and its certificate.** A wrong
   weight $2S+1$ in the discarded weight gives a wrong certificate with
   no error. Labels whose singular values are close are cut together or
   not at all, so the kept states step by $2S+1$. The gate compares the
   discarded weight with the dense SVD.
7. **The noise inside a multiplet.** It cannot break the symmetry, so
   it cannot repair a start that lacks a label on an outer bond. Only
   the two-site update opens labels. If a sector is found to stall, a
   subspace expansion on multiplets is the tool, and it is not in the
   plan.
8. **The 6j and 9j symbols at large spin.** The sums run in exact
   fractions and are cached. Up to spin 6 the check above took
   seconds. A head with spins above about 10 needs the closed forms in
   floats, tested against the fractions.
9. **TASK on multiplets is the largest new piece**, and its Krylov
   entries cannot be compared with the abelian ones, only curves. It
   is last for this reason.
10. **A second engine to keep.** About 4000 lines serve one route, and
    the abelian head stays as the fall-back, so every later feature of
    the head has two forms.

## The decisions for the author

1. The head on multiplets.
   - "Not now, the cheaper steps first": nothing is built, and this
     plan stays as the record. It is what we recommend at $r = 2.2$.
   - "Stage 1 as an experiment": about 2000 lines for the exact spin of
     every sector and a measured time, with an expected factor of 1.2
     to 1.8.
   - "Stages 1 to 3": about 3050 lines, a route in `cluster_poles` with
     the abelian TASK.
   - "All four stages": about 4150 lines.
2. The abelian block sweep of `"python"` with a small start, for the
   sector solves of the head.
   - "Gate it and switch": 2.5 to 5 times faster than v3 on the sector
     we timed; it needs the start gates over many draws, the cut that
     keeps degenerate groups, and about 100 to 200 lines.
   - "Measure more first": the same driver on the 11 sectors of a twist
     and on the 20-orbital head, with no change of the code.
   - "Leave v3": nothing moves.
3. The tail on multiplets from the abelian head.
   - "Measure it": whether the plain basis of v3, closed to 2e-3, goes
     through `nrgsu2.multiplets`, and what the tail gains.
   - "Wait for the result on the hand-over basis": the separate
     measurement of the joined basis decides first.

The next three matter only if the head on multiplets is built.

4. What `maxm` counts on it.
   - "States": the meaning and the bound of `basis_change` of today.
   - "Multiplets": the knob of the cost, and other numbers than today.
5. The scan over the spin.
   - "The two lowest spins of each charge, one more at the edge": no
     input needed, 1.5 to 2 times the solves.
   - "The spin from the caller, `sector=(Nf, 2S)`": no extra solve,
     and the caller has to know the spin.
6. The model of the agents that build it, and the default afterwards.
   - "Fable for stage 1 and stage 4, Opus for 2 and 3, opt-in keyword":
     the recoupling and the tangent space are derivations where a sign
     decides, and no result moves.
   - "Opus for all with Fable as reviewer of the coefficients, opt-in
     keyword".
   - "On by default for every cluster that has the symmetry", once the
     gates of stage 3 pass: the results of those clusters move, with an
     entry in the ledger.

## Papers

Only what was opened for this plan is listed.

- I. P. McCulloch, From density-matrix renormalization group to matrix
  product states, J. Stat. Mech. P10014, arXiv:cond-mat/0701428. Its
  section on non-abelian symmetries has the normalization of the
  reduced elements used here, the 9j coefficient of two operators on
  two subsystems (eqs. 33 and 34), the weights of the center matrix
  (eqs. 42 and 43), the recursion of the environments (eq. 49), and the
  remark that an MPS holds one sector while a superblock wavefunction
  holds several. The full text was read.
- I. P. McCulloch and M. Gulacsi, The non-abelian density matrix
  renormalization group algorithm, Europhys. Lett. 57, 852,
  arXiv:cond-mat/0012319. Abstract only: block states as irreducible
  representations, tested on the Hubbard chain.
- A. Weichselbaum, Non-abelian symmetries in tensor networks: a quantum
  symmetry space approach, Ann. Phys. 327, 2972, arXiv:1202.5664, and
  QSpace, an open-source tensor library for abelian and non-abelian
  symmetries, SciPost Phys. Codebases 40, arXiv:2405.06632 (Apache 2.0,
  C++ used from MATLAB). Abstracts only. QSpace stores the
  Clebsch-Gordan tensors, which serves any Lie group. For SU(2) alone
  with one site type, coefficients computed from spins are less code.
- A. I. Toth, C. P. Moca, O. Legeza and G. Zarand, Density matrix
  numerical renormalization group for non-abelian symmetries, PRB 78,
  245109, arXiv:0802.4332. Abstract only. It is the reference of
  `nrgsu2`.
- S. Keller and M. Reiher, Spin-adapted matrix product states and
  operators, J. Chem. Phys. 144, 134101, arXiv:1602.01145, and
  S. Sharma and G. K.-L. Chan, Spin-adapted density matrix
  renormalization group algorithms for quantum chemistry, J. Chem.
  Phys. 136, 124121, arXiv:1408.5039. Abstracts only: the
  Wigner-Eckart form of the MPO of a two-body Hamiltonian, and the
  statement that the gain is largest for low-spin states.
- P. Schmoll, S. Singh, M. Rizzi and R. Orus, A programming guide for
  tensor networks with global SU(2) symmetry, Ann. Phys. 419, 168232,
  arXiv:1809.08180. Abstract only: fusion trees are stored in place of
  the Clebsch-Gordan tensors.
- C. Hubig, I. P. McCulloch and U. Schollwoeck, Generic construction
  of efficient matrix product operators, PRB 95, 035129,
  arXiv:1611.02498. Abstract only: the compression of an MPO built
  from terms.
- C. Plorin and M. Potthoff, Kondo screening and indirect magnetic
  exchange through a conventional superconductor studied by the
  density-matrix renormalization group, PRB 110, 085119,
  arXiv:2406.05029. Abstract only: an SU(2) DMRG of impurity spins on
  chains attached to a superconductor.
