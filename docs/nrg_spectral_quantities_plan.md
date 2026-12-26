# More spectral quantities on the exact NRG: a plan

We will now see which quantities can be computed on the exact NRG in the
same way as the spectral function of a spin, and what each one would
show. For each one we say the physics, what measures it, what the code
needs, how we check it and what it costs. Nothing here is built yet. The
order at the end is a proposal, and the choice is the author's.

## 0. Status (2026-12-20, evening)

The author said "go ahead" with the proposed order and liked the items.
Built, in that order, with the author's picks of the public form:

- Item 3, charge and pair spectra: `impurity_charge_spectrum`, the
  pseudospin eta (the pick "Pseudospin eta"), rank 0 on multiplets,
  checked exactly by the particle-hole map.
- Item 2, cross spectra and S(q, w) on the exact head:
  `spectral_poles(pairs=)`, `spin_correlations`, `structure_factor`,
  `impurity_spin_spectrum(cross=True)` (the pick "spin_correlations").
- Item 5, the underscreened spin 1: a test and an example, no new code.
  The Curie weight of the plan's first guess, 4/9, is the strong-coupling
  value; at finite J the residual moment falls as 1/ln of the scale to a
  limit that depends on J.
- Item 4, the orbital pseudospin: `impurity_orbital_spectrum`, in the
  form of eta, checked by the SU(4) identity with the total spin.

The guide has a page of its own for these spectra, `nrg-spectra.md`,
split from `nrg.md` (the pick "New page"). Not built: the even operators
on the hand-over shell of `nrgmps` (item 2, second step), which needs a
design read first, as section 8 said. Of the superconductor (item 6), the
spin spectra of a spin cluster at T = 0 were built on 2026-12-26
(`spin_spectrum(Delta=)`, `spin_correlations(Delta=)`,
`docs/development.md`); the pair spectra, fermionic clusters and T > 0 are
not. A second reader derived the design on 2026-12-26. Section 9 holds the decisions on the open defaults.

## 1. What exists

The spectral function of a spin landed on 2026-12-20 (commit aaf189bd,
not pushed; `docs/development.md` 4.8j, "The spectral function of a
spin"). It is the base of every item below.

- An operator whose shift has an even charge keeps the fermion parity,
  and `spectral_poles` gives it the commutator,
  chi''(w)/pi = sum_ab (p_b - p_a) |<a|O|b>|^2 delta(w - E_a + E_b),
  and its two halves, the correlation functions p_b |<a|O|b>|^2 and
  p_a |<a|O|b>|^2, kept apart (`_sums`, `_halves`, `parts`). The kind is
  read off the shift (`nrgspectral._even`), never from a flag.
- The halves have exact sums on the start shell (`half_rules`), and the
  means of the operators are stored too (`means`).
- On spin multiplets a spin is a component of a rank-1 tensor operator
  (`_reduced_rank1`, `carry_coef`, `_pole_factor(out, 2)`).
- `spin_spectrum` (a cluster of spins 1/2 on a metal) and
  `impurity_spin_spectrum` (the spins of a fermionic cluster) give the
  components zz, pm, mp and total, of kind "chi" or "S".
- The static susceptibility is the Kubo sum over the commutator plus the
  degenerate pairs as (weight - <O>^2)/T, so it is the isothermal one at
  T > 0. At T > 0 the curve of chi'' broadens chi''/w below omega0 = T, so
  it is odd, zero at w = 0, and its integral of chi''/(pi w) is the static
  susceptibility.
- The rules of `.claude/rules/kondo.md` for this route hold for every
  item below. Do not form chi'' from S(w) by detailed balance, and
  compare the abelian route with the multiplet route by raw poles or by
  curves, never by binned poles.

## 2. Cross correlators between two spins, and S(q,w) of a chain on a metal

The quantity is S^ab_ij(w) = sum_ab p_b <a|S^a_i|b>^* <a|S^b_j|b>
delta(w - E_a + E_b) for two different spins i and j, and its
commutator. Summed with phases it gives the dynamical structure factor
S(q,w) of a chain of spins on a metal.

What it shows:

- On a chain on a metal, the magnons of the chain and how the metal
  damps them.
- How the end spins are screened while the bulk keeps its gap: the
  Haldane gap of a spin-1 chain, or the singlet-triplet gap of a dimer.
- On two impurities with their own baths and an exchange K, the
  competition of the local singlet and Kondo screening, with a quantum
  critical point at K of the order of T_K at particle-hole symmetry.

What measures it: STM spin excitation spectroscopy on chains and dimers
of adatoms, spin-polarized STM, and neutrons in the bulk.

What the code needs:

- A pair of operators (A, B) with the same shift, as a new key of
  `_sums`: weights M_A (M_B R_in) and M_A (R_out M_B) in place of
  M (M R_in), on the last shell, on the kept-discarded and
  discarded-kept blocks of the trimmed shells, and on the
  discarded-discarded pairs of `_Lean.trim`, on both modules. Both
  operators are already carried.
- On multiplets, two components q of two rank-1 operators with the same
  q. The pole factor should be the one of a single operator,
  (2S'+1)/3, but this has to be derived, not assumed.
- Operators of every spin of the cluster, not only of the spin under the
  tip (`spin_cluster_shell(operators="spin")` builds one spin today).
- The weights of i != j are not positive. The comb certificate and the
  "negative" certificate of adaptive broadening read them as one sign,
  so both need a look.
- Chains longer than the exact head (about 6 spins) need even operators
  on the hand-over shell of `nrgmps` (`handover_shell`). That is a
  second step.

How we check it:

- Dense ED of two and three spins with three Wilson sites, in a field and
  at T > 0, as `test_spin_cluster_against_dense_ed` does for one spin.
- S_ij = S_ji at B = 0, and the sum rules Tr R0 A^dag B.
- At JK = 0 the total S^z of the chain commutes with H, so sum_ij of
  S^zz_ij has all its weight at w = 0: an exact check.
- The two limits of two impurities: K far above T_K gives a peak of
  chi''_zz at K (the singlet-triplet gap), and K far below T_K gives two
  Kondo peaks.

Cost: medium for clusters up to the exact head, large for long chains.

## 3. Charge and pair spectra of an impurity

The operators are n_d - <n_d>, with shift (0, 0), and the pair
operator d_up^dag d_dn^dag, with shift (2, 0). Both keep the fermion
parity, so they take the commutator like a spin.

What it shows:

- Mixed valence: the charge susceptibility grows as the level moves to
  the Fermi energy.
- The charge Kondo effect at U < 0. There the pair operator and
  (n_d - 1)/2 play the roles of S^+ and S^z of a pseudospin, and the
  charge spectrum has the Kondo peak at the charge Kondo temperature.
- Spin against charge: at U > 0 the charge susceptibility is suppressed
  and at U < 0 the spin susceptibility is.

What measures it: gate reflectometry measures the charge susceptibility
of a dot as a quantum capacitance, and pair tunneling through dots with
an attractive U shows the charge Kondo effect in transport.

What the code needs:

- Builders: `dense_cluster_blocks(charges=, pairs=)` and
  `fermion_impurity_shell` taking them, as they take `spins=` today.
- On multiplets, both operators are spin singlets, rank 0: a
  `_reduced_rank0` (diagonal in S and M), the carry coefficient at
  rank 0, and `_pole_factor(out, 0)` = 2S'+1. This is the simplest case
  of the rank-1 work.
- A public call, `impurity_charge_spectrum` or a `kind` of
  `impurity_spin_spectrum`, which is a question for the author.

How we check it:

- Dense ED, as for the spins.
- Exact, with no new reference: the particle-hole transformation of the
  down spin, c_dn -> c_dn^dag, with the sign (-1)^n on the Wilson sites,
  maps U to -U on a particle-hole symmetric band, S^z to (n_d - 1)/2 and
  S^+ to the pair operator, up to a sign. So the charge spectrum at -U
  must equal the spin spectrum at +U, pole by pole, compared by
  resolvents.
- The Fermi-liquid relation between the spin and charge susceptibilities
  and the linear coefficient of the specific heat (Yamada and Yosida).
  Whether `nrgthermo` gives that coefficient has to be checked first.

Cost: small.

## 4. Orbital pseudospin of a two-orbital cluster

The operators are tau^z = (n_1 - n_2)/2 and
tau^+ = sum_s c_1s^dag c_2s, even and spin singlets.

What it shows: SU(4) Kondo. With two degenerate orbitals, each on its
own channel, the spin and orbital fluctuations are screened together,
with one Kondo scale above the SU(2) one at the same coupling. An
orbital splitting acts on tau as a field and separates the two scales.

What measures it: transport through carbon nanotube dots, where the two
valleys are the two orbitals and a parallel field splits them.

What the code needs: the builders of item 3 for tau, and two baths, which
both routes have (`start.F2`). Rank 0 on multiplets, as in item 3.

How we check it: at full SU(4) symmetry the spin and orbital spectra are
the same, exactly, once each is normalized. Then dense ED with one Wilson
site per channel.

Cost: small once item 3 exists.

## 5. Underscreened Kondo: spin 1 on one channel

The quantity is the spin spectrum of today, on a spin 1 that only one
channel screens.

What it shows: half of the spin is screened, and a moment 1/2 is left.
It is coupled ferromagnetically to the metal, so it is free at T = 0
with logarithmic corrections: a singular Fermi liquid. chi''/w is not
constant at low w, and the Korringa-Shiba relation does not hold.

What measures it: transport through molecular junctions with a spin 1,
where the Kondo peak and its field dependence differ from those of
spin 1/2.

What the code needs: nothing new. Two spins 1/2 with a ferromagnetic Js,
one of them on the metal, build it in `spin_spectrum`, and a two-orbital
cluster with a Hund coupling and one orbital on the bath builds it in
`impurity_spin_spectrum`. What is missing is an example and a test. Note
that the T = 0 curve holds chi''/w below the floor, which assumes a
screened spin, so for this case the curve below the floor is wrong; the
docstring says so, and the example has to read the curve above the
floor.

How we check it: the weight of the degenerate pairs at T = 0
(`info["curie"]`) is the residual moment, and `static` at T > 0 follows
C/T with a correction that falls as 1/ln(T_K/T).

Cost: almost none.

## 6. Spin and pair spectra on a superconductor

The quantities are the spin and pair spectra of an impurity on a gapped
bath (Routes A and B of `nrgpairing`).

What it shows: the singlet-doublet transition of a YSR state seen in the
spin susceptibility. On the singlet side chi_loc is finite. On the
doublet side the free moment gives a Curie weight at T = 0. The pair
susceptibility follows the change of the ground-state parity.

What measures it: ESR-STM and spin-polarized STM on superconductors,
and Andreev reflection for the pair channel.

What the code needs: today `_check_even_route` refuses even operators
with `gap`, `bound` and `delta`. Lifting it means the halves on the
pairing chain, with the subgap poles kept apart (`bound=` peaks) for
both halves, and the partition functions of the later sites of
`env_eps` and `site_log_partition` in the halves at T > 0.

How we check it: dense ED of a short BdG chain, as in
`tests/test_nrg_pairing_routeb.py`, and the Curie weight against the
doublet ground state across the transition.

Cost: large.

## 7. What not to do

The Korringa relaxation rate at T > 0, the limit of chi''/w at w -> 0,
looks like a natural next quantity (the NMR rate 1/T_1 T of the host
nuclei). It needs a resolution below T, which the NRG does not have:
there the curve is the shape of the kernel. At T = 0 the slope is
already there, as the Korringa-Shiba relation.

A dynamical correlator between the impurity and a Wilson site n, the
Kondo cloud resolved in energy, needs an operator that enters at shell
n. It is possible but larger than everything above. The static cloud is
already in `kondoscreening.py`.

## 8. A proposed order

1. Charge and pair spectra (item 3): the smallest step, with an exact
   check by the particle-hole map. It also gives the rank-0 multiplets
   that item 4 needs.
2. Cross correlators and S(q,w) on the exact head (item 2): the most
   physics for spin chains on metals.
3. The underscreened spin (item 5): an example and a test.
4. The orbital pseudospin (item 4).
5. Even operators on the hand-over shell of `nrgmps`, for long chains
   (the second step of item 2).
6. The superconductor (item 6). Open: a large `omega0` puts a false peak at
   the edge, and stray weight below the edge enters `info["static"]`.

## 9. Decisions of 2026-12-20

The author handed the open defaults back on the evening of 2026-12-20
("make yourself the choices"), after picking to keep the orbital section
of the guide with its caveat on keep. The choices, by the package
principles:

- At T = 0 the curve holds chi''/w below the floor, the linear form of a
  screened spin (Fermi liquid). Kept. No test or example reaches below
  the floor (about 5e-11 at n = 40).
- At T > 0 the curve of chi'' broadens chi''/w below omega0 = T, which
  keeps the Kramers-Kronig integral exact at a cost in spectral weight
  (0.6% at T_K, 7.6% at 10 T_K on a Kondo spin), against 9% to 37% of
  the integral lost by an unreflected Gaussian on W. Kept.
- `spin_spectrum` takes b = 0.3; the kernel lifts a linear curve by
  exp(b^2/2), 4.6%, which the guide states. Kept.
- `docs/guide/nrg.md` was split; the spectra are on `nrg-spectra.md`
  (the author's pick).
- The rows `stm.nrg_spin`, `stm.nrg_charge` and `stm.nrg_orbital` stay
  experimental with their gate tests named, as every NRG row of the
  table is; the NRG rows graduate together or not at all.
- The cross weight on the kept block of a trimmed shell is the average
  of MA*(MB R) and MB*(MA R). Kept: it is the symmetric form, the only
  one with one curve per unordered pair, and the one-sided forms differ
  by 1.6e-3 of the peak against a keep error of 6e-2 on two spins.
- The SU(4) curves of two orbitals on two baths: the scan ran on this
  computer, since D22 refused ssh. At Lambda = 4, n = 20, one twist,
  the orbital susceptibility is 51.3, 47.6, 67.1, 65.1, 64.8 and 66.2
  at keep 200, 400, 600, 1200, 2000 and 4000 (1.7 and 12 minutes for
  the last two), so it settles at 65 within about 2% from keep 600 on.
  The guide section stays with its caveat (the author's pick), its
  block at keep 400 shows the SU(4) identity, which holds at any keep.
  A truncation check that warns on two baths is left as general NRG
  work.
- The underscreened spin at T > 0 sits 0.006 to 0.011 above the T = 0
  law of its Curie weight down to T = 1e-20. Left open and recorded; no
  number of the code is known to be wrong there.
- The Curie weight of a truncated run at T > 0: the thermal population
  of states discarded early comes out a few percent low (a decoupled
  spin dimer, JK = 0, Js = 0.3, keep 200: 7.1%, 1.5% and 0.34% at
  T = 0.03, 0.1 and 0.3; 1.7% at keep 1000 and T = 0.03). The pole part
  is right and one spin is right to 4e-4, so this is a convergence in
  keep of small populations, not a bug. Recorded, not changed.
