# The exact-shell NRG on spin multiplets

This folder documents `src/dmrgpy/nrgsu2.py`, the exact-shell NRG of
`nrgspectral.py` run on spin multiplets. The tests are
`tests/test_nrgsu2.py`, the timing script is `bench_hub6.py` here, and
the capability row is `stm.nrg_cluster`, experimental.

What is the problem? The abelian route labels the states of a shell by
the charge and the spin projection, (Q, 2Sz). It diagonalizes every
block, also those of negative 2Sz, and then averages the pairs
(Q, 2Sz) and (Q, -2Sz). At zero field H commutes with the total spin, so
a multiplet of spin S appears in 2S+1 blocks with the same energy. All
of them are diagonalized, and the abelian route does 2S+1 times the work
that one multiplet needs. On the six-orbital hub cluster of
`docs/new_methods/impurity_cluster_nrg/ladder.py` the sum of d^3 over
the blocks (Q, 2Sz) is 9 to 10 times the sum over the blocks (Q, S) of
the highest-weight states.

The idea is the one of the non-abelian NRG (Toth, Moca, Legeza and
Zarand, PRB 78, 245109; Weichselbaum, Ann. Phys. 327, 2972). We keep one
state per multiplet, the highest-weight state |Q S S>, and every
operator is stored as its reduced matrix element. The iteration, the
truncation, the complete basis of Anders and Schiller and the full
density matrix of Weichselbaum and von Delft (PRL 99, 076402) are those
of `nrgspectral`, with a factor of a Clebsch-Gordan sum where a sum over
members was. The result is the same poles, with the same weights, as the
abelian route.

## How to call it

The public calls take this route by themselves. Since 2026-12-18
`nrgspectral.impurity_poles` and `impurity_didv` run on multiplets by
default (`su2="auto"`) when the shell allows it, and on the abelian route
otherwise (section 8). The shell needs the total S^+ between its
eigenstates. `nrgspectral.dense_cluster_blocks` computes it and returns
it on its E (a `ClusterEnergies`, a dict with the attribute `Sp`), and
`nrgspectral.fermion_impurity_shell` takes it from there, or as `Sp=`
for energies built elsewhere.

```python
from dmrgpy import nrgspectral
# H, cup, cdn: the cluster in a Fock basis, real gauge, zero field
E, F, ops = nrgspectral.dense_cluster_blocks(H, cup, cdn, v=0,
                                             tips={"end": 0})
start = nrgspectral.fermion_impurity_shell(E, F, ops, mu=mu)
es, didv, info = nrgspectral.impurity_didv(es, start, Gamma, T, keep=3000)
# info["su2"] is True: every twist ran on multiplets
```

The functions of `nrgsu2` can also be called directly. Its builders
`dense_cluster_blocks`, `fermion_impurity_shell`, `cluster_shell` and
`spin_cluster_shell` take the arguments of their `nrgspectral`
namesakes, and `dense_cluster_blocks` returns S^+ as a fourth output.

```python
from dmrgpy import nrgspectral, nrgsu2
E, F, ops, Sp = nrgsu2.dense_cluster_blocks(H, cup, cdn, v=0,
                                            tips={"end": 0})
start = nrgsu2.fermion_impurity_shell(E, F, ops, Sp=Sp, mu=mu)
r = nrgsu2.impurity_poles(start, Gamma, n=40, Lambda=2.0, D=0.5, z=0.0,
                          keep=3000, T=T)
om, wt = r.by_operator["end_up"]
A = nrgspectral.curve(es, om, wt, T=T, omega_N=r.omega_n[-1], b=0.5)
```

- `nrgsu2.multiplets(start, tol=1e-8)`: converts the start shell to
  multiplets and checks the symmetry. `impurity_poles` and
  `spectral_poles` call it themselves, so call it only to reuse one
  conversion for several twists.
- `nrgsu2.impurity_poles` and `nrgsu2.spectral_poles`: the calls of
  `nrgspectral` with the same keywords and the same result. `keep` and
  `keep0` count states, the sum of 2S+1 over the kept multiplets, as on
  the abelian route, so the two keep the same states. The result is an
  `NRGSpectrum` with the poles of each operator, binned or raw;
  `nrgspectral.curve`, `thermal_didv` and `broaden` take them as they
  are. `r.nkept_multiplets` is the number of kept multiplets per shell.
- A shell that breaks the spin symmetry raises `nrgsu2.SU2Error`, a
  `ValueError`: a Zeeman field, an anisotropy, or an operator that is not
  a spin-1/2 tensor operator. Such a shell goes to `nrgspectral`.

## 1. Conventions

A label is (Q, 2S), two integers. An operator T is a spin-1/2 tensor
operator when its components T_q, q = +1/2 and -1/2, satisfy

$$\langle Q' S' M'|T_q|Q S M\rangle = \langle S M; \tfrac12 q|S' M'\rangle\,\langle Q' S'\|T\|Q S\rangle,$$

with the Clebsch-Gordan coefficients of Condon and Shortley. The
operators of the route are the creation operators of a spin up,
f^dag_q with q = s/2, and the tip operators, which are creation
operators too. So the poles of a tip are those of its component
q = +1/2, the spin up, as in `nrgspectral`.

One Wilson site has three multiplets: a = 0 (empty, S = 0), a = 1 (one
electron, S = 1/2) and a = 2 (two electrons, S = 0). In the local basis
of `nrgthermo` (|0>, |up>, |dn>, |up dn>), with |up dn> = c^dag_up
c^dag_dn |0>, the reduced elements of c^dag are

$$\langle 1\|c^\dagger\|0\rangle = 1,\qquad \langle 2\|c^\dagger\|1\rangle = -\sqrt2 .$$

The second one follows from
<up dn|c^dag_up|dn> = 1 and <1/2 -1/2; 1/2 1/2|0 0> = -1/sqrt2.

Shell n+1 is shell n times one site, coupled with the old shell first:

$$|(l a) S M\rangle = \sum_{m_l m_a}\langle S_l m_l; s_a m_a|S M\rangle\,|l\,m_l\rangle|a\,m_a\rangle .$$

An operator of the site, c or c^dag, carries the parity (-1)^{Q_l} of
the old state it passes, as in `nrgspectral`. An operator of the old
shell acts as O x 1 and carries no sign.

## 2. One step, derived twice

One step needs three coefficients. Each one is computed in the code by
a sum over Clebsch-Gordan coefficients at one member (`hop_coef`,
`new_coef`, `old_coef`), and each one has a closed form in a 6j symbol.
The test `test_recoupling_coefficients_have_their_closed_forms` compares
the two for every spin of the old shell up to 6, on 323 cases, to 1e-13.
The two derivations agree, with no sign or factor to choose.

**The hopping.** The new site couples to the last site of the old shell
by t sum_q (f^dag_q c_q + h.c.). This is a scalar, so it is diagonal in
S and does not depend on M, and we read it at M = S. Between the coupled
states |(l a) S> and |(l' a') S>, with a' = a - 1, it is t (-1)^{Q_l}
times h <l'||f^dag||l>, where the CG sum is

$$h = \sum_{q}\sum_{m_l}\langle S_l m_l; s_a m_a|S S\rangle\,\langle S_{l'} m_l{+}q; s_{a'} m_a{-}q|S S\rangle\,\langle S_l m_l;\tfrac12 q|S_{l'}\, m_l{+}q\rangle\,\langle a', m_a{-}q|c_q|a\, m_a\rangle ,$$

with m_a = S - m_l. For the closed form, c_q is not a tensor component
itself. The operator c~_q = -2q c_{-q} (c~_{+1/2} = -c_dn,
c~_{-1/2} = c_up) is one, with <0||c~||1> = sqrt2 and <1||c~||2> = 1.
Then sum_q f^dag_q c_q = sum_q 2q f^dag_q c~_{-q} is the scalar coupling
of two spin-1/2 tensors on two subsystems, and the recoupling of
Edmonds (7.1.6) in the convention above gives

$$h = (-1)^{S_l + s_{a'} + S + 1/2}\,\sqrt{(2S_{l'}+1)(2s_{a'}+1)}\,\begin{Bmatrix} S_{l'} & S_l & \tfrac12\\ s_a & s_{a'} & S\end{Bmatrix}\langle a'\|\tilde c\|a\rangle .$$

**The creation operator of the new site.** It becomes the f^dag of the
next hopping. Its reduced element between |(l a) S> and |(l a+1) S'> is
(-1)^{Q_l} times

$$\langle (l a') S'\|c^\dagger\|(l a) S\rangle = \frac{1}{\langle S M;\tfrac12\tfrac12|S' S'\rangle}\sum_{m_l}\langle S_l m_l; s_a m_a|S M\rangle\,\langle S_l m_l; s_{a'}\, m_a{+}\tfrac12|S' S'\rangle\,\langle a', m_a{+}\tfrac12|c^\dagger_\uparrow|a\, m_a\rangle ,$$

read at M' = S', q = +1/2, M = S' - 1/2. The closed form (Edmonds
7.1.8, an operator on the second subsystem) is

$$(-1)^{S_l + s_a + S' + 1/2}\,\sqrt{(2S+1)(2s_{a'}+1)}\,\begin{Bmatrix} s_{a'} & S' & S_l\\ S & s_a & \tfrac12\end{Bmatrix}\langle a'\|c^\dagger\|a\rangle .$$

**An operator of the old shell.** A tip operator, or the f^dag of the
start shell, is carried as O x 1. Its reduced element between
|(l a) S> and |(l' a) S'> is <l'||O||l> times

$$\frac{1}{\langle S M;\tfrac12\tfrac12|S' S'\rangle}\sum_{m_l}\langle S_l m_l; s_a m_a|S M\rangle\,\langle S_{l'}\, m_l{+}\tfrac12; s_a m_a|S' S'\rangle\,\langle S_l m_l;\tfrac12\tfrac12|S_{l'}\, m_l{+}\tfrac12\rangle ,$$

and the closed form (Edmonds 7.1.7, an operator on the first subsystem)
is

$$(-1)^{S_{l'} + s_a + S + 1/2}\,\sqrt{(2S+1)(2S_{l'}+1)}\,\begin{Bmatrix} S_{l'} & S' & s_a\\ S & S_l & \tfrac12\end{Bmatrix} .$$

Edmonds' reduced elements relate to ours by
<j'||T||j>_E = -sqrt(2j'+1) <j'||T||j> for a spin-1/2 tensor, which
is where the square roots of 2S_l'+1 and 2s_a'+1 come from.

With these three numbers the block (Q, S) of shell n+1 is built from
the kept multiplets of shell n exactly as the block (Q, 2Sz) is built in
`nrgspectral`: the old energies plus eps n_a on the diagonal, and the
hopping between the pieces (l, a) and (l', a - 1) with S_l' = S_l +- 1/2.
Its eigenvectors carry every operator to the next shell (`_carry`,
`_site_f`), one block pair at a time.

## 3. The start shell as multiplets

`multiplets` takes the shell in (Q, 2Sz) with the total S^+ between its
eigenstates. It first checks that the shell has the symmetry, and
raises `SU2Error` otherwise:

- [S^+, S^-] = 2Sz on every block, which checks S^+ itself;
- H S^+ = S^+ H, relative to the spread of the energies;
- every operator, rebuilt from its reduced elements by the Wigner-Eckart
  form above, gives back every abelian block to `tol` (1e-8 relative).

The highest-weight states of a block (Q, 2Sz = 2S >= 0) are the null
space of S^- S^+. On a multiplet of spin S' it is
S'(S'+1) - S(S+1), so 0 for S' = S and at least 2 otherwise, and the cut
at 1/2 is safe. H is diagonalized inside that space, which gives the
energies of the block (Q, S). The members are S^- applied to it. The
reduced elements are read on one pair of members with a nonzero
Clebsch-Gordan coefficient, and the third check above uses all of them.

## 4. Truncation, density matrix and weights

Every sum over the members of a multiplet becomes a factor.

- **Truncation.** `nrgspectral._truncate` is applied to the energies
  repeated 2S+1 times, and the kept states are divided back by 2S+1.
  So keep counts states and the cut is the abelian one, provided the
  abelian cut keeps whole multiplets. Its rule keeps all states up to
  the energy of state number keep plus 1e-8 of the scale, so it does
  when the members are degenerate to that accuracy. The tests assert
  it shell by shell.
- **Density matrix.** At zero field rho is a scalar, so on the block
  (Q, S) it is R times the identity on the members, and its trace is
  sum (2S+1) Tr R. At T = 0 the ground manifold within `DEG_TOL` omega_N
  is counted in states. At T > 0 a multiplet enters Z with the weight
  2S+1.
- **Backward pass.** The trace over the added site of
  |(l a) S M><(l' a) S M|, summed over M, is (2S+1)/(2S_l+1) times the
  identity on the members of l, by the orthogonality of the
  Clebsch-Gordan coefficients. So the reduced density matrix of shell n
  is R^n_l = sum over the pieces (l, a) of the blocks S of shell n+1 of
  (2S+1)/(2S_l+1) times their slice (`_factor`).
- **Pole weights.** The abelian weight of one component q between the
  multiplets (out, in), summed over their members, is the reduced
  weight T o (T R_in + R_out T) times
  sum |<S_in M_in; 1/2 q|S_out M_out>|^2 = (2S_out+1)/2 (`_pole_factor`).

The storage is the lean one of `nrgspectral` (kept columns, the
discarded part of the backward step, the kept-discarded and
discarded-kept blocks, and the discarded-discarded pairs binned in the
forward pass at T > 0), on reduced blocks.

## 5. Checks

All numbers are the largest difference between the two routes over
the tips. "Resolvent" is sum W/(z - w) of the raw poles at eight complex
z with Im z from 0.001 to 0.2, in units of its largest value.
"Curve" is `nrgspectral.curve` with b = 0.5 on a logarithmic grid of
|w| from 1e-5 to 1, in units of its peak, the broadened A(w) also at
T > 0. The tests assert 1e-10. The measured values are below, and
`checks.py` here prints them again.

| Case (test) | T | keep | resolvent | curve | total - sum rule |
|---|---|---|---|---|---|
| Anderson level, 5 sites, untruncated | 0 | all | 4.7e-14 | 2.0e-13 | 2.2e-16 |
| Anderson level, 12 sites | 0 | 40 | 2.1e-14 | 1.1e-14 | 1.3e-15 |
| Anderson level, 12 sites | 0.02 | 40 | 1.5e-14 | 8.0e-15 | 1.4e-15 |
| Hubbard dimer, v = (0.6, 0.8) | 0 | 120 | 1.4e-13 | 1.4e-14 | 1.8e-15 |
| Hubbard dimer, v = (0, 1) | 0.03 | 120 | 2.2e-13 | 9.6e-14 | 2.2e-15 |
| Hubbard trimer, v = (0, 0.6, 0.8) | 0 | 150 | 2.7e-14 | 7.9e-14 | 8.9e-16 |
| Two Kondo spins, tip vertex | 0 | 60 | 9.9e-15 | 3.2e-15 | 5.6e-17 |
| Two Kondo spins, tip vertex | 0.05 | 60 | 2.2e-14 | 6.0e-15 | 5.6e-17 |
| Two Kondo spins, local density | 0 | 60 | 8.8e-15 | 3.6e-15 | 4.4e-16 |
| Hubbard dimer, binned, 10 sites | 0 | 150 | | 1.4e-15 | 1.8e-15 |
| Hubbard dimer, binned, 10 sites | 0.03 | 150 | | 1.9e-14 | 2.2e-15 |

The tests are `test_anderson_level_equals_the_abelian_route`,
`test_hubbard_cluster_equals_the_abelian_route`,
`test_kondo_spins_equal_the_abelian_route` and
`test_binned_poles_equal_the_abelian_route`. Every truncated case
checks that the abelian route kept whole multiplets on every shell, and
that the two routes keep the same number of states. The Kondo case also
checks that the shell of `nrgsu2.spin_cluster_shell` gives the poles of
the shell of `nrgspectral.spin_cluster_shell` (1e-12).

Against a dense diagonalization of the Hubbard dimer with two Wilson
sites and no truncation (`test_untruncated_poles_equal_dense_ed`), the
resolvent differs by 2.5e-14 of its peak at T = 0 and 3.7e-14 at
T = 0.04, and the sum rule holds to 1.8e-15. This is the check that
does not rest on the abelian route.

`test_a_shell_without_the_symmetry_is_refused` checks one refusal per
mechanism: a field on the spins of a Kondo shell, which breaks
[H, S^+] = 0 (a field on the orbitals of a Hubbard cluster trips the
same check), an operator with the blocks of one spin projection
removed, which is no tensor operator, and a shell of two bath channels.
The fifteen tests take about 2 s on one core.

## 6. Timings on the hub cluster of six orbitals

The model is `ladder.py exact 6 hub keeps=K tips=1`: 4096 cluster
states, the whole cluster as the start shell (keep0=None), 40 Wilson
sites at Lambda = 2, D = 0.5, z = 0, T = 4e-4, 36 shells. The script is
`bench_hub6.py`, one route and one keep per process. It runs on D22
(an i5-12600K) on one core with BLAS on one thread. "eigh" is the time
in `np.linalg.eigh`, measured by a wrapper, and "peak" the resident
memory of the process.

| keep | route | time | eigh | sum d^3 | largest block | peak | stored |
|---|---|---|---|---|---|---|---|
| 3000 | abelian | 36.9 s | 20.8 s | 1.47e11 | 1225 | 1.42 GB | 1.24 GB |
| 3000 | multiplets | 7.4 s | 3.3 s | 1.63e10 | 784 | 0.52 GB | 0.37 GB |
| 6000 | abelian | 206.7 s | 119.1 s | 9.61e11 | 1866 | 5.01 GB | 4.51 GB |
| 6000 | multiplets | 33.9 s | 15.4 s | 9.67e10 | 971 | 1.46 GB | 1.27 GB |

So the multiplets are 5.0 times faster at keep 3000 and 6.1 times at
6000, with 2.7 and 3.4 times less memory. The eigh gains 6.4 and 7.7,
less than the 9.0 and 9.9 of d^3, because the small blocks cost more
than d^3. The conversion of the start shell takes 0.17 s. The curves of
the two routes differ by 1.9e-14 of the peak at keep 3000 and 1.7e-14 at
6000, the totals by 4e-15, and the kept states are the same on every
shell.

What is left at keep 3000, from a profile of the 7.6 s: eigh 3.4 s,
`_carry` 1.8 s, the bin index of the poles 0.7 s, the broadening of the
curve 0.7 s (the same on both routes), the lean storage 0.6 s and the
Lehmann sum 0.4 s.

At T = 0 the carry of a shell but the last does not form the
discarded-discarded blocks, which no pole reads there (2026-12-17,
`kept_next` of `_carry`). On this cluster at T = 0 it takes the carry
from 2.0 to 1.45 s and the run from 7.3 to 6.8 s at keep 3000, and from
11.3 to 7.7 s and 35.1 to 31.0 s at keep 6000 (3.6 s of the 4.1 s is the
carry, the rest is the spread of the eigh between runs), with the poles
moved by rounding. At T > 0, as in the table above, nothing changes.

## 7. What is not in it

- A field, or any term that breaks the spin symmetry: refused, the
  abelian route is the one for it.
- The device route (`device=`) raises.
- The storage modes "full" and "disk" of `nrgspectral`: only the lean
  storage is here.
- Two Wilson channels. The step is written for one site with the
  multiplet tables `_LOC_N`, `_LOC_S2` and the local operators `_C`.
  The three coefficients are general in the site multiplets, so a second
  channel means a site of two orbitals: its multiplets, some of them
  repeated (two doublets, a triplet and singlets), and their reduced
  elements, with an index for the repeated ones.
- The hand-over of a DMRG head (`nrgmps`, `nrgclustermps`): it gives a
  basis in (Q, 2Sz) whose members are not exact multiplets under
  truncation. `head_multiplets.md` measures how many states per
  multiplet the cluster head holds (about 2.2 at the cut) and how far
  its plain and joined hand-over bases are from closed.

## 8. The public route: su2 in impurity_poles and impurity_didv

Since 2026-12-18 the public calls of `nrgspectral` take this route
themselves. What decides it? `impurity_poles` and `impurity_didv` take
`su2="auto"` by default, and `nrgspectral._su2_route` reads the shell
and the keywords:

- The shell carries no total S^+ (`start.Sp` is None): the abelian route,
  with no warning. This is the case of energies built by hand and given
  to `fermion_impurity_shell` without `Sp=`.
- The shell fails a check of `multiplets` (`SU2Error`): the abelian route,
  with no warning, since it is the right route there. A Zeeman field, an
  anisotropy, or an operator that is not a spin-1/2 tensor operator.
- The shell has the symmetry, but there are two baths, or a keyword asks
  for what this route does not take (`device`, `store` other than
  "lean", `shells`, `flip=False`): the abelian route, with one
  `RuntimeWarning` that names the reason and says that `su2=False`
  takes it without the warning.
- Otherwise the start shell is converted once, and `nrgsu2.impurity_poles`
  runs. `impurity_didv` decides once for all its twists.

`su2=True` raises a `ValueError` where "auto" falls back, and
`su2=False` is the abelian code path as it was. `keep` counts states on
both routes. The result carries `su2`, the route taken. Its `spectrum`
and `labels`, the last shell per state, have the layout of the abelian
route: each multiplet (Q, 2S) is expanded into its members, one state in
each (Q, 2Sz), 2Sz = -2S to 2S in steps of 2, and the labels (Q, 2Sz)
come in sorted order with the energies of each label in ascending
order, as the abelian route gives them (`nrgsu2.member_spectrum`). So a
caller reads both results the same way. On the route on multiplets
`flip` is None and `store` is "lean"; `nkept_multiplets` and `checks`
are there too. The checks of the
abelian route are all kept: `start_cut` with its warning, and the comb
and share of `impurity_didv`, which are read off the curves and the
poles, so the same on both routes. `stop_tol`, the stop at the fixed
point, is now also in `nrgsu2.iterate`. It compares the lowest levels of
shell N with those of shell N-2, with each multiplet counted 2S+1 times,
and it is read off the energies of the new shell, before its carry. So
the route on multiplets stops at the shell of the abelian route.

We now measure the two routes against each other and against the keep
error, on the hub cluster of section 6 (keep0=None, Gamma = 0.02,
40 Wilson sites at Lambda = 2, D = 0.5, mesh "zp", b = 0.15). The script
is `bench_didv.py` here: `didv ROUTE KEEP T` runs one `impurity_didv`
at nz = 8, `poles ROUTE KEEP T` one twist, and `compare` gives the
largest difference of two curves in units of the peak, above the floor
of the curve (30 omega_N at T = 0). It ran on D22, one core, BLAS on one
thread.

| T | route | keep | time | peak memory |
|---|---|---|---|---|
| 0 | abelian | 3000 | 273.8 s | 1.52 GB |
| 0 | multiplets | 3000 | 54.5 s | 0.53 GB |
| 4e-4 | abelian | 3000 | 313.0 s | 1.54 GB |
| 4e-4 | multiplets | 3000 | 67.2 s | 0.56 GB |

So one `impurity_didv` is 5.0 times faster at T = 0 and 4.7 times at
T = 4e-4, with 2.8 times less memory. The two curves differ by 5.7e-14
of the peak at T = 0 and by 3.7e-14 at T = 4e-4, the twist z = 0 alone
by 4.8e-14 and 6.2e-14. The comb and the share agree to 2e-15. On the
clusters of the tests (a dimer, a trimer, a hub and an Anderson cluster
of four orbitals) the difference is 4.9e-15 to 2.4e-14. With the cluster
shell cut, the hub of four orbitals (256 states) at keep0 = 60, both
routes keep the same 61 states of shell 0, give the same `start_cut`,
warn about the cut once each, and their curves differ by 3.6e-14 of the
peak at T = 0 and 3.3e-14 at T = 1e-3.

How large is the keep error that this has to be compared with? At the
last shells the route keeps 2.5 to 2.6 states per multiplet, so keep
3000 is about 1170 multiplets, and keep 7700 is the same number of
multiplets as 3000 states of the abelian route. The reference is the
route on multiplets at keep 12000 (4524 multiplets).

| T | what | keep 3000 | keep 6000 | keep 7700 |
|---|---|---|---|---|
| 0 | z = 0 | 0.041 | 0.048 | 0.028 |
| 4e-4 | z = 0 | 0.029 | | 0.027 |
| 0 | average of 8 twists | 0.036 | 0.018 | 0.019 |

So the difference between the routes is 12 orders of magnitude below
the keep error, and "auto" changes no curve within it. What changes is
the cost. On multiplets one `impurity_didv` at T = 0 takes 255 s and
1.55 GB at keep 6000, 473 s and 2.42 GB at 7700, and 1383 s and 5.28 GB
at 12000. So in the time of the abelian route at keep 3000 (274 s) the
route on multiplets runs keep 6000, and the distance of the average to
the reference goes from 0.036 to 0.018. Keep 7700 is not closer to the
reference than 6000, and the two differ from each other by 0.021. So
keep 12000 is a reference, not a converged curve: at this level the
keep error is not monotone in keep, and these numbers give its size,
not its rate.

Two tests pin the route (`tests/test_nrgsu2.py`):
`test_auto_route_gives_the_curves_of_the_abelian_route` compares the
curves of `impurity_didv` of the two routes on a dimer at T = 0 and a
trimer at T > 0, with a truncated chain, and
`test_the_auto_route_falls_back_where_multiplets_cannot_serve` checks
that a field, a shell without S^+, two baths and `store="full"` give the
abelian poles bit for bit, with a warning only for the last two.
`test_stop_rule_of_the_fixed_point_equals_the_abelian_route` checks the
stop at the fixed point.
