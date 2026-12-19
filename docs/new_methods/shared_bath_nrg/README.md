# Two contacts of a cluster on one metal

This folder documents a cluster whose two contact orbitals d1 and d2 sit
on the same metal, at two points a distance R apart, in the cluster NRG
of `src/dmrgpy/nrgspectral.py`. A spin chain with its two end sites on
one substrate is the typical case. The metal reaches both contacts, so
it is not two independent baths. We show that for equal couplings it is
two independent baths after a change of basis, the even and odd
combinations of the contacts, each with its own density of states. The
code is `src/dmrgpy/sharedbath.py`, the tests are
`tests/test_shared_bath_nrg.py`, and the capability row is
`stm.nrg_cluster`, experimental. The two-bath NRG it rests on is the
section "Two baths" of `docs/new_methods/impurity_cluster_nrg/`.

## How to call it

```python
from dmrgpy import nrgspectral, sharedbath
# H, cup, cdn: the cluster in a Fock basis, real gauge
E, F2, ops = nrgspectral.dense_cluster_blocks(H, cup, cdn, v=0, v2=ns - 1,
                                              tips={"end": 0, "mid": 2})
start = nrgspectral.fermion_impurity_shell(E, F2, ops, mu=mu)
F = sharedbath.nonlocal_ratio(kFR, dim=2)          # constant k = k_F
es, didv, info = sharedbath.shared_bath_didv(es, start, Gamma, F, T,
                                             nz=8, b=0.15, keep=3000)
# didv["end_up"], didv["mid_up"]: dI/dV of a tip on each orbital
```

- `start`: a start shell of two contacts, as for two baths (`v2=` of
  `dense_cluster_blocks`, or F as a pair in `fermion_impurity_shell`).
  The tips are any orbitals of the cluster, the contacts included.
- `Gamma`: one number, pi V^2 rho, the half width of a free level on one
  contact. A pair is refused, see "What is out of reach".
- `F`: the nonlocal ratio of the two contacts, a number or a function of
  w. `nonlocal_ratio(kFR, dim, dispersion, D)` gives it with R in units
  of 1/k_F: cos(kR) in 1D, J0(kR) in 2D and sin(kR)/(kR) in 3D, with
  k = k_F (`"constant"`), k = k_F (1 + w/D) (`"linear"`) or
  k = k_F sqrt(1 + w/D) (`"parabolic"`, the bottom of the band at -D).
  A function runs on either mesh (on `mesh="zp"` since 2026-12-19).
- The rest is `impurity_didv` and `impurity_poles` as for two baths:
  `n` counts pairs of sites, `step="pair"` or `"interleaved"`.
  `shared_bath_poles` gives the poles of one twist. `su2` is the
  `"auto"` of `impurity_poles`: with the spin symmetry both channels
  run on spin multiplets, on both steps (section 9 of
  `docs/new_methods/su2_nrg/`).
- `info["shared"]` (and `.shared` of a pole result) holds F, the weights
  (N_+, N_-) of the two channels, the channels kept and their Gamma.
- `even_odd_shell(start)` is the start shell in the even and odd basis,
  with the same tips, and `hybridization(w, Gamma, F, D)` the 2x2 matrix
  Delta(w) below, for a check of the physics.

## The model and the split

Let us take the simplest case. The two contacts couple to the metal with
the same V,

    H_hyb = V sum_k,s c^dag_ks (e^{ik.r1} d1s + e^{ik.r2} d2s) + h.c.

Integrating out the metal gives a 2x2 hybridization,

    Delta_ij(w) = V^2 sum_k e^{ik.(ri - rj)}/(w + i0 - e_k).

Its imaginary part is -pi V^2 rho(w) [[1, F], [F, 1]], where F(w) is
the average of e^{ik.R} over the shell e_k = w, with R = r1 - r2. For
an isotropic band this average is cos(kR) in 1D, J0(kR) in 2D and
sin(kR)/(kR) in 3D, at k = k(w). So F is the nonlocal ratio of the
two contacts, meaning the share of the metal that both see. F = 1 at
R = 0 and F goes to 0 when the contacts are far apart.

When e_k = e_-k (inversion or time reversal) Delta_12 = Delta_21, and
with equal couplings Delta_11 = Delta_22. A 2x2 matrix of this form is
diagonal in the basis d_pm = (d1 +- d2)/sqrt2 at every w, with

    Delta_pm(w) = Delta_11(w) +- Delta_12(w),
    -Im Delta_pm(w)/pi = V^2 rho(w) (1 +- F(w)).

Both Delta_+ and Delta_- are analytic in the upper half plane, so each is
the Hilbert transform of its own imaginary part. This means that d_+ and
d_- couple to two independent baths, with the densities of states
rho_pm = rho (1 +- F) and the same V. The real parts come with each
Wilson chain. They carry what the metal does between the contacts: the
hopping Re Delta_12(0) between d1 and d2 and the RKKY-like exchange. The
split is exact. Nothing in it depends on the cluster or on the
interaction, so the NRG of the cluster with the even and odd chains is
the NRG of the original model.

The weight of each channel goes into its first hopping. On the flat band
of the NRG, rho = 1/(2D) on [-D, D], each chain is built from the
normalized density of states (1 +- F(w))/(2D N_pm), with
N_pm = (1/2D) int (1 +- F), and it couples to d_pm with
tD_pm^2 = V^2 N_pm. So the Gamma of each channel is Gamma N_pm. For a
constant F, N_pm = 1 +- F, both channels are flat bands with
Gamma (1 +- F), and the split is the two-bath route of `impurity_poles`
with no new chain, on either mesh. A w-dependent F needs a chain per
channel. `wilsonchain.wilson_chain` builds it on both meshes. On the
mean mesh `bath_hopping` adds the A_Lambda of a flat band, which is right
at low energy where the chain is fine; on the zp mesh (the integral form
of `wilsonchain.star_levels`, 2026-12-19) the twist average carries
1 +- F(w) exactly and no A_Lambda enters. This is why `impurity_poles` takes
`dos=(dos1, dos2)` for two baths, the one change to it (see "The change
in nrgspectral").

A tip on any orbital is an operator of the start shell. A tip on d1
sees both channels, G_11 = (G_++ + G_-- + G_+- + G_-+)/2, where the
cross terms come from the cluster, which mixes d_+ and d_-. The NRG gives
G_11 as it is, with nothing to assemble.

Three limits help to read the result. At F = 0 the two channels are two
identical baths, and the rotation changes nothing: this is the two-bath
route. At F = 1 (R = 0) the odd channel has no weight and only d_+
hybridizes, with 2 Gamma, while d_- is free. Without a direct term
between d1 and d2 in the cluster, the gauge d2 -> -d2 swaps d_+ and d_-,
so A_11 at F and at -F are the same, and the change from two baths is
of order F^2.

What does a constant F leave out? With a constant F and a flat band,
Re Delta_12(w) = (Gamma F/pi) ln|(w + D)/(w - D)| vanishes at w = 0,
so there is no direct hopping through the metal at the Fermi level.
Eickhoff, Lechtenberg and Anders show that for a particle-hole
symmetric density of states the RKKY interaction is then ferromagnetic
only, and that its antiferromagnetic part needs the particle-hole
asymmetric part of Delta, which a w-dependent k gives (arXiv:1806.03130).
So a constant F is a model of the shared screening, and the dispersion
options are for the exchange through the metal. On the linear 1D band
with k_F R = 2.5 we find Re Delta_12(0) = 0.678 Gamma.

## References

- Hu, Wang and Yang, "Auxiliary-Bath Numerical Renormalization Group
  Method and Successive Collective Screening in Multi-Impurity Kondo
  Systems", arXiv:2305.10297. A shared bath of several impurities is
  mapped onto independent auxiliary Wilson chains. For two impurities
  the auxiliary densities of states are rho_0 +- rho_12, with the
  weights 1/sqrt2 and +-1/sqrt2, real when e_k = e_-k. They attribute
  the even and odd split of two impurities to Zhu and Zhu, PRB 83,
  195103 (as cited there; we did not read it).
- Wang, Huang and Yang, "Generalized Spectral Decomposition for Quantum
  Impurity Problems", arXiv:2404.09444. The split of a shared bath into
  independent baths is exact for a (block) circulant hybridization, with
  an approximate method for the other cases.
- Eickhoff, Lechtenberg and Anders, arXiv:1806.03130 (PRB 98, 115103).
  The even and odd couplings Gamma_e,o = pi sum_k |V_k|^2
  delta(w - e_k) cos^2(k.R/2) and sin^2(k.R/2) (their eq. 11), which sum
  to Gamma, and the forms of eqs. 38 to 40 with k = k_F (1 + e/D) in 1D,
  2D and 3D, which `nonlocal_ratio(dispersion="linear")` follows. The odd
  band decouples as R goes to 0, and the effective hopping is
  t_eff = 2 s_mu Re Delta_mu(0, R), with s_mu a sign (their eq. 37).
- Eickhoff and Anders, arXiv:2008.09034 (PRB 102, 205132). For several
  impurities the real part of the uncorrelated self-energy matrix gives
  the hopping between cluster orbitals and its imaginary part the coupling
  to effective bands, whose number is its rank.

## Checks

All runs are on one core of d22. The cluster is the dimer of the cluster
tests (U = 1 and 0.7, pair hopping and Hund exchange, mu = 0.05), with
the contacts on its two orbitals, Gamma = 0.05, D = 1 and Lambda = 4,
unless said otherwise. A distance of two results is the largest
difference of their resolvents at a set of complex points, relative to
the largest one.

- F = 0 against two independent baths, interacting dimer: 7.3e-15 at
  keep 200 and 10 pairs, T = 0, and 2.7e-14 untruncated at T = 0.03. At
  keep 400 and 16 pairs the binned poles sit on the same energies, with
  weights equal to 6e-16 on weights up to 0.09.
- F = 1 against one bath on d_+ with 2 Gamma, and F = -1 against one bath
  on d_-, interacting dimer at keep 200: 4.2e-14 and 1.3e-14. With
  F = 1 - eps the odd channel hybridizes with eps Gamma and the distance
  to one bath is 2.21 eps at eps = 1e-4, 1e-6 and 1e-8 (untruncated), so
  the limit is reached at first order.
- U = 0 against the single-particle problem. A free dimer
  (e = 0.02 and -0.03, hopping 0.1) with the even and odd chains,
  untruncated, against the same chains and the dimer diagonalized as one
  matrix: 1.9e-14 to 2.2e-14 for a constant F (3D, k_F R = 1.5,
  F = 0.665) on both steps, and 1.9e-14 and 3.5e-13 for a linear F (1D,
  k_F R = 2.5) on the pair and the interleaved step.
- U = 0 against the continuum. The same free dimer on the chains of four
  twists, 36 pairs at Lambda = 2, broadened with the kernel of the NRG
  (b = 0.3), against (w - h - Delta(w))^-1 with Delta from its Hilbert
  transforms, broadened the same way. For the constant F the distance is
  7.7e-5 and 5.8e-5 of the peak on the two orbitals (2.1e-3 and 1.0e-3
  at Lambda = 4). The same continuum without Delta_12 is 0.48 and 0.45
  of the peak away, so this sees the cross term. For the linear F on the
  mean mesh the distance is 6.1e-3, 1.9e-2, 4.9e-2 and 7.9e-2 at
  Lambda = 1.5, 2, 3 and 4, the same at nz = 4 and 8, and always
  largest at w = 0.106, next to the upper level of the dimer. This is
  the discretization of a density of states that varies on the scale of
  the cluster levels. A flat band on the mean mesh is 3.0e-3 off at
  Lambda = 2 and 1.4e-2 at Lambda = 4, and the constant F given as a
  function of w takes the chain of each density of states and gives the
  chains of the flat route to 1e-16 and their curve to 2e-14, so the
  weights of the channels are right.
- U = 0 through the truncated NRG. The many-body NRG of two spinful
  channels needs a large keep, and at U = 0 it is the slowest. The free
  dimer with the constant F, 20 pairs, one twist, against its chains:
  19%, 19% and 6.5% of the peak at keep 400, 800 and 1600 on the pair
  step, and 30%, 13%, 7.3% and 4.0% at keep 800, 1600, 3200 and 6400 on
  the interleaved step (234 s and 5.4 GB at 6400). The two-bath route
  of today on the same dimer (F = 0) is 31% and 35% off at keep 400 and
  800, against 2% and 0.6% with one bath; an Anderson level at U = 0 on
  two baths is 33%, 4% and 5% off at keep 300, 600 and 1200, against
  1.3% on one bath. So this is the keep of two channels, not the split.
- The approach to two baths. Take two Anderson levels in the Kondo
  regime, U = 0.5, Gamma = 0.05 and ed = -U/2, one on each contact and
  no term between them, with a constant F. The gauge d2 -> -d2 swaps
  the even and odd channels, so A_11 is even in F, and its distance to
  two independent baths grows as F^2. Untruncated (2 pairs) at
  T = 0.03 the distance over F^2 is 1.79, 1.79, 1.81 and 1.88 at
  F = 0.025, 0.05, 0.1 and 0.2, the same at T = 0.01, and F = -0.1
  gives the distance of F = 0.1. On the dimer of the tests, which has a
  hopping between d1 and d2, the distance is linear in F instead (0.92 F
  and 0.88 F at F = 0.05 and 0.1, 1.09 F at F = -0.1).
- The same on a long chain, truncated: 30 pairs, nz = 2, b = 0.6, T = 0.
  On the pair step at keep 600 the curve at F = 0.05, 0.1, 0.2 and 0.3
  is 3.4%, 3.4%, 1.8% and 3.3% of the peak away from the two-bath
  curve, a flat offset with no F^2 in it. It is truncation: at F = 0
  the two channels are identical and their degenerate levels are cut
  whole, and any F splits them. On the interleaved step the distance at
  F = 0.05 is 0.60%, 0.39% and 0.26% at keep 600, 1200 and 2400 (7 s,
  28 s and 134 s for both curves), while pi Gamma A_11(0) of the
  two-bath route goes 0.909, 0.953 and 0.980 towards its Friedel value
  of 1. So at large R the curve tends to the two-bath route, and on a
  truncated chain only down to the keep error of two channels.
- Two Kondo levels at small R. With particle-hole symmetry
  Re Delta(0) = 0, and once both channels are screened the Fermi liquid
  has G(0) = -Delta(0)^-1, which gives pi Gamma (1 - F^2) A_11(0) = 1.
  The peak on d1 then grows as 1/(1 - F^2) when the contacts come
  closer. At keep 600 on the pair step, 30 pairs, nz = 2 and b = 0.6,
  the product is 0.905, 0.873, 0.866, 0.853, 0.851, 0.850 and 0.866 at
  F = 0, 0.05, 0.1, 0.2, 0.3, 0.5 and 0.7, while A_11(0) grows by 1.33
  and 1.96 at F = 0.5 and 0.7, and the curve is 25% and 88% of the peak
  away from the two-bath curve. On the interleaved step at keep 1200 the
  product is 0.953 and 0.985 at F = 0 and 0.5; on the pair step at
  keep 300 and 400 the ratio of the two products is 1.13 and 0.88. So
  the Kondo peak on each contact grows as the Friedel rule of both
  channels says, to the keep error of two channels. The curves of d1
  and d2 agree to 7e-14 at every F, as the mirror symmetry says.

The cost is that of two baths at the same keep: 30 s for two twists at
keep 600 on the pair step, and 29 s for the two values of F at keep
1200 on the interleaved step. The tests run in 8 s, and the check of the
two Kondo levels in 30 s, in the full suite only.

## The change in nrgspectral

`impurity_poles` takes `dos=(dos1, dos2)` as a keyword for a start shell
of two baths: each bath gets the Wilson chain of its own density of
states, on the pair step (a chain per bath, interleaved by
`_interleave`) and on the interleaved step (`_interleaved_chains` with a
dos per channel). Without `dos` the code path is the one of before.
`dos` is refused for one bath and with `wilson=`. `_channel_chains` and
`_interleaved_chains` take the densities of states as one more
argument.

## What is out of reach

- Unequal couplings. With V1 != V2 the eigenvectors of Delta(w) depend
  on w, so no fixed basis splits the bath, and a Gamma pair is refused.
  This needs a chain of 2x2 blocks (a block Lanczos), or the
  approximate split of Wang, Huang and Yang. For a constant F the split
  is still exact: Delta(w) is then a flat-band function times the fixed
  matrix [[Gamma1, F g], [F g, Gamma2]], g = sqrt(Gamma1 Gamma2), and its
  eigenvectors are the two channels. This is not done.
- Three or more contacts on one metal. The split into independent
  chains is exact for a circulant hybridization only (arXiv:2404.09444).
- A w-dependent F on the zp mesh. Done on 2026-12-19: the free dimer
  is 2e-4 of the peak off the continuum at Lambda = 2, where the mean
  mesh is 1.9e-2 off (`test_chains_give_the_continuum_of_the_shared_metal`).
- The MPS head (`nrgclustermps`) with two channels. It has one bath
  today, as the two-bath route.
- A spin cluster on the spin route (`channel_poles`). In the even and
  odd channels two Kondo couplings J S1.s(r1) + J S2.s(r2) become
  (J/2) [(S1 + S2).(s_ee + s_oo) + (S1 - S2).(s_eo + s_oe)] (for
  N_+ = N_- = 1), with spin densities that move an electron from one
  channel to the other, which the shell of that route does not hold. A
  cluster of Anderson levels in the Kondo regime, as in "Checks", is the
  way to this physics today.
- A pseudogap. When 1 - F(0) is near 0 (two contacts close to each other
  with a dispersion), the odd channel has a pseudogap at the Fermi
  level and A_Lambda of a flat band is not right there; the call warns
  below 1e-2.

## What is open

- A curve converged in keep at small R. The Kondo scale of the odd
  channel falls with Gamma (1 - F), and two channels need keep 1600 to
  6400 for a few percent at U = 0. A check of the convergence on a real
  chain on a metal is the next step.
- The antiferromagnetic exchange through the metal. The linear and
  parabolic dispersions give it, but we did not measure the change of
  the curve with the sign of the RKKY coupling.
