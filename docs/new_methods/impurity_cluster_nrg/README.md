# A fermionic many-body cluster as the impurity of the NRG

This folder documents a cluster of interacting fermion orbitals as the
impurity of the spectral NRG of `src/dmrgpy/nrgspectral.py`. One orbital
of the cluster, or a real combination of its orbitals, hybridizes with a
flat metallic band, and the result is the spectral function of any
orbital of the cluster, at T = 0 or T > 0, with the STM dI/dV of a normal
tip on top. The code is `dense_cluster_blocks`, `fermion_impurity_shell`,
`bath_hopping`, `impurity_poles` and `impurity_didv` in
`nrgspectral.py`, and the tests are `tests/test_impurity_cluster_nrg.py`.
The capability row is `stm.nrg_cluster`, experimental. The design is
a plan kept outside the repository; the section "Where the plan
was wrong or incomplete" below says where we departed from it. The
section "An MPS head in place of the exact shell" is the same model with
the cluster and the first Wilson sites solved by DMRG
(`nrgclustermps.py`), for clusters that do not diagonalize whole. The
section "Two baths" couples a second metal to a second orbital of the
cluster, on the exact shell only, and the section "Three baths" a third
metal to a third orbital, with a length per chain.

## How to call it

The cluster comes in as its eigenstates. For a small cluster given as
matrices in a Fock basis, `dense_cluster_blocks` makes them. For a larger
one diagonalized elsewhere, pass E and F orbital by orbital, with the
coupling vector v.

```python
from dmrgpy import nrgspectral
# H, cup, cdn: the cluster in a Fock basis, real gauge
E, F, ops = nrgspectral.dense_cluster_blocks(H, cup, cdn, v=0,
                                             tips={"end": 0, "mid": 2})
start = nrgspectral.fermion_impurity_shell(E, F, ops, mu=mu, window=None)
es, didv, info = nrgspectral.impurity_didv(es, start, Gamma, T, nz=8,
                                           b=0.15, keep=1500)
# didv["end_up"], didv["mid_up"]: dI/dV of a tip on each orbital
```

When the metal couples to the orbital under the tip, a different
orbital for each spectrum, each spectrum is its own NRG run. With E and
F given orbital by orbital (F = {key: {s: blocks}}) this is one loop:

```python
curves = {}
for key in ["f_end", "c_end"]:
    start = nrgspectral.fermion_impurity_shell(E, F, v={key: 1.0},
                                               tips=[key], mu=mu)
    _, A, info = nrgspectral.impurity_didv(es, start, Gamma, T, nz=8,
                                           b=0.15, keep=1500)
    curves[key] = A[key + "_up"]
```

- `v`: the orbital that hybridizes, an index or real weights, one per
  orbital (`dense_cluster_blocks`), or {key: weight} with F by orbital
  (`fermion_impurity_shell`).
- `mu`: the Fermi level of the metal in the energies of the cluster.
  E and F do not depend on it: a scan in mu builds a new shell from the
  same E and F (K = E - mu Ne) and runs the NRG again. The cluster is
  diagonalized once.
- `window`: the states of the cluster kept, K - K0 <= window; None keeps
  all of them.
- `ceiling`, `floor`: what a partly stored cluster does not hold; a
  window past them is cut and warns.
- `Gamma`: the half width of a free level on the hybridizing orbital.
- `T`: the temperature of the tip and of the density matrix.
- `nz`, `b`: the number of twists and the log-Gaussian width. The comb of
  the twist average and the broadening of features at finite energy both
  depend on them; see the section on convergence below.
- `keep`, `Lambda`, `D`, `n`: the NRG itself, passed to `impurity_poles`.
- `keep0`: the states kept on shell 0, the cluster itself. By default it
  is `None`, the whole cluster, cut from shell 1 on (the author's pick of
  2026-12-11); `keep0="keep"` is the old cut by `keep`. See section 4b.

## 1. The question

The spin cluster of `spin_cluster_shell` couples to the metal by a Kondo
exchange, so its charge is frozen. A cluster whose charge states lie
close to the Fermi level, a mixed-valence segment, needs the charge
fluctuations themselves. The simplest such impurity is one Anderson
level. What we want is the same for a cluster of many orbitals with any
interaction, given by its exact eigenstates.

## 2. The model

The cluster has eigenstates |a> with energy E_a, electron number Ne_a and
2S^z_a. The metal is a flat band of half width D, half filled, with its
Fermi level at mu of the cluster:

    H = sum_a (E_a - mu Ne_a) |a><a| + tD sum_s (d^dag_s f_0s + h.c.)
        + sum_n eps_n N_n + sum_n t_n (f^dag_n f_{n+1} + h.c.),
    d_s = sum_i v_i a_is,   Gamma = pi tD^2 / (2 D).

Gamma is the half width of a free level. The output is, for every tip
orbital u,

    A_u(w) = sum_ab (p_a + p_b) |<a|a^dag_{u,up}|b>|^2 delta(w - E_a + E_b),

and dI/dV(V) = 2 int dw A_u(w) [-f'(w - V)], the factor 2 being the sum
over spin, which SU(2) allows. A removal pole sits at negative bias, at
(E_0(Ne) - E_n(Ne-1)) - mu.

## 3. The cluster alone is the first shell

The iteration of `nrgspectral.iterate` adds a site through
t (f^dag_last f_new + h.c.), where f_last is given as the matrices
F[s] = <lower|f_last,s|upper> of the shell, and the new site carries the
Jordan-Wigner sign (-1)^Q of the old state. Nothing in it asks that
"last" is a Wilson site. So the cluster alone is the start shell, with
the matrices of the hybridizing orbital d as F, and the first added site
is the Wilson site 0 with t = tD. The iteration does not change.

- The labels are (Q, 2Sz) = (Ne - qref, 2Sz) with qref even, so that
  (-1)^Q is the fermion parity of the shell, which the sign of the next
  site needs. The energies are K = E - mu Ne.
- The fermion order is: all cluster spin-orbitals first, then the Wilson
  sites. A cluster operator then acts as O x 1 with no sign, and
  f_0s (|a> x |alpha>) = (-1)^{Ne_a} |a> x c_s |alpha>. The signs inside
  the cluster need no convention of ours, since H, d and the tip
  operators come from the same diagonalization.
- The tip operators are carried as creation-like matrices, transposes of
  the annihilation ones, with the shift (1, s).
- The sum rule. {a, a^dag} = 1 holds on any subspace, so the anticommutator
  of an orbital is the identity on the stored states, and
  `spectral_poles` reports sum_rule = 1 per orbital. The weights that the
  states of the shell give, `total`, are below 1 when a window cut states
  of the cluster, and `share` = total/sum_rule is the part of the weight
  that the kept states hold.
- At B = 0 the energies of (Q, 2Sz) and (Q, -2Sz) are set to their mean,
  and the iteration does the same on every shell (`info["B"] = 0`).

## 4. Truncation of the cluster

There are two cuts, and they are different.

- The window. `fermion_impurity_shell(window=W)` keeps the states with
  K - K0 <= W, the cut moved up past levels within 1e-9 of it, so a
  multiplet is kept whole even though the shell works in 2S^z blocks. A
  state cut by the window is not in the Hilbert space at all: the
  hybridization cannot reach it, and its weight is missing from
  `total`. A cut by a number of states per sector would split multiplets
  between the 2S^z blocks, which is why the cut is an energy.
- keep. `iterate` keeps the lowest `keep` states of every shell, and
  shell 0 is cut by `keep0`, which keeps it whole by default. A state of
  shell 0 discarded this way stays in the complete basis of Anders and
  Schiller: it gives the bare poles of the cluster above the cut, with
  the hybridization switched off for it.

So convergence in keep cannot detect what the window removes, and the two
have to be varied separately.

A sector computed only up to some energy (Lanczos) declares its ceiling,
the first energy it does not hold. The electron numbers outside the
stored ones, Ne - dn - 1 and Ne + dn + 1 for a cluster stored from
Ne - dn to Ne + dn, declare their lowest energy, the floor. A window
that reaches a ceiling or a floor would miss states inside it, so it is
cut just below them, with a `RuntimeWarning` that says whether to store
more states or more electron numbers (dn). `info` keeps both distances,
`ceiling_gap` and `floor_gap`. Without a floor the electron numbers
outside E cannot be checked, so a caller that stores only some of them
passes their floors.

The default, `window=None`, keeps every state below the lowest ceiling
and floor. That cut is set by what was stored, not by the physics, so it
warns too. It matters more than one would guess. On a five-site cluster
with an odd number of electrons and a zero-bias peak, the floor of dn = 3
cut at about 5 times the larger charge gap, and the floor of dn = 4 at
about 7 times. The zero-bias conductance changed by up to a factor of 2
between the two, at the same keep. The dn = 4 file with its window set
to the first cut gave the dn = 3 curve back to 3%, and twice as many
states per sector changed nothing, so it is the states between the two
cuts that matter. In both cases the window held only about 0.55 of the
sum rule of the tip operator. A
likely reason is that the exchange of the cluster spin with the metal
comes from virtual charge states at all energies, and the Kondo scale
depends exponentially on it. So the window is converged by storing more,
a larger dn and more states per sector, at fixed keep.

`impurity_didv` flags this case: `info["share"]` is the share of the sum
rule of the operators that the shell holds, and below 0.99 it warns. A
complete cluster gives 1 to 1e-15. The share is a flag and not an error
bar: on a four-site cluster a share of 0.94 against 0.98 moved the curve
by 11 to 18% of its maximum, while on the five-site one the share moved
by 0.3% and the curve by half.

## 4a. The coupling vector

The orbital that hybridizes is a keyword. `dense_cluster_blocks(v=)`
takes an orbital index or a list of real weights, one per orbital, and
builds d = sum_i v_i a_i in the Fock space. For a cluster diagonalized
elsewhere, F can be given orbital by orbital, F = {key: {s: blocks}},
and `fermion_impurity_shell(v={key: weight}, tips=[keys])` forms the
blocks of d and the tip operators from them. The weights are in the real
gauge of the cluster. tD multiplies d as it is, so with sum v^2 = 1
Gamma is still the half width of a free level.

## 4b. The cut of shell 0

What does a cluster state above the keep of shell 0 lose? Its bare pole
stays, but the virtual charge processes through it are gone. These
processes give the exchange of the cluster with the metal, and the Kondo
scale depends on it exponentially. `keep0=None` keeps shell 0 whole and
cuts from shell 1 on, which is the usual NRG choice for a large impurity.

`start_cut` measures what the cut drops, and `impurity_poles` and
`impurity_didv` always report it (`r.start_cut`, `info["start_cut"]`).
It counts the dropped states and gives the lowest dropped energy. For
the hybridizing orbital d (`hyb`) and for each tip operator O, it sums
|<x|O|g>|^2 and |<x|O^dag|g>|^2 over the ground manifold g of the cluster
and over the states x of shell 0, and gives the share that ends on
dropped states in two forms:

- `weight`, the plain share.
- `exchange`, the share weighted by ln(1 + D/max(E_x - E_g, Gamma)). This
  is the second-order weight of a virtual state at E_x over a flat band
  of half width D, so a state far above the band counts as D/E_x.

When shell 0 is cut and the exchange share of d is above
`START_CUT_TOL` = 5e-3, a `RuntimeWarning` names `keep0`, once per
`impurity_didv` call. The threshold comes from synthetic clusters of four
to six orbitals (Hubbard clusters and a correlated level on a small band,
random real hoppings, the bath on orbital 0).

The simplest check cuts shell 0 alone. With keep=None on two Wilson
sites every later shell is exact, and keep0 is the only cut. On four
four-orbital clusters the error of the resolvent, relative to that of
the whole cluster, was 0.1 to 4 times the exchange share from shares of
0.4 down to 2e-4, at T = 0 and T > 0 alike. At keep0 = 32, 64, 128 and
192 one cluster gave errors of 5.3e-2, 3.0e-2, 7.6e-4 and 2.1e-6 at
shares of 0.40, 0.011, 2.1e-4 and 4e-7. Below 1e-4 the error can be
larger than the share (1.6e-3 at a share of 1e-4 on one cluster).

On full curves (one twist, in units of the peak) the cut of shell 0 and
the keep of the later shells act together:

- Below an exchange share of 1e-3 (104 cases at keep 96 to 400) the cut
  moved the curve by at most 0.015.
- From 5e-3 to 3e-2 it moved the curve by 0.003 to 0.25, and above 3e-2
  by 0.008 to 0.9.
- On a six-site Hubbard cluster with 4096 states, the cut at keep 250,
  500 and 1000 had exchange shares of 7e-3, 1.4e-3 and 3e-4, and moved
  the curve by 0.042, 0.002 and 5e-4.

So 5e-3 is a share where the cut alone is an error of about 1e-2. The
share is a flag, not an error bar. On one five-site cluster at keep 100
a share of 3.5e-3 moved the curve by 0.11 and the warning missed it,
while the curve with shell 0 whole was itself 0.17 off the reference
there.

Keeping shell 0 whole makes shell 1 four times larger, once. On the
six-site cluster one twist took 6.7 s at keep 1000 with the cut and
10.9 s whole, and 1.8 s against 5.9 s at keep 250 (with the storage of
before section 6a). Shell 1 is built dense once, and then trimmed like
every other shell to what the backward pass reads (section 6a). Its
store grows with its d states as d k, so with 4096 states in shell 0 and
keep 3000 it holds about 1.5 times what a later shell holds.

What `keep0=None` does not fix is the keep of the later shells. A large
cluster leaves many low states in every shell, so it needs a larger keep
on all of them, and `start_cut` does not see that. On five-site clusters
(1024 states) with shell 0 whole, the curve moved by 0.01 to 3
between keep k and 1.25 k at k = 100 to 400. Against a reference with
shell 0 whole at keep 1400, the change from the cut of shell 0 was
larger than that in 2 of 72 cases, and shell 0 whole changed the error
by more than 0.02 in 8 of them: it lowered the error in 5 and raised it
in 3, all at keep 100 or 200. So most of the error was the keep of the
later shells, and at a small keep shell 0 whole is not always closer to
the reference.

## 5. The real gauge

`nrgspectral` is real: it transposes, it never conjugates. A cluster built
with complex hoppings has to be brought to a real gauge first, by a phase
per orbital, a_j -> exp(i phi_j) a_j, which multiplies every Fock state
by exp(i sum_j phi_j n_j). The annihilation matrix of orbital j in the new
basis is the Fock matrix of a_j itself, standing for exp(-i phi_j) a_j,
so the spectrum of an orbital does not change. A combination v is then
in the real gauge. A term that is not gauge invariant, such as a pair
hopping a^dag_i a_j a^dag_i a_j, takes the factor exp(2i(phi_j - phi_i))
there, and if that factor is not +1 or -1 no gauge makes H real.

## 6. The bath

`impurity_poles` takes the Wilson chain `wilsonchain.wilson_chain(n,
Lambda, (-D, D), z, mesh)` with tD = `bath_hopping(Gamma, D, Lambda,
mesh)`: sqrt(2 D Gamma/pi) on `mesh="zp"`, whose z-averaged density of
states at site 0 is 1/(2D) at every energy, and that times
sqrt(A_Lambda) on `mesh="mean"`. The shell 0 has the scale D. Each shell
records `emax_kept`, the highest kept energy, and `ecut_next`, that over
the hopping of the next site: the first Wilson hoppings are larger than
tD and comparable to the window, which is where the separation of scales
is worst. `impurity_didv` is the twist average of `curve` over nz meshes,
as `stm_spectrum`, with the thermal convolution of `thermal_didv` at
T > 0.

## 6a. Memory

What does the backward pass read of each shell? The full density matrix
needs R^n on the kept states of every shell, and the Lehmann sum needs
the weights of the pairs of states that are not both kept. R^{n+1} is
block diagonal, with a kept block RK and a diagonal R_D on the discarded
states. So the backward step is U_K RK U_K^T plus U_D diag(R_D) U_D^T,
restricted to the blocks of the old kept states, with U the eigenvectors
of shell n+1 as columns. The first term needs only the kept columns U_K.
The second term vanishes at T = 0 on every shell but the last. At T > 0
R_D is one number per shell times exp(-E/T), so the forward pass forms
it as one k x k matrix per label of the previous shell, and the backward
pass scales it. The operator blocks follow the same logic. A kept-kept
pair carries no pole off the last shell, and that block is read once, to
carry the operator to the next shell. A discarded-discarded pair has the
weight M^2 (R_a + R_b), zero at T = 0 and one number per shell times a
known factor at T > 0, so the forward pass bins it. What is left are the
kept-discarded and discarded-kept blocks, whose weights need RK.

This is what `spectral_poles(store="lean")`, the default, keeps of every
shell but the last, which stays whole:

- `UK`, the kept columns of the eigenvectors: about d k numbers for d
  states of which k are kept, against d^2 before.
- `Z` (T > 0), the discarded part of the backward step: k^2.
- the kept-discarded and discarded-kept blocks of each operator: about
  2 k (d - k), against d^2 before.

R^n is formed on the kept states only, and a shell's `UK` and `Z` are
dropped once the backward pass has read them. With d = 4k this is about
11 k^2 numbers per shell and operator, against about 48 k^2 for every
block plus a dense R^n. Two cases keep the discarded-discarded blocks
until the backward pass: raw poles (`bins_per_decade=None`), and T > 0
with `stop_tol`. The bins hang on w_min, which by default is set by the
last shell, and only the fixed-point stop leaves that shell unknown
before the pass. `store="disk"` writes the same arrays to one file per
shell under `spill_dir` (default the temporary directory of the system)
and reads them back through a memory map. The files have no name, so the
system removes them at the end, also when the process is killed.
`spill_dir` has to be on a disk: a file on a tmpfs is memory, and on the
compute nodes of Triton /tmp is a tmpfs whose files count as memory of
the job, so there "disk" with the default saves nothing.
`store="full"` is the old route, every block and a dense R^n, kept as
the reference. The three give the same poles to roundoff. On clusters of
four orbitals, at T = 0 and T > 0, raw and binned, cut and whole on
shell 0, with `stop_omega` and `stop_tol`, the weights differ by less
than 6e-17 and the broadened curves by 6e-16 of their peak
(`test_lean_storage_gives_the_poles_of_the_full_one`). On the cluster of
six orbitals below, at keep 1500 and 3000, they differ by 1.1e-15 of the
largest weight and of the peak.

One twist on a synthetic cluster of six Hubbard orbitals (4096 states,
random real hoppings at the eV scale, shell 0 whole), Lambda = 2, zp
mesh, T = 4e-4, 36 shells, one operator, one core of Triton:

| keep | full: peak, time | lean: peak, time | disk: peak, time | stored, full and lean |
|---|---|---|---|---|
| 1500 | 1.70 GB, 18 s | 0.50 GB, 15 s | | 1.56 and 0.35 GB |
| 3000 | 5.12 GB, 76 s | 1.46 GB, 59 s | 0.60 GB, 58 s | 5.05 and 1.24 GB |
| 4500 | | 2.95 GB, 151 s | | 2.64 GB lean |
| 6000 | | 4.99 GB, 307 s | | 4.51 GB lean |
| 8000 | | 8.49 GB, 647 s | 2.37 GB, 654 s | 7.79 GB lean |

The peak is the resident set of the process, 0.12 GB of it Python and
the cluster. The lean store grows as keep^2, 0.12 to 0.15 GB per 1000^2
of keep^2 here, and the peak sits 0.1 to 0.6 GB above it, which is the
shell being built. The full storage was 4.1 times the lean one at keep
3000, so it would take about 20 GB at keep 6000 and 36 GB at keep 8000.
With "disk" the files were on the scratch disk of Triton (Lustre). The
peak is then the shell being built and the pages of the file in use,
the files hold the lean store, and the time is that of "lean". The time
went down by about a quarter against "full", since the products with a
dense R^n that was zero off its kept block are gone. Each further tip
operator adds its two blocks per shell, roughly half of the lean store
of one operator.

## 7. Checks against ED

Every check compares the poles on the resolvent sum_k w_k/(x - omega_k)
at eight complex x, as `tests/test_nrgspectral.py` does. The references
are dense diagonalizations of the cluster and a short Wilson chain, with
their own Jordan-Wigner operators, so they share no code with the shell.

- The spin cluster (V1 of the plan). The exact first shell of two spins
  and the Wilson site 0 (`spin_cluster_shell`), passed through
  `fermion_impurity_shell` as if it were a fermion cluster, gives the
  poles of `chain_poles`: 3e-14 untruncated on 4 sites, and 0 at keep 60
  on 7 sites, at T = 0 and T = 0.05, for the tip vertices and for the
  density of states of site 0.
- One Anderson level (V2). On four Wilson sites at T = 0 and 0.05, 3e-13
  from the dense diagonalization of the level and the chain, also with
  the level energy moved into mu (E = (0, 0, U), mu = -ed). The Friedel
  sum rule of the symmetric level, U = 10 Gamma, Lambda = 4, two twists:
  pi Gamma A(0) = 0.991, 0.9993 and 0.9999 at keep 150, 300 and 600.
- Hubbard clusters of two and three orbitals (V3), with a pair hopping
  and a Hund exchange, so that the fermion signs of spin flips and of
  pair moves are both tested. The hybridizing orbital is the end orbital,
  the middle one or a combination, every orbital is a tip, mu = 0.12,
  T = 0 and T > 0: 1.3e-12 at most, and every orbital holds its weight 1
  to 1e-12.
- The coupling vector on blocks given orbital by orbital
  (`fermion_impurity_shell(v=, tips=)`) gives the poles of the dense
  route, where d is built in the Fock space, to 1.3e-12.
- The STM pattern on a synthetic model. Half-filled Hubbard chains
  (U = 1, t = 0.2), with the bath and the tip on the end site,
  Gamma = 0.12, T = 0.002. The trimer has a doublet ground state and
  shows a Kondo peak at zero bias, G(0)/G(0.05) = 4.1. The dimer is a
  singlet and shows a gap up to its singlet-triplet step, with
  G(0)/G(0.05) = 0.006 and no peak.
- tD = 0. With no site added the poles are the Lehmann sum of the bare
  cluster, averaged over its ground multiplet, to 3e-14; with a window
  that keeps 15 of 64 states the poles are those between the kept states
  and `total` = 0.874 is their weight.
- Truncation. The dimer on two coupled Wilson sites and three with t = 0,
  truncated from the last coupled shell on, gives the untruncated result
  of the short chain to 3e-15 at T = 0 and T = 0.1, with total = sum_rule
  to 1e-12. On a 16-site chain at keep 80 the weights add up to the sum
  rule to 1e-11.
- Shell 0 whole. A four-orbital cluster (256 states) with `keep0=None`,
  the Wilson site 0 coupled and three sites after it with t = 0, cut at
  keep 100 on shell 1, gives the untruncated cluster with one site to
  1e-11; cut by keep on shell 0 it does not. With keep above the size of
  the cluster, `keep0=None` gives the same poles bit for bit, and the
  default gives those of `keep0=keep` bit for bit.

## 7a. Convergence of a dI/dV curve

Three things set the accuracy of a curve at finite bias, and they have to
be varied one at a time.

- The comb. Each twist z gives poles on its own logarithmic mesh, and
  the log-Gaussian of width b smooths them. With Lambda = 2 the comb
  left in the average falls fast with nz times b: on a cluster with a
  spin step at finite bias, measured against 16 twists, it was about 25%
  at nz b = 0.24, 2% at 0.8 and 1% at 1.2. `impurity_didv` reports an
  upper estimate of it in `info["comb"]`, about 3 times the measured one,
  and warns above 5%.
- The broadening. A larger b moves a step at finite bias down and widens
  it, by roughly b times its bias in the 10 to 90% rise. b = 0.15 with
  nz = 8 kept the steepest point of such a step within 3% of its value
  at b = 0.03.
- keep and the window. These change the physics, not the smoothing,
  and are compared at a fixed nz and b. At nz = 2 and b = 0.15 the comb
  was larger than their effect, so a convergence test in keep at small
  nz b measures the comb. On a three-site cluster with a zero-bias
  peak, nz = 8 and b = 0.15, keep = 1500 against keep = 3000 moved the
  peak height by 2% and the rest of the curve by at most 5%. A window
  cut at a fixed energy, with keep = 1500, did the same. The error is
  not monotone in keep: keep = 2000 was closer at zero bias and further
  at the edge of the bias range. So the check is made against a larger
  keep over the bias range that is fitted.
- The cut of shell 0 by keep is a separate error from the keep of the
  later shells, and `keep0=None` removes it (section 4b, the cut of
  shell 0). When `info["start_cut"]` shows a small exchange share, a
  curve that still moves with keep needs a larger keep on every shell,
  not a whole shell 0.

The thermal convolution of a fine bias grid is cheap: one broadening on
a shared grid, about 2 s per twist and operator for 1000 biases.

## 8. Where the plan was wrong or incomplete

The plan was written from reading the code, with no run. These points
changed when we ran it.

- The pair hopping. The plan expected the factor exp(2i(phi_f - phi_c))
  of a pair hopping in the real gauge to be +1 or -1. On a model with
  complex hoppings the factor can be a phase that is neither, so that H
  is real in no gauge. The plan named this as a stop condition. The physical term is
  the pair hopping of the real orbitals, so in the gauge of the hoppings
  it carries that phase; written that way, H is real in the real gauge and the method applies. The method itself needs a real H.
- The electron numbers outside the stored ones limit the window. With
  Ne - dn to Ne + dn stored, the window may not reach the lowest state
  of Ne - dn - 1 or Ne + dn + 1, since states of those numbers would
  then be missing inside it. With dn = 2 that floor can sit below the
  strong poles of the hybridizing orbital, so dn has to follow the
  window, and the window has to follow the poles. `fermion_impurity_shell`
  cuts the window below the floor and warns, naming dn.
- The separation of scales is measured against the next hopping, not
  against omega_n (`ecut_next`). The first Wilson hoppings are larger than
  tD, so a ratio over omega_n looks safe exactly where it is not.
- The check of the fermion signs uses a full dense diagonalization of
  the cluster with its Wilson chain, built from its own Jordan-Wigner
  operators, in place of `_shell_from_dense`, which shares the labels
  and the site order with the shell.
- Two helpers were added: `dense_cluster_blocks` for a small cluster
  given in full, which the tests use, and `bath_hopping`, the tD of a
  half width Gamma on either mesh.

## 9. What the method does not contain

- More than two baths. The cluster couples to one Wilson chain, or to
  two (the section "Two baths"), each through one orbital or one real
  combination. Two baths run on the exact shell only, on the host.
- A complex H. The iteration transposes and never conjugates.
- The virtual states above the window. Their second-order exchange with
  the metal is lost, and `share` does not see it.
- An exact start shell for large clusters. The eigenstates of the cluster
  are an input, so a cluster of a few thousand states in the window is
  the practical limit. With `keep0=None` shell 0 is kept whole, and the
  limit is the keep of the later shells: every shell stores its
  eigenvectors, its operators and its density matrix, which grows as
  keep squared. The section "An MPS head in place of the exact shell"
  replaces the exact shell for that case.

## 9a. An MPS head in place of the exact shell

What limits the exact shell on a large cluster? First the
diagonalization of the cluster itself. Second the first cut by keep,
where shell 1, four times the cluster, is cut by energy while the
scales are not yet separated: `ecut_next` of shell 1 is then close to
1. The MPS head removes both. The cluster and the first nh Wilson sites
are one fermionic MPS, solved by DMRG in (Nf, 2Sz) sectors. The left
basis of its ground state at the Wilson site k0 is the start shell of
the NRG tail. So nothing of the cluster is cut by energy: the
entanglement of the ground state chooses the basis. The code is
`src/dmrgpy/nrgclustermps.py`, the tests are `tests/test_nrgclustermps.py`
and `tests/test_nrgclustermps_api.py`, and the capability row is
`stm.nrg_cluster_mps`, experimental. The design and every measurement
quoted here are in `mps_gpu_plan.md` of this folder.

The cluster does not come as eigenstates here, but as a function
`hcluster(fc, pos)` that returns its Hamiltonian as a MultiOperator on the
chain `fc`, with orbital i on site `pos[i]`, or as a
`Spinful_Fermionic_Chain_Native` of its orbitals with the Hamiltonian
set (or that MultiOperator), which `cluster_from_operator` moves onto
the head. It must be real (the section "The real gauge"). The public calls follow `impurity_poles` and `impurity_didv`,
with the same model, Gamma and Wilson chain, and the same keys of the
result (`name + "_up"`):

```python
from dmrgpy import nrgclustermps
def hcluster(fc, pos): # a Hubbard dimer, orbital i on site pos[i]
    h = 0
    for p in pos:
        h = h + U*fc.Nup[p]*fc.Ndn[p] - 0.5*U*(fc.Nup[p] + fc.Ndn[p])
    a, b = pos
    for x, y in ((a, b), (b, a)):
        h = h + t12*(fc.Cdagup[x]*fc.Cup[y] + fc.Cdagdn[x]*fc.Cdn[y])
    return h
r = nrgclustermps.cluster_poles(hcluster, [1.0, 0.0], Gamma, {"end": 0},
                                z=0.0, keep=1200, maxm=256)
es, didv, info = nrgclustermps.cluster_didv(es, hcluster, [1.0, 0.0],
                                            Gamma, {"end": 0}, T, nz=4,
                                            keep=1200, maxm=256, info=True)
# didv["end_up"]; info["twist_scatter"], info["sectors"]
```

When is the head the better choice? The exact shell is exact in the
cluster, and it is the reference while the cluster diagonalizes whole
and the first cut is safe. On the cluster M3 of the plan, one correlated
orbital on a band of four orbitals, a first cut with `ecut_next` between
1 and 1.5 was 20 to 45% off, and the exact shell needed keep 900 to
come within 2%. With the head the first cut was at a lower scale and at
`ecut_next` 3.4 against 1.5, and at keep 200 the zero-bias value was 2%
off against 17%. The head does not remove the need for keep: the whole
curve was still 7 to 16% off at keep 200 to 400. And the head has an
error of its own, the one of the bond dimension, which `ecut_next` does
not see: 9% at maxm 128 and 2.2% at maxm 256 with keep 1200 on M3.

The knobs of the head replace window, dn and keep0 of the exact shell.

- `maxm`: the bond dimension of the head, which sets chi, the size of
  the hand-over basis (about 2 maxm for a doublet with the joined
  basis). It is the knob of the error of the head.
- `k0`: the Wilson site of the hand-over, 2 by default. The tail
  resolves only what lies below w_join = t_k0. A later hand-over leaves
  more of the dynamics to the basis: at maxm 128 the error below
  w_join/2 on M3 was 9%, 28% and 37% at k0 = 2, 4 and 6.
- `order`: the orbitals on the sites of the head. By default the bath
  orbital is on the last cluster site and the others keep the order of
  their index or its reverse, whichever puts the neighbours of the bath
  orbital nearer to it. For a chain coupled at its first orbital this
  reverses the chain; on 10 orbitals it made the truncation error of the
  head 20 times smaller. A fold of the chain around a middle bath orbital
  is worse, by 5e-2 in energy on 20 orbitals.
- `nh`: the Wilson sites of the head, 14 by default. The head needs
  sites beyond k0 to fix the basis, and every probe used 12 to 14.
- `keep`: the states per shell of the tail, 1200 by default.
- `basis`: "joined" by default, the left bases of the ground state and
  of its spin-flipped partner, with TASK on the head above w_join
  (`nkry` blocks, `join="fade"`). "enriched" adds a^dag and a of the tip
  orbitals applied to that basis, so it holds a^dag_u|GS> whole and the
  tail alone carries the sum rule of the tip; "plain" is the basis of
  the ground state alone.
- `nkry`, `task_tol`: the cap of the Krylov space of TASK, 90 blocks by
  default, and its stop, 3e-3 by default. TASK stops when the curve it
  feeds above w_join/window (window is Lambda by default) changes by
  less than `task_tol` of its peak at two checks in a row, five blocks
  apart, and every pole with weight there has a Ritz residual below its
  broadening b|w|. The bound follows the error bars of the route, not
  rounding: it is an order of magnitude below the 0.05 of
  `basis_change`. A run whose poles do not pass this is returned and
  warns naming `nkry`. A run passes at the
  earliest after about 11 blocks, so `nkry` below that always warns.
  `task_tol=None` builds `nkry` blocks with no stop.
- `ne`, `mu`: the electrons of the cluster around which the head scans
  Nf = n0 - 1, n0, n0 + 1, and the Fermi level in the energies of the
  cluster. When the lowest sector is at an edge of that span, the scan
  goes on to the next charge, up to three more, so the head is the lowest
  sector even when the cluster is doped or the bath moves a charge (on a
  doped 10-orbital cluster with the bath on a center orbital the first
  span put the head at its edge in 3 of 8 twists).
- `starts`: each sector is solved from 2 random starts by default, one at
  the scan bond dimension and one at maxm, and the lower one is kept: a
  scan solve can stop in a state of mixed spin held by the truncation,
  7e-3 above the lowest one. When the gap between the two lowest sectors
  at maxm is below the energy a sector gained from its scan to maxm, the
  scan cannot have checked their order, so both are solved once more at
  maxm and the lower solve of each is kept. With `scan_maxm` at or above
  maxm that gain is the spread of two starts at equal maxm instead of a
  truncation gain, and the same check asks for one more start. Two solves at equal maxm
  that differ by more than half the gap warn naming `starts`.
- `sector`: fixes the sector of the head, an int Nf or a pair (Nf, 2Sz)
  of the head chain (2Sz is Nf mod 2 by default, never negative, and
  `ne` is refused with it). On a large head the
  lowest sectors can be closer than the noise of a solve from start to
  start, so two solves of one twist can land in two sectors, and the
  twists of one average mix sectors. With `sector` nothing is decided:
  no comparison, no scan past the edge and no recheck. The head and its
  two charge neighbours are still solved with their starts and retries,
  since the neighbours join the basis at T > 0; a 2Sz above Nf mod 2
  also scans (Nf, 2Sz - 2). A warning says when one of them is below
  the head by more than twice the spread of the
  starts; the head is then still solved in the sector asked for.
  `cluster_didv(sector=...)` solves every twist in that sector, and
  `head_scan["fixed"]` records it.
- `nz`, `b`: as in `impurity_didv`, with 4 and 0.6 by default, since
  each twist is a DMRG solve. nz b above 1 keeps the comb small
  (the section "Convergence of a dI/dV curve").
- `device`: the forward pass of the tail on a device, as in
  `spectral_poles`. `device="torch"` takes the first CUDA card through
  PyTorch, and falls back to the host with a warning when there is none.
  On a V100 one twist of a six-orbital cluster went from 280 s on one
  core to 90 s at keep 6000, with the curve the same to 1.3e-14 of its
  peak.

The route certifies itself, since a large cluster has no reference.
`cluster_poles(info=True)` returns, besides the result, the
certificates of the section "How we test convergence of the head
route" of the plan: `basis_change` (the curve at maxm against maxm/2),
`handover_change` (k0 against k0 + 1), `ecut_next` of every shell of the tail, the tail weight of each tip,
the weight TASK misses (`task_missing`, the part of a^dag|GS> outside the
one-site tangent space, a question of maxm and not of `nkry`) and
`task_krylov`, the certificate of the Krylov stop of TASK per tip: the
blocks of each spin, the last change of the curve, the largest residual
ratio and whether it converged. `cost` gives the wall seconds of the
charge scan (`scan`), of the result and of the two checks. The result
carries `joined_weight`, the weight of the joined poles of each tip against
the sum rule 1. It is not in `info`, and it is checked with `info=False`
too, against `JOINED_WEIGHT_TOL` = 0.05, a provisional bound. The result
also carries `head_scan`, the record of the charge scan, whose `solves`
keep the sweep record of every sector solve, so a production
run tells at which sweep the solves converged. `cluster_didv` adds the scatter of the twists,
the standard deviation of the zero-bias value over its mean, together
with the lowest sector of the head of each twist. A scatter with one
sector says keep or maxm; a scatter with a change of sector is a
property of the discretized model, and then Lambda or nz is the
keyword, or `sector` to solve every twist in one sector. It warns
above 0.05. None of these bounds is calibrated yet. At T > 0 TASK reads the
lowest state of the head only. Near a Coulomb step another charge lies
within a few T, its lines above `w_join` are missing, and the joined weight
falls below 1. The route then warns, and `converged` is False. Lower T, or
use the exact shell when the cluster is small enough.

How is the head at maxm/2 of `basis_change` built? Since 2026-12-17 it
starts from the full head, the author's pick. Before, it was a second
cold solve of the sector at maxm/2, from a random start. The noise of
that start is 3 to 6 times the truncation that `basis_change` measures
(`reproducible_head_design.md`), so `basis_change` moved between
repeats of one twist. Now `sector_state` keeps the
solved state as it is in its sector, before the promotion to dense
indices (`head_sector_wf`). `_half_state` makes a new copy of the head
chain, sets the same sector, and puts that state on the new session.
It cuts the state to maxm/2 by an SVD sweep: from the last site to the
first, each bond keeps its maxm/2 largest Schmidt values over all
charge blocks. Then it sweeps the state at maxm/2 in its sector,
min(nsweeps, max(8, nsweeps/3)) times, the rule of the warm scans of
`subgapscan`. The full head, the charge scan and its starts do not
change, and the spread of the starts is still the one of the charge
scan (`_start_spread`). The states joined into the basis at T > 0 get
their half state the same way.

Why this route? A state of a sector cannot go from one session to
another as it is, since each session makes its own site indices with
charges, also for the same sector of the same chain. So the session has
one new method, `rebase_sector_mps(wf, maxdim)`, on v3 and on "python".
It relabels the site indices of the state onto those of the session
(they have the same charge blocks) and cuts it. On v3 this is
`replaceSiteInds` and two `position` sweeps. On "python" it is the
relabeling of `promote_mps` and the cut by the grading of the sector
(`Grading.cut`), so the state stays graded. The warm state then goes in
by `set_initial_wf_guess`, and the rest is the solve of `sector_state`.
So the half head keeps its own sweep record, energy and maxm, and
`real_export`, the key of a deferred TASK and the SU(2) members read it
as before. A route that solves the half head on the way up, before the
full head (the nested path of `reproducible_head_design.md`), would
change the full solve, which we did not want. A promotion and back does
not work, since a dense state has no charge labels on its links.

Why 8 sweeps and no stop on the energy? We measured one warm half of
the 10-orbital head (Nf = 24, maxm 128 to 64, v3). The energy moves
only while the noise of the sweeps is on. With 8 sweeps it settles at
sweep 6, and 30 sweeps give the same energy to 3e-14. With 30 sweeps
the energy is flat to 1e-14 from sweep 4 to 15, 2.2e-9 above its final
value, and drops when the noise stops. So a stop on the energy would end
on that plateau, with the wrong state. The floor of 8 is also the one
`subgapscan` measured for "python", where 6 warm sweeps missed ED by
7e-9 on 4 sites.

What did we check? On d22 (2026-12-17) we used the small heads of the
tests (the dimer on 5 Wilson sites at maxm 24 and 16, and the trimer on
4 Wilson sites at maxm 24; 6 seeds each, 3 cold halves per seed, v3 and
"python") and the 10-orbital head:

- The warm half stays in its sector: |<(N - Nf)^2>| is at most 5e-14 on
  both backends, and 2<S^z> is the sector to 7e-16. On v3 the noise of
  the warm sweeps does not move it out, since it acts inside the charge
  blocks.
- Its energy lies between that of the full state and that of its start,
  the full state cut to maxm/2. For the dimer at maxm 24 the cut is
  9.7e-4 (v3) and 1.1e-3 ("python") above the warm half, which is 4.8e-3
  and 4.7e-3 above the full state.
- Two warm halves from one full state are the same to the bit, every
  time.
- Against the cold halves: on the dimer at maxm 24 the warm half is
  within 4e-15 of the best cold half on v3, and 4e-13 to 4.5e-8 below it
  on "python". At maxm 16 it is up to 3e-10 above the best cold half,
  inside the 4e-11 to 4e-10 spread of the cold halves. On the trimer on
  v3 it is not the lowest state: 2 of 10 cold solves find a state of the
  same sector 1.04e-4 lower, 7% of the distance of the warm half to the
  full state. The lower state is also a little closer to the full state
  (1 - F = 1.520e-3 against 1.529e-3), and `basis_change` with it as the
  half head is 0.0230 against 0.0235 with the warm half. "python" finds
  the lower state warm. A likely cause, which we did not test, is that
  the Schmidt values of the full state at the cut are only 2 to 3% apart
  on the middle bonds there, so the cut picks between near-equal
  directions and the warm sweeps stay in that basin.
- On the 10-orbital Hubbard head of `ladder.py` (U = 0.6, t = 0.3,
  v on orbital 0, z = 0, T = 4e-4, maxm 128, v3, TASK inline) we solved
  one twist and then called `head_tail_poles(info=True)` five more times
  on the same full head, with the half heads of the head and of its
  three joined states solved warm and cold in turn. Warm, `basis_change`
  was 0.0820 three times, equal to 4e-11. Cold, it was 0.0822, 0.0759
  and 0.0714. The half stage took 62 to 63 s warm and 151 to 160 s cold
  (four half states), and the whole `basis_change` 97 to 100 s against
  187 to 197 s. With the TASK deferred, as in the twist ladder, one
  twist took 392 s against 477 s before, the half stage 62 s against
  151 s, and the peak memory stayed at 0.45 GB, although every head
  state now keeps its state in the sector too. In this twist the warm
  half of the head was 1.4e-7 below
  all three cold ones (6.39e-6 above the full head, against 6.53e-6).
  In a separate solve of the same sector (Nf = 24, one `sector_state`
  call, not the charge scan) the warm half was 6.54e-6 above its full
  state, and two of three cold halves were lower, by 3.6e-8 and 1.6e-7.
  So the warm half is not always the lowest state at maxm/2, also here,
  but it lies inside the spread of the cold halves.
- On the exact head, whose state the half head holds whole,
  `basis_change` is 6.1e-15 ("python") and 1.6e-11 (v3), the noise of
  the tail. On the truncated dimer `basis_change` is 0.763 ("python")
  in four calls, the same to the bit; with the cold half head the four
  calls spread by 5.9e-5.

What is open? The warm half reads one basin of the half head. A lower
state at maxm/2 can exist, as on the trimer on v3, and `basis_change`
then compares with a half head that is not the lowest one; there it
was 2% too large. Taking the
lower of the warm half and one cold solve would find it more often, but
it brings back the noise of the start and the cost of a cold solve.

How do we put TASK on a GPU while the rest stays on one core? On a
cluster of many orbitals TASK is about half of a twist, and it is the
one part that a card speeds up. So the route can run in two stages.
`cluster_poles(..., task="defer")` does the head, the scan, the
hand-over, the tails and the export of every TASK input, and returns a
`PendingTask`, host NumPy arrays and plain values that pickle. A GPU job
over many twists then calls `pyitensor.backend.set_backend("jax")` and
`finish_task(pending)` on each, which runs TASK with its Krylov stop,
the join and the certificates, and returns what `cluster_poles` returns
inline, `r` or `(r, info)`. With `info=True` the head at maxm/2 of
`basis_change` is deferred as well. The saved inputs carry the key of the
TASK run (cap, tolerance, join, T, head energy, maxm), and the finish
refuses a mismatch. On NumPy the finish equals the inline route to the
bit on one solved head, once the two routes read the same tail: the tail
of a hand-over itself moves by about 1e-15 from call to call. On JAX
the Krylov entries differ from NumPy far above rounding once Ritz pairs
converge, so a run can stop one check earlier or later: there we compare
the curves, which agree to a tenth of `task_tol`, and never the poles. `head_tail_poles(task="defer")` is the
same at the level of one head, and `cluster_didv` refuses it, since
`didv_from_twists` averages the finished twists.

What happens to a head of spin S >= 1? The head is solved at 2Sz = Nf
mod 2, so a triplet is found as |1, 0>. Under truncation the left basis
of this one member does not hold the left bases of |1, +1> and
|1, -1>, so the tail represents those members worse and splits the
multiplet. In the NRG this acts on the moment like an anisotropy. The
joined basis does not help, since the flip R = exp(-i pi S^y_tot) maps
|1, 0> onto itself. So `su2="auto"`, the default, also joins the left
bases of (S^+)^k|GS>, k = 1 to S - M0, and the flip images give the
members of negative M. We build S^+|GS> exactly, the MPO of S^+_tot
applied to the state, and cut its bonds by their Schmidt values, so
the member basis is the support of the state. The same norm gives
<S^2> = ||S^+|GS>||^2 + M0(M0 + 1), and S is the allowed value nearest
to it. A truncated head is not an exact eigenstate of S^2. Its `mixing`,
the distance of <S^2> to S(S+1) in units of the distance to the next
multiplet, 2S + 2, is the weight of that multiplet in the state. When
members are built, a mixing above 1e-3 warns that they are approximate.
A singlet or a doublet has no member and its basis does not change,
whatever its mixing is: the number of members comes from the rounded S,
so a contaminated doublet builds none. It warns only when <S^2> is so
far from S(S+1) that S itself is in doubt. At T > 0 each scan state of S >= 1 gets its own members, and
`basis_change` builds them again on the head at maxm/2. On an exact head
the union is closed under the block spin; on a truncated head only as
far as the head is an eigenstate of S^2. `su2=False` is the basis
without the members, and `su2=True` with the plain basis is refused,
since that basis is left open under R by design. The test is
`tests/test_nrgclustermps_su2.py`, on a Hund dimer whose head is a
triplet; its bounds are not measured yet.

What to keep in mind:

- The head is a ground state, so the hand-over basis is a T = 0 choice.
  At T > 0 the ground states of the charges next to the head, Nf - 1 and
  Nf + 1, join the basis, and so does the lowest state of the head's own
  charge at 2S + 2 (`spin_states`, S measured on the head), with its
  members. The second one
  matters for a long cluster, whose end spins are weakly coupled: their
  triplet lies just above the singlet, and without it a dimer with
  J = 0.01 was 0.10 to 0.15 of the peak off the exact route at T of
  order J, 0.03 to 0.04 with it. T has to be far below w_join/Lambda,
  where TASK enters.
- A head of a long cluster can mix nearly degenerate multiplets (<S^2>
  of 0.97 for a sector of 2Sz = 0, between singlet and triplet, on a
  doped 10-orbital cluster at maxm 128). Then no member is built from it,
  with a warning that names maxm, and the spin state above is what holds
  the other multiplet.
- Each twist has its own Wilson chain and so its own head. Each is
  solved cold, from its own charge scan; a warm start from the previous
  twist is not done. Since a twist of a large cluster takes hours on one core,
  `didv_from_twists` averages the results of `cluster_poles` solved
  apart (one per job of an array), exactly as `cluster_didv` does.
- Backends: v3 and "python", which have sectors. v2 and julia_live are
  refused.

### What basis_change misses on the 10-orbital head

Is `basis_change` an honest error bar of the bond dimension of the head?
We measured it on 2026-12-17 against heads of larger bond dimension and
against the exact route. On a head of 6 orbitals it is honest. On a head
of 10 orbitals it reads about half of the error. The scripts and the
results are on d22 in `/l/ladovj1/agents/bchange/run/` (`bclib.py`,
`jobA.py` to `jobE.py`, `ana*.py`, and the `*.log`, `*.pkl` and
`ana*.out` files they wrote).

The model is the one of the twist ladder (`twist3.py`): a Hubbard chain
of 10 orbitals with U = 0.6, t = 0.3 and the -U/2 n term, the bath on
orbital 0 with Gamma = 0.02, the tip on orbital 0, keep 1200, T = 4e-4,
z = 0 and v3. The head is in the sector (Nf, 2Sz) = (24, 0). Here
w_join = 0.208 and the window is Lambda = 2, so the fade runs from
0.104 to 0.416. Every number below is the largest change of the curve at
b = 0.5, in units of a peak, and we say which peak: the peak falls from
1.345 at maxm 128 to 1.133 at maxm 256.

First, the hand-over basis is not the cause. At maxm 128 (job A), in
units of the peak at 128:

| hand-over basis | states, full / half head | closed under S^2 | basis_change |
|---|---|---|---|
| plain, head state only | 128 / 64 | yes, exactly | 0.236 |
| joined, head state only | 209 / 106 | no | 0.244 |
| joined, cut by the R-averaged density matrix | 131 / 76 | almost | 0.235 |
| joined, `JOIN_TOL` = 0.1 | 128 / 64 | yes | 0.235 |
| joined with the states of T > 0 (default) | 748 / 362 | no | 0.082 |
| the same, cut by the R-averaged density matrix | 999 / 525 | no | 0.058 |

So the closure of the basis under the spin rotations does not move the
number, and the join of the flip images moves the whole curve by 6e-4
to 0.021. What lowers it is a larger basis: the three states of T > 0
(Nf = 23 and 25, and 2Sz = 2 at Nf = 24) take it from 0.24 to 0.08.

Second, the number comes from the NRG tail at the peak. With the tail of
the half head put into the full route the curve moves by 0.0816, and
with the TASK of the half head by 5e-4. The change is largest at |w|
0.09 to 0.18, where the peak sits, just below the start of the fade at
w_join/2. TASK on the heads at 64 and 128 gives the same curve to three
decimals.

Third, the head at 256 (job C) shows the size of the error. In units of
the peak at 256:

| | maxm 64 | maxm 128 | maxm 256 |
|---|---|---|---|
| distance to the curve at 256 | 0.194 | 0.187 | 0 |
| basis_change, this head against its half | | 0.097 | 0.189 |
| tail against TASK, w_join/2 < \|w\| < w_join | 0.173 | 0.198 | 0.010 |

The heads at 64 and 128 share one error that only 256 removes, so
`basis_change` at 128 sees half of it (0.097 here is the 0.082 above, in
the other unit). At 256 `basis_change` is 0.189, which is the error of
its half head at 128 and not its own. The tail at 256 agrees with TASK
to 0.010 to 0.013 from w_join/4 to w_join, where the tail at 128 is 0.15
to 0.20 off TASK. So 256 is self-consistent, but not proven converged.
The head energy moves by only 1.9e-7 from 128 to 256, so the energy does
not see this error.

Fourth, on a head of 6 orbitals (job E) the certificate is honest. The
reference is the exact route (the cluster diagonalized whole), whose
curves at keep 1200 and 2400 differ by 0.009. In units of the exact
peak:

| maxm | basis_change | error to the exact route, keep 1200 | keep 2400 |
|---|---|---|---|
| 64, the half head of 128 | | 0.073 | 0.070 |
| 128 | 0.052 | 0.025 | 0.021 |
| 256 | 0.019 | 0.021 | 0.012 |

Two leads came out of it. Both were measured by joining the stored
poles again, so TASK kept the Krylov space its stop found at the
default join.

- A lower join, w_join = f omega_k0 with f below 1, so that TASK takes
  the peak. On 10 orbitals at f = 0.5 the curve at 128 is 0.045 from
  the one at 256 and `basis_change` at 128 is 0.060; at f = 0.35 they
  are 0.001 and 0.016, and the curve at 128 is 0.012 from the one at
  256 with the default join. On 6 orbitals the error to the exact route
  stays 0.021 for every f with the TASK of the default join (0.013 with
  a TASK stopped at its own join, see the next section), while
  `basis_change` at 128 falls from 0.052
  to 0.0044 at f = 0.5 and 1e-4 at f = 0.35. There both heads share one
  TASK, which does not depend on maxm, and the fade removes the tail
  where they differ. So a lower join makes the certificate blind to the
  part of the error that TASK carries.
- A certificate of the tail against TASK: the largest distance between
  the curve of the tail and the curve of TASK, each without its share,
  in the band w_join/2 to w_join, where both are valid. It followed the
  true error on both heads (the table above, and 0.013 against 0.021 to
  0.025 on 6 orbitals at 128, 0.105 against 0.070 at 64). Its band was
  chosen after seeing the data.

### A lower join, and the tail against TASK

What happens to the error of the curve, and to the certificates, when
TASK takes the curve from a scale below omega_k0? We measured it on
2026-12-17 and 18 on four heads, each against a reference. The join is
w_join = f omega_k0, set by the opt-in keyword `join_factor=f` of
`head_tail_poles`, `cluster_poles` and `cluster_didv`. The default,
None, is f = 1, the route of before bit for bit. With info=True the info
dict also carries `tail_against_task`: the largest distance between the
curve of the tail and the curve of TASK, each without its share, for
w_join/2 <= |w| <= w_join (`TAIL_TASK_BAND`), in units of the peak of
the joined curve. It is a number only, with no bound and no warning. The
scripts and the results are on d22 in `/l/ladovj1/agents/wjoin/run/`
(`wjlib.py`, `anchor512.py`, `factors.py`, `small.py`, `keeptail.py`,
`ana_small.py`, `ana_big.py`, and the `*.log` and `*.pkl` files they
wrote).

First, the anchor of the 10-orbital head of the previous section. We
solved it at maxm 512: the hand-over basis has 1608 states and the head
energy is -6.8127284278, 1.1e-9 below the one at 256 and 1.9e-7 below
the one at 128 (the scan took 519 s, the run 810 s and 2.0 GB, on two
cores). TASK at 512 would not fit in memory (an estimate, not run: about
16 GB for its Krylov store), so the anchor joins the tail of 512 with
the TASK of the head at 256. TASK does not move with maxm on this head:
the TASK curves of 128 and 256 differ by 1e-4 of the peak on the whole
grid, and those of 64 and 256 by 9e-4. In units of the peak of the
anchor (1.134):

| | maxm 64 | 128 | 256 | 512 |
|---|---|---|---|---|
| curve against the anchor, default join | 0.193 | 0.187 | 0.006 | 0 |
| weight of the tail | | 0.760 | 0.922 | 0.980 |
| tail against TASK, 0.125 to 0.25 omega_k0 | | 0.005 | 0.002 | 0.003 |
| tail against TASK, 0.25 to 0.5 omega_k0 | | 0.147 | 0.013 | 0.013 |
| tail against TASK, 0.5 to 1 omega_k0 | | 0.198 | 0.011 | 0.030 |
| tail against TASK, 1 to 2 omega_k0 | | 0.504 | 0.052 | 0.056 |

So the curve at 256 is the anchor to 0.006, at |w| = 0.34 in the fade,
and the one at 128 is 0.187 off. Below omega_k0/2 the tails of 256 and
512 agree to 5e-4, and both stay 0.013 from TASK. Above omega_k0/2 the
tail still moves with maxm, by 0.03 to 0.05 from 256 to 512, while TASK
does not. Part of that is the keep of the tail: at 512 the hand-over
basis has 1608 states, more than keep 1200, so the first shell of the
tail cuts it hard. The tail of the same head at keep 2400
(`keeptail.py`) moves by 0.019 at 0.5 to 1 omega_k0 and by 0.047 at 1 to
2 omega_k0, toward TASK: it is 0.001, 0.011, 0.011 and 0.015 from TASK
in the four bands of the table. The anchor joined with this tail moves
by 0.005 at the default join, and the curve at 256 is 0.003 from it. The
numbers below use the anchor at keep 1200, the keep of the route;
against the anchor at keep 2400 the errors of the 10-orbital head change
by 2e-3 at most.

Second, the join factor on the four heads. The dimer and the trimer are
those of `tests/test_nrgclustermps.py` (maxm 24, keep None, T = 0, b =
0.5), against the exact route, on v3; "python" gives the same errors and
the same `tail_against_task` to three digits, and `basis_change` within
20%. The head of 6 orbitals is at maxm 128, against the exact route at
keep 2400 (job E of the previous section). The head of 10 orbitals is at
maxm 128, against the anchor with the default join. The error,
`basis_change` and `tail_against_task` are in units of the peak of the
reference. TASK runs with its stop and the default nkry = 90; a cap of
180, run wherever 90 did not converge, gave the same blocks and the same
numbers. "Held" means that the stop on the curve fired but the poles
failed the residual gate, so the result is not converged and warns.

| head | f | error | sum rule - 1 | TASK blocks, stop | TASK time | basis_change | tail against TASK |
|---|---|---|---|---|---|---|---|
| dimer | 1 | 0.083 | -3.3e-2 | 25, passed | 0.17 s | 0.775 | 0.103 |
| dimer | 0.5 | 0.073 | -3.4e-3 | 30, passed | 0.18 s | 0.650 | 0.048 |
| dimer | 0.35 | 0.063 | -4.8e-3 | 30, passed | 0.18 s | 0.375 | 0.055 |
| trimer | 1 | 0.329 | -0.28 | 25, passed | 0.16 s | 0.017 | 0.886 |
| trimer | 0.5 | 0.108 | -3.3e-2 | 25, passed | 0.16 s | 0.027 | 0.303 |
| trimer | 0.35 | 0.025 | -7.7e-3 | 25, passed | 0.17 s | 0.026 | 0.144 |
| 6 orbitals | 1 | 0.021 | +5.5e-3 | 30, held | 47 s | 0.052 | 0.014 |
| 6 orbitals | 0.5 | 0.013 | +5.5e-6 | 40, passed | 61 s | 0.0045 | 0.0024 |
| 6 orbitals | 0.35 | 0.013 | +7.0e-6 | 40, passed | 61 s | 1e-4 | 2e-4 |
| 10 orbitals | 1 | 0.187 | +5.9e-3 | 45, held | 181 s | 0.097 | 0.198 |
| 10 orbitals | 0.5 | 0.046 | +1.1e-2 | 45, held | 182 s | 0.060 | 0.147 |
| 10 orbitals | 0.35 | 0.012 | -2.2e-4 | 45, held | 178 s | 0.016 | 0.035 |

The lower join lowers the error on all four heads, and most where the
tail is far from TASK just below omega_k0: the trimer at maxm 24 (the
tail is 0.89 off the exact route at omega_k0/2 to omega_k0, TASK 0.007)
and the 10 orbitals at 128. At f = 0.35 the curve of the 10-orbital head
at 128 is the anchor at the same join to 0.001, so the bond dimension is
no longer its error. The sum rule improves too: the anchor itself has a
weight of 0.9947 at f = 1, 0.9986 at 0.5 and 0.9995 at 0.35, since TASK
has the whole weight (1 to 1e-15) and the tail at 512 has 0.980.

The lower join also helps on exact heads. On the dimer of the tests at
maxm 256 (mu 0.3, v3, tail at keep 2000) on 7 and 9 Wilson sites, against
an exact diagonalization of the same chain, the error of the curve in
[1/8, 1/4], [1/4, 1/2], [1/2, 1], [1, 2] and [2, 8] omega_k0 is 0.0055,
0.0065, 0.0032, 0.0002 and 0.0000 at f = 0.5 against 0.0060, 0.0075,
0.0033, 0.0016 and 0.0002 at f = 1 on 7 sites, and 0.0067, 0.0071,
0.0007, 0.0002 and 0.0000 against 0.0068, 0.0070, 0.0028, 0.0012 and
0.0005 on 9. The error below omega_k0/2 is the mesh of 200 bins per
decade, which the tail shares with the exact-shell route: with 2000 bins
the joined curve on 7 sites is within 6e-4 of exact in every band, and
TASK alone is exact to all printed digits. The heads must be in the
ground sector of the chain, which `charge_scan` finds. On 7 and 9 Wilson
sites it is Nf = nh + 1, a singlet; a head forced into Nf = nh + 2, the
doublet 1.2e-3 and 1.4e-3 above, gives TASK of that state, up to 0.56 and 0.25
of the peak off the ground state below omega_k0/2, and the curve at
f = 0.5 0.143 and 0.062 off. This is what the hole hunt of 2026-12-18
first read as an error of TASK (`docs/audit_2026_12_18_hole_hunt.md`,
finding 5). There `tail_against_task` reads 0.26 and 0.11 at f = 1,
against 0.0028 to 0.0046 on the five heads of 5 to 9 sites in their
ground sector.

What is left is the distance between TASK and the NRG tail near
omega_k0, which neither maxm nor nkry moves, and keep only slowly. On 10
orbitals the anchor moves by 0.012 from f = 1 to f = 0.35 (0.011 at keep
2400), and the tail at 512 and keep 2400 is still 0.011 to 0.015 from
TASK between 0.25 and 2 omega_k0. On 6 orbitals TASK at 128 and 256 are
equal to 1e-5, and they are 0.006, 0.013 and 0.012 from the exact route
at 0.25 to 0.5, 0.5 to 1 and 1 to 2 omega_k0, while the tail at 256 is
0.001 and 0.002 from it in the first two bands (the exact route moves by
0.002 there from keep 1200 to 2400). So on 6 orbitals the lower join
trades the error of the tail at 128, 0.026, for this offset of TASK,
0.013. Which of the two is closer to the continuum we did not check: the
reference of the route is the NRG of the same Lambda and z.

The Krylov stop is not the problem the lower join could have brought. On
10 orbitals the stop holds at 45 blocks for every f and both caps, with
the residual gate failed (ratio 1.20), so `converged` is False at every
join. But TASK alone with no stop moves by less than 5e-5 of the peak in
every band from 45 to 90 and to 180 blocks (146, 314 and 755 s), so here
the gate is a false alarm, and the lower join hands the peak to a TASK
that is converged in nkry and in maxm. On 6 orbitals the stop of the
default join holds at 30 blocks (ratio 1.16), the lower joins pass at
40, and TASK alone does not move from 45 to 180 blocks. The stop of a
lower join asks TASK to converge at a lower |w|, and it takes more
blocks for that: with the 30 blocks of the default join, f = 0.5 on 6
orbitals was 0.021 off instead of 0.013 (the lead of the previous
section). The cost is at most these 30% of TASK.

`basis_change` under a lower join reads only the part of the error that
the tail carries, so it falls with it. It stays honest on 10 orbitals
(0.016 for 0.012) and on the trimer (0.026 for 0.025), conservative on
the dimer, and it is blind on 6 orbitals (1e-4 for 0.013), where the
error left is the offset of TASK, the same at every maxm. At the default
join it reads the error 20 times low on the trimer and 2 times low on 10
orbitals.

`tail_against_task` at the default join follows the error within a
factor 0.66 to 2.7 on the four heads (0.103 for 0.083, 0.886 for 0.329,
0.014 for 0.021, 0.198 for 0.187), and the larger of it and
`basis_change` is above the error on all four. Under a lower join its
band moves down with w_join, where the tail is better: it reads 3 to 6
times high on the trimer and on 10 orbitals, and it is blind on 6
orbitals, like `basis_change`.

## 9b. Two baths

What changes when two metals couple to the cluster at two different
places, for instance one lead at each end of a chain of orbitals? Each
metal is its own flat band of half width D, and each couples to one
orbital of the cluster, or to one real combination of its orbitals: d
with Gamma1 and d2 with Gamma2. The two metals do not exchange
electrons with each other, so each one becomes its own Wilson chain, A
and B. This is the two-channel NRG with a cluster as the impurity. The
tests are `tests/test_impurity_cluster_nrg_two_bath.py`.

The way we do this is by adding the sites of the two chains in turn,
A0, B0, A1, B1, and so on. A pair of sites is one NRG step. The shell
after the site of A is kept whole, and the cut by keep comes after the
site of B. So the shell after a pair is the exact one with both sites
added at once, of local dimension 16, and the energy scale goes down by
one Wilson site per pair. The interleaved NRG of Mitchell, Galpin,
Wilson-Fletcher, Logan and Bulla (PRB 89, 121105(R)) is the other way
to treat several channels, with a cut after every site; section 9d adds
it as a second step.

The fermion signs. The Jordan-Wigner order is the order of addition.
The NRG carries the annihilator of the last site of each chain on the
states of the shell. When a site is added, its own annihilator carries
the sign (-1)^Q of the old shell, as for one chain, and this sign holds
the parity of the site of the other chain added just before. The
annihilator of the last site of the other chain goes to the new shell
as O x 1, with no sign, like any operator of the old shell. With these
two rules the hopping from A1 to A0 crosses B0 with the right sign, and
the one from B1 to B0 crosses A1. No sign was set by hand: the block
diagonalization below, with its own operators in the order cluster, all
of A, all of B, agrees with the NRG to 1e-12.

### How to call it

```python
from dmrgpy import nrgspectral
# H, cup, cdn: the cluster in a Fock basis, real gauge
E, F, ops = nrgspectral.dense_cluster_blocks(H, cup, cdn, v=0, v2=2,
                                             tips={"left": 0, "right": 2})
start = nrgspectral.fermion_impurity_shell(E, F, ops, mu=mu)
es, didv, info = nrgspectral.impurity_didv(es, start, (Gamma1, Gamma2), T,
                                           nz=8, b=0.15, keep=3000)
```

- `v2`: the orbital of the second metal, in the forms of `v`: an index
  or weights per orbital for `dense_cluster_blocks`, {key: weight} with
  F by orbital for `fermion_impurity_shell`. `dense_cluster_blocks` then
  returns F as the pair (F, F2), and `fermion_impurity_shell` takes such
  a pair directly too. With no tips, the tip operators are "d_up" and
  "d2_up".
- `Gamma`: the pair (Gamma1, Gamma2), the half width of a free level on
  d and on d2. A shell of two baths refuses a single Gamma, and a shell
  of one bath refuses a pair.
- The Wilson chain is the same for both metals (`n`, `Lambda`, `D`,
  `z`, `mesh` or `wilson=`), and `n` counts pairs. Two different chains
  go to `spectral_poles` directly, interleaved: eps = (A0, B0, A1, ...)
  and t = (tD1, tD2, tA0, tB0, tA1, ...). The tests use this with two
  different twists z.
- `stop_omega` is read after a pair only, and needs every later hopping at
  or below it. `stop_tol`, the stop at the fixed point, and `device` are
  refused before any work: the period of
  the fixed point of two chains was not measured, and the device route
  was not extended to the second annihilator.

One bath is the same as before to the bit. We compared 381 arrays
(poles, weights, the per-shell records) over the three stores, the two
cuts of shell 0, binned and raw poles, T = 0 and T > 0, `stop_tol`, the
orbital form of F and the spin route, before and after the change.

### Checks

- Block ED. The Hubbard dimer and trimer of section 7, with pair hopping
  and Hund exchange, mu = 0.12, two Wilson sites per chain with
  different twists (z = 0.2 and 0.7) and different Gamma (0.05 and
  0.03), keep = None. The metals sit on orbitals 0 and 1 of the dimer,
  on 0.6 c0 + 0.8 c1 and c1, and on the two ends of the trimer. The
  reference diagonalizes the cluster with both chains in blocks of
  (N_up, N_dn). The resolvent differs from it by 1.2e-12 to 3.6e-12 on
  the dimer at T = 0, 0.03 and 0.05, and by 4.5e-13 to 2.9e-12 on the
  trimer at T = 0.02. Every operator holds its weight 1 to 1e-12. As a
  control, the reference with the two chains exchanged is 8e-2 away
  from the NRG, on resolvents of 11 to 14, so the test sees a swap of
  the channels.
- The public route. `dense_cluster_blocks(v2=)` and `impurity_poles`
  with a Gamma pair, one site per chain on the ends of the trimer,
  against the same reference: below 1e-10 at T = 0 and 0.04.
- One orbital on both metals. With d on two identical chains, the
  combination (tD1 f_A + tD2 f_B)/tD couples with
  tD^2 = tD1^2 + tD2^2, and the other combination is free. So A(w) is
  the one of a single metal with Gamma1 + Gamma2. On an Anderson level,
  untruncated, two sites per chain: 4.5e-13 on a resolvent of 40, at
  T = 0 and 0.05. With Gamma2 = 0 the second chain is free and A(w) is
  that of one metal with Gamma1: 1.8e-12 on 19.
- Truncation. The dimer with two coupled pairs and two more pairs at
  t = 0, cut at keep 300, gives the untruncated short chains to 1e-11 at
  T = 0 and T = 0.5, where the discarded states carry 4^(N-n) per site.
  On 8 pairs at keep 80 the weights add up to the sum rule to 1e-11.
- The Friedel sum rule. The symmetric level with U = 0.5,
  Gamma1 = 0.03 and Gamma2 = 0.02 on both metals, Lambda = 4, 30 pairs,
  two twists, T = 0. pi (Gamma1 + Gamma2) A(0) is 1.39, 0.81 and 1.006
  at keep 150, 300 and 600, against 0.991, 0.9993 and 0.9999 for one
  metal with Gamma1 + Gamma2 at the same keep. At keep 600 the two
  curves differ by 6.4e-3 of the peak. The free combination of the two
  chains takes kept states that one metal would give to the coupled
  chain, so here two baths need about four times the keep of one.

### Keep and cost

How much keep do two baths need, and what do they cost? We took the
half-filled Hubbard chains of section 7 (U = 1, t = 0.2), a metal on
orbital 0 with Gamma = 0.12, and for two baths a second metal on the
last orbital. T = 0.002, Lambda = 4, nz = 4, b = 0.3, 17 pairs (or 17
sites for one bath), the tip on orbital 0. The comb of the twist
average (`info["comb"]`) is 4 to 12% at these nz and b, so only changes
of the curve with keep at fixed nz and b are read here. The table gives
the peak of dI/dV, in the units of `impurity_didv`.

| model | keep 200 | 400 | 800 | 1200 | 1600 |
|---|---|---|---|---|---|
| dimer, one bath | 1.435 | 1.455 | 1.480 | | 1.479 |
| dimer, two baths | 1.182 | 1.219 | 1.393 | 1.475 | 1.500 |
| trimer, one bath | 3.025 | 3.262 | 3.284 | | 3.291 |
| trimer, two baths, Gamma2 = 0.12 | 1.912 | 2.058 | 2.231 | 2.286 | 2.348 |
| trimer, two baths, Gamma2 = 0.06 | 2.448 | 2.921 | 3.011 | 3.001 | |

With one bath the peak moves by 0.2% from keep 800 to 1600 on both
models. With two baths it moves by 6% from 800 to 1200 on the dimer and
by 2.5% on the symmetric trimer, and by 0.3% on the trimer with
Gamma2 = 0.06. From 1200 to 1600 it still moves by 1.7% on the dimer
and by 2.7% on the symmetric trimer. So two baths need more than keep
1600 for 1% of the peak on these two models, where one bath needs
about 800. We could not rebuild this model to the digit later; section
9d has a new scan of both steps on one model.

The dimer with a metal at each end is a two-impurity problem: one bath
gives a singlet with a gap, G(0) = 2e-4 of the peak, and two baths give
G(0)/peak = 0.39 at keep 1200. The trimer is a doublet. With two equal
couplings it is a candidate for two-channel Kondo physics, whose fixed
point is not a Fermi liquid; we did not check this here. With
Gamma2 = 0.06 the peak is closer to the value of one bath, as expected
when one channel is stronger.

The cost at equal keep, four twists on one core:

| model | keep 200 | 400 | 800 | 1200 | 1600 |
|---|---|---|---|---|---|
| dimer, one bath | 13 s | 17 s | 22 s | | 44 s |
| dimer, two baths | 45 s | 99 s | 218 s | 747 s | 1498 s |
| trimer, one bath | 9 s | 11 s | 17 s | | 47 s |
| trimer, two baths | 26 s | 60 s | 254 s | 706 s | 1856 s |

At keep 800 two baths take 10 to 15 times the time of one bath and 4
times the memory (806 against 206 MB of peak RSS), with twice the
shells (35 against 18). At keep 1600 the factors are 34 to 40 in time
and 6.5 in memory (2.7 GB against 0.4 GB). On the Anderson level of the Friedel check the
factor was 10, 16 and 27 at keep 150, 300 and 600 (one twist of 14
pairs). In a profile of one twist at keep 600 the eigensolver took 50%
of the call and the carry of operators 36%, about half of it for
the annihilator of the other chain. The carry is a lead for speed.

### What is not done

- The MPS head (`nrgclustermps`) with two chains. The design follows.
- The device route and the stop at the fixed point. The interleaved
  NRG is section 9d.
- Two orbitals on one common metal. That metal reaches both orbitals,
  so its two Wilson chains are coupled through the distance between
  them. The two metals here are independent.

### Design of the MPS head with two baths

The head is one fermionic MPS in the order cluster, A0, B0, A1, B1, up
to the last pair of the head. The hand-over is at the bond after B_k0.
The left basis there spans the cluster and the first k0 + 1 sites of
each chain. F and F2 of the start shell are the annihilators of A_k0
and of B_k0 on that basis, each with its Jordan-Wigner string over the
sites before it. The string of A_k0 does not cross B_k0, which comes
after it. This is the convention of the iteration above, so `iterate`
takes the shell as it is, with the tail (A_{k0+1}, B_{k0+1}, ...) and
the hoppings tA_k0, tB_k0 first. What changes in `nrgclustermps`:

- The head builder: the second hybridization, from the orbital of v2
  to B0, and the order of the cluster. `graph_order` puts the bath
  orbital last; with two baths the natural order puts the orbitals
  between the two bath orbitals in between, which leaves one bath
  orbital far from its first Wilson site.
- `nrgmps.handover_shell`: a second F, the same contraction as the
  first one for a site one bond earlier, and `_check_prefix` for both
  chains.
- The join of TASK: w_join = t_k0 is the same for both chains when they
  share their Wilson chain.
- The flip and SU(2) closures act on the whole block, so they need no
  change.

The validation is M1 of `mps_gpu_plan.md`: a dimer with one metal on
each orbital, a head of a few pairs at full bond dimension, and the
tail from the whole block against the exact route of this section, to
rounding at saturation. Then at finite bond dimension. The cost of a
head of two chains, which holds twice the Wilson sites for the same
energy scale, was not measured.

## 9c. A spin impurity with two channels

What if the impurity is a set of spins, and two of them couple to two
different metals by exchange? This is the case of a magnetic molecule
or a chain of adatoms with one lead at each end. The impurity is a
dense matrix of a few to some tens of states, labelled (Q, 2Sz). It
carries K = 1 or 2 vector operators S_a, and each one is Kondo coupled,
J_a S_a.s_{a,0}, to the first site of its own Wilson chain a. The tip
can sit on a spin with no metal of its own. Its vertex is any operator
sum_a f^dag_{a,0,s} M_a, with M_a a matrix of the impurity, and
`tunneling_tips` gives the cotunneling vertex

X^dag_sigma = sum_a sum_s' f^dag_{a,0,s'} [u_a delta + b_a sigma.S_tip]_{s' sigma}/2,

with u_a and b_a given by the user. The NRG step is the one of the
section "Two baths": one site of each chain per step, 16 states per
added pair. The tests are `tests/test_nrg_spin_channels.py`.

```python
from dmrgpy import nrgspectral
# Hc (m x m) and s2 (2Sz of each state): the impurity; Sz, Sp: its spins
spins = [(Sz[0], Sp[0]), (Sz[2], Sp[2])] # spin 0 on metal A, 2 on B
tips = nrgspectral.tunneling_tips([u1, u2], [b1, b2], Sz[1], Sp[1])
r = nrgspectral.channel_poles(Hc, s2, spins, [J1, J2], tips=tips, n=30,
                              Lambda=8.0, keep=600, T=T)
th = nrgspectral.channel_thermo(Hc, s2, spins, [J1, J2], n=30,
                                Lambda=8.0, keep=300, beta_bar=1.5)
```

- `channel_spin_shell(Hc, labels, spins, J, tips, eps0, omega)`: the
  start shell, the impurity with the site 0 of each chain. `labels` is
  (Q, 2Sz) or 2Sz per state, and Q enters the fermion signs as (-1)^Q.
  A tip whose terms change (Q, 2Sz) differently, or an M that changes
  the impurity charge, is refused.
- `channel_poles`: the poles, as `chain_poles`, with the same Wilson
  chain for all channels or `wilson=` one (eps, t) per channel.
- `channel_thermo`: S_imp and T chi_imp per step at
  T_N = omega_N/beta_bar, as `nrgthermo.kondo_nrg`, the free part being
  that of the K chains alone. The levels of the last step over omega_N
  are in `levels`.

The checks.

- One channel. `channel_spin_shell` with K = 1 and
  `tunneling_tips(U, 1)` is `cluster_shell` bit for bit, and
  `channel_poles` is `chain_poles` bit for bit, on one and on three
  spins. `channel_thermo` with K = 1 gives S_imp and T chi_imp of
  `kondo_nrg` to 1.5e-14 and 3e-15.
- Block ED. Three spins 1/2 with exchange 0.4 and a field 0.02, the end
  spins on two chains of two sites (z = 0.2 and 0.7, J = 0.35 and
  0.25), and the tip on the middle spin with u = (0.3, -0.2) and
  b = (1, 0.7), plus an operator with a general M on both channels.
  Untruncated, against a block diagonalization with the modes of chain
  A before those of chain B: 3e-15 at T = 0 and T = 0.03. The reference
  with the two chains exchanged is 1e-4 to 9e-4 away.
- The entropy of the two-channel Kondo fixed point. The thermodynamics
  needs a larger Lambda and a lower T_N than one channel: at Lambda = 4,
  beta_bar = 0.75 and keep 300 a decoupled spin gave S_imp = 0.45 and
  0.53 on even and odd steps, for ln 2. At Lambda = 8 and
  beta_bar = 1.5 it gives ln 2 to 3 digits, and S_imp alternates
  between even and odd steps, so we read the even-odd average of
  `nrgthermo`. A spin 1/2 with J = 0.4 on both channels gives 0.350 at
  keep 300 and at keep 600, for ln sqrt 2 = 0.3466. A spin 1 with two
  equal channels goes from ln 3 to 0.000, the screened Fermi liquid.
  With J2 = 0.37 the spin 1/2 goes to 0.000 as well. With J2 = 0.398
  it follows the symmetric curve down to T = 3e-5 (0.375 against
  0.377), and then goes to 0 below T = 1e-8: the flow from the
  two-channel to the one-channel fixed point.
- The spectrum. At T = 0 the density of states of the site 0 of a
  channel is rho (1 - pi rho T(0)). For the screened spin 1 it is below
  2e-6 of the free value, the unitary limit. For the spin 1/2 on two
  equal channels it should be 1/2 of the free value, the non-Fermi
  liquid. We read it with 30 pairs, Lambda = 8, two twists and b = 0.8,
  against the exact free value of each chain broadened the same way, at
  1e-5, 1e-7, 1e-9 and 1e-10 (the last shell is near 1e-13). It is
  0.554, 0.547, 0.560 and 0.569 at keep 600, 0.531, 0.513, 0.514 and
  0.518 at keep 1000, and 0.522, 0.502, 0.501 and 0.504 at keep 1600
  (43 s, 133 s and 477 s for both twists, 0.7, 1.5 and 3.5 GB). So the
  step of 16 states reaches 1/2 to 0.4% from 1e-7 down at keep 1600.
  An earlier reading at 3e-9 on 22 pairs sat at the floor of the curve
  (30 omega_N) and is not used. Section 9d has the free chains.
- The levels. The lowest levels of the last step over omega_N are
  those of one fixed point for J = 0.4 and J = 0.3 on both channels,
  1.6e-5 apart at keep 300, Lambda = 8 and 29 or 30 steps, and the same
  on both: a doublet, then 0.2109 four times, then 0.8898. With
  J2 = 0.37 the end point is another one, a fourfold ground level and
  then 0.9345, the one-channel Fermi liquid. So the equal couplings end
  in a fixed point other than the one-channel Fermi liquid. We did not
  compare these levels with the conformal field theory of the
  two-channel model.

## 9d. The interleaved NRG of two channels

What does a step of two channels cost, and can it be cheaper? The step
of the sections "Two baths" and "A spin impurity with two channels"
adds one site of each chain and cuts after the pair. So it
diagonalizes blocks of 16 times the kept states. The interleaved NRG
(iNRG) of Mitchell, Galpin, Wilson-Fletcher, Logan and Bulla
(arXiv:1308.1903) cuts after every site, so its blocks are 4 times the
kept states. Stadler, Mitchell, von Delft and Weichselbaum
(arXiv:1602.02182) compared the two with a cut by energy, at equal
truncation energy, and found equal accuracy at an equal number of kept
states on average. We added it as `step="interleaved"` and measured it
against the step of 16 states, which stays the default. The tests are
`tests/test_nrg_interleaved.py`.

### The construction

A cut after every site is safe only when every site lowers the energy
scale. With the same mesh on both chains, A_n and B_n have the same
hopping, and the cut after A_n drops states that B_n mixes at the same
scale. So the two chains get different meshes. With the cut points
D Lambda^-(m+z) of `wilsonchain`, channel 1 takes the twist z + 1/4,
mod 1 (`channel_twists(z, 2)`). Its hoppings then fall between those
of channel 0, and the merged chain falls by Lambda^(1/4) per site. At
Lambda = 4 the ratio of two hoppings in a row is 0.7038 to 0.7075 from
the tenth site on, for 4^(-1/4) = 0.7071.

A twist past 1 wraps to z + 1/4 - 1. That chain has the same mesh at
low energy, with two more sites at the top of the band, so it is ahead
by two sites, and the merge cannot alternate A and B by their index.
`merge_chains` takes the sites in the order of their scale: each chain
keeps its own order, and the next site is the one with the larger
incoming hopping. At z = 0.2 the first four sites are A0, B0, B1, A1;
at z = 0.8 four of the six sites after A0 and B0 are of channel 1.

The fermion signs need nothing new. The Jordan-Wigner order is the
order of addition. The new site's annihilator carries the sign (-1)^Q
of the old shell, and the last annihilator of the other chain goes to
the new shell as O x 1. These two rules hold for any order of the
channels, so `iterate` takes the channel of each site as a list. The
density matrix needs nothing new either: the weight 4^(N-n) of a
discarded state counts sites, so it holds for a cut after every site.

### The channel symmetry

Two meshes break the symmetry between the channels. For a Fermi liquid
this is an error of the discretization, like the comb of one twist,
and the average over twists reduces it: with nz twists z = k/nz and nz
a multiple of 4, both channels see the same set of meshes, only paired
differently. We take the run with the two baths swapped as its error
bar.

For the two-channel Kondo model the asymmetry is relevant. Equal bare
couplings leave the two-channel fixed point at a scale T_FL and end at
the Fermi liquid of the channel that couples more strongly through its
mesh. Both papers tune one coupling instead. `channel_critical_coupling`
does this by bisection on J1, with J0 fixed. Each trial runs the
forward pass, and the lowest levels of its last shell are compared with
those of the two ends of the bracket, the two Fermi liquids. The answer
J1c puts T_FL at about the scale of the last shell. So we tune on a
longer chain (n = 40) than the one we read (n = 30). J1c depends on z,
on Lambda and on keep (J0 = 0.4, Lambda = 8, tuned on 40 pairs):

| keep | J1c/J0 at z = 0 | J1c/J0 at z = 1/2 |
|---|---|---|
| 300 | 0.97621 | |
| 1000 | 0.97992 | 1.00667 |
| 2000 | 0.97958 | 1.00705 |
| 3000 | 0.97954 | 1.00703 |

So J1c is 1 to 2% from J0, as in Stadler et al. It moves by 4e-3
between keep 300 and 1000 and by 4e-5 between 2000 and 3000. A J1c
tuned at one keep does not hold at another: an error dJ in J1 gives
T_FL of about T_K (dJ/J)^2, and a curve read at w moves by about
sqrt(T_FL/w). Each tuning is 16 to 20 forward passes of the long
chain, which costs more than the run it tunes (see the tables below).

The average over twists does not replace the tuning, and it can hide
its absence. At equal bare couplings z = 0 favours channel 1 and
z = 1/2 favours channel 0. On one twist (z = 0, keep 1000) the density
of states of the first site goes to 1.03 to 1.08 of the free value on
channel 0 and below 1e-4 on channel 1, the Fermi liquid of channel 1.
Averaged over the two twists, each channel is then near 1/2, the value
of the two-channel Kondo point, for the wrong reason. So we tune each
twist, and we read each channel on its own.

### How to call it

```python
from dmrgpy import nrgspectral
# a cluster with two baths (section "Two baths")
es, didv, info = nrgspectral.impurity_didv(es, start, (Gamma1, Gamma2), T,
                                           nz=4, b=0.3, keep=3000,
                                           step="interleaved")
# a spin on two channels (section "A spin impurity with two channels")
J1c, tune = nrgspectral.channel_critical_coupling(Hc, s2, spins, [J, J],
                                                  n=40, Lambda=8.0,
                                                  keep=2000, z=z)
r = nrgspectral.channel_poles(Hc, s2, spins, [J, J1c], n=30, Lambda=8.0,
                              keep=2000, z=z, step="interleaved")
th = nrgspectral.channel_thermo(Hc, s2, spins, [J, J1c], n=30,
                                Lambda=8.0, keep=300, z=z,
                                step="interleaved")
T, S = nrgspectral.shell_average(th["T"], th["S_imp"], 4)
```

- `step`: "pair", the step of 16 states and the default, or
  "interleaved". One channel takes either and is unchanged.
- `n`: the same as for the pair step, so the merged chain has 2n sites.
- `r.chains`, `r.site_channels`: the two chains, and the channel of
  each site that the NRG adds, in order.
- `channels=` of `iterate` and `spectral_poles`: the channel of each
  site, for chains merged by the caller with `merge_chains`.
- `channel_critical_coupling(..., detune=0.05, rtol=1e-9)`: J1c and a
  dict with the final bracket, the trials and the distance of the two
  end spectra. It raises when the two ends of the bracket end at the
  same fixed point (`CRITICAL_GAP`).
- `shell_average(T, O, 4)`: the average of a curve of
  `channel_thermo` over the four shells of one period, the even-odd
  average of one channel for the interleaved step.
- `stop_tol` and `device` are refused, as for the pair step.

The step of 16 states and one channel are unchanged to the bit: we
compared 374 arrays before and after the change.

### Checks against exact results

- Block ED. The Hubbard dimer and trimer of the section "Two baths",
  untruncated, two Wilson sites per chain, mu = 0.12, at z = 0.2
  (merged order A0, B0, B1, A1, so two sites of B in a row), z = 0.8
  (the wrapped twist) and z = 0.55 on the trimer. The resolvent differs
  from the block diagonalization of the same two chains by 1.1e-12 to
  1.6e-12 at z = 0.2 (T = 0 and 0.03) and by 2.5e-13 to 3.9e-13 at
  z = 0.8. The spin route, three spins 1/2 with the end spins on two
  chains of different twists, is below 1e-10 at T = 0 and 0.03.
- Truncation. The dimer on two coupled sites of each of two different
  chains, and two more sites of each at t = 0, cut from the last
  coupled site on, gives the untruncated short chains to 1e-11 at T = 0
  and T = 0.5, with the weight of the sum rule.
- Two free chains (a decoupled spin), the density of states of the
  first site of each chain over its exact value, broadened the same
  way, at Lambda = 8 with 22 pairs and at Lambda = 4 with 30 pairs, two
  twists, b = 0.8. The table gives the largest deviation over both
  chains and the energies 1e-3, 1e-5 and 1e-7 at Lambda = 8 (1e-3 and
  1e-5 at Lambda = 4, where 1e-7 is at the floor of the curve), with the
  time and the peak memory of both twists.

| Lambda | step | keep | largest deviation | time | memory |
|---|---|---|---|---|---|
| 8 | 16 states | 300 | 0.19 | 30 s | 0.6 GB |
| 8 | 16 states | 400 | 0.17 | 34 s | 0.7 GB |
| 8 | 16 states | 500 | 0.29 | 33 s | 0.7 GB |
| 8 | 16 states | 600 | 0.007 | 72 s | 1.1 GB |
| 8 | 16 states | 800 | 0.006 | 75 s | 1.0 GB |
| 8 | iNRG | 300 | 0.23 | 1 s | 0.1 GB |
| 8 | iNRG | 1000 | 0.19 | 7 s | 0.4 GB |
| 8 | iNRG | 2000 | 0.011 | 29 s | 1.0 GB |
| 8 | iNRG | 3000 | 0.004 | 78 s | 2.0 GB |
| 8 | iNRG | 5000 | 0.005 | 295 s | 5.4 GB |
| 4 | 16 states | 300 | 0.68 | 42 s | 0.7 GB |
| 4 | 16 states | 600 | 0.011 | 97 s | 1.3 GB |
| 4 | 16 states | 1000 | 0.056 | 132 s | 1.6 GB |
| 4 | iNRG | 1000 | 0.028 | 9 s | 0.4 GB |
| 4 | iNRG | 2000 | 0.033 | 41 s | 1.3 GB |
| 4 | iNRG | 3000 | 0.010 | 106 s | 2.7 GB |
| 4 | iNRG | 5000 | 0.011 | 405 s | 7.1 GB |

  So iNRG reaches 1% at keep 3000 on both meshes. The step of 16
  states reaches it at keep 600, but not in a smooth way: keep 500 is
  29% off at Lambda = 8 and keep 1000 is 6% off at Lambda = 4. Both
  steps sit on a plateau near 1.19 before they converge. At equal keep
  the step of 16 states is more accurate. At equal accuracy the two
  cost about the same time, and iNRG takes about twice the memory. At
  equal time (about 30 s at Lambda = 8) iNRG is at 1.1% and the step of
  16 states at 17 to 29%. The gate we were asked for, iNRG within 1e-2
  at a keep where the step of 16 states is not, does not hold at equal
  keep. Note that keep is not the same number for the two steps. The
  step of 16 states cuts to keep (654 to 1184 states at keep 600, with
  whole degenerate levels) and then holds 4 times that after the next
  site of A, uncut, so per added site it holds about 2 keep on average.
  Counted per cut, iNRG needs 3 to 5 times the keep here; counted per
  added site, about the same number of states, which is close to the
  statement of Stadler et al. Stadler et al. cut by energy, and this code cuts by a number of
  states, completed to whole degenerate levels. We did not check
  whether a cut by energy changes the comparison. The free chains have
  large exact degeneracies, and the Friedel check below has none.

- The two-channel Kondo point. A spin 1/2 with J0 = 0.4 and J1c,
  Lambda = 8, 30 pairs, two twists (each with its own J1c), b = 0.8.
  At T = 0 the density of states of the first site of each channel
  over its exact free value should be 1/2 (section 9c). We read each
  channel on its own, never their mean: in the crossover to a Fermi
  liquid the two channels move to 0 and 1 together, so a mean of 1/2
  checks nothing. Times are for both twists, with the tuning apart.

| step | keep | channel | 1e-5 | 1e-7 | 1e-9 | 1e-10 | time | memory |
|---|---|---|---|---|---|---|---|---|
| iNRG | 1000 | 0 | 0.547 | 0.531 | 0.539 | 0.546 | 10 s + 190 s | 0.4 GB |
| | | 1 | 0.564 | 0.553 | 0.559 | 0.556 | | |
| iNRG | 2000 | 0 | 0.541 | 0.521 | 0.525 | 0.531 | 48 s + 698 s | 1.4 GB |
| | | 1 | 0.536 | 0.522 | 0.523 | 0.519 | | |
| iNRG | 3000 | 0 | 0.524 | 0.502 | 0.504 | 0.508 | 131 s + 1854 s | 2.9 GB |
| | | 1 | 0.521 | 0.506 | 0.506 | 0.502 | | |
| 16 states | 600 | both | 0.554 | 0.547 | 0.560 | 0.569 | 43 s | 0.7 GB |
| 16 states | 1000 | both | 0.531 | 0.513 | 0.514 | 0.518 | 133 s | 1.5 GB |
| 16 states | 1600 | both | 0.522 | 0.502 | 0.501 | 0.504 | 477 s | 3.5 GB |

  So iNRG at keep 3000 is within 1.5% of 1/2 from 1e-7 down, and the
  step of 16 states at keep 1600 within 0.8%. We did not run iNRG above
  keep 3000, so we do not know that it is converged there: it moved by
  2 to 3% from keep 2000 to 3000. The run itself is 3.6 times cheaper
  than the step of 16 states at a similar accuracy, but the tuning makes
  iNRG 4 times more expensive in all. The value at 1e-5 is above 1/2 for
  both steps and moves with keep, so part of it is truncation and part
  the approach to the fixed point, which goes as sqrt(w/T_K).
- Thermodynamics of the two-channel Kondo model. Lambda = 8,
  beta_bar = 1.5, 24 pairs, z = 0, J1c tuned on 40 pairs, read with
  `shell_average(T, S_imp, 4)`. At keep 300 and 1000: a decoupled spin
  stays at ln 2 (0.6899 to 0.6902 at keep 300, 0.6931 at keep 1000);
  the spin 1/2 at J1c ends at 0.3485 and 0.3497 for ln sqrt 2 = 0.3466;
  at equal bare couplings it ends at 0.0000 below T = 3e-9, the Fermi
  liquid of one channel; with J1 = 0.995 J1c it follows the curve of
  J1c to T = 3e-5 (0.3754 against 0.3769) and goes to 0.0005; and a spin
  1 with equal couplings goes to 0.0000, the screened Fermi liquid. The
  tuning took 14 s at keep 300 and 95 s at keep 1000.
- The Friedel sum rule. The symmetric Anderson level on both baths, U =
  0.5, Gamma = (0.03, 0.02), Lambda = 4, 30 pairs, b = 0.6, T = 0:
  pi (Gamma1 + Gamma2) A(0) should be 1. The second number is the run
  with the two baths swapped.

| step | nz | keep 300 | 600 | 1200 | 2400 |
|---|---|---|---|---|---|
| 16 states | 2 | 0.809 | 1.006 | | |
| iNRG | 2 | 0.991, 1.063 | 1.111, 1.065 | 0.988, 0.995 | 0.979, 0.986 |
| 16 states | 4 | | 1.029 | 0.945 | |
| iNRG | 4 | | 1.101, 1.057 | 0.965, 0.959 | 0.977, 0.983 |

  Neither step converges to 1% in keep here. iNRG stays within 2.3%
  from keep 1200 on, with 2 and 4 twists and in both orders, except
  4% at 4 twists and keep 1200. At keep 4800 and 2 twists it gives
  0.986 and 0.988 (15 minutes for both orders, 6.9 GB), so it moves
  slowly towards 1. The step of 16 states is 0.6% off at
  keep 600 with 2 twists, but 2.9% and 5.5% off at keep 600 and 1200
  with 4 twists. The time for both orders at 4 twists is 314 s for
  iNRG at keep 2400 and 809 s for the step of 16 states at keep 1200.
  The test of the old section "Two baths" (16 states, 2 twists, keep
  600) passes at 1.006, which is one point of a sequence that is not
  converged.

### Comparison at equal accuracy

The Hubbard dimer and trimer with a metal at each end, the setting of
the section "Two baths": U = 1, t = 0.2, half filled (e = 0, mu = 0.5),
Gamma = 0.12 on orbital 0 and on the last orbital, T = 0.002,
Lambda = 4, nz = 4, b = 0.3, 17 pairs, the tip on orbital 0. The peak
of dI/dV is in the units of `impurity_didv`, and the time is for the
four twists on one core of d22. For iNRG the second peak is the run
with the two baths swapped. We could not rebuild the model of the old
table to the digit: the step of 16 states gives 1.366 at keep 800
here, against 1.393 there, so we compare only runs made here.

| model | step | keep | peak | time | memory |
|---|---|---|---|---|---|
| dimer | 16 states | 800 | 1.366 | 75 s | 0.6 GB |
| dimer | 16 states | 1200 | 1.401 | 204 s | 1.2 GB |
| dimer | 16 states | 1600 | 1.430 | 438 s | 2.1 GB |
| dimer | 16 states | 2400 | 1.407 | 1334 s | 4.3 GB |
| dimer | iNRG | 800 | 1.336 | 9 s | 0.2 GB |
| dimer | iNRG | 1600 | 1.393, 1.372 | 30 s | 0.5 GB |
| dimer | iNRG | 3000 | 1.414, 1.404 | 123 s | 1.3 GB |
| dimer | iNRG | 5000 | 1.417, 1.414 | 437 s | 3.3 GB |
| dimer | iNRG | 8000 | 1.420 | 1539 s | 7.8 GB |
| trimer | 16 states | 800 | 2.310 | 88 s | 0.6 GB |
| trimer | 16 states | 1600 | 2.398 | 480 s | 2.1 GB |
| trimer | 16 states | 2400 | 2.389 | 1400 s | 4.3 GB |
| trimer | iNRG | 1600 | 2.369 | 32 s | 0.5 GB |
| trimer | iNRG | 3000 | 2.410, 2.397 | 130 s | 1.3 GB |
| trimer | iNRG | 5000 | 2.409, 2.408 | 462 s | 3.4 GB |

We judge each step by its own keep sequence, since the two meshes
differ and their converged values differ too (0.8% on the trimer).
On both models iNRG converges smoothly. From keep 3000 to 5000 the
peak moves by 0.2% on the dimer and by 0.01% on the trimer, the swap
of the two baths by 0.7% and 0.5% at keep 3000 and by 0.2% and 0.06%
at keep 5000, and keep 8000 moves the dimer by 0.2% more. So iNRG
gives the peak to 1% at keep 3000, in about 2 minutes and 1.3 GB for
four twists. The step of 16 states does not converge smoothly on the
dimer: 1.401, 1.430 and 1.407 at keep 1200, 1600 and 2400, so by its
own keep it is not within 1% up to keep 2400, where we stopped (22
minutes and 4.3 GB), against 2 minutes for iNRG at keep 3000, so iNRG
is more than 11 times faster there. On the trimer the step of 16
states moves by 0.4% from keep 1600 to 2400, so it is converged to 1%
at keep 1600, in 8 minutes and 2.1 GB, and iNRG is 3.7 times faster.
The converged values of the two steps differ by 0.8% on the trimer:
the meshes differ, and the comb of the average over four twists is
2.5 to 5.5% at b = 0.3 (`info["comb"]`). The verdict depends on the
observable. The dimer has two nearly equal steps at +-0.14, and the
peak is the larger of the two, so it changes side between runs. G(0)
of the dimer is within 1% from keep 1200 on for the step of 16 states
(0.517, 0.513 and 0.515 at keep 1200, 1600 and 2400) and from 3000 on
for iNRG (0.514, 0.515 and 0.517 at 3000, 5000 and 8000).
On these two cluster models iNRG has a smooth keep sequence that can
be checked, and the swap of the two baths is a cheap error bar.

The two-channel Kondo value and the free chains go the other way (see
"Checks against exact results"): there the step of 16 states needs a
smaller keep, and at the Kondo point iNRG pays the tuning of J1c on top.
### The eigensolver on d22

On d22 `np.linalg.eigh` (NumPy 2.4.6 with its OpenBLAS) failed with
"Eigenvalues did not converge" on a 79 x 79 block of two free chains in
the interleaved step at keep 1500. The block is finite and symmetric,
with entries from 1e-25 to 8.6e-6, and the same call diagonalizes it on
another machine. On d22 the divide and conquer driver fails also after
scaling the block, while the MRRR driver (`scipy.linalg.eigh(driver=
"evr")`) and the QR driver work. So `iterate` retries a block with the
MRRR driver when the first call fails (`_eigh`). Every block the first
call diagonalizes is unchanged.

### What is open

- A cut by energy. Stadler et al. compare the two steps at equal
  truncation energy, and we compare them at equal keep, a number of
  states completed to whole degenerate levels. At equal keep iNRG is
  less accurate on the free chains and at the two-channel Kondo point,
  where it needs 2 to 5 times the keep of the step of 16 states
  (counted per cut; about the same counted per added site), and
  it converges faster on the clusters with a metal at each end. We did
  not check whether a cut by energy changes either result.
- The Friedel sum rule with two baths at Lambda = 4 converges in keep
  for neither step (iNRG is about 2% low at keep 2400). It is
  truncation shared between the two chains: with the level on one bath
  and the other chain free, iNRG gives 0.992 and 0.966 at keep 1200
  (the bath on channel 0 or on channel 1) and 0.995 and 0.991 at keep
  2400, while one bath alone gives 1.0000 at both keeps.
- iNRG above keep 3000 at the two-channel Kondo point, to show that
  1/2 is converged there. The tuning at keep 3000 alone took 31
  minutes, and it grows as keep^3.
- A cheaper tuning of J1c. Each trial is a whole forward pass of the
  long chain. A first pass at a small keep, and then a narrow bracket,
  saves only a few trials, since J1c moves by 4e-3 between keep 300
  and 1000.
- A convergence check that warns. Neither step warns when two channels
  are not converged in keep (the dimer of the step of 16 states moves
  by 2% from keep 1600 to 2400 without a warning). Two cheap
  certificates are the entropy of a decoupled spin, ln 2 to 3 digits
  when the thermodynamics is converged, and the Friedel sum rule of a
  model with particle-hole symmetry. Neither is a check of a general
  cluster. The swap of the two baths is a check of iNRG on any model,
  at twice the cost.
- The stop at the fixed point (`stop_tol`) and the device route, refused
  for both steps.
- The MPS head with two chains (section "Two baths", design of the MPS
  head) would hand over to iNRG at any site, not only after a pair.
- The comb of iNRG. At four twists and b = 0.3 `info["comb"]` of iNRG
  is about 9% on the dimer, twice that of the step of 16 states, so
  `impurity_didv` warns on every iNRG run there. We did not find why.
  One candidate is the split into even and odd twists, which pairs
  different meshes of the two channels.

## 9e. Three baths

What changes when a third metal couples to a third orbital of the
cluster? Each metal is again its own flat band and its own Wilson chain,
A, B and C, on the orbitals (or real combinations) d, d2 and d3, with
Gamma1, Gamma2 and Gamma3. A step of 16 states would become a step of
64 states, so three chains go only through the interleaved NRG of the
section "The interleaved NRG of two channels", with a cut after every
site. The tests are `tests/test_impurity_cluster_nrg_three_bath.py`.

The construction is that of two chains with one more twist. Chain a
takes the twist z + a/6, mod 1 (`channel_twists(z, 3)`), so the merged
chain falls by Lambda^(1/6) per site (0.794 at Lambda = 4, within 0.01
from the 16th site on). `merge_chains` takes any number of chains: the
next site is the one of the live chain with the largest incoming
hopping. The signs need nothing new. The new site's annihilator carries
(-1)^Q of the old shell, and the annihilators of the last sites of the
two other chains go to the new shell as O x 1. The route on spin
multiplets does the same with the reduced f^dag of the three chains,
so `su2="auto"` takes three baths too. One and two baths give the same
650 arrays as before, bit for bit (both steps, T = 0 and T > 0, both
routes, the twist average with its checks, `sharedbath`).

### A chain length per bath

A third bath often matters only at high energy: a gapped orbital, empty
or full, that the other orbitals see only through virtual processes.
Its chain then does not need to reach the scales of the Kondo physics
of the other orbitals. So `n` may be one length per chain on the
interleaved step, `n=(n, n, n3)`. The short chain is the first n3 sites
of the full chain at its twist, so every shell before its last site is
the one of the full run, and after it the run goes on as two baths,
with the n3 sites inside the kept states.

What does the end of the chain mean? The third orbital then couples to
a finite chain, with discrete levels below about its last hopping,
D Lambda^(-(n3 - 1)/2). Below that scale its spectrum is a set of poles
and not a continuum, and no Fermi liquid or Kondo screening of that
bath forms there. The other orbitals miss, below that scale, the width
they get from the third bath through the cluster. An odd n3 on a
symmetric band also leaves a level of the chain near zero energy, a
nearly free orbital at its end, which shows in every spectrum near
w = 0. So we take n3 even, and we measure the shortcut against a longer
n3.

### How to call it

```python
from dmrgpy import nrgspectral
# H, cup, cdn: the cluster in a Fock basis, real gauge
E, F, ops = nrgspectral.dense_cluster_blocks(H, cup, cdn, v=0, v2=4, v3=2,
                                             tips={"left": 0, "mid": 2})
start = nrgspectral.fermion_impurity_shell(E, F, ops, mu=mu)
es, didv, info = nrgspectral.impurity_didv(es, start, (G1, G2, G3), T,
                                           nz=6, b=0.3, keep=4000,
                                           Lambda=8.0, n=(12, 12, 6))
```

- `v3`: the orbital of the third metal, in the forms of `v` and `v2`.
  `dense_cluster_blocks` then returns F as the triple (F, F2, F3), and
  `fermion_impurity_shell` takes a triple directly too. With no tips the
  tip operators are "d_up", "d2_up" and "d3_up".
- `Gamma`: the triple (Gamma1, Gamma2, Gamma3). A shell of three baths
  refuses a pair, and the other way around.
- `step`: None, the default, is "pair" for two baths and "interleaved"
  for three; "pair" is refused with three baths.
- `n`: one number, the length of every chain, or one per chain. Lengths
  that differ need the interleaved step, for two baths too.
- `nz`: a multiple of 6, so that every chain sees the same set of
  meshes in the twist average.
- `wilson=`: three chains (eps, t), merged by scale. A run of two baths
  on the same chains A and B takes them as wilson; with its own twists
  two baths sit at z and z + 1/4, while the chains A and B of a run of
  three baths sit at z and z + 1/6.

### Checks against exact results

- Block ED. The Hubbard dimer and trimer with three chains of one or
  two Wilson sites each, untruncated, against the block diagonalization
  with the modes in the order cluster, A, B, C: 4.9e-13 on the dimer
  (two orbitals and a combination, merged order A0, B0, C0, B1, A1, so
  a site of B before A1) and 4.3e-12 on the trimer at z = 0.8 and
  T = 0.02, on multiplets and on the abelian route; 1.9e-13 to 6.1e-12
  on three more cases. The same reference with the chains swapped is
  0.2 to 58 away.
- Gamma3 = 0. The third chain does not couple to the cluster, and every
  spectrum is that of two baths on the same two chains, to 1.8e-14 at
  T = 0 and 2.1e-14 at T = 0.04.
- Three Anderson levels with no hopping between them, each on its own
  chain: each spectrum is that of one level on its chain, to 5e-15 to
  2.8e-14, at T = 0 and T = 0.03.
- U = 0. The many-body NRG of a free three-orbital cluster, untruncated,
  is the single-particle problem of the same chains, to 1.2e-15 to
  2.4e-14. On the chains of six twists (Lambda = 2, 36 sites per chain,
  b = 0.3), the single-particle spectrum of each orbital equals the
  continuum Green function G = (w - h - sum_b Delta_b(w) P_b)^-1 of
  three flat metals, Delta_b = (Gamma_b/pi)(ln|(w + D)/(w - D)| - i pi),
  broadened the same way, to 2e-5 to 9e-5 of the peak (5e-5 at 12
  twists, 5e-5 at Lambda = 1.5). The same without the third metal is
  0.10 to 0.55 of the peak away.
- Truncation. The dimer on the coupled sites (1, 1, 2) and two more
  sites of each chain at t = 0, cut from the last coupled site on, gives
  the untruncated short chains to 4e-15 at T = 0 and T = 0.5, on
  multiplets and with the lean and the full store.
- The routes. Truncated, the route on multiplets and the abelian route
  give the same curves to 2e-15 to 7.5e-15 of the peak (dimer, keep
  200), and the lean and the full store the same resolvent to 1.2e-15
  (free trimer, keep 2000).

### The third chain against n3

We first measure the shortcut where it is exact, at U = 0. The trimer
h has the end orbitals at 0, the middle one at ec = 0.3, hoppings
t = 0.05, and Gamma = 0.05 on each of the three orbitals; A and B on
the ends have 20 sites, C on the middle orbital n3. The single-particle
spectra on the chains of six twists (Lambda = 4, b = 0.4) are compared
with those of n3 = 20, as the largest difference over |w| >= w_c in
units of the peak.

| n3 | D Lambda^(-(n3-1)/2) | middle, w_c = 0.1 | 0.01 | 0.001 | end, all w | end, 0.01 |
|---|---|---|---|---|---|---|
| 2 | 0.5 | 0.43 | 0.43 | 0.43 | 0.024 | 0.024 |
| 3 | 0.25 | 0.24 | 0.62 | 0.62 | 0.24 | 0.24 |
| 4 | 0.12 | 0.14 | 0.14 | 0.14 | 0.024 | 0.024 |
| 6 | 0.031 | 0.013 | 0.064 | 0.064 | 0.026 | 0.025 |
| 7 | 0.016 | 7.3e-4 | 0.071 | 0.44 | 0.21 | 0.024 |
| 8 | 0.0078 | 3.9e-5 | 0.043 | 0.059 | 0.032 | 0.013 |
| 9 | 0.0039 | 3.6e-7 | 0.014 | 0.36 | 0.20 | 3.3e-3 |
| 10 | 0.0020 | 7.6e-10 | 1.6e-3 | 0.058 | 0.033 | 1.1e-3 |
| 12 | 4.9e-4 | 7e-16 | 2.2e-6 | 0.015 | 0.034 | 9.8e-7 |

So the spectrum of the middle orbital is converged above w_c once the
end of its chain is about 10 to 30 times below w_c, and it is wrong
below the end. The end orbitals keep an error of 3% at low energy for
every even n3: this is the width they get from C through the middle
orbital, (t/ec)^2 Gamma3, 2.8% of their own Gamma, which a finite chain
does not give below its end. An odd n3 is much worse at low energy (0.2
on the end orbitals, 0.36 to 0.62 on the middle one): the level of the
chain near zero energy. At Lambda = 8 the same rule holds at the same
end scale: n3 = 9 gives 5e-14, 2.2e-6 and 1.2e-2 on the middle
orbital, close to n3 = 12 at Lambda = 4.

With interactions the end orbitals carry a Kondo resonance. The trimer
with U = 0.5 on every orbital, the ends at -U/2 and the middle orbital
empty at 0.3, the same hoppings and Gamma, Lambda = 4, 20 sites on A and
B, T = 0, one twist, on multiplets. The middle orbital above |w| = 0.05
against n3 = 20 differs by 1.2e-2, 1.4e-2 and 9.4e-3 at n3 = 8 (keep
1000, 2000 and 4000), by 1.5e-4 at n3 = 12 (keep 2000), and by 0.4 to
0.7 at n3 = 4, so the n3 dependence above the end of the chain is the
same as at U = 0 and does not depend on keep. The end orbitals are read
on the imaginary axis, -Gamma Im G(i eta) at eta = 1e-5. It would be 1
for an end orbital alone with particle-hole symmetry; the middle orbital
at 0.3 breaks that symmetry, and the third bath adds (t/ec)^2 Gamma3,
2.8% of Gamma, to the width of the ends, so a converged run of three
baths need not equal two baths to better than a few percent:

| run | keep 1000 | 2000 | 4000 |
|---|---|---|---|
| two baths, A and B | 0.83 | 0.90 | 0.92 |
| three, n3 = 2 | 0.44 | 0.75 | 0.94 |
| three, n3 = 4 | 0.20 | 0.47 | 0.72 |
| three, n3 = 8 | 0.19 | 0.48 | 0.69 |
| three, n3 = 20 | 0.20 | 0.56 | 0.71 |

At keep 4000 the run with n3 = 2 is within 1.7% of two baths on one
end and 3.2% on the other, over the whole imaginary axis, while every
run with n3 >= 4 is 20 to 29% away and still moves with keep. So we cannot yet say that the end
resonances do not change with the third bath: at the keep we can
afford, the difference between two and three baths is the cut, not the
physics. What the short chain buys is the cost of the scales below its
end; it does not help at the scale of the cluster, where the chain is
still live.

### Keep and cost

Why do three baths need so many states? We take the free trimer of the
U = 0 checks (FREE3 of the tests), one twist, b = 0.6, and give the
largest difference between the many-body NRG and the single-particle
problem of the same chains, over the three orbitals and the energies
above the floor, in units of the peak. It sits at the scale of the
cluster, 1e-2 to 1e-1. Each run is on multiplets, n = 16 sites per
chain at Lambda = 4 and 11 at Lambda = 8.

| baths | Lambda | keep 1000 | 2000 | 4000 | 8000 | time, memory at 8000 |
|---|---|---|---|---|---|---|
| two | 4 | 0.50 | 0.28 | 0.11 | 0.031 | 93 s, 4.7 GB |
| two | 8 | | 0.24 | 0.030 | 0.023 | 66 s, 3.2 GB |
| three | 4 | 0.86 | 0.72 | 0.56 | 0.49 | 146 s, 7.1 GB |
| three, n3 = 4 | 4 | 0.85 | 0.70 | 0.47 | 0.33 | 110 s, 5.3 GB |
| three | 8 | | 0.66 | 0.47 | 0.28 | 104 s, 4.9 GB |
| three | 16 | | 0.55 | 0.26 | 0.37 | 71 s, 3.5 GB |

Three chains at Lambda = 8 and two at Lambda = 4 fall by the same
factor sqrt 2 per site, so they have the same density of
single-particle levels per decade, and at keep 2000 the kept window
reaches about the same energy, 8 and 10 times the scale of the shell
from about the 18th shell on. Yet three baths are 2.4 to 9 times
further off. What costs is the states of the third chain, not its
coupling. With Gamma3 = 0 (Lambda = 8, the same run) the third chain is
free and the exact spectra are those of two baths, yet the run of three
chains is 0.62, 0.53 and 0.25 off at keep 2000, 4000 and 8000, as far
as with Gamma3 > 0, while two baths on the same chains A and B are
0.22, 0.016 and 0.0075 off. So a live chain that the cluster does not
even see takes its share of the kept states: the cut keeps products of
the low states of every live chain. This also says that the slow
convergence is the cut and not the code, together with three more
facts: the untruncated runs are exact (see "Checks"), the truncated
runs of the two routes and of the two stores agree, and the error falls
with keep at Lambda = 4 and 8. Lambda = 16 is not monotonic in keep
(0.26 at 4000, 0.37 at 8000), which we did not explain.

The cost on a cluster of a few thousand states. We take the generic
synthetic cluster of six Hubbard orbitals of section 6a ("hub" of
`ladder.py`, 4096 states, the whole cluster as the start shell), with a
metal of Gamma = 0.02 on orbitals 0 and 5 and, for three baths, on
orbital 2. Lambda = 4, 16 sites per chain (or n3 = 4 on the third,
whose end is near D Lambda^(-3/2) = D/8), T = 4e-4, one twist, on
multiplets, one run per process on one core of d22. The value is the
zero-bias dI/dV of a tip on orbital 0 and on orbital 5, in the units of
`curve`.

| baths | keep | time | peak memory | orbital 0 | orbital 5 |
|---|---|---|---|---|---|
| two, 16 states | 2000 | 88 s | 2.6 GB | 5.18 | 7.74 |
| two, 16 states | 4000 | 381 s | 5.6 GB | 5.19 | 7.76 |
| two, iNRG | 2000 | 6 s | 0.6 GB | 4.96 | 7.54 |
| two, iNRG | 4000 | 23 s | 1.6 GB | 5.07 | 7.63 |
| two, iNRG | 8000 | 123 s | 5.1 GB | 5.11 | 7.65 |
| three, n3 = 4 | 2000 | 7 s | 0.7 GB | 3.06 | 5.21 |
| three, n3 = 4 | 4000 | 27 s | 1.7 GB | 4.07 | 6.31 |
| three, n3 = 4 | 8000 | 140 s | 5.7 GB | 4.19 | 6.87 |
| three | 2000 | 9 s | 0.8 GB | 2.66 | 4.58 |
| three | 4000 | 41 s | 2.2 GB | 3.66 | 5.79 |
| three | 8000 | 191 s | 7.4 GB | 4.09 | 6.81 |

Two baths in iNRG move by 0.8% from keep 4000 to 8000. Three baths
move by 12 and 18% with the full third chain and by 3 and 9% with
n3 = 4, so neither is converged at keep 8000, and keep 16000 would need
about 25 GB per twist, beyond the budget of a job on d22. Per kept state
three baths cost about what two cost: 191 s and 7.4 GB against 123 s
and 5.1 GB at keep 8000, from the longer merged chain. The short third
chain saves its 12 shells, 27% of the time and 23% of the memory here,
and converges faster in keep, since the run after its end is one of two
chains. So the converged spectrum of a cluster with three inequivalent
baths needs more than 8000 kept states per twist with this code, and
we could not say how many more.

### What is open

- A converged three-bath spectrum on an interacting cluster. The
  error sits in the first shells, where the kept window is 2 to 5
  times the scale of the shell. A keep that is larger in the first
  shells, or a cut by energy as in Stadler et al., might help; we did
  not try either. The symmetries between equivalent channels are not
  used.
- So the gate "the end Kondo peaks do not change with the third bath"
  is open beyond n3 = 2, see the table of the section "The third chain
  against n3".
- The three-channel Anderson-Hund model of Stadler et al.
  (arXiv:1602.02182), as a benchmark at the scale of their Fig. 2.
- Lambda = 16 is not monotonic in keep on the free trimer.
- No warning names the cut of three baths: neither `start_cut` nor the
  comb of the twist average sees it. The swap of two baths is the check
  of section 9d, at twice the cost.
- Gate 2 under a cut. Three uncoupled Anderson levels are exact
  untruncated; under a cut they are a product of three Kondo problems,
  the hardest case of the paragraph above, and we did not measure
  their Kondo scale reliably (a reading of one twist at the floor of
  the curve failed on the reference of one bath itself).
- The stop at the fixed point and the device route are refused, as for
  two baths in iNRG. The MPS head does not offer a second or a third
  bath.

## 10. Papers

- Anders and Schiller, the complete basis of discarded states,
  cond-mat/0604517.
- Weichselbaum and von Delft, the full density matrix, cond-mat/0607497.
- Peters, Pruschke and Anders, the sum rule of the complete basis,
  cond-mat/0607494.
- Bulla, Costi and Pruschke, the review of the NRG, cond-mat/0611651.
- Zitko and Pruschke, the z-averaged mesh ("zp"), arXiv:0810.4002.
- Mitchell, Galpin, Wilson-Fletcher, Logan and Bulla, the generalized
  Wilson chain of several channels (the interleaved NRG),
  arXiv:1308.1903, PRB 89, 121105(R).
- Stadler, Mitchell, von Delft and Weichselbaum, the interleaved NRG
  against the standard one at equal truncation energy, arXiv:1602.02182.
