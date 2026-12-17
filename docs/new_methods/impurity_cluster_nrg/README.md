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
(`nrgclustermps.py`), for clusters that do not diagonalize whole.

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

- One channel. The cluster couples to one Wilson chain through one
  orbital or one real combination. Two independent baths need two
  interleaved chains and a new iteration.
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
the weight TASK misses (`task_missing`, the part of a^dag|GS> outside
the one-site tangent space, a question of maxm and not of `nkry`) and
`task_krylov`, the certificate of the Krylov stop of TASK per tip: the
blocks of each spin, the last change of the curve, the largest residual
ratio and whether it converged. `cost` gives the wall seconds of the
charge scan (`scan`), of the result and of the two checks. The
result carries `head_scan`, the record of the charge scan, whose
`solves` keep the sweep record of every sector solve, so a production
run tells at which sweep the solves converged. `cluster_didv` adds the scatter of the twists,
the standard deviation of the zero-bias value over its mean, together
with the lowest sector of the head of each twist. A scatter with one
sector says keep or maxm; a scatter with a change of sector is a
property of the discretized model, and then Lambda or nz is the
keyword, or `sector` to solve every twist in one sector. It warns
above 0.05. None of these bounds is calibrated yet.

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

## 10. Papers

- Anders and Schiller, the complete basis of discarded states,
  cond-mat/0604517.
- Weichselbaum and von Delft, the full density matrix, cond-mat/0607497.
- Peters, Pruschke and Anders, the sum rule of the complete basis,
  cond-mat/0607494.
- Bulla, Costi and Pruschke, the review of the NRG, cond-mat/0611651.
- Zitko and Pruschke, the z-averaged mesh ("zp"), arXiv:0810.4002.
