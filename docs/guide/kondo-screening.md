# Kondo screening

On this page we ask whether the spin of an impurity is screened by the
electrons of a metal, by which electrons, and how far from the impurity.
The impurity is an Anderson level. The metal is first a Wilson chain and
then a real-space lead. The impurity on its Wilson chain is built with:

```python
from dmrgpy import wilsonchain
hc = wilsonchain.anderson_chain(13, ed=-0.5, U=1.0, tD=0.3, Lambda=3.0, B=0.0)
hc.maxm = 100
hc.nsweeps = 12
```

## Kondo screening on a Wilson chain

The chain above holds the Anderson impurity

$$
H = \epsilon_d \sum_\sigma n_\sigma + U n_\uparrow n_\downarrow
  + t_D \sum_\sigma \left(d^\dagger_\sigma f_{0\sigma} + \text{h.c.}\right)
  + \sum_{n\sigma} t_n \left(f^\dagger_{n\sigma} f_{n+1\sigma} + \text{h.c.}\right),
$$

coupled to a Wilson chain: the band on $[-D,D]$ is cut at the energies
$\pm D\Lambda^{-m}$, $m=0,1,2,\dots$, and the Lanczos tridiagonalization of the levels gives
the hoppings $t_n \sim \Lambda^{-n/2}$. Site $n$ resolves the energy
$D\Lambda^{-n/2}$, so the chain must be long enough to reach below the
Kondo temperature $T_K$, the scale below which the spin is screened. We
follow the NRG-MPS method of Stocker and Zilberberg, arXiv:2501.10746.
DMRG gives the ground state, and from it we compute

$$
M_{\text{imp}} = 4\langle S^z_{\text{imp}} S^z_{\text{imp}}\rangle, \qquad
M_n = 4\langle S^z_{\text{imp}} S^z_n\rangle, \qquad
M_{\text{env}} = \sum_n M_n .
$$

$M_{\text{imp}}$ is the probability that the impurity is singly occupied,
and $M_n$ says where the screening cloud sits along the chain. A screened
moment has $M_{\text{imp}}$ close to 1 and $M_{\text{env}} = -M_{\text{imp}}$.
We also project the ground state on a singly occupied impurity and take its
Schmidt coefficients between impurity and bath: two equal values
$1/\sqrt2$ for the Kondo singlet, one value 1 for a free, polarized moment.

```python
r = hc.get_kondo_screening()
print(r["M_imp"], r["M_env"], r["M_n"], r["schmidt"])
```

The half bandwidth is $D=U=1$ and the density of states is flat and
normalized, so $\Gamma = \pi t_D^2/(2D) = 0.14$ in the continuum. On the
default mesh the impurity sees $\Gamma/A_\Lambda$, with $A_\Lambda=1.10$
at $\Lambda=3$ ([The mesh of the band](wilson-chains.md#the-mesh-of-the-band)),
and the formula of $T_K$ below with $\Gamma/A_\Lambda$ gives
$T_K \approx 0.017\,U$. The result
is $M_{\text{imp}} = 0.83$, $M_{\text{env}} = -0.83$ and Schmidt
coefficients $(0.707, 0.707)$: a Kondo singlet. In zero field
$M_{\text{env}} = -M_{\text{imp}}$ holds exactly for any singlet, so the
information is in $M_{\text{imp}}$, in the profile $M_n$, and in the
response to a field. With `B` the larger Schmidt coefficient goes from
$1/\sqrt2$ to 1 when $B$ passes $T_K$. The field also polarizes the bath,
and $M_n$ is not a connected correlator, so in a strong field
$M_{\text{env}}$ turns positive.

- `ed`, `U`, `tD`: the level, the repulsion and the hopping onto the
  first Wilson site.
- `B`: a field $B S^z$ on the impurity, and a rigid shift $\pm B$ of the
  bath bands.
- `n`: the number of Wilson sites per level. The lowest energy,
  $D\Lambda^{-n/2}$, must be below $T_K$. Take $n$ odd: with $n$ even the
  ground state has an odd number of electrons, so it is degenerate and
  not a singlet, and one member of it looks unscreened.
- `Lambda`, `D`, `dos`: the discretization, the half bandwidth and the
  shape of the density of states, flat if not given; how to choose them
  is on [The Wilson chain](wilson-chains.md#the-wilson-chain).
- `maxm`: 100 or more. Too small a `maxm` gives a state that breaks spin
  symmetry, which looks like an unscreened moment:
  $M_{\text{env}} \neq -M_{\text{imp}}$ and unequal Schmidt coefficients
  in zero field. Check against a larger `maxm`.
- `mode="ED"`: the diagnostics are expectation values, so ED gives the
  exact values on a short chain.
- `imp=`, `bath=` (in `get_kondo_screening`): the impurity and the bath
  sites, so the call works on any spinful chain. On a
  `Mixed_Spin_Fermion_Chain` the impurity can be a local moment, a spin site
  of any $S$, and by default every one of them. A fully screened spin has
  $2S+1$ equal Schmidt coefficients. `get_kondo_cloud` takes such a spin too.
- `T=` (in both): the thermal averages at the temperature $T$. In zero field
  $M_{\text{env}} + M_{\text{imp}}$ is then the moment that stays
  unscreened, and it grows from 0 toward $M_{\text{imp}}$ when $T$ passes $T_K$.

See `examples/kondo/kondo_screening_field`.

### Two levels

With two levels, `ed` and `tD` are lists of two. Each level couples to its
own Wilson chain, and $U$ acts between all four spin-orbitals, so at
$\epsilon_d=-U/2$ the impurity holds one electron. Then `M_imp` and
`M_n` are given per level, `M_env[l][k]` is the screening of level `l` by
chain `k`, and there are four Schmidt coefficients. Equal couplings give
an SU(4) Kondo singlet, with four values $1/2$. Unequal couplings split
them in two pairs, and the splitting grows with the chain length, toward
the SU(2) singlet of the level with the larger coupling. See
`examples/kondo/kondo_screening_su4`.

## The Kondo cloud along a real-space lead

How far from the impurity does the screening happen? A Wilson chain does
not say it, since its sites are energy shells and not positions. We
follow Holzner, McCulloch, Schollwöck, von Delft and Heidrich-Meisner,
PRB 80, 205114 (2009), and put the dot at the end of a plain
tight-binding lead of $L-1$ sites, $L$ sites in total:

$$
H = \epsilon_d \sum_\sigma n_{d\sigma} + B S^z_d + U n_{d\uparrow} n_{d\downarrow}
  - t \sum_{i\sigma} \left(c^\dagger_{i\sigma} c_{i+1\sigma} + \text{h.c.}\right)
  - \sqrt{2}\, t' \sum_\sigma \left(c^\dagger_{1\sigma} d_\sigma + \text{h.c.}\right),
\qquad \Gamma = 2t'^2/t .
$$

The cloud is read from the integrated spin correlation

$$
\Sigma(x) = 1 + \sum_{i=1}^{x}
  \frac{\langle \vec S_d \cdot \vec S_i\rangle}{\langle \vec S_d \cdot \vec S_d\rangle},
$$

meaning that $1-\Sigma(x)$ is the part of the impurity spin screened by
the first $x$ lead sites. In a total-spin singlet $\langle \vec S_{\text{tot}}^2\rangle=0$
gives $\sum_i \langle \vec S_d\cdot\vec S_i\rangle = -\langle \vec S_d^2\rangle$,
so $\Sigma(L-1)=0$ exactly, for $L$ even at half filling. The screening
length is the distance where a fraction $a$ of the spin is screened,
$\xi_a(L) = \min\{x : \Sigma(x) \le 1-a\}$, with $a=0.9$ as the reference.
It grows with $L$ and saturates once the lead is longer than the cloud.
The scale to compare with is $\xi_K^0 = \hbar v_F/T_K$, with $v_F=2t$ and

$$
T_K = \sqrt{U\Gamma}\, \exp\left(-\frac{\pi |\epsilon_d| |\epsilon_d+U|}{2U\Gamma}\right).
$$

The paper finds $\xi_{0.9} \approx 6.7\,t/T_K$, that is $3.35\,\xi_K^0$,
for $U/\Gamma \gtrsim 2$:

```python
from dmrgpy import kondocloud
hc1 = kondocloud.anderson_lead(40, ed=-0.5, U=1.0, Gamma=0.5)
hc1.maxm = 80
hc1.nsweeps = 12
hc1.cutoff = 1e-10
r1 = hc1.get_kondo_cloud(a=[0.75, 0.9])
print(r1["Sigma"], r1["xi"], r1["sum_rule"])
print(6.7/kondocloud.kondo_temperature(1.0, 0.5))
```

Here $U/\Gamma=2$ and $T_K=0.32$. We get $\xi_{0.75}=5$ and
$\xi_{0.9}=15$, the same at $L=60$, and $\Sigma(L-1)=4\times10^{-6}$,
the truncation error. $\Sigma(x)$ drops in steps of two sites, the
even-odd effect of a half-filled lead. At $U/\Gamma=3$, $\xi_{0.75}=9$,
so $\xi_{0.75}T_K$ is 1.61 and 1.60: the cloud scales as $1/T_K$, and the
paper's own numbers give 1.8. Here $\xi_{0.9}T_K = 4.8$, below 6.7, since
$U/\Gamma=2$ is at the edge of the Kondo regime, as the paper also sees.

- `L`: the total number of sites, dot included. Take it even: with $L$
  odd the ground state is a doublet.
- `Gamma`, `U`, `ed`: the hybridization, the repulsion and the level, in
  units of the hopping `t` of the lead. The cloud grows as $1/T_K$: on
  leads of 40 to 60 sites $\xi_{0.75}$ saturates up to $U/\Gamma=3$,
  while $\xi_{0.9}$ at $U/\Gamma=3$ and 4 still grows with $L$.
- `half_filling=True`: fixes $N=L$ electrons, needed away from $\epsilon_d=-U/2$.
- `B` and `connected=True`: a field on the dot, and then the connected
  $S^zS^z$ correlation, since $S^z_{\text{tot}}$ is the only conserved
  spin. It also gives $\Sigma(L-1)=0$ in an eigenstate of $S^z_{\text{tot}}$.
- `imp`, `lead`, `a` (in `get_kondo_cloud`): the impurity sites, the
  lead sites ordered by distance, by default those `anderson_lead`
  stores, and the screened fractions of $\xi_a$. With several impurity
  sites the cloud is that of their total spin.
- `T`: the cloud at a temperature. $\Sigma(L-1)$ is then the part of the spin
  that stays unscreened, and it is not 0.
- `maxm`: a metallic lead is entangled at every bond, so it needs a
  large `maxm`. Too small a `maxm` breaks the singlet, and then
  $\Sigma(L-1)$ is not 0; a warning says so.

See `examples/kondo/kondo_cloud_real_space`.
