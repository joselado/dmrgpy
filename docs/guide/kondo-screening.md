# Kondo screening and Wilson chains

On this page an impurity is coupled to a metal written as a Wilson
chain. We measure how its spin is screened, keep the bath modes a
finite chain drops, compute the Kondo resonance by NRG, and choose a
basis of the bath that makes the impurity problem cheap for DMRG.

## Kondo screening on a Wilson chain

We now ask a different question: is the spin of an impurity screened by
the conduction electrons, and by which electrons? We follow the NRG-MPS
method of Stocker and Zilberberg, arXiv:2501.10746. The Anderson impurity

$$
H = \epsilon_d \sum_\sigma n_\sigma + U n_\uparrow n_\downarrow
  + t_D \sum_\sigma \left(d^\dagger_\sigma f_{0\sigma} + \text{h.c.}\right)
  + \sum_{n\sigma} t_n \left(f^\dagger_{n\sigma} f_{n+1\sigma} + \text{h.c.}\right)
$$

is coupled to a Wilson chain: the band on $[-D,D]$ is cut at the energies
$\pm D\Lambda^{-m}$, and the Lanczos tridiagonalization of the levels gives
the hoppings $t_n \sim \Lambda^{-n/2}$. Site $n$ resolves the energy
$D\Lambda^{-n/2}$, so the chain must be long enough to reach below the
Kondo temperature $T_K$. DMRG gives the ground state, and from it we
compute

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
from dmrgpy import wilsonchain
fc = wilsonchain.anderson_chain(13, ed=-0.5, U=1.0, tD=0.3, Lambda=3.0, B=0.0)
fc.maxm = 100
fc.nsweeps = 12
r = fc.get_kondo_screening()
print(r["M_imp"], r["M_env"], r["M_n"], r["schmidt"])
```

The bandwidth is $D=U$ and the density of states is flat and normalized,
so $\Gamma = \pi t_D^2/(2D)$, and here $T_K \approx 0.017\,U$. The result
is $M_{\text{imp}} = 0.83$, $M_{\text{env}} = -0.83$ and Schmidt
coefficients $(0.707, 0.707)$: a Kondo singlet. In zero field
$M_{\text{env}} = -M_{\text{imp}}$ holds exactly for any singlet, so the
information is in $M_{\text{imp}}$, in the profile $M_n$, and in the
response to a field. With `B` the larger Schmidt coefficient goes from
$1/\sqrt2$ to 1 when $B$ passes $T_K$. The field also polarizes the bath,
and $M_n$ is not a connected correlator, so in a strong field
$M_{\text{env}}$ turns positive.

With two levels, `ed` and `tD` are lists of two. Each level couples to its
own Wilson chain, and $U$ acts between all four spin-orbitals, so at
$\epsilon_d=-U/2$ the impurity holds one electron. Then `M_imp` and
`M_n` are given per level, `M_env[l][k]` is the screening of level `l` by
chain `k`, and there are four Schmidt coefficients. Equal couplings give
an SU(4) Kondo singlet, with four values $1/2$. Unequal couplings split
them in two pairs, and the splitting grows with the chain length, toward
the SU(2) singlet of the level with the larger coupling.

With `basis="gaussian"` the chain is written in the Gaussian basis of
[A basis for impurity models](#a-basis-for-impurity-models):
each Wilson chain is rotated by the circuit of the ground state without
$U$, and the impurity is not. That reference has the impurity level
`reference_level`, by default $\epsilon_d + U(2L-1)/2$ for $L$ levels, the
Hartree level of a half-filled impurity, which is the Fermi level at
particle-hole symmetry. Any level gives the same spectrum, and it only
decides how weakly entangled the ground state is. Away from particle-hole
symmetry, and for two levels, the best reference is not settled.
`get_kondo_screening` and `get_kondo_cloud` measure the original Wilson
sites through the rotation, so their numbers are those of the site basis.

### The Kondo cloud along a real-space lead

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
so $\Sigma(L-1)=0$ exactly. This needs $L$ even at half filling; with $L$
odd the ground state is a doublet. The screening length is the distance
where a fraction $a$ of the spin is screened,
$\xi_a(L) = \min\{x : \Sigma(x) \le 1-a\}$, with $a=0.9$ as the reference.
It grows with $L$ and saturates once the lead is longer than the cloud.
The scale to compare with is $\xi_K^0 = \hbar v_F/T_K$, with $v_F=2t$ and

$$
T_K = \sqrt{U\Gamma}\, \exp\left(-\frac{\pi |\epsilon_d| |\epsilon_d+U|}{2U\Gamma}\right).
$$

The paper finds $\xi_{0.9} \approx 6.7\,t/T_K$ for $U/\Gamma \gtrsim 2$.

```python
from dmrgpy import kondocloud
fc = kondocloud.anderson_lead(40, ed=-0.5, U=1.0, Gamma=0.5)
fc.maxm = 80
fc.nsweeps = 12
fc.cutoff = 1e-10
r = fc.get_kondo_cloud(a=[0.75, 0.9])
print(r["Sigma"], r["xi"], r["sum_rule"])
print(6.7/kondocloud.kondo_temperature(1.0, 0.5))
```

Here $U/\Gamma=2$ and $T_K=0.32$. The result is $\xi_{0.75}=5$ and
$\xi_{0.9}=15$, the same at $L=60$, and $\Sigma(L-1)=4\times10^{-6}$, the
truncation error. $\Sigma(x)$ drops in steps of two sites: the odd sites
screen and the even sites add almost nothing, the even-odd effect of a
half-filled lead, so $\xi_a$ comes out odd. At $U/\Gamma=3$ we get
$\xi_{0.75}=9$, again the same at $L=40$ and $60$, so $\xi_{0.75}T_K$ is
1.61 and 1.60 for the two couplings, meaning that the cloud scales as
$1/T_K$. The paper's own numbers give 1.8. For $\xi_{0.9}$ at
$U/\Gamma=2$ we get $4.8/T_K$; $U/\Gamma=2$ is at the edge of the Kondo
regime, where the paper also sees deviations from $6.7/T_K$. At
$U/\Gamma=3$ and 4, $\xi_{0.9}$ still grows from $L=40$ to $L=60$: the
cloud does not fit in the lead yet.

- `L`: the total number of sites, dot included. Take it even.
- `Gamma`, `U`, `ed`: the hybridization, the repulsion and the level, in
  units of `t`. The cloud grows as $1/T_K$, so it fits only for small
  $U/\Gamma$: on leads of 40 to 60 sites $\xi_{0.75}$ saturates up to
  $U/\Gamma=3$.
- `half_filling=True`: fixes $N=L$ electrons, as the paper does. It is
  needed away from $\epsilon_d=-U/2$, where particle-hole symmetry no
  longer fixes the filling. On `itensor_version="python"` this sector
  converged here for leads up to 30 sites, not at 40.
- `B` and `connected=True`: a field on the dot. Then $S^z_{\text{tot}}$
  is the only conserved spin, and we use the connected form
  $(\langle S^z_d S^z_i\rangle - \langle S^z_d\rangle\langle S^z_i\rangle)/
  (\langle S^z_d S^z_d\rangle - \langle S^z_d\rangle^2)$. In an
  eigenstate of $S^z_{\text{tot}}$ it also closes, $\Sigma(L-1)=0$, and a
  warning says when it does not.
  `r["mu"]` is the moment $\langle (S^z_d)^2\rangle - \langle S^z_d\rangle^2$.
- `imp`: the impurity sites. By default all the sites of `fc.impurity`
  on a chain with one channel, so for `ysr.kondo_chain` with $S>1/2$ the
  cloud is that of the total impurity spin.
- `maxm`: a metallic lead is entangled at every bond, so it needs a
  large bond dimension. At $L=40$, `maxm=64` gave $\xi_{0.9}=14$ and
  `maxm=80` and 100 gave 15. A too small bond dimension also breaks the
  singlet, and then $\Sigma(L-1)$ is not 0; a warning says so above
  `sum_rule_tol`.

The scaling collapses of the paper, $\Sigma$ against $x/\xi_K$ and
$\xi_a(L)/\xi_a$ against $L/\xi_a$, are fits on these numbers. See
`examples/kondo/kondo_cloud_real_space`.

### The Wilson chain keywords

- `n`: the number of Wilson chain sites per level. It sets the lowest
  energy, $D\Lambda^{-n/2}$, which must be below $T_K$. Take $n$ odd: with
  $n$ even the ground state has an odd number of electrons, so it is
  degenerate and not a singlet, and one member of it looks unscreened.
- `Lambda`: the discretization. A larger value reaches low energies with
  fewer sites, at the price of a coarser band.
- `B`: a field $B S^z$ on the impurity, and a rigid shift $\pm B$ of the
  bath bands.
- `dos`: a function giving the shape of the density of states, flat if
  not given.
- `maxm`: the Wilson chain ground state needs a bond dimension of 100 or
  more. Too small a `maxm` gives a state that breaks spin symmetry, which
  looks like an unscreened moment: $M_{\text{env}} \neq -M_{\text{imp}}$
  and unequal Schmidt coefficients in zero field. Check against a larger
  `maxm`.
- `basis`: `"site"` (default) or `"gaussian"`, the Wilson chains rotated
  by the circuit of the ground state without $U$. On a Wilson chain the
  gain is small: about a factor 2 in `maxm` at $\Lambda=2$, and none at
  $\Lambda=4$ on 21 sites, with an MPO several times larger. The site
  basis stays the better choice there; the Gaussian basis pays off on a
  uniform bath (see [A basis for impurity models](#a-basis-for-impurity-models)).
- `reference_level`: the impurity level of that reference, one number or
  one per level; only with `basis="gaussian"`.

The diagnostics are expectation values, so `mode="ED"` gives the exact
values on a short chain, and `get_kondo_screening(imp=..., bath=...)`
works on any spinful chain. See `examples/kondo/kondo_screening_field` and
`examples/kondo/kondo_screening_su4`.

## Open Wilson chains

We now see how to keep the bath modes that a Wilson chain drops. We follow
Bruognolo et al., arXiv:1611.05291. A chain of $N$ sites stands for the
bath at the temperature $T \sim \Lambda^{-N}$, and the modes below that
scale are missing. They do not only broaden the levels, they also shift
them, because the bath correlator at zero frequency,

$$
\mathrm{Re}\, G_{\text{bath}}(0) = -\int d\omega \, \frac{A(\omega)}{\omega},
$$

is not zero when the spectrum $A(\omega)$ is not symmetric. For a bosonic
bath it is never symmetric. A chain that misses part of this shift gives a
renormalized impurity energy that depends on $N$, so on $T$. This is what
is called the mass-flow problem.

The open Wilson chain is a continued fraction of the bath correlator. At
site $k$ the self-energy is split by energy: the part inside the window
$\Lambda^{-(k+1)}$ times the band becomes site $k+1$, the rest stays as
the own bath $F_k$ of site $k$, with the coupling $t^F_k$. The chain with
all these baths is exact. The renormalized chain keeps only the static
part of the baths it drops, as onsite shifts,

$$
\tilde\epsilon_k = \epsilon_k + \delta\epsilon^F_k
  + \delta_{k,N-1}\,\delta\epsilon^S_{N-1}, \qquad
\delta\epsilon^X_k = \mathrm{Re}\,\Sigma^X_k(0).
$$

Chain C0 has no shifts, C1 the fast shifts only, C2 also the slow shift of
the last site. C2 gives $\mathrm{Re}\, G_{\text{bath}}(0)$ exactly at any
length, meaning that a static quantity does not drift with $N$.

```python
from dmrgpy import wilsonchain
owc = wilsonchain.open_wilson_chain(20, Lambda=2.0, band=(0.0, 1.0),
                                    dos=lambda e: e**0.4)
for kind in ["C0", "C1", "C2"]:
    eps, t = owc.renormalized(10, kind=kind)
    print(kind, wilsonchain.chain_green(eps, t).real)

bc = wilsonchain.spin_boson_chain(6, alpha=0.1, s=0.4, Delta=0.1, eps=0.01,
                                  kind="C2", maxnb=8)
bc.maxm = 40
bc.nsweeps = 20
print(bc.vev(bc.x_imp).real)
```

For the sub-Ohmic bath $A \propto \omega^{0.4}$ the exact value is
$-(s+1)/s = -3.5$. On 10 sites C0 gives $-2.44$, C1 gives $-3.42$, and C2
gives $-3.5$ to 1e-15. The arrays `owc.eps`, `owc.tS`, `owc.tF`, `owc.dF`
and `owc.dS` are the chain, and `owc.bath_spectrum(k, omega, eta)` is the
spectrum $\Gamma^F_k(\omega)$ of the own bath of site $k$.

The second part is the spin-boson model,
$H = -\frac{\Delta}{2}\sigma_x + \frac12\sigma_z\left(\epsilon + t_{\text{imp}}(b+b^\dagger)\right) + H_{\text{bath}}$,
with $\Gamma(\omega) = 2\alpha\,\omega_c^{1-s}\omega^s$, on a C2 chain of 6
bosonic sites. The spin is site 0, a two-level site, and `bc.x_imp` is
$\sigma_z$. Here $\langle\sigma_z\rangle = -0.90$ already at
$\epsilon = 0.01$, a strong response of the spin to the bias. Its response to the bias, $\chi = d\langle\sigma_z\rangle/d\epsilon$
on a chain of length $N$, is the susceptibility at $T \sim \Lambda^{-N}$,
as in the paper. `oscillator_chain` builds the dissipative harmonic
oscillator in the same way. That model is quadratic, so its
susceptibility $1/(\Omega - 2\alpha/s)$ is known exactly. The standard
Wilson chain at $\Lambda=2$, $\alpha=0.1$, $s=0.4$, $\Omega=1$ gives 1.67 on
4 sites and 1.93 on 40 sites instead of 2, while C2 gives 2 at every
length, and DMRG on C2 agrees with it to 1e-5.

- `n`: the number of chain sites. Site $k$ has the energy
  $\Lambda^{-k}$ times the band, on a bosonic and on a fermionic bath.
- `Lambda`: the factor by which the slow window shrinks per site.
- `band`, `dos`: the support and the shape of the bath spectrum. A
  bosonic bath has `band=(0, wc)`.
- `kind`: `"C0"`, `"C1"` or `"C2"`. Use C2 to remove the mass flow.
  `anderson_chain(..., kind="C2")` and `boson_bath_chain` take it too,
  and `"standard"` is the Wilson chain of the section above. In
  `anderson_chain` the factor per site is $\Lambda^{1/2}$, so `n` and
  `Lambda` mean the same there for every kind.
- `nsub`: levels per factor $\Lambda$ in the fine discretization of the
  bath. The chain coefficients converge as $1/\texttt{nsub}$, about 1% at
  the default 8. The static identities hold at any value.
- `maxnb`: bosons per chain site. The C2 shift lowers the energy of the
  last site, so that site needs more bosons near a critical point.

What we neglect is the dynamics of the dropped baths: only their static
shift is kept, so the chain has no dissipation. For a fermionic band with
a finite density of states at the Fermi level the self-energies have an
imaginary part at $\omega=0$, and then C2 is an approximation, not an
identity. For a symmetric band all the shifts vanish, and C0, C1 and C2
are the same chain. The finite-temperature NRG averages of the paper are
not used: as in its variational MPS results, the temperature is the length
of the chain. See `examples/kondo/open_wilson_chain_mass_flow`.

## The Kondo resonance by NRG

TASK resolves the spectrum of a Wilson chain only down to about a third
of the Kondo temperature, because one Krylov space has to converge at
every energy at once. The numerical renormalization group (NRG) resolves
one energy scale per Wilson site instead: it adds one site, diagonalizes,
keeps the lowest states and repeats. With the discarded states of every
site and the full density matrix, the spectrum keeps its sum rule and is
valid at any temperature. The quantity is the same $A(\omega)$ as in
[A magnetic atom on a superconductor](superconductors.md#a-magnetic-atom-on-a-superconductor),
for a spin or a chain of spins on a normal metal (`ysr.kondo_chain` or
`ysr.spin_chain_on_metal`). For one spin, the T-matrix
$t(\omega)=\pi^2\rho J^2 A(\omega)/2$ reaches the unitary value 1 at
$\omega=0$ and $T=0$, which is the height of the Kondo resonance in STM.
This route is experimental: check it with the sum rule and with
`submode="TASK"` above the Kondo temperature.

```python
import numpy as np
from dmrgpy import ysr
J = 0.4*ysr.lambda_factor(4.0) # rho J = 0.2 in the continuum
fc = ysr.kondo_chain(40, J=J, Lambda=4.0, itensor_version="python")
es = np.array([0.0, 1e-4, 1e-2])
(e, didv) = ysr.get_stm_spectrum(fc, es, submode="NRG", head="exact", nz=4)
t = np.pi**2*0.5*0.4**2*didv*fc.dos_factor/2 # the T-matrix
print(t) # 1.001, 0.999 and 0.596; Wilson's T_K is 3.5e-3
(e, didv) = ysr.get_stm_spectrum(fc, es, submode="NRG", head="exact", nz=4,
                                 T=3.5e-3) # at T = T_K, t(0) = 0.719
```

There are two ways to start the iteration. With `head="exact"` the spins
and the first Wilson site are diagonalized exactly, which works up to
seven spins: above the bandwidth of the spins every spin state is a
low-energy state, and the number of states to keep grows with the number
of spins. With `head="dmrg"` DMRG solves the spins and the Wilson sites of
`fc` (the head, a short chain of about 12 Wilson sites), and the NRG goes
on from the bond basis of that state a few sites before its end (the
tail). The tail gives the spectrum below the
energy of that site, and TASK on the head gives it above. On three spins
the two ways agree, and on seven spins the tail agrees with the exact
route to about 2% of the peak. Beyond that there is no exact reference,
so raise `m` and
`fc.maxm` until the spectrum stops changing: on seven to ten spins the
bond basis at the hand-over needed 300 to 400 states (`m=5` or 6,
`fc.maxm=512`).

```python
fc = ysr.spin_chain_on_metal(3, 12, Js=0.01, JK=0.3*ysr.lambda_factor(4.0),
                             Lambda=4.0, itensor_version=3) # metal under the end spin
fc.maxm, fc.nsweeps = 160, 30
es = np.logspace(-8, 0, 50)
(e, a1) = ysr.get_stm_spectrum(fc, es, submode="NRG", head="exact", keep=1600)
(e, a2) = ysr.get_stm_spectrum(fc, es, submode="NRG", head="dmrg", keep=1600,
                               m=4, nkry=30)
print(np.max(np.abs(a2/a1 - 1)[es < 1e-3])) # 4e-4 below the hand-over
```

Keeping only the lowest states of the bare spin chain as the impurity is
not a controlled shortcut. The states that are cut take part in the Kondo flow
between the band edge and the spin exchange: for three spins at
$J_s=10^{-3}D$ the lowest doublet alone gives a resonance 42 times
narrower than all eight states.

- `head`: `"exact"` (the first shell diagonalized, up to seven
  spins) or `"dmrg"` (the bond basis of a DMRG state of `fc`, solved with
  `fc.maxm` and `fc.nsweeps`; `fc` is the head and should be short).
- `nz`: the number of twisted meshes averaged. One mesh at
  $\Lambda=4$ is a comb of lines; 4 meshes give a smooth curve.
- `keep`: the states kept per Wilson site, 800 by default, enough up to
  four spins. Five and six spins need 1600, seven spins 3200.
- `T`: the temperature. At $T>0$ the result is $dI/dV$ with the Fermi
  function of a normal tip at the same temperature; `tip_fermi=False`
  gives $A(\omega)$ itself.
- `m`: with `head="dmrg"`, the tail starts `m` Wilson sites before the
  end of the head. The bond basis there needs about 150 states on three
  spins (`m=4`, `fc.maxm` of at least 160) and 300 to 400 on seven to ten.
  The temperature has to be far below the energy of that site, since TASK
  is a $T=0$ method.
- `symmetric`: with `head="dmrg"`, `"auto"` (the default) hands over the
  bond basis of the state and of its image under the flip of all spins,
  which keeps the tail symmetric under that flip. A head with an odd
  number of electrons is one member of a doublet, and a truncated head
  with an even number is not exactly flip symmetric either. `False` uses
  the bond basis of the state alone, a few percent off when the metal
  does not screen the moment. It is taken also in a magnetic field,
  where it keeps both members of a multiplet the field splits less than
  the tail resolves.
- `su2`: a head of spin $S \geq 1$ is one member of a multiplet, and a
  truncated head splits that multiplet like an anisotropy. `"auto"` (the
  default) also hands over the bond basis of the other members on its
  side of $S^z$, so the multiplet stays degenerate; `False` leaves them
  out.
- `nkry`: the Krylov blocks of TASK on the head, which gives the
  spectrum above that energy. The default 90 gives it to about 1% on
  three spins; 30 is about three times faster and about 11% off there.
  A warning names `nkry` when the curve TASK gives has not stopped
  changing at `nkry` blocks.
- `join`: how the tail and TASK meet. `"fade"` (the default) mixes the
  two over a factor $\Lambda$ on each side of the energy of the hand-over;
  `"cut"` switches at that energy, which leaves an error of a few percent
  there. The fade needs a converged TASK: at `nkry=30` it is no better
  than the cut around that energy.
- `b`, `omega0`: the log-Gaussian broadening, as in `zaverage`.

The examples are `examples/kondo/kondo_resonance_nrg` and
`examples/kondo/spin_chain_nrg_head_tail`.

## A cluster of orbitals by NRG

We now replace the spin by a small cluster of interacting orbitals. Its
charge
fluctuates, so a Kondo exchange is not enough: the metal hybridizes
with one orbital of the cluster, or with a real combination of its
orbitals,

$$
H = H_c - \mu N_c + t_D \sum_s \left(d^\dagger_s f_{0s} + \mathrm{h.c.}\right) + H_{\rm Wilson},
\qquad d_s = \sum_i v_i\, a_{is},
\qquad \Gamma = \frac{\pi t_D^2}{2D},
$$

with $H_c$ the cluster with any interaction, $\mu$ the Fermi level of
the metal in the energies of the cluster, and $\Gamma$ the half width of
a free level on $d$. The quantity is the spectral function of an orbital
$u$ of the cluster,

$$
A_u(\omega)=\sum_{ab}(p_a+p_b)\,\lvert\langle a|a^\dagger_{u\uparrow}|b\rangle\rvert^2\,\delta(\omega-E_a+E_b),
$$

and a normal tip above that orbital measures
$dI/dV(V)\propto 2\int d\omega\, A_u(\omega)\,[-f'(\omega-V)]$, the 2 being
the sum over spin. A doublet cluster shows a Kondo peak at zero bias, and
a singlet a gap. Both routes below are experimental.

The first route diagonalizes the whole cluster and takes all its
eigenstates as the first NRG shell. The cluster comes as matrices in a
Fock basis:

```python
import numpy as np
from dmrgpy import nrgspectral
U, t12 = 1.0, 0.1 # a half-filled Hubbard dimer
Z, a = np.diag([1.0, -1.0]), np.array([[0.0, 1.0], [0.0, 0.0]])
c = [] # c[2i] is orbital i with spin up, c[2i+1] with spin down
for j in range(4):
    m = np.ones((1, 1))
    for o in [Z]*j + [a] + [np.eye(2)]*(3 - j):
        m = np.kron(m, o)
    c.append(m)
cup, cdn = c[0::2], c[1::2]
H = sum(U*(cu.T @ cu) @ (cd.T @ cd) - 0.5*U*(cu.T @ cu + cd.T @ cd)
        for cu, cd in zip(cup, cdn))
H = H + t12*sum(x[0].T @ x[1] + x[1].T @ x[0] for x in (cup, cdn))
E, F, ops = nrgspectral.dense_cluster_blocks(H, cup, cdn, v=0,
                                             tips={"end": 0, "far": 1})
start = nrgspectral.fermion_impurity_shell(E, F, ops, mu=0.0)
es = np.linspace(-0.3, 0.3, 121)
es, didv, info = nrgspectral.impurity_didv(es, start, 0.05, 1e-3, nz=2,
                                           b=0.6, keep=400)
# didv["end_up"] and didv["far_up"]: dI/dV above each orbital
```

The cluster has to fit in memory with all its eigenstates, and the first
cut by `keep` is where the NRG is least accurate, since the cluster
scales and the first Wilson hoppings are not yet separated. The second
route avoids both. The cluster and the first Wilson sites are solved by
DMRG, and the NRG goes on from the bond basis of that state at a Wilson
site near the start of the chain. Below the energy of that site the
spectrum comes from the NRG, and above it from TASK on the DMRG state,
as in [The Kondo resonance by NRG](#the-kondo-resonance-by-nrg). Here the
cluster comes as a function that writes its Hamiltonian on the chain,
with orbital `i` on site `pos[i]`:

```python
from dmrgpy import nrgclustermps
def hcluster(fc, pos): # the same dimer
    h = 0
    for p in pos:
        h = h + U*fc.Nup[p]*fc.Ndn[p] - 0.5*U*(fc.Nup[p] + fc.Ndn[p])
    for x, y in ((pos[0], pos[1]), (pos[1], pos[0])):
        h = h + t12*(fc.Cdagup[x]*fc.Cup[y] + fc.Cdagdn[x]*fc.Cdn[y])
    return h
es, didv2 = nrgclustermps.cluster_didv(es, hcluster, [1.0, 0.0], 0.05,
                                       {"end": 0}, 1e-3, nz=2, keep=400,
                                       nh=6, maxm=48)
print(np.max(np.abs(didv2["end_up"] - didv["end_up"])))
```

The cluster can also be a chain of its own, one site per spinful orbital
(`Spinful_Fermionic_Chain_Native`), with its Hamiltonian set. This is
the natural form for a Hubbard chain written with the usual operators of
the chain:

```python
from dmrgpy import fermionchain
fcl = fermionchain.Spinful_Fermionic_Chain_Native(2)
fcl.set_hamiltonian(hcluster(fcl, [0, 1]))
es, didv3 = nrgclustermps.cluster_didv(es, fcl, [1.0, 0.0], 0.05,
                                       {"end": 0}, 1e-3, nz=2, keep=400,
                                       nh=6, maxm=48)
```

The two curves differ by the bond dimension of the DMRG state and by the
first cut, so they agree only as far as both are converged in `keep`
and `maxm`. The second route runs on
`itensor_version=3` and `"python"`, and the cluster Hamiltonian must be
real.

- `v`: the orbital that hybridizes, an index or real weights, one per
  orbital. In `cluster_didv` it is always a list of weights.
- `tips`: `{name: orbital}`, the orbitals under the tip; the curves come
  back as `name + "_up"`.
- `mu`: the Fermi level of the metal in the energies of the cluster.
- `keep`: the states kept per Wilson site. Raise it until the curve
  stops changing.
- `nz`, `b`: the number of twisted meshes and the log-Gaussian width;
  `nz*b` of about 1 or more gives a smooth average.
- `T`: the temperature of the tip and of the metal.
- `keep0` (first route): the states of the cluster kept in the first
  shell, all of them by default. A number cuts the cluster there, which
  is cheaper for a large cluster but drops its high states.
- `maxm` (second route): the bond dimension of the DMRG state. Raise it
  until the curve stops changing.
- `starts` (second route): the number of DMRG solves of each charge
  sector, each from a new random start (2 by default). The lowest one is
  kept. Raise it when a warning says that the solves of a sector differ.
- `sector` (second route): fixes the sector of the DMRG state, an
  integer $N_f$ or a pair $(N_f, 2S_z)$ with $2S_z \ge 0$, counted over
  the cluster and its `nh` Wilson sites. By default each twist takes its own lowest sector.
  Give it when two twists land in different sectors.
- `k0`, `nh` (second route): the Wilson site where the NRG takes over
  (2 by default) and the Wilson sites in the DMRG state (14). A later
  `k0` needs a larger `maxm`.
- `info=True` (second route): also returns the checks of convergence.
  The curve of each twist at zero bias should agree; when it does not,
  a warning says whether to raise `keep` and `maxm` or `nz`.
- `device="torch"` (both routes): runs the NRG part on a CUDA card. It
  needs PyTorch with CUDA (`pip install dmrgpy[gpu]`), and without a
  card it runs on the CPU with a warning.
- `nrgclustermps.didv_from_twists(es, results, T, b=)` (second route):
  the average of `cluster_didv` from a list of `cluster_poles` results,
  one per twist `z = k/nz`. For a large cluster each twist takes hours,
  so the twists can run as separate jobs and be averaged afterwards.

## A basis for impurity models

We now see how to choose the single-particle basis of an impurity model,
so that its ground state needs a small bond dimension. In the site basis
the bath is a Fermi sea, whose entanglement grows with the length of the
bath, so DMRG of an Anderson impurity on a long bath needs a large `maxm`
even though the correlations sit near the impurity. The way we do this
is by rotating the bath with the circuit that writes the ground state
without the interaction, the resonant level model, as an MPS (see
[Free-fermion states](starting-states.md#free-fermion-states)). The new orbitals are
$f^\dagger_r=\sum_iV_{ri}c^\dagger_i$, with $V$ the product of the
rotations of the circuit (Wu et al., arXiv:2212.09798). In these
orbitals the resonant level model is a product state, except for the
impurity and one partner orbital, and the interacting ground state is
close to it. The rotations that touch the impurity are dropped, so $V$
leaves the impurity as it is and $U$ stays local, and the circuit runs
from the far end of the bath toward the impurity, so the orbitals that
stay entangled end next to it:

```python
import numpy as np
from dmrgpy import fermionchain
n = 32                                      # the impurity (orbital 0) and 31 bath sites
fc = fermionchain.Spinful_Fermionic_Chain(n)
fc.maxm = 16
h = np.zeros((n,n))
for i in range(n-1): h[i,i+1] = h[i+1,i] = -1.0          # hopping, and V=t=1 to the impurity
H = sum(h[i,j]*(fc.Cdagup[i]*fc.Cup[j] + fc.Cdagdn[i]*fc.Cdn[j])
        for i in range(n) for j in range(n) if h[i,j] != 0)
H = H + 4.0*(fc.Nup[0]-0.5)*(fc.Ndn[0]-0.5)               # U=4 on the impurity
basis = fc.get_gaussian_basis(h=h, nf=n, fixed=[0])       # circuit of the U=0 state
fc.set_gaussian_basis(basis, H)             # sets the rotated H, keeps the basis
e0 = fc.gs_energy()
d = fc.vev(fc.Nup[0]*fc.Ndn[0])             # the impurity is not rotated
n5 = fc.vev(basis.rotate(fc.Ntot[5]))       # site 5 of the original bath
```

The rotation is exact: the rotated Hamiltonian has the spectrum of the
original one whatever the reference, and the reference only decides how
weakly entangled the ground state is. On this chain `maxm=16` gives the
energy to 1e-4 in the rotated basis, while the site basis is still 5e-3
off at `maxm=64`. The price is a larger MPO, since a hopping of the bath
becomes a sum over all pairs of rotated orbitals: its bond dimension is
34 instead of 6 here, and it grows roughly as the logarithm of the
length of the bath. On a Wilson chain ($\Lambda=2$, $U=0.5$, 32
orbitals) the gain we measured is smaller, about a factor 2 in `maxm` at
equal accuracy. An operator on the impurity is measured as it is, and an
operator of the original bath goes through `basis.rotate`. The chain
keeps the basis as `fc.gaussian_basis` and the Hamiltonian of the
original orbitals as `fc.site_hamiltonian`, so `get_kondo_screening` and
`get_kondo_cloud` measure the original bath through the rotation and give
the numbers of the site basis; a later `set_hamiltonian` drops both. `basis.occupations`
are the occupations of the rotated orbitals in the reference: the ones
far from 0 and 1 carry the entanglement. On a Wilson chain,
`wilsonchain.anderson_chain(..., basis="gaussian")` does all of this (see
[Kondo screening](#kondo-screening-on-a-wilson-chain)). The keywords are:

- `h=`, `nf=`: the reference, the Slater determinant of `nf` fermions of
  `h`. Any `h` gives an exact rotation; it only decides how weakly
  entangled the ground state is in the new basis. For the particle-hole
  symmetric impurity, with $U$ written as
  $U(n_\uparrow-\frac12)(n_\downarrow-\frac12)$, we take the hopping
  matrix at $\epsilon_d=0$, the resonant level model. On a spinful chain
  an $n\times n$ matrix is used for both spins.
- `cm=`: a correlation matrix $\langle c^\dagger_ic_j\rangle$ instead,
  for instance that of an interacting state. It does not need to be pure.
- `fixed=`: the orbitals that are not rotated (modes on a spinless
  chain). A term with more than two fermion operators must act on them
  only, and `rotate` raises otherwise. Every bath must lie outside the
  fixed orbitals, at one end of the chain or at both.
- `eigval_cutoff` (default 1e-8), `maxblocksize` (default: no limit): as
  for `get_gaussian_state`. A small `maxblocksize` gives a smaller MPO
  and a reference that is less disentangled; at `maxblocksize=4` the
  entanglement in the rotated basis grows again with the bath.

Can the interacting state give a better basis than the state without
$U$? Its correlation matrix $\langle c^\dagger_ic_j\rangle$ is diagonal
in the natural orbitals, and `natural_basis()` builds the circuit of it,
with the same fixed orbitals. It measures the matrix on the ground state
of the chain, takes it back to the original orbitals, and gives a basis of
the original orbitals, so it rotates the original Hamiltonian:

```python
fc.set_gaussian_basis(fc.gaussian_basis.natural_basis())   # H kept by the chain
e1 = fc.gs_energy()
```

The interacting state is not Gaussian, so a few natural orbitals keep
occupations far from 0 and 1, and the circuit leaves them next to the
impurity. On the chain above, with the state at `maxm=32` as the source,
the error at `maxm=8` goes from 5e-3 to 8e-4, with an MPO of 26 instead
of 34, while at `maxm=32` the two bases are within a factor 2. On a
Wilson chain the gain at `maxm=8` and 16 is a factor 1.4 to 4.5. A second
step from the new state gives nothing more. `natural_basis` takes
`eigval_cutoff` (default 1e-5): the 1e-8 of a pure state gives a larger
MPO, a better basis on the uniform bath and a worse one on a Wilson chain.

The example `examples/kondo/gaussian_basis_anderson` compares the
ground-state energy against `maxm` in the two bases, and
`examples/kondo/gaussian_basis_natural_orbitals` the circuit of the state
without $U$ against the natural orbitals.
