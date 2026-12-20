# The Kondo resonance by NRG

On this page we compute the Kondo temperature $T_K$, the Kondo
resonance below it and at any temperature, and the spectrum of the
screened spin, for a spin, a chain of spins,
an Anderson level or a cluster of orbitals on a normal metal. We use the
numerical renormalization group (NRG) on the Wilson chains of
[Spins on a metal](spin-chains-metal.md). One spin 1/2 on its Wilson
chain is built with:

```python
import numpy as np
from dmrgpy import nrgthermo, ysr
A = ysr.lambda_factor(4.0) # A_Lambda of the default mesh
hc = ysr.kondo_chain(40, J=0.4*A, Lambda=4.0) # rho J = 0.2 in the continuum
```

Here $\rho = 1/(2D)$ is the density of states per spin of the flat band
of half width $D=1$, $J=0.4$ the coupling in the continuum, and
$A_\Lambda$ (`lambda_factor`) the factor by which the default mesh lowers
the density of states, so $JA_\Lambda$ on the chain stands for $J$.

## The Kondo temperature

The Kondo temperature is the scale below which the spin is screened. At
finite $\rho J$ two susceptibilities give two different numbers. The local susceptibility is
the response of the impurity spin to a field on the impurity alone,
$\chi_{\text{loc}} = -d\langle S^z_{\text{imp}}\rangle/dB$. Wilson's
impurity susceptibility is the response of the total moment to a uniform
field, with the impurity minus without it,

$$
T\chi_{\text{imp}}(T) = \left[\langle (S^z_{\text{tot}})^2\rangle - \langle S^z_{\text{tot}}\rangle^2\right]_T - (\text{the same for the chain without the impurity}) .
$$

It goes from $1/4$ for a free moment to $wT/(4T_K)$ for a screened one,
with $w = 0.4128$, and both definitions use $T_K = w/(4\chi(0))$. Note
that $\chi_{\text{imp}}$ cannot be read from a ground state:
$S^z_{\text{tot}}$ commutes with $H$, so a uniform field moves every
level linearly. So we compute it with the NRG: `nrgthermo.kondo_nrg`
builds the Wilson chain of `kondo_chain` with the same keywords and
diagonalizes it site by site in blocks of charge and $S^z$, keeping the
lowest states. Site $N$ gives the temperature $T_N = \omega_N/\bar\beta$,
with $\omega_N$ the last hopping and $\bar\beta$ of order 1.

```python
r = nrgthermo.kondo_nrg(40, J=0.2*A, Lambda=4.0, keep=400) # rho J = 0.1, weaker than hc
print(nrgthermo.kondo_temperature(r)["T_K"])
print(nrgthermo.kondo_temperature(r, definition="crossing")["T_K"])
rb = nrgthermo.kondo_nrg(40, J=0.2*A, Lambda=4.0, keep=400, B=1.2e-6)
print(nrgthermo.kondo_temperature(rb, definition="local")["T_K"])
```

At $\rho J = 0.1$ this gives $T_K = 1.339\times10^{-5}$ from the slope of
$T\chi_{\text{imp}}$, $1.494\times10^{-5}$ from the crossing
$T\chi_{\text{imp}} = 0.0701$, and $1.199\times10^{-5}$ from the local
susceptibility, which is the value the DMRG energy in a field gives. The
slope does not depend on $\Lambda$, while the crossing does, so a ratio
to $T_K$ always says which $T_K$ it uses.
`examples/kondo/kondo_temperature_wilson` prints the three values for
two couplings.

- `n`, `Lambda`, `J`, `z`, `mesh`, `D`: the Wilson chain and the
  coupling, as in [One spin on a metal](spin-chains-metal.md#one-spin-on-a-metal).
  The chain must reach about $10^{-3}T_K$. A longer chain does not
  change $T_K$.
- `B`: a field on the impurity only, needed for `definition="local"`.
  Take it well below $T_K$. Use `B=0` for the other two definitions.
- `keep`: the number of states kept per site. 400 is enough at
  $\Lambda = 4$. `kondo_temperature` warns when the run is truncated.
- `definition` (in `kondo_temperature`): `"wilson"` (default),
  `"crossing"` or `"local"`, the three above.

## The Kondo resonance

TASK, the tangent-space Krylov method of
[Choosing a correlator method](correlator-methods.md), resolves the
spectrum of a Wilson chain only down to about a third of the Kondo
temperature. The NRG resolves one energy scale per Wilson site instead:
it adds one site, diagonalizes, keeps the lowest states and repeats.
With the discarded states of every site and the full density matrix
([Anders and Schiller](https://arxiv.org/abs/cond-mat/0604517);
[Weichselbaum and von Delft](https://arxiv.org/abs/cond-mat/0607497)) the spectrum is valid at any temperature, and its
weights add up to $\sum_\sigma\langle\{X_\sigma, X^\dagger_\sigma\}\rangle$,
an expectation value in the state of the chain. The quantity is the
spectral function $A(\omega)$ of the vertex $X$ of
[One spin on a metal](spin-chains-metal.md#one-spin-on-a-metal), for a
spin or a chain of spins on one metal. For one spin, the T-matrix
$t(\omega)=\pi^2\rho J^2 A(\omega)/2$, with $A$ summed over spin and
multiplied by `hc.dos_factor`, reaches the unitary value 1 at $\omega=0$
and $T=0$, the height of the Kondo resonance in STM. This route is
experimental: check it with the sum rule (`return_poles=True`) and with
`submode="TASK"` above the Kondo temperature.

Here the spin and the first Wilson site are the first NRG shell,
diagonalized exactly (`head="exact"`, see [A chain of spins](#a-chain-of-spins)).

```python
es = np.array([0.0, 1e-4, 1e-2])
(e, didv) = ysr.get_stm_spectrum(hc, es, submode="NRG", head="exact", nz=4)
t = np.pi**2*0.5*0.4**2*didv*hc.dos_factor/2 # the T-matrix, rho = 0.5
print(t) # 1.000, 0.999 and 0.603; Wilson's T_K is 3.5e-3
(e, didv) = ysr.get_stm_spectrum(hc, es, submode="NRG", head="exact", nz=4,
                                 T=3.5e-3) # at T = T_K
print(np.pi**2*0.5*0.4**2*didv[0]*hc.dos_factor/2) # 0.720
```

- `nz`: the number of twisted meshes averaged. One mesh at
  $\Lambda=4$ is a comb of lines; 4 meshes give a smooth curve.
- `keep`: the states kept per Wilson site, 800 by default, enough up to
  four spins. Five and six spins need 1600, seven spins 3200.
- `T`: the temperature. At $T>0$ the result is $dI/dV$ with the Fermi
  function of a normal tip at the same temperature; `tip_fermi=False`
  gives $A(\omega)$ itself.
- `b`, `adaptive`: the broadening of the twist average
  ([A smooth continuum](wilson-chains.md#a-smooth-continuum),
  [Sharp lines](wilson-chains.md#sharp-lines)); the DMRG head takes
  adaptive broadening only with `adaptive=True`.

See `examples/kondo/kondo_resonance_nrg`.

### A chain of spins

There are two ways to start the iteration. With `head="exact"` the spins
and the first Wilson site are diagonalized exactly, converged up to seven
spins. With `head="dmrg"`, the default, DMRG solves the spins and the
Wilson sites of the chain (the head), the NRG goes on from the bond basis
of that state a few sites before its end (the tail, from the hand-over),
and TASK on the head gives the spectrum above that energy. On seven spins the two agree to about 2% of
the peak; beyond that, raise `m` and `maxm` until the spectrum stops
changing.

```python
hc1 = ysr.spin_chain_on_metal(3, 12, Js=0.01, JK=0.3*ysr.lambda_factor(4.0),
                              Lambda=4.0) # exchange Js, the end spin on the metal by JK
hc1.maxm, hc1.nsweeps = 160, 30
es = np.logspace(-8, 0, 50)
(e, a1) = ysr.get_stm_spectrum(hc1, es, submode="NRG", head="exact", keep=1600)
(e, a2) = ysr.get_stm_spectrum(hc1, es, submode="NRG", head="dmrg", keep=1600,
                               m=4, nkry=30)
print(np.max(np.abs(a2/a1 - 1)[es < 1e-3])) # 4e-4 below the hand-over
```

- `head`: `"dmrg"` (default; the head is solved with the `maxm` and
  `nsweeps` of the chain, which should be short) or `"exact"`. An
  Anderson level takes `"dmrg"` only.
- `m`: the tail starts `m` Wilson sites before the end of the head.
- `nkry`: the Krylov blocks of TASK on the head, above the hand-over.

See `examples/kondo/spin_chain_nrg_head_tail`.

## The spin spectral function

The screened spin still fluctuates, on the time scale $1/T_K$. Its
spectrum is the imaginary part of the dynamical susceptibility,

$$
\frac{\chi''(\omega)}{\pi}=\sum_{ab}(p_b-p_a)\,\lvert\langle a|S^z|b\rangle\rvert^2\,\delta(\omega-E_a+E_b),
$$

with $|a\rangle$ the eigenstates of the spin and the metal, $E_a$ their
energies, $p_a$ their Boltzmann weights and $S^z$ the spin on the metal.
It is odd in $\omega$, with a peak near $T_K$. For a screened spin, whose
ground state is a singlet, its weights give the local susceptibility,
$\chi_{\text{loc}}=\int d\omega\,\chi''(\omega)/(\pi\omega)$, so the $T_K$
of the local susceptibility comes out of the spectrum with no field. The
NRG computes it with the full density matrix of
[The Kondo resonance](#the-kondo-resonance), with the weights $p_b-p_a$
in place of $p_a+p_b$, since $S^z$ keeps the number of electrons and the
vertex $X$ there does not. This route is experimental.

```python
from dmrgpy import nrgspectral
es = np.logspace(-8, 0, 33)
(es, chi, info) = nrgspectral.spin_spectrum(es, ns=1, n=40, JK=0.2*A, Lambda=4.0)
print(es[np.argmax(chi["zz"])]) # 1.8e-5, the peak of chi'', near T_K
print(0.4128/(4*info["static"]["zz"])) # 1.26e-5, T_K = w/(4 chi_loc)
```

The block averages `nz=8` meshes; with `nz=1` the sum gives
$T_K=1.199\times10^{-5}$, the field derivative of
[The Kondo temperature](#the-kondo-temperature) on that mesh. Below $T_K$
the spin and the metal form a Fermi liquid, so $\chi''$ is linear at low
energy, with $\chi''(\omega)/(\pi\omega)\to2\chi_{\text{loc}}^2$, the
Korringa-Shiba relation, exact for a wide band. With the lift of the
kernel (`b` below) removed, the ratio of the two sides is 0.95 for an
Anderson level of half width $\Gamma=0.05D$ and 0.99 at $0.01D$. A Kondo
spin obeys it only as $\rho J\to0$: the ratio is 0.90 at $\rho J=0.1$.

- `ns`, `Js`, `JK`, `B`: the spins, their exchange, their coupling to
  the metal and a field $B\sum_iS^z_i$, as in [A chain of spins](#a-chain-of-spins).
- `n`, `Lambda`, `nz`, `keep`: the Wilson chain, the meshes and the states
  kept per site, 400 by default, enough for one spin.
- `T`: the temperature. The curve is $\chi''/\pi$ itself, with no tip;
  below about $2T$ its shape is that of the kernel, and `info["static"]`
  is the isothermal susceptibility. At $T=0$ the curve is linear below 30
  times the last hopping, as for a screened spin; read a free spin above.
- `b`: the width of the kernel, 0.3 by default. A kernel of width $b$
  puts a linear curve $e^{b^2/2}$ too high, 4.6% at 0.3.
- `kind`: `"chi"` (default), or `"S"`, the structure factor that neutrons
  measure: at $T=0$ it is $\chi''/\pi$ at $\omega>0$ and zero at
  $\omega<0$; its line at $\omega=0$ is `info["elastic"]`.
- `chi` holds `"zz"` ($S^z$), `"pm"` and `"mp"` ($S^+$ and $S^-$) and
  `"total"` = zz + (pm + mp)/2, the $S^{xx}+S^{yy}+S^{zz}$ of
  [Dynamical spin structure factor](dynamical-correlators.md#dynamical-spin-structure-factor).

See `examples/kondo/spin_spectral_function_nrg`.

## A cluster of orbitals by NRG

We now replace the spin by a small cluster of interacting orbitals. Its
charge fluctuates, so a Kondo exchange is not enough: the metal
hybridizes with one orbital of the cluster, or with a real combination
of its orbitals,

$$
H = H_c - \mu N_c + t_D \sum_s \left(d^\dagger_s f_{0s} + \mathrm{h.c.}\right) + H_{\rm Wilson},
\qquad d_s = \sum_i v_i\, a_{is},
\qquad \Gamma = \frac{\pi t_D^2}{2D},
$$

with $a_{is}$ the orbitals of the cluster, $N_c$ their charge, $f_{0s}$
the first site of the Wilson chain $H_{\rm Wilson}$, $H_c$ the cluster
with any interaction, $\mu$ the Fermi level of
the metal in the energies of the cluster, and $\Gamma$ the half width of
a free level on $d$. The quantity is the spectral function of an orbital
$u$ of the cluster,

$$
A_u(\omega)=\sum_{mn}(p_m+p_n)\,\lvert\langle m|a^\dagger_{u\uparrow}|n\rangle\rvert^2\,\delta(\omega-E_m+E_n),
$$

with $p_m$ the Boltzmann weight of the eigenstate $m$,
and a normal tip above that orbital measures
$dI/dV(V)\propto 2\int d\omega\, A_u(\omega)\,[-f'(\omega-V)]$, with $f$
the Fermi function and the 2 the sum over spin. A doublet cluster shows a Kondo peak at zero bias, and
a singlet a gap. This route is experimental.

A small cluster can be diagonalized whole as the first NRG shell, which
`nrgspectral.impurity_didv` does, the exact reference. For a larger one
the cluster and the first Wilson sites are solved by DMRG, and the NRG
goes on from the bond basis of that state, as in
[The Kondo resonance](#the-kondo-resonance). The cluster is a chain of
its own, one site per spinful orbital:

```python
from dmrgpy import fermionchain, nrgclustermps
U, t12 = 1.0, 0.1 # a half-filled Hubbard dimer
fcl = fermionchain.Spinful_Fermionic_Chain_Native(2)
h = sum(U*fcl.Nup[i]*fcl.Ndn[i] - 0.5*U*(fcl.Nup[i] + fcl.Ndn[i])
        for i in range(2))
h = h + t12*(fcl.Cdagup[0]*fcl.Cup[1] + fcl.Cdagdn[0]*fcl.Cdn[1]
             + fcl.Cdagup[1]*fcl.Cup[0] + fcl.Cdagdn[1]*fcl.Cdn[0])
fcl.set_hamiltonian(h)
es = np.linspace(-0.3, 0.3, 121)
es, didv = nrgclustermps.cluster_didv(es, fcl, [1.0, 0.0], 0.05,
                                      {"end": 0}, 1e-3, nz=2, keep=400,
                                      nh=6, maxm=48)
# didv["end_up"]: dI/dV above orbital 0
```

The arguments after the cluster are `v`, $\Gamma$, the tips and $T$;
`nh=6` puts 6 Wilson sites in the DMRG state. The curve agrees with
`nrgspectral.impurity_didv` at the same `nz`, `b`, `adaptive=False`, once both converge.

- `v`: the orbital that hybridizes, as real weights, one per orbital.
- `Gamma`, `T`: the hybridization and the temperature of the tip and of
  the metal. The half bandwidth `D` is 0.5 by default.
- `tips`: `{name: orbital}`, the orbitals under the tip; the curves come
  back as `name + "_up"`.
- `mu`: the Fermi level of the metal in the energies of the cluster.
- `keep`, `maxm`: the states kept per Wilson site and the bond dimension
  of the DMRG state. Raise both until the curve stops changing.
- `nz`, `b`: the number of twisted meshes and the log-Gaussian width;
  `nz*b` of about 1 or more gives a smooth average.

`nrgspectral.impurity_spin_spectrum` gives the curves of
[The spin spectral function](#the-spin-spectral-function) for any spin
of the cluster, from a shell of `fermion_impurity_shell(spins=)`.

## An Anderson level

The NRG route also resolves the Kondo resonance of an Anderson level, as
built in
[An Anderson level in the chain](spin-chains-metal.md#an-anderson-level-in-the-chain),
at any temperature. For one level at $\epsilon_d=-U/2$ the Friedel sum
rule fixes $\rho_d$, the spectral function of the level per spin:
$\pi\Gamma\rho_d(0)=1$.

```python
Gamma = 0.05 # the hybridization, in units of the half-bandwidth
tD = np.sqrt(2*Gamma/np.pi)*np.sqrt(ysr.lambda_factor(4.0)) # tD on the mesh
hc2 = ysr.anderson_spin_chain(1, 12, U=0.5, tD=tD, Lambda=4.0) # ed = -U/2, 12 Wilson sites
hc2.maxm, hc2.nsweeps, hc2.cutoff = 160, 30, 1e-12
(e, didv) = ysr.get_stm_spectrum(hc2, np.array([0.0]), submode="NRG", nz=2)
print(np.pi*Gamma*didv/2) # 1.000
```

The spectral function of the level needs no factor of the mesh, since
$t_D\sqrt{A_\Lambda}$ on the chain already gives the continuum $\Gamma$.
