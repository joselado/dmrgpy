# The Kondo resonance by NRG

On this page we compute the Kondo temperature $T_K$, and the Kondo
resonance below it and at any temperature, for a spin, a chain of spins,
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
of half width $D=1$, and $J=0.4$ the coupling in the continuum.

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
- `definition` (in `kondo_temperature`): `"wilson"` (default) is the
  slope of $T\chi_{\text{imp}}$ at low $T$, the same at every $\Lambda$.
  `"crossing"` is where $T\chi_{\text{imp}} = 0.0701$, which depends on
  $\Lambda$. `"local"` is $w/(4\chi_{\text{loc}})$.

## The Kondo resonance

TASK, the tangent-space Krylov method of
[Choosing a correlator method](correlator-methods.md), resolves the
spectrum of a Wilson chain only down to about a third of the Kondo
temperature. The NRG resolves one energy scale per Wilson site instead:
it adds one site, diagonalizes, keeps the lowest states and repeats.
With the discarded states of every site and the full density matrix
(Anders and Schiller, cond-mat/0604517; Weichselbaum and von Delft,
cond-mat/0607497) the spectrum is valid at any temperature, and its
weights add up to $\sum_\sigma\langle\{X_\sigma, X^\dagger_\sigma\}\rangle$,
an expectation value in the state of the chain. The quantity is the
spectral function $A(\omega)$ of the vertex $X$ of
[One spin on a metal](spin-chains-metal.md#one-spin-on-a-metal), for a
spin or a chain of spins on one metal. For one spin, the T-matrix
$t(\omega)=\pi^2\rho J^2 A(\omega)/2$, with $A$ summed over spin and
multiplied by `hc.dos_factor`, reaches the unitary value 1 at $\omega=0$
and $T=0$, the height of the Kondo resonance in STM. This route is
experimental: check it with the sum rule, which `return_poles=True`
returns per twist as `sum_rule` (and the total weight as `total` with
`head="exact"`), and with `submode="TASK"` above the Kondo temperature.

Here the spin and the first Wilson site are the first NRG shell,
diagonalized exactly (`head="exact"`, see [A chain of spins](#a-chain-of-spins)).

```python
es = np.array([0.0, 1e-4, 1e-2])
(e, didv) = ysr.get_stm_spectrum(hc, es, submode="NRG", head="exact", nz=4)
t = np.pi**2*0.5*0.4**2*didv*hc.dos_factor/2 # the T-matrix, rho = 0.5
print(t) # 1.001, 0.999 and 0.596; Wilson's T_K is 3.5e-3
(e, didv) = ysr.get_stm_spectrum(hc, es, submode="NRG", head="exact", nz=4,
                                 T=3.5e-3) # at T = T_K
print(np.pi**2*0.5*0.4**2*didv[0]*hc.dos_factor/2) # 0.719
```

The last line is $dI/dV$ at zero bias at $T=T_K$, with the Fermi
function of the tip, in units of the unitary value.

- `nz`: the number of twisted meshes averaged. One mesh at
  $\Lambda=4$ is a comb of lines; 4 meshes give a smooth curve.
- `keep`: the states kept per Wilson site, 800 by default, enough up to
  four spins. Five and six spins need 1600, seven spins 3200.
- `T`: the temperature. At $T>0$ the result is $dI/dV$ with the Fermi
  function of a normal tip at the same temperature; `tip_fermi=False`
  gives $A(\omega)$ itself.
- `b`, `omega0`: the log-Gaussian broadening of the twist average of
  [A smooth continuum](wilson-chains.md#a-smooth-continuum).

See `examples/kondo/kondo_resonance_nrg`.

### Sharp lines in a field

One width $b$ for every pole makes a line whose energy is fixed by the
physics, such as a spin flip in a field, as wide as the mesh, $b|\omega|$.
With `adaptive=True` (and `head="exact"`) a pole gets the width $b\,r$,
down to `b_min`, with $r = |dE/dx|/|\omega|$ how much it moves when the
mesh is twisted, $x = z\ln\Lambda$ (Lee and Weichselbaum, PRB 94,
235127). A pole that follows the mesh has $r = 1$ and keeps $b$.

```python
hb = ysr.kondo_chain(40, J=0.4*A, Lambda=4.0, B=0.1) # a field of about 30 T_K
es = np.geomspace(0.03, 0.3, 200)
for ad in (False, True): # the spin-flip peak: 0.103, 0.407, then 0.099, 0.474
    (e, a) = ysr.get_stm_spectrum(hb, es, submode="NRG", head="exact", nz=4,
                                  adaptive=ad)
    print(e[np.argmax(a)], np.max(a))
```

The peak moves to the field and grows, as eight times more meshes with
an eight times smaller $b$ give. The continuum, the Kondo resonance at
zero bias and the edge of a superconducting gap, where the curve is high
by $e^{3b^2/2}$, follow the mesh and are not sharpened. A pole that the
truncation puts at a wrong energy is not moved by any width, so compare
two values of `keep`.

### A chain of spins

There are two ways to start the iteration. With `head="exact"` the spins
and the first Wilson site are diagonalized exactly, up to seven spins,
since above the bandwidth of the spins every spin state is a low-energy
state. With `head="dmrg"`, the default, DMRG solves the spins and a short
chain of about 12 Wilson sites (the head), the NRG goes on from the bond
basis of that state a few sites before its end (the tail), and TASK on
the head gives the spectrum above that energy. On three spins the two
ways agree, and on seven spins the tail agrees with the exact route to
about 2% of the peak. Beyond that, raise `m` and the `maxm` of the chain
until the spectrum stops changing.

```python
hc1 = ysr.spin_chain_on_metal(3, 12, Js=0.01, JK=0.3*ysr.lambda_factor(4.0),
                              Lambda=4.0) # metal under the end spin
hc1.maxm, hc1.nsweeps = 160, 30
es = np.logspace(-8, 0, 50)
(e, a1) = ysr.get_stm_spectrum(hc1, es, submode="NRG", head="exact", keep=1600)
(e, a2) = ysr.get_stm_spectrum(hc1, es, submode="NRG", head="dmrg", keep=1600,
                               m=4, nkry=30)
print(np.max(np.abs(a2/a1 - 1)[es < 1e-3])) # 4e-4 below the hand-over
```

Keeping only the lowest states of the bare spin chain as the impurity is
not a controlled shortcut. The states that are cut take part in the Kondo
flow: for three spins at $J_s=10^{-3}D$ the lowest doublet alone gives a
resonance 42 times narrower than all eight states.

- `head`: `"dmrg"` (default; the head is solved with the `maxm` and
  `nsweeps` of the chain, which should be short) or `"exact"`. An
  Anderson level takes `"dmrg"` only.
- `m`: with `head="dmrg"`, the tail starts `m` Wilson sites before the
  end of the head. The bond basis there needs about 150 states on three
  spins (`m=4`, `maxm` of at least 160), and more on more spins. The
  temperature has to be far below the energy of that site, since TASK is
  a $T=0$ method.
- `nkry`: the Krylov blocks of TASK on the head, which gives the
  spectrum above the hand-over. The default 90 gives it to about 1% on
  three spins. A warning names `nkry` when the curve has not stopped
  changing.

See `examples/kondo/spin_chain_nrg_head_tail`.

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

with $H_c$ the cluster with any interaction, $\mu$ the Fermi level of
the metal in the energies of the cluster, and $\Gamma$ the half width of
a free level on $d$. The quantity is the spectral function of an orbital
$u$ of the cluster,

$$
A_u(\omega)=\sum_{mn}(p_m+p_n)\,\lvert\langle m|a^\dagger_{u\uparrow}|n\rangle\rvert^2\,\delta(\omega-E_m+E_n),
$$

with $p_m$ the Boltzmann weight of the eigenstate $m$,
and a normal tip above that orbital measures
$dI/dV(V)\propto 2\int d\omega\, A_u(\omega)\,[-f'(\omega-V)]$, the 2 being
the sum over spin. A doublet cluster shows a Kondo peak at zero bias, and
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

The arguments after the cluster are `v`, $\Gamma$, the tips and $T$, and
`nh=6` puts the first 6 Wilson sites in the DMRG state. The
curve agrees with the exact reference as far as both are converged in
`keep` and `maxm`. The cluster Hamiltonian must be real and keep the
spin-flip symmetry, so a Zeeman field on the cluster is not allowed.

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

## An Anderson level

The NRG route also resolves the Kondo resonance of an Anderson level, as
built in
[An Anderson level in the chain](spin-chains-metal.md#an-anderson-level-in-the-chain),
at any temperature. For one level at $\epsilon_d=-U/2$ the Friedel sum
rule fixes its height, $\pi\Gamma\rho_d(0)=1$ per spin:

```python
Gamma = 0.05 # the hybridization, in units of the half-bandwidth
tD = np.sqrt(2*Gamma/np.pi)*np.sqrt(ysr.lambda_factor(4.0)) # tD on the mesh
hc2 = ysr.anderson_spin_chain(1, 12, U=0.5, tD=tD, Lambda=4.0) # the level on 12 Wilson sites
hc2.maxm, hc2.nsweeps, hc2.cutoff = 160, 30, 1e-12
(e, didv) = ysr.get_stm_spectrum(hc2, np.array([0.0]), submode="NRG", nz=2)
print(np.pi*Gamma*didv/2) # 1.000
```

The spectral function of the level needs no factor of the mesh, since
$t_D\sqrt{A_\Lambda}$ on the chain already gives the continuum $\Gamma$.
