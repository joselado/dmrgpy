# Superconducting substrates

On this page the spins sit on a superconductor. We first take a spin
weakly coupled to it, where the gap only changes the density of
states, then a magnetic atom with its Yu-Shiba-Rusinov states, then
several atoms, and last a spin chain on a small superconducting
island.

## Spin excitations on a superconductor

When the spin is weakly coupled to the superconductor, for instance a
molecule whose ligand separates the magnetic ion from the surface, we do
not need the Wilson chain. The second-order spectrum of
[Second order](kondo.md#second-order) is a golden rule between the eigenstates
of the spin alone, and the gap only changes the density of states the
electron tunnels into. The current is

$$
I(V) = 2\pi T_0^2 \sum_{i,f} p_i |M_{fi}|^2
\left[C_{ts}(eV - \epsilon_{fi}) - C_{st}(eV + \epsilon_{fi})\right],
\qquad
C_{ts}(x) = \int d\omega\, \rho_t(\omega) f(\omega)\, \rho_s(\omega + x)\left[1 - f(\omega + x)\right],
$$

with $C_{st}$ the same with $f$ and $1-f$ exchanged, $\epsilon_{fi} = E_f - E_i$,
and $\rho_t$, $\rho_s$ the Dynes densities of states of tip and sample,
$\rho(\omega) = \mathrm{Re}\left[(\omega + i\gamma)/\sqrt{(\omega + i\gamma)^2 - \Delta^2}\right]$.
For $\rho = 1$ this is the step $\Theta(eV - \epsilon_{fi})$ of the
normal metal. With a normal tip at $T=0$, $dI/dV$ of each transition is
$\rho_s(eV - \epsilon_{fi})$, meaning that every step becomes a coherence
peak at $eV = \Delta_s + \epsilon_{fi}$. With a superconducting tip the
peaks move to $\pm(\Delta_s + \Delta_t + \epsilon_{fi})$, and at $T > 0$
thermal quasiparticles add peaks at $\pm|\Delta_s - \Delta_t| \pm \epsilon_{fi}$.
This is how a superconducting tip gives inelastic spectroscopy a
resolution better than the thermal width.

```python
import numpy as np
from dmrgpy import spinchain
from dmrgpy.ysrtk import bcsperturbative
D, Delta = 0.7e-3, 1.35e-3
sc = spinchain.Spin_Chain(["S=5/2"])
sc.set_hamiltonian(D*sc.Sz[0]*sc.Sz[0])
eV = np.linspace(-6e-3, 6e-3, 2401)
eV, dIdV = bcsperturbative.get_spin_excitation_spectrum(sc, eV, T=1.2,
        U=1.15, Delta_s=Delta, Delta_t=Delta, gamma=1e-2*Delta)
```

This is the spin 5/2 of Fe-OEP-Cl on Pb measured with a Pb tip by
Heinrich, Braun, Pascual and Franke (arXiv:1405.6984). The ground
doublet is $S_z = \pm 1/2$ and the first excitation is $2D = 1.4$ meV.
We find the elastic BCS peak at $2\Delta = 2.70$ meV and the spin
excitation peak at $2\Delta + 2D = 4.10$ meV. Their height ratio, 0.44,
is set by `U`, which we chose to match the ratio of about 0.4 in the
experiment. At 4.8 K the state $\pm 3/2$ is thermally occupied, so the
transition $\pm 3/2 \to \pm 5/2$ adds a peak at $2\Delta + 4D = 5.5$ meV,
and the thermal quasiparticles of the two equal gaps give a small peak
at zero bias. With two superconductors each peak is a Lorentzian of
half-width $\gamma_s + \gamma_t$ and weight $\pi\sqrt{\Delta_s\Delta_t}/2$
per unit of the normal-state step, so $\gamma$ sets its height but not
its position.

The gap also protects an excited spin. The substrate relaxes it by
scattering one electron, at the rate

$$
R_{fi} = \pi (J\rho)^2 |M_{fi}|^2 \int d\omega\, f(\omega)\left[1 - f(\omega - \epsilon_{fi})\right]
\left[\rho_s(\omega)\rho_s(\omega - \epsilon_{fi}) + F_s(\omega)F_s(\omega - \epsilon_{fi})\right],
$$

with $F_s = \mathrm{Re}\left[\Delta/\sqrt{(\omega + i\gamma)^2 - \Delta^2}\right]$
the anomalous density of states. The $F_s F_s$ term is the coherence
factor of the spin vertex. At $T=0$ the rate is zero for
$|\epsilon_{fi}| < 2\Delta_s$, meaning that an excitation below the pair
breaking energy cannot decay into the substrate, and it starts
continuously above $2\Delta_s$. `bcsperturbative.substrate_relaxation_rates(ks, Jrho_s, Delta_s=..., gamma_s=...)`
returns this matrix of rates.

This is second order in the exchange with the substrate. It has no YSR
state and no Kondo effect. The spin occupations are thermal, so the spin
pumping by the current is not there, and the excited states have no
lifetime width. It is valid when $\rho J$ is small, which is the case of
a spin separated from the surface by a ligand. The many-body route of
[A magnetic atom on a superconductor](#a-magnetic-atom-on-a-superconductor)
contains the YSR state and the Kondo effect.

- `Delta_s`, `Delta_t`: the gaps of sample and tip; 0 gives back the
  normal-metal second order.
- `gamma` (or `gamma_s`, `gamma_t`): the Dynes broadening. A gap needs
  $\gamma > 0$; it sets the height of the peaks.
- `T`: the temperature of the electrons and of the spin occupations.
- `U`: the direct tunneling ratio, as in [Second order](kondo.md#second-order). It
  adds to the elastic BCS peak, which the spin also gives through its
  diagonal matrix elements.
- `de`: the step of the energy integral, by default a twentieth of the
  smallest of $\gamma$, $k_B T$ and $\Delta/20$.

## A magnetic atom on a superconductor

We now put the spin on a superconductor with gap $\Delta$. The substrate
is a BCS band,

$$
H_{\text{band}} = \sum_{k\sigma} \epsilon_k c^\dagger_{k\sigma} c_{k\sigma}
  + \Delta \sum_k \left(c^\dagger_{k\uparrow} c^\dagger_{-k\downarrow} + \text{h.c.}\right),
$$

and the spin couples to it by $J\,\mathbf{S}\cdot\mathbf{s}_0$. The pairing
is diagonal in energy and the same for both spins, so the Wilson map keeps
it local: the BCS band is the Wilson chain of
[Kondo screening on a Wilson chain](kondo-screening.md#kondo-screening-on-a-wilson-chain) with the
pairing $\Delta (f^\dagger_{n\uparrow} f^\dagger_{n\downarrow} + \text{h.c.})$
on every site. Two scales compete. The Kondo effect screens the spin below
$T_K$, while the gap removes the electrons that screen it. As a result the
spin binds a Yu-Shiba-Rusinov (YSR) state inside the gap, and the ground
state changes at $\Delta_c \approx 3.7\,T_K$ from a screened singlet to a free
doublet. The two states have opposite fermion parity, so the energy of the
YSR state is the difference of the lowest energies of the two parity
sectors, $E_{\text{odd}} - E_{\text{even}}$. It is the position of the
subgap peaks in $dI/dV$, which STM resolves on single adatoms and
molecules.

```python
import numpy as np
from dmrgpy import ysr
J, Lambda = 0.4, 4.0
fc = ysr.kondo_chain(14, J=J*ysr.lambda_factor(Lambda), Delta=0.003,
                     Lambda=Lambda)
fc.maxm = 64
fc.nsweeps = 20
r = ysr.subgap_energies(fc)
print(r["E_ysr"]/0.003, r["ground_state"])
```

This gives $E_{\text{odd}} - E_{\text{even}} = 0.56\,\Delta$ and a singlet.
At $\Delta = 0.03$ it is $-0.23\,\Delta$, a doublet, so the transition is
in between; `examples/kondo/ysr_state_on_superconductor` scans it. The
ratio $\Delta_c/T_K$ depends on how $T_K$ is read, and "Two Kondo
temperatures" below compares the definitions. With both scales averaged over
the twist $z$ of the mesh, Wilson's $T_K$ gives $\Delta_c/T_K = 3.94$ for
every $\rho J$ from 0.09 to 0.2. The numerical renormalization group gives
3.7, with $T_K$ read from a crossing at $\Lambda = 2$, and read in the same
way, with $\Delta_c$ from $\Lambda = 4$, we find 3.83. $T_K$ from the local susceptibility of the impurity gives
4.4 at $\rho J = 0.1$ and 5.0 at $\rho J = 0.2$. At $\Lambda = 4$ the
absolute $\Delta_c$ depends on where the mesh puts its levels: it is 29%
above the value of the numerical renormalization group on the default mesh,
and 0.7% below it on the mesh of "The mesh of the band" below. The ratio is
the same on both meshes, so we compare ratios.

The STM spectrum comes from the composite tunneling operator of the
Kondo section, now exact in $J$. The tip electron enters the substrate
under the spin directly or with a spin flip,
$X^\dagger_\sigma = \sum_{\sigma'} f^\dagger_{0\sigma'}\left[U\delta_{\sigma'\sigma} + (\boldsymbol\sigma\cdot\mathbf S)_{\sigma'\sigma}\right]/2$,
and with a normal tip at $T=0$

$$
\frac{dI}{dV}(V) \propto \sum_\sigma \sum_n
\left|\langle n|X^\dagger_\sigma|GS\rangle\right|^2 \delta(eV - E_n + E_0)
+ (\text{hole part at } -eV),
$$

meaning that $dI/dV$ is the spectral function of $X$. It shows the YSR
peaks at $\pm|E_{\text{odd}} - E_{\text{even}}|$ with different heights at
the two signs of the bias, and the coherence peaks above the gap.

```python
es = np.linspace(-0.6, 0.6, 241)
fc = ysr.kondo_chain(4, J=0.6, Delta=0.1)
fc.maxm = 60
fc.nsweeps = 15
es, dIdV = ysr.get_stm_spectrum(fc, es, delta=0.01, U=0.3)
Vs, dIdV_sc = ysr.tip_convolution(es, dIdV, 0.1)
```

The chain of 4 sites is a small model that ED can check, not a converged
substrate. Its YSR peak is at $\pm 0.095$, and its strongest one is at
negative bias. `tip_convolution` gives the spectrum with a superconducting
tip of gap $\Delta_{\text{tip}}$, where the YSR peaks move to
$\pm(\Delta_{\text{tip}} + |E_{\text{odd}} - E_{\text{even}}|)$, here
$\pm 0.195$.

- `J`: the exchange on the chain. On the default mesh the chain acts on
  the spin as a continuum with $\rho J$ smaller by $A_\Lambda$, so pass
  `J*ysr.lambda_factor(Lambda)` to stand for $J$ in the continuum. With
  `mesh="zp"` pass $J$ itself; `fc.dos_factor` is the factor that applies.
  Here $\rho = 1/(2D)$, so $\rho J = J/2$ for $D = 1$.
- `mesh`: where each interval of the band keeps its level, `"mean"`
  (default) or `"zp"` (the representative energy of Zitko and Pruschke,
  flat band only). See "The mesh of the band" below.
- `Delta`: the gap. The chain must reach below it, the last hopping below
  $\Delta/10$ (`fc.reaches_gap`), or the continuum starts above $\Delta$.
- `Lambda`, `n`: as for the Wilson chain. $\Lambda = 4$ resolves small
  energy differences better than $\Lambda = 2$ at the same bond dimension,
  because the chain is shorter.
- `U`: the ratio of direct to spin-flip tunneling, which sets the
  asymmetry of the YSR peaks.
- `delta`: the broadening of each peak. Above the gap the continuum is a
  set of discrete levels of the Wilson chain, so `delta` must be larger
  than their spacing near $\Delta$; the section "The continuum above the
  gap" below gives a smooth continuum instead.
- `nrestart`: in `subgap_energies`, the number of DMRG solves per sector,
  of which the lowest is kept. A difference larger than the gap means one
  solve stopped in a metastable state, and a warning says so.

The energies are differences of two sector ground states of order
$\Delta$, so they need a converged `maxm`: on 20 sites at $\Lambda = 4$,
`maxm=64` and `maxm=128` differ by 5e-7 and `maxm=128` and `maxm=200` by
2e-10. The peak widths are not computed: at $T=0$ a YSR state is a
discrete level, and the width measured in experiment comes from the
relaxation of quasiparticles, which this model does not contain. See
`examples/kondo/ysr_state_on_superconductor` and
`examples/kondo/ysr_stm_spectrum`.

### The mesh of the band

The Wilson chain keeps one level for each interval of the band. Where in the interval should the level sit? The usual choice is the mean energy. Then the impurity sees a density of states $\rho/A_\Lambda$ at low energy, with

$$
A_\Lambda = \frac{1+\Lambda^{-1}}{2(1-\Lambda^{-1})}\ln\Lambda ,
$$

which is 1.155 at $\Lambda = 4$. The levels of the top interval also pile up below the band edge. Zitko and Pruschke choose the energy $E(z)$ of each level so that the average over the twist $z$ gives back $\rho$ exactly, $\int_{I}\rho\,d\epsilon / |dE/dz| = \rho(E)$. For a flat band every interval below the top then sits at its logarithmic mean. The top interval $[D\Lambda^{-z}, D]$ sits at $E_1 = D[(1-\Lambda^{-z})/\ln\Lambda + 1 - z]$, with $z=1$ in this formula for the untwisted mesh. No $A_\Lambda$ is needed, and the band edge is right.

```python
import numpy as np
from dmrgpy import wilsonchain, ysr
from dmrgpy.ysrtk import zaverage
xi = np.array([0.01, 0.5, 0.7, 0.9])
w = np.sqrt(xi**2 + 1e-3**2)
for mesh in ["mean", "zp"]:
    A = 0*xi
    for z in zaverage.twists(16):
        eps, t = wilsonchain.wilson_chain(20, Lambda=4.0, z=z, mesh=mesh)
        e, wt = zaverage.bdg_poles(eps, t, 1e-3)
        A = A + zaverage.broaden_poles(w, e, wt, b=0.15, omega0=abs(t[-1]), gap=1e-3)[0]/16
    print(mesh, A*xi/w*(ysr.lambda_factor(4.0) if mesh == "mean" else 1.0))
```

This prints the density of states per spin on the first chain site of a superconductor with $\Delta = 10^{-3}$, as a function of the normal-state energy $\xi = \sqrt{\omega^2-\Delta^2}$. Both meshes give 0.5 in the bulk. At $0.7D$ the mean mesh gives 1.08 and the zp mesh 0.4998. At $0.9D$ the zp curve is 0.41, because the width $b$ smears the step at $D$. The weight per side is 0.578 on the mean mesh after the factor, and 0.500 on the zp mesh.

On the zp mesh the continuum $J$ goes on the chain as it is:

```python
fc = ysr.kondo_chain(14, J=0.4, Delta=0.003, Lambda=4.0, mesh="zp")
fc.maxm = 64
fc.nsweeps = 20
r = ysr.subgap_energies(fc)
print(r["E_ysr"]/0.003, r["ground_state"])
```

This gives $0.51\,\Delta$ and a singlet. At $\Delta = 0.03$ it gives $-0.27\,\Delta$ and a doublet. At $\Lambda = 4$ the absolute scales depend on the mesh: on the zp mesh $\Delta_c = 4.26\times 10^{-5}$ and Wilson's $T_K = 1.08\times 10^{-5}$ at $\rho J = 0.1$, averaged over four twists, both about 23% below the mean mesh. The ratio $\Delta_c/T_K$ does not depend on the mesh: with Wilson's $T_K$ it is 3.94 on the zp mesh and 3.95 on the mean mesh, and with the local one 4.40 and 4.41. So at $\Lambda = 4$ we compare ratios on either mesh. See `examples/kondo/wilson_mesh_band_edge`.

- `mesh`: `"mean"` (default) or `"zp"`, in `kondo_chain` as in `wilsonchain.wilson_chain`. With `"zp"` the continuum $J$ goes on the chain bare, and the density of states is right up to the band edge.
- `z`: the twist of the mesh. On the zp mesh one twist moves $\Delta_c$ and $T_K$ by up to 13%, so average over several.

### Two Kondo temperatures

Let us now see how $T_K$ is read, since at finite $\rho J$ two susceptibilities give two different numbers. The local susceptibility is the response of the impurity spin to a field on the impurity alone, $\chi_{\text{loc}} = -d\langle S^z_{\text{imp}}\rangle/dB$. Wilson's impurity susceptibility is the response of the total moment to a uniform field, with the impurity minus without it,

$$
T\chi_{\text{imp}}(T) = \left[\langle (S^z_{\text{tot}})^2\rangle - \langle S^z_{\text{tot}}\rangle^2\right]_T - (\text{the same for the chain without the impurity}) .
$$

It goes from $1/4$ for a free moment to $wT/(4T_K)$ for a screened one, with $w = 0.4128$, and both definitions use $T_K = w/(4\chi(0))$. Note that $\chi_{\text{imp}}$ cannot be read from a ground state: $S^z_{\text{tot}}$ commutes with $H$, so a uniform field moves every level linearly. It lives in the spectrum at temperatures of order the level spacing. So we compute it with a numerical renormalization group on the same Wilson chain. The chain is diagonalized site by site in blocks of charge and $S^z$, keeping the lowest states, and site $N$ gives the temperature $T_N = \omega_N/\bar\beta$, with $\omega_N$ the last hopping.

```python
from dmrgpy import nrgthermo, ysr
A = ysr.lambda_factor(4.0)
r = nrgthermo.kondo_nrg(40, J=0.2*A, Lambda=4.0, keep=400)
print(nrgthermo.kondo_temperature(r)["T_K"])
print(nrgthermo.kondo_temperature(r, definition="crossing")["T_K"])
rb = nrgthermo.kondo_nrg(40, J=0.2*A, Lambda=4.0, keep=400, B=1.2e-6)
print(nrgthermo.kondo_temperature(rb, definition="local")["T_K"])
```

At $\rho J = 0.1$ this gives $T_K = 1.339\times10^{-5}$ from the slope of $T\chi_{\text{imp}}$, $1.494\times10^{-5}$ from the crossing $T\chi_{\text{imp}} = 0.0701$, and $1.199\times10^{-5}$ from the local susceptibility, which is the value the DMRG energy in a field gives. The ratio of Wilson's $T_K$ to the local one is 1.12 at $\rho J = 0.1$ and 1.27 at $\rho J = 0.2$. It goes to 1 linearly as $\rho J \to 0$, and it is the same for every twist and on both meshes. The slope does not depend on $\Lambda$, while the crossing does: it sits at $1.03\,T_K$ at $\Lambda = 2$ and at $1.11\,T_K$ at $\Lambda = 4$. The numerical renormalization group values compared with on this page read $T_K$ from the crossing at $\Lambda = 2$, so compare with them at that $\Lambda$. `examples/kondo/kondo_temperature_wilson` prints the three values for two couplings.

- `n`, `Lambda`, `z`, `mesh`, `D`: the Wilson chain, as in `kondo_chain`. The chain must reach about $10^{-3}T_K$, so that several sites of each parity sit on the linear part. A longer chain does not change $T_K$.
- `J`: the coupling on the chain, as in `kondo_chain`. Use `J*ysr.lambda_factor(Lambda)` for a continuum $J$ on the default mesh, and $J$ bare with `mesh="zp"`.
- `B`: a field on the impurity only, needed for `definition="local"`. Take it well below $T_K$: $B = 0.1\,T_K$ moves $\chi_{\text{loc}}$ by $4\times10^{-4}$. Use `B=0` for the other two definitions.
- `keep`: the number of states kept per site. 400 is enough at $\Lambda = 4$, and 800 at $\Lambda = 2$ with `beta_bar=1.5`. `kondo_temperature` warns when the run is truncated.
- `beta_bar`: sets $T_N = \omega_N/\bar\beta$. At $\Lambda = 4$, values from 0.5 to 1 give the same $T_K$ to $1.5\times10^{-3}$. At $\Lambda = 2$, take 1.5.
- `definition`: in `kondo_temperature`. `"wilson"` (default) is the slope of $T\chi_{\text{imp}}$ at low $T$, the same at every $\Lambda$. `"crossing"` is where $T\chi_{\text{imp}} = 0.0701$, which depends on $\Lambda$. `"local"` is $w/(4\chi_{\text{loc}})$.
- `window`: in `kondo_temperature`, the range of $T_N$ that is fitted. By default it is everything below 0.03 times the crossing.

### Higher spin and magnetic anisotropy

Many magnetic atoms carry a spin $S > 1/2$ and a uniaxial anisotropy,

$$
H_{\text{imp}} = J\,\mathbf{S}\cdot\mathbf{s}_0 + D_z (S^z)^2 + B S^z .
$$

One channel of electrons screens half a unit of spin. So the screened state has spin $S - 1/2$, and the free state over the BCS vacuum has spin $S$. The two states have opposite parity of the bath, so the energy of the YSR state is again a difference of the lowest energies of two parity sectors. The anisotropy splits each multiplet according to $|S^z|$. For $D_z < 0$ the free spin prefers $S^z = \pm S$, and for $D_z > 0$ it prefers the smallest $|S^z|$. As a result the lowest state of a parity can sit at any $|S^z|$ up to $S + 1/2$, and one YSR peak splits into several. Only states that differ from the ground state by $S^z = \pm 1/2$ give a peak in $dI/dV$.

```python
from dmrgpy import ysr
J, Lambda, Delta = 0.4, 4.0, 0.025
fc = ysr.kondo_chain(10, J=J*ysr.lambda_factor(Lambda), Delta=Delta,
                     Lambda=Lambda, S="1", Dz=0.5*Delta)
fc.maxm = 32
fc.nsweeps = 10
r = ysr.subgap_energies(fc)
print(r["ground_state"], r["Sz_ground"])
print({s: (e - r["sectors"][0])/Delta for s, e in r["sectors"].items()})
```

This gives a free ground state with $S^z = 0$. The screened doublet ($2S^z = 1$) is $0.17\,\Delta$ above it, and the free $S^z = \pm 1$ states are $0.33\,\Delta$ above it. So $dI/dV$ has one pair of YSR peaks, at $\pm 0.17\,\Delta$. `examples/kondo/ysr_high_spin_anisotropy` scans $D_z$ for $S = 1$. The screened doublet is the ground state only near $D_z = 0$. For $D_z < 0$ the ground state is the free $S^z = \pm 1$ pair, and for $D_z > 0$ it is the free $S^z = 0$ state.

At the same $J$, and so the same $T_K$, the transition moves to a larger gap as $S$ grows. We take 26 sites at $\Lambda = 4$ and $\rho J = 0.1$, and average $\Delta_c$ over two meshes, $z = 0$ and $z = 1/2$. This gives $\Delta_c(S)/\Delta_c(1/2) = 1.57$, 2.72 and 5.25 for $S = 1$, 3/2 and 2. The numerical renormalization group gives 1.59, 2.78 and 5.35, so the two agree within about 2%. On a single mesh the ratio moves by up to 5% with $z$, so average over $z$ before you compare. The absolute $\Delta_c$ at $\Lambda = 4$ is about 25% too large for every $S$ on the default mesh. The absolute scales at this $\Lambda$ depend on the mesh, so compare ratios, not absolute values.

The bath also renormalizes the anisotropy. Near the transition, on the free side, the $S^z = \pm 1$ and $S^z = 0$ levels of $S = 1$ move with $D_z$ at slopes $\langle (S^z)^2 \rangle = 0.86$ and 0.28. So they split by $0.58\,D_z$ and not by $D_z$. This means that a splitting read off STM gives a renormalized anisotropy, not the bare one.

- `S`: the impurity spin, `"1/2"` (default), `"1"`, `"3/2"`, `"2"`, or a number.
- `Dz`: the uniaxial anisotropy $D_z (S^z)^2$, in energy units.
- `B`: the field on the impurity, $B S^z$. With `B` set, the sectors of both signs of $S^z$ are solved.
- `z`: the shift of the logarithmic mesh, in $[0, 1)$. Averaging over $z$ removes most of the oscillation of $\Delta_c$ with the mesh.
- `sectors`: in `subgap_energies`, the values of $2S^z$ to solve. By default these are every value up to $2S+1$ when `Dz` or `B` is nonzero, and one per parity otherwise. `r["sectors"]` holds the energy of each one, and `r["Sz_ground"]` the $2S^z$ of the lowest. `r["E_free"]` and `r["E_screened"]` are the lowest energies of each parity, and `r["E_ysr"]` is `E_free - E_screened`, positive for a screened ground state.
- `observables`: in `subgap_energies`, operators measured in the lowest state of each sector, for instance $(S^z)^2$ built from `ysr.impurity_spin(fc)`.

For $S > 1/2$ the sector energies need a converged `maxm`. At $D_z = 0$ the members of one multiplet have equal energies, and their difference measures the error. On 26 sites at `maxm=128` and $z = 0$ it is about $10^{-4}\,\Delta$ for $S = 1$, and $2$ to $4\times10^{-4}\,\Delta$ for $S = 3/2$ and 2. At $z = 1/2$ the spin 3/2 needs `maxm=192` to reach $2\times10^{-4}\,\Delta$; at `maxm=128` the difference is $10^{-2}\,\Delta$.

### Scans over the gap and the anisotropy

A scan over $\Delta$, or a bisection of $\Delta_c$, solves the same chain many times. The states at two neighbouring gaps are close, so each point can start from the states of the point before. The Hamiltonian is linear in both parameters,

$$
H(\Delta, D_z) = H_0 + \Delta \sum_n \left(f^\dagger_{n\uparrow} f^\dagger_{n\downarrow} + \text{h.c.}\right) + D_z \left(S^z_{\text{imp}}\right)^2 ,
$$

so a scan changes one coefficient and keeps everything else. In a scan over $D_z$ the charge penalty and the Hund coupling stay fixed. They shift the absolute energies by a constant and do not change any energy difference.

```python
import numpy as np
from dmrgpy import ysr
from dmrgpy.ysrtk import subgapscan
J, Lambda, n = 0.4, 4.0, 14
Jchain = J*ysr.lambda_factor(Lambda)
Deltas = np.logspace(-3, -1, 9)
r = subgapscan.subgap_scan(n, Deltas=Deltas, J=Jchain, Lambda=Lambda,
                           maxm=64, nsweeps=20, nsweeps_warm=6)
t = subgapscan.find_transition(n, Jchain, Deltas[4], Deltas[5],
                               Lambda=Lambda, maxm=64, nsweeps=20,
                               nsweeps_warm=6)
print(r["E_ysr"]/Deltas, t["Delta_c"])
```

This gives the same $E_{\text{odd}} - E_{\text{even}}$ as `ysr.subgap_energies` at every point, for instance $0.54\,\Delta$ at $\Delta = 0.0032$ (singlet) and $-0.085\,\Delta$ at $\Delta = 0.018$ (doublet). The bisection puts the transition at $\Delta_c = 0.0137$ on this 14-site chain. The snippet uses 6 warm sweeps, fewer than the default, and on this chain they give the energies of the cold solves. `r` holds the keys of `subgap_energies` as arrays, one entry per gap. `t` holds every point visited, in `t["Delta"]` and in `t["x"]` $= E_{\text{ysr}}/\Delta$. `examples/kondo/ysr_transition_scan` plots both.

- `Deltas`, `Dzs`: the scanned parameter, exactly one of the two. A scan over `Dzs` needs `Delta`, and a scan over `Deltas` takes `Dz`.
- `nsweeps_warm`: the sweeps of every point after the first. Each point starts from the one before, in the order given, so the points should be monotonic and closely spaced. The default is the larger of 8 and a third of `nsweeps`, at most `nsweeps`. Only `cold_every` checks a smaller value. With `"auto"` each sector is swept in blocks of two sweeps until its energy moves by less than `warm_tol` between two blocks, and `r["nsweeps_warm"]` lists the sweeps used at every point.
- `warm_tol`: the stop of `nsweeps_warm="auto"`, relative to $\lvert\Delta\rvert$, $10^{-6}$ by default. The stop is a change between two blocks, not an error bound, so `cold_every` is still the check.
- `cold_every`: solve every k-th point once more from a fresh start with `subgap_energies`. `r["warm_cold"]` is the largest difference in the sector energies, and a warning names a point where the warm start stayed in a metastable or unconverged state.
- `mesh`: the Wilson mesh, `"mean"` (default) or `"zp"`, as in `kondo_chain`.
- `ratio`: `find_transition` halves the bracket in $\ln\Delta$ until $\Delta_{\text{hi}}/\Delta_{\text{lo}}$ is below `ratio` (default 1.04). It then interpolates $E_{\text{ysr}}/\Delta$ linearly in $\ln\Delta$. `check_cold=True` also solves the two final ends cold.

### The continuum above the gap

One Wilson chain has a few discrete levels for each factor $\Lambda$ in energy. So above the gap the coherence peaks are a comb of poles, not a curve. We fix this as the numerical renormalization group does. We take several meshes, twisted by $z = k/n_z$, and solve one chain for each. Each pole is broadened with a log-Gaussian of width $b$, and the $n_z$ spectra are averaged.

A pole at $|\omega| > |\Delta|$ is broadened in the normal-state energy $\xi = \sqrt{\omega^2 - \Delta^2}$ and mapped back with the factor $|\omega|/\xi$. This keeps all the weight outside the gap. It also gives the BCS shape $|\omega|/\sqrt{\omega^2-\Delta^2}$ exactly from a smooth density in $\xi$. The poles inside the gap, the YSR states, are kept apart and get a small Lorentzian width.

```python
import numpy as np
from dmrgpy import ysr
from dmrgpy.ysrtk import zaverage
J, Lambda, Delta = 0.4, 4.0, 0.01
es = Delta*np.linspace(-4, 4, 801)
es, dIdV, info = zaverage.zaverage_stm_spectrum(10, es,
        J=J*ysr.lambda_factor(Lambda), Delta=Delta, Lambda=Lambda,
        nz=4, b=0.4, U=0.3, delta_sub=0.03*Delta, maxm=48, nsweeps=30)
print([np.unique(np.round(s["omega"]/Delta, 4)) for s in info["subgap"]])
```

A chain of 10 sites is enough for the YSR energy. For the continuum near the gap edge the chain must reach below $\Delta$, and `info["reaches_gap"]` says whether it does; here 12 sites are needed. On a shorter chain the lowest levels are strongly coupled to the spin, and the YSR state can sit above $\Delta$.

Without the spin ($J = 0$) the average of 4 meshes at $b = 0.4$ gives the BCS density of states to $10^{-5}$. With the spin, the YSR state takes weight from the gap edge. There the density goes to zero as $\sqrt{\omega - \Delta}$, and the coherence peak becomes a broad maximum at about $2\Delta$. The energy of the YSR state changes by about 10% from one mesh to the other on a chain of 20 sites, so average it over $z$ as well.

- `nz`: number of twisted meshes. Each one is a full DMRG solve.
- `b`: width of the log-Gaussian. Use $b = 0.4$ with `nz=4` for the continuum. Within a few percent of $\Delta$ above a bound state, use $b = 0.15$ with `nz=16`, because there the broadened curve is high by $e^{3b^2/2}$.
- `nkry`: size of the Krylov space of each spectrum. It sets how close to the gap edge the levels are resolved. With `nkry=300` the continuum is converged from about $1.3\,\Delta$ up.
- `delta_sub`: width given to the subgap peaks. They are discrete levels at $T=0$.
- `info["subgap"]`: the subgap poles of each mesh, with their electron and hole weights.

The spectrum is multiplied by `fc.dos_factor`, $A_\Lambda$ on the default mesh and 1 on `mesh="zp"`, so it stands for the continuum density of states $\rho$, the same convention as for `J`. On the default mesh the spectrum within a factor $\Lambda$ of the band edge $D$ is not the continuum one.

### The width and height of a YSR peak

The many-body spectrum gives a YSR state as a sharp level. In experiment the peak has a width, and its height does not grow linearly with the tunneling current. The reason is that the tip changes the occupation of the YSR state. An electron from the tip fills the state, and the state must relax to the quasiparticle continuum before the next electron can enter. We now take this into account with the rate model of Ruby, Pientka, Peng, von Oppen, Heinrich and Franke (arXiv:1502.05048).

The YSR state is one level at energy $\epsilon$, with electron weight $u^2$ and hole weight $v^2$ at the tip. The tip is a superconductor with gap $\Delta_t$ and density of states $\rho(\omega)$, in units of its normal value. The tip fills the level with electrons at the rate $\Gamma_e(\omega) = g\,u^2 \rho(\omega - eV)$ and with holes at the rate $\Gamma_h(\omega) = g\,v^2 \rho(\omega + eV)$, where $g = 2\pi t^2 \nu_t$ is the tip coupling. The level is emptied by relaxation at the rate $\Gamma_1$ and filled by a thermal quasiparticle at the rate $\Gamma_2$. With $\Gamma = \Gamma_e + \Gamma_h + \Gamma_1 + \Gamma_2$ and the tip occupation $n$,

$$
I_s = \frac{e}{h}\int d\omega\,
\frac{\Gamma_1\left[\Gamma_e n(\omega_-) - \Gamma_h n(\omega_+)\right]
 - \Gamma_2\left[\Gamma_e (1-n(\omega_-)) - \Gamma_h (1-n(\omega_+))\right]}
{(\omega-\epsilon)^2 + \Gamma^2/4},
\qquad
I_a = \frac{2e}{h}\int d\omega\,
\frac{\Gamma_e\Gamma_h\left[n(\omega_-) - n(\omega_+)\right]}{(\omega-\epsilon)^2 + \Gamma^2/4},
$$

with $\omega_\pm = \omega \pm eV$. $I_s$ is single-electron tunneling, and it needs relaxation. $I_a$ is resonant Andreev reflection: an electron enters and a hole leaves, so a Cooper pair goes into the condensate. The main peaks are at $eV = \pm(\Delta_t + \epsilon)$, and the thermal peaks at $eV = \pm(\Delta_t - \epsilon)$.

At weak tunneling the peak heights are linear in the normal-state conductance $G_N$, and their ratio is $u^2/v^2$. In this limit the peak is the BCS density of the tip convolved with a Lorentzian of full width $\Gamma_1$. At strong tunneling the tip empties the level faster than relaxation does, so the single-electron peak saturates and Andreev reflection takes over. Andreev sets in first at the peak with the smaller weight, so the asymmetry inverts. The ratio approaches $(v/u)^{10/3}$ only when $\Gamma_1$ is small. At stronger tunneling the hole rate also broadens the level, and the ratio decreases again. The thermal peaks are smaller than the main ones by $\Gamma_2/\Gamma_1 = e^{-\epsilon/T}$, and they go through a maximum as $G_N$ grows.

```python
import numpy as np
from dmrgpy import ysr
from dmrgpy.ysrtk import zaverage, ysrcurrent
Lambda, Delta = 4.0, 0.1
fc = ysr.kondo_chain(8, J=0.8*ysr.lambda_factor(Lambda), Delta=Delta,
                     Lambda=Lambda)
fc.maxm = 60
fc.nsweeps = 15
poles = zaverage.stm_poles(fc, U=0.3, nkry=100)
p = ysrcurrent.rate_parameters(poles, Delta, Lambda=Lambda)
g = ysrcurrent.gamma_tip_from_GN(1e-6)
Vs = np.linspace(-1.6, 1.6, 641)*Delta
dIs, dIa = ysrcurrent.didv(Vs, p["eps"], p["u2"], p["v2"], Delta, g,
                           1e-4, 2.5e-5)
h = ysrcurrent.peak_heights(p["eps"], p["u2"], p["v2"], Delta, g, 1e-4, 2.5e-5)
```

Eight sites is the shortest chain at $\Lambda=4$ that reaches below the gap. It gives $\epsilon = 0.46\,\Delta$ and $u^2/v^2 = 1.55$. The main peaks are at $\pm 1.46\,\Delta$, with heights 0.034 and 0.023 in units of $2e^2/h$. The thermal peaks are at $\pm 0.54\,\Delta$. `examples/kondo/ysr_peak_width` scans $G_N$. The ratio of the main peaks is 1.55 at $G_N = 10^{-8}$ and 0.78 at $G_N = 0.1$.

The weights $u^2$ and $v^2$ are those of the operator the tip couples to. For the bare electron they are the residues of the YSR pole in the local density of states. For the composite vertex $X$ they are divided by its total weight per tip spin, $\sum_\sigma \langle\{X_\sigma, X^\dagger_\sigma\}\rangle/2$, so that they are per unit of $G_N$. The ratio $u^2/v^2$ needs no normalization. The rate model treats the YSR state as one level. For the doublet of a spin 1/2 the weak-tunneling heights are right, while the crossover conductances are right only up to a factor of order 2.

Every tunneling vertex adds or removes one electron, so it changes the fermion parity. On a ground state of definite parity there is no elastic weight, $\langle X\rangle = 0$. Near the singlet-doublet transition the two parities are almost degenerate, and a DMRG solve from a random start can stop at a mixture $a|\text{even}\rangle + b|\text{odd}\rangle$. Then $dI/dV$ has a false peak at zero bias, and the YSR pole splits and moves. With `parity=True` the ground state is solved inside its parity sector instead, the lowest of the $2S_z$ sectors of `ysr.subgap_energies`, and the correlator starts from it.

```python
Lambda, Delta = 4.0, 0.1
fc = ysr.kondo_chain(8, J=0.6*ysr.lambda_factor(Lambda), Delta=Delta,
                     Lambda=Lambda)
fc.maxm = 60
fc.nsweeps = 15
poles = zaverage.stm_poles(fc, U=0.3, nkry=100, parity=True)
p = ysrcurrent.rate_parameters(poles, Delta, Lambda=Lambda)
```

This chain is close to the transition, with $\epsilon = 0.0190\,\Delta$. In the parity sector the elastic weight is zero, there is one YSR pole on each bias side, and $u^2 = 0.334$, $v^2 = 0.196$. By default, `parity="auto"`, the plain state is solved first and probed with two expectation values per vertex, the elastic weight $w_{\text{el}} = \sum_X 2\lvert\langle X\rangle\rvert^2$ and the sum rule $w_{\text{tot}} = \sum_X \langle X X^\dagger + X^\dagger X\rangle$. The sector solve is done only when $w_{\text{el}} > 10^{-6}\, w_{\text{tot}}$, so a chain far from the transition keeps its plain result. Without a gap there is no parity sector, and the plain result is kept. For `ysr.get_stm_spectrum`, take the state from `paritystate.parity_ground_state(fc)`, which returns it on a copy of the chain:

```python
from dmrgpy.ysrtk import paritystate
es = np.linspace(-0.004, 0.004, 401)
gs, info = paritystate.parity_ground_state(fc)
es, dIdV = ysr.get_stm_spectrum(gs, es, delta=1e-4, U=0.3)
```

TASK works in the tangent space of the state, and a state solved inside one sector can have smaller bonds than the mixture a plain solve gives. On a chain of a few sites this space is then too small, and part of the spectrum is missed. The same happens for the product state at $J = 0$. With `pad_bonds="full"` every bond is padded with empty directions to its largest size before the recursion. The state does not change, the tangent space becomes the whole Hilbert space, and the spectrum is the exact one. For a spin 1 with $D_z < 0$, whose free state is a pair $\pm S_z$:

```python
fs = ysr.kondo_chain(4, J=0.6, Delta=0.1, S="1", Dz=-0.05)
fs.maxm, fs.nsweeps = 64, 15
gs, info = paritystate.parity_ground_state(fs)
es = np.linspace(-1.2, 1.2, 241)
es, A = ysr.get_stm_spectrum(gs, es, delta=0.08, U=0.3, pad_bonds="full")
```

Against exact diagonalization this spectrum is off by $1.1\times10^{-3}$ of the peak without the padding, and by $10^{-8}$ with it. `examples/kondo/ysr_task_tangent_space` plots both.

The padding adds directions that are not chosen from the state, and the whole Hilbert space is reachable only on a short chain. `expand_bonds=k` enlarges the space only where it is needed. On every bond it takes the two-site part of $X|\text{GS}\rangle$ and of $HX|\text{GS}\rangle$ that the tangent space drops, and adds its leading singular vectors, at most $k$ of them, as new kept directions. The state does not change.

```python
es, A = ysr.get_stm_spectrum(gs, es, delta=0.08, U=0.3, expand_bonds=4)
```

On the same pair this spectrum is the exact one to $1.5\times10^{-11}$ of the peak, in a tangent space much smaller than the padded one. At $J = 0$ add `expand_rounds=2`: the second round starts from the expanded state and reaches the directions where the flipped impurity spin has moved into the bath. The expansion does not make the Krylov recursion converge faster. On a long chain a pole that is not converged needs a larger `nkry`, not `expand_bonds`. `examples/kondo/ysr_task_expansion` plots the spectrum with and without it.

`rate_parameters` warns when the poles show a mixture, and `E_ysr=` compares $\epsilon$ with `ysr.subgap_energies`.

- `gamma_tip`: the tip coupling $g = 2\pi t^2\nu_t$. `gamma_tip_from_GN(GN)` gives it from the normal-state conductance in units of $2e^2/h$. `exact=False` uses the weak-coupling form $G_N = 2\pi\nu_s g$, the default uses the paper's form, and `exact="landauer"` uses the one-channel form. They agree for $G_N \ll 1$, where the model holds.
- `Gamma1`, `Gamma2`: the rates that empty and fill the YSR state. They set the width of the peak at weak tunneling. With `Gamma2=None`, $\Gamma_2 = \Gamma_1 e^{-\epsilon/T}$. For a degenerate excitation use `detailed_balance(Gamma1, eps, T, g_ratio)`.
- `T`: the temperature of the tip and of the relaxation. It gives the thermal peaks.
- `dynes`: the Dynes broadening of the tip. Zero is a sharp BCS tip.
- `Delta_t`: the gap of the tip. Zero is a normal tip, where the Andreev peak is symmetric in bias.
- `Lambda`: in `rate_parameters`, multiplies the weights by $A_\Lambda$, so that they stand for the continuum.
- `E_ysr`: in `rate_parameters`, the YSR energy from `ysr.subgap_energies`. It raises when the subgap pole is not at that energy.
- `peak_heights`: the four peaks, each with its single-particle part `"s"` and its Andreev part `"a"`.
- `parity`: in `zaverage.stm_poles` and `zaverage_stm_spectrum`. `"auto"` (default) starts from the ground state solved inside its fermion-parity sector only when the plain state is a parity mixture, `True` always does, and `False` always takes the plain state. `paritystate.parity_ground_state(fc)` gives the same state for `ysr.get_stm_spectrum`.
- `pad_bonds`: in `zaverage.stm_poles`, `zaverage_stm_spectrum` and `ysr.get_stm_spectrum`, pads every bond of the state before the TASK recursion. `"full"` gives the whole Hilbert space, for a short chain with `parity=True` or at $J = 0$. An integer below the largest bond adds arbitrary directions: on a long chain it does not make the spectrum better, and the pole variances stop being an error bar, so leave it at None (default) there. A padded space above $4\times 10^6$ raises an error.
- `expand_bonds`: in the same three functions, None (default) or an integer $k$, the largest number of new directions per bond, chosen from the part of $X|\text{GS}\rangle$ and $HX|\text{GS}\rangle$ that the tangent space drops. Use it for a sector state of a degenerate pair, and with `expand_rounds=2` at $J = 0$. It cannot be combined with `pad_bonds`.
- `expand_rounds`: repeats the expansion from the expanded state, 1 by default. A round that adds nothing ends it.

## Several magnetic atoms: the surrogate bath

We now put two or more spins on the superconductor. A Wilson chain per spin
is too long for a chain of atoms, so each spin gets a small bath instead,
the surrogate model of Baran, Frost and Paaske (arXiv:2307.11646). Seen from
the atom, a flat BCS band of half-width $D$ enters only through the function

$$
g(\omega) = \frac{1}{\pi}\int_{-D}^{D} \frac{d\xi}{\xi^2 + \Delta^2 + \omega^2},
$$

on the Matsubara axis. A few BCS levels with the same gap reproduce it,

$$
\tilde g(\omega) = \sum_{l=1}^{L} \frac{\gamma_l}{\xi_l^2 + \Delta^2 + \omega^2},
$$

with levels in pairs $\pm\xi_l$ and one level at $\xi = 0$ when $L$ is odd.
$\gamma_l$ and $\xi_l$ are fitted on $\omega$ from $10^{-3}\Delta$ to $D$.
The levels share one $\Delta$, so they form a short chain of $L$ sites with
the pairing $\Delta$ on every site, and the spin couples to its first site.
The spin sees the same low-energy Green function as in the continuum, so
the classical YSR energy is right to a few percent of $\Delta$ for any
$D/\Delta$.

The atoms talk to each other in two ways: a hopping $t_b$ between the
first sites of neighbouring baths, which stands for the substrate between
them, and a direct exchange $J_{12}\,\mathbf S_i\cdot\mathbf S_{i+1}$. In a
real metal the first decays as $\sin(k_F r)/(k_F r)\,e^{-r/\xi_0}$; here it
is a parameter.

```python
import numpy as np
from dmrgpy.ysrtk import surrogate
Delta = 0.1
fc = surrogate.surrogate_kondo_chain(2, J=0.9, Delta=Delta, L=3, J12=0.2)
r = surrogate.sector_energies(fc, mode="ED", sectors=(0, 1, 2), nstates=4)
print({s: (e - r["E0"])/Delta for s, e in r["sectors"].items()})
```

Each spin carries one electron, so the sectors of total $S_z$ are sectors
of the bath parity: with $N$ spins, $2S_z = N + N_{\text{bath}}$ mod 2. For
the dimer, $2S_z = 0$ holds the singlets (and one member of each triplet),
$2S_z = 1$ the odd states, the YSR excitations, and $2S_z = 2$ the
triplets. Here both spins are screened, the two odd states sit at
$0.37\,\Delta$, and a second singlet, the singlet of the two atomic spins,
is at $0.11\,\Delta$. As $J_{12}$ grows this singlet becomes the ground
state, between $J_{12} = 2\,\Delta$ and $3\,\Delta$, and the odd states move
to the gap edge: two spins bound in a singlet leave no state inside the
gap, which is what STM sees on close antiferromagnetic dimers.

The hopping $t_b$ splits the two odd states into a bonding and an
antibonding YSR state, and the subgap peak of $dI/dV$ splits in two. The
splitting is linear in $t_b$ and vanishes at particle-hole symmetry,
$V = 0$ (in the zero-bandwidth model it is $t_b\,\lvert u^2 - v^2\rvert$, with
$u$ and $v$ the electron and hole amplitudes of the YSR state on the
coupled site). So it needs a potential scattering `V` at the atom.

```python
fc = surrogate.surrogate_kondo_chain(2, J=2.0, V=1.0, Delta=Delta, L=2,
                                     t_b=0.1)
fc.maxm = 64
fc.nsweeps = 20
es = np.linspace(-1.2*Delta, 1.2*Delta, 241)
es, dIdV = surrogate.get_stm_spectrum(fc, es, spin=0, delta=0.01*Delta, U=0.3)
```

This gives the YSR peaks at $\pm 0.57\,\Delta$ and $\pm 0.75\,\Delta$, against
$\pm 0.67\,\Delta$ at $t_b = 0$. On a chain of $N$ atoms the $N$ YSR states
form a band, like the modes of an open chain of $N$ sites. Every state
shows at every atom, with the weight of that mode on the atom: on four
atoms the lowest state is about 2.6 times weaker over an end atom than
over a middle one, and the second state is 2.6 times stronger.

Near a crossing of the two parities a plain solve can mix them, as for one atom. Then pass `parity=True`:

```python
fc = surrogate.surrogate_kondo_chain(2, J=0.671, Delta=Delta, L=3)
fc.maxm = 64
fc.nsweeps = 20
es = np.linspace(-0.2, 0.2, 41)
es, dIdV = surrogate.get_stm_spectrum(fc, es, spin=0, delta=0.005, U=0.3,
                                      parity=True)
```

Here the lowest odd state is $0.017\,\Delta$ above the ground state, and the spectrum is the exact one.

- `N`: the number of spins, each $1/2$.
- `J`, `V`: the exchange and the potential scattering in the continuum,
  with $\rho = 1/(2D)$. The bath gets $J W$ and $V W$, where $W$ is the
  weight of the fitted levels.
- `L`: levels per bath (2 by default). Odd $L$ has a level at zero energy
  and the gap edge exactly at $\Delta$; even $L$ puts the gap edge above
  $\Delta$.
- `D`: the half-width of the band.
- `t_b`, `J12`: the coupling of neighbouring atoms through the substrate
  and directly.
- `B`: a field on the spins. With a field, `sector_energies` solves every
  $2S_z$ from $-(N+1)$ to $N+1$.
- `spin`: in `get_stm_spectrum`, the atom under the tip.
- `parity`: in `get_stm_spectrum`, start from the ground state solved inside its parity sector (the sectors of `sector_energies`). Use it when a state of the other parity is close to the ground state.
- `nkry`: in `get_stm_spectrum`, the size of the Krylov space. More atoms
  need more: 100 is enough for four atoms, eight atoms need 300. A peak
  at a different $|eV|$ on the two bias sides means it is too small.
- `nstates`: in `sector_energies`, the number of states per sector.

A few levels have no room for the Kondo logarithm between $\Delta$ and
$D$. With $D \gg \Delta$ the surrogate misses the screening: at
$\rho J = 0.15$ it gives a free spin at every $\Delta$, where the Wilson
chain of the section above has the transition at $\Delta_c = 2\times
10^{-3} D$. With $\Delta \geq 0.1\,D$ the YSR energy at $L = 4$ agrees with
the Wilson chain to $0.06\,\Delta$, and to $0.01\,\Delta$ when $\Delta$ is
above $D/2$. So use the surrogate for $\Delta$ not much smaller than $D$,
or when the exchange is a parameter to be fitted to the measured YSR
energy rather than derived from the band. Excited states inside a sector
need `itensor_version=3` or `mode="ED"`.

The example is `examples/kondo/ysr_dimer_surrogate`.

## A spin chain on a superconducting island

We now take a chain of spins 1/2 whose last spin sits on a small
superconducting island, and the island leaks into a normal metal.
Everything is one linear chain: first the spins, then the island, then the
Wilson chain of the metal. The Hamiltonian is

$$
\begin{aligned}
H ={}& J_s \sum_{i} \mathbf{S}_i\cdot\mathbf{S}_{i+1} + J_K\, \mathbf{S}_{N_s-1}\cdot\mathbf{s}_{a_0} + B \sum_i S^z_i \\
&+ \sum_{k\in I} \left[\epsilon_I n_k + \Delta\left(c^\dagger_{k\uparrow}c^\dagger_{k\downarrow} + \mathrm{h.c.}\right)\right] + t_I \sum_{k\in I} \left(c^\dagger_{k} c_{k+1} + \mathrm{h.c.}\right) \\
&+ t_c \left(c^\dagger_{a_1} f_0 + \mathrm{h.c.}\right) + \sum_m \epsilon_m f^\dagger_m f_m + \sum_m t_m \left(f^\dagger_m f_{m+1} + \mathrm{h.c.}\right),
\end{aligned}
$$

with $\mathbf{s}_{a_0}$ the spin of the electrons on the first island site
$a_0$, $a_1$ the last island site, and $f_m$ the Wilson chain of a flat
band of half-width $D$. The pairing $\Delta$ is put by hand on the island
and is not self-consistent. The metal has no gap, so there is no true
subgap state: a peak inside the island gap is a resonance, and its width
is the leak into the metal.

Each spin is one electron on its own site, so the total $S^z$ fixes the
fermion parity. The two parities differ by the energy of one
quasiparticle, the lowest Bogoliubov level of island plus metal, and not by
$\Delta$. This level goes to zero with the length of the Wilson chain. At
$\epsilon=0$ it alternates with the parity of the number of island and
Wilson sites, and it is much smaller when that number is odd.
`ysr.island_energies(fc)` gives the sector energies, the splitting `E_parity`, and
its value at $J_K=0$ (`qp_gap`) as a reference. The STM spectrum on a spin
uses the composite tunneling vertex of
[A magnetic atom on a superconductor](#a-magnetic-atom-on-a-superconductor),
and the electron enters at the first island site.

```python
import numpy as np
from dmrgpy import ysr
from dmrgpy.ysrtk import paritystate
fc = ysr.island_chain(4, 2, 8, Js=0.3, JK=0.6, Delta=0.25, t_island=0.5,
                      t_c=0.1, itensor_version=3) # 4 spins, 2 island sites, 8 Wilson sites
fc.maxm, fc.nsweeps = 60, 12
gs, info = paritystate.parity_ground_state(fc) # ground state of definite parity
es = np.linspace(-1.0, 1.0, 201)
(e, didv) = ysr.get_stm_spectrum(gs, es, delta=0.03) # tip on the end spin
print(fc.island_gap, info["E_parity"]) # 0.559 and about 0.06
```

The spectrum has peaks from the island levels above `fc.island_gap`, and
resonances of the end spin inside it. The resonances move to lower bias as
$t_c$ grows: from $\pm 0.38$ at $t_c=0.1$ to $\pm 0.25$ at $t_c=0.4$.
`ysr.island_spin_correlations(fc)` gives
$\langle \mathbf{S}_a\cdot\mathbf{S}_b\rangle$ over the spins and the first
island site, which says how much of the end spin the island screens.

At small $\Delta$ the pairing is the only term that changes the number of
electrons, and a sector solve can stop at the wrong parity. Compare with
`mode="ED"` on a short chain, and raise `nsweeps`.

- `ns`, `ni`, `n`: the number of spins, island sites and Wilson sites.
- `Js`, `JK`: the Heisenberg and the Kondo exchange, antiferromagnetic when
  positive.
- `Delta`, `t_island`, `eps_island`: the pairing, hopping and onsite energy
  of the island.
- `t_c`: the hopping from the island into the metal. On the default mesh,
  `t_c*np.sqrt(ysr.lambda_factor(Lambda))` stands for the continuum $t_c$,
  with $\Gamma = \pi\rho t_c^2$.
- `B`: a field on the spins only.
- `Lambda`, `D`, `mesh`, `z`: the Wilson chain, as in `kondo_chain`.
- `nkry` (in `get_stm_spectrum`): raise it for sharp lines on a long chain.
  On 16 sites the default 100 leaves the lines about 1.5% of the peak away
  from 300.

The example is `examples/kondo/spin_chain_on_superconducting_island`.
