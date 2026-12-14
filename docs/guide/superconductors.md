# A magnetic atom on a superconductor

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
[A magnetic atom on a superconductor](#a-magnetic-atom-on-a-superconductor_1)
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

### The continuum above the gap

A chain of 10 sites is enough for the YSR energy. For the continuum near the gap edge the chain must reach below $\Delta$, and `info["reaches_gap"]` says whether it does; here 12 sites are needed. On a shorter chain the lowest levels are strongly coupled to the spin, and the YSR state can sit above $\Delta$.

Without the spin ($J = 0$) the average of 4 meshes at $b = 0.4$ gives the BCS density of states to $10^{-5}$. With the spin, the YSR state takes weight from the gap edge. There the density goes to zero as $\sqrt{\omega - \Delta}$, and the coherence peak becomes a broad maximum at about $2\Delta$. The energy of the YSR state changes by about 10% from one mesh to the other on a chain of 20 sites, so average it over $z$ as well.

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
