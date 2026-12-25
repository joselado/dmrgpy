# The width and height of a YSR peak

On this page we compute the width and the height of a Yu-Shiba-Rusinov
(YSR) peak in $dI/dV$ as a function of the tunneling current. The tip
itself changes the occupation of the YSR state. An electron from the tip
fills the state, and the state must relax to the quasiparticle continuum
before the next electron can enter. So in experiment the peak has a
width, and its height does not grow linearly with the tunneling current.
We take this into account with the rate model of Ruby, Pientka, Peng,
von Oppen, Heinrich and Franke (arXiv:1502.05048). The atom is the spin
1/2 on a superconductor of
[A magnetic atom on a superconductor](superconductors.md):

```python
import numpy as np
from dmrgpy import ysr
from dmrgpy.ysrtk import zaverage, ysrcurrent
Lambda, Delta = 4.0, 0.1
hc = ysr.kondo_chain(8, J=0.8*ysr.lambda_factor(Lambda), Delta=Delta,
                     Lambda=Lambda)
hc.maxm, hc.nsweeps = 60, 15
```

## The YSR level seen by the tip

The rate model takes the YSR state as one level at energy $\epsilon$,
the YSR energy $|E_{\text{odd}} - E_{\text{even}}|$ of
[The Yu-Shiba-Rusinov state](superconductors.md#the-yu-shiba-rusinov-state),
with electron weight $u^2$ and hole weight $v^2$ at the tip. We read the
three numbers off the poles of the many-body $dI/dV$: $\epsilon$ is the
subgap pole, and $u^2$ and $v^2$ are its weights at positive and at
negative bias.

```python
poles = zaverage.stm_poles(hc, U=0.3, nkry=100)
p = ysrcurrent.rate_parameters(poles, Delta, Lambda=Lambda)
print(p["eps"]/Delta, p["u2"]/p["v2"])
```

Eight sites is the shortest chain at $\Lambda=4$ that reaches below the
gap. It gives $\epsilon = 0.46\,\Delta$ and $u^2/v^2 = 1.55$. The weights
$u^2$ and $v^2$ are those of the operator the tip couples to, here the
composite vertex of
[The STM spectrum](superconductors.md#the-stm-spectrum), divided by its
total weight per spin. When the plain solve gives a mixture of the two
parities, near the singlet-doublet transition, `stm_poles` takes the ground
state of definite parity, and with `parity=True` it always does
([A ground state of definite parity](superconductors.md#a-ground-state-of-definite-parity)).

- `U`: the ratio of direct to spin-flip tunneling, as in
  [The STM spectrum](superconductors.md#the-stm-spectrum).
- `Lambda`: in `rate_parameters`, multiplies the weights by
  $A_\Lambda$ = `ysr.lambda_factor(Lambda)`, so that they stand for the
  continuum. Without it $u^2$ and $v^2$ are those of the chain.

## The rate model

The tip is a superconductor with gap $\Delta_t$ and density of states
$\rho(\omega)$, in units of its normal value. The tip fills the level
with electrons at the rate $\Gamma_e(\omega) = g\,u^2 \rho(\omega - eV)$
and with holes at the rate $\Gamma_h(\omega) = g\,v^2 \rho(\omega + eV)$,
where $g = 2\pi t^2 \nu_t$ is the tip coupling, with $t$ the hopping
between tip and substrate and $\nu_t$ the normal density of states of
the tip. The level is emptied by relaxation at the rate $\Gamma_1$ and
filled by a thermal quasiparticle at the rate $\Gamma_2$. With
$\Gamma = \Gamma_e + \Gamma_h + \Gamma_1 + \Gamma_2$ and the tip
occupation $n$,

$$
I_s = \frac{e}{h}\int d\omega\,
\frac{\Gamma_1\left[\Gamma_e n(\omega_-) - \Gamma_h n(\omega_+)\right]
 - \Gamma_2\left[\Gamma_e (1-n(\omega_-)) - \Gamma_h (1-n(\omega_+))\right]}
{(\omega-\epsilon)^2 + \Gamma^2/4},
\qquad
I_a = \frac{2e}{h}\int d\omega\,
\frac{\Gamma_e\Gamma_h\left[n(\omega_-) - n(\omega_+)\right]}{(\omega-\epsilon)^2 + \Gamma^2/4},
$$

with $\omega_\pm = \omega \pm eV$. $I_s$ is single-electron tunneling,
and it needs relaxation. $I_a$ is resonant Andreev reflection: an
electron enters and a hole leaves, so a Cooper pair goes into the
condensate. The main peaks are at $eV = \pm(\Delta_t + \epsilon)$, and
the thermal peaks at $eV = \pm(\Delta_t - \epsilon)$.

The rate model treats the YSR state as one level. For the doublet of a
spin 1/2 the weak-tunneling heights are right, while the crossover
conductances are right only up to a factor of order 2.

## Peak heights and widths

At weak tunneling the peak heights are linear in the normal-state
conductance $G_N$, their ratio is $u^2/v^2$, and the peak is the BCS
density of the tip convolved with a Lorentzian of full width $\Gamma_1$.
At strong tunneling the tip fills the level faster than relaxation
empties it, so the single-electron current saturates at about
$e\Gamma_1$ and Andreev reflection takes over. Andreev reflection sets
in first at the peak with the smaller weight, so the asymmetry inverts.
The thermal peaks are smaller than the main ones by
$\Gamma_2/\Gamma_1$, which is $e^{-\epsilon/T}$ in equilibrium.

```python
g = ysrcurrent.gamma_tip_from_GN(1e-6)
Vs = np.linspace(-1.6, 1.6, 641)*Delta
dIs, dIa = ysrcurrent.didv(Vs, p["eps"], p["u2"], p["v2"], Delta_t=Delta,
                           gamma_tip=g, Gamma1=1e-4, Gamma2=2.5e-5)
heights = ysrcurrent.peak_heights(p["eps"], p["u2"], p["v2"], Delta_t=Delta,
                                  gamma_tip=g, Gamma1=1e-4, Gamma2=2.5e-5)
```

`dIs` and `dIa` are the single-electron and Andreev parts of $dI/dV$, in
units of $2e^2/h$. With a tip of the same gap as the substrate the main
peaks are at $\pm 1.46\,\Delta$, with heights 0.034 and 0.023, and the
thermal peaks are at $\pm 0.54\,\Delta$. The ratio of the main peaks is
1.55 at $G_N = 10^{-8}$ and 0.78 at $G_N = 0.1$.

- `gamma_tip`: the tip coupling $g = 2\pi t^2\nu_t$.
  `gamma_tip_from_GN(GN)` gives it from the normal-state conductance
  $G_N$ in units of $2e^2/h$. Its three forms (`exact=`) agree for
  $G_N \ll 1$, where the model holds.
- `Gamma1`, `Gamma2`: the rates that empty and fill the YSR state.
  `Gamma1` sets the width of the peak at weak tunneling, and `Gamma2` the
  thermal peaks. With `Gamma2=None`, $\Gamma_2 = \Gamma_1 e^{-\epsilon/T}$,
  which holds for one level; for a degenerate excitation use
  `detailed_balance(Gamma1, eps, T, g_ratio)`.
- `T`: the temperature of the tip and of the relaxation, in the energy
  units of $\epsilon$. It enters through the tip occupation $n$, and
  through $\Gamma_2$ when `Gamma2=None`.
- `Delta_t`: the gap of the tip. Zero is a normal tip, where the Andreev
  peak is symmetric in bias.

`examples/kondo/ysr_peak_width` scans $G_N$.
