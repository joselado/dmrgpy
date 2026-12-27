# ESR-STM spectra

On this page we compute the electron spin resonance signal measured with
an STM (ESR-STM). A radio-frequency (RF) voltage on the tip drives
transitions between the spin states of the atom under the tip, and a
spin-polarized tip reads the change of populations through the tunnel
magnetoresistance. Scanning the RF frequency $f$ gives lines at the
transition frequencies, with widths of a few MHz. Here the sample is a
single spin-1/2 with a Zeeman splitting of 20 GHz, with $H$ in eV:

```python
import numpy as np
from dmrgpy import spinchain
hplanck = 4.135667696e-6               # Planck constant in eV/GHz
sc = spinchain.Spin_Chain(["S=1/2"])
h = hplanck*20.0*sc.Sz[0]              # Zeeman splitting of 20 GHz
sc.set_hamiltonian(h)
f = np.linspace(19.9, 20.1, 801)       # RF frequency in GHz
tip = [0.6, 0., 0.8]                   # direction of the tip moment
f, dI = sc.get_esr_spectrum(f, tip=tip, T=1.2, T1=100., T2=50., f_ref=20.,
                            rabi=1e-3)
```

The Hamiltonian holds everything static: the external field, and the
field of the tip on the site under it. So every tip position is its own
Hamiltonian. `get_esr_spectrum` is experimental: on a chain, compare
`mode="ED"` with `mode="DMRG"` at a size where both run.

## The signal

The RF voltage acts on the spin as a drive $\Omega V\cos(2\pi ft)$, of
strength $\Omega$ set by `rabi`. For
the driving mechanisms with the tip on site $i$ (the exchange field of
the tip, or the tip field modulated by the motion of the atom) the drive
is $V=\mathbf m\cdot\mathbf S_i$, with $\mathbf m$ the tip moment. The
readout is the magnetoresistance of the same site, $D=\mathbf m\cdot\mathbf S_i$.
Between eigenstates $n$ (upper) and $m$ (lower) the drive gives the rate

$$W_{nm}=\frac{\Omega^2}{2}|V_{nm}|^2\frac{\gamma_{nm}}{(2\pi f-\omega_{nm})^2+\gamma_{nm}^2},$$

with $\omega_{nm}=(E_n-E_m)/\hbar$ the transition frequency, $\gamma_{nm}$
the decay rate of the coherence between $n$ and $m$, and $\Omega|V_{nm}|$
the Rabi frequency of the pair. The populations $p$ are the steady state
of the rate equation with the drive and the relaxation. The DC change of
the current, in units of $G_jaV_{\rm DC}$, with $G_j$ the junction
conductance and $a$ the spin polarization of the tip, is

$$\Delta I=\sum_k\big(p_k-p^0_k\big)D_{kk}
+\frac{V_{\rm RF}}{V_{\rm DC}}\,{\rm Re}\Big[e^{i\varphi}\sum_{n,m}\rho_{nm}D_{mn}\Big],$$

with $p^0$ the populations without drive, $\rho_{nm}$ the coherence of
each driven transition, and $V_{\rm RF}/V_{\rm DC}$ and $\varphi$ the
size and the phase of the RF voltage. At weak drive and $T=0$ the first term is

$$\Delta I\propto\sum_n|\langle n|V|0\rangle|^2\,\big(D_{nn}-D_{00}\big)\,
\frac{\gamma}{(2\pi f-\omega_n)^2+\gamma^2},$$

meaning that each line of the local spin spectral function gets a form
factor: the change of the spin under the tip between the two states. This
is what separates ESR-STM from IETS ([STM spectra of
spins](kondo.md#second-order)): one spin component instead of three,
the population difference $p_m-p_n$ instead of $p_m$, a form factor that
can vanish or change sign, and a Lorentzian of half width $1/T_2$ in
angular frequency instead of a thermal step.

The relaxation between eigenstates is a Korringa rate through every site,
$\Gamma_{n\to m}\propto\sum_k\sum_a|\langle m|S^a_k|n\rangle|^2\,
\epsilon_{nm}/(1-e^{-\epsilon_{nm}/kT})$ with $\epsilon_{nm}=E_n-E_m$.
It obeys detailed balance, so
$p^0$ is the Boltzmann distribution. Its scale is set by `T1` at the
frequency `f_ref`. The rest of `T2` is pure dephasing, from slow noise that
acts on every spin on its own.

The rate $W_{nm}$ above is for lines split by more than their width. When
two lines are closer, the relaxation also moves the coherence from one to the
other, and the two are computed together. The simplest case is a spin under
the tip next to a spin it is not coupled to. A flip of the neighbor takes
the line of the tip spin to its partner line at the same frequency, so
nothing is lost, and the result is the line of one free spin.

`T1` and `T2` are those of a free spin 1/2, and a line of coupled spins has a
width of its own. A line dephases by the change of $\langle S^a_k\rangle$ between
its two states, summed over the spins. For two spins 1/2 with an exchange above
the width, the lines between the triplet states dephase at half the rate of a
free spin. A line between two states $m$ and $m'$ of one large spin dephases
$(m-m')^2$ times faster, so `T2` is not the measured width of such a line, but
that of a spin 1/2 with the same noise. Noise that is common to all the spins, as that of a global field,
is not in this model. Above 256 states the
weak couplings between lines are left out, which changes the peaks by about
0.2 percent.

For the single spin, `dI` is a Lorentzian at 20 GHz of full width 6.6 MHz
and height 0.0101. At `rabi=1e-3` and $|V_{nm}|=0.3$ the drive barely
broadens it, and the weak-drive width is $1/(\pi T_2)=6.4$ MHz. It is
positive here because the tip moment has a positive component along the
field.

## Saturation and the homodyne part

At stronger drive the line saturates and broadens. For one spin-1/2 this
is the Bloch formula, with the Rabi frequency $\Omega_R$ of the line,

$$\Delta I\propto\frac{\Omega_R^2T_1T_2}{1+(2\pi\,\delta f\,T_2)^2+\Omega_R^2T_1T_2},
\qquad {\rm FWHM}=\frac{\sqrt{1+\Omega_R^2T_1T_2}}{\pi T_2}.$$

With `rabi=1e-2` above, the width grows from 6.6 to 18 MHz and the height
from 0.0101 to 0.133. The second term of $\Delta I$, the homodyne part,
is the precessing spin read through the RF modulation of the conductance.
It is odd in the detuning for `phase=0` and makes the measured lines
asymmetric:

```python
f, dI, parts = sc.get_esr_spectrum(f, tip=tip, T=1.2, f_ref=20., rabi=1e-3,
                                   vrf_over_vdc=0.5, return_parts=True)
```

`parts["dc"]` is the symmetric line of height 0.0101 and
`parts["homodyne"]` an antisymmetric one between -0.0026 and 0.0026.
The dispersive tail of a line falls only as one over the detuning, and
the far background of the lines is not computed; experiments subtract a
smooth background anyway. The keywords are:

- `tip`: the direction of the tip moment, which sets $D$ and the default
  $V$.
- `site`: the site under the tip.
- `drive`, `detection`: operators that replace $V$ and $D$, for instance
  the transverse spin `sc.Sx[0]` for a drive through a gradient of the tip
  field.
- `T`: the temperature in kelvin.
- `T1`, `T2`, `f_ref`: the relaxation and coherence times in ns of the
  spin on the tip site, as a free spin-1/2 with Zeeman frequency `f_ref`
  (GHz), the frequency where they were measured. `f_ref` is required,
  since the relaxation rates grow with frequency.
- `rabi`: the Rabi frequency in GHz of a transition with
  $|V_{nm}|=1/2$; a pair has `rabi`$\times2|V_{nm}|$. A small value gives
  the linear response.
- `vrf_over_vdc`, `phase`: the size and the phase of the homodyne part.
- `h`, `kB`: the Planck constant per GHz and the Boltzmann constant per
  K, in the energy unit of $H$ (eV by default). With $H$ in GHz pass
  `h=1` and `kB=20.8366`.

See `examples/kondo/esr_single_spin_bloch`.

## Coupled spins

For several spins the lines are transitions between many-body states, and
`return_poles=True` lists them. As an example we take two spins with an
exchange of 15 GHz, a Zeeman energy of 25 GHz and a tip field of 4 GHz on
the first spin:

```python
sd = spinchain.Spin_Chain(["S=1/2", "S=1/2"])
J, B, Bt = 15.0, 25.0, 4.0     # exchange, Zeeman energy, tip field, in GHz
h1 = J*(sd.Sx[0]*sd.Sx[1] + sd.Sy[0]*sd.Sy[1] + sd.Sz[0]*sd.Sz[1])
h1 = hplanck*(h1 + B*(sd.Sz[0] + sd.Sz[1]) + Bt*sd.Sz[0])   # in eV
sd.set_hamiltonian(h1)
f = np.linspace(5., 45., 4001)
f, dI, poles = sd.get_esr_spectrum(f, tip=tip, T=1.2, f_ref=B, rabi=1e-3,
                                   return_poles=True)
```

`poles` holds, for each driven transition, its `frequency`, the matrix
element `weight` $|V_{nm}|^2$, the `form_factor` $D_{nn}-D_{mm}$, the
`population_difference` $p_m-p_n$ and the `width` (FWHM in GHz, at weak
drive). Pairs of states with coincident lines have the width of the common
line. Here five transitions appear. The one between the singlet-like and the
$T_0$-like state, at $\sqrt{J^2+B_{\rm tip}^2}=15.52$ GHz, has the largest
weight (0.149) but a small form factor (0.21): the two states have almost
the same spin on the site under the tip. At zero tip field its form factor
is exactly zero, and the line is seen mainly through the homodyne part, as
an antisymmetric line, which is what Bae et al. observed
(arXiv:1807.04322). The run is in
`examples/kondo/esr_dimer_singlet_triplet`.

Two levels that are exactly degenerate and coupled by $V$, $D$ or the
relaxation cannot be computed, since their populations depend on the
basis inside the level, and the call refuses them. This happens at zero
field.

## How many states are needed

`mode="ED"` (the default) diagonalizes $H$, fully on a small chain and
for the lowest states on a larger one. `mode="DMRG"` reads the spectrum
from the `nstates` lowest DMRG eigenstates, with every matrix element
taken between them. On a 6-site chain with an exchange of 30 GHz:

```python
n = 6
sc6 = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
h2 = sum(30.0*(sc6.Sx[i]*sc6.Sx[i+1] + sc6.Sy[i]*sc6.Sy[i+1] + sc6.Sz[i]*sc6.Sz[i+1])
         for i in range(n-1))
h2 = hplanck*(h2 + 20.0*sum(sc6.Sz) + 2.0*sc6.Sz[0] + 0.5*sc6.Sx[0])   # field, tip field
sc6.set_hamiltonian(h2)
sc6.maxm, sc6.nsweeps = 64, 20
f = np.linspace(15., 30., 1501)
kw = dict(tip=tip, T=0.05, T2=2., f_ref=20., rabi=1e-4, p_cut=1e-4)
f, ied = sc6.get_esr_spectrum(f, mode="ED", **kw)
f, idm = sc6.get_esr_spectrum(f, mode="DMRG", nstates=24, **kw)
```

The two agree to a few $10^{-7}$ of the peak. The states needed are the
populated ones, up to $kT\ln(1/p_{\rm cut})$ above the ground state, and
those reached from them by a line in the window; a saturating drive
populates more. Here 11 states are needed. With `mode="DMRG"` the call
stops and asks for more when the `nstates` lowest states do not reach the
energy that the window and the temperature need, and warns when the drive
needs more states than those, so raise `nstates` then. On a short chain an
`nstates` above the size of the Hilbert space takes every state. So
DMRG is the method for long chains whose window holds few states, a
gapped chain or a cluster in a field, and not for a gapless chain with an
exchange of the order of $hf$, where the number of states grows with the
length. The line positions come from DMRG energies, and a line is only
placed within its width when the energy variance of its two states is
small enough; the call warns otherwise. The keywords are:

- `mode`: `"ED"` or `"DMRG"`.
- `nstates`: the number of DMRG eigenstates.
- `p_cut`: the relative Boltzmann weight below which a state is empty,
  $10^{-6}$ by default.
  It is also roughly the relative accuracy of the result, since the
  states above are left out of the relaxation too. A larger value needs
  fewer states.
- `submode="KRYLOV"`, `nkry`: the final states come from a Krylov space
  started from $V|m\rangle$ of every populated state $m$, as in
  [Larger clusters at finite temperature](kondo.md#larger-clusters-at-finite-temperature).
  Use it when few states are populated and many lie in the window. With
  `mode="DMRG"`, and on a cluster above 2000 states, it is for a weak drive:
  the states that a second photon reaches are left out, and the call warns.
- `method="floquet"`: the driven master equation of the full density matrix,
  without the rotating-wave approximation, on `mode="ED"` with up to 64
  states. It is the reference for close lines and for a strong drive.

See `examples/kondo/esr_spin_chain_dmrg_VS_ED`.
