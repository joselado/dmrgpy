# Dynamical correlators

On this page we compute zero-temperature dynamical correlators: the
dynamical spin structure factor, the single-particle spectral function
and the local density of states, and the correlator of any pair of
operators $(A,B)$. The spin examples use a spin-1/2 Heisenberg chain:

```python
import numpy as np
from dmrgpy import spinchain
n = 8
sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
        for i in range(n-1))
sc.set_hamiltonian(h)
```

## The quantity

For a pair $(A,B)$, `get_dynamical_correlator` returns the
Lehmann spectral density

$$S_{AB}(\omega)=\sum_n M_n\,\frac{\delta/\pi}{(\omega-\Delta_n)^2+\delta^2}
=\frac{i}{2\pi}\Big[G^R_{AB}(\omega)-G^A_{AB}(\omega)\Big],$$

with $M_n=\langle\mathrm{GS}|A|n\rangle\langle n|B|\mathrm{GS}\rangle$,
$\Delta_n=E_n-E_0$, and the resolvents
$G^{R/A}_{AB}(\omega)=\langle\mathrm{GS}|A\,(\omega+E_0\pm i\delta-H)^{-1}B|\mathrm{GS}\rangle$.
The frequency $\omega$ is measured from the ground-state energy $E_0$, and
$\delta$ is the broadening. When every $M_n$ is real, $S_{AB}$ is real and
equal to $-\frac1\pi\mathrm{Im}\,G^R_{AB}(\omega)$. This is always the case
for a Hermitian pair $A=B^\dagger$, where $S_{AB}\ge0$, and also for real
operators on a real Hamiltonian. In general $M_n$ is complex, so the
returned array is complex. A converged calculation satisfies the sum rule

$$\int d\omega\,S_{AB}(\omega)=\langle\mathrm{GS}|AB|\mathrm{GS}\rangle,$$

which is a simple check of a calculation. Here $|\mathrm{GS}\rangle$ is the
ground state of the chain, or the state set with `set_gs()`.

```python
es = np.linspace(-1, 4, 300)                      # frequencies
(x, y) = sc.get_dynamical_correlator(name=(sc.Sz[0], sc.Sz[0]),
                                     es=es, delta=0.1)
print(np.sum(y.real)*(x[1]-x[0]))                 # sum rule: <Sz_0 Sz_0> = 0.25
```

The keywords that every method shares are:

- `name=(A, B)`: the operator pair, built from the chain operators. A list
  of pairs gives an array with the frequency first and the pair second.
- `es`, `delta`: the frequency grid and the broadening, a positive
  number. A pole becomes a line of full width $2\delta$. The defaults
  change from one method to another, so it is best to always give both.
  `delta` may also be an array with one value for each frequency.
- `submode`: the method. The default is `"KPM"`, the Kernel Polynomial
  Method; which method suits which spectrum is on
  [Choosing a correlator method](correlator-methods.md).
- `mode="ED"`: exact diagonalization, for small chains and for checking.

With the default kernel, a KPM line has the width $2\delta$ at the center
of the many-body spectrum, and down to about 0.7 of it for low-energy
excitations of a long chain. It is not a Lorentzian: its peak is about 1.5
times higher than a Lorentzian of the same width and weight. The kernel
`"hodc"` of order 1 gives the Lorentzian instead
([Choosing a correlator method](correlator-methods.md#kpm)). So compare
peak heights only between calculations with the same method and kernel.

## Dynamical spin structure factor

The dynamical spin structure factor is

$$S^{zz}_{ij}(\omega)=\sum_n\langle\mathrm{GS}|S^z_i|n\rangle\langle n|S^z_j|\mathrm{GS}\rangle\,\delta(\omega-\Delta_n).$$

The local one, $i=j$, added up over the three spin components, is what
inelastic spin-flip spectroscopy with an STM measures on a single magnetic
atom, as $d^2I/dV^2$. Its Fourier transform

$$S(q,\omega)=\frac1n\sum_{i,j}e^{iq(i-j)}S^{zz}_{ij}(\omega)$$

is what inelastic neutron scattering measures. We compute it from all the
site pairs:

```python
es = np.linspace(0, 4, 100)
qs = np.linspace(0, 2*np.pi, 41)
sqw = np.zeros((len(qs), len(es)))
for i in range(n):
    for j in range(n):
        (x, y) = sc.get_dynamical_correlator(name=(sc.Sz[i], sc.Sz[j]),
                                             es=es, delta=0.1)
        sqw += np.real(np.exp(1j*qs*(i-j))[:, None]*y[None, :])/n
```

With `submode="TD"` a list of pairs with the same $B$ takes one time
evolution for all of them. The list `[(sc.Sz[i], sc.Sz[j]) for i in range(n)]`
then costs about the same as one pair.

![Two-spinon continuum of the Heisenberg chain](img/dynamical-correlators_sqw.png#only-light)
![Two-spinon continuum of the Heisenberg chain](img/dynamical-correlators_sqw-dark.png#only-dark)

The figure shows $S^{zz}(q,\omega)$ of an open Heisenberg chain with
$n=32$ and exchange $J=1$, as in `h`, with KPM and $\delta=0.15$. On an
open chain the momentum states are standing waves, so we use one operator
per momentum, $S^z_q=\sqrt{2/(n+1)}\sum_i\sin(q(i+1))S^z_i$ with
$q=\pi k/(n+1)$, and one KPM run per $q$. The weight fills the two-spinon
continuum between the exact edges $\frac{\pi}{2}J|\sin q|$ and
$\pi J|\sin(q/2)|$ (dashed). It is largest just above the lower edge and
near $q=\pi$, the antiferromagnetic wave vector. The right panel shows two
cuts, with the lower edge dotted. Their integrals match
$\langle S^z_qS^z_q\rangle$ from `vev` to a few parts in $10^5$ at every
$q$.

??? example "Code of this figure (docs/figures/dynamical-correlators_sqw/)"

    ```python title="compute.py"
    --8<-- "dynamical-correlators_sqw/compute.py"
    ```

    ```python title="plot.py"
    --8<-- "dynamical-correlators_sqw/plot.py"
    ```

Two methods give the spin structure factor directly:

- `sc.get_spin_spectral_function(i, j=None, es=..., delta=..., nex=20)`:
  $S^{zz}_{ij}+(S^{+-}_{ij}+S^{-+}_{ij})/2=S^{xx}+S^{yy}+S^{zz}$, three
  times $S^{zz}_{ij}$ on the isotropic chain of this page, from the
  lowest `nex` eigenstates of each $S^z$ sector (the
  [SECTOR method](correlator-methods.md)). `return_poles=True` also
  returns the three spin channels of each excitation, and `connected=True`
  removes the elastic peak $\langle S^z_i\rangle\langle S^z_j\rangle$ at
  $\omega=0$.
- `sc.get_full_SS_correlator(i=0, j=None, es=..., delta=...)`:
  $\frac13\sum_\alpha S^{\alpha\alpha}_{ij}(\omega)$, averaged over a
  degenerate ground level, what an unpolarized measurement sees.

See `examples/dynamical_correlator/sector_spin_structure_factor`.

## Single-particle spectral function

For a fermionic chain the single-particle spectral function is

$$A_{ij}(\omega)=\sum_n\langle\mathrm{GS}|c_i|n^{N+1}\rangle\langle n^{N+1}|c_j^\dagger|\mathrm{GS}\rangle\,\delta(\omega-\omega_n^+)
+\sum_m\langle\mathrm{GS}|c_j^\dagger|m^{N-1}\rangle\langle m^{N-1}|c_i|\mathrm{GS}\rangle\,\delta(\omega-\omega_m^-),$$

with $\omega_n^+=E_n^{N+1}-E_0^N-\mu$ and
$\omega_m^-=E_0^N-E_m^{N-1}-\mu$. The first term is electron addition, at
$\omega>0$, and the second is electron removal, at $\omega<0$. The local
one, $A_{ii}(\omega)$, is the local density of states measured by STM
($dI/dV$); its Fourier transform $A(k,\omega)$ is measured by ARPES
(removal part) and inverse photoemission (addition part).

We take spinless fermions with hopping $t$ and the repulsion
$V\sum_i(n_i-\frac12)(n_{i+1}-\frac12)$, $V=2t$, and a Hubbard chain
with $U\sum_i(n_{i\uparrow}-\frac12)(n_{i\downarrow}-\frac12)$, $U=4t$.
Written this way, both have their ground state at half filling.
`get_spectral_function` sums over the lowest `nex` eigenstates of the
sectors $N+1$ and $N-1$:

```python
from dmrgpy import fermionchain
fc = fermionchain.Fermionic_Chain(n)                   # spinless fermions
h0 = sum(-fc.Cdag[i]*fc.C[i+1] - fc.Cdag[i+1]*fc.C[i] for i in range(n-1))
h0 = h0 + 2.0*sum((fc.N[i]-0.5)*(fc.N[i+1]-0.5) for i in range(n-1))
fc.set_hamiltonian(h0)
hc = fermionchain.Spinful_Fermionic_Chain_Native(n)    # Hubbard chain
h1 = sum(-cd[i]*c[i+1] - cd[i+1]*c[i] for i in range(n-1)
         for (cd, c) in ((hc.Cdagup, hc.Cup), (hc.Cdagdn, hc.Cdn)))
h1 = h1 + 4.0*sum((hc.Nup[i]-0.5)*(hc.Ndn[i]-0.5) for i in range(n))
hc.set_hamiltonian(h1)

fc.set_conserved_sector(Nf=n//2)                  # the N-particle ground state
(x, Aw, info) = fc.get_spectral_function(i=0, es=np.linspace(-4, 4, 400),
                                         delta=0.1, nex=20, return_poles=True)
print(info["mu"], info["gap"])                    # mu and the charge gap
hc.set_conserved_sector(Nf=n, Sz=0)               # half-filled Hubbard chain
(x, Aw) = hc.get_spectral_function(i=0, spin="up", es=np.linspace(-6, 6, 400),
                                   delta=0.2, nex=20)
```

On a small chain `mode="ED"` sums over all the states of the two sectors, the
reference for `nex`.

The chemical potential $\mu=(E_0^{N+1}-E_0^{N-1})/2$ is subtracted by
default, so the gap is centered at $\omega=0$. Pass `shift=None` to keep
the raw frequencies. On an empty or a full band $\mu$ is not defined, so
`shift=None` is needed there. `info` also gives the charge gap
$E_0^{N+1}+E_0^{N-1}-2E_0^N$ and the two halves separately. On a spinful
chain `spin="up"` or `spin="dn"` selects the spin, and the local density
of states is the sum of the two.

A Hamiltonian that conserves no charge, for instance with a pairing term,
has no sectors. `get_spectral_function` then sums the two correlators of
`get_dynamical_correlator`, and $\omega=0$ is the chemical potential that is
in $H$. `submode="KPM"` or another one asks for the same route on any chain,
also with `T=` for a finite temperature. The average over a degenerate ground
level, `manifold=True`, takes this route too. The gap of an insulator
is then centered at $\mu$ and not at $\omega=0$, unless we subtract $\mu N$
from $H$.

For a broad continuum, we build the two halves with
`get_dynamical_correlator`. The second operator acts first on the ground
state, so $(c_i,c_i^\dagger)$ is the addition part and
$(c_i^\dagger,c_i)$ the removal part. In a sector, each half runs in the
sector it reaches, $N+1$ or $N-1$, and an operator without a definite
charge, such as $S^x$, is split into its $S^+$ and $S^-$ parts:

```python
es = np.linspace(0, 4, 200)                       # fc is still at Nf=n//2
(x, yp) = fc.get_dynamical_correlator(name=(fc.C[0], fc.Cdag[0]), es=es, delta=0.1)
(x, yh) = fc.get_dynamical_correlator(name=(fc.Cdag[0], fc.C[0]), es=es, delta=0.1)
w = np.concatenate([-es[::-1], es])               # removal at w<0, addition at w>0
A00 = np.concatenate([yh.real[::-1], yp.real])
```

The frequency is measured from the energy of the $N$-particle ground
state, without the $\mu$ shift. See
`examples/dynamical_correlator/sector_spectral_function_hubbard`, where the
Mott gap opens with $U$.

### Local density of states

![Local density of states of a fermion chain](img/dynamical-correlators_ldos.png#only-light)
![Local density of states of a fermion chain](img/dynamical-correlators_ldos-dark.png#only-dark)

The figure shows $A_i(\omega)$ of an open chain of 20 spinless fermions at
half filling, with the Hamiltonian of `fc` above at two values of $V$,
from `get_spectral_function` with `nex=50` and $\delta=0.1$, at a site in
the middle (left) and at the edge (right). At $V=0$ the result lies on the
exact free-fermion spectrum (dashed), 20 levels inside the band
$|\omega|<2t$. In the middle of the chain the weight piles up at the band
edges, as in $1/\sqrt{4t^2-\omega^2}$, and at the edge it is largest at the
band center. At $V=3t$ the chain is a charge density wave, a gap of about
$t$ opens at $\omega=0$, the chemical potential, and the weight moves to
around $\pm V$. There the 50 states hold 79 per cent of the weight at the
middle site, as `info["particle"]["captured"]` and
`info["hole"]["captured"]` tell, so part of the high-energy spectrum is
missing.

??? example "Code of this figure (docs/figures/dynamical-correlators_ldos/)"

    ```python title="compute.py"
    --8<-- "dynamical-correlators_ldos/compute.py"
    ```

    ```python title="plot.py"
    --8<-- "dynamical-correlators_ldos/plot.py"
    ```

### Mott gap of the Hubbard chain

![Mott gap of the Hubbard chain](img/dynamical-correlators_spectral_function.png#only-light)
![Mott gap of the Hubbard chain](img/dynamical-correlators_spectral_function-dark.png#only-dark)

The left panel shows $A_{ii}(\omega)$ at a bulk site of a half-filled
Hubbard chain with $n=12$, from the KPM pairs
$(c_{i\uparrow},c^\dagger_{i\uparrow})$ and
$(c^\dagger_{i\uparrow},c_{i\uparrow})$, built as above but on `hc`, with
$\delta=0.25$ and the interaction of `hc` above, so that $\mu=0$. At
$U=0$ the result lies on the exact free-fermion spectrum (dashed), drawn
with the same KPM kernel. As $U$ grows, the band splits into a lower and
an upper Hubbard band. The right panel shows the charge gap from the
sectors $N-1$, $N$ and $N+1$. The finite chains stay above the Lieb-Wu
gap of the infinite chain (dashed) because of the level spacing, and
approach it as $n$ grows. For these sectors we use
$U\sum_in_{i\uparrow}n_{i\downarrow}$, and $\mu$ comes out exactly at
$U/2$, as particle-hole symmetry requires.

??? example "Code of this figure (docs/figures/dynamical-correlators_spectral_function/)"

    ```python title="compute.py"
    --8<-- "dynamical-correlators_spectral_function/compute.py"
    ```

    ```python title="plot.py"
    --8<-- "dynamical-correlators_spectral_function/plot.py"
    ```

## Any pair of operators

`name=(A, B)` accepts any operators built from the chain operators, for
example a bond operator of the Hubbard chain:

```python
hc.set_conserved_sector()                  # the global ground state
A = hc.Cdagup[0]*hc.Cup[1]
(x, y) = hc.get_dynamical_correlator(name=(A, A.get_dagger()), es=es, delta=0.1)
```
