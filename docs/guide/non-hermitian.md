# Non-Hermitian Hamiltonians

On this page $H\neq H^\dagger$: gain and loss, complex or non-reciprocal
hopping, or the effective Hamiltonian of an open system between quantum
jumps (the full Lindblad dynamics is on [Open systems](open-systems.md)).
We find the levels of smallest real part with their left and right
states, the excited states, the time evolution and the dynamical
correlators. Our example is an interacting fermion chain with a staggered
imaginary potential $i\gamma(-1)^in_i$, a chain with gain and loss:

```python
from dmrgpy import fermionchain
n = 8
fc = fermionchain.Fermionic_Chain(n)
h = sum(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]
        + (fc.N[i]-0.5)*(fc.N[i+1]-0.5) for i in range(n-1))
h = h + sum(0.3j*(-1)**i*fc.N[i] for i in range(n))   # gamma = 0.3
h = h + 0.03*fc.N[0]            # a small field that splits a degeneracy
fc.set_hamiltonian(h)
```

## Levels and left and right states

For $H\neq H^\dagger$ the ground state is the eigenstate whose eigenvalue
has the smallest real part. Eigenstates come in left and right pairs,

$$H|\psi_R\rangle=E|\psi_R\rangle,\qquad
H^\dagger|\psi_L\rangle=E^*|\psi_L\rangle,\qquad
\langle\psi_L|\psi_R\rangle=1.$$

`gs_energy()` detects a non-Hermitian $H$ and evolves a random state in
[imaginary time](metts.md#imaginary-time-evolution) with $H$ itself, so
that the levels of smallest real part grow fastest. When several levels
share that real part, for example a complex-conjugate pair in a
PT-symmetric chain, the energies are read from a small diagonalization of
$H$ in the span of the last states of the evolution.

```python
e = fc.gs_energy()              # E; stores the right state as the ground state
es, res = fc.get_nh_levels()    # the levels of smallest real part, with residuals
e, psil, psir = fc.nhdmrg()     # non-Hermitian DMRG: E, left and right states
```

`get_nh_levels()` returns every level it finds, sorted by real part, with
its relative residual, so all the levels that share the smallest real part
come out; `vectors=True` also returns their right states. A level in a
symmetry sector the random start has no weight in does not appear. In a
conserved sector the levels are those of the sector.
At an exceptional point, where two levels and their states become one, the
level comes out once, here and in `get_excited()`.
`nhdmrg()` is non-Hermitian DMRG (NH-DMRG), which returns one pair.

The energy is not a variational bound, so the result is checked with the
residuals $\lVert H|\psi_R\rangle-E|\psi_R\rangle\rVert$ and
$\lVert H^\dagger|\psi_L\rangle-E^*|\psi_L\rangle\rVert$. When the check
fails, the pair is returned with a warning. The keywords are:

- `nhdmrg(tol=)`: the largest relative residual accepted (default `1e-4`).
  The cutoff alone leaves a residual of about $\sqrt{\text{cutoff}}$, so
  with `fc.cutoff` above $4\times10^{-10}$ the default is $5\sqrt{\text{cutoff}}$.
  `get_nh_levels(tol=)` is its own acceptance of a level (default `1e-3`).
- `nhdmrg(ntries=)`: how many times NH-DMRG restarts from a random state
  when the residual is too large (default 5).
- `fc.nh_gs_method`: `"imaginary_time"` (default) or `"nhdmrg"`, the
  route of `gs_energy()`. NH-DMRG is faster where it converges.
- `fc.maxm`: the state has to hold all the levels that share the real part
  at once, so a multiplet of many tied levels needs a larger bond
  dimension than one level does. Raise it when the check fails.

![Skin effect of the interacting Hatano-Nelson chain](img/excited-states_nonhermitian.png#only-light)
![Skin effect of the interacting Hatano-Nelson chain](img/excited-states_nonhermitian-dark.png#only-dark)

The figure shows the many-body skin effect of an interacting
Hatano-Nelson chain at half filling, with hopping $t\pm\gamma$ and a
nearest-neighbor repulsion $V=t$. On the left is the density of the right
ground state, $\langle\psi_R|n_i|\psi_R\rangle/\langle\psi_R|\psi_R\rangle$,
from `nhdmrg()` on 16 sites. It is flat at $\gamma=0$, and charge moves to
the left end as $\gamma$ grows. On the right is the charge moved into the
left half. The dashed curves are exact, since with open ends $H$ is a
similarity transform of a Hermitian chain, and ED on 10 sites agrees with
NH-DMRG to $10^{-14}$. The problem becomes ill conditioned fast with $n$
and $\gamma$; `nhdmrg` warns when it does not converge, and again each
time the unconverged state is used.

??? example "Code of this figure (docs/figures/excited-states_nonhermitian/)"

    ```python title="compute.py"
    --8<-- "excited-states_nonhermitian/compute.py"
    ```

    ```python title="plot.py"
    --8<-- "excited-states_nonhermitian/plot.py"
    ```

See `examples/non_hermitian/nh_levels_imaginary_time`, where the four
levels of smallest real part of a PT-symmetric XX chain come out together.

## Excited states

`get_excited_states(n)` and `get_excited(n)` give the excited states of a
non-Hermitian $H$ by the implicitly restarted Arnoldi method on matrix
product states. The states are right eigenvectors. The residual
$\lVert H\psi-E\psi\rVert$ of every state is stored in
`fc.excited_residuals`, and a warning names every state above the
tolerance; it tells you when `maxm` limits the result. One search finds
the copies of a degenerate level only in part, so check a highly
degenerate spectrum against `mode="ED"` on a small chain.

```python
eex, wfs = fc.get_excited_states(n=4)   # energies and right states
```

## Real-time evolution

For a non-Hermitian $H$, `evolve_and_measure` gives the normalized
$\langle\psi(t)|O|\psi(t)\rangle/\langle\psi(t)|\psi(t)\rangle$, the
no-jump trajectory of an open system. When the start decays much faster
than the slowest mode of $H$, the truncation error grows against the state,
since the slow modes take over the trajectory. The call then repeats the run
at a smaller `cutoff`, and warns when the error is still large. A start given
with `wf=` is taken as it is, so solve for it at a small `cutoff` too. The biorthogonal formulation uses a
second observable. We evolve a right state under $H$ and a left state under
$H^\dagger$, both from $|\psi(0)\rangle$:

$$O_{LR}(t)=\frac{\langle L(t)|O|R(t)\rangle}{\langle L(t)|R(t)\rangle},\qquad
|R(t)\rangle=e^{-iHt}|\psi(0)\rangle,\quad |L(t)\rangle=e^{-iH^\dagger t}|\psi(0)\rangle.$$

This is $\langle\psi(0)|e^{iHt}Oe^{-iHt}|\psi(0)\rangle$, the Heisenberg
picture of a non-Hermitian generator, and the quantity of the dynamical
quantum phase transitions of non-Hermitian chains. Here we quench a spin chain from the ground
state of a staggered field $H_0$ to $H=H_1$, the Heisenberg chain with an
imaginary field on its first site:

```python
from dmrgpy import spinchain
sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
h0 = sum((-1)**i*sc.Sz[i] for i in range(n))
h1 = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
         for i in range(n-1))
sc.set_hamiltonian(h0)
wf0 = sc.get_gs()
sc.set_hamiltonian(h1 + 0.3j*sc.Sz[0])     # non-Hermitian H1
(ts, sz, info) = sc.evolve_and_measure_biorthogonal(sc.Sz[2], wf0,
                                                   nt=100, dt=0.05, info=True)
```

A list of operators is measured along one evolution, with one column each.
The overlap $\langle L(t)|R(t)\rangle$ is conserved by the exact
evolution, so its drift `info["eps"]` checks the truncation, and the
method warns when it is large; then raise `sc.maxm` or lower `sc.cutoff`.
The drift does not see the error of the time step, so check `dt` by
halving it. When gain and loss pull the two states apart,
`info["beta"]`, the overlap $|\langle L|R\rangle|$ of the unit states,
decays, and the error of $O_{LR}$ can then be much larger than the drift.
The method follows Javanmard and Kazemian
([arXiv:2609.15099](https://arxiv.org/abs/2609.15099)), with each state
truncated on its own.

## Dynamical correlators

For a non-Hermitian $H$ the ground state is a pair of left and
right eigenstates with energy $E_0$, and the levels are points in the
complex plane. `submode="KPM"` gives the density in that plane,

$$C(z)=\langle\psi_L|A\,\delta^2(z-H)\,B|\psi_R\rangle,\qquad
\int d^2z\,C(z)=\langle\psi_L|AB|\psi_R\rangle,$$

at $z=E_0+\omega+i\delta$, with the delta function smoothed by the KPM
kernel. It is the non-Hermitian KPM of
[PRL 130, 100401](https://doi.org/10.1103/PhysRevLett.130.100401). It
recomputes the moments at every frequency, so it is much slower than the
Hermitian KPM.

```python
import numpy as np
omegas = np.linspace(0., 4., 20)                # frequencies
w, d = fc.get_dynamical_correlator(name=(fc.N[0], fc.N[0]), submode="KPM",
                                   E_max=10, delta=0.3, es=omegas)
```

- `E_max`: an upper bound on $\lVert z-H\rVert$ at every $z$ of the curve,
  by default a bound that is computed from the edges of the Hermitian and the
  anti-Hermitian part of $H$. For $\omega$ inside the spectrum this is about its full width,
  since $z$ starts at $E_0$. The largest $|E|$ alone can be too small, and
  the curve then diverges. A larger value does not change the weight of the
  density, only its resolution.
- `n`: the number of moments (default 200). The resolution in the plane is
  about $\pi E_\mathrm{max}/2n$, so a larger `E_max` needs more moments.

`"CVM"`, `"CVM_explicit"` and `"EX"` also work. They give a density per
unit of frequency along the real axis, as for a Hermitian $H$, with the
conjugate of the right ground state $|\psi_R\rangle$ in the place of
$\langle\psi_L|$. So their heights are not those of the KPM. A call with no
`submode` takes `"CVM"`, with a warning, and so do the submodes that need a
Hermitian $H$. `get_spectral_function` and `get_spin_spectral_function` are
made of the same resolvents. In them a level has its full weight only while
its imaginary part is less than `delta` away from that of $E_0$. Beyond it the
integral of its line over $\omega$ is zero, so take `delta` above the spread
of the decay rates when you need a weight. With `mode="ED"`, `submode="ED"` is the exact sum
over all the levels.

See `examples/non_hermitian/nhkpm_v3_VS_ED`.

The retarded Green's function `get_gr` takes the left ground state as the
bra,

$$G^R_{ij}(\omega)=\frac{\langle\psi_L|c_i\,(z-H+E_0)^{-1}c_j^\dagger|\psi_R\rangle
+\langle\psi_L|c_j^\dagger\,(z+H-E_0)^{-1}c_i|\psi_R\rangle}
{\langle\psi_L|\psi_R\rangle},\qquad z=\omega+i\delta.$$

For $H=\sum_{ab}t_{ab}c_a^\dagger c_b$ this is $[(z-t)^{-1}]_{ij}$, the
Green's function of the non-Hermitian hopping matrix:

```python
w, G = fc.get_gr(i=0, j=0, delta=0.3, es=np.linspace(-3., 3., 21))
```

At finite temperature the state is $\rho=e^{-H/T}/\mathrm{Tr}\,e^{-H/T}$, and
the correlator is the sum over pairs of levels

$$G_{AB}(z)=\sum_{nm}\frac{e^{-E_n/T}}{Z}\,
\frac{\langle L_n|A|R_m\rangle\langle L_m|B|R_n\rangle}{z-E_m+E_n},$$

with the left and right eigenstates. `submode="CVM"` and `"CVM_explicit"`
give its density along the real axis, `"KPM"` the density in the complex plane,
and `get_gr(T=T)` the retarded Green's function, which for free fermions is
$[(z-t)^{-1}]_{ij}$ at every temperature:

```python
w, d = fc.get_dynamical_correlator(name=(fc.N[0], fc.N[0]), submode="CVM",
                                   T=0.5, delta=0.3, es=omegas, mode="ED")
```

For $T\to0$ the bra is the left ground state, as in `get_gr`. With
`mode="DMRG"` each frequency is two linear solves on a chain of twice the
length, and a smaller `fc.cvm_maxm` makes them faster.

## Calls of the other pages

These calls of the Hermitian pages also take a non-Hermitian $H$:

- `gs_energy_generalized(A)`
  ([Generalized eigenvalue problem](excited-states.md#generalized-eigenvalue-problem)):
  $\lambda$ is the complex eigenvalue with the smallest real part, and
  `fc.e0` is the biorthogonal energy of the left and right states.
- `get_gs_degeneracy()`
  ([Ground-state degeneracy](excited-states.md#ground-state-degeneracy)):
  the count is over the real parts, so a complex-conjugate pair counts
  twice; `dmode="complex"` counts the levels at the complex value of
  $E_0$ instead.
- `timedependent.evolve_and_measure` ([Real-time evolution](real-time.md)):
  the normalized no-jump trajectory, as in
  [Real-time evolution](#real-time-evolution) above. With `T=` it starts from
  the thermal state of the Hamiltonian of the chain, and `h=` is the one of
  the evolution. Each of the two can be non-Hermitian. The state is
  $e^{-iht}\rho\,e^{ih^\dagger t}$ divided by its trace.
- `timedependent.evolution_DC(sc, name=(A,B))`: the correlator
  $\langle\psi_R|A\,e^{i(H-E_0)t}B|\psi_R\rangle$ in time, with the right
  ground state. It grows with $t$ when a level has
  $\mathrm{Im}\,E_n<\mathrm{Im}\,E_0$. With `T=` it is
  $\mathrm{Tr}\,[\rho\,A\,e^{iHt}B\,e^{-iHt}]$ with the $\rho$ of
  [Dynamical correlators](#dynamical-correlators), where the left states are the
  bras, so for $T\to0$ it does not join the value of `T=0`.
- `evolve_imaginary_time` ([Imaginary-time evolution](metts.md)): it goes to
  the level with the smallest real part.
- `get_dynamical_correlator` ([Dynamical correlators](dynamical-correlators.md)):
  with the submodes of [Dynamical correlators](#dynamical-correlators) above.
- `vev(O, T=T)`, `get_density(T=T)` and `get_correlation_matrix(T=T)`
  ([Thermal averages](thermal-averages.md)): the
  full trace $\mathrm{Tr}\,[e^{-H/T}O]/\mathrm{Tr}\,e^{-H/T}$. On DMRG it is
  $\langle L|O|R\rangle/\langle L|R\rangle$ with two purified states, one of
  $H$ and one of $H^\dagger$. A warning gives the error when their overlap is
  small, which happens at low $T$ and strong non-reciprocity. The averages are
  complex, also those of `get_density` and `get_magnetization`. For $T\to0$ it goes to $\langle\psi_L|O|\psi_R\rangle$, while
  `T=0` gives the average in the right ground state, so the two do not
  join. [METTS](metts.md#metts) needs a Hermitian $H$.
- `get_krylov_spectrum()`
  ([Spectrum from time evolution](open-systems.md#spectrum-from-time-evolution)):
  several complex levels of smallest real part at once.
- `gs_energy()` of an [infinite chain](infinite-chains.md): the complex
  energy per site of the right state of smallest real part, from imaginary
  time. The static averages, the entanglement and `evolve_and_measure` read
  this state, and the `h=` of a [quench](infinite-dynamics.md#global-quench)
  can be non-Hermitian too.
