# Thermal averages

On these pages we compute thermal averages,

$$\langle O\rangle_T=\frac{\mathrm{Tr}\,[e^{-\beta H}O]}{\mathrm{Tr}\,e^{-\beta H}},
\qquad\beta=1/T.$$

There are several ways, and they differ in what they give and in the
size they reach:

- `vev(O, T=T)`, below: the thermal average on any chain, by the purified
  state of the next item, which the code builds and keeps.
- [Purification](purification.md): $e^{-\beta H}$ as a pure state on a
  chain with one ancilla per site. Static averages, with no statistical
  error, one state per temperature.
- [METTS](metts.md): a Monte Carlo sampling of weakly entangled states.
  Static averages and real-time thermal correlators, with a statistical
  error bar. It is built on imaginary-time evolution, on the same page.
- Exact diagonalization, below: a sum over the eigenstates. Statics and
  dynamics, exact, for small chains. It is the reference for the others.
- [An infinite chain](infinite-chains.md#thermal-averages): static averages
  in the thermodynamic limit.

On this page we use a short spin-1/2 Heisenberg chain:

```python
from dmrgpy import spinchain
n = 8
sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
        for i in range(n-1))
sc.set_hamiltonian(h)
```

## Thermal average of an operator

We give the temperature to `vev`:

```python
czz = sc.vev(sc.Sz[0]*sc.Sz[1], T=0.5)          # <Sz_0 Sz_1> at T=0.5
e = sc.vev(h, T=0.5)                            # thermal energy
cv = sc.gs_energy_fluctuation(T=0.5)**2/0.5**2  # specific heat
```

This works for spins, fermions, bosons and mixed chains. In a
[conserved sector](ground-state.md) it is the canonical average, the trace
over the states of the sector only. The state of the last temperature is
kept, so several operators at one `T` cost one evolution. The bond dimension
`sc.maxm` controls the accuracy. It needs to be larger than for the ground
state, most of all at intermediate temperatures, and the code warns when it is
too small. The keywords are:

- `T`: the temperature, in the units of $H$ (default 0).
- `npow`: the power of the operator (default 1).
- `mode`: `"ED"` for the exact trace on a small chain.

The profiles of [Ground state](ground-state.md#expectation-values), such as
`get_magnetization` and `get_density`, take `T` too. So do `get_rdm`, the
entropies of sites, pairs and bonds, and the mutual information of
[Entanglement](entanglement.md). An entropy then holds the thermal entropy too:

```python
mz = sc.get_magnetization(T=0.5)[2]         # zero here, there is no field
s05 = sc.get_pair_entropy(i=0, j=5, T=0.5)  # of the sites 0 and 5
sl = sc.get_bond_entropy(i=3, j=4, T=0.5)   # of the sites 0 to 3
```

## Spectra at finite temperature

The thermal spectral function is what a neutron experiment or an STM measures
at temperature $T$,

$$S_{AB}(\omega)=\frac1Z\sum_{nm}e^{-E_n/T}\langle n|A|m\rangle
\langle m|B|n\rangle\,\delta(\omega-E_m+E_n).$$

We give the temperature to `get_dynamical_correlator`:

```python
import numpy as np
es, s = sc.get_dynamical_correlator(name=(sc.Sz[0], sc.Sz[0]), T=0.5,
                 delta=0.1, es=np.linspace(-3, 3, 301))
```

It has weight at negative frequencies, where a thermal excitation gives its
energy back. The calculation uses the purified state of the previous section,
and takes the submodes `"KPM"` (default), `"TASK"`, `"TD"`, `"TDZ"`, `"CVM"`,
`"CVM_explicit"` and `"ROOTN"` of
[Choosing a correlator method](correlator-methods.md). A pair
like $(C_i,C^\dagger_j)$ works in a conserved sector too. The average then
runs over the sector. The chain is doubled, so this
costs much more than the spectrum at $T=0$. `"KPM"` is much faster than the
methods that solve for each frequency or time. `"TASK"` gives sharp lines at a
temperature below the exchange or the hopping. At a higher temperature it
loses accuracy, and a warning says so.

The functions built from this correlator take `T=` too:
`get_spin_spectral_function` and `get_full_SS_correlator` for the spin
structure factor (the second one is the average of the three spin components,
a third of the first, and runs on ED unless `mode="DMRG"` is given),
`get_spectral_function` for the electron spectral function
$A_{ij}(\omega)$, the sum of the addition and the removal part, and `get_gr`
for the retarded Green's function:

```python
from dmrgpy import fermionchain
fc = fermionchain.Fermionic_Chain(6)
h0 = sum(-fc.Cdag[i]*fc.C[i+1] - fc.Cdag[i+1]*fc.C[i] for i in range(5))
fc.set_hamiltonian(h0 + 2.0*sum((fc.N[i]-0.5)*(fc.N[i+1]-0.5) for i in range(5)))
w, A = fc.get_spectral_function(i=0, T=0.5, delta=0.2, es=np.linspace(-4, 4, 201))
```

At $T>0$ the frequency $\omega=0$ is the chemical potential that is in $H$.
The lines of the two spectral functions are Lorentzians of half width `delta`,
as at $T=0$. On DMRG the KPM gives them to within three per cent of the peak, and
closer with `sc.kpm_n_scale=2`. Outside of the band of $H$, widened by some 40 per cent,
the tail of the lines is cut to zero, which shows on short chains only.
On a chain of electrons with spin, `i` and `j` of `get_gr` count the modes,
$2k$ for the up and $2k+1$ for the down electron of site $k$.

## Exact diagonalization

For small chains we sum over the eigenstates,
$\langle O\rangle_T=\sum_n p_n\langle n|O|n\rangle$ with
$p_n=e^{-E_n/T}/Z$. Three calls of earlier pages take a temperature
`T=`:

```python
czz = sc.vev(sc.Sz[0]*sc.Sz[1], mode="ED", T=0.5)
cm = sc.get_correlation_matrix(T=0.5, operators=[sc.Sz[i] for i in range(n)])
es, cs = sc.get_dynamical_correlator(mode="ED", submode="ED", T=0.5,
                                     name=(sc.Sz[0], sc.Sz[0]))
```

`submode="ED"` is the exact sum with Lorentzian lines. The submodes `"KPM"`,
`"TD"` and `"ROOTN"` give the same spectrum with the line shape of the DMRG
method of that name, which is what we compare a DMRG curve with. `"EX"` sums over
the `nex` lowest states, also on DMRG. It needs a temperature well below the
energy of the highest one, and a warning says when it is not.

The dynamical correlator returns the frequencies `es` and the thermal spectral function
`cs`, in the convention of [Dynamical correlators](dynamical-correlators.md).
The
[correlation matrix](entanglement.md#single-particle-correlation-matrix),
here $\langle S^z_iS^z_j\rangle_T$ for the list of operators we give, is
computed with exact eigenstates too. $H$ is diagonalized block by block
when it conserves $S^z$ or the electron number, and the sum uses the full
spectrum when each block has at most 2000 states. Above that, the two
static averages use only the `n=` lowest states, and the call stops if the
last one still has a large Boltzmann weight. The ED dynamical correlator is
the exact reference for `metts_dynamical_correlator` (see
`examples/finite_temperature/dynamical_metts_VS_ED`). The keywords are:

- `T`: the temperature, in the units of $H$ (default 0).
- `n`: the number of lowest eigenstates in the sum of the static averages,
  when a block is too large for the full spectrum.
