# Thermal averages

On these pages we compute thermal averages,

$$\langle O\rangle_T=\frac{\mathrm{Tr}\,[e^{-\beta H}O]}{\mathrm{Tr}\,e^{-\beta H}},
\qquad\beta=1/T.$$

There are three methods, and they differ in what they give and in the
size they reach:

- [Purification](purification.md): $e^{-\beta H}$ as a pure state on a
  chain with one ancilla per site. Static averages, with no statistical
  error, one state per temperature.
- [METTS](metts.md): a Monte Carlo sampling of weakly entangled states.
  Static averages and real-time thermal correlators, with a statistical
  error bar. It is built on imaginary-time evolution, on the same page.
- Exact diagonalization, below: a sum over the eigenstates. Statics and
  dynamics, exact, for small chains. It is the reference for the other two.

On this page we use a short spin-1/2 Heisenberg chain:

```python
from dmrgpy import spinchain
n = 8
sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
        for i in range(n-1))
sc.set_hamiltonian(h)
```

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

At $T>0$ the expectation value needs `mode="ED"`. The dynamical
correlator returns the frequencies `es` and the thermal spectral function
`cs`, in the convention of [Dynamical correlators](dynamical-correlators.md).
The
[correlation matrix](entanglement.md#single-particle-correlation-matrix),
here $\langle S^z_iS^z_j\rangle_T$ for the list of operators we give, is
computed with exact eigenstates too. The sum uses the full spectrum when
the Hilbert space has at most about 2000 states. Above that, only the
`n=` lowest states are used, and the call stops if the last one still has
a large Boltzmann weight. The dynamical correlator diagonalizes $H$ block
by block when it conserves $S_z$ or the electron number, so there the
limit is 2000 states per block. The ED dynamical correlator is the exact
reference for `metts_dynamical_correlator` (see
`examples/finite_temperature/dynamical_metts_VS_ED`). The keywords are:

- `T`: the temperature, in the units of $H$ (default 0).
- `n`: the number of lowest eigenstates in the sum, when the Hilbert
  space is too large for the full spectrum.
