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

## Exact diagonalization

For small chains we sum over the eigenstates,
$\langle O\rangle_T=\sum_n p_n\langle n|O|n\rangle$ with
$p_n=e^{-E_n/T}/Z$. Here `sc` is a short chain, `n` of about 10 sites:

```python
sc.vev(sc.Sz[0]*sc.Sz[1], mode="ED", T=0.5)
sc.get_correlation_matrix(T=0.5, operators=[sc.Sz[i] for i in range(n)])
sc.get_dynamical_correlator(mode="ED", submode="ED", T=0.5,
                            name=(sc.Sz[0], sc.Sz[0]))
```

The default `vev` on a DMRG chain raises at `T>0`, so `mode="ED"` is
needed. The sum uses the full spectrum when the Hilbert space has at most about
2000 states. Above that, only the `n=` lowest states are used, and an
error is raised if the last one still has a large Boltzmann weight. The
dynamical correlator diagonalizes $H$ block by block when it conserves
$S_z$ or the electron number, so there the limit is 2000 states per block:
12 spins 1/2 take a few seconds. The
ED dynamical correlator is the exact reference for
`metts_dynamical_correlator` (see
`examples/finite_temperature/dynamical_metts_VS_ED`).

- `T`: temperature of `get_correlation_matrix` (default 0). Finite $T$ is
  computed with exact eigenstates, for small chains.
