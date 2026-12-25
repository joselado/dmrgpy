# Purification

On this page we write the thermal density matrix as a pure state on a
larger chain, so that a thermal average is an ordinary expectation value.
We use a spin-1/2 Heisenberg chain at the temperature $T$:

```python
from dmrgpy import thermal
n = 6
tc = thermal.Thermal_Spin_Chain(["S=1/2"]*n, T=0.5)
h = sum(tc.Sx[i]*tc.Sx[i+1] + tc.Sy[i]*tc.Sy[i+1] + tc.Sz[i]*tc.Sz[i+1]
        for i in range(n-1))
tc.set_hamiltonian(h)
```

## The purified state

Each physical site gets an ancilla site. The product of
singlets between each site and its ancilla is a pure state whose reduced
density matrix on the physical chain is $\rho\propto\mathbb 1$, the
$T=\infty$ state. Evolving it in imaginary time with the physical $H$,

$$|\Psi(\beta)\rangle=e^{-\beta H/2}|\Psi(0)\rangle,$$

with $\beta=1/T$ the inverse temperature, and tracing out the ancillas
gives $\rho(T)\propto e^{-\beta H}$.

```python
tc.get_gs()                                   # builds |Psi(beta)>
E = tc.MBChain.vev(h).real                    # thermal energy
czz = tc.MBChain.vev(tc.Sz[0]*tc.Sz[1]).real  # thermal <Sz_0 Sz_1>
```

`tc.Sx`, `tc.Sy`, `tc.Sz` are the operators of the physical sites, and
`tc.MBChain` is the doubled chain that holds the purified state. Static
expectation values on `tc.MBChain` are thermal averages. A dynamical
correlator on `tc.MBChain` is not the thermal one. For a spectrum, give `T=`
to `get_dynamical_correlator` of an ordinary chain, as in
[Thermal averages](thermal-averages.md#spectra-at-finite-temperature).
`T=0` gives the ordinary ground state. After a change of `tc.T` or
of a keyword below, call `tc.get_gs()` again before reading `tc.MBChain`,
which then holds the new state. The imaginary-time evolution
is accurate to about $10^{-6}$ relative at the defaults. The keywords are:

- `T`: the temperature, in the units of $H$, also set later as `tc.T`.
- `tc.anneal_step`: the imaginary-time step times the spectral width of
  $H$ (default 2). Smaller is more accurate and slower.
- `tc.anneal_order`: the order of the expansion of each step (default 8).
- `tc.anneal_method`: `"taylor"`, the expansion of each step, or `"implicit"`,
  implicit steps whose number grows as $\log\beta$. By default the code
  picks the cheaper one.
- `tc.MBChain.maxm`: the bond dimension of the purified state. It needs
  to be larger at intermediate temperatures.

See `examples/finite_temperature/thermal_purification_VS_exact`.

## Specific heat

The specific heat is the energy variance divided by $T^2$,

$$C(T)=\frac{\langle H^2\rangle_T-\langle H\rangle_T^2}{T^2},$$

so we measure it in the purified state, with no numerical derivative. It
is what a calorimeter measures.

```python
C = tc.MBChain.gs_energy_fluctuation()**2/tc.T**2   # specific heat
```

![Thermal energy and specific heat of the Heisenberg chain](img/finite-temperature_specific_heat.png#only-light)
![Thermal energy and specific heat of the Heisenberg chain](img/finite-temperature_specific_heat-dark.png#only-dark)

The figure shows the thermal energy and the specific heat per site of a
spin-1/2 Heisenberg chain with $n=10$. The reference is the full spectrum
of the chain (dashed lines). Purification agrees with it to $10^{-5}$ at
every temperature. $C(T)$ has a broad maximum near $T\approx0.46J$, the
scale of the antiferromagnetic correlations. The METTS points are
discussed in [METTS](metts.md#metts).

??? example "Code of this figure (docs/figures/finite-temperature_specific_heat/)"

    ```python title="compute.py"
    --8<-- "finite-temperature_specific_heat/compute.py"
    ```

    ```python title="plot.py"
    --8<-- "finite-temperature_specific_heat/plot.py"
    ```
