# Purification

On this page we write the thermal density matrix as a pure state on a
larger chain, so that a thermal average is an ordinary expectation value.

Each physical site gets an ancilla site. The product of
singlets between each site and its ancilla is a pure state whose reduced
density matrix on the physical chain is $\rho\propto\mathbb 1$, the
$T=\infty$ state. Evolving it in imaginary time with the physical $H$,

$$|\Psi(\beta)\rangle=e^{-\beta H/2}|\Psi(0)\rangle,$$

and tracing out the ancillas gives $\rho(T)\propto e^{-\beta H}$.

```python
from dmrgpy import thermal
n = 6
tc = thermal.Thermal_Spin_Chain(["S=1/2"]*n, T=0.5)
h = sum(tc.Sx[i]*tc.Sx[i+1] + tc.Sy[i]*tc.Sy[i+1] + tc.Sz[i]*tc.Sz[i+1]
        for i in range(n-1))
tc.set_hamiltonian(h)
tc.get_gs()                                   # builds |Psi(beta)>
E = tc.MBChain.vev(h).real                    # thermal energy
czz = tc.MBChain.vev(tc.Sz[0]*tc.Sz[1]).real  # thermal <Sz_0 Sz_1>
```

`tc.Sx`, `tc.Sy`, `tc.Sz` are the operators of the physical sites, and
`tc.MBChain` is the doubled chain that holds the purified state. Static
expectation values on `tc.MBChain` are thermal averages. A dynamical
correlator on `tc.MBChain` is not the thermal one, so use METTS or ED for
those. `T=0` gives the ordinary ground state. After a change of `tc.T` or
of a keyword below, call `tc.get_gs()` again before reading `tc.MBChain`,
which then holds the new state. The imaginary-time evolution
is accurate to about $10^{-6}$ relative at the defaults. The keywords are:

- `tc.anneal_step`: the size of each imaginary-time step, in units of the
  spectral width (default 2). Smaller is more accurate and slower.
- `tc.anneal_order`: the order of the expansion of each step (default 8).
- `tc.anneal_method`: how $e^{-\beta H/2}$ is applied. `"taylor"` is the
  expansion above, `"implicit"` the implicit steps of
  [Imaginary-time evolution](metts.md#imaginary-time-evolution), whose number grows
  as $\log\beta$ and not as $\beta W$, with $W$ the spectral width. The
  default, `None`, takes the implicit steps on `itensor_version=3` at
  $T\le0.05$ (in units of the largest coupling) when they need far fewer
  solves than the expansion needs steps, that is on long chains, and the
  expansion otherwise. Setting `anneal_step` or
  `anneal_order` keeps the expansion. The implicit steps run on
  `itensor_version=3`, `"python"` and `"julia_live"`.
- `tc.anneal_options`: the keywords of `evolve_imaginary_time` for
  `"implicit"`, except `shift`. The default is `order=8` with `nsteps=2`:
  the $T=\infty$ state holds every energy of the spectrum, and the
  trapezoid rule is not accurate enough for it.
- `tc.MBChain.maxm`: the bond dimension of the purified state. It needs
  to be larger at intermediate temperatures.

See `examples/finite_temperature/thermal_purification_VS_exact`.

![Thermal energy and specific heat of the Heisenberg chain](img/finite-temperature_specific_heat.png#only-light)
![Thermal energy and specific heat of the Heisenberg chain](img/finite-temperature_specific_heat-dark.png#only-dark)

The figure shows the thermal energy and the specific heat per site of a
spin-1/2 Heisenberg chain with $n=10$. The specific heat is the energy
variance, $C(T)=(\langle H^2\rangle_T-\langle H\rangle_T^2)/T^2$, measured
in the purified state, so no numerical derivative is needed. The reference
is the full spectrum of the chain (dashed lines). Purification agrees with
it to $10^{-5}$ at every temperature. $C(T)$ has a broad maximum near
$T\approx0.46J$, the scale of the antiferromagnetic correlations. The
METTS points are discussed in [METTS](metts.md#metts).

??? example "Code of this figure (docs/figures/finite-temperature_specific_heat/)"

    ```python title="compute.py"
    --8<-- "finite-temperature_specific_heat/compute.py"
    ```

    ```python title="plot.py"
    --8<-- "finite-temperature_specific_heat/plot.py"
    ```
