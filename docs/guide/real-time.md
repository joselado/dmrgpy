# Real-time evolution

On this page we evolve a state in real time,
$|\psi(t)\rangle=e^{-iHt}|\psi(0)\rangle$, and measure an observable along
the way. The typical case is a quantum quench: we prepare the ground state
of a Hamiltonian $H_0$, change the Hamiltonian to $H_1$ at $t=0$, and follow
how observables oscillate, relax or thermalize. Here $H_0$ is a staggered
field and $H_1$ the Heisenberg chain:

```python
from dmrgpy import spinchain, timedependent
n = 20
sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
h0 = sum((-1)**i*sc.Sz[i] for i in range(n))              # staggered field
h1 = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
         for i in range(n-1))                             # Heisenberg chain
```

## Global quench

The ground state of $H_0$ is the Neel state. We evolve it with $H_1$ and
measure $\langle\psi(t)|S^z_0|\psi(t)\rangle$ at the times
$t=0,\,dt,\,2dt,\dots$:

```python
sc.set_hamiltonian(h0)
wf0 = sc.get_gs()                          # ground state of H0
sc.set_hamiltonian(h1)                     # quench to H1
(ts, sz) = timedependent.evolve_and_measure(sc, operator=sc.Sz[0],
                                            nt=200, dt=0.02, wf=wf0)
```

The keywords are:

- `operator`: the observable measured at each time. A list of observables,
  as `list(sc.Sz)`, gives an array with the time first and the observable
  second, from one evolution.
- `nt`, `dt`: the number of time steps (default 1000) and the time step
  (default 0.01). A smaller `dt` is more accurate.
- `wf`: the initial state. Without it, the ground state of the chain is
  used.
- `h`: the Hamiltonian of the evolution, if not the one of the chain. It
  may be a function `h(t)`, see [Drives and ramps](#drives-and-ramps).
- `T`: the temperature of the initial state (default 0). For $T>0$ the
  evolution starts from the thermal state $\rho=e^{-H/T}/Z$ of the
  Hamiltonian of the chain, and gives $\mathrm{Tr}[\rho\,O(t)]$. The
  Hamiltonian after the quench is then `h`.
- `mode="ED"`: exact evolution, the reference for small chains.
- `return_wf=True` (at $T=0$): also return the final state as a third output.
- `info=True`: also return, as the last output, the estimated errors of the
  final state.

The accuracy of the DMRG evolution is set by `sc.maxm` and `dt`. The
entanglement grows with time after a quench, so the bond dimension needed
grows too. When the result stops agreeing with a larger `maxm`, the
simulation has reached its maximum time. On `itensor_version=3` and
`"python"` the first and the last step are repeated with half the time step,
and with a larger bond dimension if the bonds are full. From this we estimate
how far the final state is from the exact one, `step_error` for `dt` and
`truncation_error` for `maxm`. A warning says which of the two to change
when local observables can be off by about 0.01.

The quench of a uniform chain can also be computed directly in the
thermodynamic limit, with no reflections from the edges, see
[Global quench of an infinite chain](infinite-dynamics.md#global-quench).

![Light cone of a domain wall in the XX chain](img/real-time_light_cone.png#only-light)
![Light cone of a domain wall in the XX chain](img/real-time_light_cone-dark.png#only-dark)

The figure shows a quench in the XX chain,
$H=J\sum_i(S^x_iS^x_{i+1}+S^y_iS^y_{i+1})$ with exchange $J=1$, and
$n=40$. The initial state is a domain wall, all spins up on the left half
and all down on the right half, and $x$ is the distance from the wall.
Left: $\langle S^z_x(t)\rangle$ from TDVP. The magnetization moves
only inside a cone of slope one (dashed lines), since the fastest
excitations have velocity $v=J$. Right: the profile at three times. The
model maps to free fermions, so the exact profile is known (dashed lines).
TDVP agrees with it to $10^{-4}$. At long times the profile approaches
$-\frac1\pi\arcsin(x/Jt)$ (dotted line).

??? example "Code of this figure (docs/figures/real-time_light_cone/)"

    ```python title="compute.py"
    --8<-- "real-time_light_cone/compute.py"
    ```

    ```python title="plot.py"
    --8<-- "real-time_light_cone/plot.py"
    ```

## Drives and ramps

When the Hamiltonian depends on time, `h` is a function that returns it at
the time $t$. The state follows $i\,\partial_t|\psi\rangle=H(t)|\psi\rangle$.
A drive with an oscillating field and a slow ramp are written in the same
way. Here a uniform field oscillates with frequency 2 along $x$, and we
follow the magnetization of the Heisenberg chain:

```python
import numpy as np
Mx = sum(sc.Sx)
drive = lambda t: h1 + 0.5*np.cos(2*t)*Mx
(ts, sz) = timedependent.evolve_and_measure(sc, operator=list(sc.Sz), h=drive,
                                            nt=100, dt=0.05, wf=wf0)
```

Every step uses $H$ in the middle of the step, so the error goes as $dt^2$
and `dt` has to be short compared with the period of the drive. The
`step_error` of `info=True` includes this error. For it we look at $H(t)$ at
five times in every step, and repeat up to three steps inside the run, where
$H(t)$ changes most. A pulse much shorter than `dt` can still fall between
these times. With `mode="ED"` the steps are converged, and only the times of
the output depend on `dt`.

## Local quench

`evolution_ABA` first applies an operator $A$ to the
state, for example a spin flip or an added electron, and then measures $B$:

$$\langle\psi|A^\dagger e^{iHt}Be^{-iHt}A|\psi\rangle.$$

Here we flip up the spin at the edge of the Heisenberg chain and follow
how the magnetization arrives at site 3:

```python
Sp0 = sc.Sx[0] + 1j*sc.Sy[0]               # S^+ on site 0
(ts, sz3) = timedependent.evolution_ABA(sc, A=Sp0, B=sc.Sz[3], nt=200, dt=0.02)
```

It takes the same keywords as `evolve_and_measure` and starts from the
ground state of the chain unless `wf` is given. With `T` it
starts from the thermal state and gives
$\mathrm{Tr}[\rho\,A^\dagger e^{iHt}Be^{-iHt}A]$. In a
[conserved sector](ground-state.md) $A$ may change the charge, for example
$c^\dagger$ at a fixed number of electrons. Note
that $A$ is applied as it is, so the state $A|\psi\rangle$ is not
normalized. To get the expectation value in the normalized state, divide
by $\langle\psi|A^\dagger A|\psi\rangle$. Here it is $\frac12$, since
$S^-_0S^+_0=\frac12-S^z_0$ and $\langle S^z_0\rangle=0$ in the singlet
ground state.

## Evolved states

To get the states themselves, `sc.exponential` returns
$e^{-iH_1t}|\psi(0)\rangle$ for one time $t$, and `evolve_WF` returns a
list of states, one for each time in `ts`. With the states, we compute any
overlap, for example the return amplitude $\langle\psi(0)|\psi(t)\rangle$:

```python
from dmrgpy import timeevolution
t = 0.2
wf1 = sc.exponential(-1j*t*h1, wf0)                     # e^{-iH1 t}|psi(0)>
wfs = timeevolution.evolve_WF(-h1, wf0, ts=[0.1, 0.2])  # one state per time
print(wf0.dot(wf1), wf0.dot(wfs[-1]))                   # the same amplitude
```

Note that `evolve_WF` applies $e^{+iHt}$ for the operator it is given, so
we pass `-h1` for the physical evolution. The number of steps of both
calls grows with the time and with the bandwidth of $H$, so for long times
we use `evolve_and_measure`. For many times, one call of `evolve_WF` is
faster than one `exponential` per time.

## Choosing the propagator

`sc.tevol_method` selects the algorithm, for example
`sc.tevol_method = "TEBD"`:

- `"TDVP"` (default): two-site TDVP. It works for any Hamiltonian and
  grows the bond dimension as needed. On `itensor_version=2` it is
  replaced by `"MPO"`, below.
- `"TDVP_GSE"`: one-site TDVP with global subspace expansion in the first
  steps only (Yang and White,
  [PRB 102, 094315 (2020)](https://arxiv.org/abs/2005.06104)). Use it when
  two-site TDVP grows the bond too slowly from a state with small bonds,
  for example a product state under longer-range terms. For a
  nearest-neighbor $H$, as in the quench above, two-site TDVP starts well.
- `"TDVP_CBE"`: one-site TDVP with controlled bond expansion (Li, Gleis
  and von Delft, [arXiv:2208.10972](https://arxiv.org/abs/2208.10972)), as in
  [One-site updates with bond expansion](solver.md#one-site-updates-with-bond-expansion).
  It also starts well from small bonds, and the bond keeps growing at
  every step, so it follows a quench whose entanglement grows for long. In a
  conserved sector on `itensor_version=3` the evolution takes `"TDVP"`, with
  a warning.
- `"TEBD"`: second-order Trotter evolution with two-site gates. Faster
  than TDVP, but only for nearest-neighbor Hamiltonians. A
  `Spinful_Fermionic_Chain_Native` Hubbard chain is nearest-neighbor, the
  interleaved `Spinful_Fermionic_Chain` is not. For a longer range the
  evolution takes `"TDVP"` and gives a warning. `"AUTO"` makes the same
  choice without a warning.
- `"MPO"`: a second-order Taylor expansion of $e^{-iH\,dt}$ applied as an
  MPO. It is less accurate than TDVP at the same bond dimension. The
  exact evolution conserves the norm, and a warning appears when it
  changes. Take then a smaller `dt`.

The same propagator is used by the `"TD"` and `"TDZ"` dynamical
correlators ([Choosing a correlator method](correlator-methods.md)), except
that `"TDZ"` takes the `"TDVP"` step when `"TEBD"` is set. For `"TEBD"` and
`"MPO"` the default `dt` of the correlators is shorter, so that the error of
their second-order step stays below about 1% of the peak. See
`examples/time_evolution/time_evolution_quench`.
