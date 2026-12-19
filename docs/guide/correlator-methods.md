# Choosing a correlator method

The `submode` keyword of `get_dynamical_correlator` selects how
$S_{AB}(\omega)$ is computed. All the methods return the same quantity,
defined in [Dynamical correlators](dynamical-correlators.md#the-quantity).
The examples use a spin-1/2 Heisenberg chain with $n=10$:

```python
import numpy as np
from dmrgpy import spinchain
n = 10
sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
        for i in range(n-1))
sc.set_hamiltonian(h)
es = np.linspace(-0.5, 3.5, 60)            # CVM solves once per frequency
```

## The methods

- `"KPM"` (default): the Kernel Polynomial Method. It expands the spectrum
  in Chebyshev polynomials of $H$ and gives the whole frequency range at
  once, at a cost that grows as $1/\delta$. For a first look and broad spectra.
- `"CVM"`: the correction-vector method, one linear system per frequency.
  It is accurate at each $\omega$, and the cost grows with the number of
  points in `es`. For a narrow window or a sharp peak.
- `"CVM_explicit"`: the resolvent equation
  $(E_0+\omega+i\delta-H)\vert y\rangle=B\vert\mathrm{GS}\rangle$ solved
  directly by sweeps, for any pair, with an estimate of its own error.
- `"ROOTN"`: the root-$N$ Krylov correction vector of Nocera and Alvarez
  ([arXiv:2204.03165](https://arxiv.org/abs/2204.03165)), the resolvent in
  `N` smaller steps. For high frequencies; the most expensive method.
- `"TD"`: real-time evolution of $C(t)=\langle A(t)B(0)\rangle$ and a Fourier
  transform with the damping $e^{-\delta t}$, with the propagator of
  [Real-time evolution](real-time.md). For fine resolution at a low cost.
- `"TDZ"`: the same on a complex-time contour (Cao, Lu, Stoudenmire and
  Parcollet, [arXiv:2311.10909](https://arxiv.org/abs/2311.10909)). The
  bond dimension grows more slowly than in `"TD"`, so it reaches longer times.
- `"EX"`: an explicit sum over the lowest `nex` excited states found by
  DMRG. For a few low-energy states, for example in a small gapped system.
- `"SECTOR"`: an explicit sum over the lowest `nex` eigenstates of the
  sector of $B|\mathrm{GS}\rangle$ ($N+1$ for $c^\dagger$, $S^z+1$ for
  $S^+$). Sharp low-energy poles at converged energies, with the weights
  of those states.
- `"TASK"`: tangent-space Krylov (Kovalska, von Delft and Gleis,
  [arXiv:2510.07279](https://arxiv.org/abs/2510.07279)), poles at all
  frequencies with an error bar on each, weakest for multi-particle continua.
- `"ED"` and `"INV"` (`mode="ED"` only): the exact Lehmann sum and the
  exact resolvent, the references to check the other methods.
- `"maxent"`: the smoothest spectrum with the first `n` moments of $H-E_0$
  (`n=6` by default), the envelope without separate peaks and without
  `delta` ([Post-processing tools](post-processing.md)).
- `"CVMimag"`: experimental, the resolvent continued to the real axis from
  above it. Prefer `"CVM_explicit"`.

As a rule: KPM for the full spectrum, CVM or TD for a narrow window at
high resolution, TDZ when TD needs too large a bond dimension, EX or
SECTOR when a few states are enough, TASK for sharp poles with an error
bar on each.

![Six methods against ED](img/correlator-methods_comparison.png#only-light)
![Six methods against ED](img/correlator-methods_comparison-dark.png#only-dark)

The figure shows the local correlator $S^{zz}_{00}(\omega)$ at the edge of
a Heisenberg chain with $n=10$ and exchange $J=1$, as in `h`, computed
with six methods and the same $\delta=0.1$. The dashed lines are ED. The
number next to each curve is the largest deviation from ED, relative to
the peak height. CVM, TD, TDZ and SECTOR fall on the exact Lehmann sum.
The KPM lines are narrower and taller than the Lorentzian lines of ED
(dotted), as the
[line shape of KPM](dynamical-correlators.md#the-quantity) says. Against
ED with the same KPM kernel, KPM agrees to 0.1 per cent. EX with `nex=20`
misses all the weight above $\omega\approx1.2J$, because the states that
carry it are not among its 20 states.

??? example "Code of this figure (docs/figures/correlator-methods_comparison/)"

    ```python title="compute.py"
    --8<-- "correlator-methods_comparison/compute.py"
    ```

    ```python title="plot.py"
    --8<-- "correlator-methods_comparison/plot.py"
    ```

```python
pair = (sc.Sz[0], sc.Sz[0])
(x, y) = sc.get_dynamical_correlator(submode="CVM", name=pair, es=es, delta=0.1)
(x, y) = sc.get_dynamical_correlator(submode="TD", name=pair, es=es, delta=0.1, dt=0.05)
(x, y) = sc.get_dynamical_correlator(submode="EX", name=pair, es=es, delta=0.1, nex=20)
(x, y) = sc.get_dynamical_correlator(mode="ED", submode="ED", name=pair, es=es, delta=0.1)
```

## Keywords of each method

The accuracy of every method also depends on the ground state itself, so
`maxm` and `nsweeps` ([Ground state](ground-state.md)) come first.

- `sc.kpmmaxm` (KPM): the bond dimension of the Chebyshev vectors. The
  default `None` takes `maxm`. The vectors carry more entanglement than
  the ground state, so a long gapless chain can need a larger value; a
  warning names `kpmmaxm` when the truncation spoils the moments.
- `sc.compress_method` (KPM and CVM): how the vectors are truncated to
  their bond dimension. The default `"auto"` is the fast one, which samples
  the vector with random states. Set `"deterministic"` to check that a
  curve does not depend on it.
- `sc.kpm_scale` (KPM, default 0.7): how much of $[-1,1]$ the spectrum of
  $H$ fills after rescaling. Do not go below 0.5, where the expansion
  becomes unstable.
- `sc.kpm_n_scale` (KPM, default 1): a positive integer that multiplies the
  number of Chebyshev moments, for a line sharper than $2\delta$.
- `sc.kpm_extrapolate = True` (KPM): computes the moments of a broader line
  and extrapolates them to the requested `delta`. Check it against the
  full calculation on a small chain before using it in a scan.
- `kernel=` (KPM): `"jackson"` (default) or `"hodc"`, the high-order
  kernel of [arXiv:2512.03149](https://arxiv.org/abs/2512.03149). The
  second is more accurate on a smooth continuum, but it can be slightly
  negative and is more sensitive to a small `kpmmaxm`.
- `sc.cvm_maxm` (CVM, CVM_explicit and CVMimag): the bond dimension of the
  correction vector. By default it follows `sc.maxm`.
- `sc.cvm_tol` (CVM): the relative tolerance of the solver (default
  $10^{-5}$). If a frequency point warns that it did not converge,
  increase `cvm_maxm`.
- `sc.cvm_weight_tol` (CVM_explicit, default $10^{-2}$): the relative
  error accepted on the spectral weight, estimated from the truncation; a
  warning names `cvm_maxm` when the estimate is larger.
- `sc.inverse_nsweeps` (CVM_explicit, default 10): the largest number of
  sweeps. A warning names it when the weight still changes at the end.
- `N` and `nkry` (ROOTN, defaults 8 and 20): the number of steps and the
  Krylov dimension. Larger `N` helps at high frequency when `nkry` is
  small.
- `dt` and `damping_periods` (TD and TDZ): the time step, and the total
  time $T$ in units of $1/\delta$ (default 6). The resolution is set by
  $T$.
- `damping` and `predict` (TD): the time window, `"exp"` (default, a
  Lorentzian line), `"gaussian"` (faster decaying tails, line 1.2 times
  wider) or `"parzen"`, and linear prediction of $C(t)$ to longer times
  (default `True`), which makes the line sharper and more accurate when
  the simulated time is short.
- `split` (TD, default `False`): `True` evolves $B\vert\mathrm{GS}\rangle$
  forward and $A^\dagger\vert\mathrm{GS}\rangle$ backward, each to half the
  time, and takes their overlap, since
  $\langle A(t)B(0)\rangle=\langle A(t/2)B(-t/2)\rangle$ (Kennes and
  Karrasch, [arXiv:1404.3704](https://arxiv.org/abs/1404.3704)). Each
  state then needs the bond dimension of half the time, and a real
  Hamiltonian needs half the time steps. It gains most while the
  excitation has not crossed the chain at $T/2$; on a short chain,
  compare it with `split=False`.
- `alpha0` and `n_max` (TDZ, defaults 0.1 and 4): the angle of the time
  contour and the order of the expansion back to real time. A larger
  `alpha0` needs a smaller bond dimension but a larger `n_max`, at most 4.
- `nex` (EX and SECTOR): the number of states in the sum. With
  `return_poles=True`, SECTOR returns `info["captured"]`, the fraction of
  the weight $\langle\mathrm{GS}|B^\dagger B|\mathrm{GS}\rangle$ that its
  states hold, and it warns below 0.9; increase `nex` then.
- `nkry` (TASK, default 100): TASK runs a Lanczos of `nkry` steps in the
  tangent space of the ground state, the states made by changing one
  tensor of its MPS; raise `nkry` when a pole still moves with it. A
  warning appears when a pole whose line is visible on `es` has an energy
  spread above `delta`: it is then not one line at that resolution, and
  a larger `nkry` does not help. With `return_poles=True` the call
  returns a third value, `info`, and the square root of
  `info["variance"]` is a lower bound of that spread for each pole.
  `info["missing_weight"]` is the part of the sum rule
  $\int S_{AB}(\omega)d\omega=\langle\mathrm{GS}|AB|\mathrm{GS}\rangle$
  outside the tangent space, with its own warning. It is not zero for a
  bond operator, or for $c_i$ on a state of mixed fermion parity, which
  needs a ground state of definite parity.
- `maxm` with `sc.cutoff = 0` (TASK): the tangent space grows with the
  bond dimension of the state, and a continuum of several particles, such
  as the spinon continuum of a spin chain, needs a large tangent space
  even when the ground state is converged. The default
  [`sc.cutoff`](solver.md#sweep-schedule), the smallest Schmidt weight
  kept, stops the bond dimension, so a larger `maxm` alone does not move
  the poles. Against both warnings, set `sc.cutoff = 0` and raise `maxm`
  first, since this also improves the ground state.
- `expand_bonds=k` with `expand_rounds="auto"` (TASK, off by default,
  `k=16` is a good start): enlarges the tangent space and keeps the state.
  Each round adds at most `k` states to each bond of the MPS, where the
  poles visible on `es` are not yet eigenstates, until the curve stops
  moving; a warning appears when it still moves after the last round.
  Use it when `maxm` cannot be raised: on a ground state converged at a
  modest `maxm` the rounds reach the accuracy of a much larger one. With
  `return_poles=True`, `info["rounds"]["change"]` is the change of the
  curve between the last two rounds, relative to its peak, about the
  error of the round before. It does not see an error of the ground
  state itself, which only `maxm` removes, and neither does the spread
  warning after the rounds: check the curve against a call at a larger
  `maxm`, or with `"CVM_explicit"`.
- `pad_bonds="full"`, or `expand_bonds=k` with `expand_rounds=2` (TASK):
  for a state of small bond dimension, a product state or one member of a
  degenerate pair solved in its own sector, which misses part of the
  weight. `pad_bonds="full"` gives the exact spectrum of a short chain,
  and the two rounds are the cheaper cure for a product state.

## Degenerate ground states

With `mode="ED", submode="ED"`, a degenerate ground state is handled by
averaging the correlator over all the states with excitation energy below
`dex` (default $10^{-5}$), with equal weights. This is a hard cutoff, so in
a scan where a level splitting crosses `dex` (a Zeeman field, for example)
the result jumps. A warning appears when a level is close to `dex`. For a
scan, use a small temperature instead, `T=0.01`, which weights the states
with Boltzmann factors and changes smoothly ([Thermal averages](thermal-averages.md)).

With DMRG, the correlator is that of the one state the solver finds, an
arbitrary member of a degenerate level. So on a degenerate level, compare
with the ED average on a small chain. See
`examples/kondo/atom_iets_orbital_resolved`.
