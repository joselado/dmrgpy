# Choosing a correlator method

The `submode` keyword of `get_dynamical_correlator` selects how the
spectral density $S_{AB}(\omega)$ of a pair of operators $(A,B)$ is
computed, in the ground state $\vert\mathrm{GS}\rangle$ of energy $E_0$ and
with the broadening $\delta$ (`delta`). All the methods return the same
quantity, defined in [Dynamical correlators](dynamical-correlators.md#the-quantity).
The examples use a spin-1/2 Heisenberg chain with $n=10$:

```python
import numpy as np
from dmrgpy import spinchain
n = 10
sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
        for i in range(n-1))
sc.set_hamiltonian(h)
es = np.linspace(-0.5, 3.5, 60)   # the frequencies; CVM solves once per frequency
```

## The methods

- `"KPM"` (default): the Kernel Polynomial Method. It expands the spectrum
  in Chebyshev polynomials of $H$, from the moments
  $\langle\mathrm{GS}\vert A\,T_k(H)B\vert\mathrm{GS}\rangle$ of the Chebyshev
  vectors $T_k(H)B\vert\mathrm{GS}\rangle$, and gives the whole frequency
  range at once, at a cost that grows as $1/\delta$. For broad spectra.
- `"CVM"`: the correction-vector method, the linear system
  $(E_0+\omega+i\delta-H)\vert y\rangle=B\vert\mathrm{GS}\rangle$ solved by
  sweeps at each frequency, for any pair, with an estimate of its own
  error. It is accurate at each $\omega$, and the cost grows with the
  number of points in `es`. For a narrow window or a sharp peak.
- `"CVM_explicit"`: the same solve under its older name. In a conserved
  sector the two take different iterative solvers, without the error
  estimate, and a warning says so.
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
- `"maxent"`: the smoothest spectrum with the first six moments of $H-E_0$
  (keyword `n`, not the number of sites), the envelope without separate
  peaks and without `delta` ([Post-processing tools](post-processing.md)).
  `bnds=(a, b)` is the energy interval that holds the spectrum, in the
  units of $H$; by default it is taken from the last two moments.
- `"CVMimag"`: experimental, the resolvent continued to the real axis from
  above it. Prefer `"CVM"`.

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
(dotted), as the [line shape of KPM](dynamical-correlators.md#the-quantity)
says. Against ED with the same KPM kernel, KPM agrees to 0.1 per cent. EX with `nex=20`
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

### KPM

- `sc.kpmmaxm` (KPM): the bond dimension of the Chebyshev vectors. The
  default `None` takes `maxm`. The vectors carry more entanglement than
  the ground state, so a long gapless chain can need a larger value; a
  warning names `kpmmaxm` when the truncation spoils the moments. Only the
  vectors need the larger bond, so the cheap way to an accurate curve is to
  converge the ground state at the `maxm` it needs, and to raise only
  `kpmmaxm`.
- `sc.compress_method` (KPM): how the vectors are truncated to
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
  kernel of [arXiv:2512.03149](https://arxiv.org/abs/2512.03149), with its
  order `hodc_order` (6 by default). The second is more accurate on a
  smooth continuum, but it can be slightly negative and is more sensitive
  to a small `kpmmaxm`. With `hodc_order=1` the line is the Lorentzian of
  half width `delta`, the same line as CVM and TD, to about one per cent of
  the peak, and closer with `kpm_n_scale=2`.

### CVM

- `sc.cvm_maxm` (CVM, CVM_explicit and CVMimag): the bond dimension of the
  correction vector. By default it follows `sc.maxm`.
- `sc.cvm_solver` (CVM): `"direct"` (default), the sweeps above, or
  `"cg"`, a conjugate gradient with the relative tolerance `sc.cvm_tol`
  (default $10^{-5}$), less accurate when `cvm_maxm` is small. A third
  one, `"variational"`, minimizes a functional, and is a check for a
  Hermitian pair $A=B^\dagger$: its weight is a lower bound. A warning
  names `sc.cvm_nsweeps` when the weight still moves at the last sweep.
- `sc.cvm_weight_tol` (CVM and CVM_explicit, default $10^{-2}$): the relative
  error accepted on the spectral weight, estimated from the truncation; a
  warning names `cvm_maxm` when the estimate is larger.
- `sc.inverse_nsweeps` (CVM and CVM_explicit, default 10): the largest number of
  sweeps. A warning names it when the weight still changes at the end.

### ROOTN, TD and TDZ

- `N` and `nkry` (ROOTN): the number of steps (default 8) and the Krylov
  dimension of each step. By default `nkry` grows at each frequency until
  the result is converged, and a warning names it when it is not. Larger
  `N` helps at high frequency when `nkry` is small.
- `dt` and `damping_periods` (TD and TDZ): the time step, and the total
  time $T$ in units of $1/\delta$ (default 6). The resolution is set by
  $T$. By default `dt` is 0.1, and shorter when $B\vert\mathrm{GS}\rangle$
  has excitations above an energy of about 10, in the units of $H$, or
  when `delta` is above 0.5. A
  given `dt` that is too long for them gives a warning, and so does a
  number of steps `nt` whose total time is too short for `delta`.
- `damping` and `predict` (TD): the time window, `"exp"` (default, a
  Lorentzian line), `"gaussian"` (faster decaying tails, line 1.2 times
  wider) or `"parzen"`, and linear prediction of $C(t)$ to longer times
  (default `True`), which makes the line sharper and more accurate when
  the simulated time is short.
- `split` (TD): by default, with the TDVP propagators of
  [Real-time evolution](real-time.md#choosing-the-propagator),
  $B\vert\mathrm{GS}\rangle$ is evolved forward
  and $A^\dagger\vert\mathrm{GS}\rangle$ backward, each to half the time,
  and their overlap is taken, since
  $\langle A(t)B(0)\rangle=\langle A(t/2)B(-t/2)\rangle$ (Kennes and
  Karrasch, [arXiv:1404.3704](https://arxiv.org/abs/1404.3704)). Each
  state then needs the bond dimension of half the time, and a real
  Hamiltonian needs half the time steps. `split=False` evolves one state
  to the full time. On a spinful fermion chain at a bond dimension too
  small for either route it was the less wrong of the two; there the cure
  is a larger `maxm`.
- `alpha0` and `n_max` (TDZ): the angle of the time contour and the order
  of the expansion back to real time (default 4, the largest). A larger
  `alpha0` needs a smaller bond dimension, but the expansion holds only
  while $\alpha_0\,\Delta\,T/2\pi$ is about 1 or less, with $\Delta$ the
  energy of the excitations. By default `alpha0` is the smaller of 0.1 and
  this limit. A warning names `alpha0` when the expansion is not converged,
  and `dt` when the time step is unstable.

### EX, SECTOR and TASK

- `nex` (EX and SECTOR): the number of states in the sum. EX warns when
  more than 0.1 of the weight is above the highest one and the frequencies
  reach it. With
  `return_poles=True`, SECTOR returns `info["captured"]`, the fraction of
  the weight $\langle\mathrm{GS}|B^\dagger B|\mathrm{GS}\rangle$ that its
  states hold, without the elastic line
  $\lvert\langle\mathrm{GS}|B|\mathrm{GS}\rangle\rvert^2$. It warns below
  0.9; increase `nex` then. When the weight is far above the lowest states,
  as in the charge response of a Mott insulator, take KPM.
- `nkry` (TASK): the Lanczos steps in the tangent space of
  the ground state, the states made by changing one tensor of its MPS.
  By default the call takes as many as the curve on `es` needs at this
  `delta`, and a warning names `nkry` when the curve is not converged.
  The call also checks how well this space holds the poles that make the curve
  on `es`. When it does not, the call enlarges the space by itself, up to
  a limit of cost, and warns when the limit is reached. A larger `nkry`
  does not cure this. `variance=False` switches this check off. With
  `return_poles=True` the call returns a third value, `info`. The square root
  of `info["variance"]` is the error bar of each pole, a lower bound of the
  energy over which its weight is spread.
  `info["missing_weight"]`, with its own warning, is the part of the sum
  rule $\langle\mathrm{GS}|AB|\mathrm{GS}\rangle$ outside the tangent
  space, not zero for a bond operator or for $c_i$ on a state of mixed
  fermion parity.
- `maxm` with `sc.cutoff = 0` (TASK): the tangent space grows with the
  bond dimension, and a continuum of several particles, such as the
  spinon continuum of a spin chain, needs a large one even when the
  ground state is converged. The default
  [`sc.cutoff`](solver.md#sweep-schedule) drops the Schmidt states below
  it, so the bond dimension stops growing once the ground state is
  converged. Against either warning, set `sc.cutoff = 0` and raise `maxm`
  first.
- `expand_bonds=k` with `expand_rounds="auto"` (TASK, `k=16` to start):
  the same enlargement without that limit of cost, when `maxm` cannot be
  raised. Each round adds at most
  `k` states to every bond, the directions in which the poles that carry
  the curve on `es` are not yet eigenstates, until the curve stops moving,
  with a warning when it does not. `info["rounds"]["change"]`, the change
  between the last two rounds, is about the error of the round before. It
  is zero when a round adds nothing, and then it says nothing. It does not see an
  error of the ground state or of the Lanczos. The call warns for both,
  and names `maxm` with `sc.cutoff = 0`, or `nkry`.
- `pad_bonds="full"`, or `expand_bonds=k` with `expand_rounds=2` (TASK):
  for a product state or one member of a degenerate pair solved in its
  own sector, which miss part of the weight; the first is exact on a
  short chain. A state set with `set_gs()` that is not an eigenstate of
  $H$, as after a quench, needs one of them too. The curve then holds the
  whole weight $\langle AB\rangle$, with no separate elastic line.

## Degenerate ground states

With `mode="ED", submode="ED"`, a degenerate ground state is handled by
averaging the correlator over all the states with excitation energy below
`dex` (default $10^{-5}$), with equal weights. In a conserved sector the
states are those of the sector. This is a hard cutoff, so in
a scan where a level splitting crosses `dex` (a Zeeman field, for example)
the result jumps. A warning appears when a level is close to `dex`. For a
scan, use a small temperature instead, `T=0.01`, which weights the states
with Boltzmann factors and changes smoothly ([Thermal averages](thermal-averages.md)).
See `examples/kondo/atom_iets_orbital_resolved`.

With DMRG, the correlator is that of the one state the solver finds, an
arbitrary member of a degenerate level. The keyword `manifold=True` averages
over all the members, with equal weights, which is the limit $T\to0$ of the
thermal spectrum:

```python
sc5 = spinchain.Spin_Chain(["S=1/2" for i in range(5)])   # an odd chain
sc5.set_hamiltonian(sum(sc5.Sx[i]*sc5.Sx[i+1] + sc5.Sy[i]*sc5.Sy[i+1]
                        + sc5.Sz[i]*sc5.Sz[i+1] for i in range(4)))
pair5 = (sc5.Sx[0] + 1j*sc5.Sy[0], sc5.Sx[0] - 1j*sc5.Sy[0])   # S^+ and S^-
(x, y) = sc5.get_dynamical_correlator(name=pair5, manifold=True, es=es, delta=0.1)
```

With `dex=0.1` instead, the average runs over all the states with an excitation
energy below 0.1, as on ED. Both keywords work for every `submode` except
`"SECTOR"`, also with `mode="ED"`, and
the cost is one spectrum per member. The members are the states of
`sc5.get_gs_manifold()`, inside a [conserved sector](ground-state.md) when one
is set.
