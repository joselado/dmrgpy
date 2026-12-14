# Choosing a correlator method

The `submode` keyword of `get_dynamical_correlator` selects how
$S_{AB}(\omega)$ is computed. All the methods return the same quantity,
defined in [Dynamical correlators](dynamical-correlators.md#the-quantity).

## The methods

- `"KPM"` (default): the Kernel Polynomial Method. It expands the spectrum
  in Chebyshev polynomials of $H$ and gives the whole frequency range at
  once. The cost grows as $1/\delta$. Use it for a first look and for broad
  spectra.
- `"CVM"`: the correction-vector method. It solves one linear system per
  frequency, so it is accurate at each $\omega$ but the cost grows with
  the number of points in `es`. Use it to resolve a narrow window or a
  sharp peak. `"CVM_explicit"` solves the resolvent equation
  $(E_0+\omega+i\delta-H)\vert y\rangle=B\vert\mathrm{GS}\rangle$
  directly by sweeps, for any pair `A`, `B`, and it estimates its own
  error.
- `"ROOTN"`: the root-$N$ Krylov correction vector of Nocera and Alvarez
  ([arXiv:2204.03165](https://arxiv.org/abs/2204.03165)). It applies the
  resolvent in `N` smaller steps, each in a Krylov space of size `nkry`.
  Use it for high frequencies, near the top of the spectrum, where a
  single correction vector needs a large bond dimension. It is the most
  expensive method.
- `"TD"`: real-time evolution of $C(t)=\langle\mathrm{GS}|A(t)B(0)|\mathrm{GS}\rangle$
  followed by a Fourier transform with the damping $e^{-\delta t}$. Use it
  for fine resolution and when time evolution is cheap (short-range
  Hamiltonians, small entanglement growth). The time propagator is the one
  of [Real-time evolution](real-time.md).
- `"TDZ"`: the same, but the evolution follows a complex-time contour (Cao,
  Lu, Stoudenmire and Parcollet,
  [arXiv:2311.10909](https://arxiv.org/abs/2311.10909)). The bond dimension
  grows much more slowly than in `"TD"`, so it reaches longer times.
- `"EX"`: an explicit sum over the lowest `nex` excited states found by
  DMRG. Use it when a few low-energy states carry the physics, for example
  in a small gapped system.
- `"SECTOR"`: an explicit sum over the lowest `nex` eigenstates of the
  quantum-number sector that $B|\mathrm{GS}\rangle$ belongs to ($N+1$ for
  $c^\dagger$, $S^z+1$ for $S^+$). Use it for sharp low-energy
  excitations: the poles come out at converged energies with exact weights.
  It needs `itensor_version=3`, `"python"` or `"julia_live"`.
  `get_spectral_function` and
  `get_spin_spectral_function` are built on it.
- `"TASK"`: the tangent-space Krylov method of Kovalska, von Delft and
  Gleis ([arXiv:2510.07279](https://arxiv.org/abs/2510.07279)). A Lanczos
  recursion runs in the space of one-site changes of the ground-state MPS,
  where the Krylov vectors stay exactly orthogonal. It gives discrete poles
  and weights for all frequencies at once, and an error bar for each pole.
  The one approximation is that the excited states are one-site changes of
  the ground state, which is exact when `maxm` reaches the full Hilbert
  space and weakest for broad multi-particle continua. It needs
  `itensor_version=3`, `"python"` or `"julia_live"`.
- `"ED"` and `"INV"` (`mode="ED"` only): the exact Lehmann sum and the
  exact resolvent. These are the references to check the other methods.
- `"maxent"`: the smoothest spectrum with the first `n` moments of
  $H-E_0$ in the state $B|\mathrm{GS}\rangle$ (`n=6` by default). It
  gives the envelope of the spectrum, not its separate peaks, has no
  broadening `delta`, and needs a Hermitian $H$.
- `"CVMimag"`: the resolvent at 20 frequencies $40\delta$ above the real
  axis, continued to it with a Pade approximant. The continuation
  amplifies the error of these 20 values by many orders of magnitude, so
  they are solved to a relative accuracy of $10^{-10}$. Even so the
  result changes from run to run. On a 6-site Heisenberg chain with
  $\delta=0.05$ the curve is 0.4 to 9% of the peak away from the
  exact one, with the right weight, peak positions and peak heights. Far
  from the axis the 20 points miss the sharp features, so the curve is
  biased even with exact inputs: on an 8-site Heisenberg chain with
  $\delta=0.1$ it is 16% of the peak off with exact inputs, and 20 to 30%
  with the solved ones. Each call checks itself in
  two ways. It continues a second time, through the 20 points and 20 more
  at $20\delta$ above the axis, which doubles the number of solves, and it measures how
  much the curve moves when one of the 20 points is left out of the fit.
  It warns when either is above 10% of the peak, and `info=True` returns
  both. A correction vector cut by `cvm_maxm` shifts both continuations
  in the same way, so these two checks do not see it. The call also reads
  the truncation estimate of its resolvent values, as `"CVM_explicit"` does, and
  warns naming `cvm_maxm` when it is above `cvm_weight_tol`. Use
  `"CVM_explicit"` where it warns, and also for a single frequency:
  `es` must span a range, since the 20 points are spread over it.

As a rule: KPM for the full spectrum, CVM or TD for a narrow window at
high resolution, TDZ when TD needs too large a bond dimension, EX or
SECTOR when a few states are enough, TASK for sharp poles with an error
bar on each.

![Six methods against ED](img/correlator-methods_comparison.png#only-light)
![Six methods against ED](img/correlator-methods_comparison-dark.png#only-dark)

The figure shows the local correlator $S^{zz}_{00}(\omega)$ at the edge of
a Heisenberg chain with $n=10$, computed with six methods and the same
$\delta=0.1$. The dashed lines are ED. The number next to each curve is the
largest deviation from ED, relative to the peak height. CVM, TD, TDZ and
SECTOR fall on the exact Lehmann sum. The KPM lines are narrower and taller
than the Lorentzian lines of ED (dotted). Compared with ED and the same KPM
kernel, KPM agrees to 0.1 per cent. EX with `nex=20` misses all the weight
above $\omega\approx1.2J$, because the states that carry it are not among
its 20 states.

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

The accuracy of every method also depends on
the ground state itself, so `maxm` and `nsweeps` ([Ground state](ground-state.md)) come first.

- `sc.kpmmaxm` (KPM): the bond dimension of the Chebyshev vectors. The
  default `None` takes `maxm`. The vectors carry more entanglement than
  the ground state, so a long gapless chain can need a larger value. For
  an autocorrelator
  $(A,A^\dagger)$ the calculation compares two estimates of each moment,
  which agree when the vectors are not truncated, and warns naming
  `kpmmaxm` when they differ by more than $10^{-3}$ of the total weight.
- `sc.kpm_scale` (KPM, default 0.7): how much of $[-1,1]$ the spectrum of
  $H$ fills after rescaling. Do not go below 0.5; the calculation raises an
  error when the expansion becomes unstable.
- `sc.kpm_n_scale` (KPM, default 1): a positive integer that multiplies the
  number of Chebyshev moments, for a line sharper than $2\delta$.
- `sc.kpm_extrapolate = True` (KPM): computes the moments for the
  broadening `kpm_extrapolate_factor` times `delta` (default 2, so half
  as many moments) and extrapolates the sequence to the full count. On a
  Heisenberg chain of 10 sites the line agrees with the full calculation
  within 2 per cent of its peak, at half the cost. Check it against the
  full calculation on a small chain before using it in a scan.
- `sc.kpm_extrapolate_mode` (KPM, default `"plain"`): how the moments
  are rescaled before the extrapolation. `"plain"` takes them as they are,
  `"1/n"` multiplies the moment $n$ by $n+1$, and `"power"` fits their
  decay to a power law first. Another name raises `ValueError`.
- `kernel=` (KPM): how the moments become a spectrum, `"jackson"`
  (default), `"lorentz"`, `"plain"` or `"hodc"`. The last is the high-order
  kernel of [arXiv:2512.03149](https://arxiv.org/abs/2512.03149), with
  `hodc_order` (default 6) and `hodc_eta` (default `delta`). It is more
  accurate where the spectrum is a smooth continuum, but it can be slightly
  negative and is more sensitive to a small `kpmmaxm`. See
  `examples/dynamical_correlator/hodc_VS_jackson_kernel`.
- `sc.kpm_energy_truncate=True` (KPM, `itensor_version=3` and `"python"`):
  energy truncation of Holzner et al.,
  [PRB 83, 195115 (2011)](https://doi.org/10.1103/PhysRevB.83.195115). It
  allows `kpm_scale` well below 0.5, so that more moments are spent on the
  low-energy window. It is slower per moment. The settings are
  `kpm_truncate_dK` (increase until converged, 30 is a good value),
  `kpm_truncate_nsweeps` and `kpm_truncate_threshold`. See
  `examples/dynamical_correlator/dynamical_correlator_kpm_energy_truncation`.
  It is experimental: compare with a run without it at one `kpm_scale`.
- `sc.cvm_maxm` (CVM, CVM_explicit and CVMimag): the bond dimension of the
  correction vector. By default it follows `sc.maxm`. Set it, to an
  integer of at least 1, to give the correction vector more states than
  the ground state has.
- `sc.cvm_tol` (CVM): the relative tolerance of the solver (default
  $10^{-5}$). If a frequency point warns that it did not converge,
  increase `cvm_maxm`.
- `sc.cvm_weight_tol` (CVM_explicit and CVMimag, default $10^{-2}$): the relative
  error accepted on the spectral weight. The method estimates its error
  from the weight discarded by the truncation, and warns naming
  `cvm_maxm` when the estimate is larger. The result is not a bound: with
  a `cvm_maxm` that is too small it can be above or below the exact
  value. `info=True` returns the estimate for each frequency.
- `sc.cvm_solver="variational"` (CVM, `itensor_version=3` and `"python"`,
  only for `A` equal to `B^dagger`): the dynamical DMRG of Jeckelmann,
  [PRB 66, 045114 (2002)](https://doi.org/10.1103/PhysRevB.66.045114).
  The correction vector is found by minimizing a functional with two-site
  sweeps, so the truncation is part of the ansatz. Set `cvm_nsweeps` and
  `cvm_maxm`. The default `"cg"` works on every backend, and a pair the
  variational solver cannot take goes to it with a warning. Another name
  raises `ValueError`. The result is
  a lower bound of the spectral weight, and close to a sharp peak it
  converges slowly with `cvm_maxm`; it warns when the truncation loses
  more than `cvm_weight_tol` of the weight. The variational solver is
  experimental: use it as a check of `submode="CVM_explicit"`.
- `sc.inverse_nsweeps` (CVM_explicit, default 10): the largest number of
  sweeps, at least 1. The sweeps stop earlier when the weight stops changing, and the
  call warns naming this keyword when it still changes at the end. On
  `"julia_live"` and in a conserved sector the resolvent is solved by
  `applyinverse` (see [Operators](operators.md#states-and-operators_1)).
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
- `alpha0` and `n_max` (TDZ, defaults 0.1 and 4): the angle of the time
  contour and the order of the expansion back to real time. A larger
  `alpha0` needs a smaller bond dimension but a larger `n_max`, at most 4.
- `nex` (EX and SECTOR): the number of states in the sum. With
  `return_poles=True`, SECTOR also returns the poles and their weights,
  and `info["captured"]` is the fraction of the weight
  $\langle\mathrm{GS}|B^\dagger B|\mathrm{GS}\rangle$ they account for. A
  warning appears below 0.9; increase `nex` then.
- `nkry` (TASK, default 100): the number of Lanczos steps, about the
  number of poles. With `return_poles=True`, TASK returns
  `(es, y, info)`: `info["omega"]` and `info["weight"]` are the poles and
  their weights, `info["elastic"]` the weight
  $\langle A\rangle\langle B\rangle$ at $\omega=0$, and
  `info["variance"]` the two-site variance of each pole,
  $\lVert P^{2\perp}H|\alpha\rangle\rVert^2$. Its square root is an
  error bar on the energy of the pole; increase `maxm` until it is small
  for the poles you need. `info["missing_weight"]` is the sum rule
  $\langle A B\rangle$ minus all the weights. It is not zero when $B$
  changes more than one site of the ground state: a bond operator, or
  $c_i$ on a state of mixed fermion parity, such as a degenerate pair of
  Majorana ground states. The variance does not see this loss. A warning
  appears when it is above $10^{-6}$ of the weight; increase `maxm` then.

TASK works in the tangent space of the state, and a state solved inside one sector can have smaller bonds than the mixture a plain solve gives. On a chain of a few sites this space is then too small, and part of the spectrum is missed. The same happens for the product state at $J = 0$. With `pad_bonds="full"` every bond is padded with empty directions to its largest size before the recursion. The state does not change, the tangent space becomes the whole Hilbert space, and the spectrum is the exact one. For a spin 1 with $D_z < 0$, whose free state is a pair $\pm S_z$:

```python
fs = ysr.kondo_chain(4, J=0.6, Delta=0.1, S="1", Dz=-0.05)
fs.maxm, fs.nsweeps = 64, 15
gs, info = paritystate.parity_ground_state(fs)
es = np.linspace(-1.2, 1.2, 241)
es, A = ysr.get_stm_spectrum(gs, es, delta=0.08, U=0.3, pad_bonds="full")
```

Against exact diagonalization this spectrum is off by $1.1\times10^{-3}$ of the peak without the padding, and by $10^{-8}$ with it. `examples/kondo/ysr_task_tangent_space` plots both.

The padding adds directions that are not chosen from the state, and the whole Hilbert space is reachable only on a short chain. `expand_bonds=k` enlarges the space only where it is needed. On every bond it takes the two-site part of $X|\text{GS}\rangle$ and of $HX|\text{GS}\rangle$ that the tangent space drops, and adds its leading singular vectors, at most $k$ of them, as new kept directions. The state does not change.

```python
es, A = ysr.get_stm_spectrum(gs, es, delta=0.08, U=0.3, expand_bonds=4)
```

On the same pair this spectrum is the exact one to $1.5\times10^{-11}$ of the peak, in a tangent space much smaller than the padded one. At $J = 0$ add `expand_rounds=2`: the second round starts from the expanded state and reaches the directions where the flipped impurity spin has moved into the bath. The expansion does not make the Krylov recursion converge faster. On a long chain a pole that is not converged needs a larger `nkry`, not `expand_bonds`. `examples/kondo/ysr_task_expansion` plots the spectrum with and without it.

## Degenerate ground states

With `mode="ED", submode="ED"`, a degenerate ground state is handled by
averaging the correlator over all the states with excitation energy below
`dex` (default $10^{-5}$), with equal weights. This is a hard cutoff, so in
a scan where a level splitting crosses `dex` (a Zeeman field, for example)
the result jumps. A warning appears when a level is close to `dex`. For a
scan, use a small temperature instead, `T=0.01`, which weights the states
with Boltzmann factors and changes smoothly ([Finite temperature](thermal-averages.md)). See
`examples/kondo/atom_iets_orbital_resolved`.

## Non-Hermitian Hamiltonians

The correlators of a non-Hermitian $H$, and the submodes that support
them, are on [Non-Hermitian Hamiltonians](non-hermitian.md#dynamical-correlators).
