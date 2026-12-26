# Post-processing tools

This page lists the tools that act on numbers we already computed: a
size extrapolation, a fit, an analytic continuation, a maximum-entropy
reconstruction, and a spectrum built again from its KPM moments.

## Size extrapolation

`extrapolate.size_extrapolation(L, y, n=1)` fits $y(L)$ with a polynomial
of order `n` in $1/L$ and returns the value at $L\to\infty$. Use it for
energy densities, gaps and order parameters from finite chains.

```python
import numpy as np
from dmrgpy import spinchain, extrapolate
Ls = np.array([16, 24, 32, 48])
e_per_site = []
for L in Ls:
    sc = spinchain.Spin_Chain(["S=1/2"]*L)
    sc.set_hamiltonian(sum(sc.SS(i, i+1) for i in range(L-1)))
    sc.maxm, sc.nsweeps = 100, 16
    e_per_site.append(sc.gs_energy()/L)
e_inf = extrapolate.size_extrapolation(Ls, e_per_site, n=2)
```

![Size extrapolation of the energy per site](img/post-processing_extrapolation.png#only-light)
![Size extrapolation of the energy per site](img/post-processing_extrapolation-dark.png#only-dark)

The figure shows the ground-state energy per site of open Heisenberg
chains, from $L=16$ to $L=128$, as a function of $1/L$. On an open chain
the edges add an energy of order one, so $E_0/L=e_\infty+a/L+b/L^2$. The
quadratic fit (`n=2`) gives $e_\infty=-0.443143$, which differs from the
Bethe-ansatz value $1/4-\ln 2=-0.443147$ by $4\times10^{-6}$. The linear
fit (`n=1`) misses the curvature and is more than 15 times worse. The
inset zooms on $1/L=0$.

??? example "Code of this figure (docs/figures/post-processing_extrapolation/)"

    ```python title="compute.py"
    --8<-- "post-processing_extrapolation/compute.py"
    ```

    ```python title="plot.py"
    --8<-- "post-processing_extrapolation/plot.py"
    ```

## Fits

`functionfit.fit(f, x0)` minimizes a function `f` of the parameters with
the Powell method, first from `x0`, a NumPy array, and then from random
starts uniform in $[0,1)$ (`ntries=10` starts in all), and returns the
parameters of the best one. Use it
for fits such as the [Calabrese-Cardy formula](entanglement.md#central-charge).

## Analytic continuation

`analyticcontinuation.imag2real(zs, us, x=...)` is the Pade continuation
of a function, with values `us` at the complex frequencies `zs`, to the
real frequencies `x`, $-4$ to $4$ by default. It returns `(x, values)`.
Use it on a Green's function computed at points above the real axis.
`submode="CVMimag"` does this continuation itself
([Choosing a correlator method](correlator-methods.md)). The farther `zs`
is from the real axis, the more the result is smoothed.

## Maximum entropy

Of all positive distributions $\rho(x)$ with the same first $n$ moments
$\int x^k\rho(x)\,dx$, the maximum-entropy one maximizes
$-\int\rho\ln\rho\,dx$, meaning that it is the smoothest one that the
moments allow. `reconstruct.reconstruct_distribution(x, y, n=6)` returns
it as `(x, rho)` for a spectrum `y` on the grid `x`. The same method is
behind `submode="maxent"` and `distribution.get_distribution_maxent(sc, X=A)`.

## Reusing the KPM moments

The Chebyshev moments are the expensive part of the kernel polynomial
method (KPM). We can compute them once and build the spectrum with
several kernels, `"jackson"`, `"lorentz"`, `"plain"` or `"hodc"`:

```python
from dmrgpy import kpmdmrg
sc10 = spinchain.Spin_Chain(["S=1/2"]*10)
sc10.set_hamiltonian(sum(sc10.SS(i, i+1) for i in range(9)))
es = np.linspace(-0.5, 4.0, 300)                 # energies
mus, emin, emax, scale, npol, delta = sc10.get_dynamical_correlator_moments(
        name=(sc10.Sz[0], sc10.Sz[0]), delta=0.1)
(x, y) = kpmdmrg.dynamical_correlator_from_moments(mus, emin, emax, scale,
        npol, es, kernel="hodc", delta=delta)
```

The moments take a temperature `T=` and `mode="ED"` too.
