# Fidelity susceptibility

On this page we compute how fast the ground state changes with a
parameter $\lambda$ of the Hamiltonian, $H(\lambda)=H_0+\lambda H_1$. As
an example we take the open transverse-field Ising chain,
$H=\sum_i\sigma^z_i\sigma^z_{i+1}+\lambda\sum_i\sigma^x_i$ in Pauli
matrices, which is critical at $\lambda=1$:

```python
from dmrgpy import spinchain, fidelity
n = 12
sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
h0 = 4*sum(sc.Sz[i]*sc.Sz[i+1] for i in range(n-1))   # Ising coupling
h1 = 2*sum(sc.Sx[i] for i in range(n))                # transverse field
```

## The fidelity susceptibility

The fidelity of two ground states at nearby parameters defines the
fidelity susceptibility $\chi$,

$$F=|\langle\psi(\lambda)|\psi(\lambda+d\lambda)\rangle|
\approx1-\frac{\chi}{2}\,d\lambda^2,$$

meaning that $\chi$ is the rate at which the ground state moves away from
itself. In perturbation theory it is

$$\chi(\lambda)=\sum_{m\neq0}\frac{|\langle 0|H_1|m\rangle|^2}{(E_m-E_0)^2+\delta^2},$$

with $|m\rangle$ the eigenstates of $H(\lambda)$, $E_m$ their energies,
and $\delta$ a small broadening.

At a quantum phase transition the gap closes and $\chi$ has a peak that
grows with system size. So a scan of $\chi(\lambda)$ locates a critical
point without knowing the order parameter.

```python
chi = fidelity.get_fidelity(sc, h0, h1, 1.0)                 # default
chi_pt = fidelity.get_fidelity(sc, h0, h1, 1.0, fmode="PT", n=4)  # sum over 4 states
```

The default, `fmode="derivative"`, does not use the sum. It computes the
second derivative of the overlap $F$ by finite differences, so it needs
only ground states. If the ground state is
degenerate within `delta`, it uses the overlap matrix of the degenerate
states and returns the sum of $\chi$ over these states. `fmode="PT"` sums
over the `n` lowest states, where the keyword `n` is a number of states
and not the length of the chain. Increase it until $\chi$ stops
changing. The keywords are:

- `dl`: the finite-difference step in $\lambda$ (default 0.1). Use a
  smaller value when $\chi$ changes fast.
- `n`, `delta`: the number of low states (default 2, not the chain
  length) and the energy $\delta$ (default $10^{-4}$), for the degenerate
  ground state of the default and for the sum of `fmode="PT"`.
- `mode="ED"`: exact diagonalization, for small chains.

![Fidelity susceptibility of the Ising chain](img/fidelity_ising.png#only-light)
![Fidelity susceptibility of the Ising chain](img/fidelity_ising-dark.png#only-dark)

The figure shows open Ising chains computed with `dl=0.02`. On the left
is $\chi/n$ for four lengths. The peak grows with $n$ and moves towards
the critical point $\lambda=1$: it is at $\lambda=0.83$, 0.86, 0.91 and
0.94 for $n=12$, 16, 24 and 32. For $n=12$ the ED curve (dashed line)
covers the DMRG one. On the right, the difference of the two longest
chains, $[\chi(32)-\chi(24)]/8$, removes the contribution of the edges
and gives $\chi/n$ of the bulk. From about $\lambda=1.1$ it lies on the
exact result of the infinite chain, $1/[16\lambda^2(\lambda^2-1)]$. On the ordered side the
exact result is $1/[16(1-\lambda^2)]$, and the two chains are still too
short to reach it: the exact free-fermion solution of the open chain
shows that at $\lambda=0.8$ the difference reaches the bulk value only
for $n$ of about 50. Close to $\lambda=1$ the correlation length is
longer than the chains, so they do not reach the infinite-chain result
there.

We start the scan at $\lambda=0.8$. In the ordered phase the two lowest
states of an open chain have an energy splitting that decays with $n$.
For $n=32$ it drops below the default `delta` near $\lambda=0.75$, and
below that point the default estimator returns $\chi$ summed over the two
states. A smaller `delta` does not help, since DMRG does not separate two
states this close in energy.

??? example "Code of this figure (docs/figures/fidelity_ising/)"

    ```python title="compute.py"
    --8<-- "fidelity_ising/compute.py"
    ```

    ```python title="plot.py"
    --8<-- "fidelity_ising/plot.py"
    ```
