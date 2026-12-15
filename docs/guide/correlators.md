# Correlators and distributions

On this page we measure the ground state beyond a two-point correlator:
four-point correlators and the full distribution of an operator. For the
fermions we use a spinless chain with a nearest-neighbor repulsion $V$, at
half filling:

```python
from dmrgpy import fermionchain
n = 8
fc = fermionchain.Fermionic_Chain(n)
V = 1.0
h = sum(-(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i])
        + V*(fc.N[i]-0.5)*(fc.N[i+1]-0.5) for i in range(n-1))
fc.set_hamiltonian(h)
```

## Four-point correlators

The four-point tensor
$\langle c_i^\dagger c_jc_k^\dagger c_l\rangle$ for all $i,j,k,l$ is

```python
t = fc.get_gs().get_four_correlation_tensor()   # shape (n, n, n, n)
```

It holds every density-density correlator $\langle n_in_k\rangle$ (at
$j=i$, $l=k$) and every pair correlator, so it is the input of a
two-particle reduced density matrix or of a cumulant. A single four-point
correlator is also `fc.vev(fc.Cdag[i]*fc.C[j]*fc.Cdag[k]*fc.C[l])`, which
is cheaper when only a few are needed.

The two-particle density matrix
$\langle c_i^\dagger c_j^\dagger c_lc_k\rangle$, with the pairs $i<j$ and
$k<l$ as row and column, is

```python
d2 = fc.get_two_particle_density_matrix()
```

## Operator distributions

For a Hermitian operator $X$, the expectation
value $\langle X\rangle$ is only the mean. The full distribution of the
measured values of $X$ in the ground state is

$$P(x)=\langle\mathrm{GS}|\,\delta(X-x)\,|\mathrm{GS}\rangle,\qquad
\int P(x)\,dx=1.$$

For the charge of a block $A$ of the chain, $X=\sum_{i\in A}n_i$, this
is the full counting statistics. A sharp
$P(x)$ means that the ground state has a well-defined value of $X$, and a
broad one means large fluctuations. It is computed by a polynomial
expansion of $\delta(X-x)$ in Chebyshev polynomials. As an example we take
the transverse-field Ising chain
$H=-\sum_iS^z_iS^z_{i+1}-h_x\sum_iS^x_i$, which is critical at
$h_x=1/2$, and $X$ its total magnetization:

```python
from dmrgpy import spinchain
sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
hx = 0.5
sc.set_hamiltonian(-sum(sc.Sz[i]*sc.Sz[i+1] for i in range(n-1))
                   - hx*sum(sc.Sx[i] for i in range(n)))
X = sum(sc.Sz[i] for i in range(n))      # total magnetization
x, p = sc.get_distribution(X=X, delta=0.1)
```

- `X`: the Hermitian operator.
- `delta`: the resolution, set through the number of Chebyshev moments.
  It is not calibrated as a broadening, so compare distributions computed
  with the same `delta`.
- `mode="ED"`: exact diagonalization, for small chains.

![Magnetization distribution of the Ising chain](img/correlators_distribution.png#only-light)
![Magnetization distribution of the Ising chain](img/correlators_distribution-dark.png#only-dark)

The figure shows $P(m)$ for the magnetization per site
$m=\frac1n\sum_iS^z_i$ in the transverse-field Ising chain.
A small field $10^{-4}\sum_iS^z_i$ selects one of the two ordered states.
In the ordered phase ($h_x=0.2$), $P(m)$ is one sharp peak close to the
exact bulk value $m=0.489$. At the critical field it is broad and flat,
and in the paramagnet ($h_x=1$) it is one peak at $m=0$. On the left, with
$n=12$, the DMRG curves lie on the ED curves (dashed lines). There the
peaks are separated, because $m$ only takes the values $k/n$. On the
right, with $n=24$, these values are closer than the resolution set by
`delta`, so the distribution looks smooth.

??? example "Code of this figure (docs/figures/correlators_distribution/)"

    ```python title="compute.py"
    --8<-- "correlators_distribution/compute.py"
    ```

    ```python title="plot.py"
    --8<-- "correlators_distribution/plot.py"
    ```

The many-body density of states $\rho(E)=\sum_n\delta(E-E_n)$ is a trace
over all the states, not a ground-state distribution, so
`get_distribution` does not give it. For a small chain the ED spectrum of
[Excited states](excited-states.md) gives it directly. A distribution can
also be reconstructed from its first moments $\langle X^k\rangle$ by
maximum entropy, see [Post-processing tools](post-processing.md).
