# Correlators and distributions

On this page we measure the ground state beyond a two-point correlator:
four-point correlators and the full distribution of an operator,
and then the density of states of the whole spectrum. For the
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

With `T=` it is the average over the thermal state
([Thermal averages](thermal-averages.md)).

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
- `T`: the temperature (default 0), for the distribution in the thermal
  state.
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

A distribution can also be reconstructed from its first moments
$\langle X^k\rangle$ by maximum entropy, see
[Post-processing tools](post-processing.md).

## The many-body density of states

The many-body density of states counts the eigenstates of $H$ per unit
energy,

$$\rho(E)=\frac{1}{D}\sum_n\delta(E-E_n),$$

with $D$ the dimension of the Hilbert space, so that $\rho$ integrates to
1. It is the quantity behind the thermodynamics of the chain: the entropy
at energy $E$ is $S(E)=\ln[D\rho(E)]$ up to a constant, with $\rho$
broadened over many levels. It is a
trace over all the states, not a property of the ground state, so
`get_distribution` does not give it. We rescale $H$ so that its spectrum
fits in $[-1,1]$ and expand $\delta(E-H)$ in Chebyshev polynomials
$T_k(H)$, so we need the traces $\frac1D\mathrm{Tr}\,T_k(H)$. On a spin chain each spin gets a partner
spin, an ancilla, and the two are put in the maximally entangled state
$\sum_s|s\rangle|s\rangle/\sqrt{d}$, with $d$ the dimension of the spin.
For $|\Phi\rangle$, the product of these pairs, the physical spins are in
the maximally mixed state, each of the $D$ states with weight $1/D$, so
$\frac1D\mathrm{Tr}\,T_k(H)=\langle\Phi|T_k(H)|\Phi\rangle$ exactly. This
is the purification of the state at infinite temperature, and one
recursion of the vectors $T_k(H)|\Phi\rangle$, the Chebyshev
vectors, on the doubled chain gives the trace. The other way is to
average $\langle r|T_k(H)|r\rangle$ over random states $r$, which needs no
ancillas and is the default on the other chains. A
random MPS gives the exact trace on average at any bond dimension,
because its distribution does not change under a rotation of one site,
and the error is the spread between the random states.

```python
es, rho = fc.get_dos(delta=0.3)                        # random states
es, rho_ed = fc.get_dos(es=es, delta=0.3, mode="ED")   # full spectrum
es, rho_ising = sc.get_dos(delta=0.3)                  # purified trace
```

- `delta`: the broadening, the half width of a level at the center of the
  band (default 0.5).
- `method`: `"purification"` (the default on a spin chain and in a
  conserved sector) or `"random"` (the default elsewhere).
- `nsamples`: the number of random states (default 20). With `info=True`
  the method also returns the standard error of $\rho$ at each energy.
- `state_maxm`: the bond dimension of each random state (default 8).
- `kpmmaxm`: a setting of the chain, the bond dimension of the Chebyshev
  vectors (default `maxm`, and on a short chain the full one).

In a [conserved sector](ground-state.md#fixed-particle-number-or-fixed-magnetization)
$\rho$ is the density of states of the sector and $D$ its dimension.
The number of moments follows the whole band and not the band of the sector
alone, so the line shape differs a little from the one of `mode="ED"`.

For the fermion chain the two curves differ by up to about ten percent
of the peak, the spread of 20 random states, which falls as one over the
square root of `nsamples`. A small
`delta` needs a large `kpmmaxm`. The Chebyshev vectors become as
entangled as a state evolved to a time of about $1/\delta$, and cutting
them shifts $\rho$ in a way that more random states do not fix. The
method warns when this happens, and when the spread between the random
states is large. On a spin chain of 16 to 20 sites, set `kpmmaxm=128`.
