# Entanglement

On this page we measure the entanglement of a state: the entropy of a
cut, of one site and of a pair of sites, the central charge of a critical
chain, the participation entropy, and the correlation matrix of fermions.
For the spins we use the Heisenberg chain of [Ground state](ground-state.md),
and `wf` is its ground state:

```python
from dmrgpy import spinchain
n = 12
sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
        for i in range(n-1))
sc.set_hamiltonian(h)
wf = sc.get_gs()
```

## Entanglement entropy of a cut

We cut the chain into a left part of $\ell$ sites and the rest. The
Schmidt decomposition of the state is
$|\psi\rangle=\sum_\alpha\lambda_\alpha|\alpha\rangle_L|\alpha\rangle_R$,
and the von Neumann entropy of the left part is

$$S(\ell)=-\sum_\alpha\lambda_\alpha^2\log\lambda_\alpha^2
=-\mathrm{Tr}\,\rho_L\log\rho_L,\qquad
\rho_L=\mathrm{Tr}_R|\psi\rangle\langle\psi|.$$

```python
s = wf.get_bond_entropy(5, 6)                   # cut between sites 5 and 6
s = wf.get_entropy(5)                           # the same, by the bond index
sl = [wf.get_entropy(b) for b in range(n-1)]    # every cut
```

In a gapped chain $S(\ell)$ saturates with the length $\ell$ of the
block, and in a critical chain it grows as $\log\ell$ (see the figure in
[Central charge](#central-charge)). It also tells us the bond dimension
`maxm` we need, roughly $e^{S}$ or more. On a small chain we get the exact
value from an ED state, with
`sc.get_bond_entropy(sc.get_gs(mode="ED"), 5, 6)`.

## Reduced density matrix

The reduced density matrix of one site,

$$\rho_i=\mathrm{Tr}_{j\neq i}|\mathrm{GS}\rangle\langle\mathrm{GS}|,$$

contains every local observable of that site, and its eigenvalues give the
site entropy of the next section. With `mode="ED"` it is exact, for a small
chain.

```python
rho = sc.get_rdm(i=0)     # d x d matrix, d the local dimension
rho2 = sc.get_rdm(i=[0, 5]) # of the two sites together, site 0 the slow index
rhox = sc.get_rdm(i=0, wf=wf) # of a given state
```

## Entropy of one site or two sites

The entropy of one site $i$ with the rest of the chain, and of two sites
$i$ and $j$ (not necessarily neighbors), is

$$S_i=-\mathrm{Tr}\,\rho_i\log\rho_i,\qquad
S_{ij}=-\mathrm{Tr}\,\rho_{ij}\log\rho_{ij},$$

with $\rho_{ij}$ the reduced density matrix of the two sites.

```python
s0 = wf.get_site_entropy(0)          # S_i of site 0
s05 = wf.get_pair_entropy(0, 5)      # S_ij of sites 0 and 5
```

They are available for every chain on `itensor_version=3` and `"python"`.
In a `Spinful_Fermionic_Chain` each
orbital takes two sites, one per spin. The sites $2i$ and $2i+1$ are the up
and the down mode of the orbital $i$, so the entropy of the orbital is
`wf.get_pair_entropy(2*i, 2*i+1)`. For fermions $\rho_{ij}$ includes the
signs of the exchange with the fermions between the two sites.
With `mode="ED"` they are exact, for a small chain. A list of sites gives the
entropy of all of them together:

```python
wfe = sc.get_gs(mode="ED")           # exact, small chains only
s0 = wfe.get_site_entropy(0)
s05 = wfe.get_pair_entropy(0, 5)
s3 = wfe.get_site_entropy([0, 1, 5]) # of three sites
```

## Mutual information

For two sites $i$ and $j$,

$$I(i,j)=S_i+S_j-S_{ij},$$

```python
mi = wf.get_mutual_information(0, 5)
```

$I(i,j)$ measures all the correlations, classical and quantum, between the
two sites, so it shows which sites are coupled in the state even when no
term of $H$ couples them. Same availability as the site entropy.

At $T>0$ the chain is in a mixed state, and $S_i$ alone also counts the
thermal entropy. The mutual information is still a measure of the
correlations, and with `T=` it is that of the
[thermal state](thermal-averages.md), as is $\rho_i$. On a chain of up to
2000 states `mode="ED"` gives the exact values:

```python
mi = sc.get_mutual_information(i=0, j=5, T=0.5)
rho = sc.get_rdm(i=0, T=0.5)
s05 = sc.get_pair_entropy(i=0, j=5, T=0.5) # with the thermal entropy
sl = sc.get_bond_entropy(i=5, j=6, T=0.5)  # of the sites 0 to 5, also thermal
```

## Central charge

For a critical open chain of length $L$, the entropy
of a cut at position $\ell$ follows the Calabrese-Cardy formula,

$$S(\ell)=\frac c6\log\!\left[\frac{2L}{\pi}\sin\frac{\pi\ell}{L}\right]+\text{const}.$$

The central charge $c$ identifies the conformal field theory, for example
$c=1/2$ for the critical Ising chain and $c=1$ for the XX and Heisenberg
chains. `get_CFT_central_charge()` fits this formula to the entropy of
every bond:

```python
c = wf.get_CFT_central_charge()
```

On an open chain the entropy also has a term that alternates between even
and odd bonds, and the fit does not remove it. So the result converges
slowly with $L$: for the spin-1/2 XX chain it gives about 0.74 at
$L=40$, against the exact $c=1$. Use long chains, or fit the bond
entropies yourself with only even (or only odd) $\ell$.

![Entanglement entropy and central charge](img/entanglement_central_charge.png#only-light)
![Entanglement entropy and central charge](img/entanglement_central_charge-dark.png#only-dark)

The figure shows open chains with $L=100$ sites. On the left is the
entropy of every cut. For the XX chain the DMRG entropies lie on the
exact free-fermion values (circles). The XX, Heisenberg and critical
Ising chains follow an arch. For the XX and Heisenberg chains the
even-odd oscillation of the open chain sits on top of it. The gapped
spin-1 chain is flat in the bulk: its entropy saturates. On the right, the even bonds lie on straight lines against the
Calabrese-Cardy variable. The XX and Heisenberg lines are parallel, with
$c\approx1$, and the Ising line has half their slope, $c\approx1/2$. At
$L=100$ the fits give 1.07, 1.05 and 0.52; the exact free-fermion
entropies of the XX chain give the same 1.07, so the remaining
difference is a finite-size effect.

??? example "Code of this figure (docs/figures/entanglement_central_charge/)"

    ```python title="compute.py"
    --8<-- "entanglement_central_charge/compute.py"
    ```

    ```python title="plot.py"
    --8<-- "entanglement_central_charge/plot.py"
    ```

## Participation entropy

A measurement of every site in the computational basis ($S^z$ for spins,
the occupation for fermions) gives a snapshot $s$ with probability
$p(s)=|\langle s|\psi\rangle|^2$. Snapshots are what a quantum gas
microscope or a Rydberg array records. The Rényi participation entropies

$$S_q=\frac{1}{1-q}\log\sum_s p(s)^q$$

measure how much the state spreads over the basis. They grow linearly with
the length of the chain. We build $p(s)$ as an MPS, the elementwise
product of $\psi^*$ and $\psi$, by recursive sketched interpolation
(Meng, Khoo, Li and Stoudenmire,
[arXiv:2602.17974](https://arxiv.org/abs/2602.17974)), and the sum
$\sum_s p(s)^q$ is then an overlap.

```python
s2 = sc.get_participation_entropy(q=2)             # of the ground state
s3 = sc.get_participation_entropy(wf, q=3, maxm=80)
```

- `q`: an integer, at least 2.
- `maxm`: the bond dimension of $p$ (default the chain's `maxm`). $p$
  needs more than $\psi$ itself, so check that the result is converged in
  it.
- `mode="ED"`: the exact value, for a small chain.

In a conserved sector the snapshots are those of the sector.

## Single-particle correlation matrix

For fermions, the correlation
matrix is

$$C_{ij}=\langle c_i^\dagger c_j\rangle .$$

Its eigenvalues $n_\alpha\in[0,1]$ are the occupations of the natural
orbitals. For a single Slater determinant every $n_\alpha$ is 0 or 1.
Interactions move them away from 0 and 1, and the correlation entropy
measures how far the state is from a single Slater determinant:

$$S=-\sum_\alpha\Big[n_\alpha\log n_\alpha+(1-n_\alpha)\log(1-n_\alpha)\Big].$$

For concreteness we take spinless fermions with hopping $t=1$ and a
nearest-neighbor repulsion $V$, at half filling. At $V=0$ the ground state
is one Slater determinant and $S=0$.

```python
from dmrgpy import fermionchain
fc = fermionchain.Fermionic_Chain(n)
V = 2.0
fc.set_hamiltonian(sum(-(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i])
                       + V*(fc.N[i]-0.5)*(fc.N[i+1]-0.5) for i in range(n-1)))
cm = fc.get_correlation_matrix()          # C_ij
na = fc.get_correlation_eigenvalues()     # n_alpha
se = fc.get_correlation_entropy()         # S
orb = fc.get_correlated_orbitals()        # |orbital|^2, most correlated first
dens = fc.get_correlated_density(n=2)     # weight of the 2 most correlated orbitals
sd = fc.get_gs().get_correlation_entropy_density()   # S resolved by site, spins summed
```

The most correlated orbitals are those with $n_\alpha$ closest to $1/2$.
The four-point correlators and the two-particle density matrix are on
the [Correlators and distributions](correlators.md) page. The keywords are:

- `operators`: a list of operators $X_a$, to compute
  $\langle X_a^\dagger X_b\rangle$ instead, for a subsystem or a rotated
  basis (default the chain's own `C`, and on a `Mixed_Spin_Fermion_Chain` the
  up and the down electron of each fermion location).

![Natural orbitals of the Hubbard chain](img/entanglement_natural_orbitals.png#only-light)
![Natural orbitals of the Hubbard chain](img/entanglement_natural_orbitals-dark.png#only-dark)

The figure shows the half-filled Hubbard chain with $n=12$ sites,
hopping $t=1$ and onsite repulsion $U$. On the left are the occupations $n_\alpha$ for several
values of $U$. At $U=0$ the ground state is one Slater determinant, so
half of the occupations are 1 and the other half are 0. As $U$ grows,
the step melts and all occupations move towards $1/2$. On the right is
the correlation entropy. It starts at zero and grows towards its maximum
$2n\log 2$. For a chain with $n=4$ the DMRG values (squares) lie on the
ED curve (dashed line).

??? example "Code of this figure (docs/figures/entanglement_natural_orbitals/)"

    ```python title="compute.py"
    --8<-- "entanglement_natural_orbitals/compute.py"
    ```

    ```python title="plot.py"
    --8<-- "entanglement_natural_orbitals/plot.py"
    ```
