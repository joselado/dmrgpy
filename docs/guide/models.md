# Models and Hamiltonians

On this page we choose the chain for a model and write its Hamiltonian.
The simplest case is the spin-1/2 Heisenberg chain,

$$H=J\sum_{i=1}^{n-1}\mathbf S_i\cdot\mathbf S_{i+1}
=J\sum_{i=1}^{n-1}\left(S_i^xS_{i+1}^x+S_i^yS_{i+1}^y+S_i^zS_{i+1}^z\right),$$

here in units of $J$:

```python
from dmrgpy import spinchain
n = 30
sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
h = 0
for i in range(n-1):
    h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
sc.set_hamiltonian(h)
```

`sc.Sx[i]` is the operator $S^x_i$ of site $i$, and `h` is the operator
$H$, written as a sum of products of them. The next page,
[Ground state](ground-state.md), solves this chain.

## Chain classes

Every model is a chain of $n$ local Hilbert spaces,
$\mathcal H=\bigotimes_{i=1}^n\mathcal H_i$. The chain class fixes the local
space and gives lists of local operators, indexed by site.

| Chain class | Local Hilbert space | Operators |
|------------|----|-----|
| `spinchain.Spin_Chain(sites)` | spin $S=\tfrac12$ to $\tfrac52$, one label per site (`"S=1/2"`, `"S=1"`, ...) | `Sx`, `Sy`, `Sz` |
| `fermionchain.Fermionic_Chain(n)` | spinless fermion, empty or occupied | `C`, `Cdag`, `N`, Jordan-Wigner string `F` |
| `fermionchain.Majorana_Chain(n)` | $n$ Majorana modes, built from $n/2$ fermions | `G`, with $\gamma_{2j}=(c_j+c_j^\dagger)/\sqrt2$, $\gamma_{2j+1}=i(c_j-c_j^\dagger)/\sqrt2$, and the `C`, `Cdag`, `N` of these fermions |
| `fermionchain.Spinful_Fermionic_Chain(n)` | spin-1/2 fermion: $0,\uparrow,\downarrow,\uparrow\downarrow$ | `Cup`, `Cdagup`, `Cdn`, `Cdagdn`, `Nup`, `Ndn`, `Ntot`, `Sx`, `Sy`, `Sz`, `Delta` |
| `fermionchain.Spinful_Fermionic_Chain_Native(n)` | the same, one 4-state site per orbital | the same as above |
| `bosonchain.Bosonic_Chain(n, maxnb=...)` | boson with $0$ to $\text{maxnb}_i-1$ particles; `maxnb` is one number for every site or a list with one entry per site, 4 by default | `A`, `Adag`, `N`, quadratures `X` $=A+A^\dagger$ and `P` $=i(A^\dagger-A)$, projectors `D[i][k]` $=\lvert k\rangle\langle k\rvert$ |
| `bosonchain.SpinBoson_Chain(sites)` | boson and spin sites mixed, labels `"B"`, `"B6"`, `"S=1/2"`, ... | `A`, `Adag`, `N`, `X`, `P`, `D` on boson sites; `Sx`, `Sy`, `Sz` on spin sites |
| `parafermionchain.Parafermionic_Chain(n, Z=3)` | $\mathbb Z_N$ clock model, $N=2,3,4$ | clock and shift `Sig`, `Tau`, parafermions `Chi`, `Psi` |
| `mixedchain.Mixed_Spin_Fermion_Chain(sites)` | spin, spinful-fermion and boson sites mixed, labels `"1/2"`, `"1"`, ..., `"F"`, and `"B4"` for a mode with 4 levels | `Sx`, `Sy`, `Sz` everywhere; `Cup`, `Cdagup`, `Cdn`, `Cdagdn`, `Nup`, `Ndn`, `Ntot`, `Delta` on fermion sites; `N`, `A`, `Adag`, `X`, `P` on boson sites |

The spin operators of a spinful fermion are
$S^z_i=\tfrac12(n_{i\uparrow}-n_{i\downarrow})$,
$S^+_i=c^\dagger_{i\uparrow}c_{i\downarrow}$, and the onsite pairing is
$\Delta_i=\tfrac12c_{i\uparrow}c_{i\downarrow}$. In the mixed chains, an
operator that does not exist on a site (for example `Cup` on a spin site)
is zero.

`Spinful_Fermionic_Chain` stores each orbital as two spinless sites, and
`Spinful_Fermionic_Chain_Native` as one 4-state site. The physics and the
sign conventions are the same. At the same `maxm`, the native class is
slightly more accurate once the solve is close to converged, since the
spin of a site acts on one tensor and not on two.
`Mixed_Spin_Fermion_Chain` is for models with a true local moment next to
conduction electrons, such as the
[Kondo lattice](cookbook.md#kondo-lattice), and for electrons coupled to
phonons or photons. The Holstein coupling $g\,n_i(a_i^\dagger+a_i)$ of the
electrons of site `i` to the mode `j` is `g*mc.Ntot[i]*mc.X[j]`.

## Writing a Hamiltonian

Any sum of products of local operators is allowed, with any range and
complex coefficients. This covers single-ion anisotropy $D(S^z_i)^2$,
Dzyaloshinskii-Moriya terms $\mathbf D\cdot(\mathbf S_i\times\mathbf S_{i+1})$,
biquadratic exchange $(\mathbf S_i\cdot\mathbf S_{i+1})^2$, hopping
$t\sum_i(c_i^\dagger c_{i+1}+\mathrm{h.c.})$, the Hubbard term
$U\sum_in_{i\uparrow}n_{i\downarrow}$, and so on. `h.get_dagger()` returns
$h^\dagger$, so `h + h.get_dagger()` adds the Hermitian conjugate. It is
best to write $H$ in units where its largest coefficient is of order 1,
since real-time evolution assumes this scale.

A fermionic Hamiltonian is written the same way, as a sum of operators.
For spinless fermions with hopping $t=1$ and nearest-neighbor repulsion
$V=2$ we write:

```python
from dmrgpy import fermionchain
fc = fermionchain.Fermionic_Chain(4)
h1 = 0
for i in range(3):
    h1 = h1 + fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]  # hopping
    h1 = h1 + 2.0*fc.N[i]*fc.N[i+1]                        # repulsion
fc.set_hamiltonian(h1)
```

## Shortcuts

On a spin chain, `sc.SS(i, j)` is the Heisenberg bond
$\mathbf S_i\cdot\mathbf S_j$, so the chain above is
`h = sum(sc.SS(i, i+1) for i in range(n-1))`. On every chain,
`sc.generate_bilinear(f, A, B)` returns the Hermitian part of
$\sum_{ij}f(i,j)\,A_iB_j$ for two operator lists. The couplings `f` are a
function `f(i, j)` or a matrix, with one row per operator of `A` and one
column per operator of `B`. For example,
`sc.generate_bilinear(f, sc.Sz, sc.Sz)` is an Ising coupling with any
range. The [Model cookbook](cookbook.md) writes out the Hamiltonian of the
common models in the same way.
