# Models and Hamiltonians

Every model is a chain of $n$ local Hilbert spaces,
$\mathcal H=\bigotimes_{i=1}^n\mathcal H_i$. The chain class fixes the local
space and gives lists of local operators, indexed by site. The Hamiltonian
and the observables are then built from these operators ([Hamiltonians and operators](#writing-a-hamiltonian)).

| Chain class | Local Hilbert space | Operators |
|------------|----|-----|
| `spinchain.Spin_Chain(sites)` | spin $S=\tfrac12$ to $3$, one label per site (`"S=1/2"`, `"S=1"`, ...) | `Sx`, `Sy`, `Sz` |
| `fermionchain.Fermionic_Chain(n)` | spinless fermion, empty or occupied | `C`, `Cdag`, `N`, Jordan-Wigner string `F` |
| `fermionchain.Majorana_Chain(n)` | $n$ Majorana modes, built from $n/2$ fermions | `G`, with $\gamma_{2j}=(c_j+c_j^\dagger)/\sqrt2$, $\gamma_{2j+1}=i(c_j-c_j^\dagger)/\sqrt2$ |
| `fermionchain.Spinful_Fermionic_Chain(n)` | spin-1/2 fermion: $0,\uparrow,\downarrow,\uparrow\downarrow$ | `Cup`, `Cdagup`, `Cdn`, `Cdagdn`, `Nup`, `Ndn`, `Ntot`, `Sx`, `Sy`, `Sz`, `Delta` |
| `fermionchain.Spinful_Fermionic_Chain_Native(n)` | the same, one 4-state site per orbital | the same as above |
| `bosonchain.Bosonic_Chain(n, maxnb=...)` | boson with $0$ to $\text{maxnb}_i-1$ particles; `maxnb` is a list with one entry per site, 4 everywhere by default | `A`, `Adag`, `N`, quadratures `X` $=A+A^\dagger$ and `P` $=i(A^\dagger-A)$, projectors `D[i][k]` $=\lvert k\rangle\langle k\rvert$ |
| `bosonchain.SpinBoson_Chain(sites)` | boson and spin sites mixed, labels `"B"`, `"B6"`, `"S=1/2"`, ... | `A`, `Adag`, `N`, `X`, `P`, `D` on boson sites; `Sx`, `Sy`, `Sz` on spin sites |
| `parafermionchain.Parafermionic_Chain(n, Z=3)` | $\mathbb Z_N$ clock model, $N=2,3,4$ | clock and shift `Sig`, `Tau`, parafermions `Chi`, `Psi` |
| `mixedchain.Mixed_Spin_Fermion_Chain(sites)` | spin sites and spinful-fermion sites mixed, labels `"1/2"`, `"1"`, ..., `"F"` | `Sx`, `Sy`, `Sz` everywhere; `Cup`, `Cdagup`, `Cdn`, `Cdagdn`, `Nup`, `Ndn`, `Ntot`, `Delta` on fermion sites |

The spin operators of a spinful fermion are
$S^z_i=\tfrac12(n_{i\uparrow}-n_{i\downarrow})$,
$S^+_i=c^\dagger_{i\uparrow}c_{i\downarrow}$, and the onsite pairing is
$\Delta_i=\tfrac12c_{i\uparrow}c_{i\downarrow}$. In the mixed chains, an
operator that does not exist on a site (for example `Cup` on a spin site)
is zero.

`Spinful_Fermionic_Chain` stores each orbital as two spinless sites, and
`Spinful_Fermionic_Chain_Native` as one 4-state site. The physics and the
sign conventions are the same. In practice the native class is not faster,
so `Spinful_Fermionic_Chain` is the default choice.
`Mixed_Spin_Fermion_Chain` is for models with a true local moment next to
conduction electrons, such as the Kondo lattice
(`examples/fermion_models/mixed_spin_fermion_chain`).

```python
from dmrgpy import mixedchain
mc = mixedchain.Mixed_Spin_Fermion_Chain(["F", "1/2", "F"])
h = 0.5*mc.SS(0, 1) + 0.35*mc.SS(1, 2) + 0.15*mc.Ntot[0] - 0.2*mc.Ntot[2]
hop = 0.4*(mc.Cdagup[0]*mc.Cup[2] + mc.Cdagdn[0]*mc.Cdn[2])
h = h + hop + hop.get_dagger() + 0.13*sum(mc.Sz)
mc.set_hamiltonian(h)
print(mc.gs_energy(mode="ED"), mc.gs_energy(mode="DMRG"))
```

Both numbers are $-0.992144$. The conserved sectors are the total $2S^z$,
of spins and electrons together, and the electron number. On a chain with
both spin and fermion sites they work only with `mode="ED"`: set
`mc.mode = "ED"` before `set_conserved_sector`. For the same reason
`submode="SECTOR"` is not available there; use `"KPM"`, `"TD"` or `"CVM"`.
The example `examples/fermion_models/mixed_spin_fermion_chain_VS_ED`
compares the magnetization profile of DMRG and ED on a Kondo chain.

!!! note "Backends"
    Some classes do not run on every backend:

    - `Mixed_Spin_Fermion_Chain`: `itensor_version=3`, `"python"` and
      `"julia_live"`, not `2`.
    - `SpinBoson_Chain`: no `mode="ED"`. Use `Bosonic_Chain` for a purely
      bosonic model.
    - `Mixed_Spin_Fermion_Chain` with both spin and fermion sites: a
      conserved sector only with `mode="ED"`, and no `submode="SECTOR"`.
    - `Bosonic_Chain` and `SpinBoson_Chain` with a boson site that does not
      have 4 levels: not on `itensor_version=2`, it raises an error.

Every chain has the methods of this guide. A few methods exist only on
the class whose physics they need:

- `Spin_Chain`: `SS(i, j)`, `get_magnetization()`, `get_kondo_spectrum()`
  ([STM and Kondo spectra](kondo.md)), `get_full_SS_correlator()`.
- The fermionic chains: `get_density()`, `get_density_fluctuation()`,
  `get_charge_gap()`, the correlation matrix and its entropies ([Entanglement](entanglement.md)),
  and `get_fermionic_parity()` on their states ([Topological invariants](topology.md)).
- The spinful fermionic chains: `get_magnetization()`,
  `get_onsite_pairing()`, `get_spectral_function()` with `spin=`,
  `get_kondo_spectrum()` on the electron spin of a site
  ([STM and Kondo spectra](kondo.md#hubbard-chains)).
- `Bosonic_Chain`: `get_density()`, `get_density_fluctuation()`.

Every constructor takes `itensor_version=` and the chain settings as
keywords. A keyword has the same effect as an assignment after
construction, so

```python
from dmrgpy import spinchain
sc = spinchain.Spin_Chain(["S=1/2"]*20, maxm=60, nsweeps=20)
```

is the same as setting `sc.maxm = 60` and `sc.nsweeps = 20` afterwards. A
keyword that is not a setting (for example `hubbard=` or `hamiltonian=`)
raises an error.

## Writing a Hamiltonian

A Hamiltonian or an observable is written as its operator expression, with
the operator lists of [Models](models.md). For the spin-1/2 Heisenberg chain,

$$H=J\sum_{i=1}^{n-1}\mathbf S_i\cdot\mathbf S_{i+1}
=J\sum_{i=1}^{n-1}\left(S_i^xS_{i+1}^x+S_i^yS_{i+1}^y+S_i^zS_{i+1}^z\right),$$

```python
from dmrgpy import spinchain
n = 30
sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
h = 0
for i in range(n-1):
    h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
sc.set_hamiltonian(h)
```

Any sum of products of local operators is allowed, with any range and
complex coefficients. This covers single-ion anisotropy $D(S^z_i)^2$,
Dzyaloshinskii-Moriya terms $\mathbf D\cdot(\mathbf S_i\times\mathbf S_{i+1})$,
biquadratic exchange $(\mathbf S_i\cdot\mathbf S_{i+1})^2$, hopping
$t\sum_i(c_i^\dagger c_{i+1}+\mathrm{h.c.})$, the Hubbard term
$U\sum_in_{i\uparrow}n_{i\downarrow}$, and so on. The
[Cookbook](cookbook.md) gives the complete Hamiltonian of the common
models. `h.get_dagger()` returns $h^\dagger$, so `h + h.get_dagger()` adds
the Hermitian conjugate. It is best to write $H$ in units where its largest
coefficient is of order 1: a few routes, such as real-time evolution, use
absolute thresholds.

## Shortcuts

On a spin chain, `sc.SS(i, j)` is the Heisenberg bond
$\mathbf S_i\cdot\mathbf S_j$, so the chain above is
`h = sum(sc.SS(i, i+1) for i in range(n-1))`. On every chain,
`sc.generate_bilinear(f, A, B)` returns the Hermitian part of
$\sum_{ij}f(i,j)\,A_iB_j$ for two operator lists, for example
`sc.generate_bilinear(f, sc.Sz, sc.Sz)` for an Ising coupling with any
range. A fermionic Hamiltonian is written the same way, as a sum of
operators. The Hubbard-like chain with hopping $t=1$ and
nearest-neighbor repulsion $V=2$ is:

```python
from dmrgpy import fermionchain
fc = fermionchain.Fermionic_Chain(4)
h = 0
for i in range(3):
    h = h + fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]  # hopping
    h = h + 2.0*fc.N[i]*fc.N[i+1]                        # repulsion
fc.set_hamiltonian(h)
```
