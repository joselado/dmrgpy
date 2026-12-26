# Model cookbook

This page writes out the Hamiltonian of the common models, ready for
`set_hamiltonian`. Each entry builds its chain as in
[Models and Hamiltonians](models.md), with the imports and the number of
sites `n` of this block:

```python
import numpy as np
from dmrgpy import spinchain, fermionchain, bosonchain, parafermionchain, mixedchain
n = 12
```

Each entry is independent: it builds its own chain and sets its own
parameters. On every chain, `h + h.get_dagger()` adds the Hermitian
conjugate, so we write each hopping, pairing or clock term once.

## Spin chains

### XXZ chain

$$H=J\sum_i\left(S^x_iS^x_{i+1}+S^y_iS^y_{i+1}+\Delta\,S^z_iS^z_{i+1}\right)$$

```python
sc = spinchain.Spin_Chain(["S=1/2"]*n)
Delta = 0.5
h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + Delta*sc.Sz[i]*sc.Sz[i+1]
        for i in range(n-1))
```

$\Delta=1$ is the Heisenberg chain, `sc.SS(i, i+1)`; $\Delta=0$ is the XX
chain, which maps to free fermions; $|\Delta|>1$ is gapped.

### Transverse-field Ising chain

$$H=-J\sum_iS^z_iS^z_{i+1}-h_x\sum_iS^x_i$$

```python
sc = spinchain.Spin_Chain(["S=1/2"]*n)
J, hx = 1.0, 0.5
h = -J*sum(sc.Sz[i]*sc.Sz[i+1] for i in range(n-1)) - hx*sum(sc.Sx)
```

With spin-1/2 operators the critical point is at $h_x=J/2$; with Pauli
matrices ($4S^zS^z$, $2S^x$) it is at $h_x=J$.

### J1-J2 chain

$$H=J_1\sum_i\mathbf S_i\cdot\mathbf S_{i+1}+J_2\sum_i\mathbf S_i\cdot\mathbf S_{i+2}$$

```python
sc = spinchain.Spin_Chain(["S=1/2"]*n)
J1, J2 = 1.0, 0.4
h = J1*sum(sc.SS(i, i+1) for i in range(n-1)) + J2*sum(sc.SS(i, i+2) for i in range(n-2))
```

For $J_2/J_1>0.2411$ the chain is dimerized and gapped.

### Dzyaloshinskii-Moriya interaction

$$H=\sum_i\mathbf S_i\cdot\mathbf S_{i+1}+D\sum_i\left(S^x_iS^y_{i+1}-S^y_iS^x_{i+1}\right)$$

```python
sc = spinchain.Spin_Chain(["S=1/2"]*n)
D = 0.3
h = sum(sc.SS(i, i+1) + D*(sc.Sx[i]*sc.Sy[i+1] - sc.Sy[i]*sc.Sx[i+1]) for i in range(n-1))
```

### Spin-1 chain with anisotropy and biquadratic exchange

$$H=\sum_i\left[\mathbf S_i\cdot\mathbf S_{i+1}+\beta\,(\mathbf S_i\cdot\mathbf S_{i+1})^2\right]+D\sum_i(S^z_i)^2$$

```python
s1 = spinchain.Spin_Chain(["S=1"]*n)
D, beta = 0.2, -0.3
h = sum(s1.SS(i, i+1) + beta*s1.SS(i, i+1)*s1.SS(i, i+1) for i in range(n-1))
h = h + D*sum(s1.Sz[i]*s1.Sz[i] for i in range(n))
```

$\beta=D=0$ is the Haldane chain, $\beta=1/3$ the AKLT point, and a
large $D>0$ gives the trivial large-$D$ phase.

## Fermion chains

### Hubbard chain

$$H=-t\sum_{i\sigma}\left(c^\dagger_{i\sigma}c_{i+1\sigma}+\mathrm{h.c.}\right)
+U\sum_i\left(n_{i\uparrow}-\tfrac12\right)\left(n_{i\downarrow}-\tfrac12\right)$$

```python
hc = fermionchain.Spinful_Fermionic_Chain(n)
t, U = 1.0, 4.0
h = -t*sum(hc.Cdagup[i]*hc.Cup[i+1] + hc.Cdagdn[i]*hc.Cdn[i+1] for i in range(n-1))
h = h + h.get_dagger()
h = h + U*sum((hc.Nup[i]-0.5)*(hc.Ndn[i]-0.5) for i in range(n))
```

The shifted interaction puts the chemical potential at zero, so the
ground state is at half filling. With $U\sum_in_{i\uparrow}n_{i\downarrow}$
instead, fix the filling with a [sector](ground-state.md#fixed-particle-number-or-fixed-magnetization).

### Interacting spinless fermions

$$H=-t\sum_i\left(c^\dagger_ic_{i+1}+\mathrm{h.c.}\right)+V\sum_i\left(n_i-\tfrac12\right)\left(n_{i+1}-\tfrac12\right)$$

```python
fc = fermionchain.Fermionic_Chain(n)
t, V = 1.0, 2.0
h = -t*sum(fc.Cdag[i]*fc.C[i+1] for i in range(n-1))
h = h + h.get_dagger()
h = h + V*sum((fc.N[i]-0.5)*(fc.N[i+1]-0.5) for i in range(n-1))
```

This is the XXZ chain in fermionic language, with $t=J/2$ and
$V=J\Delta$. For $V>2t$ the chain is a charge density wave.

### Kitaev chain

$$H=\sum_i\left(-t\,c^\dagger_ic_{i+1}+\Delta\,c_ic_{i+1}+\mathrm{h.c.}\right)-\mu\sum_in_i$$

```python
fc = fermionchain.Fermionic_Chain(n)
t, Delta, mu = 1.0, 0.5, 0.3
h = sum(-t*fc.Cdag[i]*fc.C[i+1] + Delta*fc.C[i]*fc.C[i+1] for i in range(n-1))
h = h + h.get_dagger()
h = h - mu*sum(fc.N)
```

For $|\mu|<2t$ the open chain has Majorana end modes and its two lowest
states, of opposite fermion parity, are split only by $e^{-n/\xi}$. DMRG
then returns a superposition of the two, and the
[parity](topology.md#fermion-parity) of the state is not $\pm1$. Take
the two lowest states from `get_excited_states(n=2)`, form the $2\times2$
matrix of the parity between them and diagonalize it. Its eigenvectors are
the two states of definite parity. On a short chain, `mode="ED"` resolves
the splitting directly.

### SSH chain

$$H=\sum_i t_i\left(c^\dagger_ic_{i+1}+\mathrm{h.c.}\right),\qquad t_i=t_1,t_2,t_1,t_2,\dots$$

```python
fc = fermionchain.Fermionic_Chain(n)
t1, t2 = 1.0, 0.5
h = sum((t1 if i % 2 == 0 else t2)*fc.Cdag[i]*fc.C[i+1] for i in range(n-1))
h = h + h.get_dagger()
```

The chain is topological, with a zero mode at each end, when the weak
bond is at the edge; see the Zak phase in [Topological invariants](topology.md).

### A magnetic atom with $d$ orbitals

One atom whose sites are its five $d$ orbitals, a
`Spinful_Fermionic_Chain` with a crystal field `tij`, spin-orbit coupling
`soc`, and `Ne` electrons (a field `B` acts as $2\mathbf S+\mathbf L$). The
interaction is $-U\,\mathbf S^2-J\,\mathbf L^2$, with the total spin
$\mathbf S$ and orbital momentum $\mathbf L$ of the atom, so `U` and `J`
favor the largest spin and then the largest $\mathbf L$, as in Hund's rules. Its
inelastic tunneling spectra come from ED: the spin flips on the orbital
`iorb` under the tip, and the orbital cotunneling from it:

```python
from dmrgpy import atom
orbs = ["dxy", "dyz", "dz2", "dxz", "dx2y2"]
tij = np.diag([0.0, 0.05, 0.6, 0.05, 0.6])           # crystal field, eV
hc_atom = atom.generate_atom(orbs=orbs, tij=tij, Ne=2, soc=0.03, U=4., J=0.5)
es = np.linspace(0., 0.1, 301)
x, y = atom.get_spinflip(hc_atom, es=es, iorb=2, delta=1e-3)
x, y = atom.get_orbital_cotunneling(hc_atom, es=es, iorb=2, delta=1e-3)
```

With `mode="DMRG"` both run at zero temperature, averaged over a degenerate
ground state as on ED.

See `examples/kondo/atom_iets_orbital_resolved`.

## Bosons, clocks and mixed chains

### Bose-Hubbard chain

$$H=-t\sum_i\left(a^\dagger_ia_{i+1}+\mathrm{h.c.}\right)+\frac U2\sum_in_i(n_i-1)-\mu\sum_in_i$$

```python
bc = bosonchain.Bosonic_Chain(n, maxnb=[4]*n)    # at most 3 bosons per site
t, U, mu = 1.0, 2.0, 1.0
h = -t*sum(bc.Adag[i]*bc.A[i+1] for i in range(n-1))
h = h + h.get_dagger()
h = h + 0.5*U*sum(bc.N[i]*(bc.N[i]-1) for i in range(n)) - mu*sum(bc.N)
```

`maxnb` cuts the local space; check that $\langle n_i\rangle$ and the
energy do not change when it is increased.

### $\mathbb Z_3$ clock model

$$H=-J\sum_i\left(\sigma^\dagger_i\sigma_{i+1}+\mathrm{h.c.}\right)-f\sum_i\left(\tau_i+\tau^\dagger_i\right)$$

```python
pc = parafermionchain.Parafermionic_Chain(n, Z=3)
J, f = 1.0, 0.7
h = -J*sum(pc.Sigd[i]*pc.Sig[i+1] for i in range(n-1)) - f*sum(pc.Tau)
h = h + h.get_dagger()
```

`Sig`, `Sigd`, `Tau`, `Taud` are the clock and shift operators and their
adjoints. The model is self-dual at $f=J$, where it is critical.

### Kondo lattice

$$H=-t\sum_{i\sigma}\left(c^\dagger_{i\sigma}c_{i+1\sigma}+\mathrm{h.c.}\right)
+J_K\sum_i\mathbf S_i\cdot\mathbf s_i$$

Each local moment is a spin site next to its conduction site, and the
hopping skips over it:

```python
nc = 3                                                   # conduction sites
mc = mixedchain.Mixed_Spin_Fermion_Chain(["F", "1/2"]*nc)   # c S c S c S
t, JK = 1.0, 0.8
h = -t*sum(mc.Cdagup[2*i]*mc.Cup[2*i+2] + mc.Cdagdn[2*i]*mc.Cdn[2*i+2]
           for i in range(nc-1))
h = h + h.get_dagger()
h = h + JK*sum(mc.SS(2*i, 2*i+1) for i in range(nc))
```

`mc.SS(i, j)` is $\mathbf S_i\cdot\mathbf S_j$ with the fermion spin on a
fermion site and the local moment on a spin site.
`Mixed_Spin_Fermion_Chain` also runs with `mode="ED"`, on the product of
the site spaces. Its fermion operators carry the Jordan-Wigner string over
the fermion sites only, so a spin site between two fermion sites gives no
sign and the spins commute with the electrons, in DMRG and in ED alike.
See `examples/fermion_models/mixed_spin_fermion_chain`.
