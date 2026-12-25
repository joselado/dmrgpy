# Trial and free-fermion states

On this page we compute the energy of a state that we write down, a trial
state, and we write the ground state of a free-fermion Hamiltonian as an
MPS. Both are also good states to start a DMRG solve from, which is on
[Converging the ground state](solver.md). The first example uses the
spin-1/2 Heisenberg chain:

```python
from dmrgpy import spinchain
n = 20
sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
        for i in range(n-1))
sc.set_hamiltonian(h)
```

## A trial state

A state can be taken as it is, without sweeping. By the variational
principle its energy $\langle\psi|H|\psi\rangle$ is an upper bound on
$E_0$. Here we take the Neel state:

```python
sc.set_hamiltonian(sum((-1)**i*sc.Sz[i] for i in range(n)))
neel = sc.get_gs()                 # Neel product state, as the ground state of a staggered field
sc.set_hamiltonian(h)
sc.set_initial_wf(neel)            # or sc.set_gs(neel)
e_neel = sc.gs_energy()            # <Neel|H|Neel> = -(n-1)/4, no sweep
mz = [sc.vev(sc.Sz[i]).real for i in range(n)]   # measured in the Neel state
```

After `set_initial_wf` or `set_gs`, every method of the chain measures
the state we set, with `gs_energy()` returning its energy
$\langle\psi|H|\psi\rangle$. This gives the variational energy of a trial
state, and the correlators or the time evolution of a prepared state.
The state has to come from the solver that answers: a chain with
`sc.mode="ED"` takes a state of an ED chain, and a chain on DMRG an MPS.
The state is normalized when it is set. `sc.set_initial_wf(None)`, or a
new `set_hamiltonian`, drops the state, and the next call solves for the
ground state again.

## Free-fermion states

For a fermion chain, a natural start is the ground state without the
interaction. This is a Slater determinant: the $N_f$ lowest orbitals of
the single-particle Hamiltonian $H_0=\sum_{ij}h_{ij}c^\dagger_ic_j$ are
filled. A Slater determinant is fixed by its correlation matrix
$\Lambda_{ij}=\langle c^\dagger_ic_j\rangle$, and `get_gaussian_state`
writes it as an MPS. Here we start a Hubbard chain `hc` of `nh=8` sites,
with Hamiltonian `h1` and hopping matrix `hmat`, at half filling from its
Fermi sea:

```python
import numpy as np
from dmrgpy import fermionchain
nh = 8
hc = fermionchain.Spinful_Fermionic_Chain(nh)
hc.maxm = 60                                # bond dimension
hmat = np.zeros((nh,nh))
for i in range(nh-1): hmat[i,i+1] = hmat[i+1,i] = -1.0   # hopping, the same for both spins
h1 = sum(hmat[i,j]*(hc.Cdagup[i]*hc.Cup[j] + hc.Cdagdn[i]*hc.Cdn[j])
         for i in range(nh) for j in range(nh) if hmat[i,j] != 0)
h1 = h1 + 4.0*sum((hc.Nup[i]-0.5)*(hc.Ndn[i]-0.5) for i in range(nh))   # U=4
hc.set_hamiltonian(h1)
wf = hc.get_gaussian_state(h=hmat, nf=nh)   # the U=0 Fermi sea, nh electrons
hc.set_initial_wf_guess(wf)
e0 = hc.gs_energy()
```

`set_initial_wf_guess(wf)` makes the next solve sweep from `wf`, while
`set_initial_wf` of [A trial state](#a-trial-state) takes the state as it
is, with no sweep.

The start does not fix the particle number: when another filling has a
lower energy, DMRG leaves the start and goes there. Here the
particle-hole symmetric form of $U$ keeps the ground state at half
filling; otherwise we fix the filling with a chemical potential or a
penalty $\lambda(N-N_f)^2$ in $H$.

In a [conserved sector](ground-state.md#fixed-particle-number-or-fixed-magnetization)
the state is built in the sector, and `nf` has to be its number of fermions.

The correlation matrix of the MPS, `hc.vev(hc.Cdagup[i]*hc.Cup[j], wf=wf)`
for each spin, is $\Lambda_{ij}$ of the filled orbitals, up to an error
of roughly the square root of `eigval_cutoff`. The truncation at `maxm` adds to this.
With `gutzwiller=True` every doubly occupied orbital is projected out,
$\prod_i(1-n_{i\uparrow}n_{i\downarrow})$, which gives the Gutzwiller
wave function of strong coupling: `hc.vev(hc.Nup[i]*hc.Ndn[i], wf=wf)`
is then zero on every site. The keywords are:

- `h=`, `nf=`: the hopping matrix and the number of fermions. On a
  spinful chain an $n\times n$ matrix is used for both spins; a
  $2n\times 2n$ matrix has mode $2i$ for spin up and $2i+1$ for spin down
  of site $i$.
- `cm=`: the correlation matrix $\Lambda$ instead of `h` and `nf`. Its
  eigenvalues must be 0 or 1, meaning that the state is pure.
- `gutzwiller=True`: the Gutzwiller projection, on a spinful chain.
- `eigval_cutoff` (default 1e-8): the accuracy of the circuit that builds
  the state; 1e-8 is enough for a DMRG start.
- `mode="ED"`: the exact Gaussian state as a vector, with no circuit.

### States with pairing

A superconductor without interactions has a Gaussian ground state too,
with pairing. With a pairing matrix $\Delta_{ij}=-\Delta_{ji}$ the state
is the ground state of the Bogoliubov-de Gennes (BdG) Hamiltonian
$H_0=\sum_{ij}h_{ij}c^\dagger_ic_j+\frac12\sum_{ij}(\Delta_{ij}c^\dagger_ic^\dagger_j+\mathrm{h.c.})$,
where all the quasiparticle states of negative energy are filled. The
particle number is not fixed, so the chemical potential goes in the
diagonal of the hopping matrix, and there is no `nf=`. Here `fc` is a
Kitaev chain of spinless fermions on the same `nh` sites, with hopping
$t=1$ and pairing 1:

```python
fc = fermionchain.Fermionic_Chain(nh)
mu = 2.5                                 # |mu| > 2t, the trivial phase
hmat = -mu*np.eye(nh)
D = np.zeros((nh,nh))
for i in range(nh-1):
    hmat[i,i+1] = hmat[i+1,i] = -1.0
    D[i,i+1], D[i+1,i] = 1.0, -1.0       # p-wave pairing of the Kitaev chain
wf = fc.get_gaussian_state(h=hmat, delta=D)
```

The anomalous correlations `fc.vev(fc.C[i]*fc.C[j], wf=wf)` are then
those of the BdG matrix. `delta=` takes the pairing matrix, with `h=` and
without `nf=`, and `cm=` takes in its place the $2n\times 2n$ matrix
$\langle\gamma^\dagger_a\gamma_b\rangle$ with
$\gamma=(c_0,c^\dagger_0,c_1,c^\dagger_1,\ldots)$. On a spinful chain of
$n$ sites a symmetric $n\times n$ `delta` is the singlet pairing
$\sum_{ij}\Delta_{ij}c^\dagger_{i\uparrow}c^\dagger_{j\downarrow}$, so
`delta=D0*np.eye(n)`, with a number `D0`, is an s-wave superconductor
with gap `D0`, and `gutzwiller=True` works with pairing too. For
$|\mu|<2t$, the topological phase of the Kitaev chain, with open ends,
the two Majorana end modes give two ground states of almost the same
energy. When they are degenerate a warning says so, and
the state is one of the two, of definite parity.

The examples `examples/fermion_models/gaussian_state` and
`examples/fermion_models/gaussian_state_pairing` compare the correlations
of a 40-site Fermi sea and of a 40-site Kitaev chain with the exact ones.
