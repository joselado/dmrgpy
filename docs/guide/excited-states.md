# Excited states and gaps

On this page we compute the low-energy spectrum: excited states and gaps,
the degeneracy of the ground state, the gap to another particle number,
a generalized eigenproblem, and effective Hamiltonians of a low-energy
manifold. Most examples use a spin-1/2 Heisenberg chain:

```python
from dmrgpy import spinchain
n = 12
sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
        for i in range(n-1))
sc.set_hamiltonian(h)
```

## Low-lying spectrum

The lowest eigenvalues $E_0\le E_1\le\dots$ of $H$
and the gap $\Delta=E_1-E_0$ are

```python
es = sc.get_excited(n=4)                 # [E0, E1, E2, E3]
gap = sc.get_gap()                       # E1 - E0
es, ws = sc.get_excited_states(n=4)      # energies and states
```

The list has one entry per eigenstate, so a degenerate level appears once
for each state of the multiplet. If the ground state is degenerate,
`get_gap()` is zero, and we must ask for enough states to reach the first
excited level. When DMRG splits a multiplet slightly, identify the states
by a quantum number (for example $\langle\mathbf S^2\rangle$) and not by
their position in the list.

DMRG finds each excited state as the ground state of $H$ plus a penalty
on the states already found. This search can converge to a wrong state.
When the energy variance of a state is much larger than that of the ground
state, a warning is printed, and the state should be checked with more
sweeps, a larger `maxm` or `mode="ED"` on a smaller chain. The keywords
are:

- `n`: the number of states (default 2).
- `purify=True` (default, `get_excited_states`): diagonalizes $H$ again in
  the space of the states found, which separates nearly degenerate states.

For example, an open spin-1 Heisenberg chain has four low states from the
two spin-1/2 edge modes (a singlet and a triplet), and the Haldane gap is
the gap from the edge triplet to the next state:

```python
s1 = spinchain.Spin_Chain(["S=1" for i in range(n)])    # open spin-1 chain
s1.set_hamiltonian(sum(s1.Sx[i]*s1.Sx[i+1] + s1.Sy[i]*s1.Sy[i+1]
                       + s1.Sz[i]*s1.Sz[i+1] for i in range(n-1)))
es = s1.get_excited(n=6)
haldane_gap = es[4] - es[1]    # from the edge triplet, as in the figure
```

![Haldane gap and edge states of the spin-1 chain](img/excited-states_haldane.png#only-light)
![Haldane gap and edge states of the spin-1 chain](img/excited-states_haldane-dark.png#only-dark)

The figure shows the same physics on long open spin-1 chains. Here the
energies come from the ground states of three
[sectors](ground-state.md#fixed-particle-number-or-fixed-magnetization),
$S^z_\mathrm{tot}=0$, 1 and 2, which is safer than `get_excited` at these
lengths. The edge splitting is $E_0(1)-E_0(0)$ and
the bulk gap is $E_0(2)-E_0(1)$, one magnon on top of the edge triplet.
On the left, the gap goes as $1/n^2$, and the fit $a+b/n^2$ on
$n=48$ to 128 gives $0.4107\,J$, against the known $\Delta=0.4105\,J$.
The inset shows that the edge splitting falls as $e^{-n/\xi}$ with
$\xi\approx6$, to below $10^{-7}$ at $n=96$, so the four edge states
become degenerate. On the right is $\langle S^z_i\rangle$ in the
$S^z_\mathrm{tot}=1$ ground state at $n=48$. Each end carries a spin 1/2,
spread over about 6 sites, and the bulk is not magnetized.

??? example "Code of this figure (docs/figures/excited-states_haldane/)"

    ```python title="compute.py"
    --8<-- "excited-states_haldane/compute.py"
    ```

    ```python title="plot.py"
    --8<-- "excited-states_haldane/plot.py"
    ```

## Ground-state degeneracy

A degenerate ground state signals a broken symmetry or a topological
phase. Examples are the two ordered states of an Ising chain and the four
edge states of an open Haldane chain, whose splitting is shown in
[Low-lying spectrum](#low-lying-spectrum). We count the levels close to $E_0$,

$$g=\sum_i\exp\!\left[-\left(\frac{E_i-E_0}{w}\right)^4\right],$$

adding excited states $E_i$ until a level is clearly outside the window:

```python
g = sc.get_gs_degeneracy()             # close to an integer
g = sc.get_gs_degeneracy(tol=1e-5)     # a stricter window
```

The width is $w=\mathrm{tol}\cdot s$, with $s$ the energy scale of $H$
per site and the default `tol=1e-3`. On a finite chain a degeneracy is
split by an amount that decays with the length, so choose `tol` relative
to that splitting; a count far from an integer warns naming `tol`.
`mode="ED"` uses exact diagonalization.

The states of the manifold are `get_gs_manifold(n=2, tol=1e-3)`, the
eigenstates within the same window of $E_0$, with the same relative
`tol`, and `vev(A, wf=w)` measures an operator in any of them. Here `ic`
is an Ising chain $H=-\sum_iS^z_iS^z_{i+1}-0.2\sum_iS^x_i$ on 10 sites,
in its ordered phase:

```python
ic = spinchain.Spin_Chain(["S=1/2" for i in range(10)])
ic.set_hamiltonian(-sum(ic.Sz[i]*ic.Sz[i+1] for i in range(9)) - 0.2*sum(ic.Sx))
wfs = ic.get_gs_manifold(n=2, tol=1e-3)         # two states
M = sum(ic.Sz)
print([ic.vev(M, wf=w).real for w in wfs])      # 0 and 0
print(ic.aMb(wfs[0], M, wfs[1]).real)           # modulus 4.82
up = ic.summps(wfs[0], wfs[1]).normalize()      # the ordered states
dn = ic.summps(wfs[0], -1*wfs[1]).normalize()
print(ic.vev(M, wf=up).real, ic.vev(M, wf=dn).real)   # 4.82 and -4.82, in some order
```

The eigenstates are the symmetric and antisymmetric combinations of the
two ordered states `up` and `dn`. So the magnetization vanishes in each
eigenstate and appears in the off-diagonal element. The [dynamical correlator](correlator-methods.md#degenerate-ground-states)
with `mode="ED"` averages over such a manifold by itself.

## Gap to another particle number

On a fermionic chain the particle number $N=\sum_in_i$ is conserved, and
its ground state has $N_0$ particles. `get_charge_gap(d=...)` gives the
energy to add $d$ particles,

$$\Delta(d)=E_0(N_0+d)-E_0(N_0).$$

The charge gap is the energy to add one particle plus the energy to
remove one,

$$\Delta_c=E_0(N_0+1)+E_0(N_0-1)-2E_0(N_0)=\Delta(1)+\Delta(-1),$$

the gap of the single-particle spectrum, which STM measures as the gap of
$dI/dV$ around zero bias. As an example we take spinless fermions with a
nearest-neighbour repulsion $V=3t$, an insulator at half filling:

```python
from dmrgpy import fermionchain
fc = fermionchain.Fermionic_Chain(n)
hop = sum(fc.Cdag[i]*fc.C[i+1] for i in range(n-1))
fc.set_hamiltonian(-(hop + hop.get_dagger())
                   + 3.0*sum((fc.N[i]-0.5)*(fc.N[i+1]-0.5) for i in range(n-1)))
gap2 = fc.get_charge_gap(d=2)                              # add two particles
gapc = fc.get_charge_gap(d=1) + fc.get_charge_gap(d=-1)    # charge gap
```

`d=2` is the cost of adding a pair, and `d=-2` of removing one. The
[conserved sectors](ground-state.md#fixed-particle-number-or-fixed-magnetization)
give the same energies directly, $E_0(N)$ for each $N$. On a `Bosonic_Chain`
the same call adds or removes bosons, and on a `Mixed_Spin_Fermion_Chain`
electrons next to the local moments.

## Generalized eigenvalue problem

For a Hermitian positive definite operator $A$, for example the overlap
matrix of a non-orthogonal basis, we look for the smallest $\lambda$ of

$$H|\psi\rangle=\lambda A|\psi\rangle .$$

```python
A = fc.Id + 0.5*sum(fc.N)           # for example
lam = fc.gs_energy_generalized(A)   # smallest lambda
```

DMRG solves this directly, with no inverse of $A$, and then checks that
$\lambda$ is the smallest one: the lowest eigenvalue of $H-\lambda A$ has
to be zero. A warning says when it is not. On a chain of up to 2000 states
`mode="ED"` solves the full matrices. After this call the
chain stores the generalized eigenstate as its ground state, and
`fc.gs_energy()` returns its energy
$\langle\psi|H|\psi\rangle/\langle\psi|\psi\rangle$, which is not
$\lambda$. Every later calculation (excited
states, correlators) uses this state, except `submode="SECTOR"`, which
needs the ground state of $H$. So call it last, or call
`fc.restart()` and `fc.gs_energy()` to get back the true ground state.

## Effective low-energy Hamiltonians

An effective Hamiltonian acts in a small model space and has the same
low-energy spectrum as $H$. For a Hubbard chain at strong coupling the
model space is the states with one electron per site, and the effective
model is a spin model. We take the $m$ lowest eigenstates
$|\psi_k\rangle$, project them on the model space with its projector $Q$,
and orthonormalize them (Löwdin), which gives $|\tilde k\rangle$. The
effective Hamiltonian is

$$H_\mathrm{eff}=\sum_{k<m}E_k|\tilde k\rangle\langle\tilde k|
\simeq\sum_aJ_a\,O_a,$$

and the couplings $J_a$ of the operators $O_a$ are fitted by least
squares on the $|\tilde k\rangle$. This is the des Cloizeaux effective
Hamiltonian. It has the eigenvalues $E_k$, so on a
Hubbard dimer the fitted exchange is the singlet-triplet splitting
$E_T-E_S$, which tends to $4t^2/U$ at strong coupling:

```python
from dmrgpy import effectivehamiltonian
hc = fermionchain.Spinful_Fermionic_Chain(2)       # Hubbard dimer, t=1
hop = hc.Cdagup[0]*hc.Cup[1] + hc.Cdagdn[0]*hc.Cdn[1]
h0 = -(hop + hop.get_dagger()) + 10.0*sum((hc.Nup[i]-0.5)*(hc.Ndn[i]-0.5)
                                          for i in range(2))   # U=10
N = hc.Ntot[0] + hc.Ntot[1]
hc.set_hamiltonian(h0 + 20*(N-2)*(N-2))   # the four lowest states at half filling
Q = effectivehamiltonian.single_occupancy_projector(hc)
J = hc.get_heff(operators=[hc.Sx[0]*hc.Sx[1], hc.Sy[0]*hc.Sy[1],
                           hc.Sz[0]*hc.Sz[1]], n=4, projector=Q)
coef = effectivehamiltonian.get_effective_hamiltonian_couplings(hc, n=4,
                                                               projector=Q)
```

`get_heff` fits the operators given and returns one $J$ per operator.
`get_effective_hamiltonian_couplings` fits all products
$S^\alpha_iS^\beta_j$ of the chain spin operators and returns a
dictionary, and `get_effective_hamiltonian` gives the same fit as a LaTeX
string. The keywords are:

- `n`: the number $m$ of states. It must not cut a degenerate multiplet, and
  it must not be larger than the dimension of the model space.
- `projector`: the projector on the model space, as an operator or a list
  of commuting operators. `single_occupancy_projector(hc)` gives the states
  with one electron per site. Without it, the model space is the span of
  the $m$ eigenstates themselves. This is right for a spin chain, but on a
  Hubbard chain $J$ then comes out too large at small $U$.
- `operators`: the list of operators that `get_heff` fits. They must be
  linearly independent in the model space. Otherwise the couplings are not
  unique, and the call stops.
- `mode="ED"`: exact eigenstates, for small systems.

See `examples/groundstate/effective_hamiltonian`, which fits the twisted
exchange of a Hubbard dimer with a Peierls phase.

![Exchange of the Hubbard dimer](img/excited-states_heff.png#only-light)
![Exchange of the Hubbard dimer](img/excited-states_heff-dark.png#only-dark)

The figure shows the exchange $J$ that `get_heff` fits on the Hubbard
dimer above, with `mode="ED"`, as a function of $U$. The three couplings
come out equal, as for an isotropic exchange. With the projector, $J$ is the splitting $E_T-E_S$
(dashed) at every $U$, and it joins $4t^2/U$ at large $U$. Without the
projector, $J$ is too large at small $U$: the singlet has doubly occupied
weight, where $\mathbf S_0\cdot\mathbf S_1=0$, and the fit gives
$(E_T-E_S)/(1/4+3w/4)$, with $w$ the singly occupied weight. This is 40%
above the splitting at $U=t$.

??? example "Code of this figure (docs/figures/excited-states_heff/)"

    ```python title="compute.py"
    --8<-- "excited-states_heff/compute.py"
    ```

    ```python title="plot.py"
    --8<-- "excited-states_heff/plot.py"
    ```
