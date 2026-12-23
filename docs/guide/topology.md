# Topological invariants

On this page we compute two quantities that tell gapped phases apart: the
Berry phase of the many-body ground state, with the Zak phase of a band as
its non-interacting reference, and the fermion parity. For the Berry phase
we use a dimerized Heisenberg ring, with exchange $J_i=1+\delta(-1)^i$ and
a twist $e^{i\phi}$ on the bond that closes the ring:

```python
import numpy as np
from dmrgpy import spinchain
n, delta = 12, 0.3
sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
J = [1 + delta*(-1)**i for i in range(n)]
h = sum(J[i]*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1])
        for i in range(n-1))                       # open chain
Sp0, Spn = sc.Sx[0] + 1j*sc.Sy[0], sc.Sx[n-1] + 1j*sc.Sy[n-1]   # S+ at the two ends
def h_of(phi):   # the ring, with exp(i phi) on the closing bond
    return h + J[n-1]*(np.exp(1j*phi)*Spn*Sp0.get_dagger()/2
                       + np.exp(-1j*phi)*Sp0*Spn.get_dagger()/2 + sc.Sz[0]*sc.Sz[n-1])
```

## Many-body Berry phase

Let the Hamiltonian depend on a parameter
$\phi$ that goes around a closed loop, here the flux $\phi$ through the
ring. The discrete Berry phase of the ground state is

$$\gamma=-\arg\prod_{k}\langle\psi(\phi_k)|\psi(\phi_{k+1})\rangle,$$

with the last state connected to the first one. With inversion symmetry
$\gamma$ is quantized to $0$ or $\pi$, and the two values are two
different phases, for example the two dimerizations of a spin chain. We
compute it by solving the ground state at each $\phi_k$ and multiplying
the overlaps:

```python
phis = np.linspace(0, 2*np.pi, 20, endpoint=False)
wfs = []
for phi in phis:
    sc.set_hamiltonian(h_of(phi))
    wfs.append(sc.get_gs())
prod = np.prod([wfs[i].dot(wfs[(i+1) % len(wfs)]) for i in range(len(wfs))])
gamma = -np.angle(prod)       # 0 or pi, modulo 2 pi
```

Here the twisted bond is a weak bond, so $\gamma=0$. The left panel of the
figure at the end of this page shows $\gamma$ as a function of $\delta$.
See `examples/topological/zak_phase` for the same calculation as a
script.

## Single-particle Berry phase

The non-interacting reference is the Zak phase of the occupied bands of a
Bloch Hamiltonian $H(k)$, the phase of the Wilson loop,

$$\gamma=-\arg\det\prod_j U(k_j,k_{j+1}),\qquad
U_{mn}(k_j,k_{j+1})=\langle u_m(k_j)|u_n(k_{j+1})\rangle,$$

with $k_j$ a mesh of the Brillouin zone, closed at the end, and $m,n$
running over the occupied bands. It gives the polarization of
the band. For the SSH chain with the same dimerization, with $k$ from 0
to 1:

```python
from dmrgpy import topology
def hk(k):   # Bloch matrix of the SSH chain
    z = (1 + delta) + (1 - delta)*np.exp(2j*np.pi*k)
    return np.array([[0, np.conj(z)], [z, 0]])
gamma_ssh = topology.berry_phase_matrix(hk, nk=40)   # the lower band is occupied
```

It is the dashed line in the left panel of the figure below.

## Fermion parity

For a fermionic chain the total parity is

$$P=\Big\langle\prod_i(-1)^{n_i}\Big\rangle=\Big\langle\prod_i(1-2n_i)\Big\rangle,$$

with $i$ running over every orbital, both spins on a spinful chain.

It is $+1$ or $-1$ for a state with an even or odd number of fermions. In
a chain with superconducting pairing the particle number is not
conserved, but the parity is. A change of the ground-state parity as a
function of a parameter is a level crossing between the two sectors. As
an example we take a spinful chain with hopping $t=1$, chemical potential
$\mu$, onsite pairing $\Delta$, a weak Hubbard interaction $U$, and a
Zeeman field $B$ on the first site, a magnetic impurity:

```python
from dmrgpy import fermionchain
L, mu, Delta, U = 6, -0.5, 0.5, 0.5
def parity(B):
    hc = fermionchain.Spinful_Fermionic_Chain(L)
    h1 = -sum(hc.Cdagup[i]*hc.Cup[i+1] + hc.Cdagup[i+1]*hc.Cup[i]
              + hc.Cdagdn[i]*hc.Cdn[i+1] + hc.Cdagdn[i+1]*hc.Cdn[i] for i in range(L-1))
    h1 = h1 + sum(-mu*(hc.Nup[i] + hc.Ndn[i])
                  + Delta*(hc.Cup[i]*hc.Cdn[i] + hc.Cdagdn[i]*hc.Cdagup[i])
                  + U*(hc.Nup[i]-0.5)*(hc.Ndn[i]-0.5) for i in range(L))
    hc.set_hamiltonian(h1 + B*hc.Sz[0])
    return hc.get_gs().get_fermionic_parity().real
print(parity(0.0), parity(3.0))   # +1 and -1
```

See `examples/topological/parity` for $P$ as a function of the chemical
potential.

![Berry phase and fermion parity](img/topology_berry_phase.png#only-light)
![Berry phase and fermion parity](img/topology_berry_phase-dark.png#only-dark)

On the left, the figure shows the Berry phase of the ring of
[Many-body Berry phase](#many-body-berry-phase), with 12 sites and 16
values of $\phi$. It is $\pi$ when the twisted bond is a strong bond
($\delta<0$) and 0 when it is a weak bond ($\delta>0$), and it jumps at
$\delta=0$. The dashed line is the Zak phase of the SSH chain with the
same dimerization ([Single-particle Berry phase](#single-particle-berry-phase)),
and it jumps at the same point. The middle and right panels show the
chain of [Fermion parity](#fermion-parity), as a function of $B$. At
$B\approx1.97$ the impurity binds one quasiparticle. The parity jumps from
$+1$ to $-1$, and the total $\langle S^z\rangle$ jumps from 0 to $-1/2$ at
the same field. DMRG (points) agrees with ED (dashed lines).

??? example "Code of this figure (docs/figures/topology_berry_phase/)"

    ```python title="compute.py"
    --8<-- "topology_berry_phase/compute.py"
    ```

    ```python title="plot.py"
    --8<-- "topology_berry_phase/plot.py"
    ```
