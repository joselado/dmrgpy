# A Josephson junction

On this page a level sits between two superconductors. Each lead $j$ is a
[Wilson chain](wilson-chains.md#the-wilson-chain) with the pairing
$\Delta_j f^\dagger_{n\uparrow} f^\dagger_{n\downarrow} + \text{h.c.}$ on
every site $n$, where $f_{n\sigma}$ is the electron on this site and
$\Delta_j = |\Delta_j| e^{i\phi_j}$. A phase
common to all leads is a gauge, so with two leads only
$\phi = \phi_1 - \phi_0$ enters. At zero bias a supercurrent flows, the dc
Josephson effect, and the current from lead 1 into the level is
$I = (2e/\hbar)\,\partial F/\partial \phi$, meaning that it is the slope
of the free energy $F$ against the phase. Its maximum over $\phi$, the
critical current, is what the switching current of the junction
measures. We take an
[Anderson level](spin-chains-metal.md#an-anderson-level-in-the-chain) at
its symmetric point, with the onsite repulsion $U_d$. We solve it with the
[numerical renormalization group](nrg.md#a-cluster-of-orbitals-by-nrg) (NRG),
which adds the sites of the leads one after another and keeps the lowest
states. The result is a mean over a few shifted meshes of the leads
([A smooth continuum](wilson-chains.md#a-smooth-continuum)). The cluster of the
code is here the level alone:

```python
import numpy as np
from dmrgpy import nrgspectral, nrgpairing
cu = np.kron([[0.0, 1.0], [0.0, 0.0]], np.eye(2)) # d_up on |n_up n_dn>
cd = np.kron(np.diag([1.0, -1.0]), [[0.0, 1.0], [0.0, 0.0]]) # d_dn
nu, nd = cu.T @ cu, cd.T @ cd
Delta_j, Gamma_j = (0.1, 0.1), (0.03, 0.03) # gap and width of each lead
phases = np.pi*np.array([0.25, 0.5, 0.75])  # the phase of lead 1
for Ud in (0.0, 0.25):
    blocks = nrgspectral.dense_cluster_blocks(-Ud/2*(nu + nd) + Ud*nu @ nd,
                                [cu], [cd], v=0, v2=0, tips={"d": 0})
    # states labeled by fermion parity, as a lead with a pairing needs
    st = nrgspectral.fermion_impurity_shell(*blocks, parity=True)
    ph, I, info = nrgpairing.josephson_current(st, Delta_j, Gamma_j, phases,
                                               D=1.0, info=True)
    print(Ud, I, info["parity"][0])
```

`I` is $\partial F/\partial\phi$, the current in units of $2e/\hbar$. With
$U_d=0$ it is positive, $0.0107$ at $\phi=\pi/2$: a 0 junction, whose $F$
has its minimum at $\phi=0$. With $U_d=0.25$ the level carries a local
moment, the ground state is the odd doublet (`info["parity"]` is 1 at
every phase), and the current is negative, $-0.0016$ at $\phi=\pi/2$: a
$\pi$ junction. Close to the transition the meshes of the average can have
ground states of different parity. The mean is then the current of neither
phase, a warning says so, and `info["I_z"]` and `info["parity"]` give each
mesh. The spectral function of the level, with its Andreev
levels inside the gap, is
`nrgpairing.junction_spectrum(es, st, Delta_j, Gamma_j, D=1.0, delta_sub=0.002)`
on a grid `es` of a few gaps, summed over both spins, with `delta_sub` the half
width of the Andreev lines, which are not drawn without it.
This route is experimental.

- `v`, `v2`, `v3`: the orbitals of the cluster, or combinations of them,
  that touch lead 0, 1 and 2; `tips` names the orbital of the spectrum.
- `Delta`, `Gamma`, `D`: per lead, the gap $\Delta_j$, complex for a
  phase, and the half width $\Gamma_j = \pi t_j^2/(2D)$ of the level, with
  $t_j$ the hopping to lead $j$; and the half bandwidth $D$ of the leads
  (0.5 by default).
- `phases`, `T`: the phases of the last lead, the others keeping those of
  `Delta`, and the temperature.
- `keep` (1600): the states kept at each step; a warning says when the
  current or the parity of the ground state still moves with it. Three
  leads are not converged at the default.
- `nz`, `Lambda` (4): the twisted meshes, 2 for two leads and 3 for three
  (4 and 6 in `junction_spectrum`), and the mesh of the leads, see
  [Wilson chains](wilson-chains.md).

`examples/kondo/josephson_junction_nrg` draws $I(\phi)$ of both junctions.
