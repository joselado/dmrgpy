# The Kondo resonance by NRG

### Two Kondo temperatures

Let us now see how $T_K$ is read, since at finite $\rho J$ two susceptibilities give two different numbers. The local susceptibility is the response of the impurity spin to a field on the impurity alone, $\chi_{\text{loc}} = -d\langle S^z_{\text{imp}}\rangle/dB$. Wilson's impurity susceptibility is the response of the total moment to a uniform field, with the impurity minus without it,

$$
T\chi_{\text{imp}}(T) = \left[\langle (S^z_{\text{tot}})^2\rangle - \langle S^z_{\text{tot}}\rangle^2\right]_T - (\text{the same for the chain without the impurity}) .
$$

It goes from $1/4$ for a free moment to $wT/(4T_K)$ for a screened one, with $w = 0.4128$, and both definitions use $T_K = w/(4\chi(0))$. Note that $\chi_{\text{imp}}$ cannot be read from a ground state: $S^z_{\text{tot}}$ commutes with $H$, so a uniform field moves every level linearly. It lives in the spectrum at temperatures of order the level spacing. So we compute it with a numerical renormalization group on the same Wilson chain. The chain is diagonalized site by site in blocks of charge and $S^z$, keeping the lowest states, and site $N$ gives the temperature $T_N = \omega_N/\bar\beta$, with $\omega_N$ the last hopping.

```python
from dmrgpy import nrgthermo, ysr
A = ysr.lambda_factor(4.0)
r = nrgthermo.kondo_nrg(40, J=0.2*A, Lambda=4.0, keep=400)
print(nrgthermo.kondo_temperature(r)["T_K"])
print(nrgthermo.kondo_temperature(r, definition="crossing")["T_K"])
rb = nrgthermo.kondo_nrg(40, J=0.2*A, Lambda=4.0, keep=400, B=1.2e-6)
print(nrgthermo.kondo_temperature(rb, definition="local")["T_K"])
```

At $\rho J = 0.1$ this gives $T_K = 1.339\times10^{-5}$ from the slope of $T\chi_{\text{imp}}$, $1.494\times10^{-5}$ from the crossing $T\chi_{\text{imp}} = 0.0701$, and $1.199\times10^{-5}$ from the local susceptibility, which is the value the DMRG energy in a field gives. The ratio of Wilson's $T_K$ to the local one is 1.12 at $\rho J = 0.1$ and 1.27 at $\rho J = 0.2$. It goes to 1 linearly as $\rho J \to 0$, and it is the same for every twist and on both meshes. The slope does not depend on $\Lambda$, while the crossing does: it sits at $1.03\,T_K$ at $\Lambda = 2$ and at $1.11\,T_K$ at $\Lambda = 4$. The numerical renormalization group values compared with on this page read $T_K$ from the crossing at $\Lambda = 2$, so compare with them at that $\Lambda$. `examples/kondo/kondo_temperature_wilson` prints the three values for two couplings.

- `n`, `Lambda`, `z`, `mesh`, `D`: the Wilson chain, as in `kondo_chain`. The chain must reach about $10^{-3}T_K$, so that several sites of each parity sit on the linear part. A longer chain does not change $T_K$.
- `J`: the coupling on the chain, as in `kondo_chain`. Use `J*ysr.lambda_factor(Lambda)` for a continuum $J$ on the default mesh, and $J$ bare with `mesh="zp"`.
- `B`: a field on the impurity only, needed for `definition="local"`. Take it well below $T_K$: $B = 0.1\,T_K$ moves $\chi_{\text{loc}}$ by $4\times10^{-4}$. Use `B=0` for the other two definitions.
- `keep`: the number of states kept per site. 400 is enough at $\Lambda = 4$, and 800 at $\Lambda = 2$ with `beta_bar=1.5`. `kondo_temperature` warns when the run is truncated.
- `beta_bar`: sets $T_N = \omega_N/\bar\beta$. At $\Lambda = 4$, values from 0.5 to 1 give the same $T_K$ to $1.5\times10^{-3}$. At $\Lambda = 2$, take 1.5.
- `definition`: in `kondo_temperature`. `"wilson"` (default) is the slope of $T\chi_{\text{imp}}$ at low $T$, the same at every $\Lambda$. `"crossing"` is where $T\chi_{\text{imp}} = 0.0701$, which depends on $\Lambda$. `"local"` is $w/(4\chi_{\text{loc}})$.
- `window`: in `kondo_temperature`, the range of $T_N$ that is fitted. By default it is everything below 0.03 times the crossing.

## The Kondo resonance by NRG

TASK resolves the spectrum of a Wilson chain only down to about a third
of the Kondo temperature, because one Krylov space has to converge at
every energy at once. The numerical renormalization group (NRG) resolves
one energy scale per Wilson site instead: it adds one site, diagonalizes,
keeps the lowest states and repeats. With the discarded states of every
site and the full density matrix, the spectrum keeps its sum rule and is
valid at any temperature. The quantity is the same $A(\omega)$ as in
[A magnetic atom on a superconductor](spin-chains-metal.md#one-spin-on-a-metal),
for a spin or a chain of spins on a normal metal (`ysr.kondo_chain` or
`ysr.spin_chain_on_metal`). For one spin, the T-matrix
$t(\omega)=\pi^2\rho J^2 A(\omega)/2$ reaches the unitary value 1 at
$\omega=0$ and $T=0$, which is the height of the Kondo resonance in STM.
This route is experimental: check it with the sum rule and with
`submode="TASK"` above the Kondo temperature.

```python
import numpy as np
from dmrgpy import ysr
J = 0.4*ysr.lambda_factor(4.0) # rho J = 0.2 in the continuum
fc = ysr.kondo_chain(40, J=J, Lambda=4.0, itensor_version="python")
es = np.array([0.0, 1e-4, 1e-2])
(e, didv) = ysr.get_stm_spectrum(fc, es, submode="NRG", head="exact", nz=4)
t = np.pi**2*0.5*0.4**2*didv*fc.dos_factor/2 # the T-matrix
print(t) # 1.001, 0.999 and 0.596; Wilson's T_K is 3.5e-3
(e, didv) = ysr.get_stm_spectrum(fc, es, submode="NRG", head="exact", nz=4,
                                 T=3.5e-3) # at T = T_K, t(0) = 0.719
```

There are two ways to start the iteration. With `head="exact"` the spins
and the first Wilson site are diagonalized exactly, which works up to
seven spins: above the bandwidth of the spins every spin state is a
low-energy state, and the number of states to keep grows with the number
of spins. With `head="dmrg"` DMRG solves the spins and the Wilson sites of
`fc` (the head, a short chain of about 12 Wilson sites), and the NRG goes
on from the bond basis of that state a few sites before its end (the
tail). The tail gives the spectrum below the
energy of that site, and TASK on the head gives it above. On three spins
the two ways agree, and on seven spins the tail agrees with the exact
route to about 2% of the peak. Beyond that there is no exact reference,
so raise `m` and
`fc.maxm` until the spectrum stops changing: on seven to ten spins the
bond basis at the hand-over needed 300 to 400 states (`m=5` or 6,
`fc.maxm=512`).

```python
fc = ysr.spin_chain_on_metal(3, 12, Js=0.01, JK=0.3*ysr.lambda_factor(4.0),
                             Lambda=4.0, itensor_version=3) # metal under the end spin
fc.maxm, fc.nsweeps = 160, 30
es = np.logspace(-8, 0, 50)
(e, a1) = ysr.get_stm_spectrum(fc, es, submode="NRG", head="exact", keep=1600)
(e, a2) = ysr.get_stm_spectrum(fc, es, submode="NRG", head="dmrg", keep=1600,
                               m=4, nkry=30)
print(np.max(np.abs(a2/a1 - 1)[es < 1e-3])) # 4e-4 below the hand-over
```

Keeping only the lowest states of the bare spin chain as the impurity is
not a controlled shortcut. The states that are cut take part in the Kondo flow
between the band edge and the spin exchange: for three spins at
$J_s=10^{-3}D$ the lowest doublet alone gives a resonance 42 times
narrower than all eight states.

- `head`: `"exact"` (the first shell diagonalized, up to seven
  spins) or `"dmrg"` (the bond basis of a DMRG state of `fc`, solved with
  `fc.maxm` and `fc.nsweeps`; `fc` is the head and should be short).
- `nz`: the number of twisted meshes averaged. One mesh at
  $\Lambda=4$ is a comb of lines; 4 meshes give a smooth curve.
- `keep`: the states kept per Wilson site, 800 by default, enough up to
  four spins. Five and six spins need 1600, seven spins 3200.
- `T`: the temperature. At $T>0$ the result is $dI/dV$ with the Fermi
  function of a normal tip at the same temperature; `tip_fermi=False`
  gives $A(\omega)$ itself.
- `m`: with `head="dmrg"`, the tail starts `m` Wilson sites before the
  end of the head. The bond basis there needs about 150 states on three
  spins (`m=4`, `fc.maxm` of at least 160) and 300 to 400 on seven to ten.
  The temperature has to be far below the energy of that site, since TASK
  is a $T=0$ method.
- `symmetric`: with `head="dmrg"`, `"auto"` (the default) hands over the
  bond basis of the state and of its image under the flip of all spins,
  which keeps the tail symmetric under that flip. A head with an odd
  number of electrons is one member of a doublet, and a truncated head
  with an even number is not exactly flip symmetric either. `False` uses
  the bond basis of the state alone, a few percent off when the metal
  does not screen the moment. It is taken also in a magnetic field,
  where it keeps both members of a multiplet the field splits less than
  the tail resolves.
- `su2`: a head of spin $S \geq 1$ is one member of a multiplet, and a
  truncated head splits that multiplet like an anisotropy. `"auto"` (the
  default) also hands over the bond basis of the other members on its
  side of $S^z$, so the multiplet stays degenerate; `False` leaves them
  out.
- `nkry`: the Krylov blocks of TASK on the head, which gives the
  spectrum above that energy. The default 90 gives it to about 1% on
  three spins; 30 is about three times faster and about 11% off there.
  A warning names `nkry` when the curve TASK gives has not stopped
  changing at `nkry` blocks.
- `join`: how the tail and TASK meet. `"fade"` (the default) mixes the
  two over a factor $\Lambda$ on each side of the energy of the hand-over;
  `"cut"` switches at that energy, which leaves an error of a few percent
  there. The fade needs a converged TASK: at `nkry=30` it is no better
  than the cut around that energy.
- `b`, `omega0`: the log-Gaussian broadening, as in `zaverage`.

The examples are `examples/kondo/kondo_resonance_nrg` and
`examples/kondo/spin_chain_nrg_head_tail`.

## A cluster of orbitals by NRG

We now replace the spin by a small cluster of interacting orbitals. Its
charge
fluctuates, so a Kondo exchange is not enough: the metal hybridizes
with one orbital of the cluster, or with a real combination of its
orbitals,

$$
H = H_c - \mu N_c + t_D \sum_s \left(d^\dagger_s f_{0s} + \mathrm{h.c.}\right) + H_{\rm Wilson},
\qquad d_s = \sum_i v_i\, a_{is},
\qquad \Gamma = \frac{\pi t_D^2}{2D},
$$

with $H_c$ the cluster with any interaction, $\mu$ the Fermi level of
the metal in the energies of the cluster, and $\Gamma$ the half width of
a free level on $d$. The quantity is the spectral function of an orbital
$u$ of the cluster,

$$
A_u(\omega)=\sum_{ab}(p_a+p_b)\,\lvert\langle a|a^\dagger_{u\uparrow}|b\rangle\rvert^2\,\delta(\omega-E_a+E_b),
$$

and a normal tip above that orbital measures
$dI/dV(V)\propto 2\int d\omega\, A_u(\omega)\,[-f'(\omega-V)]$, the 2 being
the sum over spin. A doublet cluster shows a Kondo peak at zero bias, and
a singlet a gap. Both routes below are experimental.

The first route diagonalizes the whole cluster and takes all its
eigenstates as the first NRG shell. The cluster comes as matrices in a
Fock basis:

```python
import numpy as np
from dmrgpy import nrgspectral
U, t12 = 1.0, 0.1 # a half-filled Hubbard dimer
Z, a = np.diag([1.0, -1.0]), np.array([[0.0, 1.0], [0.0, 0.0]])
c = [] # c[2i] is orbital i with spin up, c[2i+1] with spin down
for j in range(4):
    m = np.ones((1, 1))
    for o in [Z]*j + [a] + [np.eye(2)]*(3 - j):
        m = np.kron(m, o)
    c.append(m)
cup, cdn = c[0::2], c[1::2]
H = sum(U*(cu.T @ cu) @ (cd.T @ cd) - 0.5*U*(cu.T @ cu + cd.T @ cd)
        for cu, cd in zip(cup, cdn))
H = H + t12*sum(x[0].T @ x[1] + x[1].T @ x[0] for x in (cup, cdn))
E, F, ops = nrgspectral.dense_cluster_blocks(H, cup, cdn, v=0,
                                             tips={"end": 0, "far": 1})
start = nrgspectral.fermion_impurity_shell(E, F, ops, mu=0.0)
es = np.linspace(-0.3, 0.3, 121)
es, didv, info = nrgspectral.impurity_didv(es, start, 0.05, 1e-3, nz=2,
                                           b=0.6, keep=400)
# didv["end_up"] and didv["far_up"]: dI/dV above each orbital
```

The cluster has to fit in memory with all its eigenstates, and the first
cut by `keep` is where the NRG is least accurate, since the cluster
scales and the first Wilson hoppings are not yet separated. The second
route avoids both. The cluster and the first Wilson sites are solved by
DMRG, and the NRG goes on from the bond basis of that state at a Wilson
site near the start of the chain. Below the energy of that site the
spectrum comes from the NRG, and above it from TASK on the DMRG state,
as in [The Kondo resonance by NRG](#the-kondo-resonance-by-nrg_1). Here the
cluster comes as a function that writes its Hamiltonian on the chain,
with orbital `i` on site `pos[i]`:

```python
from dmrgpy import nrgclustermps
def hcluster(fc, pos): # the same dimer
    h = 0
    for p in pos:
        h = h + U*fc.Nup[p]*fc.Ndn[p] - 0.5*U*(fc.Nup[p] + fc.Ndn[p])
    for x, y in ((pos[0], pos[1]), (pos[1], pos[0])):
        h = h + t12*(fc.Cdagup[x]*fc.Cup[y] + fc.Cdagdn[x]*fc.Cdn[y])
    return h
es, didv2 = nrgclustermps.cluster_didv(es, hcluster, [1.0, 0.0], 0.05,
                                       {"end": 0}, 1e-3, nz=2, keep=400,
                                       nh=6, maxm=48)
print(np.max(np.abs(didv2["end_up"] - didv["end_up"])))
```

The cluster can also be a chain of its own, one site per spinful orbital
(`Spinful_Fermionic_Chain_Native`), with its Hamiltonian set. This is
the natural form for a Hubbard chain written with the usual operators of
the chain:

```python
from dmrgpy import fermionchain
fcl = fermionchain.Spinful_Fermionic_Chain_Native(2)
fcl.set_hamiltonian(hcluster(fcl, [0, 1]))
es, didv3 = nrgclustermps.cluster_didv(es, fcl, [1.0, 0.0], 0.05,
                                       {"end": 0}, 1e-3, nz=2, keep=400,
                                       nh=6, maxm=48)
```

The two curves differ by the bond dimension of the DMRG state and by the
first cut, so they agree only as far as both are converged in `keep`
and `maxm`. The second route runs on
`itensor_version=3` and `"python"`, and the cluster Hamiltonian must be
real.

- `v`: the orbital that hybridizes, an index or real weights, one per
  orbital. In `cluster_didv` it is always a list of weights.
- `tips`: `{name: orbital}`, the orbitals under the tip; the curves come
  back as `name + "_up"`.
- `mu`: the Fermi level of the metal in the energies of the cluster.
- `keep`: the states kept per Wilson site. Raise it until the curve
  stops changing.
- `nz`, `b`: the number of twisted meshes and the log-Gaussian width;
  `nz*b` of about 1 or more gives a smooth average.
- `T`: the temperature of the tip and of the metal.
- `keep0` (first route): the states of the cluster kept in the first
  shell, all of them by default. A number cuts the cluster there, which
  is cheaper for a large cluster but drops its high states.
- `maxm` (second route): the bond dimension of the DMRG state. Raise it
  until the curve stops changing.
- `starts` (second route): the number of DMRG solves of each charge
  sector, each from a new random start (2 by default). The lowest one is
  kept. Raise it when a warning says that the solves of a sector differ.
- `sector` (second route): fixes the sector of the DMRG state, an
  integer $N_f$ or a pair $(N_f, 2S_z)$ with $2S_z \ge 0$, counted over
  the cluster and its `nh` Wilson sites. By default each twist takes its own lowest sector.
  Give it when two twists land in different sectors.
- `k0`, `nh` (second route): the Wilson site where the NRG takes over
  (2 by default) and the Wilson sites in the DMRG state (14). A later
  `k0` needs a larger `maxm`.
- `info=True` (second route): also returns the checks of convergence.
  The curve of each twist at zero bias should agree; when it does not,
  a warning says whether to raise `keep` and `maxm` or `nz`.
- `device="torch"` (both routes): runs the NRG part on a CUDA card. It
  needs PyTorch with CUDA (`pip install dmrgpy[gpu]`), and without a
  card it runs on the CPU with a warning.
- `nrgclustermps.didv_from_twists(es, results, T, b=)` (second route):
  the average of `cluster_didv` from a list of `cluster_poles` results,
  one per twist `z = k/nz`. For a large cluster each twist takes hours,
  so the twists can run as separate jobs and be averaged afterwards.

## An Anderson level

The NRG route resolves the Kondo resonance of the level, at any
temperature. For one level at $\epsilon_d=-U/2$ the Friedel sum rule
fixes its height, $\pi\Gamma\rho_d(0)=1$ per spin:

```python
Gamma = 0.05 # the hybridization, in units of the half-bandwidth
tD = np.sqrt(2*Gamma/np.pi)*np.sqrt(ysr.lambda_factor(4.0)) # tD on the mesh
fc = ysr.anderson_spin_chain(1, 12, U=0.5, tD=tD, Lambda=4.0, itensor_version=3)
fc.maxm, fc.nsweeps, fc.cutoff = 160, 30, 1e-12
(e, didv) = ysr.get_stm_spectrum(fc, np.array([0.0]), submode="NRG", nz=2)
print(np.pi*Gamma*didv/2) # 1.000
```
