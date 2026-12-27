# Open systems

On this page we compute the steady state and the slowest relaxation modes
of a chain coupled to an environment, described by a Lindblad master
equation,

$$\frac{d\rho}{dt}=\mathcal L\rho=-i[H,\rho]+\sum_\mu\Big(L_\mu\rho L_\mu^\dagger
-\tfrac12\{L_\mu^\dagger L_\mu,\rho\}\Big).$$

The jump operators $L_\mu$ describe what the environment does: decay,
pumping, dephasing, dissipative hopping. As a reference, let us take an
XXZ chain pumped up at the left end, pumped down at the right end, and
dephased on every site:

```python
from dmrgpy import spinchain
from dmrgpy.lindblad import Lindblad_Chain
n = 6
sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + 0.5*sc.Sz[i]*sc.Sz[i+1]
        for i in range(n-1))
sc.set_hamiltonian(h)
sp = sc.Sx[0] + 1j*sc.Sy[0]          # pumps spin up at the left end
sm = sc.Sx[n-1] - 1j*sc.Sy[n-1]      # pumps spin down at the right end
jumps = [0.6*sp, 0.6*sm] + [0.4*sc.Sz[i] for i in range(n)]
lc = Lindblad_Chain(sc, jumps)
```

The chain can be a spin, boson, fermion, parafermion or mixed chain. For
fermions the jumps are written with the operators of the chain, such as
`0.6*fc.C[0]` for the loss of an electron at the first site.

## Steady state and dissipative gap

$\mathcal L$ is linear in $\rho$, so it has eigenvalues $\lambda_k$ with
$\mathrm{Re}\,\lambda_k\le 0$. The steady state is the eigenvector with
$\lambda=0$. The slowest mode sets the relaxation time through the
dissipative gap $\Delta=-\mathrm{Re}\,\lambda_1$, meaning that a generic
state approaches the steady state as $e^{-\Delta t}$. The way we do this
is by writing $\rho$ as a matrix product state on a chain of twice the
length, one site for the ket and one for the bra index of each physical
site. Then $\mathcal L$ becomes an operator on that chain, and we take its
slowest eigenvalues from time evolution, as we will see in
[Spectrum from time evolution](#spectrum-from-time-evolution).

```python
lam, res, obs = lc.get_spectrum()           # lam[0] ~ 0 is the steady state
gap = -lam[1].real                          # dissipative gap
mz = [lc.steady_state_vev(sc.Sz[i]) for i in range(n)]
```

`lam` is sorted by real part, the steady state first, and `res[k]` says
which eigenvalues are converged. For the first six levels `res[k]` is
the residual
$\lVert\mathcal L r_k-\lambda_k r_k\rVert$ of the mode, a real error
measure. A warning says when the gap is not converged; raise `nk` then
until it does not move. A small residual means that the level exists. It
does not exclude a slower mode that the calculation missed, so check the
gap at a larger `nk` or from another `seed` (with `start=` below, from
another pair of product states). For the levels after the
sixth, ask for `exact_residuals=True`, since the default `res` can be much
too small. `mz` is the magnetization profile of the steady state,
a linear ramp from $+0.18$ to $-0.18$ that carries a spin current through the chain. Here the gap is $0.0927$ against $0.0926$
from ED, and the profile agrees with ED to $10^{-4}$.

When $\mathcal L$ conserves a quantity, for example the particle number
for number-conserving jumps, every sector has its own steady state, and
several eigenvalues come back at $\lambda\approx 0$. To stay in one sector
we fix it on the chain, for example with `fc.set_conserved_sector(Nf=4, Sz=0)`,
before the call. The starts of the evolution can also be given by hand:

- `start=(psi, phi)`: one local basis state per site (the occupation, for
  bosons and spinless fermions). The evolution starts from
  $|\psi\rangle\langle\psi|$ and from the traceless
  $|\psi\rangle\langle\phi|$, and it stays in the sector of the two states,
  for example `start=([1,1,0],[0,1,1])` for two bosons on three sites.

## Relaxation in time

To see how the system reaches the steady state, we evolve the density matrix
itself and measure $\langle O\rangle(t)=\mathrm{Tr}[O\rho(t)]$. Here we
start from the ground state of a staggered field, the Néel state:

```python
sc.set_hamiltonian(sum((-1)**i*sc.Sz[i] for i in range(n)))
neel = sc.get_gs()
sc.set_hamiltonian(h)
lc = Lindblad_Chain(sc, jumps)
ts, sz = lc.evolve_and_measure(sc.Sz[2], nt=41, dt=0.25, wf=neel)
```

The dephasing damps the oscillations of the staggered magnetization, and
the pumps at the two ends build up the ramp of the steady state on a much
longer time, $1/\Delta$. The keywords are:

- `operator`: the operator to measure, or a list of them.
- `wf`: the initial state, $\rho(0)=|\psi\rangle\langle\psi|$ (default: the
  ground state of the chain).
- `rho0`: an operator as the initial density matrix instead, up to its
  trace. For example `rho0=sc.Id` is infinite temperature.
- `T`: the thermal state $e^{-H/T}/Z$ of the Hamiltonian of the chain
  instead. With `Lindblad_Chain(sc, jumps, H=h1)` the evolution has another
  Hamiltonian, so this is a quench of a thermal state.
- `nt`, `dt`: the number of times and the time between them.
- `mode="ED"`: the evolution of the full density matrix, the reference on a
  small chain.

The step of the integration is chosen inside, and a warning says when the
result is not converged. Then raise `sc.maxm` before the `Lindblad_Chain` is
built. With `info=True` a dictionary comes back too. Its `info["trace"]` is
$\mathrm{Tr}\,\rho(t)$, which the exact evolution conserves. It does not see
every error, so check also that the result does not move with `sc.maxm`.

## Correlators and spectrum of the steady state

What does a probe such as neutron scattering or tunneling see in the steady
state? It sees the correlator of two operators at different times. For
$t\ge 0$ it follows from the evolution of $B\rho$ in place of $\rho$,

$$\langle A(t)B\rangle=\mathrm{Tr}\big[A\,e^{\mathcal L t}(B\rho)\big],$$

which is called the quantum regression theorem. When $A$ and $B$ are fermion
operators such as $c_i$, a jump $L_\mu$ with an odd number of them enters
$\mathcal L$ here as $-L_\mu X L_\mu^\dagger$, since $X=B\rho$ anticommutes with
the electron that the jump exchanges with the environment. The spectrum is the
Fourier transform of the correlator,

$$S(\omega)=\frac{1}{2\pi}\int dt\,e^{i\omega t-\delta|t|}\langle A(t)B\rangle.$$

```python
import numpy as np
ts, c = lc.two_time_correlator((sc.Sz[2], sc.Sz[2]), nt=41, dt=0.25)
es, s = lc.get_dynamical_correlator((sc.Sz[2], sc.Sz[2]),
                                    es=np.linspace(-3, 3, 121), delta=0.1)
```

This is the spectrum of [Dynamical correlators](dynamical-correlators.md)
with the steady state in place of the ground state. An excitation with energy
$\omega$ gives a line at $+\omega$. The steady state also gives energy to the
probe, so there is weight at negative $\omega$. The environment gives each
line its own width, and $\delta$ comes on top of it. For fermions $A$ and $B$
can be `fc.C[i]` and `fc.Cdag[j]`, and the spectrum is the one of tunneling.
The keywords are:

- `wf`, `rho0`, `T` of `two_time_correlator`: another state at the time of
  $B$, as in the evolution above. The default is the steady state.
- `delta`: the broadening of the spectrum. A small one needs a long evolution.
- `mode="ED"`: the reference on a small chain.

A warning says when the result is not converged in `sc.maxm`.

## Spectrum from time evolution

We will now see how several slow eigenvalues of a generator $G$ come out
at once. For the Lindbladian $G=\mathcal L$; for a Hamiltonian, Hermitian
or not, $G=-H$. We evolve two random states with $G$,
$|\rho_m\rangle=e^{Gzm}|\rho_0\rangle$ after $m$ steps of length $z$,
and keep every snapshot. For $G=-H$ this is imaginary-time evolution, and
for $G=\mathcal L$ the real-time dissipative evolution. One state
evolves along $z=\delta t$, with $\delta t$ the time step `dt`, the other
along the complex contour $z=\delta t\,e^{-i\alpha}$, which slows down the decay of modes
with $\mathrm{Im}\,\lambda>0$. Then we diagonalize $G$ in the space spanned
by the snapshots. The eigenvalues $\lambda$ with the largest real part come
first. This is the method of Westhoff, Moroder, Schollwöck and Paeckel
([arXiv:2509.07709](https://arxiv.org/abs/2509.07709)), where $G$ is a
Lindbladian.
`lc.get_spectrum()` above is this method with $G=\mathcal L$. With
$G=-H$ the same method gives the low levels of any $H$, lowest first,
with $E=-\lambda$:

```python
ev, res, obs = sc.get_krylov_spectrum()  # eigenvalues of G = -H
es = -ev                                 # energies, lowest first
zz = obs(sc.Sz[0]*sc.Sz[1], 0)           # <Sz0 Sz1> in the lowest state
```

`res[k]` says how much $\lambda_k$ moves when the last snapshot of each
state is left out. A converged eigenvalue does not move, so a small
`res[k]` marks the converged part of the list. It is not an error bar.
For a Hermitian $H$ each energy is an upper bound
on the exact one at the same position. Two random starts give at most two
members of a degenerate level, so a triplet shows only two of its three
states. Levels that are far above the lowest one and close to each other,
such as the magnons in a strong field, are not resolved. The call warns
then, and for a Hermitian $H$ we take them from `get_excited()`. In a
conserved sector the levels are those of the sector. The keywords are:

- `G`: the generator of `get_krylov_spectrum`, a `MultiOperator`
  (default $-H$).
- `nk`: the number of snapshots per state (default 20).
- `dt`: the time step. The default starts from the size of the terms that
  move the state, such as a hopping or an exchange. The call then checks
  it on the result, and may change it once. A `dt` that you give is kept.
  A small `dt` gives snapshots that are almost parallel, and the spectrum
  becomes worse. For $\mathcal L$ the evolution must run for several times
  $1/\Delta$ to reach the steady state, so `nk*dt` has to be large when
  the gap is small. A warning says when the step does not suit the result.
- `exact_residuals=True`: every `res[k]` is the residual
  $\lVert G|r_k\rangle-\lambda_k|r_k\rangle\rVert$ of the normalized
  eigenvector. It is a real error measure, but it costs much more on a
  large chain. For a Lindbladian the default computes it for the first six
  levels, and a number asks for that many.
- `mode="ED"`: the eigenvalues from exact diagonalization, in the same
  order, as a reference on a small chain. For $G$, and for $\mathcal L$ up to
  5 spins 1/2, all of them come back. For a larger $\mathcal L$ the `nk` slowest
  ones do.
