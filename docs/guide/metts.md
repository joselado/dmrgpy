# METTS and imaginary time

On this page we compute thermal averages by sampling typical states,
which are reached by an evolution in imaginary time. We first see the
evolution, which is also a way to the ground state, and then the
sampling.

## Imaginary-time evolution

Imaginary-time evolution projects a state onto the low energies,

$$|\psi(\tau)\rangle\propto e^{-\tau H}|\psi\rangle
=\sum_n e^{-E_n\tau}|n\rangle\langle n|\psi\rangle .$$

At long $\tau$ it gives the ground state, and at $\tau=\beta/2$ it is the
step of METTS below. Each eigenstate decays as $e^{-(E_n-E_0)\tau}$, so the
energy scale that matters falls as $\tau$ grows, and the time steps can grow
with it (Zima, Stoudenmire, White, Parcollet and Kaye, arXiv:2606.02930).
The grid has panels $[0,\tau_0]$, $[\tau_0,2\tau_0]$, $[2\tau_0,4\tau_0]$,
... up to $\tau$, with a few equal steps in each, so the number of steps
grows as $\log\tau$ and not as $\tau$. A long step needs an implicit
rule, the trapezoid rule

$$\Big(1+\tfrac{\Delta\tau}{2}(H-E_0)\Big)|\psi_k\rangle=
\Big(1-\tfrac{\Delta\tau}{2}(H-E_0)\Big)|\psi_{k-1}\rangle ,$$

which is stable for any step size. Each step needs one linear solve. Here
`h` is the Hamiltonian of the chain and
`wf` the initial state, for example a Néel state:

```python
wft = sc.evolve_imaginary_time(wf, 100.)     # normalized e^{-100 H}|wf>
taus, e = sc.evolve_imaginary_time_and_measure(h, wf, 100.)
```

The second call returns the grid times and $\langle\psi(\tau)|h|\psi(\tau)\rangle$
on them. With an ED state, `mode="ED"` gives the exact evolution on the
same grid. In `examples/finite_temperature/imaginary_time_log_grid` the
Néel state of a 12-site Heisenberg chain reaches $\tau=1000$ in 72 steps,
and its energy ends $5\times10^{-12}$ above $E_0$. The error of the trapezoid
rule falls as $1/n^2$ with the number $n$ of steps per panel. It is largest
at intermediate $\tau$, where the energy is off by about $2\times10^{-3}$
(in units of the exchange) at $n=4$ in that example. The keywords are:

- `nsteps`: the steps per panel (default 4).
- `tau0`: the end of the first panel (default 0.01 over the largest
  coupling of $H$). The first steps must resolve the highest energies the
  initial state contains.
- `order`: 2 for the trapezoid rule, 4, 6, ... for the Gauss-Legendre
  rules, more accurate per step, with `order/2` complex linear solves each.
- `shift`: the energy subtracted from $H$, by default the ground-state
  energy. It must be the ground-state energy: with a lower shift the long
  steps stop projecting.

It works with `itensor_version=3` (at least 3 sites), `"python"` and
`"julia_live"`, for a Hermitian $H$.

## METTS

Minimally entangled typical thermal states (Stoudenmire and
White, arXiv:1002.1305) sample product states $|i\rangle$ with a Markov
chain. Each one is evolved to
$|\phi_i\rangle\propto e^{-\beta H/2}|i\rangle$ and then collapsed to a new
product state. The plain average of $\langle\phi_i|O|\phi_i\rangle$ over
the chain is the thermal average. The states stay weakly entangled, so
no ancillas are needed. Here `sc` is the Heisenberg chain of [Ground state](ground-state.md):

```python
T = 0.5
mean, err = sc.metts_vev(sc.Sz[0]*sc.Sz[1], T, nsamples=300, nwarmup=30)
res = sc.metts_vev([sc.Sz[0], sc.Sz[1], h], T)   # list of (mean, err)
```

Being a Monte Carlo method, it returns a mean and a statistical error.
The METTS energies in the figure of [Purification](purification.md), with
300 samples per temperature, agree with the exact energy within two error
bars.
The error assumes independent samples, so it is too small when samples
are correlated. Measuring several operators in one call is much cheaper
than one call per operator, since they share the samples. The keywords
are:

- `nsamples`, `nwarmup`: the number of samples, and the number of first
  steps discarded for equilibration.
- `dbeta_half_step`: the imaginary-time step (default 0.05).
- `basis_ops`: the two bases used in turn for the collapse (default
  `("Sz","Sx")`). Alternating them reduces autocorrelation.
- `njobs`: runs independent Markov chains in parallel processes. Only
  for `itensor_version="python"`.
- `itime`: how each sample is evolved to $\beta/2$. By default the cheaper
  of two ways at the same accuracy: TDVP steps of `dbeta_half_step` at
  high temperature, and below $T\approx0.12$ (in units of the largest
  coupling) the implicit steps of
  [Imaginary-time evolution](#imaginary-time-evolution), whose number
  grows as $\log\beta$ instead of $\beta$. `itime="tdvp"` or
  `itime="implicit"` forces one, and `itime_options` takes the keywords of
  `evolve_imaginary_time`, with 8 steps per panel by default here.

METTS works with `itensor_version=3` (at least 3 sites), `"python"` and
`"julia_live"`. It
is not available on `itensor_version=2`, where it raises an error. It
also raises if the samples cannot leave one sector of a charge or a parity
that $H$ conserves. This is the case when every basis operator commutes
with a conserved particle number or $S^z_{\rm tot}$. It is also
the case for a single $S^x$ when $H$ conserves $\sum_i S^x_i$. A charge
that $H$ breaks can still leave a discrete symmetry, and a basis that
commutes with it is refused too. Examples are $\prod_i 2S^x_i$ on spin
1/2, $e^{i\pi S^z_{\rm tot}}$ on spin 1 with an anisotropy
$E(S_x^2-S_y^2)$, and $e^{2\pi i S^z_{\rm tot}/3}$ with a term
$S_+^3+S_-^3$. The symmetry can also act on part of the chain, with a
weight of its own on each site. Examples are $S^z_0$ of a spin coupled
to the rest only by $S^z_0S^z_1$, and $4S^z_1S^z_2$ on an Ising chain
with a term $S^x_iS^x_{i+1}S^x_{i+2}$. With `basis_ops=("Sz",)` both are
refused. A projector such as `Proj0` of a clock site collapses on the
number states, so it is refused where $H$ keeps $\sum_iN_i$ mod $Z$.
A kinetic constraint can also trap the samples, with no symmetry at all.
In the PXP chain, $P^\downarrow_{i-1}S^x_iP^\downarrow_{i+1}$ flips a
spin only when both neighbours are down, so the product states split
into fragments. A basis whose operators do not mix the states of a
site, as `("Sz",)` here, is accepted only if every site can flip for
every state of its neighbours, directly or with the help of sites that
can, with no condition on them. A site that flips only under a
condition on its neighbours is refused too. An example is the East
chain, where $(\tfrac12+S^z_{i-1})S^x_i$ flips spin $i$ only when spin
$i-1$ is up: the product states are connected, but the samples mix
slowly, with an error bar that does not show it. This test is
sufficient and not necessary, so it can refuse a basis that would work.
The error message names a basis that mixes every site, such as
`("Sz","Sx")`. On a fermion chain METTS raises for every basis, since $H$
conserves the fermion parity and no Hermitian operator of one fermion site
changes it. So METTS is for spin chains, and a fermion model is sampled as
a spin chain through the Jordan-Wigner transformation. A boson chain with
a pair term $AA+A^\dagger A^\dagger$ keeps the parity $(-1)^N$, and `N`
keeps it on each site, so `basis_ops=("N",)` is refused there. The
quadrature `X`, $X=A+A^\dagger$, changes the boson number, so
`basis_ops=("N","X")` mixes the number states on any boson chain. The
default `basis_ops` avoids all of this on a spin chain.

The same sampling gives real-time thermal correlators
$C_{AB}(t)=\langle A(t)B\rangle_T$ (arXiv:2405.18484). Each sample
$|\psi_i\rangle$ gives $\langle\psi_i|e^{iHt}Ae^{-iHt}B|\psi_i\rangle$ by
real-time evolution, and the average is $C_{AB}(t)$:

```python
ts, c, err = sc.metts_dynamical_correlator((sc.Sz[0], sc.Sz[0]), T,
                 nt=100, dt=0.1, nsamples=200, nwarmup=30)
```

The result is in the time domain, on $t=0,\Delta t,\dots,(n_t-1)\Delta t$.
For a spectrum, apply a window and a Fourier transform yourself.
