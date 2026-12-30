# METTS and imaginary time

On this page we compute thermal averages by sampling typical states,
which are reached by an evolution in imaginary time. We first see the
evolution, which is also a way to the ground state, and then the
sampling. We use a spin-1/2 Heisenberg chain:

```python
from dmrgpy import spinchain
n = 10
sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
        for i in range(n-1))
sc.set_hamiltonian(h)
```

## Imaginary-time evolution

Imaginary-time evolution projects a state onto the low energies,

$$|\psi(\tau)\rangle\propto e^{-\tau H}|\psi\rangle
=\sum_n e^{-E_n\tau}|n\rangle\langle n|\psi\rangle .$$

At long $\tau$ it gives the ground state, and at $\tau=\beta/2$, with
$\beta=1/T$ the inverse temperature, it is the step of METTS below. Each eigenstate decays as $e^{-(E_n-E_0)\tau}$, so
the energy scale that matters falls as $\tau$ grows, and the implicit time
steps grow with it, so that their number grows as $\log\tau$ and not as
$\tau$ (Zima, Stoudenmire, White, Parcollet and Kaye,
[arXiv:2606.02930](https://arxiv.org/abs/2606.02930)).
We start from a Néel state, the ground state of a staggered field:

```python
sc.set_hamiltonian(sum((-1)**i*sc.Sz[i] for i in range(n)))
neel = sc.get_gs()                            # Neel product state
sc.set_hamiltonian(h)
wft = sc.evolve_imaginary_time(neel, 100.)    # normalized e^{-100 H}|neel>
taus, e = sc.evolve_imaginary_time_and_measure(h, neel, 100.)
```

The second call returns the times of the grid and
$\langle\psi(\tau)|H|\psi(\tau)\rangle$ on them, which falls to the
ground-state energy $E_0$. With `mode="ED"` and a start from
`get_gs(mode="ED")`, the evolution is exact on the same grid. The keywords are:

- `nsteps`: the number of equal steps in each panel of the grid, the
  panels doubling in length (default 4). The default is converged, also at the
  times where the energy falls, and a warning says when the steps are too long.
  For a start in another sector than the ground state, `nsteps` does not refine
  the steps at long times.
- `shift`: the energy subtracted from $H$. By default it is the
  ground-state energy, or the lowest level of the sector of the start when
  the start has another charge or $S^z$ than the ground state. A number
  given here must be that energy: with a lower shift the long steps stop
  projecting.

For a non-Hermitian $H$ the state goes to the level with the lowest real part
of the energy. The number of steps then grows as $\tau$. In a
[conserved sector](ground-state.md#fixed-particle-number-or-fixed-magnetization)
the state keeps its charge, and long times give the lowest level of the
sector. For a start that mixes several sectors, evolve the part in each
sector alone: the truncation of a mixed state leaks into other sectors, and at
long times the state can end in a lower level there, which gives a warning.
A symmetry without a conserved charge, such as a reflection, is not held at
long times for a non-Hermitian $H$. The small errors of the state on a lower
level of the other parity grow as $e^{\tau\Delta E}$, with $\Delta E$ the
distance between the two levels, and a warning says from which $\tau$ they
count. See `examples/finite_temperature/imaginary_time_log_grid`.

## METTS

Minimally entangled typical thermal states (Stoudenmire and White,
[arXiv:1002.1305](https://arxiv.org/abs/1002.1305)) sample product states
$|i\rangle$ with a Markov chain. Each one is evolved to
$|\phi_i\rangle\propto e^{-\beta H/2}|i\rangle$, at the inverse
temperature $\beta=1/T$, and then collapsed to a new
product state. The plain average of $\langle\phi_i|O|\phi_i\rangle$ over
the chain is the thermal average. The states stay weakly entangled, so
no ancillas are needed.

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

- `T`: the temperature, in the units of $H$.
- `nsamples`, `nwarmup`: the number of samples, and the number of first
  steps discarded for equilibration.
- `dbeta_half_step`: the imaginary-time step of the TDVP route (default
  0.05 over the largest coupling of $H$). Below about $T=0.12$ in units of the largest coupling, the
  logarithmic grid of [Imaginary-time evolution](#imaginary-time-evolution)
  is used instead.
- `basis_ops`: the two bases used in turn for the collapse (default
  `("Sz","Sx")`). Alternating them reduces autocorrelation.
- `njobs`: the number of Markov chains that run at the same time, each in its
  own process and with its own `nwarmup` steps. A script that uses it keeps
  its calls below `if __name__ == "__main__":`.

METTS needs a Hermitian $H$. The default bases `("Sz","Sx")` are for a spin
chain. On fermion and boson chains no `basis_ops` is needed: the collapse then
measures blocks of neighbouring sites in random bases, and the average is the one
of the grand canonical ensemble. On a boson chain you can also give
`basis_ops=("N","X")`, with the quadrature $X=A+A^\dagger$. A basis that you give
must let the samples leave every sector that $H$ conserves. No one-site basis of
a fermion chain does this, since $H$ conserves the parity.

In a [conserved sector](ground-state.md) both calls of this page give the average
over the states of that sector, for fermion chains too (Binder and Barthel,
[arXiv:1701.03872](https://arxiv.org/abs/1701.03872)). The collapse then
measures blocks of neighbouring sites in random bases of a definite charge, so
`basis_ops` is left out:

```python
from dmrgpy import fermionchain
fc = fermionchain.Fermionic_Chain(6)
h = sum(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i] for i in range(5))
fc.set_hamiltonian(h)
fc.set_conserved_sector(Nf=3)
mean, err = fc.metts_vev(fc.N[0]*fc.N[1], T=0.5, nsamples=100, nwarmup=10)
```

Here, and on fermion and boson chains without a sector, `err` counts the
correlation between samples, which is large at high
temperature. It is itself an estimate from the samples: with less than about 200 of
them it can be too small by a factor of two.

## Real-time thermal correlators

The same sampling gives real-time thermal correlators
$C_{AB}(t)=\langle A(t)B\rangle_T$ (Wang, McClarty, Dankova, Honecker and
Wietek, [arXiv:2405.18484](https://arxiv.org/abs/2405.18484)), the quantity
behind a finite-temperature neutron or STM spectrum. Each sample
$|\phi_i\rangle$ gives $\langle\phi_i|e^{iHt}Ae^{-iHt}B|\phi_i\rangle$ by
real-time evolution, and the average is $C_{AB}(t)$:

```python
ts, c, err = sc.metts_dynamical_correlator((sc.Sz[0], sc.Sz[0]), T,
                 nt=100, dt=0.1, nsamples=200, nwarmup=30)
```

The result is in the time domain, on $t=0,\Delta t,\dots,(n_t-1)\Delta t$.
For a spectrum, apply a window and a Fourier transform yourself, or take the
one of the purified state in [Thermal averages](thermal-averages.md). The
keywords `nt` and `dt` are the number of time steps and the time step.
The entanglement grows with time, and `tdvp_maxdim` and `tdvp_cutoff` set the
truncation of the evolution in real time apart from that of the samples.
The purified state gives the same series without sampling, as the complex
conjugate of
`timedependent.evolution_DC(sc, name=(B.get_dagger(), A.get_dagger()), T=T, nt=nt, dt=dt)`.
With `mode="ED"` this is the exact reference on a small chain.
