# Ways to make the many-body density of states better

This note keeps the options for improving `get_dos` (`manybodydos.py`)
that were discussed on 2026-12-15, for later. The method averages KPM
moments over random MPS. It has two errors of different kind, and each
option below acts on one of them.

- The sampling error. A random MPS is exact on average, but one draw has
  a larger spread than a dense random vector, more so at a small bond
  dimension and in the band tails. This error falls as one over the
  square root of the number of draws.
- The truncation error. The Chebyshev vectors T_k(H)|r> gain entanglement
  with k, roughly as a state evolved to a time k/W, and cutting them at
  `kpmmaxm` biases the moments. More draws do not remove it. On the
  Heisenberg chain the default `kpmmaxm=64` certifies only up to about 12
  sites; `kpmmaxm=128` with `delta=1.0` reaches about 20 sites
  (`docs/development.md`, section 4.16).

The first option, the exact trace by purification, was picked on
2026-12-15, measured, and is the default route of `get_dos` on spin
chains since then (`method="purification"`, `docs/development.md` section
4.16). The other four are kept here.

## 1. The exact trace by purification (done for spin chains)

Each site is paired with an ancilla of the same kind in the maximally
entangled state sum_s |s>|s>/sqrt(d). The product of these pairs |I> has
bond dimension d inside a pair and 1 between pairs, and the reduced state
of the physical sites is I/D, so (1/D) Tr f(H) = <I| f(H) x 1 |I> exactly.
One deterministic Chebyshev recursion on the doubled chain gives the exact
moments, with no draws and no spread. `Thermal_Spin_Chain` builds an
equivalent state, a product of singlets, as its infinite-temperature
start. The cost moves to the operator
entanglement of T_k(H), on a chain of 2N sites with next-nearest-neighbour
terms, so whether it is cheaper than the random draws at the same
`kpmmaxm` has to be measured. Measured: at 20 sites and `kpmmaxm=64` it is
2e-5 off the free-fermion moments of the XX chain in 3 s, where ten random
draws are 1e-2 off in 37 s, and it holds on the Heisenberg and J1-J2
chains against ED at 12 sites. What is left is the fermion chain: the
Jordan-Wigner string of a hopping crosses the ancillas, so the pairs must
be chosen with the parity of each pair fixed and H rewritten with the
string of the doubled chain, which is not done.

## 2. Return what the bond dimension certifies

The doubling check tells, order by order, where the moments stop being
right: on the XX chain of 24 sites the moments follow the exact ones up
to an order of about 6, 18 and 30 at `kpmmaxm` 32, 64 and 128. Instead of
returning a warned, biased curve at the requested `delta`, `get_dos` could
stop the recursion at that order and return the density of states at the
broadening it supports, warning with the broadening it reached. This is
the package rule that an input out of reach falls back and says so. It
needs the doubling gap per order from the sessions, which today report
only its largest value.

## 3. Extend the certified moments by linear prediction

`kpm_extrapolate` and `kpmextrapolate.extrapolate_moments` already exist.
The many-body density of states is smooth, so predicting the high moments
from the certified ones should work better than for a ground-state
correlator with sharp poles. It has to be validated against the
free-fermion density of states of the XX chain, at the sizes where the
plain route is out of reach, before it can be trusted.

## 4. Exact low moments as control variates

Tr H^k / D for small k is an exact MPO trace (`toMPO`, `trace()`), cheap
while the MPO of H^k stays small. Replacing the low moments of the draws
by exact ones, or subtracting from each draw its deviation in those
moments weighted by the measured correlation, lowers the sampling error
of the broad shape. It does not help the high moments, which set the
resolution.

## 5. Symmetry sectors

rho = sum over sectors s of (D_s/D) rho_s, and with quantum numbers v3 is
several times faster at large size. This needs a random start inside a
sector whose average is the identity of the sector. The present start,
`sector_mps`, is a sum of product states of the sector and is biased, so
`get_dos` refuses a sector on DMRG. For spin 1/2 each charge block of a
site has dimension 1, so Gaussian blocks per charge give only random
phases, whose average is diagonal in the product basis but not uniform.
An unbiased sector start needs another construction, which is the open
part of this option.
