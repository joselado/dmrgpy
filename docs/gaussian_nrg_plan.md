# A Gaussian bath with a few correlated orbitals, solved by ED or MPS

This is a plan, not implemented. It records the route discussed on
2026-12-14 for an impurity solver where the bath is a Gaussian state
except for a few orbitals the impurity correlates, and where the small
interacting problem is solved by ED or by an MPS with the same code.

## The question

The bath electrons of an impurity model are free, so everything except the
impurity correlations is Gaussian. Bravyi and Gosset proved that an
impurity ground state is a superposition of a number of Gaussian states
that does not grow with the bath. Debertolis, Florens and Snyman measured
it on Wilson chains: the occupations of the natural orbitals of the NRG
ground state decay exponentially to 0 or 1, with a rate that falls roughly
as 1/log(1/T_K). So the correlated part is the impurity plus a number of
orbitals of order log(D/T_K), and the rest is a Slater determinant.

Can we use this to make a small interacting problem that ED or DMRG
solves, and still get the spectral function at the Kondo scale?

## The route

1. **Rotation of the bath.** Take the one-body density matrix of a
   reference state (mean field first, the correlated state later) and
   rotate only the bath into its natural orbitals, keeping the impurity as
   it is. `get_gaussian_basis` (the Fishman-White circuit with a fixed
   impurity, arXiv:2212.09798) and `natural_basis` already do this.
2. **Two chains.** As Lu, Cao, Hansmann and Haverkort do, tridiagonalize
   the filled orbitals into a valence chain and the empty ones into a
   conduction chain, both hanging off the impurity and the active
   orbitals. Sites beyond L on each chain are frozen as a Slater
   determinant; the error of this cut is exponentially small in L.
3. **The small problem.** H_I is the impurity, the active orbitals and L
   sites per chain, 16 to 20 spinful modes at L = 3 or 4. It is one chain
   object, so it goes to ED in an (Nf, Sz) sector (`mode="ED"`, with the
   direct sector build) or to DMRG for a larger L or a cluster impurity.
   Nothing in the method depends on the solver.
4. **Self-consistency.** Recompute the density matrix from the correlated
   solution, rotate again, repeat until the occupations converge, as the
   natural orbitals renormalization group (NORG) does.
5. **The spectral function.** This is the open part.
   - Lu et al. build a Krylov space from c^dag|GS> inside H_I and add one
     and two particle-hole excitations into the frozen tails, then take
     the resolvent. They benchmark at a broadening of 0.04 D, never at a
     Kondo scale.
   - NORG uses a correction vector at a fixed broadening of 0.02.
   - Boutin and Bauer compute no Green's function.
   - For logarithmic resolution: keep a Wilson-discretized bath, so that
     the two tail chains keep geometric hoppings, and hand the basis of
     H_I over to an NRG along them, one valence and one conduction site
     per shell. This is the hand-over of `nrgmps` with a new head. That
     the tail chains keep geometric hoppings is an expectation, not
     checked.

At finite temperature Kitatani, Sakai and Arita build the natural orbitals
per (Nf, Sz) sector, which fits the sector machinery of dmrgpy.

## Where it should pay off

For one Anderson or Kondo impurity NRG is already cheap, and log(D/T_K)
active orbitals is about the NRG shell count. The gain should come for
clusters and several orbitals, where the NRG start shell grows as d^n and
the MPS heads of `nrgclustermps` land in local minima: a head made of the
impurity and a few natural orbitals is far less entangled.

## Phases

1. Ground state only, with ED and with DMRG: energy, impurity
   correlations and the Kondo cloud, against DMRG on the Wilson chain and
   against `nrgthermo` for T_K.
2. The projection Green's function of Lu et al. on H_I, against the exact
   route of `nrgspectral` at the Kondo scale. This decides whether step 5
   needs the NRG tail.
3. The NRG tail along the two chains, only if phase 2 does not resolve
   T_K.

Step 5 is a new algorithm and goes to a Fable review before any code.

## A cheaper check on the way

Saberi, Weichselbaum and von Delft showed that a variational MPS on the
unfolded Wilson chain (spin up on one side of the impurity, spin down on
the other) reproduces all NRG states at lower cost, since up and down are
weakly entangled. Reordering the MPS heads of `nrgmps` and
`nrgclustermps` that way is a small change, and the first thing to
measure: the maxm for a converged energy and the spread over starts, in
the two orders.

## References

- Bravyi, Gosset, arXiv:1609.00735 (the structure theorem).
- Debertolis, Florens, Snyman, arXiv:2011.12678 (natural orbitals of the
  NRG ground state, ground state only).
- Lu, Cao, Hansmann, Haverkort, arXiv:1909.02757 (two chains, frozen
  tails, projection Green's function); Kitatani, Sakai, Arita,
  arXiv:2107.06517 (finite temperature, orbitals per sector).
- He, Lu, arXiv:1306.3662, 1803.03072; iNORG, arXiv:2607.13993 (NORG).
- Boutin, Bauer, arXiv:2105.01088 (superpositions of Gaussian states).
- Ashida, Shi, Bañuls, Cirac, Demler, arXiv:1802.03861 (non-Gaussian
  variational states with a decoupling transformation).
- Saberi, Weichselbaum, von Delft, arXiv:0804.0193 (the unfolded chain).

Parts of these papers were read as summaries, not verbatim; read them in
full before phase 1.
