# Request: three baths that converge in the number of kept states

This note records a request of 2026-12-18 from a user project, and what is
known so far. The author's pick of that day is "later": nothing is built
yet. The project's own system stays out of this note; only the generic
models and the gates are here.

## What is asked

The three-bath route of the section "Three baths" of the README
(`v3=`, Gamma as a triple, a chain length per bath) passes its exact
checks, and the short third chain is exact at U = 0. Truncated, it
converges far more slowly in keep than two baths. The request is a
truncation that converges at a cost that can be run, about 30 GB and a
few hours per twist at most, so that one method gives every curve of a
spectrum. The method is ours to choose.

## Where it stands

The cost runs of 2026-12-18 used the six-orbital hub cluster of
`ladder.py` (4096 states), baths on orbitals 0, 5 and 2 with Gamma 0.02
each, D = 0.5, Lambda 4, 16 sites per chain, T = 4e-4, one twist
(z = 0), curves on `ladder.ES` with b = 0.5. From keep 4000 to 8000:

- two baths (interleaved step): the curves move by 0.2 to 1.1% at zero
  bias and by 0.1 to 1.0% at the peak, and the orbital of the third
  bath, here without one, by 0.07 of its peak above 0.125 D;
- three baths with a third chain of 4 sites: the zero-bias dI/dV of the
  end orbitals moves by 3.0 and 8.2%, and the spectrum of the third-bath
  orbital by 0.06 to 0.21 of its peak;
- three full chains: the end orbitals move by 10.6 and 15.1% at zero
  bias, and the third-bath orbital by 0.11 of its peak in 0.02 to
  0.08 D and 0.31 above 0.125 D.

At keep 8000 a three-chain run took 191 s and 7.4 GB on D22 (one twist,
route on multiplets).

## Ideas not yet tried

- A keep schedule over the shells: more states while the third chain is
  alive, fewer after it ends.
- A cut by energy in place of a fixed number of states.
- Counting and cutting in SU(2) multiplets with three baths, and never
  cutting inside a degenerate multiplet.
- The order in which the sites of the three chains enter the merged
  chain.

## The gates asked for

All on generic models.

1. On the six-orbital cluster above, two successive truncation levels
   agree within 2% for the zero-bias dI/dV of both end orbitals and for
   the spectrum of the third-bath orbital above its chain scale, with the
   time and memory of each level.
2. As Gamma3 goes to zero, the converged three-bath result goes
   continuously to the converged two-bath one (on the same chains, through
   `wilson=`).
3. A case with a known answer under truncation: a U = 0 cluster with
   three baths run with the cut on, against the exact resolvent, so that
   the error of the cut itself is measured.
4. A warning, or a returned estimate, when a three-bath run is not
   converged in the cut.
5. A cost table for a start shell of about 4000 states, and for a
   ten-orbital cluster held to a few thousand states with a third chain
   of 12 to 14 sites at Lambda 3.

If no truncation reaches gate 1, the result asked for is that statement
with the numbers, and our view of what would reach it.
