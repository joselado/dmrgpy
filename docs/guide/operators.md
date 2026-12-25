# States and operators

This page lists the operations on operators and on states. The examples
use a Heisenberg chain of 10 spins and its ground state `wf`:

```python
from dmrgpy import spinchain
n = 10
sc = spinchain.Spin_Chain(["S=1/2"]*n)
h = sum(sc.SS(i, i+1) for i in range(n-1))
sc.set_hamiltonian(h)
wf = sc.get_gs()
```

## Operators

Here `A` and `B` are operator expressions, written as `h` is.

- `A.simplify()`: the same operator with equal terms collected.
- `A.is_hermitian()`, `A.is_antihermitian()`, `A.is_zero()`: an answer
  read from the terms. A `True` is exact. A `False` can be wrong when the
  property needs an identity of the local space, such as $S^xS^x=1/4$ for
  spin 1/2.
- `sc.is_hermitian(A)`: the same question, also checked numerically on the
  chain, so it does not have this limitation.
- `sc.toMPO(A)`: the matrix product operator of `A`, built once, for an
  operator used many times. Two of them can be added, subtracted,
  multiplied by numbers and multiplied with each other, and `.trace()` is
  their trace, over the conserved sector when one is set, so with `hm = sc.toMPO(h)` the moment
  $\mathrm{Tr}\,H^2$ is `(hm*hm).trace()`. The product is truncated
  relative to its own norm, so it is right for a trace but not for an
  expectation value that is small next to that norm, such as
  $\langle (H-E)^2\rangle$: apply the operators one after the other, or
  use `sc.gs_energy_fluctuation()`. A Hamiltonian can be set as such an
  operator, `sc.set_hamiltonian(hm)`. To combine Hamiltonians, it is
  simpler to sum the operator expressions before `set_hamiltonian`.
- `sc.get_full_matrix(A)`: the matrix of `A` on a small chain, sparse
  (`.toarray()` gives the dense one) and restricted to the conserved
  sector when one is set, to check a model against another code.

## Operations on states

Here `wf`, `a` and `b` are states and `A` an operator.

| Call | Returns |
|---|---|
| `sc.overlap(a, b)` | $\langle a\vert b\rangle$ |
| `sc.aMb(a, A, b)` | $\langle a\vert A\vert b\rangle$ |
| `sc.applyoperator(A, wf)`, or `A*wf` | $A\vert \psi\rangle$ |
| `sc.applyinverse(A, wf)` | $A^{-1}\vert \psi\rangle$, solved iteratively |
| `sc.exponential(A, wf)` | $e^{A}\vert \psi\rangle$ |
| `sc.summps(a, b)` | $\vert a\rangle+\vert b\rangle$ |
| `sc.mps_sum(states, coefs)` | $\sum_a c_a\vert a\rangle$ kept as a list, see [below](#sums-of-states-kept-as-a-list) |
| `sc.scale_mps(x, wf)`, or `wf*x` | $x\vert \psi\rangle$ |
| `sc.trace(A)` | $\mathrm{Tr}\,A$ |
| `sc.inverse_trace(A)` | $\mathrm{Tr}\,A^{-1}/D$, $D$ the dimension of the Hilbert space; exact on a small chain, an estimate from random states with `mode="DMRG"` |
| `sc.operator_norm(A)` | the mean of $\lVert A\vert\psi\rangle\rVert^2$ over a few random states, zero only for $A=0$ |
| `sc.is_zero_operator(A)` | whether $A=0$ |
| `wf.dot(a)`, `wf.norm()` | $\langle\psi\vert a\rangle$, $\lVert\psi\rVert$ |
| `wf.normalize()` | $\vert \psi\rangle/\lVert\psi\rVert$ |
| `wf.get_conjugate()` | the complex conjugate state |
| `sc.hadamard_product(a, b, conj=(True, False))` | the state with amplitudes $a(s)^*b(s)$ |
| `sc.elementwise_map(wf, f)` | the state with amplitudes $f(\psi(s))$ |

What to know before using them:

- A state is an MPS for DMRG or a vector for `mode="ED"`, and the type of
  the state decides which of the two runs, so `mode=` is not needed. An
  MPS of another chain with the same sites is converted where it enters, see
  [States of another chain](#states-of-another-chain).
- `exponential` takes any `A`. With `A = -1j*dt*h` it is a real-time step of
  length `dt` ([Evolved states](real-time.md#evolved-states)), also for a
  non-Hermitian `h`. The number of steps grows with the bandwidth of `A`.
- `applyinverse` is solved iteratively, and it warns when the residual
  stays above the tolerance. With a number in place of `A` it divides the
  state by it, exactly.
- `hadamard_product` and `elementwise_map` work in the computational basis
  $s$ of the sites, with `maxm=` the bond dimension of the result. For
  fermions a product of two amplitudes depends on the sign convention of
  the basis states, while $|\psi(s)|^2$ does not. The
  [Participation entropy](entanglement.md#participation-entropy) is built
  on them.

## States of another chain

Every call of this page, and every call that takes a state, such as
`vev(A, wf=wf)` and `set_gs(wf)`, accepts an MPS made on another chain with
the same sites: a copy of the chain, a chain on another DMRG backend, a
chain inside a conserved sector or outside of it. The state is converted
where it enters, with its norm, and exactly unless it enters a sector
from outside. An operation between two states stays in the sector when
the chain of the call holds it and both states are in it, and is dense
otherwise. `A*wf` runs on the chain that made `wf`. To apply an operator
that changes the charge to a state of a sector, call it on a chain
without the sector, `sc.applyoperator(A, wf)`.

A chain with a conserved sector takes a state of the full Hilbert space
only when the state has the charge of the sector, for example the ground
state of a chain without a sector, when that level is not degenerate
between sectors. It enters by its projection on the sector,
compressed at the cutoff of the chain. A weight outside the sector above
$10^{-6}$ of the norm squared stops the call, and the message gives the
weight. This happens on a ground level degenerate between sectors, such
as a chain with an odd number of spins 1/2, and at a small bond dimension
when a close multiplet mixes into the solved state. The method
`import_mps(wf)` of a chain makes the conversion explicitly, and
`project=True` keeps the part of the state inside the sector.

```python
sc0 = spinchain.Spin_Chain(["S=1/2"]*n)    # a second chain, same sites
sc0.set_hamiltonian(h)
sc0.set_conserved_sector(Sz=0)             # total Sz = 0
sc0.set_gs(wf)                             # wf of sc, now in the sector
e0 = sc0.gs_energy()                       # its energy, not solved again
x = sc.Sx[0]*wf                            # total Sz = +1 and -1
p = sc0.import_mps(wf + x, project=True)   # the part at Sz = 0, here wf
```

Here `e0` is the energy of `wf`, and `p` equals `wf`. A chain moved to
another backend, with `sc.setup_python()` or `sc.setup_cpp(3)`, starts its
next ground-state solve from the state of the old backend. The answer is
then the one of the new backend, from a start that is already close to it.

## Sums of states kept as a list

On DMRG the sum of two MPS has the sum of their bond dimensions, so
`sc.summps` truncates it back to `maxm` and loses part of the state. For a
superposition $\vert s\rangle=\sum_a c_a\vert a\rangle$ of $K$ states, an
overlap or a matrix element needs only the pairs,

$$\langle s\vert A\vert s\rangle=\sum_{ab}c_a^*c_b\,\langle a\vert A\vert b\rangle ,$$

and `sc.mps_sum` computes it this way, with nothing truncated. This is
useful for the eigenstates of a Hamiltonian in a small basis of MPS, as in
a Krylov method. The cost is $K^2$ matrix elements instead of one.

```python
sc.maxm = 8                              # a bond dimension that truncates
es, wfs = sc.get_excited_states(n=3)     # three states
s = sc.mps_sum(wfs, [1.0, 0.5, -0.5])    # the sum, kept as a list
s2 = wfs[1]                              # another state, or another sum
s.norm()                                 # from the pairs of states
s.expectation(h)                         # <s|H|s>/<s|s>
s.overlap(wfs[0])                        # <s|wfs[0]>
s.matrix_element(sc.Sz[0], s2)           # <s|A|s2>
w = s.contract()                         # one MPS, truncated to maxm
```

Sums can be added, subtracted and multiplied by numbers, and `A*s`
applies an operator to every state of the sum. If the coefficients nearly
cancel, the pairs lose digits. Then `s.norm()`, `s.expectation(A)` and
`s.matrix_element(A)` without a second state warn and switch to the exact
sum of the states. `overlap` and `matrix_element` with another state lose
the digits only once, as the exact sum does, and keep the pair value.

- `coefs`: the coefficients $c_a$, all ones by default.
- `s.contract()`: the sum as one MPS, truncated to `maxm`.

## Copies and auxiliary problems

`sc.copy()` returns an independent chain with the same Hamiltonian and
settings, to compare two values of `maxm` on the same model, or to keep a
converged chain while another one is modified. The copy starts in the same
state as `sc`, the ground state or the state given with `set_gs`, so it
gives the same averages. What is done on one chain afterwards does not
change the other.

Two methods solve an auxiliary problem on a copy of the chain and leave
`sc` untouched:

```python
e_min = sc.lowest_eigenvalue(sum(sc.Sz))   # smallest eigenvalue of any Hermitian operator, here -n/2
W = sc.bandwidth(h)                        # E_max - E_min of H
```

The bandwidth is the energy scale the kernel polynomial method rescales
by ([Choosing a correlator method](correlator-methods.md)).
