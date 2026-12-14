# States and operators

## Operators

On an operator `A`, `A.simplify()` collects equal terms,
and `A.is_hermitian()`, `A.is_antihermitian()` and `A.is_zero()` answer by
reading the terms. A `True` answer is exact. A `False` answer can be wrong
when the property depends on an identity of the local space, such as
$S^xS^x=1/4$ for spin 1/2. `sc.is_hermitian(A)` does not have this
limitation, since it also checks numerically on the chain.

`sc.toMPO(A)` builds the matrix product operator of `A` once. Two such
operators can be added, subtracted, multiplied by numbers and multiplied
with each other (`A + 2*B - A`, `A*B`), and `A.trace()` is their trace,
so `(Sz[0]*Hmpo*Hmpo).trace()` is a moment of the spectrum. To combine
Hamiltonians, it is simpler to sum the
operator expressions before calling `set_hamiltonian`. On a small chain,
`sc.get_full_matrix(A)` returns the dense matrix of any operator, to
check a model against another code.

## States and operators

The chain also gives the basic operations on
states. Here `wf` is a state, for example `wf = sc.get_gs()`, and `A` an
operator:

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
| `sc.trace(A)`, `sc.inverse_trace(A)` | $\mathrm{Tr}\,A$, $\mathrm{Tr}\,A^{-1}$ |
| `sc.operator_norm(A)` | an estimate of $\lVert A\rVert$ |
| `sc.is_zero_operator(A)` | whether $A=0$ |
| `wf.dot(wf2)`, `wf.norm()` | $\langle\psi\vert \psi_2\rangle$, $\lVert\psi\rVert$ |
| `wf.normalize()` | $\vert \psi\rangle/\lVert\psi\rVert$ |
| `wf.get_conjugate()` | the complex conjugate state |
| `sc.hadamard_product(a, b, conj=(True, False))` | the state with amplitudes $a(s)^*b(s)$ |
| `sc.elementwise_map(wf, f)` | the state with amplitudes $f(\psi(s))$ |

A state remembers the backend that made it (an MPS for DMRG, a vector for
`mode="ED"`), and these operations run on that backend. Give `mode="ED"`
to `overlap` and `aMb` when the states come from ED. On DMRG,
`exponential` needs a Hermitian or an anti-Hermitian `A`, so
`sc.exponential(-1j*t*h, wf)` is a real-time step. For a general `A` use
`mode="ED"` on a small chain. On DMRG, `applyinverse` solves $A x=\psi$
by two-site sweeps on `itensor_version="python"` when $A$ is not
Hermitian, such as the resolvent $z-H$ off the real axis, as DMRG solves
the ground state. A Hermitian $A$, the other backends and a conserved
sector take BiCGSTAB. `sc.inverse_solver="bicgstab"` or `"sweep"` forces one (`"sweep"`
on `itensor_version=3`, `"python"` and `"julia_live"`). The sweeps warn if the residual stays above the
tolerance, as it can for an $A$ with eigenvalues of both signs.
`sc.inverse_nsweeps` is the largest number of sweeps (default 10).

The elementwise products are taken in the computational basis $s$ of the
sites. On `itensor_version=3`, `"python"` and `"julia_live"` they use recursive sketched
interpolation (arXiv:2602.17974), with `maxm=` the bond dimension of the
result; `method="direct"` is the exact product compressed by SVD, more
accurate and more expensive. `elementwise_map` is the extension of the
same method to a nonlinear `f`, exact once the bond dimension holds the
result. For fermions a product of two amplitudes depends on the sign
convention of the basis states, while $|\psi(s)|^2$ does not. The
[Participation entropy](entanglement.md#participation-entropy) is built on
them.

## Sums of states kept as a list

We will now see how to work with a superposition without forming it. On
DMRG the sum of two MPS has the sum of their bond dimensions, so
`sc.summps` truncates it back to `maxm` and loses part of the state. For
a superposition $\vert s\rangle=\sum_a c_a\vert a\rangle$ of $K$ states,
an overlap or a matrix element needs only the pairs,

$$\langle s\vert A\vert s\rangle=\sum_{ab}c_a^*c_b\,\langle a\vert A\vert b\rangle ,$$

and `sc.mps_sum` computes it this way, with nothing truncated. This is
useful for the eigenstates of a Hamiltonian in a small basis of MPS, as in
a Krylov method: many superpositions of the same states share the same
pairs. The cost is $K^2$ matrix elements instead of one.

```python
sc.maxm = 8                              # a bond dimension that truncates
es, wfs = sc.get_excited_states(n=3)
s = sc.mps_sum(wfs, [1.0, 0.5, -0.5])    # the sum, kept as a list
s.norm()                                 # from the pairs of states
s.expectation(h)                         # <s|H|s>/<s|s>
s.overlap(wfs[0])                        # <s|a>
s.matrix_element(sc.Sz[0], s2)           # <s|A|s2>, s2 another sum or a state
w = s.contract()                         # one MPS, truncated to maxm
```

Sums can be added, subtracted and multiplied by numbers, and `A*s`
applies an operator to every state of the sum. On 10 spins with `maxm=8`
the contracted state has lost about $10^{-5}$ of the norm of the sum,
which is what the truncation removed.

The result is exact against truncation, but not against cancellation. If
the coefficients nearly cancel, the pairs lose digits, twice for a norm
or an expectation value. These calls estimate that loss, and above the
tolerance they switch to the exact sum of the states and warn. This sum
is formed with nothing truncated, so its bond dimension can reach the sum
of those of the states.

- `coefs`: the coefficients $c_a$, all ones by default.
- `tol` (default $10^{-8}$): the largest relative loss to cancellation
  accepted for a norm or an expectation value.
- `info=True` (in `norm`, `expectation`, `overlap`, `matrix_element`):
  also return the estimate of the loss.
- `s.contract(method="exact")`: the sum as one MPS from the direct sum,
  truncated once, more accurate than the default when the terms cancel.
  The other names are `"pairwise"` (v3 and the pairwise sum of v2 and
  `julia_live`) and `"densitymatrix"` (`"python"`). A name a backend does
  not have raises `NotImplementedError`, and an unknown name `ValueError`.

## Several chains

`sc.copy()` returns an independent chain with the same Hamiltonian and
settings, to compare two values of `maxm` on the same model, or to keep a
converged chain while another one is modified. Two chains never share a
state.

Two methods solve an auxiliary problem on a copy of the chain and leave
`sc` untouched:

```python
e_min = sc.lowest_eigenvalue(sum(sc.Sz))   # smallest eigenvalue of any Hermitian operator, here -n/2
W = sc.bandwidth(h)                        # E_max - E_min of H
```

The bandwidth is the energy scale the kernel polynomial method rescales
by ([Choosing a correlator method](correlator-methods.md)).
