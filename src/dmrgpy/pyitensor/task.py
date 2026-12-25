"""Tangent-space Krylov (TaSK) spectral functions on top of a ground-state MPS
(Kovalska, von Delft and Gleis, arXiv:2510.07279).

The idea
--------
A Lanczos recursion on MPS (Hallberg's continued fraction, or the global
Krylov of rootndmrg.py) has to compress after every H|v>, and the
compression destroys the orthogonality of the Krylov basis. TaSK runs the
recursion inside the one-site tangent space of the ground state instead,
which is an honest vector space: a vector is

    |Psi> = sum_l A_1 ... A_{l-1} T_l B_{l+1} ... B_L

with A_l (B_l) the left (right) isometries of the ground state and T_l in
the discarded space of A_l, sum_{a,s} conj(A_l[a,s,m]) T_l[a,s,r] = 0. The
gauge makes the L terms mutually orthogonal and orthogonal to |GS>, so
overlaps, sums and scalings act on the T_l alone, exactly, at O(L D^2 d).
The spectral function

    S(w) = <GS|A delta(w - H + E0) B|GS>

is approximated by projecting H - E0 and B|GS> onto that space,
H^{1perp} = P (H - E0) P and |b> = P B|GS>, and running an ordinary Lanczos
with full reorthogonalization. The Ritz pairs (w_alpha, |alpha>) give the
discrete poles and weights; no broadening enters the solve. The one
approximation is the projection P, which is exact only if the ground-state
bond dimension saturates the Hilbert space; otherwise an excitation that
needs more than a one-site change of the ground state (a multi-spinon
state, for instance) is represented through the tangent vectors closest
to it. Its size is estimated per pole by the two-site variance
||P^{2perp} H |alpha>||^2 (Hubig et al., Gleis et al.), the part of
H|alpha> that falls into the two-site discarded space.

The elastic term n = GS is not in the tangent space (which is orthogonal
to |GS>) and is returned separately as <GS|A|GS><GS|B|GS> at w = 0.

A state that is not an eigenstate
---------------------------------
The two lines above hold for an eigenstate of H. A state |psi> that the
caller set may be another one, and then H couples it to the tangent space,
by h = P H|psi>, and there is no separate line at w = 0. The recursion then
runs in the direct sum of |psi> and its tangent space (StateAndTangent),
where H - E0, with E0 = <psi|H|psi>, is [[0, h^dag], [h, P(H-E0)P]] and
B|psi> is (<psi|B|psi>, P B|psi>). This is one more number per vector and
no more applications of H. It is exact when the bonds are full, as for an
eigenstate, and the two-site variance of a pole then counts the two-site
part of H|psi> as well.

Padded bonds
------------
The size of the tangent space, sum_l (a_l d_l - b_l) b_l, is set by the
bond dimensions of the ground-state MPS, so a state of small Schmidt rank
has a small one, whatever its accuracy. Two cases where this is the whole
error: a product state (bond dimension 1, the J = 0 Kondo chain), where
the composite STM vertex, which flips the impurity spin and adds an
electron to the bath at once, is not a one-site change of |GS> and TASK
keeps a third of the weight; and a state solved in one quantum-number
sector and promoted to dense indices, whose bonds are those of one member
of a degenerate pair, smaller than those of the mixture a plain solve
returns. The paper notes the same limit for a state with an exact finite
bond dimension (AKLT) and leaves a tangent-space expansion as future work.

pad_bonds is the simplest such expansion. Every interior bond is padded
with zero slices on both neighbouring tensors, from chi_l to
max(chi_l, min(D, b_l)), b_l = min(d_1...d_l, d_{l+1}...d_L) being its
structural bound, or to b_l itself for pad_bonds="full". The state is
unchanged; the QR and LQ sweeps of mixed_gauge complete the rank-deficient
bonds with orthonormal directions, so A_l and B_l stay isometries, both
gauge relations hold, and every kept space still contains the support of
the state on its side of the bond (it contains the unpadded kept space
whenever that bond had full rank). The tangent space then contains
the unpadded one and the Lanczos is variational in a larger space. The
two-site variance is another matter: with "full" it is zero, since the
two-site discarded space is empty, but with an int below the bound the
Ritz vectors mix in the arbitrary padded directions and the variance is
inflated by them, so it is no longer a sharp error bar of the poles (on
d22, the S = 1 pair below at pad_bonds=16: a correlator exact to 1e-15
before and after padding goes from a largest pole variance of 2.6e-7 to
6.6e-4, and the one whose error falls from 8.7e-4 to 2.5e-10 keeps a
weight-averaged variance of 4.1e-6). With "full" every kept space is the
whole space of its side of the bond, the tangent space is the whole
Hilbert space orthogonal to |GS> (4^6 - 1 = 4095 on a six-site chain of
d = 4) and TASK is the Lanczos of exact diagonalization, which only fits
on short chains. With an int D below the bound the added directions are
the arbitrary completion of the QR (deterministic, but not chosen from
H|GS> or B|GS>), so their value on a long chain is not controlled; a
controlled expansion in the spirit of CBE would pick them from the
two-site discarded space.

Checked on d22 against ED CVM (tests/test_task_bond_padding.py): the
sector state of the degenerate pair S = 1, Dz = -0.05 on 4 bath sites
goes from a tangent space of 562 and an error of 8.7e-4 to 4095 and
4.9e-8 ("python"), 2.6e-8 (v3), and S = 3/2, Dz = -0.04 on 3 sites from
205 and 4.8e-2 to 4095 and 1.6e-9, 8.9e-12; padding to 16 already gives
4.9e-8 and 1.6e-9 there at a tangent space of 1791. At J = 0 TASK goes
from 1/3 of the weight (U = 0) and 0.405 (U = 0.3) to ED within 1.4e-14
("python") and 3.2e-12 (v3). A chain whose spectrum is already converged
moves by at most 4e-12, and one whose bonds are at their bound does not
move at all.

On a 21-site Wilson chain of a BCS band (v3, maxm 128, Delta = 1e-3,
Lambda = 4) padding to 128 and 256 does not help: at nkry = 100 the
subgap pole is 1.1e-5 above the sector energy difference unpadded and
4.2e-5 and 4.3e-5 above it padded, the four spin and particle-hole
copies of it split by 1e-6, at 2.4 and 15.6 times the cost; at nkry =
300 unpadded and 128 both agree with it to the rounding of the
reference (5e-9), padded at 2.6 times the cost, with the lowest
continuum pole at 1.154 Delta against 1.055 Delta unpadded. The
arbitrary directions slow the Krylov convergence and break the spin
symmetry of the tangent space, so an int pad_bonds is for short chains.

Expanded bonds
--------------
expand_bonds=k is the controlled expansion. The Lanczos from b = P B|GS>
loses, at its start, the part of B|GS> outside the tangent space, and at
its first step the part of H b outside it. Both have a two-site part,
P^{2perp} B|GS> and P^{2perp} H b, which lives in the two-site discarded
space of a bond: outside the kept columns of A_l on the left and the kept
rows of B_{l+1} on the right. On every bond the two-site tensors of these
vectors, each normalized over the chain, are stacked side by side and on
top of each other and reshaped to (a d) x (d' c); their leading left
singular vectors become at most k new columns of A_l, their leading right
singular vectors at most k new rows of B_{l+1}, and B_l and A_{l+1} get
zero columns and zero rows, C_l and C_{l+1} zeros, so that A_l and B_l
keep the same shapes. The state, E0 and both gauge relations do not
change, and the tangent space contains the unexpanded one and every
product of a new direction with anything on the neighbouring site, so
the two-site directions that carry the dropped weight are in it. This is
the two-site expansion of CBE (Gleis, Li and von Delft, arXiv:2207.14712)
fed by B|GS> and H P B|GS> instead of H|GS>. MPSKit.jl's OptimalExpand
is the closest reference code: in a left-to-right sweep it projects the
two-site update on both null spaces, takes a truncated SVD and appends the
right singular vectors to AR, completing AL by a zero slice and a gauge
step; here both sides get their own singular vectors, so that A_l and B_l
keep the same shapes; the shrewd selection of CBE, a cost shortcut, is
not needed at these bond dimensions, the full two-site tensor costs one
two-site variance per feed. The bonds are expanded in one left-to-right
sweep, and the two-site tensor of bond l is taken with the bras already
expanded on bonds 0..l-1 (the kets are the unexpanded state and b), so a
direction added on one bond is seen by the two-site tensor of the next.
Singular values below EXPANSION_FLOOR = 1e-8 of the largest weight of a
bond (from a first pass in the unexpanded gauge) are not used, a feed
whose two-site norm is below EXPANSION_FLOOR of the norm of its vector is
dropped (on v3 the rounding of a saturated bond is about 1e-10 of it,
and a looser cut added arbitrary directions), and the
largest possible dimension, from the shapes alone, is checked against
MAX_PADDED_DIMENSION before any SVD. On a real gauge a complex feed is
split into its real and imaginary parts, so the recursion stays real. The
SVDs and the assembly are xp calls on the active backend
(concatenations, no in-place write); only the singular values come back
to the host. "hamiltonian" (P^{2perp} H|GS>, the CBE-DMRG direction) is a
third feed of TangentSpace.expand, off by default. No charge blocks are
used: the SVD can mix degenerate directions of different Sz.

Checked on d22 against ED CVM (tests/test_task_expansion.py, run
short_all): the sector state of the degenerate pair S = 1, Dz = -0.05 on
4 bath sites goes from an error of 1.6e-3 to 1.3e-11 ("python") and
1.7e-11 (v3) at every k from 1 to 16, two of its four correlators growing
from a tangent space of 562 to 658 ("python") and 621 (v3) and the other
two having nothing to add; pad_bonds=16 gives 2.4e-8 at 1791. At J = 0
the whole weight comes back from k = 1 (a third of it unexpanded), but
the poles are not those of ED (0.39 off against 0.27 unexpanded): the
flipped impurity is added on the first bond, and the bath electron that
the Lanczos then moves along the chain needs it on the next bonds too,
which b and H b of the unexpanded state do not reach. expand_rounds
repeats the expansion from the expanded state, where b already holds the
flipped impurity: with two rounds at k = 8 the J = 0 spectrum is ED to
3.1e-14 ("python", run diag3) at a tangent space of 515, against 1023
for pad_bonds="full", and a third round adds nothing. On v3 two rounds
at k >= 4 give 2.8e-12, and k = 2 needs three rounds on both backends
(run rounds). Each round costs one first pass and one sweep, and the cap
is checked per round. On a converged chain both feeds are below the
rounding cut and nothing moves. The two-site variance stays an error
bar: on the S = 1
pair the largest variance of a pole of weight above 1e-3 of the largest
falls with the error, from 4.2e-2 to 8.7e-5 ("python") and from 4.2e-2
to 9.7e-5 (v3) at k = 4 (run diag3).

On a long chain the expansion does not help. On kondo_chain(20, J = 0.3
A_Lambda, Delta = 1e-3, Lambda = 4) on v3 at maxm 128 (run long16 on d22,
the four runs interleaved in one process, E_ysr = 2.4864516231e-4 from the
sector solves), expand_bonds=16 adds 192 directions, the tangent space
grows from 298751 to about 391000, and the subgap pole is 1.81e-5 above
E_ysr at nkry = 100 against 1.08e-5 unexpanded, at 1.9 times the time
(244 s against 129 s). At nkry = 300 both reach E_ysr, 9.3e-11 expanded
and 3.7e-11 unexpanded, at 760 s against 518 s, and the lowest continuum
pole (weight above 1e-6 of the largest) moves from 1.055 Delta to 1.103
Delta. There the unexpanded tangent space already holds the subgap state,
and what nkry = 100 lacks is Krylov convergence, which a larger space
cannot give. The four spin and particle-hole copies of the subgap pole
stay within 1.5e-8 of each other (1.7e-14 at nkry = 300), so the SVD does
not break the spin symmetry here. So expand_bonds is for a state whose
tangent space is too small, not for a slow Krylov.

Rounds with Ritz feeds
----------------------
On a lattice chain the two feeds above run dry: once B|GS> and H b are
inside the space a round adds nothing, while the poles that carry the
curve are still not eigenstates (a spinon continuum needs a tangent space
that grows faster than the bonds of the state). expand_rounds="auto"
(expansion_rounds, docs/task_sketched_expansion_plan.md) runs a Lanczos
after every round and feeds the next one also with P^{2perp} H|alpha> of
the RITZ_FEEDS Ritz vectors whose lines reach highest on es, the two-site
part of their residuals: the step of a Davidson iteration, made on the
space and not on one vector. The rounds stop when the curve on es moves
by less than EXPAND_TOL of its peak, when a round adds nothing, at
EXPAND_MAX_ROUNDS, or before the space could pass MAX_PADDED_DIMENSION;
the last Lanczos is the result. Measured on d22 against exact curves
(J1-J2 chain, J2 = 0.3, the middle S^z, delta = 0.1, v3, nkry = 100,
expand_bonds = 16): on 24 sites plain TASK is 0.12, 8.9e-2 and 4.6e-2 of
the peak off at maxm 16, 32 and 64, two integer rounds 8.6e-2, 7.1e-2
and 3.3e-2, and the auto rounds 7.7e-3, 3.3e-3 and 5.8e-3 after 6, 6
and 4 rounds, at tangent spaces of 1.4e5 to 1.8e5, where cutoff = 0
needs maxm = 128 for 1.4e-2 at 1.8e5. On 12 sites at maxm = 8 the
integer rounds stop at 0.14 whatever their number, and the Ritz feeds
reach 8.4e-4, the error of the state itself. The change between the last
two rounds was 0.76 to 1.44 times the error of the round before, and the
returned curve is better than both. It does not see the error of the
ground state: on the interleaved Hubbard chain of 12 sites at maxm = 16
it is 2e-4 to 8e-3 while the curve stays 3e-2 to 6e-2 off, the error of
the exact spectrum of B on that state. On a device the padded kernels
(_Padded) are built again after every round (TangentSpace.repad).

So the rounds come with a guard on the state (state_guard). The exact
spectrum of B on the truncated state is read against its energy
E = <H>, above E0 by dE, and every line moves by about dE =
sigma^2/Delta, with sigma^2 = <H^2> - <H>^2 the energy variance of the
whole state and Delta the energy of the excitations mixed into it. Both
are extensive, so the guard is not normalized per site: from 12 to 16
sites at fixed maxm the variance and the error of the spectrum grew
together (16.4 and 15 times on Hubbard at maxm 32). The variance is
exact, by two layers of the MPO on the site arrays (state_variance); the
spread of the poles stands in for Delta, and the guard warns when
sigma^2/(delta * spread) is above STATE_TOL = 2e-2. Measured over 244
cells, J1-J2 and interleaved Hubbard chains (U = 2 and 8) of 12 and 16
sites, maxm 4 to 32 and delta 0.05 to 0.4 on both backends, the error
of the exact spectrum on the state was 0.1 to 0.7 times that ratio; no
such error above 1e-2 of the peak was silent (at 0.7 times the ratio one
of 1.4e-2 could be), and 19 of the 163 curves below 1e-2 warned. sigma^2/delta^2 needs 5e-2 for the same and then warns
on 44, since the error falls as 1/delta and not as 1/delta^2, and the
variance per site, at its best threshold, on 42.

When a round adds nothing, the change between rounds is 0 and certifies
nothing, and in a tangent space that holds the Hilbert space of a short
chain the variance of a pole is 0, so a Lanczos of nkry steps that had
not converged the curve was silent (12 sites of Hubbard at U = 8,
delta = 0.05, 1.2e-2 to 4.5e-2 off at nkry = 100). krylov_change compares
the curve of the first KRYLOV_FRACTION = 0.9 of the steps with that of
all of them, from the leading block of the tridiagonal matrix, and the
rounds warn naming nkry when it is above EXPAND_TOL; on those calls it
was 0.9 to 1.1 times the error.

Off-diagonal pairs
------------------
The paper treats A = B^dagger. For a general pair the weight of a pole is
<GS|A|alpha><alpha|B|GS> = conj(<alpha|a>) <alpha|b> with |a> = P A^dagger|GS>,
and <alpha|a> is evaluated by expanding |a> in the Krylov basis built from
|b>. That is one approximation more than the paper makes: the part of |a>
outside the Krylov space of |b> is dropped, which converges away with
nkry like any Krylov resolvent but is not controlled by the variance.

Everything here is dense arrays of the active pyitensor backend
(backend.xp(): NumPy, or JAX on a device) on (chi_left, d, chi_right) site
arrays and (w_left, d_out, d_in, w_right) MPO arrays; the ITensor objects
are only read at the entry point. The site and MPO arrays arrive on the
host (mpo_arrays, chain._mps_arrays_lpr, the v3 export) and real_if_exact
is the one place they are moved to the backend, so on JAX the environments,
the Krylov basis and every matvec stay on the device and only scalars and
the small Krylov-space matrices come back.

Only one array of the size of the Krylov basis, Q (one row per tangent
vector), is ever alive: H Q, the Ritz vectors U^T Q and O Q are never
formed, their overlaps with Q are accumulated column by column instead.
"""

import functools

import numpy as np

from . import backend


# ---------------------------------------------------------------- arrays

def mpo_arrays(H):
    """Every site tensor of the MPO `H` as a (w_left, d_out, d_in, w_right)
    array, d_out the primed (bra) leg and d_in the unprimed (ket) one, with
    length-1 axes at the open ends."""
    from .tensor import commonIndex
    n = H.length()
    out = []
    for i in range(1, n + 1):
        W = H.A(i)
        sout = next(ind for ind in W.inds if ind.hastags("Site") and ind.plev == 1)
        sin = next(ind for ind in W.inds if ind.hastags("Site") and ind.plev == 0)
        left = commonIndex(H.A(i - 1), W) if i > 1 else None
        right = commonIndex(W, H.A(i + 1)) if i < n else None
        order = [ind for ind in (left, sout, sin, right) if ind is not None]
        arr = np.asarray(W.transpose_to(order))
        if left is None:
            arr = arr.reshape((1,) + arr.shape)
        if right is None:
            arr = arr.reshape(arr.shape + (1,))
        out.append(np.ascontiguousarray(arr, dtype=complex))
    return out


def real_if_exact(arrays):
    """The arrays as float64 when every imaginary part is exactly zero,
    unchanged otherwise. A real Hamiltonian, a real ground state and a real
    operator then run the whole recursion in real arithmetic, about four
    times fewer flops per contraction; a complex start vector on real
    environments is still correct, numpy promotes it."""
    xp = backend.xp()
    arrays = [backend.to_host(a) for a in arrays]
    if all(not np.iscomplexobj(a) or not np.any(a.imag) for a in arrays):
        return [xp.asarray(np.ascontiguousarray(np.real(a), dtype=float))
                for a in arrays]
    return [xp.asarray(np.asarray(a, dtype=complex)) for a in arrays]


def real_up_to_phase(Ws, tol=1e-13):
    """(phase, real arrays) when the MPO arrays Ws are a global phase times
    a real MPO site by site, every site tensor a phase times a real tensor
    to tol of its largest entry; (1.0, Ws) unchanged otherwise.

    compress_mpo writes S_y = i times a real operator as complex site
    tensors with a phase on each (from its SVDs), so on a real basis every
    application of it promoted the real rows and ran in complex arithmetic.
    The product of the site phases is snapped to 1, -1, i or -i when it is
    one of them to rounding, so that i S_y comes out exactly real. The
    tensors are small (bond dimension 1 for a one-site operator) and are
    split on the host."""
    xp = backend.xp()
    host = [backend.to_host(W) for W in Ws]
    if all(not np.iscomplexobj(W) for W in host):
        return 1.0, list(Ws)
    phase, out = 1.0 + 0j, []
    for W in host:
        k = int(np.argmax(np.abs(W)))
        top = complex(W.flat[k])
        if top == 0.0:
            return 1.0, list(Ws)
        p = top / abs(top)
        R = W / p
        if float(np.max(np.abs(R.imag))) > tol * abs(top):
            return 1.0, list(Ws)
        phase *= p
        out.append(np.ascontiguousarray(R.real))
    for exact in (1.0, -1.0, 1j, -1j):
        if abs(phase - exact) < 1e-12:
            phase = exact
            break
    return phase, [xp.asarray(R) for R in out]


def real_mpo(Ws, tol=1e-12, cut=True, phased=False):
    """The MPO arrays of the same operator as Ws in a real gauge when that
    operator is real, None otherwise.

    The "python" AutoMPO writes S_y S_y with imaginary site tensors, and its
    compression mixes the channels, so the MPO of a real H is complex entry
    by entry. Bond by bond from the left, the left block M (written in the
    real basis of the bonds before) is replaced by a real orthonormal basis
    Q of the span of [Re M, Im M], and Q^T M is moved into the next tensor,
    which keeps the operator to tol. The span of a real operator's minimal
    left blocks is closed under conjugation, so Q has the bond dimension of
    M; a larger span (a complex operator, or a bond that is not minimal)
    returns None, and so does an imaginary part left on the last tensor,
    which the real bases above make the imaginary part of the operator.
    With cut=False a bond that is real already is kept as it is, and one
    whose span is smaller than its dimension at tol returns None too,
    rather than losing its weakest channels (a deep hopping of a Wilson
    chain), as chain._real_mpo does for the solve.
    phased=True takes an operator that is real up to a phase f and returns
    (f, arrays of the real operator).
    Done on the host: the tensors are those of an MPO."""
    xp = backend.xp()
    host = [np.asarray(backend.to_host(W)) for W in Ws]
    phase = 1.0
    if all(not np.iscomplexobj(W) or not np.any(W.imag) for W in host):
        out = [xp.asarray(np.ascontiguousarray(np.real(W))) for W in host]
        return (phase, out) if phased else out
    G = np.ones((1, 1))
    out = []
    for l, W in enumerate(host):
        X = np.tensordot(G, W, axes=(1, 0))
        a, d1, d2, b = X.shape
        if l == len(host) - 1:
            if phased and np.any(X.imag):
                top = X.flat[int(np.argmax(np.abs(X)))]
                phase = top / abs(top)
                X = X * np.conj(phase)
            if float(np.max(np.abs(X.imag))) > tol * float(np.max(np.abs(X))):
                return None
            out.append(np.ascontiguousarray(X.real))
            break
        M = X.reshape(a * d1 * d2, b)
        if not cut and not np.any(M.imag):  # real already: kept as it is
            out.append(np.ascontiguousarray(X.real))
            G = np.eye(b)
            continue
        U, S, _ = np.linalg.svd(np.concatenate([M.real, M.imag], axis=1),
                                full_matrices=False)
        r = max(1, int(np.sum(S > tol * S[0]))) if S[0] > 0 else 1
        if r > b or (r < b and not cut):
            return None
        Q = U[:, :r]
        G = Q.T @ M
        out.append(np.ascontiguousarray(Q.reshape(a, d1, d2, r)))
    out = [xp.asarray(W) for W in out]
    return (phase, out) if phased else out


def _exact_phase_form(M, phase, tol=1e-12):
    """M as phase times a real matrix with exact zeros, when phase is 1,
    -1, i or -i and M / phase is real to tol of its largest entry; M
    otherwise. On a real basis the matrix of i times a real operator is
    imaginary up to the rounding of its column, and conductance.py reads
    that form off exact zeros (_spin_triplet) to take its real route."""
    if phase not in (1.0, -1.0, 1j, -1j):
        return M
    R = M * np.conj(phase)  # exact for these four
    if float(np.max(np.abs(R.imag), initial=0.)) > tol * max(
            float(np.max(np.abs(R), initial=0.)), 1e-300):
        return M
    out = np.zeros(M.shape, dtype=complex)
    if phase in (1.0, -1.0):
        out.real = phase.real * R.real
    else:
        out.imag = phase.imag * R.real
    return out


# The largest tangent space pad_bonds may ask for. Measured on d22 (v3,
# 21-site BCS Wilson chain, nkry = 100): pad_bonds=256 gives 2621439 and a
# peak of about 1.9 GB in 2114 s; "full" there would be 4^21.
MAX_PADDED_DIMENSION = 4_000_000


def compress_mpo(Ws, tol=1e-13):
    """The same operator as the MPO arrays Ws with every bond at its exact
    rank: one SVD sweep from the right and one from the left, dropping the
    singular values below tol times the largest of their bond, which are
    the channels that carry nothing (rounding apart, the operator is
    unchanged).

    AutoMPO writes a one-site operator with bond dimension 2 (the channel
    "not placed yet" next to "placed"), and it comes out of here with bond
    dimension 1, so applying it to a tangent vector costs the contractions
    of a product operator and not half of those of H."""
    xp = backend.xp()
    Ws = list(Ws)
    L = len(Ws)

    def kept(S):
        top = float(S[0]) if S.shape[0] else 0.0
        return max(1, int(xp.sum(S > tol * top))) if top > 0.0 else 1

    for l in range(L - 1, 0, -1):
        wl, t, u, wr = Ws[l].shape
        U, S, Vh = xp.linalg.svd(Ws[l].reshape(wl, t * u * wr), full_matrices=False)
        k = kept(S)
        Ws[l] = Vh[:k].reshape(k, t, u, wr)
        Ws[l - 1] = xp.tensordot(Ws[l - 1], U[:, :k] * S[:k], axes=(3, 0))
    for l in range(L - 1):
        wl, t, u, wr = Ws[l].shape
        U, S, Vh = xp.linalg.svd(Ws[l].reshape(wl * t * u, wr), full_matrices=False)
        k = kept(S)
        Ws[l] = U[:, :k].reshape(wl, t, u, k)
        Ws[l + 1] = xp.tensordot(S[:k, None] * Vh[:k], Ws[l + 1], axes=(1, 0))
    return real_if_exact(Ws)


def check_pad_bonds(pad_bonds):
    """pad_bonds as given if it is None, "full" or a positive int; a
    ValueError otherwise."""
    if pad_bonds is None or (isinstance(pad_bonds, str) and pad_bonds == "full"):
        return pad_bonds
    if (isinstance(pad_bonds, bool) or not isinstance(pad_bonds, (int, np.integer))
            or pad_bonds < 1):
        raise ValueError("pad_bonds must be None, \"full\" or a positive "
                         "integer, got %r" % (pad_bonds,))
    return int(pad_bonds)


def structural_bounds(dims):
    """The largest useful dimension of every interior bond of an MPS with
    the physical dimensions `dims`: bond l (between sites l and l+1,
    counted from 0) has min(d_0...d_l, d_{l+1}...d_{L-1}). Python ints, so
    a long chain does not overflow."""
    out = []
    for l in range(len(dims) - 1):
        left, right = 1, 1
        for d in dims[:l + 1]:
            left *= int(d)
        for d in dims[l + 1:]:
            right *= int(d)
        out.append(min(left, right))
    return out


def pad_mps_bonds(Ms, pad_bonds):
    """The site arrays `Ms` (chi_left, d, chi_right) with every interior
    bond padded by zero slices on both of its tensors to
    max(chi_l, min(pad_bonds, b_l)), b_l the structural bound of the bond,
    or to max(chi_l, b_l) for pad_bonds="full". The state is unchanged. A
    bond already above b_l is left as it is (mixed_gauge's first two
    sweeps bring it down to b_l), and no bond is ever shrunk. pad_bonds
    None returns Ms itself.

    The padded tangent dimension, sum_l (chi'_{l-1} d_l - chi'_l) chi'_l
    with every bond clipped to its bound, is computed from the shapes
    first, and a ValueError is raised above MAX_PADDED_DIMENSION, since the
    Krylov basis holds nkry vectors of that length ("full" on a 21-site
    chain of d = 4 asks for 4^21).

    The padding is xp.pad on the arrays of the active backend, a new array
    per site and no in-place write; only the shapes are read on the host.
    This is unrelated to backend.set_pad_bonds, which freezes the bond
    shapes of a whole DMRG run for JAX."""
    pad_bonds = check_pad_bonds(pad_bonds)
    if pad_bonds is None:
        return Ms
    xp = backend.xp()
    L = len(Ms)
    dims = [int(M.shape[1]) for M in Ms]
    bounds = structural_bounds(dims)
    new = [1] + [max(int(Ms[l].shape[2]), b if pad_bonds == "full"
                     else min(pad_bonds, b))
                 for l, b in enumerate(bounds)] + [1]
    eff = [1] + [min(c, b) for c, b in zip(new[1:-1], bounds)] + [1]
    dim = sum((eff[l] * dims[l] - eff[l + 1]) * eff[l + 1] for l in range(L))
    if dim > MAX_PADDED_DIMENSION:
        raise ValueError(
            "pad_bonds=%r gives a tangent space of dimension %d, above the "
            "cap of %d (the Krylov basis holds nkry vectors of that length). "
            "Use a smaller integer pad_bonds, or a shorter chain."
            % (pad_bonds, dim, MAX_PADDED_DIMENSION))
    out = []
    for l, M in enumerate(Ms):
        pl, pr = new[l] - M.shape[0], new[l + 1] - M.shape[2]
        if l == 0:
            pl = 0
        if l == L - 1:
            pr = 0
        if pl > 0 or pr > 0:
            M = xp.pad(M, ((0, max(pl, 0)), (0, 0), (0, max(pr, 0))))
        out.append(M)
    return out


# The feeds of expand_bonds: P^{2perp} O|GS> and P^{2perp} H P O|GS>, what
# the Lanczos from P O|GS> loses at its start and at its first step.
EXPANSION_FEEDS = ("operator", "krylov")
# Bytes apply_many may hold for one stack of tangent vectors (the stacked
# environments and the largest intermediate, counted at the size of the
# type of the run, TangentSpace.batch_size).
BATCH_BYTES = 1 << 28
# apply_many contracts each ket once per site (_apply_many_fused): the sum
# LE T + Lc B meets W once and serves both the output and the next left
# environment, T RE + A Rc meets W once for the next right environment,
# and LE A W, which does not depend on the vectors, is kept per operator,
# with the environments laid out so that every product is a matmul on
# views (TangentSpace._fixed_left). False is the old route, one
# contraction chain per term (_apply_many_unfused), kept as the reference
# of the tests.
FUSED_APPLY = True
# On a device backend the stacked apply with its flattening, the gauge of
# a stack, the operands laid out per operator and the environments of an
# operator each run as one jitted kernel (_device_kernel), with full
# float32 products. The shapes of one tangent space never change, so a
# kernel compiles once per tangent space, operator and stack size: run
# eagerly, TASK compiled one small kernel per contraction, site and stack
# size, 1267 of them and 1632 s of a 1634 s run on a 10-orbital head at
# maxm 128 (RTX A2000, float32), against 35 s once JAX's cache held them
# all. False is the eager route, kept as the reference of the tests.
# NumPy never takes a kernel.
DEVICE_KERNELS = True
_KERNELS = {}
# On a device the kernels of a tangent space run on copies of A, B and C
# whose bonds above KERNEL_BOND_STEP are padded with zeros to a multiple
# of it, and the tangent vectors are scattered into that layout and
# gathered back (_Padded). A kernel compiles once per shape, and two
# twists of one cluster head have bonds that differ by a state at a few
# sites (127 against 128 at maxm 128): unpadded, every twist compiled its
# kernels again, 125 s of a 140 s TASK on the RTX A2000. Zero padding is
# exact, see _Padded. Not with padded bonds; an expanded space takes them
# after each round of its expansion (TangentSpace.repad), since the
# expansion works on the real shapes. 0 turns it off.
KERNEL_BOND_STEP = 16
# The padded environments kept per tangent space: those of H and of the
# last operators of operator().
PADDED_ENV_CACHE = 8


def _bucket(b):
    """The bond dimension b padded for the device kernels: b itself up to
    KERNEL_BOND_STEP, the next multiple of it above."""
    step = int(KERNEL_BOND_STEP)
    b = int(b)
    return b if b <= step else -(-b // step) * step


def _padded_kernels(pad_bonds, expand_bonds):
    """Whether a tangent space takes the padded kernels (_Padded) from its
    start; an expanded one takes them after its rounds (repad)."""
    return bool(DEVICE_KERNELS and KERNEL_BOND_STEP and backend.is_device()
                and pad_bonds is None and expand_bonds is None)


class _Padded:
    """The isometries A, B and the centres C of a tangent space with every
    bond padded by zeros to _bucket of its dimension, for the device
    kernels, and the place of every entry of a flat tangent vector in the
    padded layout.

    Zero padding is exact. A padded entry of A, B or C is zero, so a
    padded entry of an environment, of P O P T, of P O|GS> or of the gauge
    of T is zero whenever the padded entries of T are, and a real entry
    only ever meets a padded one in a product with a zero. Only the order
    of some sums can change, and the real entries are read back.
    The inputs are host arrays."""

    def __init__(self, As, Bs, Cs):
        xp = backend.xp()
        self.shapes = [tuple(a.shape) for a in As]
        self.bonds = [self.shapes[0][0]] + [s[2] for s in self.shapes]
        p = [_bucket(b) for b in self.bonds]
        self.padded = [(p[l], s[1], p[l + 1])
                       for l, s in enumerate(self.shapes)]
        self.trivial = p == self.bonds

        def pad(X):
            return [xp.asarray(np.pad(np.asarray(x),
                                      [(0, q - n) for n, q in zip(x.shape, ps)]))
                    for x, ps in zip(X, self.padded)]
        self.As, self.Bs, self.Cs = pad(As), pad(Bs), pad(Cs)
        idx, k = [], 0
        for s, ps in zip(self.shapes, self.padded):
            n = ps[0] * ps[1] * ps[2]
            idx.append(k + np.arange(n).reshape(ps)[:s[0], :, :s[2]].ravel())
            k += n
        self.size = k
        self.idx = xp.asarray(np.concatenate(idx))

    def rows_in(self, V):
        """An (n, N) stack of flat tangent vectors in the padded layout."""
        if self.trivial:
            return V
        Z = backend.xp().zeros((V.shape[0], self.size), dtype=V.dtype)
        return backend.setblock(Z, (slice(None), self.idx), V)

    def rows_out(self, Y):
        """The real entries of an (n, N_padded) stack."""
        return Y if self.trivial else Y[:, self.idx]

    def pad(self, X):
        """A tangent vector (a list of T_l) in the padded shapes."""
        if self.trivial:
            return list(X)
        xp = backend.xp()
        return [xp.pad(x, ((0, ps[0] - x.shape[0]), (0, 0),
                           (0, ps[2] - x.shape[2])))
                for x, ps in zip(X, self.padded)]

    def cut(self, X):
        """The real entries of a padded tangent vector."""
        if self.trivial:
            return list(X)
        return [x[:s[0], :, :s[2]] for x, s in zip(X, self.shapes)]

    def cut_envs(self, E):
        """The real entries of padded environments E[l], l = 0..L."""
        if self.trivial:
            return list(E)
        return [e[:b, :, :b] for e, b in zip(E, self.bonds)]


def _device_kernel(fn):
    """fn under jax.jit on a device backend when DEVICE_KERNELS is on,
    with every product at full precision (an eager float32 product takes
    TF32 on an Ampere or newer card, with an error of 3e-4); fn itself
    otherwise. fn takes and returns arrays and lists of arrays only. The
    kernels compile without XLA's autotuner, as the KPM kernels do
    (kpmdevice._COMPILER_OPTIONS): it times many variants of every
    product, and a kernel of TASK holds tens of products of distinct
    shapes."""
    if not (DEVICE_KERNELS and backend.is_device()):
        return fn
    kernel = _KERNELS.get(fn)
    if kernel is None:
        import jax
        from .kpmdevice import _compiler_options
        options = _compiler_options()

        @functools.wraps(fn)
        def full_precision(*args):
            with jax.default_matmul_precision("highest"):
                return fn(*args)
        kernel = _KERNELS[fn] = (
            jax.jit(full_precision, compiler_options=options) if options
            else jax.jit(full_precision))
    return kernel


# ---------------------------------------------------------------- single precision
#
# TangentSpace(precision="single") runs the stacked applications on a
# device in single precision: the products of apply_many_flat and
# apply_h_many_flat, which are the whole cost of a Krylov run on a card
# with slow float64 (an RTX A2000 runs float64 at 1/64 of float32). The
# gauge, the environments and the operands laid out per operator are
# built in double and cast once (_fixed_left); built in single, the curve
# of a cluster head was 1.2e-5 of its peak off NumPy, cast 9e-7. The
# vectors are cast inside the kernel and the image comes back in double,
# where E0 is subtracted. Everything else stays in double: the starts,
# e0, the Krylov store and its two Gram-Schmidt passes, the gauge of a
# stack, the projected matrix and its eigh. So the basis stays orthonormal
# to double rounding (3e-15), and what single precision changes is the
# projected matrix, by an error of about eps32 times the energies inside
# the contraction (|E0| and the block energies), whatever the energy of
# the vector: far_band_rms measures it. NumPy, the eager route and
# precision="double" (the default) never take it.
PRECISIONS = ("double", "single")


def check_precision(precision):
    """precision as given if it is "double" or "single"; a ValueError
    otherwise."""
    if precision not in PRECISIONS:
        raise ValueError("precision must be \"double\" or \"single\", got %r"
                         % (precision,))
    return precision


def _single_type(dtype):
    """float32 for a real type, complex64 for a complex one."""
    if np.issubdtype(np.dtype(dtype), np.complexfloating):
        return np.complex64
    return np.float32


def _to_single(X):
    """Every array of the nested lists and tuples X in single precision,
    None left as it is (one kernel on a device, _fixed_left)."""
    if X is None:
        return None
    if isinstance(X, (list, tuple)):
        return type(X)(_to_single(x) for x in X)
    return X.astype(_single_type(X.dtype))


def _fused_apply_rows_single(As, Bs, Ws, fixed, V):
    """_fused_apply_rows with the products in single precision: As, Bs,
    Ws and the stack V come in double and are cast here, fixed is already
    single (_fixed_left), and the image goes back to the double type of
    the inputs."""
    xp = backend.xp()
    wide = xp.result_type(V.dtype, As[0].dtype, *[W.dtype for W in Ws])
    As, Bs, Ws, V = _to_single(list(As)), _to_single(list(Bs)), \
        _to_single(list(Ws)), _to_single(V)
    return _fused_apply_rows(As, Bs, Ws, fixed, V).astype(wide)


def _fused_apply_h_rows_single(As, Bs, Ws, fixed, V, e0):
    """P (H - E0) P on a stack V in double, with P H P from the single
    products of _fused_apply_rows_single and E0 subtracted in double."""
    return _fused_apply_rows_single(As, Bs, Ws, fixed, V) - e0 * V


def far_band_rms(Hq, bounds):
    """The rms entry of the far band of a projected matrix Hq of
    block_krylov, with bounds the basis count at the end of every block
    (its bounds= list): the entries Hq[i, j] with q_i at least two blocks
    before q_j; None with fewer than three blocks.

    For an exact Hermitian application they are zero up to the breakdown
    cut, since P(H-E0)P|q_i> lies in the span of the blocks up to the one
    after q_i. With an image P(H-E0)P|q_j> + e_j that carries an error e_j,
    the entry is <q_i|e_j> - conj(<q_j|e_i>): the antisymmetric part of the
    error matrix F[i, j] = <q_i|e_j> of the projected matrix, which the
    symmetrization of Hq keeps. So the far band measures the size of the
    entries of F on the run's own basis, at no cost: 9e-17 with double
    products and 2.1e-8 with single ones on a 4-orbital cluster head at
    maxm 48 (|E0| = 3.5), where the rms entry of F is 1.8e-8. A first-order
    shift of a pole is u^dag F u, of the size of that entry for an F
    without structure."""
    Hq = np.asarray(Hq)
    n = Hq.shape[0]
    blk = np.full(n, len(bounds), dtype=int)
    prev = 0
    for k, end in enumerate(bounds):
        blk[prev:min(int(end), n)] = k
        prev = int(end)
    far = blk[:, None] <= blk[None, :] - 2
    if not far.any():
        return None
    return float(np.sqrt(np.mean(np.abs(Hq[far]) ** 2)))


# block_krylov projects a whole block against the basis it already holds
# with one matrix product per pass (backend.project_rows_many), then the
# candidates of the block against each other. False is the old route,
# every candidate against the whole basis one by one, kept as the
# reference of the tests.
BLOCK_ORTHOGONALIZATION = True
# Inside a block, a candidate whose norm falls below this fraction of
# itself when the earlier candidates of the block are projected out is
# projected against the whole basis again, twice: the rounding of that
# step leaves a component along the old basis of about eps times the norm
# before it, which the cancellation would blow up.
INTRA_BLOCK_REDO = 0.5

# Singular values of the stacked feeds below this fraction of the largest
# one over all bonds are not used: a bond whose discarded weight is
# rounding gets no direction.
EXPANSION_FLOOR = 1e-8


def check_expand_bonds(expand_bonds):
    """expand_bonds as given if it is None or a positive int; a ValueError
    otherwise."""
    if expand_bonds is None:
        return None
    if (isinstance(expand_bonds, bool)
            or not isinstance(expand_bonds, (int, np.integer))
            or expand_bonds < 1):
        raise ValueError("expand_bonds must be None or a positive integer, "
                         "got %r" % (expand_bonds,))
    return int(expand_bonds)


def auto_rounds(expand_rounds):
    """Whether expand_rounds asks for the rounds with Ritz feeds."""
    return isinstance(expand_rounds, str) and expand_rounds == "auto"


def check_rounds_without_curve(expand_rounds, where):
    """A ValueError for expand_rounds="auto" in a route that has no curve
    to stop on (a spectrum, the poles of several correlators)."""
    if auto_rounds(expand_rounds):
        raise ValueError("%s: expand_rounds=\"auto\" stops on the change of "
                         "the curve of one correlator, which this route does "
                         "not have; pass an integer expand_rounds" % where)


def check_expansion_keywords(pad_bonds, expand_bonds, expand_rounds=1):
    """The keywords validated; a ValueError when pad_bonds and expand_bonds
    are both given, since padding and the expansion together are not
    tested, and for expand_rounds other than a positive int or "auto", or
    above 1 (or "auto") without expand_bonds."""
    pad_bonds = check_pad_bonds(pad_bonds)
    expand_bonds = check_expand_bonds(expand_bonds)
    if auto_rounds(expand_rounds):
        if expand_bonds is None:
            raise ValueError("expand_rounds=\"auto\" needs expand_bonds")
    elif (isinstance(expand_rounds, bool)
            or not isinstance(expand_rounds, (int, np.integer))
            or expand_rounds < 1):
        raise ValueError("expand_rounds must be a positive integer or "
                         "\"auto\", got %r" % (expand_rounds,))
    elif expand_rounds > 1 and expand_bonds is None:
        raise ValueError("expand_rounds=%d needs expand_bonds" % expand_rounds)
    if pad_bonds is not None and expand_bonds is not None:
        raise ValueError("pad_bonds and expand_bonds cannot be used "
                         "together; pass one of them")
    return pad_bonds, expand_bonds


def expansion_bounds(shapes, k):
    """The most directions expand_bonds=k can add to every interior bond of
    a mixed-gauge MPS whose isometries have the (a, d, b) shapes `shapes`,
    in the left-to-right sweep of TangentSpace.expand: min(k, (a_l +
    k_{l-1}) d_l - b_l, d_{l+1} c_{l+1} - b_l), the dimensions of the two
    discarded spaces of the bond once bond l-1 has grown by k_{l-1}."""
    out, prev = [], 0
    for l in range(len(shapes) - 1):
        a, d, b = shapes[l]
        _, d2, c = shapes[l + 1]
        prev = max(0, min(int(k), (a + prev) * d - b, d2 * c - b))
        out.append(prev)
    return out


def expanded_dimension(shapes, ks):
    """The tangent dimension sum_l (a'_l d_l - b'_l) b'_l once bond l has
    grown by ks[l], from the shapes alone (Python ints)."""
    L = len(shapes)
    add = [0] + list(ks) + [0]
    tot = 0
    for l, (a, d, b) in enumerate(shapes):
        a2, b2 = int(a) + add[l], int(b) + add[l + 1]
        tot += (a2 * int(d) - b2) * b2
    return tot


def mixed_gauge(Ms, pad_bonds=None):
    """Left isometries A_l, right isometries B_l and site-centre tensors
    C_l of the normalized MPS given by the arrays `Ms`, with A_l and B_l of
    the same shape, so that

        |GS> = A_1 ... A_{l-1} C_l B_{l+1} ... B_L   for every l.

    A left QR sweep then a right LQ sweep bring every bond to at most d
    times its neighbours, after which a second left QR sweep from the
    right-canonical form gives A_l of exactly the B_l bond dimensions (a
    rank-deficient bond keeps its dimension; the A_l there is completed
    arbitrarily by the QR, which leaves both gauge relations intact).

    pad_bonds (None, an int or "full", see pad_mps_bonds and the module
    docstring) pads the bonds with zero slices first; the completion above
    then fills them, and the tangent space grows without |GS> changing."""
    xp = backend.xp()
    Ms = list(real_if_exact(Ms))
    if pad_bonds is not None:
        Ms = pad_mps_bonds(Ms, pad_bonds)
    # the two sweeps run as kernels on a device, with the norm checked on
    # the host between them
    rest, X = _device_kernel(_gauge_right_sweeps)(Ms)
    nrm = float(xp.linalg.norm(X))
    if nrm == 0.0:
        raise ValueError("TaSK: the ground state has zero norm")
    # the first site carries the norm; a (1,d,D1) unit vector
    Bs = [X / nrm] + list(rest)
    As, Cs = _device_kernel(_gauge_left_sweep)(Bs)
    Bs[0] = Bs[0] / xp.linalg.norm(Bs[0])
    return As, Bs, Cs


def _gauge_right_sweeps(Ms):
    """The first two sweeps of mixed_gauge: a left QR sweep that only
    shrinks structurally oversized bonds, then a right LQ sweep. Returns
    the right isometries B_2..B_L and the first-site tensor, which still
    carries the norm."""
    xp = backend.xp()
    Ms = list(Ms)
    L = len(Ms)
    for l in range(L - 1):
        a, d, b = Ms[l].shape
        Q, R = xp.linalg.qr(Ms[l].reshape(a * d, b))
        Ms[l] = Q.reshape(a, d, Q.shape[1])
        Ms[l + 1] = xp.tensordot(R, Ms[l + 1], axes=(1, 0))
    Bs = [None] * L
    X = Ms[L - 1]
    for l in range(L - 1, 0, -1):
        a, d, b = X.shape
        Q, R = xp.linalg.qr(X.reshape(a, d * b).T)  # X = R^T Q^T
        Bs[l] = Q.T.reshape(Q.shape[1], d, b)
        X = xp.tensordot(Ms[l - 1], R.T, axes=(2, 0))
    return Bs[1:], X


def _gauge_left_sweep(Bs):
    """The last sweep of mixed_gauge: a left QR sweep from the
    right-canonical form Bs, giving the left isometries A and the
    site-centre tensors C."""
    xp = backend.xp()
    L = len(Bs)
    As, Cs = [None] * L, [None] * L
    X = Bs[0]
    for l in range(L):
        Cs[l] = X
        if l == L - 1:
            As[l] = X  # a (D,d,1) unit vector, left-normalized
            break
        a, d, b = X.shape
        Q, R = xp.linalg.qr(X.reshape(a * d, b))
        As[l] = Q.reshape(a, d, b)
        X = xp.tensordot(R, Bs[l + 1], axes=(1, 0))
    return As, Cs


# ---------------------------------------------------------------- contractions
#
# Written as tensordot chains, not np.einsum: einsum runs complex
# contractions like these through its own loops rather than BLAS, measured
# 0.04 s per pairwise step at D=64, which made one Lanczos step on a
# 12-site chain take 18 s.

def _ext_left(E, bra, W, ket):
    """Left environment E[a,w,b] (bra, MPO, ket bond) grown by one site."""
    xp = backend.xp()
    X = xp.tensordot(E, ket, axes=(2, 0))  # a w s z
    X = xp.tensordot(X, W, axes=([1, 2], [0, 2]))  # a z t y
    X = xp.tensordot(bra.conj(), X, axes=([0, 1], [0, 2]))  # x z y
    return X.transpose(0, 2, 1)


def _ext_right(E, bra, W, ket):
    """Right environment E[x,y,z] (bra, MPO, ket bond) grown by one site."""
    xp = backend.xp()
    X = xp.tensordot(ket, E, axes=(2, 2))  # b s x y
    X = xp.tensordot(X, W, axes=([1, 3], [2, 3]))  # b x w t
    X = xp.tensordot(bra.conj(), X, axes=([1, 2], [3, 1]))  # a b w
    return X.transpose(0, 2, 1)


def _open1(Le, W, K, Re):
    """The site-l bra tensor of <left env| W |ket K> |right env>."""
    xp = backend.xp()
    X = xp.tensordot(Le, K, axes=(2, 0))  # a w s z
    X = xp.tensordot(X, W, axes=([1, 2], [0, 2]))  # a z t y
    return xp.tensordot(X, Re, axes=([1, 3], [2, 1]))  # a t x


def _open2(Le, W1, W2, K2, Re):
    """Two-site version of _open1 on the bond (l, l+1), K2[b,s,v,c]."""
    xp = backend.xp()
    X = xp.tensordot(Le, K2, axes=(2, 0))  # a w s v c
    X = xp.tensordot(X, W1, axes=([1, 2], [0, 2]))  # a v c t y
    X = xp.tensordot(X, W2, axes=([1, 4], [2, 0]))  # a c t u q
    return xp.tensordot(X, Re, axes=([1, 4], [2, 1]))  # a t u x


# The same contractions for a stack of tangent vectors, with one leading
# batch axis on the tensor that carries the vector (the ket K, or an
# environment that already holds it) and on the result. One tensordot then
# does the work of one per vector: at bond dimensions of a few tens the
# time of the unbatched calls was the call overhead, not the algebra
# (700 000 tensordot calls for the 1212 applications of a 24-site Kondo
# spectrum at D=40).

def _ext_left_k(E, bra, W, K):
    """_ext_left with a batched ket K[n,b,s,z]; returns [n,x,y,z]."""
    xp = backend.xp()
    X = xp.tensordot(E, K, axes=(2, 1))  # a w n s z
    X = xp.tensordot(X, W, axes=([1, 3], [0, 2]))  # a n z t y
    X = xp.tensordot(bra.conj(), X, axes=([0, 1], [0, 3]))  # x n z y
    return X.transpose(1, 0, 3, 2)


def _ext_left_e(E, bra, W, ket):
    """_ext_left with a batched environment E[n,a,w,b]."""
    xp = backend.xp()
    X = xp.tensordot(E, ket, axes=(3, 0))  # n a w s z
    X = xp.tensordot(X, W, axes=([2, 3], [0, 2]))  # n a z t y
    X = xp.tensordot(bra.conj(), X, axes=([0, 1], [1, 3]))  # x n z y
    return X.transpose(1, 0, 3, 2)


def _ext_right_k(E, bra, W, K):
    """_ext_right with a batched ket K[n,b,s,z]; returns [n,a,w,b]."""
    xp = backend.xp()
    X = xp.tensordot(K, E, axes=(3, 2))  # n b s x y
    X = xp.tensordot(X, W, axes=([2, 4], [2, 3]))  # n b x w t
    X = xp.tensordot(bra.conj(), X, axes=([1, 2], [4, 2]))  # a n b w
    return X.transpose(1, 0, 3, 2)


def _ext_right_e(E, bra, W, ket):
    """_ext_right with a batched environment E[n,x,y,z]."""
    xp = backend.xp()
    X = xp.tensordot(ket, E, axes=(2, 3))  # b s n x y
    X = xp.tensordot(X, W, axes=([1, 4], [2, 3]))  # b n x w t
    X = xp.tensordot(bra.conj(), X, axes=([1, 2], [4, 2]))  # a b n w
    return X.transpose(2, 0, 3, 1)


def _open1_k(Le, W, K, Re):
    """_open1 with a batched ket K[n,b,s,z]; returns [n,a,t,x]."""
    xp = backend.xp()
    X = xp.tensordot(Le, K, axes=(2, 1))  # a w n s z
    X = xp.tensordot(X, W, axes=([1, 3], [0, 2]))  # a n z t y
    X = xp.tensordot(X, Re, axes=([2, 4], [2, 1]))  # a n t x
    return X.transpose(1, 0, 2, 3)


def _open1_l(Le, W, K, Re):
    """_open1 with a batched left environment Le[n,a,w,b]."""
    xp = backend.xp()
    X = xp.tensordot(Le, K, axes=(3, 0))  # n a w s z
    X = xp.tensordot(X, W, axes=([2, 3], [0, 2]))  # n a z t y
    return xp.tensordot(X, Re, axes=([2, 4], [2, 1]))  # n a t x


def _open1_r(Le, W, K, Re):
    """_open1 with a batched right environment Re[n,x,y,z]."""
    xp = backend.xp()
    X = xp.tensordot(Le, K, axes=(2, 0))  # a w s z
    X = xp.tensordot(X, W, axes=([1, 2], [0, 2]))  # a z t y
    X = xp.tensordot(X, Re, axes=([1, 3], [3, 2]))  # a t n x
    return X.transpose(2, 0, 1, 3)


def _add_into(X, Y):
    """X + Y, written into X on NumPy when X already has the type of the
    sum (X is a fresh product the caller owns); a new array otherwise, and
    always on a device backend, whose arrays are immutable."""
    if backend.is_device() or np.result_type(X.dtype, Y.dtype) != X.dtype:
        return X + Y
    X += Y
    return X


def _proj_left_many(X, A):
    """_proj_left on a stack X[n,a,d,b]."""
    xp = backend.xp()
    c = xp.tensordot(X, A.conj(), axes=([1, 2], [0, 1]))  # n b' b
    return X - xp.tensordot(c, A, axes=(2, 2)).transpose(0, 2, 3, 1)


def _proj_left(X, A):
    """Remove from X its component in the kept space of the left isometry
    A, on X's first two legs."""
    xp = backend.xp()
    c = xp.tensordot(A.conj(), X, axes=([0, 1], [0, 1]))
    return X - xp.tensordot(A, c, axes=(2, 0))


def _proj_right(X, B):
    """Remove from X its component in the kept space of the right isometry
    B, on X's last two legs."""
    xp = backend.xp()
    c = xp.tensordot(X, B.conj(), axes=([-2, -1], [1, 2]))
    return X - xp.tensordot(c, B, axes=(-1, 0))


def _pair(T1, T2):
    return backend.xp().tensordot(T1, T2, axes=(2, 0))


def _ones_for(As, Ws):
    """The (1, 1, 1) start of an environment chain, in the type of the
    arrays: a float64 start promotes a chain in single precision to double,
    which a consumer card runs at 1/64 of the speed."""
    xp = backend.xp()
    return xp.ones((1, 1, 1), dtype=xp.result_type(As[0], Ws[0]))


def _left_envs_chain(As, Ws):
    L = len(As)
    out = [_ones_for(As, Ws)]
    for l in range(L):
        out.append(_ext_left(out[-1], As[l], Ws[l], As[l]))
    return out  # out[l] holds sites 0..l-1


def _right_envs_chain(Bs, Ws):
    L = len(Bs)
    out = [None] * (L + 1)
    out[L] = _ones_for(Bs, Ws)
    for l in range(L - 1, -1, -1):
        out[l] = _ext_right(out[l + 1], Bs[l], Ws[l], Bs[l])
    return out  # out[l] holds sites l..L-1


def _left_envs(As, Ws):
    """The left environments of the MPO arrays Ws between the left
    isometries As, out[l] holding sites 0..l-1 (one kernel on a device)."""
    return _device_kernel(_left_envs_chain)(list(As), list(Ws))


def _right_envs(Bs, Ws):
    """The right environments of Ws between the right isometries Bs,
    out[l] holding sites l..L-1 (one kernel on a device)."""
    return _device_kernel(_right_envs_chain)(list(Bs), list(Ws))


def _flat_rows(X):
    """A stack of tangent vectors as an (n, N) array, one row each."""
    n = X[0].shape[0]
    return backend.xp().concatenate([x.reshape(n, -1) for x in X], axis=1)


def _unflat_rows(As, V):
    """The rows of an (n, N) array as a stack of tangent vectors shaped
    like the isometries As, each T_l with a leading batch axis."""
    out, k = [], 0
    for a in As:
        out.append(V[:, k:k + a.size].reshape((V.shape[0],) + a.shape))
        k += a.size
    return out


def _gauge_list(As, X):
    """TangentSpace.gauge on the tangent vector X (a list of T_l)."""
    return [_proj_left(x, a) for x, a in zip(X, As)]


def _project_operator(As, Bs, Cs, Wo):
    """TangentSpace.project_operator for the MPO arrays Wo."""
    LO = _left_envs_chain(As, Wo)
    RO = _right_envs_chain(Bs, Wo)
    return _gauge_list(As, [_open1(LO[l], Wo[l], Cs[l], RO[l + 1])
                            for l in range(len(As))])


def _gauge_rows(As, V):
    """TangentSpace.gauge_many on the flat stack V."""
    return _flat_rows([_proj_left_many(x, a)
                       for x, a in zip(_unflat_rows(As, V), As)])


def _fixed_operands(LE, RE1, As, Ws):
    """The operands of _fused_apply that do not depend on the vectors
    (TangentSpace._fixed_left), from the left environments LE[l] of sites
    0..l-1, l < L, and the right ones RE1[l] = RE[l+1]."""
    xp = backend.xp()
    layout = getattr(xp, "ascontiguousarray", xp.asarray)  # JAX has none
    L = len(As)
    RE = [None] + list(RE1)
    LEc = [layout(E).reshape(E.shape[0] * E.shape[1], E.shape[2])
           for E in LE[:L]]  # (bra mpo, ket)
    REo = [None] + [layout(R.transpose(1, 2, 0)).reshape(
        R.shape[1] * R.shape[2], R.shape[0]) for R in RE[1:]]  # (mpo ket, bra)
    REk = [None, None] + [layout(R.transpose(2, 1, 0)).reshape(
        R.shape[2], R.shape[1] * R.shape[0]) for R in RE[2:]]  # (ket, mpo bra)
    FX = []
    for l in range(L - 1):
        X = xp.tensordot(LE[l], As[l], axes=(2, 0))  # a w s z
        X = xp.tensordot(X, Ws[l], axes=([1, 2], [0, 2]))  # a z t y
        a, z, t, y = X.shape
        FX.append(layout(X.transpose(0, 2, 1, 3)).reshape(a * t, z * y))
    WL = [layout(W.transpose(1, 3, 0, 2)).reshape(
        W.shape[1] * W.shape[3], W.shape[0] * W.shape[2]) for W in Ws]  # (t wr, wl s)
    WR = [layout(W).reshape(W.shape[0] * W.shape[1],
                            W.shape[2] * W.shape[3]) for W in Ws]  # (wl t, s wr)
    return (LEc, REo, REk, FX, WL, WR)


def _complement(M):
    """Orthonormal columns that complete those of the isometry M. The QR is
    on the host, as those of mixed_gauge: a card compiles it for every new
    shape."""
    Q = np.linalg.qr(backend.to_host(M), mode="complete")[0]
    return backend.xp().asarray(Q[:, M.shape[1]:])


def _two_site_operands(As, Bs, Ws, fixed):
    """The operands of TangentSpace._two_site_reduced that do not depend on
    the vectors, for each bond (l, l+1): (NL, NR, fa, gb). NL are the
    columns (a t, kl) that complete A_l and NR the rows (kr, u x) that
    complete B_{l+1}; fa is NL^dag LE A_l W_l as (kl, z y) and gb is
    W_{l+1} B_{l+1} RE NR^dag as (y z, kr)."""
    _, _, REk, FX, _, WR = fixed
    out = []
    for l in range(len(As) - 1):
        a, s, b = As[l].shape
        NL = _complement(As[l].reshape(a * s, b))
        _, u, x = Bs[l + 1].shape
        NR = _complement(Bs[l + 1].reshape(b, u * x).conj().T).conj().T
        X = Bs[l + 1].reshape(b * u, x) @ REk[l + 2]  # z s, wr x'
        wl, t, _, wr = Ws[l + 1].shape
        X = WR[l + 1] @ X.reshape(b, u * wr, x)  # z, wl t, x'
        gb = X.reshape(b * wl, t * x) @ NR.conj().T
        out.append((NL, NR, NL.conj().T @ FX[l],
                    gb.reshape(b, wl, -1).transpose(1, 0, 2).reshape(
                        wl * b, gb.shape[1])))
    return out


def _fused_apply(As, Bs, Ws, fixed, T):
    """The body of TangentSpace._apply_many_fused, for the isometries As,
    Bs, the MPO arrays Ws, the operands of _fixed_operands and a stack T;
    a pure function of its arrays, so that a device runs it as one
    kernel."""
    L = len(As)
    xp = backend.xp()
    LEc, REo, REk, FX, WL, WR = fixed
    n = T[0].shape[0]
    Rc = [None] * (L + 1)
    for l in range(L - 1, 0, -1):
        a, s, b = As[l].shape
        wl, t, _, wr = Ws[l].shape
        X = xp.matmul(T[l].reshape(n, a * s, b), REk[l + 1])  # n, a s, wr b'
        if l < L - 1:
            X = _add_into(X, xp.matmul(As[l].reshape(a * s, b),
                                       Rc[l + 1].reshape(n, b, wr * b)))
        X = xp.matmul(WR[l], X.reshape(n * a, s * wr, b))  # n a, wl t, b'
        Rc[l] = xp.matmul(X.reshape(n * a * wl, t * b),
                          Bs[l].conj().reshape(a, s * b).T
                          ).reshape(n, a, wl, a)  # n, ket, mpo, bra
    out, Lc = [], None
    for l in range(L):
        a, s, b = As[l].shape
        wl, t, _, wr = Ws[l].shape
        X = xp.matmul(LEc[l], T[l].reshape(n, a, s * b))  # n, a wl, s b
        if l > 0:
            X = _add_into(X, xp.matmul(Lc.reshape(n, a * wl, a),
                                       Bs[l].reshape(a, s * b)))
        Z = xp.matmul(WL[l], X.reshape(n * a, wl * s, b))  # n a, t wr, b
        del X
        Z = Z.reshape(n, a * t, wr * b)
        y = xp.matmul(Z, REo[l + 1])  # n, a t, b
        if l < L - 1:
            y = _add_into(y, xp.matmul(FX[l],
                                       Rc[l + 1].reshape(n, b * wr, b)))
            Lc = xp.matmul(As[l].conj().reshape(a * s, b).T, Z)  # n, b, wr b
        del Z
        Rc[l + 1] = None
        A2 = As[l].reshape(a * s, b)
        y = y - xp.matmul(A2, xp.matmul(A2.conj().T, y))  # the gauge
        out.append(y.reshape(n, a, s, b))
    return out


def _row_weights(ys):
    """The squared norm of every row of the stacks ys together."""
    tot = 0.0
    for y in ys:
        tot = tot + (y.real**2 + y.imag**2 if np.iscomplexobj(y)
                     else y**2).sum(axis=(1, 2))
    return np.asarray(backend.to_host(tot))


def _fused_apply_rows(As, Bs, Ws, fixed, V):
    """_fused_apply on an (n, N) stack of flat vectors, flat out."""
    return _flat_rows(_fused_apply(As, Bs, Ws, fixed, _unflat_rows(As, V)))


def _fused_apply_h_rows(As, Bs, Ws, fixed, V, e0):
    """P (H - E0) P on an (n, N) stack of flat vectors, flat out, with the
    arithmetic of apply_h_many."""
    T = _unflat_rows(As, V)
    y = _fused_apply(As, Bs, Ws, fixed, T)
    return _flat_rows([a - e0 * t for a, t in zip(y, T)])


# ---------------------------------------------------------------- tangent space

class TangentSpace:
    """The one-site tangent space of a ground-state MPS, orthogonal to it,
    with the Hamiltonian H projected onto it. pad_bonds enlarges it by
    padding the bonds of the MPS first (mixed_gauge, pad_mps_bonds);
    expand_bonds by at most that many directions per bond taken from the
    two-site discarded space of the operators expand_ops (MPO arrays), see
    expand(). The two cannot be combined. precision="single" runs the
    stacked applications of a device kernel in single precision (see
    "single precision" above); on NumPy and with the eager route it is
    read as "double"."""

    def __init__(self, Ms, Ws, pad_bonds=None, expand_bonds=None,
                 expand_ops=(), expand_rounds=1, precision="double"):
        pad_bonds, expand_bonds = check_expansion_keywords(
            pad_bonds, expand_bonds, expand_rounds)
        self.precision = check_precision(precision)
        self.single = bool(precision == "single" and FUSED_APPLY
                           and DEVICE_KERNELS and backend.is_device())
        self._pad, self._penvs = None, []  # the padded kernels, _Padded
        if _padded_kernels(pad_bonds, expand_bonds):
            # the gauge sweeps on the host: QRs of (chi d, chi) matrices,
            # which on the card compile again for every new shape
            with backend.host():
                As, Bs, Cs = mixed_gauge([backend.to_host(M) for M in Ms])
            self._pad = _Padded(As, Bs, Cs)
            xp = backend.xp()
            self.As, self.Bs, self.Cs = ([xp.asarray(x) for x in X]
                                         for X in (As, Bs, Cs))
        else:
            self.As, self.Bs, self.Cs = mixed_gauge(Ms, pad_bonds=pad_bonds)
        self.Ws = Ws = real_if_exact(Ws)
        self.L = len(Ms)
        self._fixed = None  # the laid-out operands of one operator, apply_many
        self._fixed2 = None  # those of the two-site part, _two_site_fixed
        self.LH, self.RH = self._envs(Ws)
        self.e0 = float(backend.xp().vdot(
            self.Cs[0], _open1(self.LH[0], Ws[0], self.Cs[0], self.RH[1])).real)
        self.added = [0] * (self.L - 1)
        if expand_bonds is not None:
            # every round sweeps the chain again from the expanded gauge,
            # so b and H b see the directions the previous round added; it
            # stops early once a round adds nothing. "auto" is the first
            # round here; its rounds with Ritz feeds need the curve and
            # run in expansion_rounds
            rounds = 1 if auto_rounds(expand_rounds) else int(expand_rounds)
            for _ in range(rounds):
                add = self.expand(expand_bonds, list(expand_ops))
                self.added = [x + y for x, y in zip(self.added, add)]
                if sum(add) == 0:
                    break
            self.repad()

    def repad(self):
        """On a device, the padded kernels of the expanded arrays (_Padded),
        after expand() dropped them; nothing on NumPy or with
        DEVICE_KERNELS or KERNEL_BOND_STEP off. The arrays are in gauge,
        so the zero padding is exact (the rule of _Padded: nothing is
        padded before mixed_gauge). The environments of H are built first,
        since the first entry of _penvs is kept as those of H."""
        if not (DEVICE_KERNELS and KERNEL_BOND_STEP and backend.is_device()):
            return
        def host(X):
            return [np.asarray(backend.to_host(x)) for x in X]
        self._pad = _Padded(host(self.As), host(self.Bs), host(self.Cs))
        self._penvs, self._fixed, self._fixed2 = [], None, None
        self.LH, self.RH = self._envs(self.Ws)

    # vector-space operations on lists of T_l
    def dot(self, X, Y):
        xp = backend.xp()
        return sum(xp.vdot(x, y) for x, y in zip(X, Y))

    def norm(self, X):
        return float(np.sqrt(abs(self.dot(X, X))))

    def flat_size(self):
        return int(sum(a.size for a in self.As))

    def flat(self, X):
        """A tangent vector as one array; overlaps are then vdot."""
        return backend.xp().concatenate([x.ravel() for x in X])

    def unflat(self, v):
        out, k = [], 0
        for a in self.As:
            out.append(v[k:k + a.size].reshape(a.shape))
            k += a.size
        return out

    def gauge(self, X):
        P = self._pad
        if P is None:
            return _device_kernel(_gauge_list)(self.As, list(X))
        return P.cut(_device_kernel(_gauge_list)(P.As, P.pad(X)))

    def dimension(self):
        return int(sum((a.shape[0] * a.shape[1] - a.shape[2]) * a.shape[2]
                       for a in self.As))

    def expectation(self, op):
        """<GS|O|GS> for an operator from operator()."""
        Wo, LO, RO = op
        y = _open1(LO[0], Wo[0], self.Cs[0], RO[1])
        return complex(backend.xp().vdot(self.Cs[0], y))

    def project_operator(self, Wo):
        """P O|GS> for the MPO arrays Wo, as a tangent vector. Exact for a
        sum of one-site operators, the projection otherwise."""
        Wo = list(real_if_exact(Wo))
        P = self._pad
        if P is None:
            return _device_kernel(_project_operator)(
                self.As, self.Bs, self.Cs, Wo)
        return P.cut(_device_kernel(_project_operator)(P.As, P.Bs, P.Cs, Wo))

    def operator(self, Wo):
        """An MPO with its A-A and B-B environments, ready for apply()."""
        Wo = real_if_exact(Wo)
        return (Wo,) + self._envs(Wo)

    def _envs(self, Ws):
        """The left and right environments of the MPO arrays Ws between A
        and B. On the padded route they are built padded, kept for the
        kernels (_padded_op) and returned cut to the real shapes."""
        if self._pad is None:
            return _left_envs(self.As, Ws), _right_envs(self.Bs, Ws)
        LEp, REp = self._padded_envs_of(Ws)
        LE, RE = self._pad.cut_envs(LEp), self._pad.cut_envs(REp)
        self._remember((LE, RE, LEp, REp))
        return LE, RE

    def _padded_envs_of(self, Ws):
        P = self._pad
        return (_device_kernel(_left_envs_chain)(P.As, list(Ws)),
                _device_kernel(_right_envs_chain)(P.Bs, list(Ws)))

    def _remember(self, entry):
        """Keep padded environments, those of H (the first) always and
        the last PADDED_ENV_CACHE - 1 others."""
        rest = self._penvs[1:][-(PADDED_ENV_CACHE - 2):] if self._penvs else []
        self._penvs = self._penvs[:1] + rest + [entry]

    def _padded_op(self, op):
        """The padded environments of the operator op of operator(), found
        by the identity of its lists or built again from its MPO."""
        Ws, LE, RE = op
        for c in self._penvs:
            if c[0] is LE and c[1] is RE:
                return c[2], c[3]
        LEp, REp = self._padded_envs_of(Ws)
        self._remember((LE, RE, LEp, REp))
        return LEp, REp

    def _mixed_envs(self, T, op=None):
        """The environments of the operator `op` (default H) whose ket
        carries the tangent tensor of T to their left (resp. right), A_l
        before it and B_l after it."""
        Ws, LE, RE = op if op is not None else (self.Ws, self.LH, self.RH)
        L, As, Bs = self.L, self.As, self.Bs
        zero = backend.xp().zeros((1, 1, 1))
        Lc = [zero]
        for l in range(L):
            Lc.append(_ext_left(Lc[-1], As[l], Ws[l], Bs[l])
                      + _ext_left(LE[l], As[l], Ws[l], T[l])
                      if l > 0 else
                      _ext_left(LE[l], As[l], Ws[l], T[l]))
        Rc = [None] * (L + 1)
        Rc[L] = zero
        for l in range(L - 1, -1, -1):
            Rc[l] = (_ext_right(RE[l + 1], Bs[l], Ws[l], T[l])
                     + (_ext_right(Rc[l + 1], Bs[l], Ws[l], As[l])
                        if l < L - 1 else 0.0))
        return Lc, Rc

    def apply(self, op, T):
        """P O P acting on the tangent vector T, for an operator from
        operator(); the part of O|T> along |GS> is dropped."""
        Ws, LE, RE = op
        L, As, Bs = self.L, self.As, self.Bs
        Lc, Rc = self._mixed_envs(T, op)
        out = []
        for l in range(L):
            y = _open1(LE[l], Ws[l], T[l], RE[l + 1])
            if l > 0:
                y = y + _open1(Lc[l], Ws[l], Bs[l], RE[l + 1])
            if l < L - 1:
                y = y + _open1(LE[l], Ws[l], As[l], Rc[l + 1])
            out.append(y)
        return self.gauge(out)

    def flat_many(self, X):
        """A stack of tangent vectors as an (n, N) array, one row each."""
        return _flat_rows(X)

    def unflat_many(self, V):
        """The rows of an (n, N) array as a stack of tangent vectors, each
        T_l with a leading batch axis."""
        return _unflat_rows(self.As, V)

    def batch_size(self, op=None, dtype=None):
        """How many tangent vectors apply_many takes at once for the
        operator `op` (default H), so that the stacked right environments
        and the largest intermediate stay within BATCH_BYTES. The entries
        are counted at the size of the type the stack runs in: that of the
        isometries, of the operator and of `dtype` (the type of the
        vectors, when the caller knows it) together, 8 bytes for a real
        run and 16 for a complex one. The operands that _fixed_left lays
        out once per operator (copies of the environments, LE A W) do not
        grow with the stack and are not counted."""
        Ws = (op if op is not None else (self.Ws,))[0]
        kinds = [self.As[0].dtype] + [W.dtype for W in Ws]
        if dtype is not None:
            kinds.append(dtype)
        size = np.dtype(np.result_type(*kinds)).itemsize
        envs = sum(a.shape[2] ** 2 * W.shape[3] for a, W in zip(self.As, Ws))
        work = max(a.size * max(W.shape[0], W.shape[3]) for a, W in zip(self.As, Ws))
        return int(max(1, BATCH_BYTES // (size * (envs + 3 * work + 2 * self.flat_size()))))

    def gauge_many(self, V):
        """gauge() on every row of an (n, N) stack of flat tangent vectors,
        one contraction per site for the whole stack; returns the flat
        stack."""
        P = self._pad
        if P is None:
            return _device_kernel(_gauge_rows)(self.As, V)
        return P.rows_out(_device_kernel(_gauge_rows)(P.As, P.rows_in(V)))

    def apply_many(self, op, T):
        """apply() on a stack of tangent vectors, every T_l with a leading
        batch axis: P O P on each, as one contraction per site. The right
        environments are kept for the whole stack and the left ones are
        carried along the sweep, so the caller bounds the stack with
        batch_size()."""
        if FUSED_APPLY:
            return self._apply_many_fused(op, T)
        return self._apply_many_unfused(op, T)

    def _fixed_left(self, op):
        """The operands of _apply_many_fused that do not depend on the
        vectors, for the operator `op`, laid out once so that every
        product of the apply is a matrix product on views, with no
        transpose copy of a stacked operand:

        - LEc[l], the left environment LE[l] as a (bra mpo, ket) matrix;
        - REo[l], the right environment RE[l] as (mpo ket, bra), read by
          the output term, and REk[l] as (ket, mpo bra), read by the
          right environments;
        - FX[l], LE[l] A_l W_l as (a t, z y), for l < L-1, the open site
          of the term of apply() whose ket is A on the left of the open
          site and the vector on its right;
        - WL[l], W_l as (t wr, wl s), and WR[l], W_l as (wl t, s wr).

        The price is one more copy of the left environments and two of
        the right ones per operator (at chi 256, D 20 about 0.35 GB
        each), which batch_size does not count, since it bounds what
        grows with the stack. tensordot copied an operand whose contracted
        axes were not in the order it needs, at every site of every apply:
        five copies of the size of a stacked two-site tensor per site.
        They are kept for the last operator they were built for, held by
        reference (never by id(), which a freed list can pass on) together
        with the isometries; expand() drops them. On a single tangent
        space they are built in double and kept cast to single only."""
        Ws, LE, RE = op
        c = self._fixed
        if (c is not None and c[0] is LE and c[1] is Ws and c[2] is self.As
                and c[3] is RE):
            return c[4]
        if self._pad is None:
            fixed = _device_kernel(_fixed_operands)(
                list(LE[:self.L]), list(RE[1:]), self.As, list(Ws))
        else:
            LEp, REp = self._padded_op(op)
            fixed = _device_kernel(_fixed_operands)(
                list(LEp[:self.L]), list(REp[1:]), self._pad.As, list(Ws))
        if self.single:
            fixed = _device_kernel(_to_single)(fixed)
        self._fixed = (LE, Ws, self.As, RE, fixed)
        return self._fixed[4]

    def _apply_many_fused(self, op, T):
        """apply_many with every ket contracted once per site.

        The output at site l is <LE| W |T_l> |RE> + <Lc| W |B_l> |RE> +
        <LE| W |A_l> |Rc>, and the next left environment is <A_l| of
        LE T_l W + Lc B_l W. The first two terms and that environment
        share the sum X = LE T_l + Lc B_l: it meets W once, and the result
        Z is contracted once with RE for the output and once with A_l^dag
        for the environment. The third term is the fixed LE A_l W
        (_fixed_left) contracted with Rc. The right environments are built
        the same way from T_l RE + A_l Rc. Per site this is ten
        contractions with the stack against eighteen for the unfused
        route, and two with W, the largest, against six. Only the order of
        the sums changes, so it is apply_many to rounding.

        Every product is a matmul on views: Rc is kept as (n, ket, mpo,
        bra), Lc as (n, bra, mpo, ket), the left sum X as (n, bra mpo, s
        ket'), Z as (n, bra t, mpo' ket') and the right sum as (n, ket s,
        mpo' bra'), each the layout the next product reads, with the
        operands that do not depend on the vectors laid out once per
        operator (_fixed_left). The sums are in place on NumPy (_add_into).
        Measured against the tensordot form it replaces: equal to 1e-15,
        and 1.15x to 1.23x faster at chi 256, D 12 and 24, stacks of one
        and two vectors (BLAS on one thread)."""
        if self._pad is not None or self.single:  # padded or single operands
            return self.unflat_many(
                self.apply_many_flat(op, self.flat_many(T)))
        return _device_kernel(_fused_apply)(
            self.As, self.Bs, list(op[0]), self._fixed_left(op), list(T))

    def apply_many_flat(self, op, V):
        """flat_many(apply_many(op, unflat_many(V))) on an (n, N) stack of
        flat tangent vectors, one kernel on a device, with its products in
        single precision on a single tangent space."""
        if not (FUSED_APPLY and DEVICE_KERNELS and backend.is_device()):
            return self.flat_many(self.apply_many(op, self.unflat_many(V)))
        kernel = _device_kernel(_fused_apply_rows_single if self.single
                                else _fused_apply_rows)
        P = self._pad
        if P is None:
            return kernel(self.As, self.Bs, list(op[0]),
                          self._fixed_left(op), V)
        return P.rows_out(kernel(P.As, P.Bs, list(op[0]),
                                 self._fixed_left(op), P.rows_in(V)))

    def apply_h_many_flat(self, V):
        """flat_many(apply_h_many(unflat_many(V))), one kernel on a
        device, with the products of P H P in single precision on a single
        tangent space and E0 subtracted in double."""
        if not (FUSED_APPLY and DEVICE_KERNELS and backend.is_device()):
            return self.flat_many(self.apply_h_many(self.unflat_many(V)))
        op = (self.Ws, self.LH, self.RH)
        kernel = _device_kernel(_fused_apply_h_rows_single if self.single
                                else _fused_apply_h_rows)
        P = self._pad
        if P is None:
            return kernel(self.As, self.Bs, list(self.Ws),
                          self._fixed_left(op), V, self.e0)
        return P.rows_out(kernel(P.As, P.Bs, list(self.Ws),
                                 self._fixed_left(op), P.rows_in(V),
                                 self.e0))

    def _apply_many_unfused(self, op, T):
        """apply_many as one contraction chain per term (the route before
        FUSED_APPLY), the reference of _apply_many_fused."""
        Ws, LE, RE = op
        L, As, Bs = self.L, self.As, self.Bs
        Rc = [None] * (L + 1)
        for l in range(L - 1, 0, -1):
            Rc[l] = _ext_right_k(RE[l + 1], Bs[l], Ws[l], T[l])
            if l < L - 1:
                Rc[l] = Rc[l] + _ext_right_e(Rc[l + 1], Bs[l], Ws[l], As[l])
        out, Lc = [], None
        for l in range(L):
            y = _open1_k(LE[l], Ws[l], T[l], RE[l + 1])
            if l > 0:
                y = y + _open1_l(Lc, Ws[l], Bs[l], RE[l + 1])
            if l < L - 1:
                y = y + _open1_r(LE[l], Ws[l], As[l], Rc[l + 1])
                new = _ext_left_k(LE[l], As[l], Ws[l], T[l])
                if l > 0:
                    new = new + _ext_left_e(Lc, As[l], Ws[l], Bs[l])
                Lc = new
            Rc[l + 1] = None
            out.append(_proj_left_many(y, As[l]))
        return out

    def apply_h_many(self, T):
        """P (H - E0) P on a stack of tangent vectors."""
        y = self.apply_many((self.Ws, self.LH, self.RH), T)
        return [a - self.e0 * t for a, t in zip(y, T)]

    def apply_h(self, T):
        """P (H - E0) P acting on the tangent vector T."""
        y = self.apply((self.Ws, self.LH, self.RH), T)
        return [a - self.e0 * t for a, t in zip(y, T)]

    def _two_site_fixed(self, op):
        """_fixed_operands and _two_site_operands of the operator `op`, in
        the real shapes and in double, kept for the last operator as
        _fixed_left keeps its own."""
        Ws, LE, RE = op
        c = self._fixed2
        if (c is not None and c[0] is LE and c[1] is Ws and c[2] is self.As
                and c[3] is RE):
            return c[4]
        if self._pad is None and not self.single:
            fixed = self._fixed_left(op)
        else:
            fixed = _fixed_operands(list(LE[:self.L]), list(RE[1:]),
                                    self.As, list(Ws))
        self._fixed2 = (LE, Ws, self.As, RE,
                        (fixed, _two_site_operands(self.As, self.Bs, Ws, fixed)))
        return self._fixed2[4]

    def _two_site_reduced(self, T, op=None):
        """Bond by bond (l, l+1), P^{2perp} O|T> for a stack T of tangent
        vectors (every T_l with a leading batch axis) and the operator `op`
        from operator() (default H), as (n, kl, kr) in the bases NL and NR
        of _two_site_operands: orthonormal, so norms and overlaps are those
        of the two-site tensor, NL y NR.

        The two-site tensor is a sum of two products over the bond and its
        MPO leg, F_T G_B + F_A G_T: F_A and G_B are the halves with A_l and
        B_{l+1}, which are fixed, and F_T = LE T_l W + Lc B_l W and
        G_T = W T_{l+1} RE + W A_{l+1} Rc those that carry the vector. The
        halves also give the next environments, Lc = A^dag F_T and
        Rc = G_T B^dag. Each half is projected before the product, which
        then has the size of the discarded spaces. A complex vector on a
        real operator runs as two real ones."""
        op = op if op is not None else (self.Ws, self.LH, self.RH)
        xp, L, As, Bs, Ws = backend.xp(), self.L, self.As, self.Bs, op[0]
        T = list(T)
        parts = (np.issubdtype(T[0].dtype, np.complexfloating) and not any(
            np.issubdtype(X.dtype, np.complexfloating)
            for X in (As[0], Bs[0], Ws[0], op[1][-1], op[2][0])))
        if parts:
            T = [xp.concatenate([x.real, x.imag]) for x in T]
        (LEc, _, REk, _, WL, WR), pairs = self._two_site_fixed(op)
        n = T[0].shape[0]
        gt, Rc = [None] * L, None
        for l in range(L - 1, 0, -1):
            a, s, b = Bs[l].shape
            wl, t, _, wr = Ws[l].shape
            X = xp.matmul(T[l].reshape(n, a * s, b), REk[l + 1])
            if Rc is not None:
                X = _add_into(X, xp.matmul(As[l].reshape(a * s, b), Rc))
            X = xp.matmul(WR[l], X.reshape(n * a, s * wr, b))  # n a, wl t, b'
            X = X.reshape(n, a * wl, t * b)
            gt[l] = xp.matmul(X, pairs[l - 1][1].conj().T)  # n, z y, kr
            Rc = xp.matmul(X, Bs[l].conj().reshape(a, s * b).T
                           ).reshape(n, a, wl * a)
        Lc = None
        for l in range(L - 1):
            a, s, b = As[l].shape
            wl, t, _, wr = Ws[l].shape
            NL, _, fa, gb = pairs[l]
            X = xp.matmul(LEc[l], T[l].reshape(n, a, s * b))  # n, a wl, s b
            if l > 0:
                X = _add_into(X, xp.matmul(Lc.reshape(n, a * wl, a),
                                           Bs[l].reshape(a, s * b)))
            Z = xp.matmul(WL[l], X.reshape(n * a, wl * s, b)
                          ).reshape(n, a * t, wr * b)
            Lc = xp.matmul(As[l].conj().reshape(a * s, b).T, Z)  # n, b, y z
            y = _add_into(xp.matmul(xp.matmul(NL.conj().T, Z), gb),
                          xp.matmul(fa, gt[l + 1]))
            gt[l + 1] = None
            yield y[:n // 2] + 1j * y[n // 2:] if parts else y

    def _two_site_discarded(self, T, op=None):
        """Bond by bond (l, l+1), the two-site tensor (a, d, d', c) of
        P^{2perp} O|T>, O the operator `op` from operator() (default H):
        the part of O|T> in the two-site discarded space of the bond, outside
        the kept spaces of A_l on the left and of B_{l+1} on the right."""
        op = op if op is not None else (self.Ws, self.LH, self.RH)
        for l, y in enumerate(self._two_site_reduced([x[None] for x in T], op)):
            NL, NR = self._two_site_fixed(op)[1][l][:2]
            yield (NL @ y[0] @ NR).reshape(self.As[l].shape[:2]
                                           + self.Bs[l + 1].shape[1:])

    def _state_discarded(self, op):
        """Bond by bond, the two-site tensor of P^{2perp} O|GS> for an
        operator from operator(), from the two-site centre C_l B_{l+1}."""
        Wo, LO, RO = op
        for l in range(self.L - 1):
            K = _pair(self.Cs[l], self.Bs[l + 1])
            y = _open2(LO[l], Wo[l], Wo[l + 1], K, RO[l + 2])
            yield _proj_right(_proj_left(y, self.As[l]), self.Bs[l + 1])

    def _state_reduced(self, op):
        """_state_discarded in the bases of _two_site_reduced for H."""
        pairs = self._two_site_fixed((self.Ws, self.LH, self.RH))[1]
        for (NL, NR, _, _), y in zip(pairs, self._state_discarded(op)):
            yield NL.conj().T @ y.reshape(NL.shape[0], -1) @ NR.conj().T

    def two_site_variance(self, T):
        """||P^{2perp} H |T>||^2, the part of H|T> in the two-site discarded
        space, which no one-site tangent vector can represent."""
        return float(self.two_site_variances(self.flat(T)[None, :])[0])

    def two_site_variances(self, V):
        """two_site_variance of every row of an (n, N) stack of flat
        vectors, which the caller bounds with batch_size()."""
        return _row_weights(self._two_site_reduced(self.unflat_many(V)))

    def expand(self, expand_bonds, Wops, feeds=EXPANSION_FEEDS, extra=()):
        """Enlarge the tangent space with directions taken from the two-site
        discarded space (the module docstring, "Expanded bonds"). Wops are
        the MPO arrays of the operators whose O|GS> feeds the expansion.
        feeds is a tuple of "operator" (P^{2perp} O|GS>), "krylov"
        (P^{2perp} H b, b = P O|GS> normalized) and "hamiltonian"
        (P^{2perp} H|GS>, the direction of CBE-DMRG). extra is a list of
        tangent vectors T of this space, each fed as P^{2perp} H T, the
        "krylov" feed of another vector: for a Ritz vector of P(H-E0)P this
        is the two-site part of its residual, the directions in which the
        pole is not yet an eigenstate (expansion_rounds). Returns the number
        of directions added to every bond. The state, E0 and both gauge
        relations do not change; LH and RH are rebuilt."""
        expand_bonds = check_expand_bonds(expand_bonds)
        if expand_bonds is None:
            return [0] * (self.L - 1)
        for f in feeds:
            if f not in EXPANSION_FEEDS + ("hamiltonian",):
                raise ValueError("expand: unknown feed %r" % (f,))
        xp = backend.xp()
        As, Bs, Cs, L = self.As, self.Bs, self.Cs, self.L
        kmax = expansion_bounds([a.shape for a in As], expand_bonds)
        dim = expanded_dimension([a.shape for a in As], kmax)
        if dim > MAX_PADDED_DIMENSION:
            raise ValueError(
                "expand_bonds=%r gives a tangent space of dimension up to %d, "
                "above the cap of %d (the Krylov basis holds nkry vectors of "
                "that length). Use a smaller expand_bonds."
                % (expand_bonds, dim, MAX_PADDED_DIMENSION))
        # A feed is O applied to a ket: |GS> ("operator", "hamiltonian") or
        # the tangent vector b ("krylov"). First pass, in the unexpanded
        # gauge: the weight of every feed in the two-site discarded space,
        # bond by bond, which normalizes the feeds and sets the floor.
        Ao, Bo, Co = self.As, self.Bs, self.Cs
        specs = []
        for Wo in Wops:
            Wv, LO, RO = self.operator(Wo)
            b = self.gauge([_open1(LO[l], Wv[l], Co[l], RO[l + 1])
                            for l in range(L)])
            nb = self.norm(b)
            if "operator" in feeds:
                specs.append(dict(
                    W=Wv, RE=RO, T=None,
                    ys=self._state_discarded((Wv, LO, RO)),
                    ref2=nb**2 + abs(self.expectation((Wv, LO, RO)))**2))
            if "krylov" in feeds and nb > 0.0:
                b = [x / nb for x in b]
                specs.append(dict(
                    W=self.Ws, RE=self.RH, T=b, Rc=self._mixed_envs(b)[1],
                    ys=self._two_site_discarded(b),
                    ref2=self.norm(self.apply_h(b))**2))
        for T in extra:
            nT = self.norm(T)
            if nT == 0.0:
                continue
            T = [x / nT for x in T]
            specs.append(dict(
                W=self.Ws, RE=self.RH, T=T, Rc=self._mixed_envs(T)[1],
                ys=self._two_site_discarded(T),
                ref2=self.norm(self.apply_h(T))**2))
        if "hamiltonian" in feeds:
            specs.append(dict(
                W=self.Ws, RE=self.RH, T=None,
                ys=self._state_discarded((self.Ws, self.LH, self.RH)),
                ref2=abs(self.e0)**2))
        # a feed whose two-site norm is below EXPANSION_FLOOR of the norm of
        # its vector is dropped (on v3 the rounding of a saturated bond is
        # 1e-11 of it, and kept it would add arbitrary directions), the
        # others are scaled to unit weight
        kept, per_bond = [], np.zeros(L - 1)
        for sp in specs:
            n2l = np.array([float(np.asarray(backend.to_host(
                xp.vdot(y, y))).real) for y in sp.pop("ys")])
            n2 = float(np.sum(n2l))
            if n2 > 0.0 and n2 > EXPANSION_FLOOR**2 * (sp["ref2"] + n2):
                sp["scale"] = 1.0 / np.sqrt(n2)
                kept.append(sp)
                per_bond = per_bond + n2l / n2
        ks = [0] * (L - 1)
        if not kept:
            return ks
        floor = EXPANSION_FLOOR * float(np.sqrt(np.max(per_bond)))
        # Second pass, a left-to-right sweep: the two-site tensor of bond l
        # is taken with the bras already expanded on bonds 0..l-1 (kets
        # unexpanded), so a direction added on one bond is carried on to
        # the next one.
        from .cbe import _orthonormal_complement_columns
        from .svd import thin_svd
        A, B, C = list(Ao), list(Bo), list(Co)
        real = not np.iscomplexobj(np.zeros(0, dtype=Ao[0].dtype))
        for sp in kept:
            sp["LE"], sp["Lc"] = xp.ones((1, 1, 1)), None
        for l in range(L - 1):
            a2, d, b = A[l].shape
            _, d2, c = Bo[l + 1].shape
            bound = max(0, min(expand_bonds, a2 * d - b, d2 * c - b))
            k = 0
            if bound > 0:
                mats = []
                for sp in kept:
                    W, RE, T, Le = sp["W"], sp["RE"], sp["T"], sp["LE"]
                    if T is None:
                        y = _open2(Le, W[l], W[l + 1], _pair(Co[l], Bo[l + 1]),
                                   RE[l + 2])
                    else:
                        K = _pair(T[l], Bo[l + 1]) + _pair(Ao[l], T[l + 1])
                        y = _open2(Le, W[l], W[l + 1], K, RE[l + 2])
                        if l > 0:
                            y = y + _open2(sp["Lc"], W[l], W[l + 1],
                                           _pair(Bo[l], Bo[l + 1]), RE[l + 2])
                        if l < L - 2:
                            y = y + _open2(Le, W[l], W[l + 1],
                                           _pair(Ao[l], Ao[l + 1]),
                                           sp["Rc"][l + 2])
                    y = _proj_right(_proj_left(y, A[l]), Bo[l + 1])
                    mats.append(sp["scale"] * y.reshape(a2 * d, d2 * c))
                if real and any(np.iscomplexobj(np.zeros(0, dtype=m.dtype))
                                for m in mats):
                    mats = [p for m in mats for p in (m.real, m.imag)]
                # gesdd, which numpy calls, does not converge on some
                # finite matrices (a 16-site Hubbard chain with Ritz feeds
                # on d22); thin_svd takes gesvd there
                U, sl, _ = thin_svd(xp.concatenate(mats, axis=1))
                _, sr, Vh = thin_svd(xp.concatenate(mats, axis=0))
                sl = np.asarray(backend.to_host(sl)).real
                sr = np.asarray(backend.to_host(sr)).real
                k = min(bound, int(np.count_nonzero(sl > floor)),
                        int(np.count_nonzero(sr > floor)))
            if k > 0:
                dt = Ao[l].dtype
                Ul = _orthonormal_complement_columns(
                    U[:, :k].astype(dt), A[l].reshape(a2 * d, b))
                Vr = _orthonormal_complement_columns(
                    Vh[:k].astype(dt).conj().T,
                    Bo[l + 1].reshape(b, d2 * c).conj().T)
                k = min(int(Ul.shape[1]), int(Vr.shape[1]))
            if k > 0:
                A[l] = xp.concatenate([A[l], Ul[:, :k].reshape(a2, d, k)],
                                      axis=2)
                B[l] = xp.concatenate([B[l], xp.zeros((a2, d, k), dtype=dt)],
                                      axis=2)
                C[l] = xp.pad(C[l], ((0, 0), (0, 0), (0, k)))
                A[l + 1] = xp.concatenate(
                    [A[l + 1], xp.zeros((k, d2, c), dtype=dt)], axis=0)
                B[l + 1] = xp.concatenate(
                    [B[l + 1], Vr[:, :k].conj().T.reshape(k, d2, c)], axis=0)
                C[l + 1] = xp.pad(C[l + 1], ((0, k), (0, 0), (0, 0)))
                ks[l] = k
            # environments of sites 0..l, bra expanded, ket unexpanded
            for sp in kept:
                W, T, Le = sp["W"], sp["T"], sp["LE"]
                if T is not None:
                    Lc = _ext_left(Le, A[l], W[l], T[l])
                    if l > 0:
                        Lc = Lc + _ext_left(sp["Lc"], A[l], W[l], Bo[l])
                    sp["Lc"] = Lc
                sp["LE"] = _ext_left(Le, A[l], W[l], Ao[l])
        self.As, self.Bs, self.Cs = A, B, C
        self._fixed = self._fixed2 = None
        self._pad, self._penvs = None, []  # the unpadded kernels from here
        self.LH = _left_envs(self.As, self.Ws)
        self.RH = _right_envs(self.Bs, self.Ws)
        self.e0 = float(xp.vdot(
            self.Cs[0], _open1(self.LH[0], self.Ws[0], self.Cs[0],
                               self.RH[1])).real)
        return ks


class StateAndTangent:
    """The direct sum of the state |psi> of a TangentSpace ts and ts itself,
    for a state that is not an eigenstate of H (the module docstring). A
    vector is [c] + T: a one-entry array, its component along |psi>, and a
    tangent vector. It has the methods of a TangentSpace that lanczos,
    poles, ritz_vector and expansion_rounds call, and hands every other
    attribute to ts."""

    def __init__(self, ts):
        self.ts = ts
        self._h = None  # P H|psi>, flat

    def __getattr__(self, name):  # only for names not found here
        if name == "ts":
            raise AttributeError(name)
        return getattr(self.ts, name)

    def dot(self, X, Y):
        return self.ts.dot(X, Y)

    def norm(self, X):
        return self.ts.norm(X)

    def flat(self, X):
        return self.ts.flat(X)

    def unflat(self, v):
        return [v[:1]] + self.ts.unflat(v[1:])

    def gauge(self, X):
        return [X[0]] + list(self.ts.gauge(X[1:]))

    def dimension(self):
        return self.ts.dimension() + 1

    def project_operator(self, Wo):
        """(<psi|O|psi>, P O|psi>)."""
        c = self.ts.expectation(self.ts.operator(Wo))
        c = backend.xp().asarray(np.array([c.real if c.imag == 0.0 else c]))
        return [c] + list(self.ts.project_operator(Wo))

    def apply_h_many_flat(self, V):
        """H - E0 on an (n, 1+N) stack of flat vectors."""
        xp = backend.xp()
        if self._h is None:
            self._h = self.ts.flat(self.ts.project_operator(self.ts.Ws))
        c, T = V[:, :1], V[:, 1:]
        y = self.ts.apply_h_many_flat(T) + c * self._h[None, :]
        return xp.concatenate([(T @ xp.conj(self._h))[:, None], y], axis=1)

    def two_site_variance(self, X):
        """The part of H on the vector X in the two-site discarded space,
        that of c H|psi> included."""
        return float(self.two_site_variances(self.flat(X)[None, :])[0])

    def two_site_variances(self, V):
        """two_site_variance of every row of a stack of flat vectors."""
        ts, c = self.ts, V[:, :1, None]
        op = (ts.Ws, ts.LH, ts.RH)
        return _row_weights(
            y + c * z[None] for y, z in zip(
                ts._two_site_reduced(ts.unflat_many(V[:, 1:]), op),
                ts._state_reduced(op)))

    def expand(self, expand_bonds, Wops, extra=()):
        """TangentSpace.expand, fed by H|psi> as well."""
        self._h = None
        return self.ts.expand(expand_bonds, list(Wops) + [self.ts.Ws],
                              extra=[X[1:] for X in extra])

    def repad(self):
        self._h = None
        self.ts.repad()


# ---------------------------------------------------------------- Lanczos
#
# A Krylov basis is a preallocated store, one flattened tangent vector per
# row, so that every overlap with it is a matrix product over its first m
# rows: backend.row_overlaps and backend.project_rows, a view on NumPy and a
# loop over row chunks on a device, where a slice or a whole-store product
# would copy the basis.


# The number of Lanczos steps of a call that names none (nkry=None) and
# whose curve is read on es at the width delta. The Krylov space needed goes
# as the band width over delta, so a fixed number is not converged on a long
# chain, and where it is not the curve also moves with the smallest Schmidt
# states, which differ between two solves. Hubbard chain of 14 sites at U = 4,
# maxm 64 (v3, four solves, energies equal to 1e-8, against 400 steps), the
# error of the Krylov space over the peak, the change of the curve over the
# last tenth of the steps, and KrylovCheck's bound:
#
#     delta  steps   error    change   bound
#     0.1     100    1.2e-2   2.1e-2   1.3
#     0.1     200    3.1e-4   8.4e-4   2.9e-2
#     0.05    100    7.3e-2   9.5e-2   17
#     0.05    300    1.8e-3   2.8e-3   0.21
#
# The recursion takes KRYLOV_START steps and goes on until the change is
# below KRYLOV_TOL and the bound, which guards against a curve that rests,
# below KRYLOV_BOUND, at most KRYLOV_CAP steps, or as many as fit in
# KRYLOV_BYTES (never less than KRYLOV_START).
KRYLOV_START = 100
KRYLOV_CAP = 1000
KRYLOV_BYTES = 1 << 31
KRYLOV_TOL = 1e-3
KRYLOV_BOUND = 0.1


class KrylovCheck:
    """The error that the Krylov space leaves on the curve of
    <a|delta(w-H+E0)|b> on es at the width delta, a = None for a = b; ts, a
    and b as in poles().

    With T the tridiagonal matrix of m vectors, G = (z-T)^-1, z = w + i
    delta, and v the next Krylov vector, of norm beta before it is
    normalized, the resolvent of the tangent space is exactly

        <a|(z-PHP)^-1|b> = a_K^dag G b_K + <l|(z-PHP)^-1|v> r,
        r = beta G_{m-1,0} |b|,   <l| = <a_out| + beta (a_K^dag G)_{m-1} <v|,

    a_out the part of a outside of the Krylov space. The norm of the
    resolvent is at most 1/delta, so |l| |r|/(pi delta) bounds the error of
    the curve. It costs nothing but the matrix T."""

    def __init__(self, ts, b, a, es, delta, start=KRYLOV_START):
        self.ts, self.delta, self.start = ts, float(delta), int(start)
        self.es = np.atleast_1d(np.asarray(es, dtype=float))
        self.nb = float(ts.norm(b))
        self.a = None if a is None else ts.flat(a)
        self.na = self.nb if a is None else float(ts.norm(a))
        self.next = self.start

    def curve(self, al, be, ak):
        """(poles, U, curve) of the leading len(al) Krylov vectors"""
        m = len(al)
        ws, U = np.linalg.eigh(np.diag(al) + np.diag(be[:m - 1], 1)
                               + np.diag(be[:m - 1], -1))
        wt = (self.nb * U[0, :]) ** 2 if ak is None else (
            (U.T @ ak[:m]).conj() * U[0, :] * self.nb)
        return ws, U, _lorentzians(self.es, self.delta, ws) @ wt

    def read(self, al, be, beta, store):
        """The report on the space of the len(al) vectors in store: "error",
        the bound over the peak on es, "change", the change of the curve
        over the last tenth of the steps (krylov_change), and "steps"."""
        al, be = np.asarray(al, dtype=float), np.asarray(be, dtype=float)
        m = len(al)
        ak = None if self.a is None else np.asarray(backend.to_host(
            backend.row_overlaps(store, self.a, m)))[:m]
        ws, U, y = self.curve(al, be, ak)
        self.last = al, be, ak
        out = dict(steps=m - 1, error=0.0, change=0.0)
        if beta > 0.0 and m > 1:
            z = self.es + 1j * self.delta
            G = 1.0 / (z[:, None] - ws[None, :])
            right = beta * np.abs(G @ (U[m - 1] * U[0])) * self.nb
            if ak is None:
                left = right
            else:
                x = U.T @ ak
                out_a = np.sqrt(max(self.na ** 2 - np.sum(np.abs(x) ** 2), 0.0))
                left = out_a + beta * np.maximum(
                    np.abs(G @ (U[m - 1] * x.conj())),
                    np.abs(G @ (U[m - 1] * x)))
            # a curve far below the scale of the two vectors is read
            # against a part of that scale
            top = max(np.max(np.abs(y)), 1e-3 * self.na * self.nb
                      / (np.pi * self.delta), 1e-300)
            out["error"] = float(np.max(left * right)
                                 / (np.pi * self.delta) / top)
            h = max(1, int(m * KRYLOV_FRACTION))
            y0 = self.curve(al[:h], be[:max(h - 1, 0)], ak)[2]
            out["change"] = float(np.max(np.abs(y - y0)) / top)
        return out

    def leading(self, steps):
        """The curve of the first steps Lanczos steps of the last read()"""
        al, be, ak = self.last
        return self.curve(al[:steps + 1], be[:steps], ak)[2]

    def __call__(self, al, be, beta, store):
        """True when the recursion can stop."""
        if len(al) - 1 < self.next:
            return False
        self.next = len(al) - 1 + max(10, len(al) // 10)
        out = self.read(al, be, beta, store)
        return out["change"] <= KRYLOV_TOL and out["error"] <= KRYLOV_BOUND


def krylov_cap(v):
    """The largest number of Lanczos steps of nkry=None from the flat vector
    v."""
    rows = KRYLOV_BYTES // max(1, v.size * np.dtype(v.dtype).itemsize)
    return int(max(KRYLOV_START, min(KRYLOV_CAP, rows)))


def lanczos(ts, b, nkry, breakdown=1e-10, tail=None, stop=None):
    """Lanczos on P(H-E0)P from the tangent vector b, with full
    reorthogonalization done twice per step (the paper's step vii).

    Returns (alpha, beta, store, m): the tridiagonal elements and the
    orthonormal Krylov vectors, the first m rows of the flattened store.
    Stops early when the new vector's norm falls below `breakdown` times
    the norm of H|v_i> it came from, the Krylov space then being
    invariant. H is applied by the fused kernel of the block route
    (apply_h_many_flat, a stack of one). With tail a dict, tail["beta"]
    is the norm of what the last step leaves outside the space (0 when it
    is invariant), so that the residual of a Ritz vector u is
    |tail["beta"] u[m-1]|. stop, a function of alpha, beta, the norm of
    the next vector and the store (KrylovCheck), ends the recursion when it
    returns True, with the result of nkry equal to the steps taken."""
    xp = backend.xp()
    nb = ts.norm(b)
    if nb == 0.0:
        return np.zeros(0), np.zeros(0), None, 0
    # The basis is kept flattened, one row per vector, so that the
    # reorthogonalization is two matrix products rather than a Python sum
    # over sites per pair of vectors (a third of the time at L=32, D=64).
    v0 = ts.flat(b) / nb
    rows = nkry + 1 if stop is None else min(nkry, KRYLOV_START) + 1
    store = xp.zeros((rows, v0.size), dtype=v0.dtype)
    store = backend.setrow(store, 0, v0)
    alpha, beta = [], []
    m = 1
    for i in range(nkry + 1):
        w = ts.apply_h_many_flat(store[i:i + 1])[0]
        if w.dtype != store.dtype:  # a complex P H P on a real start
            store = store.astype(w.dtype)
        scale = float(xp.linalg.norm(w))
        for rep in range(2):
            c, w = backend.project_rows(store, w, m)
            if rep == 0:
                alpha.append(float(c[i].real))
            w = ts.flat(ts.gauge(ts.unflat(w)))
        if i == nkry:
            if tail is not None:
                tail["beta"] = float(xp.linalg.norm(w))
            break
        bnext = float(xp.linalg.norm(w))
        if bnext <= breakdown * max(scale, abs(alpha[-1]), 1e-300):
            if tail is not None:
                tail["beta"] = 0.0
            break
        if stop is not None and stop(alpha, beta, bnext, store):
            if tail is not None:
                tail["beta"] = bnext
            break
        beta.append(bnext)
        if m == store.shape[0]:  # only with stop, which can end before nkry
            more = min(nkry + 1, m + max(m // 2, 1)) - m
            store = xp.concatenate(
                [store, xp.zeros((more, store.shape[1]), dtype=store.dtype)])
        store = backend.setrow(store, m, w / bnext)
        m += 1
    return np.array(alpha), np.array(beta), store, m


def poles(ts, b, nkry, a=None, info=None, es=None, delta=None):
    """Discrete poles (w_alpha) and weights of <GS|A delta(w-H+E0) B|GS>
    projected to the tangent space, b = P B|GS> and a = P A^dagger|GS>
    (a = None means A = B^dagger). Also returns the Ritz vectors' Krylov
    coefficients and the basis (store, m), for the variance. With info a
    dict, info["residual"] is the residual norm ||(P(H-E0)P - w)|alpha>||
    of every Ritz vector, |beta u[m-1]| with beta the norm the last step
    leaves outside the space (lanczos), zero on an invariant space.

    With es and delta, the curve the poles are read on, info["krylov"] is
    the report of KrylovCheck, info["leading"] a function of a number of
    steps, the curve of the first ones, and nkry=None takes as many steps as
    that curve needs (KRYLOV_TOL).

    On a real state and a real H a start that is a phase times a real
    vector (S_y|GS>) runs as the real one, so that the basis is real; the
    phases of a and b are put back on the weights."""
    phase = 1.0
    if _real_space(ts):
        rb = _phase_times_real(ts, b)
        if rb is not None:
            phase, b = rb
        ra = None if a is None else _phase_times_real(ts, a)
        if ra is not None:
            phase, a = np.conj(ra[0]) * phase, ra[1]
    tail = {} if info is not None else None
    check = (None if es is None or delta is None or np.size(es) == 0
             else KrylovCheck(ts, b, a, es, delta))
    if nkry is None and check is not None:
        cap = krylov_cap(ts.flat(b))
        al, be, store, m = lanczos(ts, b, cap, tail=tail, stop=check)
    else:
        al, be, store, m = lanczos(
            ts, b, KRYLOV_START if nkry is None else nkry, tail=tail)
    if info is not None and check is not None and m > 0:
        info["krylov"] = check.read(al, be, tail.get("beta", 0.0), store)
        turn = 1.0 if a is None else phase  # as on the weights below
        info["leading"] = lambda k: turn * check.leading(k)
    if m == 0:
        if info is not None:
            info["residual"] = np.zeros(0)
            info["krylov"] = dict(steps=0, error=0.0, change=0.0)
        return np.zeros(0), np.zeros(0, dtype=complex), None, (store, m)
    Tm = np.diag(al[:m]) + np.diag(be[:m - 1], 1) + np.diag(be[:m - 1], -1)
    ws, U = np.linalg.eigh(Tm)
    if info is not None:
        info["residual"] = np.abs(tail.get("beta", 0.0)*U[m - 1, :])
    bproj = U[0, :] * ts.norm(b)  # <alpha|b>
    if a is None:
        weights = np.abs(bproj) ** 2 + 0j
    else:
        ak = backend.to_host(backend.row_overlaps(store, ts.flat(a), m))[:m]  # <v_i|a>
        aproj = U.conj().T @ ak  # <alpha|a>
        weights = aproj.conj() * bproj
        if phase != 1.0:
            weights = phase * weights
    return ws, weights, U, (store, m)


def _real_space(ts):
    """Whether the isometries and H of the tangent space are real arrays."""
    xp = backend.xp()
    return not any(xp.iscomplexobj(x) for x in list(ts.As) + list(ts.Ws))


def _phase_times_real(ts, w, tol=1e-13):
    """(phase, v) with v a real tangent vector and w = phase v to tol of
    its largest entry; None when w is not of that form. A real w comes back
    as it is, with the phase 1.0."""
    xp = backend.xp()
    if not any(xp.iscomplexobj(x) for x in w):
        return 1.0, w
    f = ts.flat(w)
    k = int(xp.argmax(xp.abs(f)))
    top = backend.scalar(f[k])
    if abs(top) == 0.0:
        return 1.0, [x.real for x in w]
    phase = top / abs(top)
    f = f * phase.conjugate()
    if float(xp.max(xp.abs(f.imag))) > tol * abs(top):
        return None
    return phase, ts.unflat(f.real)


def real_starts(ts, starts, tol=1e-13):
    """The starting vectors with a global phase removed from each, as real
    arrays, when the state and H are real and every start is a real vector
    times a phase (S_y|GS> = i times a real vector, on a real ground
    state); the starts unchanged otherwise.

    The complex span of the starts, and so the Krylov space and every Ritz
    value, is the same. What changes is that the basis is then real: half
    the memory of the store, and real arithmetic in every application of H
    and every overlap, where one imaginary start out of three made all of
    them complex."""
    if not _real_space(ts):
        return starts
    out = [_phase_times_real(ts, w, tol) for w in starts]
    if any(r is None for r in out):
        return starts
    return [v for _, v in out]


def _overlap_columns(store, ys, n):
    """<q_i|y_k> for the first n rows q_i of the store and every row y_k of
    ys, as a host (n, len(ys)) array: one matrix product on the host, the
    chunked row_overlaps vector by vector on a device, where a product
    with the whole store as an operand is what ran out of memory."""
    if backend.backend_name() == "numpy":
        # written so that the store is never copied: its conjugate, or its
        # complex copy when it is real and ys is not, is as large as it is
        Qt = store[:n].T
        if np.iscomplexobj(store):
            return (ys.conj() @ Qt).conj().T
        if np.iscomplexobj(ys):
            return (ys.real @ Qt + 1j * (ys.imag @ Qt)).T
        return (ys @ Qt).T
    return np.stack([backend.to_host(backend.row_overlaps(store, y, n))[:n]
                     for y in ys], axis=1)


def _projected_matrix(Hu, count, dtype):
    """The Hermitian (count, count) projected matrix of the first count
    basis vectors from the upper triangle of Hu, real for a real basis."""
    upper = np.triu(Hu[:count, :count])
    Hq = upper + np.triu(upper, 1).conj().T
    Hq = 0.5 * (Hq + Hq.conj().T)  # real diagonal
    if not np.iscomplexobj(np.zeros(0, dtype=dtype)):
        Hq = Hq.real
    return Hq


def block_krylov(ts, starts, nkry, breakdown=1e-10, residual=False,
                 every=None, stop=None, overlaps=None, bounds=None,
                 stop_store=False):
    """Orthonormal basis of the block Krylov space of P(H-E0)P from the
    tangent vectors `starts`, nkry blocks beyond the starting one, and the
    projected Hamiltonian in it, Hq[i,j] = <q_i|P(H-E0)P|q_j>.

    The basis is kept flattened, one row per vector (ts.flat), so that
    every overlap is a matrix product. Every vector is orthogonalized twice
    against the whole basis, and a candidate is dropped when what is left
    of it is below `breakdown` times its norm before the
    orthogonalization, so the basis stops growing once the space reached
    from `starts` is invariant. The threshold is 1e-10 and not tighter:
    after two passes the remainder of a vector already in the space is
    rounding noise of relative size about 1e-13, and accepting it
    normalizes that noise, gauge violation included, up to a unit vector,
    which made P S P measurably non-Hermitian (0.4) on the basis.

    H Q is never stored: when P(H-E0)P|q_j> is computed, its overlaps with
    every vector already in the basis, which includes all q_i with i <= j,
    give Hq[:, j] above the diagonal, and Hermiticity gives the rest.
    Returns (store, count, Hq), the basis being the first `count` rows of
    the flattened store (the rows after `count` are zero) and Hq a host
    (count, count) array.

    With residual=True a fourth entry (j0, R) describes what the basis
    leaves out: R[j,k] = <r_j|r_k>, with r_j the part of P(H-E0)P|q_j>
    outside the basis for the vectors j0 <= j < count of the last block,
    the only ones whose image leaves it. A Ritz vector with coefficients u
    then has the residual norm ||(P(H-E0)P - w)|u>|| =
    sqrt(u[j0:]^dagger R u[j0:]), zero for an eigenstate; R is empty when
    the Krylov space was exhausted before nkry blocks.

    On a device the basis, the images and the remainders stay there; what
    comes to the host is the overlaps of Hq, a vector of the length of
    the basis per image, and R, block by block, never a tangent vector.

    stop (None by default) is a stop the caller defines, with nkry as the
    cap: after every `every` Krylov blocks (5 by default), at the blocks
    s = every, 2 every, ... below nkry, it is called as
    stop(count, Hq, bounds), count the number of basis vectors of the
    start block and the s Krylov blocks after it, Hq their (count, count)
    projected matrix on the host, and bounds the list of the basis counts
    at the end of each of those s + 1 blocks (a block can be smaller than
    the one before it after a breakdown). When it returns True the basis
    stops growing there, and the return is that of a run with nkry = s,
    the residual entry included: the check sits where that run takes its
    last step, so a stopped run is that run (Krylov bases are nested). The
    block s + 1 is then never built. A check costs one pass of overlaps
    over the basis, the one that run makes on its last block. With
    overlaps= a list of flat vectors v_k (ts.flat), stop takes a fourth
    argument, the host (count, len(overlaps)) array <q_i|v_k>, which is
    what a caller that has no store needs to read its starts on the Ritz
    vectors. With stop_store=True stop also takes the store (after the
    overlaps when they are asked for), whose first count rows are the
    basis, for a stop that reads the Ritz vectors themselves (the slopes
    of an adaptive stop, nrgmps.task_poles_from_inputs); it must not
    change it. With bounds= a list, the basis count at the end of every
    block is appended to it. stop=None is the run without checks, to the
    bit."""
    xp = backend.xp()
    N = ts.flat_size()
    starts = real_starts(ts, starts)
    # preallocated and filled row by row: a vstack per accepted vector
    # copies the whole basis each time
    dtype = np.result_type(*[x.dtype for w in starts for x in w],
                           ts.As[0].dtype, *[W.dtype for W in ts.Ws])
    nmax = min(N, len(starts))
    store = xp.zeros((nmax, N), dtype=dtype)
    count = 0
    Hu = None  # Hu[i, j] = <q_i|P(H-E0)P|q_j> for i <= j, set below

    def add(block, cols=None):
        """Orthogonalize the candidates of `block` against the basis and
        keep the ones that are left. The starts are tangent vectors and
        are gauged first. The Krylov candidates (cols, their columns of
        Hu) are flat images P(H-E0)P|q_j>, already gauged by apply_many,
        and the first projection pass gives their overlaps with the n0
        vectors of the basis before this block, which are Hu[:n0, j]."""
        nonlocal count, store
        n0 = count
        for k, w in enumerate(block):
            if count == nmax:
                if cols is not None:  # the overlaps the rest still owes Hu
                    Hu[:n0, cols[k:]] = _overlap_columns(
                        store, xp.stack(block[k:]), n0)
                break
            if cols is None:
                w = ts.flat(ts.gauge(w))
            scale = float(xp.linalg.norm(w))
            for rep in range(2):
                c, w = backend.project_rows(store, w, count)
                if rep == 0 and cols is not None:
                    Hu[:n0, cols[k]] = backend.to_host(c)[:n0]
                w = ts.flat(ts.gauge(ts.unflat(w)))
            nw = float(xp.linalg.norm(w))
            if scale > 0.0 and nw > breakdown * scale:
                store = backend.setrow(store, count, w / nw)
                count += 1

    def add_block(block, cols=None):
        """add() with the block projected at once (BLOCK_ORTHOGONALIZATION).
        `block` is a list of tangent vectors (the starts, gauged here
        first) or, with cols, a (p, N) stack of flat Krylov candidates.

        Two passes against the n0 rows of the basis before this block, one
        backend.project_rows_many each (the first gives Hu[:n0, cols]),
        each followed by the gauge; then, candidate by candidate, two
        passes against the rows this block has added, which are already
        orthogonal to the old basis and gauged. What rounding leaves of
        the old basis then grows only by the cancellation of that last
        step, and a candidate that loses more than INTRA_BLOCK_REDO of its
        norm there takes the two full passes of add() again. A candidate
        is kept by the same test as in add(), against its norm before any
        projection. The basis spans the same space as add()'s, to
        rounding."""
        nonlocal count, store
        n0 = count
        if cols is None:
            W = xp.stack([ts.flat(ts.gauge(w)) for w in block])
        else:
            W = block
        if n0 == nmax:
            if cols is not None:  # the overlaps the block still owes Hu
                Hu[:n0, cols] = _overlap_columns(store, W, n0)
            return
        scales = [float(xp.linalg.norm(W[k])) for k in range(W.shape[0])]
        for rep in range(2):
            c, W = backend.project_rows_many(store, W, n0)
            if rep == 0 and cols is not None:
                Hu[:n0, cols] = backend.to_host(c)[:, :n0].T
            W = ts.gauge_many(W)
        new = []
        for k in range(W.shape[0]):
            if count == nmax:
                break
            w = W[k]
            nw = float(xp.linalg.norm(w))
            if new:
                before = nw
                for rep in range(2):
                    for q in new:
                        w = w - xp.vdot(q, w) * q
                nw = float(xp.linalg.norm(w))
                if nw < INTRA_BLOCK_REDO * before:
                    for rep in range(2):
                        _, w = backend.project_rows(store, w, count)
                        w = ts.flat(ts.gauge(ts.unflat(w)))
                    nw = float(xp.linalg.norm(w))
            if scales[k] > 0.0 and nw > breakdown * scales[k]:
                q = w / nw
                store = backend.setrow(store, count, q)
                new.append(q)
                count += 1

    if BLOCK_ORTHOGONALIZATION:
        add = add_block

    if stop is not None and every is None:
        every = 5
    if stop is not None and (isinstance(every, bool) or int(every) < 1):
        raise ValueError("block_krylov: every must be a positive integer, "
                         "got %r" % (every,))

    # The starts that survive their own orthogonalization size the store:
    # no later block is larger than the one before it, so count*(nkry+1)
    # rows hold the whole basis. For S, S^dagger pairs of Hermitian
    # operators (TaskKondoSpectrum's Sx, Sy, Sz) half the starts are
    # duplicates, and sizing by len(starts) doubled a store of tens of GB.
    add(starts)
    ends = [count]  # the basis count at the end of every block
    first = store
    nmax = min(N, count * (nkry + 1))
    store = xp.zeros((nmax, N), dtype=dtype)
    for k in range(count):
        store = backend.setrow(store, k, first[k])
    del first
    done = 0
    Hu = np.zeros((nmax, nmax), dtype=complex)  # Hu[i, j] for i <= j
    left = None
    for step in range(nkry + 1):
        n = count
        if n == done:
            break
        last = step == nkry
        # a check: the columns of this block in Hu are read as on the last
        # step of a run with nkry = step and residual=False, chunk by chunk
        # with the same products, so that Hu[:n, :n] is complete and what
        # stop() sees is what that run returns (with residual=True, where
        # that run reads them from its residual passes, to rounding). If
        # it does not stop, add() below writes the same columns again from
        # its first projection pass, as without the check, and if it does,
        # the last step below runs as in that run
        check = (stop is not None and 0 < step < nkry
                 and step % int(every) == 0)
        Hb, chunks = [], []
        nb = ts.batch_size(dtype=dtype)
        for j0 in range(done, n, nb):  # the whole block at once
            j1 = min(n, j0 + nb)
            hs = ts.apply_h_many_flat(store[j0:j1])
            # no projection pass to read them from on the last step (the
            # residual passes write them when there is one)
            if (last and not residual) or check:
                Hu[:n, j0:j1] = _overlap_columns(store, hs, n)
            if BLOCK_ORTHOGONALIZATION:
                chunks.append(hs)
            else:
                Hb.extend(hs[j - j0] for j in range(j0, j1))
            del hs
        if BLOCK_ORTHOGONALIZATION:
            Hb = chunks[0] if len(chunks) == 1 else xp.concatenate(chunks)
            del chunks
        if check:
            args = (n, _projected_matrix(Hu, n, dtype), list(ends))
            if overlaps is not None:
                args += (np.stack([backend.to_host(
                    backend.row_overlaps(store, v, n))[:n] for v in overlaps],
                    axis=1),)
            if stop_store:
                args += (store,)
            if stop(*args):
                last = True
        if last:
            if residual and BLOCK_ORTHOGONALIZATION:
                # the two passes of the branch below, on the whole block
                for rep in range(2):
                    c, Hb = backend.project_rows_many(store, Hb, n)
                    if rep == 0:
                        Hu[:n, done:n] = backend.to_host(c)[:, :n].T
                left = (done, np.asarray(backend.to_host(Hb.conj() @ Hb.T)))
            elif residual:
                # two passes, as in add(): the remainder of a vector that
                # is already in the space is then rounding noise; the
                # first one gives the overlaps of Hu, as in add(). The
                # remainders stay on the backend, and only their Gram
                # matrix, block by block, comes to the host
                out = []
                for j, h in zip(range(done, n), Hb):
                    for rep in range(2):
                        c, h = backend.project_rows(store, h, n)
                        if rep == 0:
                            Hu[:n, j] = backend.to_host(c)[:n]
                    out.append(h)
                out = xp.stack(out)
                left = (done, np.asarray(backend.to_host(out.conj() @ out.T)))
            done = n
            break
        add(Hb, cols=np.arange(done, n))
        done = n
        del Hb
        if count > n:
            ends.append(count)
    Hq = _projected_matrix(Hu, count, dtype)
    if bounds is not None:
        bounds.extend(ends)
    if residual:
        if left is None:  # nothing leaves an exhausted space
            left = (count, np.zeros((0, 0)))
        return store, count, Hq, left
    return store, count, Hq


def projected_spectrum(ts, ops, nkry, residual=False, column=False):
    """Energies and operator matrices in the basis {|GS>} + the Ritz states
    of P(H-E0)P on the block Krylov space started from P O|GS> and
    P O^dagger|GS> for every operator in `ops`.

    ops: list of (W, Wdag) MPO-array pairs, the operator and its adjoint.
    Returns (e, mats): e[0] = 0 for the ground state and e[1:] the Ritz
    energies relative to E0, and for each operator the matrix
    mats[k][a,b] = <a|O_k|b> in that basis, in which the O_k|GS> column is
    exact and the tangent-tangent block is the projection P O_k P.

    With column=True only row and column 0 are built, <a|O_k|GS> and
    <GS|O_k|a>, and the tangent-tangent block is left at zero: what a sum
    over transitions out of the ground state reads (the second-order dI/dV),
    without the n applications of every O_k and the n x n overlaps the
    block costs. Everything else is the same code, so the column is the
    one of the full build, bit for bit.

    With residual=True a third entry gives, for every state of the basis,
    the residual norm ||(P(H-E0)P - e)|a>|| of block_krylov: zero for the
    ground state and for a Ritz state that is an eigenstate of P H P, and
    of the order of the distance to its neighbours for one that only
    stands for a group of eigenstates the Krylov space has not resolved."""
    b = [ts.project_operator(W) for W, _ in ops]  # P O|GS>
    bd = [ts.project_operator(Wd) for _, Wd in ops]  # P O^dagger|GS>
    store, n, Hq, (jl, R) = block_krylov(ts, b + bd, nkry, residual=True)
    ws, U = np.linalg.eigh(Hq)
    res = np.zeros(n + 1)
    if len(R):
        Ul = U[jl:, :]
        res[1:] = np.sqrt(np.abs(np.einsum("jf,jk,kf->f", Ul.conj(), R, Ul)))
    Uh = U.conj().T
    e = np.concatenate([[0.0], ws])
    def overlaps(v):  # <q_i|v> for the n basis vectors, on the host
        return backend.to_host(backend.row_overlaps(store, v, n))[:n]

    xp = backend.xp()
    # A real basis (a real state and H, real_starts) has a real U as well,
    # and there an operator that is a phase times a real one (S_y = i times
    # a real operator) is applied as the real one, with the phase put back
    # on the matrix: real arithmetic in every application, in the overlaps
    # and in the Ritz transform, and S_y comes out imaginary with exact
    # zeros (_exact_phase_form), the form conductance.py reads to run its
    # own sums in real arithmetic. A complex basis keeps complex arithmetic.
    real_basis = not np.issubdtype(np.dtype(store.dtype), np.complexfloating)
    mats = []
    for (W, Wd), bk, bdk in zip(ops, b, bd):
        Wc = compress_mpo(W)
        phase, Wc = real_up_to_phase(Wc) if real_basis else (1.0, Wc)
        op = ts.operator(Wc)
        M = np.zeros((n + 1, n + 1), dtype=complex)
        M[0, 0] = phase * ts.expectation(op)
        M[1:, 0] = Uh @ overlaps(ts.flat(bk))
        M[0, 1:] = (Uh @ overlaps(ts.flat(bdk))).conj()
        if not column:
            real = real_basis and not any(xp.iscomplexobj(x) for x in Wc)
            G = np.zeros((n, n), dtype=float if real else complex)  # <q_i|O|q_j>
            nb = ts.batch_size(op, dtype=store.dtype)
            for j0 in range(0, n, nb):  # the basis in stacks, not vector by vector
                j1 = min(n, j0 + nb)
                ys = ts.apply_many_flat(op, store[j0:j1])
                G[:, j0:j1] = _overlap_columns(store, ys, n)
                del ys
            M[1:, 1:] = phase * (Uh @ G @ U)
        if real_basis:
            M = _exact_phase_form(M, phase)
        mats.append(M)
    if residual:
        return e, mats, res
    return e, mats


def ritz_slopes(ts, store, n, U, Wd, cols=None):
    """The slope of every Ritz state of the basis store[:n] (the rows of
    block_krylov or lanczos), <alpha|D|alpha> - <GS|D|GS>, with D the
    operator of the MPO arrays Wd, and <GS|D|GS>. For D = dH/dx, the
    derivative of H with respect to a parameter x, this is the
    Hellmann-Feynman derivative of the Ritz energy w_alpha of P(H-E0)P,
    dw_alpha/dx, of a pole that is an eigenstate of H (adaptive
    broadening, docs/adaptive_broadening_plan.md, "The TASK side"). A Ritz
    vector y is an eigenstate of P(H-E0)P, not of H, and the tangent space
    moves with x through the ground state, so the slope differs from that
    of the level by a term of the order of the residual of the full H,
    ||(H - E0 - w) y||: the Krylov residual inside the tangent space plus
    the part of H y outside it, which the truncation of the state leaves
    and which no Krylov residual sees. On a Kondo spin in a field on 5
    Wilson sites, with the Krylov space exhausted (residual/|w| below
    1e-3), r of the Zeeman pole is that of dense ED (0.274) at the full
    bond dimension 32, and 0.281, 0.332, 0.366 and 0.455 at maxm 28, 24,
    20 and 16.

    U holds the Krylov coefficients of the Ritz vectors in its columns
    (the eigenvectors of the projected matrix), cols a selection of them
    (None: all). The Ritz vectors are formed on the backend, Y = U^T Q,
    and D is applied to them in stacks by apply_many_flat (P D P, the
    compressed form of projected_spectrum's tangent-tangent block, one
    application per Ritz vector); diag <y|P D P|y> = <y|D|y> since y is
    a tangent vector. Wd is used as it is (real when exactly real): a
    compression relative to the largest channel of a bond could drop the
    derivative of a deep Wilson hopping. Both numbers are of the order of
    the band and their difference of the order of the pole, so a low
    pole loses about eps (band/|w|) of its slope in double precision;
    with precision="single" the products run in float32 and a slope
    loses eps32 times the band, so the slopes of the low poles of a
    single tangent space are not to be trusted. Returns (slopes, d0), a
    real array with one slope per column and the float <GS|D|GS>."""
    xp = backend.xp()
    op = ts.operator(list(Wd))
    d0 = float(ts.expectation(op).real)
    U = np.asarray(U)
    if cols is not None:
        U = U[:, np.asarray(cols)]
    k = U.shape[1] if U.ndim == 2 else 0
    out = np.zeros(k)
    if k == 0 or n == 0:
        return out, d0
    Q = store[:n]
    nb = ts.batch_size(op, dtype=np.result_type(Q.dtype, U.dtype))
    for j0 in range(0, k, nb):
        j1 = min(k, j0 + nb)
        Y = xp.asarray(np.ascontiguousarray(U[:n, j0:j1].T)) @ Q # (b, N)
        DY = ts.apply_many_flat(op, Y)
        d = xp.sum(xp.conj(Y)*DY, axis=1)
        out[j0:j1] = np.real(np.asarray(backend.to_host(d)))
        del Y, DY
    return out - d0, d0


def ritz_vector(basis, u):
    """The Ritz vector with Krylov coefficients u, as a tangent vector;
    basis is (ts, store, m)."""
    ts, store, m = basis
    xp = backend.xp()
    c = np.zeros(store.shape[0], dtype=np.result_type(u.dtype, store.dtype))
    c[:m] = u
    return ts.unflat(xp.asarray(c) @ store)


def ritz_variances(basis, U):
    """two_site_variance of the Ritz vector of every column of U, in stacks
    of TangentSpace.batch_size, less where a site has more than two states:
    the sweep holds right halves of d-1 times the size of the environments
    that batch_size counts. basis is (ts, store, m)."""
    ts, xp = basis[0], backend.xp()
    d = max(a.shape[1] for a in ts.As)
    n = max(1, ts.batch_size(dtype=np.result_type(U.dtype, basis[1].dtype))
            // max(1, d - 1))
    out = [np.zeros(0)]
    for k in range(0, U.shape[1], n):
        out.append(ts.two_site_variances(xp.stack(
            [ts.flat(ritz_vector(basis, u)) for u in U[:, k:k + n].T])))
    return np.concatenate(out)


# The rounds of expand_rounds="auto" (docs/task_sketched_expansion_plan.md,
# "Rounds and the stop"). Round 1 is the expansion of expand_bonds; every
# later round feeds it, besides B|GS> and H b, with P^{2perp} H|alpha> of
# the RITZ_FEEDS Ritz vectors whose lines reach highest on es, the
# directions in which the poles that carry the curve are not yet
# eigenstates. The rounds stop when the curve on es moves by less than
# EXPAND_TOL of its peak between two rounds, when a round adds nothing, at
# EXPAND_MAX_ROUNDS, or before a round whose largest tangent space is above
# MAX_PADDED_DIMENSION. Measured on 16 sites (48 pairs of rounds where the
# state is not the limit), the change from round r to r+1 was 0.30 to 1.3
# times the error of round r, median 0.81, and the curve of round r+1 is
# better than that of round r; it is not an error bound, and it does not
# see the error of the state itself. RITZ_FEEDS = 8 is the choice of the
# measurements of the plan (1.1e-2 of the peak at 24 sites from maxm=16
# with expand_bonds=16 and five rounds, where plain TASK is 0.12 off).
EXPAND_TOL = 1e-2
EXPAND_MAX_ROUNDS = 8
RITZ_FEEDS = 8
# The stop of the rounds is EXPAND_TOL * min(1, k/EXPAND_FULL_BONDS) for
# expand_bonds=k. A round adds at most k directions per bond, and its
# change follows: on 16 sites of J1-J2 at maxm 16 one tolerance for every
# k certified curves 0.083 and 0.042 off ED at k = 1 and 2 (last changes
# 3.2e-3 and 5.5e-3), where k = 16 reaches 1.5e-4, and on 16 sites of
# Hubbard at maxm 32 curves 1.1e-2 to 1.7e-2 off at k = 1, 2, 4 after one
# round of Ritz feeds. Replayed on 27 runs of every round (12 and 16
# sites, J1-J2 and Hubbard, k = 1 to 16, both backends), the scaled
# tolerance certified no curve above max(1e-2, twice the best round of
# the run), against 5 for one tolerance, 3 for two changes in a row
# below it and 2 for a tolerance scaled by sqrt(k/16); it runs into the
# cap, and warns, on 3 runs within 1e-2. k = 16 and above are unchanged.
EXPAND_FULL_BONDS = 16

# The guard on the ground state of expand_rounds="auto". The rounds reach
# the exact spectrum of B on the truncated state, which is read against
# its energy E = <H>, above E0 by dE; every line moves by about dE, and
# dE = sigma^2/Delta, sigma^2 = <H^2> - <H>^2 the energy variance of the
# state (state_variance) and Delta the energy of the excitations mixed
# into it. dE is extensive like sigma^2, so the guard reads the variance
# of the whole state, not one per site. The spread of the poles
# (pole_spread) stands in for Delta, and the guard warns when
# state_error = sigma^2/(delta * spread) is above STATE_TOL. Measured
# against the exact spectrum of B on each state (J1-J2 and interleaved
# Hubbard chains at U = 2 and 8, 12 and 16 sites, maxm 4 to 32, delta
# 0.05 to 0.4, both backends, 244 cells), that error was 0.1 to 0.7
# times state_error, and every such error above 1e-2 of the peak had
# state_error above 0.0245; at 2e-2 none was silent and 19 of 163 curves
# below 1e-2 warned.
STATE_TOL = 2e-2

# The check of the Krylov space of the last round. When the rounds stop
# because a round adds nothing (the space holds the whole Hilbert space of
# a short chain, or the feeds are inside it) the change between rounds is
# 0 and certifies nothing, and the two-site variance of a pole is 0 in a
# complete space, so a Lanczos of nkry steps that has not converged the
# curve was silent: on 12 sites of the Hubbard chain at U = 8 ("python",
# delta = 0.05 and 0.1, nkry = 100) 1.2e-2 to 4.5e-2 of the peak off in 5
# of 30 calls, and at the floor of the state at nkry = 300.
# krylov_change compares the curve of the first KRYLOV_FRACTION of the
# Lanczos steps with that of all of them, at no cost (the leading block of
# the tridiagonal matrix), and the rounds warn naming nkry when it is
# above EXPAND_TOL. On those 5 calls it was 1.1e-2 to 4.8e-2, 0.9 to 1.1
# times the error; over 100 calls (J1-J2 and Hubbard at U = 2 and 8, 12
# and 16 sites, delta 0.05 and 0.1) it flagged 10 of the 61 curves below
# 1e-2 that the guard on the state leaves silent, each 1.6e-3 to 6.9e-3
# off where its floor is 3 to 2000 times lower, a Krylov error too. The
# first half of the steps instead flags 47 of them.
KRYLOV_FRACTION = 0.9


def _lorentzians(es, delta, ws):
    es = np.asarray(es, dtype=float)
    ws = np.asarray(ws, dtype=float)
    return delta / (np.pi * ((es[:, None] - ws[None, :]) ** 2 + delta ** 2))


def heaviest_poles(ws, wt, es, delta, n):
    """The indices of the n poles whose Lorentzians reach highest on es,
    largest first."""
    if len(ws) == 0:
        return np.zeros(0, dtype=int)
    share = (np.abs(np.asarray(wt))[None, :] * _lorentzians(es, delta, ws)).max(axis=0)
    return np.argsort(-share, kind="stable")[:int(n)]


def curve_change(y_old, y_new):
    """max|y_new - y_old| over max|y_new|: the change of a curve between
    two rounds, relative to its peak; 0 for a curve that vanishes."""
    top = float(np.max(np.abs(y_new))) if len(y_new) else 0.0
    if top == 0.0:
        return 0.0
    return float(np.max(np.abs(np.asarray(y_new) - np.asarray(y_old)))) / top


def state_variance(Ms, Ws):
    """(sigma^2, E) of the state of the site arrays Ms under the MPO Ws:
    E = <H> and sigma^2 = <H^2> - <H>^2 of the normalized state, exact.
    One sweep from the left carries the norm, <H> and <H^2>, the last
    through two layers of the MPO, at a cost N chi^3 D^2 d and a memory
    chi^2 D^2 (chi the bond of the state, D that of the MPO, d the site
    dimension). The gauge of Ms does not matter. Every array comes from
    backend.xp()."""
    xp = backend.xp()
    nrm = xp.ones((1, 1), dtype=complex)
    h1 = xp.ones((1, 1, 1), dtype=complex)
    h2 = xp.ones((1, 1, 1, 1), dtype=complex)
    for M, W in zip(Ms, Ws):
        M, W = backend.asarray(M), backend.asarray(W)
        Mc, Wc = xp.conj(M), xp.conj(W)
        # h2[a, w, v, a']: ket bond a, first and second layer w and v,
        # bra bond a'. W is (w_left, d_out, d_in, w_right) and conj(W),
        # with its two site legs read the other way, is H^dagger = H.
        X = xp.tensordot(h2, M, axes=(0, 0))              # w v a' s b
        X = xp.tensordot(X, W, axes=([0, 3], [0, 2]))     # v a' b t w'
        X = xp.tensordot(X, Wc, axes=([0, 3], [0, 1]))    # a' b w' u v'
        h2 = xp.tensordot(X, Mc, axes=([0, 3], [0, 1]))   # b w' v' b'
        Y = xp.tensordot(h1, M, axes=(0, 0))              # w a' s b
        Y = xp.tensordot(Y, W, axes=([0, 2], [0, 2]))     # a' b t w'
        h1 = xp.tensordot(Y, Mc, axes=([0, 2], [0, 1]))   # b w' b'
        nrm = xp.tensordot(xp.tensordot(nrm, M, axes=(0, 0)), Mc,
                           axes=([0, 1], [0, 1]))
    norm = backend.scalar(nrm[0, 0]).real
    energy = backend.scalar(h1[0, 0, 0]).real / norm
    square = backend.scalar(h2[0, 0, 0, 0]).real / norm
    return max(square - energy ** 2, 0.0), energy


def pole_spread(ws, wt):
    """The spread of the poles ws, their standard deviation weighted by
    |wt|; 0 for no weight."""
    ws = np.asarray(ws, dtype=float)
    a = np.abs(np.asarray(wt))
    total = float(np.sum(a))
    if total == 0.0:
        return 0.0
    mean = float(np.sum(a * ws)) / total
    return float(np.sqrt(np.sum(a * (ws - mean) ** 2) / total))


def krylov_change(res, es, delta, nkry, fraction=None):
    """The change of the curve of B^dag B on es at the broadening delta
    from the first fraction (KRYLOV_FRACTION) of the Lanczos steps of res,
    a poles() tuple of nkry steps, to all of them, relative to its peak
    (curve_change); 0 when the Lanczos stopped before nkry steps, its
    space being invariant. The curve of the first steps comes from the
    leading block of the tridiagonal matrix, rebuilt from the Ritz pairs."""
    ws, _, U, (store, m) = res
    if m <= nkry or m < 2:
        return 0.0
    frac = KRYLOV_FRACTION if fraction is None else float(fraction)
    h = max(1, int(m * frac))
    T = (U[:h, :] * ws[None, :]) @ U[:h, :].conj().T
    wh, Uh = np.linalg.eigh((T + T.conj().T) / 2)
    full = _lorentzians(es, delta, ws) @ np.abs(U[0, :]) ** 2
    part = _lorentzians(es, delta, wh) @ np.abs(Uh[0, :]) ** 2
    return curve_change(part, full)


def state_guard(Ms, Ws, ws, wt, delta):
    """The guard on the ground state of the rounds (STATE_TOL): a dict
    with "state_variance" (sigma^2 of the state, state_variance),
    "pole_spread" (pole_spread of the returned poles), "state_error"
    (sigma^2/(delta * max(spread, delta)), 0 when no pole has weight),
    "state_tol" and "state_ok" (state_error at most state_tol)."""
    sigma2, _ = state_variance(Ms, Ws)
    spread = pole_spread(ws, wt)
    if sigma2 == 0.0 or not np.any(np.abs(np.asarray(wt)) > 0.0):
        err = 0.0  # an exact state, or no curve to be off
    else:  # lines closer than delta are one line
        err = sigma2 / (float(delta) * max(spread, float(delta)))
    return dict(state_variance=sigma2, pole_spread=spread, state_error=err,
                state_tol=STATE_TOL, state_ok=bool(err <= STATE_TOL))


def expansion_rounds(ts, Wb, Wadag, nkry, es, delta, expand_bonds,
                     tol=None, max_rounds=None, before=None, work=None,
                     plain=None):
    """The rounds of expand_rounds="auto" on a tangent space ts that holds
    the first round (TangentSpace with expand_bonds): a Lanczos of nkry
    steps, the curve of its poles on es at the broadening delta, the
    RITZ_FEEDS Ritz vectors that reach highest on es fed to ts.expand
    next to B|GS> and H b, and again, until the curve moves by less than
    tol (EXPAND_TOL) times min(1, k/EXPAND_FULL_BONDS) of its peak, k =
    expand_bonds, a round adds nothing, max_rounds
    (EXPAND_MAX_ROUNDS) rounds are done, or the next round could pass
    MAX_PADDED_DIMENSION. The Lanczos that passes the stop is the result,
    and a round that adds nothing keeps the one before it, so no recursion
    runs twice. The price is that the Krylov basis of the old space is
    alive during the expansion; it goes before the next Lanczos.

    before, the curve on es of the space before the first round, is
    compared with that of the first round, which may then stop the rounds;
    without it the first round has nothing to be compared with. work, the
    floating-point operations the rounds may take (lanczos_work), stops
    them before a round that would pass it ("stop" is then "work"). With
    nkry None and plain, the info of poles() for the space of before, a
    round takes QUICK_STEPS of the steps only when that is what lets the
    next one fit: its Ritz vectors feed the expansion as well, and the last
    space is always converged. The change is then the one from the last
    converged curve, over both rounds.

    Returns (poles(), info): the poles() tuple of the last space, and a
    dict with "rounds" (the expansions that added directions, the first
    included), "changes" (the change of the curve after every round from
    the second that converged its Lanczos, 0.0 for a round that added
    nothing), "change" (the last
    one, None after one round), "converged" (the last change below the
    tolerance, "tol", scaled by k),
    "stop" ("tolerance", "nothing added", "rounds", "dimension" or "work"),
    "tol",
    "dimensions" (the tangent dimension after every round), "nkry" (the
    steps of the last Lanczos when nkry is None, which then takes as many
    as the curve needs), "krylov_change" (krylov_change of the last
    Lanczos), "krylov_error" (the bound of KrylovCheck on it) and "krylov_ok"
    (krylov_change at most tol). Every
    array comes from backend.xp(); only the poles, the weights and the
    curve are on the host."""
    tol = EXPAND_TOL if tol is None else float(tol)
    # a round moves the curve by about what its k directions per bond can
    # move it, so the stop is read against a tolerance that follows k
    tol_k = tol * min(1.0, check_expand_bonds(expand_bonds)
                      / float(EXPAND_FULL_BONDS))
    cap = EXPAND_MAX_ROUNDS if max_rounds is None else int(max_rounds)
    k = check_expand_bonds(expand_bonds)
    ops = [Wb] + ([] if Wadag is None else [Wadag])

    last = {}  # the report of the Krylov space of the last run

    def run(n):
        b = ts.project_operator(Wb)
        a = None if Wadag is None else ts.project_operator(Wadag)
        return poles(ts, b, n, a=a, info=last, es=es, delta=delta)

    def steps():
        return last["krylov"]["steps"] if nkry is None else int(nkry)

    def curve(res):
        return _lorentzians(es, delta, res[0]) @ np.asarray(res[1])

    def fits(room):
        shapes = [tuple(a.shape) for a in ts.As]
        return expanded_dimension(shapes, room) <= MAX_PADDED_DIMENSION

    def next_room():
        return expansion_bounds([tuple(a.shape) for a in ts.As], k)

    def quick(r):
        """The steps of this round when it is cut short, None otherwise"""
        room = next_room()
        if (full is None or work is None or r >= cap or not any(room)
                or not fits(room)):
            return None
        n = int(QUICK_STEPS * full["krylov"]["steps"])
        here, ahead, cut = (lanczos_work(ts.As, ts.Ws, m, x) for m, x in (
            (full["krylov"]["steps"], None), (full["krylov"]["steps"], room),
            (n, None)))
        return n if n > 0 and work - here < ahead <= work - cut else None

    # the report of the last converged Lanczos, for the rounds cut short
    full = dict(plain) if plain is not None and nkry is None else None
    info = dict(rounds=1, changes=[], change=None, converged=False,
                stop="rounds", tol=tol_k, dimensions=[ts.dimension()])
    y, res, short, grown = before, None, False, True
    for r in range(1, cap + 1):
        if r > 1:
            room = next_room()
            m = steps() if full is None else full["krylov"]["steps"]
            if (work is not None and any(room)
                    and lanczos_work(ts.As, ts.Ws, m, room) > work):
                info["stop"] = "work"
                break
            if not fits(room):
                info["stop"] = "dimension"
                break
            add = [0]
            if any(room):  # else every bond is at its bound
                ws, wt, U, (store, m) = res
                extra = [ritz_vector((ts, store, m), U[:, i])
                         for i in heaviest_poles(ws, wt, es, delta,
                                                 RITZ_FEEDS)]
                store = U = None
                add = ts.expand(k, ops, extra=extra)
                del extra
                ts.added = [x + y_ for x, y_ in zip(ts.added, add)]
                ts.repad()
            grown = sum(add) > 0
            if not grown and not short:  # the same space, so res stands
                info["changes"].append(0.0)
                info["change"] = 0.0
                info["stop"], info["converged"] = "nothing added", True
                break
            res = None  # the basis of the old space goes
            if grown:
                info["rounds"] = r
                info["dimensions"].append(ts.dimension())
        n = quick(r) if grown else None
        short = False
        if n is not None:
            res = run(n)
            work = work - lanczos_work(ts.As, ts.Ws, n)
            short = curve_change(full["leading"](n), curve(res)) >= tol_k
            if short:
                continue
        res = run(nkry)
        if work is not None:
            work = work - lanczos_work(ts.As, ts.Ws, steps())
        if full is not None:
            full = dict(last)
        y_new = curve(res)
        if y is not None:
            info["change"] = curve_change(y, y_new)
            info["changes"].append(info["change"])
        y = y_new
        if info["change"] is not None and info["change"] < tol_k:
            info["stop"], info["converged"] = "tolerance", True
            break
    info["nkry"] = steps()
    info["krylov_change"] = (  # 0 on an invariant space, whatever its size
        krylov_change(res, es, delta, steps())
        if last["krylov"]["error"] > 0.0 else 0.0)
    info["krylov_error"] = last["krylov"]["error"]
    info["krylov_ok"] = bool(info["krylov_change"] <= tol)
    return res, info


# The rounds that a call at the default keywords runs by itself
# (correlator_poles, remedy=). The projection of the resolvent on a space T
# leaves the error <rho_a|(z-H+E0)^-1|rho_b> of the curve, exactly, with rho
# = B|GS> - (z-H+E0)|x> the residual of the projected solution x at z = w +
# i delta, so |rho_a| |rho_b|/(pi delta) bounds it at every w. On a line of
# one pole that is share * variance / delta^2 of the peak (taskdmrg.ROUNDS_ERROR
# starts the rounds), the share being the height of the line over the peak,
# and the weight of B|GS> outside of T adds to it: a missing part above
# AUTO_MISSING starts them too. AUTO_BONDS is their expand_bonds. The rounds
# take at most AUTO_WORK floating-point operations or AUTO_FACTOR times
# those of the plain call, whichever is larger.
AUTO_MISSING = 1e-6
AUTO_BONDS = 16
AUTO_WORK = 5e10
AUTO_FACTOR = 4.0
# The share of the Lanczos steps of a round that is cut short because the
# next round fits only then (expansion_rounds). Hubbard chain of 10 sites,
# U = 4, maxm 64, delta = 0.1, against ED: one converged round leaves 1.8e-2
# of the peak, a short one before it 3.3e-3, at 4.6 in place of 2.7 times the
# work of the plain Lanczos, that one counted; 7.2e-2 and 3.1e-2 on 12 sites, at
# 5.2 and 3.0 times. 0.35 and 0.5 give the same, and one round of 32 directions
# per bond 1.5e-2 at 3.7 times.
QUICK_STEPS = 0.4


def lanczos_work(As, Ws, nkry, room=None):
    """An estimate of the floating-point operations of a Lanczos of nkry
    steps in the tangent space of the isometries As under the MPO Ws, with
    room[l] more directions on bond l: the four products of one application
    of H at every site and the reorthogonalization, twice per step."""
    real = not any(np.iscomplexobj(np.zeros(0, dtype=x.dtype))
                   for x in list(As) + list(Ws))
    add = [0] + (list(room) if room is not None else [0] * (len(As) - 1)) + [0]
    tot = 0.0
    for l, (A, W) in enumerate(zip(As, Ws)):
        a, d, b = A.shape
        a, b, w = a + add[l], b + add[l + 1], max(W.shape[0], W.shape[-1])
        tot += 8.0 * a * d * b * (a + b) * w + 8.0 * nkry * a * d * b
    return tot * nkry * (1.0 if real else 4.0)


def residual_bounds(ts, res, Wb, Wadag, es, delta):
    """|rho_a(z)| |rho_b(z)|/(pi delta) at z = w + i delta for every w of es:
    a bound of the error that the projection on ts leaves on the curve
    there, in the units of the curve. rho_b = B|GS> - (z-H+E0)|x> is the
    residual of the solution x of the poles res, and rho_a that of
    A^dagger|GS>. Only their two-site part outside of ts is computed, at two
    two-site sweeps per w and operator. The part inside is what the Lanczos
    did not reach: KrylovCheck reads it, and no larger space cures it."""
    _, _, U, (store, m) = res
    ws = np.asarray(res[0], dtype=float)
    out = np.zeros(len(es))
    if m == 0:
        return out
    plain = getattr(ts, "ts", ts)  # the tangent space of a StateAndTangent
    xp = backend.xp()
    norms = []
    for W in [Wb] + ([] if Wadag is None else [Wadag]):
        b = ts.project_operator(W)
        flat = ts.flat(b)
        c = U.conj().T @ backend.to_host(
            backend.row_overlaps(store, flat, m))[:m]
        outside = list(plain._state_reduced(plain.operator(W)))
        out_h = (list(plain._state_reduced((ts.Ws, ts.LH, ts.RH)))
                 if plain is not ts else None)
        norms.append([])
        for w in es:
            z = w + 1j * delta
            x = ritz_vector((ts, store, m), U @ (c / (z - ws)))
            tot = 0.0
            T = x if out_h is None else x[1:]
            for l, y in enumerate(plain._two_site_reduced(
                    [t[None] for t in T])):
                y = y[0] + outside[l]
                if out_h is not None:
                    y = y + x[0][0] * out_h[l]
                tot += float(xp.vdot(y, y).real)
            norms[-1].append(np.sqrt(tot))
    return np.array(norms[0]) * np.array(norms[-1]) / (np.pi * delta)


def _remedy(ts, res, Wb, Wadag, nkry, es, delta, plain):
    """The rounds of expansion_rounds from the poles res of the plain space
    ts, whose curve is in doubt: a first expansion by AUTO_BONDS fed by the
    RITZ_FEEDS heaviest poles as well, then the rounds, inside the work of
    AUTO_WORK and AUTO_FACTOR. (res, info): the poles of the last space and
    the certificate, with "automatic" True and "rounds" 0 when no round
    fits or nothing can be added. plain is the info of poles() on res, whose
    number of Lanczos steps counts the work."""
    ws, wt, U, (store, m) = res
    steps = plain["krylov"]["steps"]
    info = dict(rounds=0, changes=[], change=None, converged=False,
                stop="nothing added", tol=EXPAND_TOL, nkry=int(steps),
                dimensions=[ts.dimension()], krylov_change=0.0,
                krylov_ok=True, automatic=True)
    shapes = [tuple(a.shape) for a in ts.As]
    room = expansion_bounds(shapes, AUTO_BONDS)
    work = max(AUTO_WORK, AUTO_FACTOR * lanczos_work(ts.As, ts.Ws, steps))
    if not any(room):
        return res, info
    if (lanczos_work(ts.As, ts.Ws, steps, room) > work
            or expanded_dimension(shapes, room) > MAX_PADDED_DIMENSION):
        info["stop"] = "work"
        return res, info
    ops = [Wb] + ([] if Wadag is None else [Wadag])
    y = _lorentzians(es, delta, ws) @ np.asarray(wt)
    extra = [ritz_vector((ts, store, m), U[:, i])
             for i in heaviest_poles(ws, wt, es, delta, RITZ_FEEDS)]
    add = ts.expand(AUTO_BONDS, ops, extra=extra)
    if sum(add) == 0:
        ts.repad()
        return res, info
    ts.added = [p + q for p, q in zip(ts.added, add)]
    ts.repad()
    res, out = expansion_rounds(ts, Wb, Wadag, nkry, es, delta, AUTO_BONDS,
                                before=y, work=work, plain=plain)
    out["automatic"] = True
    return res, out


def correlator_poles(Ms, Ws, Wb, Wadag=None, nkry=100, variance=False,
                     pad_bonds=None, expand_bonds=None, expand_rounds=1,
                     es=None, delta=None, rounds_info=None, Wd=None,
                     slope_info=None, eigenstate=True, remedy=None,
                     krylov_info=None):
    """The poles of <GS|A delta(w-H+E0) B|GS> from site arrays alone: Ms
    the ground-state MPS, Ws the Hamiltonian MPO, Wb the MPO of B and Wadag
    that of A^dagger (None when A = B^dagger). Shared by every backend that
    can export its site tensors. Returns (w, weights, variances, dim), the
    variances None unless variance=True. variance may also be a function
    select(w, weights) -> boolean mask of the poles: the variance is then
    computed for those poles only and is NaN for the others, at the cost
    of one Ritz vector and one two-site sweep per selected pole.
    pad_bonds (None, an int or "full")
    pads the bonds of the MPS first, see the module docstring; dim is then
    the dimension of the padded tangent space. expand_bonds (None or an
    int) adds at most that many directions per bond from the two-site
    discarded space of B|GS> and A^dagger|GS> instead (module docstring,
    "Expanded bonds"), repeated up to expand_rounds times.

    With es and delta, the curve the poles are read on, nkry=None takes as
    many Lanczos steps as that curve needs, and the dict krylov_info gets
    the report of KrylovCheck on the space of the plain route.

    expand_rounds="auto" runs expansion_rounds, which needs that curve too. Its certificate goes into the dict
    rounds_info, when one is given, with the guard on the ground state
    (state_guard, STATE_TOL) and "warning", None here, which the caller
    that warns fills in.

    Wd (None by default), the MPO arrays of dH/dx, adds the slope of
    every pole to the dict slope_info: "slope", dw/dx of each Ritz energy
    (ritz_slopes), "residual", the residual norm of each Ritz vector
    (poles), "d0", <GS|dH/dx|GS>, "seconds", the time of the slopes, and
    "krylov_seconds", that of the tangent space and the Lanczos before
    them. Not with expand_rounds="auto".

    remedy (None by default), a function of the poles, their weights and
    the selected variances (variance= has to be a function then), returns
    (doubt, zs, limit): the curve is in doubt when doubt is True or when
    residual_bounds is above limit at one of the frequencies zs. The rounds
    of expansion_rounds then run from the plain space (_remedy) and their
    result replaces it, with the certificate in rounds_info.

    eigenstate=False says that the state of Ms is not an eigenstate of H:
    the recursion then runs in the space of the state and its tangent
    space (StateAndTangent), and the poles hold the whole of <A B>, with
    no elastic term to add. The slopes are not defined there."""
    ops = [Wb] + ([] if Wadag is None else [Wadag])
    if not eigenstate and Wd is not None:
        raise ValueError("correlator_poles: the slopes (Wd) need an "
                         "eigenstate of H")
    auto = auto_rounds(expand_rounds)
    if auto and (es is None or delta is None):
        raise ValueError("expand_rounds=\"auto\" stops on the change of the "
                         "curve on es at the broadening delta; pass es= and "
                         "delta=")
    if auto and Wd is not None:
        raise ValueError("correlator_poles: the slopes (Wd) are not taken "
                         "with expand_rounds=\"auto\"")
    import time
    t_krylov = time.perf_counter()
    ts = TangentSpace(Ms, Ws, pad_bonds=pad_bonds, expand_bonds=expand_bonds,
                      expand_ops=ops if eigenstate else ops + [Ws],
                      expand_rounds=expand_rounds)
    if not eigenstate:
        ts = StateAndTangent(ts)
    if auto:
        (ws, weights, U, (store, m)), info = expansion_rounds(
            ts, Wb, Wadag, nkry, es, delta, expand_bonds)
        info.update(state_guard(Ms, Ws, ws, weights, delta))
        if not eigenstate:  # the state is given, so it has no error
            info.update(state_error=0.0, state_ok=True)
        info["warning"] = None
        if rounds_info is not None:
            rounds_info.update(info)
    else:
        b = ts.project_operator(Wb)
        a = None if Wadag is None else ts.project_operator(Wadag)
        pinfo = {}
        ws, weights, U, (store, m) = poles(ts, b, nkry, a=a, info=pinfo,
                                           es=es, delta=delta)
        if krylov_info is not None:
            krylov_info.update(pinfo.get("krylov", {}))
    if Wd is not None:
        t0 = time.perf_counter()
        sl, d0 = ((np.zeros(0), 0.0) if m == 0 else
                  ritz_slopes(ts, store, m, U, Wd))
        if slope_info is not None:
            slope_info.update(slope=sl, residual=pinfo["residual"], d0=d0,
                              seconds=time.perf_counter() - t0,
                              krylov_seconds=t0 - t_krylov)
    def selected(ws, weights, U, store, m):
        sel = np.zeros(len(ws), dtype=bool)
        if m > 0:
            sel = np.asarray(variance(ws, weights), dtype=bool)
        out = np.full(len(ws), np.nan)
        if np.any(sel): # U is None when the start is zero, with no pole
            out[sel] = ritz_variances((ts, store, m), U[:, sel])
        return out

    var = None
    if callable(variance):
        var = selected(ws, weights, U, store, m)
        doubt, bounds = False, None
        if remedy is not None:
            doubt, zs, limit = remedy(ws, weights, var)
            if not doubt and len(zs):
                bounds = residual_bounds(
                    ts, (ws, weights, U, (store, m)), Wb, Wadag, zs, delta)
                doubt = np.max(bounds) > limit
        if doubt:
            res, info = _remedy(ts, (ws, weights, U, (store, m)), Wb, Wadag,
                                nkry, es, delta, pinfo)
            if info["rounds"]:
                ws, weights, U, (store, m) = res
                var = selected(ws, weights, U, store, m)
            if bounds is not None and not info["converged"]:
                # no variance that was read says so: the caller warns on it
                if info["rounds"]:
                    bounds = residual_bounds(
                        ts, (ws, weights, U, (store, m)), Wb, Wadag, zs,
                        delta)
                info["residual"] = (float(zs[np.argmax(bounds)]),
                                    float(np.max(bounds)))
            info.update(state_guard(Ms, Ws, ws, weights, delta))
            if not eigenstate:
                info.update(state_error=0.0, state_ok=True)
            info["warning"] = None
            if rounds_info is not None:
                rounds_info.update(info)
    elif variance and m > 0:
        var = ritz_variances((ts, store, m), U)
    return ws, weights, var, ts.dimension()


def spectrum_from_arrays(Ms, Ws, ops, nkry, pad_bonds=None,
                         expand_bonds=None, expand_rounds=1, residual=False,
                         column=False):
    """projected_spectrum from site arrays: ops is a list of (MPO of O,
    MPO of O^dagger). Returns (e, mats, dim), and with residual=True the
    residual norm of every state as a fourth entry. pad_bonds and
    expand_bonds as in correlator_poles; the expansion is fed by every O
    and O^dagger. column=True builds row and column 0 only
    (projected_spectrum). expand_rounds="auto" is refused: its stop reads
    the curve of one correlator, which a spectrum does not have."""
    check_rounds_without_curve(expand_rounds, "spectrum_from_arrays")
    ts = TangentSpace(Ms, Ws, pad_bonds=pad_bonds, expand_bonds=expand_bonds,
                      expand_ops=[W for pair in ops for W in pair],
                      expand_rounds=expand_rounds)
    e, mats, res = projected_spectrum(ts, ops, nkry, residual=True,
                                      column=column)
    if residual:
        return e, mats, ts.dimension(), res
    return e, mats, ts.dimension()
