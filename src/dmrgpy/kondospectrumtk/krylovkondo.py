"""The thermal third-order Kondo spectrum from Krylov spaces of the low-lying
states, with no full diagonalization (get_kondo_spectrum(mode="ED",
submode="KRYLOV")).

The sums of conductance.py run over initial states i, final states f and
intermediate states m. The initial states carry the Boltzmann weight, so
only the lowest ones matter: they are found with a sparse eigensolver, and
k is raised until the relative weight of the last one is below p_cut. The
states f and m enter through the matrix elements <f|S_a|i> and
<m|S_c|i> of the spin of the tip site, so for each initial state they lie
in the smallest H-invariant space that holds S_x|i>, S_y|i> and S_z|i>.
A block Krylov space started from the three vectors together is that
space once it is exhausted, and the Ritz states of H in it are then exact
eigenstates. The middle vertex <f|S_b|m> is taken between two such
states, which is exact for them.

One block, not three Lanczos spaces. When H conserves Sz, S+|i>, S-|i>
and Sz|i> lie in different sectors and three separate Krylov spaces are
orthogonal. With a field that breaks Sz conservation they overlap, and
three separate sets of Ritz states count the shared directions two or
three times; this gave errors of order one in the project this route comes
from. The block space is orthonormalized as a whole (two passes of
reorthogonalization against every earlier block, then an SVD that drops
the dependent directions), so every direction is counted once. When H does
conserve S^z_tot, the initial state and the three starts are put exactly on
their sectors before the recursion (KrylovKondoSpectrum._start_block): the
roundoff an eigensolver leaves in other sectors, about 1e-14, is not below
DROP_TOL once the sectors are spanned, and it would keep the space growing
past its exhausted size.

An initial state of definite S^z_tot = m then has a block space that is the
direct sum of three single-vector spaces, from S-|i>, Sz|i> and S+|i> in the
sectors m-1, m and m+1, and KrylovKondoSpectrum._sector_spectrum builds it
that way, on the blocks of H between the states of each sector. The three
recursions run side by side, with the budget of 3*nkry states, the drop
threshold and the residual stop of the one block, so this is the same space.
Every other initial state (a field that breaks S^z_tot, a mixture of sectors
in a degenerate level) takes the one block on the whole Hilbert space.

The initial state is projected out of the starting block, and the space
stays orthogonal to it. So [i] + Ritz states is an orthonormal basis with
i at its own energy, and for each initial state the code builds an object
with the six fields that conductance.py reads (e, p one-hot on i, Sx, Sy,
Sz in that basis, T, kB, dim), the way taskkondo.TaskKondoSpectrum does,
and calls the second-order, third-order Kondo and potential-interference
sums unchanged. The total is their sum with the Boltzmann weights, since
every term is linear in the populations. The elastic transition and the
transitions to states degenerate with i are in the basis: an eigenstate
other than i is reached through the Ritz states.

The route comes from a project on 1T-TaSe2 (2026-11), where it was
checked against full ED; the checks here are in
tests/test_kondo_krylov.py and docs/new_methods/kondo_krylov_thermal/
README.md. It is third order only: the leading-log flow sums over
products of spin operators between any two states and needs the full
eigenbasis.
"""
import numpy as np
import scipy.sparse as sp

from . import conductance
from ..algebra import algebra

# The relative Boltzmann weight below which an initial state is dropped.
# Every term is linear in the weights, so the dropped states change dI/dV
# by about their total weight.
P_CUT = 1e-8
# Up to this dimension the initial states come from a dense eigh of the
# whole Hamiltonian, which is exact and complete; above it from eigsh.
DENSE_DIM = 1024
# When eigsh would need more than a third of the states, the dense eigh is
# done up to this dimension, and the call raises above it.
DENSE_MAX = 16384
# eigsh starts with this many states and raises k by 1.6 until the last one
# is below p_cut (or above the ground manifold at T=0).
K0 = 32
# A direction of a Krylov block is kept when its singular value, after the
# projection on the earlier blocks, is above this fraction of the largest
# column norm of the block before the projection.
DROP_TOL = 1e-9
# Matrices with an imaginary part below this fraction of their largest
# entry are taken as real.
REAL_TOL = 1e-13
# With tol set (opt-in, see KrylovKondoSpectrum), the Krylov space of an
# initial state stops before 3*nkry states once the Ritz residual r of every
# Ritz state that can still be an open final state is below tol times
# onenorm(H). The window of open final states is that of
# conductance._final_states, an energy at most E_i + max|eV|, plus
# conductance.THETA_CUT kT at T>0, and a Ritz state counts when its energy
# minus r is in it: a Ritz value lies above the eigenvalue it approaches and
# has an eigenvalue of H within r, so a final state of the window can still
# sit under a Ritz value above it. A check is a
# diagonalization of the Krylov matrix, so it is made after CHECK_EVERY
# blocks, and then each time the space has grown by CHECK_EVERY blocks and
# by the factor CHECK_GROWTH, or by a factor 2 while fewer than half of the
# states of the window are converged (a wide window, where the stop does not
# come before the space is exhausted): the checks then cost a few
# diagonalizations of the final size.
CHECK_EVERY = 10
CHECK_GROWTH = 1.25
# When H conserves S^z_tot, an initial state counts as of definite S^z_tot
# when the norm of its part outside the sector of its largest component is
# below this (the state being normalized), and a start S_a|i> is put on the
# sectors S_a reaches when it loses at most this fraction of its norm there.
# What is removed is the roundoff of the eigensolver (1.8e-14 on a 12-spin
# chain), and it moves the sums at its square.
SECTOR_LEAK = 1e-10
# Two values of S^z_tot are the same sector below this difference (they are
# multiples of 1/2).
SZ_LABEL_TOL = 1e-9


class StateSpectrum():
    """One initial state (row 0) and the Ritz states of its Krylov space,
    in the shape of edkondo.KondoSpectrum: e (energies relative to the
    initial state), p (one-hot on row 0), Sx/Sy/Sz [a,b] = <a|S|b>, T, kB,
    dim. residual is the norm ||(H - e_a)|a>|| of each Ritz state (0 for
    row 0 up to the accuracy of the eigensolver)."""
    def __init__(self, e, S, T, kB, residual):
        self.e = np.asarray(e, dtype=float)
        self.dim = len(self.e)
        self.p = np.zeros(self.dim)
        self.p[0] = 1.
        self.Sx, self.Sy, self.Sz = S
        self.T = float(T)
        self.kB = kB
        self.residual = residual


def _is_real(M):
    if sp.issparse(M):
        data = np.asarray(M.tocoo().data)
    else:
        data = np.asarray(M).ravel()
    if data.size == 0 or not np.iscomplexobj(data):
        return True
    return bool(np.max(np.abs(data.imag)) <= REAL_TOL*max(np.max(np.abs(data)), 1e-300))


def _as_real(M):
    if sp.issparse(M):
        M = M.tocsr()
        return sp.csr_matrix((np.real(M.data), M.indices, M.indptr), shape=M.shape)
    return np.real(M)


def _same(A, B):
    """Whether two matrices are equal entry by entry (sparse or dense)."""
    if sp.issparse(A) or sp.issparse(B):
        D = sp.csr_matrix(A) - sp.csr_matrix(B)
        return D.nnz == 0 or not np.any(D.data)
    return bool(np.array_equal(np.asarray(A), np.asarray(B)))


def onenorm(H):
    """The 1-norm of H (largest column sum of |H|), a bound of its
    spectral radius, so 2*onenorm(H) bounds the width of the spectrum."""
    if sp.issparse(H):
        return float(abs(H).sum(axis=0).max())
    return float(np.max(np.sum(np.abs(H), axis=0)))


def low_states(H, kT, p_cut=P_CUT, tol_degenerate=0.):
    """(E, V): the lowest eigenpairs of H, sorted, enough of them that the
    last one has a relative Boltzmann weight exp(-(E-E0)/kT) below p_cut at
    kT>0, or lies above E0 + tol_degenerate at kT=0. Dense eigh up to
    DENSE_DIM, eigsh with k raised by 1.6 otherwise; when eigsh would need
    more than a third of the states, dense eigh up to DENSE_MAX, and a
    ValueError above it. Every state below the last one is
    returned, so a degenerate level is never cut in two, as long as eigsh
    finds its multiplicity."""
    dim = H.shape[0]

    def done(w):
        if kT > 0.:
            return (w[-1] - w[0])/kT > np.log(1./p_cut)
        return w[-1] - w[0] > tol_degenerate

    if dim > DENSE_DIM:
        k = min(K0, dim - 2)
        while k <= dim//3:
            w, v = algebra.hermitian_edge(H, k=k)
            if done(w):
                return w, v
            k = int(1.6*k) + 1
        if dim > DENSE_MAX:
            raise ValueError(
                "get_kondo_spectrum(submode=\"KRYLOV\"): more than a third of "
                "the %d states carry a Boltzmann weight above p_cut=%g at this "
                "temperature, and a dense diagonalization of that size is not "
                "done; raise p_cut or lower T" % (dim, p_cut))
    Hd = H.toarray() if sp.issparse(H) else np.asarray(H)
    return np.linalg.eigh(Hd)


def initial_states(H, kT, p_cut=P_CUT, degeneracy_tol=1e-9):
    """(E, V, w): the initial states and their weights, normalized to 1. At
    kT>0 the states with exp(-(E-E0)/kT) > p_cut, with Boltzmann weights;
    at kT=0 the states within degeneracy_tol*2*onenorm(H) of the lowest
    one, with equal weights (the T->0+ limit, as edkondo.KondoSpectrum,
    whose tolerance is relative to the full width of the spectrum, which
    2*onenorm(H) bounds)."""
    tol = degeneracy_tol*2.*onenorm(H)
    E, V = low_states(H, kT, p_cut, tol)
    x = E - E[0]
    if kT > 0.:
        keep = np.exp(-x/kT) > p_cut
        w = np.exp(-x[keep]/kT)
    else:
        keep = x <= tol
        w = np.ones(int(np.sum(keep)))
    return E[keep], V[:, keep], w/np.sum(w)


class _KrylovSpace():
    """One block Krylov space of H from the columns of starts, orthogonal to
    psi (None: nothing to project), grown one block at a time by
    _grow_spaces; see block_krylov for the recurrences. V is the block to
    orthogonalize next, B the one that orth() kept of it, and W the part of
    H@(last block) outside the space, before the DROP_TOL cut."""
    def __init__(self, H, starts, psi, cap):
        dim = starts.shape[0]
        dtype = np.result_type(H.dtype, starts.dtype,
                               starts.dtype if psi is None else psi.dtype)
        self.H, self.psi, self.V = H, psi, starts
        # the complement of psi holds dim - 1 directions
        self.size = min(cap, dim if psi is None else dim - 1)
        self.Q = np.empty((dim, self.size), dtype=dtype, order="F")
        self.Hk = np.zeros((self.size, self.size), dtype=dtype)
        self.n = self.k = 0 # columns of the space and of its last block
        self.first = None # the starts in the first block of the space

    def scale(self):
        """The largest column norm of the block to orthogonalize"""
        return float(np.max(np.linalg.norm(self.V, axis=0))) if self.V.size else 0.

    def orth(self, scale):
        """V projected on the complement of psi and of the space: the
        directions kept (singular value above DROP_TOL of scale), their mask
        and the factor s Vh of the SVD before the cut. The coefficients on
        the space are the last column block of Hk."""
        V, n = self.V, self.n
        if scale == 0.:
            self.B, self.keep = V[:, :0], np.zeros(0, dtype=bool)
            self.W = np.zeros((0, V.shape[1]))
            return
        Qn = self.Q[:, :n]
        c = np.zeros((n, V.shape[1]), dtype=self.Hk.dtype)
        for _ in range(2):
            if self.psi is not None:
                V = V - np.outer(self.psi, self.psi.conj() @ V)
            d = Qn.conj().T @ V
            V = V - Qn @ d
            c += d
        U, s, Vh = np.linalg.svd(V, full_matrices=False)
        self.keep = s > DROP_TOL*scale
        self.B, self.W = U[:, self.keep], s[:, None]*Vh
        if n: self.Hk[:n, n-self.k:n] = c

    def open(self):
        """Whether the space has a next block"""
        return 0 < self.B.shape[1] <= self.size - self.n

    def take(self):
        """Append the block B, and set H@B as the one to orthogonalize"""
        n, k = self.n, self.B.shape[1]
        if n: # coupling of the new block to the previous one
            self.Hk[n:n+k, n-self.k:n] = self.W[self.keep]
        else:
            self.first = self.W[self.keep]
        self.Q[:, n:n+k] = self.B
        self.n, self.k = n + k, k
        self.V = self.H @ self.B

    def ritz(self):
        """(theta, y, residual) of the space so far"""
        n = self.n
        if n == 0:
            return np.zeros(0), np.zeros((0, 0)), np.zeros(0)
        Hk = self.Hk[:n, :n]
        theta, y = np.linalg.eigh((Hk + Hk.conj().T)/2.)
        return theta, y, np.linalg.norm(self.W @ y[n-self.k:], axis=0)


def _log_sum(spaces, out, logs):
    """sum_m |<m|S|i>|^2 ln|x - theta_m| at the energies x of logs = (x,
    width, tol), over the Ritz states of all the spaces (out holds
    their ritz()): the Kondo logs that the intermediate states m of the third
    order feed, with the width of F0 as the cut of the log"""
    xs, width, _ = logs
    total = np.zeros(len(xs))
    for s, (theta, y, _) in zip(spaces, out):
        if s.first is None: continue
        w = np.sum(np.abs(y[:s.first.shape[0]].conj().T @ s.first)**2, axis=1)
        total += 0.5*np.log((xs[:, None] - theta)**2 + width**2) @ w
    return total


def _grow_spaces(spaces, cap, tol=None, top=None, logs=None):
    """Grow Krylov spaces that are orthogonal to each other side by side, a
    block of each at a time, up to cap states in all, and return ritz() of
    each. They stop together, by the rule of block_krylov on the states of
    all of them, and the DROP_TOL cut reads the largest column of all: this
    is the recursion of one block that holds every start. With logs = (x,
    width, tol) they also wait until _log_sum changes by less than tol of
    itself between two checks."""
    def orth(group):
        scale = max(s.scale() for s in group)
        for s in group: s.orth(scale)

    def ready():
        """The spaces with a next block, none when the blocks pass cap"""
        group = [s for s in spaces if s.open()]
        total = sum(s.n for s in spaces) + sum(s.B.shape[1] for s in group)
        return group if total <= cap else []

    orth(spaces)
    nblocks, check = 0, CHECK_EVERY # blocks so far, and the count at the next check
    group = ready()
    last = None # the logs at the check before
    while group:
        for s in group: s.take()
        orth(group)
        nblocks += 1
        group = ready()
        if tol is not None and nblocks >= check and group:
            out = [s.ritz() for s in spaces]
            theta = np.concatenate([o[0] for o in out])
            r = np.concatenate([o[2] for o in out])
            # a Ritz state is in the window when its residual interval
            # reaches it: a Ritz value above top can still have a final
            # state of the window under it, and the stop waits for it
            win = r if top is None else r[theta - r <= top]
            converged = 1. if win.size == 0 else float(np.mean(win < tol))
            settled = True
            if logs is not None:
                new, old = _log_sum(spaces, out, logs), last
                settled = old is not None and bool(
                    np.max(np.abs(new - old)) <= logs[2]*np.max(np.abs(new)))
                last = new
            if converged == 1. and settled:
                return out
            growth = CHECK_GROWTH if converged >= 0.5 else 2.
            check = max(nblocks + CHECK_EVERY, int(np.ceil(growth*nblocks)))
    return [s.ritz() for s in spaces]


def block_krylov(H, starts, psi, nkry, tol=None, top=None, logs=None):
    """(theta, y, Q, residual): the Ritz values of H in the block Krylov
    space started from the columns of starts, orthogonal to psi, of
    dimension at most 3*nkry, and the Ritz vectors as Q @ y, with Q the
    orthonormal Krylov basis (Q @ y is not formed: state_spectrum works in
    Krylov coordinates). Each new block H@B is projected twice on psi and
    on the whole space so far (block Gram-Schmidt, two passes, one product
    with Q per pass), and an SVD keeps its directions with a singular value
    above DROP_TOL of its largest column norm; the space stops growing when
    a block is empty (the space is exhausted) or would pass 3*nkry columns.

    Hk = Q^H H Q is read off the same recurrence, so H@Q is never formed:
    H B_j = psi a + Q c + U s Vh, with c the sum of the coefficients of the
    two passes (column block j of Hk) and s Vh, on the directions kept, the
    coupling of the next block to B_j. residual is ||(H - theta_k) Q y_k||
    from the same relation, H Q = Q Hk + W E^T, with W = U s Vh the part of
    H@B outside the space for the last block B, taken before the DROP_TOL
    cut: the norm of s Vh times the rows of y_k on the last block. The
    directions DROP_TOL dropped from earlier blocks are not in it (below
    DROP_TOL of the scale of H).

    tol (absolute; None, the default, for no stop): the space also stops
    when every Ritz state whose energy minus its residual is at most top
    (None: every Ritz state) has a residual below tol, checked on the
    schedule of CHECK_EVERY and CHECK_GROWTH; when no Ritz state reaches
    top, nothing is waited for and the check stops. Hk[:n, :n] is complete
    once the coefficients of the last block are in, so a check is one eigh
    of the matrix a stop returns, and the result is then the one of a fixed
    size equal to the size it stopped at. logs: see _grow_spaces."""
    space = _KrylovSpace(H, starts, psi, 3*nkry)
    (theta, y, residual), = _grow_spaces([space], 3*nkry, tol=tol, top=top,
                                         logs=logs)
    return theta, y, space.Q[:, :space.n], residual


def _project(M, psi, Q, y):
    """<a|M|b> on the basis [psi, Q y_1, Q y_2, ...], from M Q in Krylov
    coordinates: one product of the size of Q^H M Q and two small
    rotations by y, instead of forming Q y."""
    Mpsi = M @ psi
    if Q.shape[1] == 0: # the spin annihilates psi
        return np.array([[psi.conj() @ Mpsi]])
    MQ = M @ Q
    QH = Q.conj().T
    yH = y.conj().T
    n = y.shape[1]
    dtype = np.result_type(MQ.dtype, Mpsi.dtype, y.dtype)
    out = np.empty((n + 1, n + 1), dtype=dtype)
    out[0, 0] = psi.conj() @ Mpsi
    out[0, 1:] = (psi.conj() @ MQ) @ y
    out[1:, 0] = yH @ (QH @ Mpsi)
    out[1:, 1:] = yH @ (QH @ MQ) @ y
    return out


def _total_spin(chain, edobj, name):
    """The sparse matrix of the total spin sum_j S^a_j, name "Sx", "Sy"
    or "Sz"."""
    ops = getattr(chain, name)
    tot = ops[0]
    for j in range(1, len(ops)):
        tot = tot + ops[j]
    M = edobj.get_operator(tot)
    return sp.csr_matrix(M) if not sp.issparse(M) else M.tocsr()


# The commutator [H, S^a_tot] counts as zero below this fraction of
# onenorm(H)*onenorm(S^a_tot), on a random state.
SU2_TOL = 1e-10


class SU2Error(ValueError):
    """A check of the SU(2) reduction failed: su2=True raises it, and
    su2=None takes the full sum instead."""


def su2_initial_states(chain, H, kT, p_cut=P_CUT, degeneracy_tol=1e-9):
    """(E, V, w, S): one member of each spin multiplet among the initial
    states, the one at S^z_tot=0 for an integer total spin and at
    S^z_tot=+1/2 for a half-integer one (every multiplet has exactly one
    member there, also when both kinds occur, as in a spinful fermion
    chain with no Nf sector), with the weight (2S+1) exp(-(E-E0)/kT), normalized. With an
    unpolarized tip each term of dI/dV is the expectation value of a
    rotation-invariant operator, the same for every member of a multiplet,
    so this is the sum over all of them. A multiplet is kept when its
    members pass the cut of initial_states, exp(-(E-E0)/kT) > p_cut, so the
    states are those of the full sum. Raises SU2Error (a ValueError)
    unless H commutes with the total spin (checked on a random state, one
    component at a time, so a field along x stops the check at the first)
    and S^z_tot is diagonal in the ED basis. Inside a degenerate level the
    states are rotated to a definite S with S^2_tot, and the call raises
    SU2Error when 2S is not an integer there."""
    edobj = chain.get_ED_obj()
    dim = H.shape[0]
    rng = np.random.default_rng(1)
    v = rng.standard_normal(dim) + 1j*rng.standard_normal(dim)
    v /= np.linalg.norm(v)
    nH = onenorm(H)
    Stot = []
    for a in "xyz":
        M = _total_spin(chain, edobj, "S" + a)
        c = np.linalg.norm(H @ (M @ v) - M @ (H @ v))
        if c > SU2_TOL*nH*max(onenorm(M), 1e-300):
            raise SU2Error(
                "get_kondo_spectrum(submode=\"KRYLOV\", su2=True): H does not "
                "commute with the total spin (|[H, S%s_tot] v| = %.2g on a "
                "random state), so the members of a multiplet are not "
                "equivalent. Use su2=False." % (a, c))
        Stot.append(M)
    Sz = Stot[2]
    offdiag = Sz - sp.diags(Sz.diagonal())
    if offdiag.nnz and np.max(np.abs(offdiag.data)) > 1e-12:
        raise SU2Error("get_kondo_spectrum(submode=\"KRYLOV\", su2=True): "
                       "S^z_tot is not diagonal in the ED basis of this chain")
    m = np.real(Sz.diagonal())
    # an integer S has one member at m=0 and a half-integer S one at
    # m=+1/2; a chain of spinful fermions with no Nf sector holds both
    # kinds at once (even and odd electron numbers), so the smallest |m|
    # alone would drop every multiplet of the other kind
    idx = np.flatnonzero((np.abs(m) < 1e-9) | (np.abs(m - 0.5) < 1e-9))
    Hs = H[idx][:, idx]
    S2 = (Stot[0] @ Stot[0] + Stot[1] @ Stot[1] + Stot[2] @ Stot[2]).tocsr()[idx][:, idx]
    tol = degeneracy_tol*2.*nH
    # the cut of the full sum (initial_states) on each state, exp(-x/kT) >
    # p_cut, whatever the 2S+1 of its multiplet: so a multiplet is kept
    # exactly when its members are (a cut on (2S+1) exp(-x/kT) kept two
    # more multiplets on a 12-spin chain, 2.4e-8 of the peak)
    E, V = low_states(Hs, kT, p_cut, tol)
    x = E - E[0]
    keep = np.exp(-x/kT) > p_cut if kT > 0. else x <= tol
    E, V, x = E[keep], V[:, keep], x[keep]
    spins = np.empty(len(E))
    a = 0
    while a < len(E):
        b = a + 1
        while b < len(E) and E[b] - E[a] <= tol:
            b += 1
        Vc = V[:, a:b]
        B = Vc.conj().T @ (S2 @ Vc)
        if not np.iscomplexobj(V):
            B = np.real(B) # S^2_tot is real in a real basis
        s2, U = np.linalg.eigh(B)
        S = (-1. + np.sqrt(1. + 4.*np.clip(np.real(s2), 0., None)))/2.
        if np.any(np.abs(2*S - np.round(2*S)) > 1e-6):
            raise SU2Error(
                "get_kondo_spectrum(submode=\"KRYLOV\", su2=True): a level "
                "at %.6g has S^2_tot eigenvalues %s, not of a definite spin"
                % (E[a], np.array2string(np.real(s2), precision=6)))
        V[:, a:b] = Vc @ U
        spins[a:b] = np.round(2*S)/2.
        a = b
    w = (2*spins + 1.)*(np.exp(-x/kT) if kT > 0. else 1.)
    full = np.zeros((dim, len(E)), dtype=V.dtype)
    full[idx] = V
    return E, full, w/np.sum(w), spins


def conserved_sz(chain, edobj, H):
    """The diagonal of S^z_tot in the ED basis when S^z_tot is diagonal
    there and H commutes with it (checked on a random state, as in
    su2_initial_states); None otherwise."""
    M = _total_spin(chain, edobj, "Sz")
    offdiag = M - sp.diags(M.diagonal())
    if offdiag.nnz and np.max(np.abs(offdiag.data)) > 1e-12:
        return None
    dim = H.shape[0]
    rng = np.random.default_rng(1)
    v = rng.standard_normal(dim) + 1j*rng.standard_normal(dim)
    v /= np.linalg.norm(v)
    c = np.linalg.norm(H @ (M @ v) - M @ (H @ v))
    if c > SU2_TOL*onenorm(H)*max(onenorm(M), 1e-300):
        return None
    return np.real(M.diagonal())


def _on_sectors(v, sz, values):
    """(v with its components outside the S^z_tot sectors values set to 0,
    the norm of the part set to 0); sz is the diagonal of S^z_tot."""
    keep = np.zeros(len(sz), dtype=bool)
    for x in values:
        keep |= np.abs(sz - x) < SZ_LABEL_TOL
    return np.where(keep, v, 0.), float(np.linalg.norm(v[~keep]))


class KrylovKondoSpectrum():
    """The thermal initial states of a chain's sparse ED Hamiltonian, their
    weights, and for each one a StateSpectrum from its Krylov space (see the
    module docstring). spectra() yields (weight, StateSpectrum) one at a
    time, so only one Ritz basis is held at a time.

    chain, site, T, kB: as edkondo.KondoSpectrum. nkry: the block Krylov
    space of each initial state has at most 3*nkry states. p_cut: relative
    Boltzmann weight below which an initial state is dropped. su2: True
    takes one member per spin multiplet (see su2_initial_states), and H must
    then commute with the total spin, which is checked (SU2Error); False
    takes every state; None, the default, takes the reduction when its
    checks pass and every state otherwise. self.su2 says which was taken.
    tol (opt-in, None by default): the Krylov space of a state stops before
    3*nkry states once every Ritz state that can still be an open final
    state (its energy minus its residual in the window of open final
    states) has a residual below tol*onenorm(H) (see CHECK_EVERY and
    block_krylov), and at order=3 once the logs of the intermediate states
    are settled to tol as well (_log_sum); the window needs max|eV|, which
    spectra() and state_spectrum() take as emax (None: every Ritz state
    counts). On the 8-spin chain of the tests tol=1e-8 moved dI/dV by
    1e-11 of the peak where it fired. inside: as in edkondo.KondoSpectrum,
    the basis states of the sector that holds the initial states; every
    state of it is then taken, with no su2."""
    def __init__(self, chain, site, T, kB=8.617333262e-5, nkry=100, p_cut=P_CUT,
                 su2=None, degeneracy_tol=1e-9, tol=None, inside=None):
        if T < 0.:
            raise ValueError("T must be >= 0, got %r" % (T,))
        if isinstance(nkry, bool) or not isinstance(nkry, (int, np.integer)) or nkry < 1:
            raise ValueError("nkry must be a positive integer, got %r" % (nkry,))
        if not 0. < p_cut < 1.:
            raise ValueError("p_cut must be between 0 and 1, got %r" % (p_cut,))
        if su2 is not None:
            if not isinstance(su2, (bool, np.bool_)):
                raise ValueError("su2 must be None, True or False, got %r" % (su2,))
            su2 = bool(su2)
        if inside is not None:
            if su2:
                raise ValueError("su2=True needs whole spin multiplets, which a "
                                 "sector of fixed S^z does not hold")
            su2 = False
        if tol is not None and (isinstance(tol, (bool, np.bool_))
                                or not 0. < tol < 1.):
            raise ValueError("tol must be None or between 0 and 1, got %r" % (tol,))
        self.tol = tol
        self.chain, self.site, self.T, self.kB = chain, site, float(T), kB
        self.nkry = int(nkry)
        self.degeneracy_tol = degeneracy_tol
        edobj = chain.get_ED_obj()
        H = edobj.get_hamiltonian()
        H = H.tocsr() if sp.issparse(H) else np.asarray(H)
        S = []
        for name in ("Sx", "Sy", "Sz"):
            M = edobj.get_operator(getattr(chain, name)[site])
            S.append(M.tocsr() if sp.issparse(M) else np.asarray(M))
        self.dim = H.shape[0]
        # S+ and S- are real in a real basis (Sy is imaginary there), and so
        # is everything built from a real H and real start vectors
        Sp, Sm = S[0] + 1j*S[1], S[0] - 1j*S[1]
        self.real = all(_is_real(M) for M in (H, Sp, Sm, S[2]))
        if self.real:
            H, Sp, Sm, Sz = (_as_real(M) for M in (H, Sp, Sm, S[2]))
            self._ladder = (Sp, Sm, Sz)
            # S- = (S+)^T exactly for Hermitian spin matrices, and then the
            # matrix of S- is the transpose of that of S+
            self._minus_is_transpose = _same(Sm, Sp.T)
        else:
            H = H.astype(complex)
            self._ladder = None
        self._S = S
        self.H = H
        # the diagonal of S^z_tot when H conserves it (None otherwise), so
        # that each Krylov space can be kept in its sectors (_start_block)
        self._sz_tot = conserved_sz(chain, edobj, H)
        self._set_sectors()
        kT = kB*self.T
        self.scale = onenorm(H)
        self.tol_degenerate = degeneracy_tol*2.*self.scale
        reduced = None
        if su2 is not False:
            # su2=None: the reduction when its checks pass, and the full sum
            # otherwise; only a failed check (SU2Error) falls back, an error
            # of the eigensolver is raised either way
            try:
                reduced = su2_initial_states(chain, H, kT, p_cut, degeneracy_tol)
            except SU2Error:
                if su2:
                    raise
        self.su2 = reduced is not None # whether the reduction is taken
        if inside is not None:
            idx = np.flatnonzero(inside)
            self.E, V, self.weights = initial_states(H[idx][:, idx], kT, p_cut,
                                                     degeneracy_tol)
            self.V = np.zeros((self.dim, V.shape[1]), dtype=V.dtype)
            self.V[idx] = V
            self.spins = None
        elif reduced is not None:
            self.E, self.V, self.weights, self.spins = reduced
        else:
            self.E, self.V, self.weights = initial_states(H, kT, p_cut, degeneracy_tol)
            self.spins = None
        if self.real:
            self.V = np.real(self.V)

    def _set_sectors(self):
        """Set up _sector_spectrum: 2 S^z_tot of every basis state as an
        integer in self._two_m, or None when S^z_tot is not conserved or the
        S+ and Sz of the tip site do not change it by exactly 1 and 0"""
        self._two_m, self._blocks = None, {}
        if self._sz_tot is None: return
        two_m = np.round(2*self._sz_tot).astype(int)
        if np.max(np.abs(self._sz_tot - two_m/2.)) > SZ_LABEL_TOL: return
        if self.real:
            Sp, Sz = self._ladder[0], self._ladder[2]
        else:
            Sp, Sz = self._S[0] + 1j*self._S[1], self._S[2]
        for M, step in ((Sp, 2), (Sz, 0)):
            c = sp.coo_matrix(M)
            off = c.data[two_m[c.row] - two_m[c.col] != step]
            if off.size and np.max(np.abs(off)) > 1e-12: return
        self._two_m = two_m
        self._sector_ops = {"H": self.H, "+": Sp, "z": Sz}

    def _sector_index(self, t):
        """The basis states of 2 S^z_tot = t"""
        if t not in self._blocks:
            self._blocks[t] = np.flatnonzero(self._two_m == t)
        return self._blocks[t]

    def _sector_block(self, name, a, b):
        """The block of H, S+ or Sz from the sector 2 S^z_tot = b to a, kept"""
        key = (name, a, b)
        if key not in self._blocks:
            M = self._sector_ops[name]
            self._blocks[key] = M[self._sector_index(a)][:, self._sector_index(b)]
        return self._blocks[key]

    def window(self, emax):
        """The largest e_f - e_i of an open final state at the bias range
        max|eV| = emax: emax at T=0, plus THETA_CUT kT at T>0, as in
        conductance._final_states; None for emax None."""
        if emax is None:
            return None
        return float(emax) + (conductance.THETA_CUT*self.kB*self.T if self.T > 0. else 0.)

    def _start_block(self, psi):
        """(psi, starts): the normalized initial state and the starting
        block of its Krylov space, S+|i>, S-|i>, Sz|i> of the tip site in a
        real basis and Sx|i>, Sy|i>, Sz|i> otherwise. When H conserves
        S^z_tot and psi has a definite S^z_tot = m (up to SECTOR_LEAK), psi
        is put on the sector m and each start on the sectors its operator
        reaches (m+1, m-1 and m; m-1 and m+1 for Sx and Sy). H maps a sector
        to itself, so the space then stops when the sectors are spanned;
        the roundoff of the eigensolver outside them would otherwise keep
        the recursion going up to 3*nkry states. Nothing is projected when
        psi or a start would lose more than SECTOR_LEAK of its norm."""
        if self.real:
            ops, shifts = self._ladder, ((1.,), (-1.,), (0.,))
        else:
            ops, shifts = self._S, ((-1., 1.), (-1., 1.), (0.,))
        starts = np.stack([M @ psi for M in ops], axis=1)
        sz = self._sz_tot
        if sz is None:
            return psi, starts
        m = sz[int(np.argmax(np.abs(psi)))]
        p, lost = _on_sectors(psi, sz, (m,))
        if lost > SECTOR_LEAK:
            return psi, starts
        if lost > 0.: # a state already in its sector is kept bit for bit
            p = p/np.linalg.norm(p)
        cols = []
        for M, dm in zip(ops, shifts):
            v = M @ p
            w, lost = _on_sectors(v, sz, [m + d for d in dm])
            if lost > SECTOR_LEAK*np.linalg.norm(v):
                return psi, starts
            cols.append(w)
        return p, np.stack(cols, axis=1)

    def _logs(self, emax, Ei, width):
        """The logs that a stop of _grow_spaces waits for: those of the
        biases up to emax for a state of energy Ei; None for width None
        (the second order, which has no intermediate states)"""
        if self.tol is None or width is None or emax is None: return None
        return (Ei + float(emax)*np.linspace(-1., 1., 5),
                max(width, self.kB*self.T, self.tol_degenerate), self.tol)

    def state_spectrum(self, n, emax=None, width=None):
        """The StateSpectrum of the initial state n. emax (max|eV|) sets
        the window of the residual stop when tol is set; None counts every
        Ritz state. width is the Gamma0 of the third order, whose
        intermediate states lie at any energy: the stop then waits for the
        logs they feed as well."""
        psi = self.V[:, n]
        psi = psi/np.linalg.norm(psi)
        sectors = self._sector_spectrum(psi, emax, width)
        if sectors is not None:
            return sectors
        psi, starts = self._start_block(psi)
        Ei = float(np.real(psi.conj() @ (self.H @ psi)))
        tol = None if self.tol is None else self.tol*self.scale
        w = self.window(emax)
        theta, y, Q, residual = block_krylov(self.H, starts, psi, self.nkry, tol=tol,
                                             top=None if w is None else Ei + w,
                                             logs=self._logs(emax, Ei, width))
        if self.real:
            # S- is the transpose of S+ in a real basis, so its matrix is
            # the transpose of that of S+ and is not built
            Sp, Sm, Sz = self._ladder
            Ap = _project(Sp, psi, Q, y)
            Az = _project(Sz, psi, Q, y)
            Am = Ap.T if self._minus_is_transpose else _project(Sm, psi, Q, y)
            mats = ((Ap + Am)/2., (Ap - Am)/2j, Az.astype(complex))
        else:
            mats = tuple(_project(M, psi, Q, y) for M in self._S)
        e = np.concatenate([[0.], theta - Ei])
        # a state degenerate with i comes out at +-1e-16, and Theta0 would
        # read the zero-bias point on one side at random: snapped to 0
        # within the degeneracy tolerance, as taskkondo.py does
        e[np.abs(e) <= self.tol_degenerate] = 0.
        res0 = float(np.linalg.norm(self.H @ psi - Ei*psi))
        return StateSpectrum(e, mats, self.T, self.kB, np.concatenate([[res0], residual]))

    def _sector_spectrum(self, psi, emax, width=None):
        """state_spectrum of a state psi of definite S^z_tot = m (up to
        SECTOR_LEAK), from one Krylov space in each of the sectors m-1, m and
        m+1; None for any other state. S-|i>, Sz|i> and S+|i> span what the
        starting block of _start_block does, for a complex H too."""
        if self._two_m is None: return None
        t = int(self._two_m[int(np.argmax(np.abs(psi)))])
        inside = self._sector_index(t)
        if np.linalg.norm(psi[self._two_m != t]) > SECTOR_LEAK: return None
        psi = psi[inside]/np.linalg.norm(psi[inside])
        H0 = self._sector_block("H", t, t)
        Ei = float(np.real(psi.conj() @ (H0 @ psi)))
        starts = {t: self._sector_block("z", t, t) @ psi}
        if len(self._sector_index(t - 2)):
            starts[t - 2] = self._sector_block("+", t, t - 2).conj().T @ psi
        if len(self._sector_index(t + 2)):
            starts[t + 2] = self._sector_block("+", t + 2, t) @ psi
        labels = sorted(starts)
        cap = 3*self.nkry
        spaces = [_KrylovSpace(self._sector_block("H", x, x), starts[x][:, None],
                               psi if x == t else None, cap) for x in labels]
        tol = None if self.tol is None else self.tol*self.scale
        w = self.window(emax)
        ritz = _grow_spaces(spaces, cap, tol=tol, top=None if w is None else Ei + w,
                            logs=self._logs(emax, Ei, width))
        # the states of each sector in its own basis, |i> first in sector m
        F = {x: s.Q[:, :s.n] @ y for x, s, (_, y, _) in zip(labels, spaces, ritz)}
        F[t] = np.column_stack([psi, F[t]])
        # their places in the whole basis: |i>, then the Ritz states by energy
        theta = np.concatenate([o[0] for o in ritz])
        order = np.argsort(theta, kind="stable")
        place = np.empty(len(theta), dtype=int)
        place[order] = np.arange(1, len(theta) + 1)
        at, n = {}, 0
        for x, s in zip(labels, spaces):
            at[x] = place[n:n+s.n]
            n += s.n
        at[t] = np.concatenate([[0], at[t]])
        dim = len(theta) + 1
        dtype = np.result_type(self.H.dtype, psi.dtype)
        Ap, Az = np.zeros((dim, dim), dtype=dtype), np.zeros((dim, dim), dtype=dtype)
        for x in labels:
            Az[np.ix_(at[x], at[x])] = F[x].conj().T @ (self._sector_block("z", x, x) @ F[x])
            if x + 2 in F:
                Ap[np.ix_(at[x + 2], at[x])] = (F[x + 2].conj().T
                                                @ (self._sector_block("+", x + 2, x) @ F[x]))
        Am = Ap.conj().T
        e = np.concatenate([[0.], theta[order] - Ei])
        e[np.abs(e) <= self.tol_degenerate] = 0. # as in state_spectrum
        res0 = float(np.linalg.norm(H0 @ psi - Ei*psi))
        residual = np.concatenate([o[2] for o in ritz])[order]
        return StateSpectrum(e, ((Ap + Am)/2., (Ap - Am)/2j, Az.astype(complex)),
                             self.T, self.kB, np.concatenate([[res0], residual]))

    def spectra(self, emax=None, width=None):
        for n, w in enumerate(self.weights):
            yield w, self.state_spectrum(n, emax, width)


def krylov_kondo_dIdV(kks, eV, Jrho_s, U=0.0, T0=1.0, omega0=20e-3, Gamma0=5e-6,
                      order=3):
    """dI/dV of conductance.py (second order, plus the third-order Kondo
    and potential-interference terms at order=3) summed over the initial
    states of a KrylovKondoSpectrum with their weights."""
    from .stepfunctions import cached_fbuilder
    eV = np.asarray(eV, dtype=float)
    Fb = None
    if order == 3 and kks.T > 0.:
        Fb = cached_fbuilder(kks.T, omega0=omega0, Gamma0=Gamma0, kB=kks.kB)
    total = np.zeros(len(eV))
    emax = float(np.max(np.abs(eV))) if eV.size else 0.
    for w, ks in kks.spectra(emax, Gamma0 if order == 3 else None):
        # n_f is close to dim on a Krylov space, so the exchange table of
        # -eV is read off the one at +eV (plan item 2)
        total += w*conductance.folded_dIdV(
            ks, eV, Jrho_s, U=U, T0=T0, omega0=omega0, Gamma0=Gamma0,
            order=order, Fb=Fb, transpose_exchange=True)
    return total
