"""The eigenstates an ESR-STM spectrum is read from.

Every builder returns an ESRSpectrum: the energies e of the states that can
take part in a transition inside the frequency window (relative to the
lowest one, in the units of H), the matrices of the drive V and of the
detection D in that basis, and the Korringa kernel

    K[m, n] = sum_k w_k sum_a |<m|S^a_k|n>|^2,

the matrix element of the collapse operators between eigenstates of eq. 42
of arXiv:2606.27830 (from Broekhoven et al., npj Quantum Inf. 10, 92). It
is built per site from S^z_k and S^+_k, since
|S^x_mn|^2 + |S^y_mn|^2 = (|S^+_mn|^2 + |S^+_nm|^2)/2, and for real
eigenvectors both are real matrices. The matrices themselves, which the
transfer of a coherence between two lines needs (rates.Relaxation), are
read from site_operators() of the spectrum.

ed_spectrum diagonalizes the whole Hamiltonian up to algebra.maxsize states
and takes the lowest eigenpairs of the sparse H above it. mps_spectrum takes
the lowest eigenstates from DMRG (get_excited_states, which orthogonalizes
them and diagonalizes H in their span) and reads every matrix element as
<a|O|b> between them. Both keep the states up to emax above the lowest one,
and the MPS route raises when its states do not reach emax, since a state
missing below emax would be a missing line or a missing population. When
the solved states are all those of the space there is none to miss, and
the route answers whatever emax is (SolvedStates.complete).

ed_krylov_spectrum (submode="KRYLOV") takes as eigenstates the populated
ones and every state below the window, up to max(epop, window[0]) above
the lowest state, epop = kT ln(1/p_cut): the upper state of a line relaxes
into them. The final states come from one block Krylov space started from
V|m> for every populated m. A second, closing block Krylov space, started
from S^a_k|n> and V|n> for the states below the window and the converged
final states n of the window lines, adds the relaxation partners and the
states of a second photon that V|m> and H never reach: when V conserves a
quantum number of H that S^a_k does not (a tip moment along the field),
the whole of the other sectors. It starts again from every kept state that
the drive populates, so the band follows the drive as on the eigenstate
route. H is diagonalized in the span of the eigenstates and of both
spaces. This follows the pattern of
kondospectrumtk/krylovkondo.py, with one difference that is measured: the
relaxation needs one common basis. A two-level Bloch line per transition,
as separate Krylov spaces would give, was 46 to 61% of the peak off the
full rate equation on 8 and 10 spins, while the full rate equation
restricted to the populated states and the final states with |V_nm|^2
above 1e-2 of the largest was within 4e-7 to 2e-4 of it. The final states
of the lines in the window must converge (ed_krylov_spectrum); the other
Ritz states are kept as relaxation partners.

Both Krylov routes end with a closure guard (_ed_guard, _mps_guard): for
each final state n of a window line, the part of S^a_k|n> and of V|n>
outside the kept states is resolved in energy by a few Lanczos steps, and
the call raises, naming submode=None, when a part of it below emax carries
more than GUARD_TOL of the relaxation rate out of n, or of |V|n>|^2. The
DMRG route has no closing stage: its states below the window come from
DMRG, and above the window the guard is what stands for the partners
whenever H conserves a charge that the spin operators change (the total
spin along any axis included), the case in which whole sectors are out of
reach of its tangent spaces.

On a chain whose H conserves a charge that no spin operator moves (the
electron number of a fermion chain) the DMRG states are rotated to definite
charges first, and every matrix element between two charges is zero
(SolvedStates, _Charges), so that the relaxation has the blocks it has on
ED.
"""
import warnings

import numpy as np
import scipy.sparse as sp

from ..algebra import algebra
from ..kondospectrumtk import edkondo
from . import rates

# Above this dimension the ED route takes the lowest eigenpairs of the
# sparse H with eigsh, starting from K0 states and raising k by 1.6 until
# the last one is above emax. When eigsh would need more than a third of
# the states, a dense eigh is made up to DENSE_MAX states, and the call
# raises above it (the same rule as kondospectrumtk/krylovkondo.low_states).
K0 = 32
DENSE_MAX = 16384


# A direction of a Krylov block is kept when its singular value, after the
# projection on the space so far, is above DROP_TOL of the largest column
# norm of the block (krylovkondo.DROP_TOL)
DROP_TOL = 1e-9
# The Ritz vectors are formed and tested in chunks of this many columns
CHUNK = 64
# The matrices of the spin operators between the kept states are stored up to
# this size on ED (_ed_site_matrices)
KEEP_BYTES = 256*2**20
# submode="KRYLOV" on DMRG: directions of the common basis with an overlap
# eigenvalue below OVERLAP_CUT of the largest are dropped (two populated
# states reaching one final state give two nearly parallel Ritz vectors)
OVERLAP_CUT = 1e-10
# submode="KRYLOV" on DMRG: a relaxation partner is dropped as a copy when
# more than COPY_WEIGHT of its norm squared lies in the span of the vectors
# already in the basis (the states below the window, the final states of
# the lines, the partners kept before it) within ritz_tol of its energy
# (_drop_copies). The span, not the largest single overlap, decides: two
# levels A and B closer than ritz_tol that a tangent space returns rotated,
# (A+B)/sqrt2 and (A-B)/sqrt2, each have an overlap of 0.71 with a line at
# A, and a test on single overlaps dropped both and lost B. The weights of
# the two members in the span of A add up to 1, so any COPY_WEIGHT in
# [1/2, 1) keeps B; at 1/2 itself rounding dropped both members of a pair
# at equal mixing, and every copy measured on 10 and 14 spins had a weight
# of 0.994 or more.
COPY_WEIGHT = 0.9
# submode="KRYLOV" on DMRG: the eigenstates of the common basis are read
# from their coefficients (_sum_spectrum). The energy error sigma of a state
# comes from the pairs of (H - E0)|b_a> unless the estimate of its rounding
# error is above SIGMA_TOL of sigma, or could move it across the edge of
# the degeneracy test or of the line ranges of _line_finals; such a state
# is contracted and measured (_sigma_fallback). sigma is an error bar, read
# only through those tests and the position warning, and the edges are
# tested on their own, so the tolerance on sigma itself only has to keep
# the error bar meaningful. A state converged to the rounding of H (a
# saturated bond dimension) always falls back, since its variance is
# below the floor of the pairs.
SIGMA_TOL = 0.1
# the pseudo-inverse of the Gram matrix of those vectors drops directions
# below SPAN_RCOND of the largest (two populated states reaching one final
# state give two nearly parallel lines)
SPAN_RCOND = 1e-10
# submode="KRYLOV": a line out of a populated state m into n counts as a line
# of the window when |V_nm|^2 p_m is above LINE_TOL of the strongest
LINE_TOL = 1e-6
# submode="KRYLOV" on ED: the closing stage starts from S^z_k|n>, S^+_k|n>,
# S^-_k|n> and V|n> for every site k with a weight and every state n below
# the window or final state of a window line, when there are at most
# CLOSE_WIDTH of these vectors, and from CLOSE_WIDTH random combinations of
# them otherwise (generator seeded with CLOSE_SEED): a combination reaches
# every eigenstate the vectors reach, and the Krylov space resolves them. It
# grows one block at a time, and checks its Ritz states each time it has
# grown by the factor CLOSE_GROWTH.
CLOSE_WIDTH = 128
CLOSE_SEED = 20261121
CLOSE_GROWTH = 1.25
# A state that carries population under the drive starts the closing space
# again when more than SEED_WEIGHT of its norm squared lies outside the span
# of the states that started it before
SEED_WEIGHT = 1e-3
# The closure guard of both Krylov routes. For each final state n of a
# window line, the part of W|n> outside the kept states, W a witness of the
# Korringa operators, is resolved in energy by GUARD_STEPS Lanczos steps of
# H. The call raises when the part below emax takes more than GUARD_TOL of
# the relaxation rate out of n (and is more than GUARD_TOL of |W|n>|^2),
# or when the part of V|n> below emax is more than GUARD_TOL of |V|n>|^2.
# The witnesses are sqrt(w_k) S^z_k and sqrt(w_k/2) S^+-_k themselves when
# there are at most GUARD_WITNESSES of them, and otherwise GUARD_WITNESSES
# random combinations of them (seed GUARD_SEED), whose mean |<m|W|n>|^2 is
# the Korringa kernel K[m, n]. A missing T+ on the guide's dimer with the
# tip along the field moves the curve by 1.2e-4 of its peak, through the
# readout D_T+T+ = 1/2, and takes about 6e-6 of the rate out of T0 (worked
# out by hand from the dimer's eigenstates, not measured). A few Lanczos
# steps give an upper bound of the lowest missing energy, so the guard
# sees a missing state below emax for sure only when its weight brings a
# Ritz value below emax in GUARD_STEPS steps. The chains that pin it
# (tests/test_audit_2026_11_21_esr_krylov.py) exhaust their Hilbert space.
# On DMRG the guard runs only when H conserves a charge that S^+_k changes,
# or the total spin along any axis (_sector_blocked).
GUARD_TOL = 1e-6
GUARD_STEPS = 6
GUARD_WITNESSES = 6
GUARD_SEED = 20261121
# The search for a direction n with [H, n.S_tot] = 0 (_conserves_a_spin_axis):
# a term of H that breaks it by about 1e-6 of H times the total spin is seen
AXIS_SEED = 20261225
AXIS_TOL = 1e-12
# A Lanczos recurrence of the guard stops when its next coupling is below
# LANCZOS_BREAK of the largest entry of its tridiagonal matrix so far, and
# the ED guard runs its Lanczos recurrences GUARD_CHUNK columns at a time
LANCZOS_BREAK = 1e-10
GUARD_CHUNK = 16
# mode="DMRG" on a chain whose H conserves a charge that no spin operator
# moves (the electron number of a fermion chain): the relaxation is block
# diagonal in it, so the kept states need a definite charge. Two solved
# states with |<a|N|b>| above CHARGE_MIX are mixed: they are rotated to
# definite charges inside their span (_separate_charges). A mixing below it
# leaves an error of its square in the matrix elements and the energies. A
# kept state whose <(N - q)^2> stays above CHARGE_TOL, about the weight it
# has in other sectors, is mixed with a state outside the span, and warns
CHARGE_MIX = 1e-6
CHARGE_TOL = 1e-6
# The name of the parity of the electron number, the charge that is left when
# a pairing term breaks Nf
PARITY = "the parity of Nf"
# The solved states are every state of the space only when they are
# independent: the lowest eigenvalue of their overlaps is above RANK_TOL (0
# when the solver returned a state twice, and then a level is missing)
RANK_TOL = 0.1


class ESRSpectrum():
    """Energies (relative to the lowest state), V, D and K in the basis of
    the kept eigenstates. sigma bounds the error of each energy: the square
    root of <H^2> - <H>^2 on the MPS route, the Ritz residual on the Krylov
    route (None on ED, where the states are exact to rounding). The Krylov
    routes set it to 0 for relaxation partners, so that it takes part in the
    degeneracy rule and the position warning for the lines that are read
    only; sigma_measured keeps the measured one for every state, which
    return_poles reports. ops gives (w_k, S^z_k, S^+_k) in the same basis
    for every site that relaxes, a list or a function that makes them one
    at a time (_ed_site_matrices), and K is formed from them."""
    def __init__(self, e, V, D, ops, sigma=None, route="ED", reached=None):
        self.e = np.asarray(e, dtype=float)
        self.dim = len(self.e)
        self.V = np.asarray(V)
        self.D = np.asarray(D)
        self._ops = ops
        self.K = np.zeros((self.dim, self.dim))
        for w, z, p in self.site_operators():
            p2 = np.abs(p)**2
            self.K += w*(np.abs(z)**2 + 0.5*(p2 + p2.T))
        self.sigma = None if sigma is None else np.asarray(sigma, dtype=float)
        self.sigma_measured = self.sigma
        self.route = route
        # the highest energy the builder solved for, relative to the lowest
        # state (the MPS route keeps fewer states than it solves)
        self.reached = reached
        # whether these are every state of the space
        self.complete = False
        # their _Charges, on a chain with a charge no spin operator moves
        self.charges = None

    def site_operators(self):
        """(w_k, S^z_k, S^+_k) of every site that relaxes, in the basis of
        the kept states"""
        return iter(self._ops() if callable(self._ops) else self._ops)


def _ed_site_matrices(ops, U):
    """The ops of ESRSpectrum on ED: (w_k, S^z_k, S^+_k) in the basis U, from
    ops, the list of (w_k, S^z_k, S^+_k) on the full space. They are kept
    when they take less than KEEP_BYTES, and formed again each time they are
    read otherwise (2000 states of 11 spins are 0.7 GB)."""
    size = 2*len(ops)*U.shape[1]**2*(16 if np.iscomplexobj(U) else 8)
    def make():
        for w, z, p in ops:
            yield w, _transform(z, U), _transform(p, U)
    return list(make()) if size <= KEEP_BYTES else make


def site_operators(chain):
    """(Sz, Sp): the lists of S^z_k and S^+_k = S^x_k + i S^y_k of the chain"""
    Sz = list(chain.Sz)
    Sp = [chain.Sx[k] + 1j*chain.Sy[k] for k in range(len(chain.Sx))]
    return Sz, Sp


def _weights(chain, site_weights):
    n = len(chain.Sx)
    # a boson site has no spin (its Sx is the number 0) and relaxes nothing
    spin = np.array([not isinstance(x, (int, float)) for x in chain.Sx])
    if site_weights is None:
        return np.where(spin, 1., 0.)
    w = np.asarray(site_weights, dtype=float)
    if w.shape != (n,):
        raise ValueError("site_weights must have one entry per site (%d), "
                         "got shape %s" % (n, w.shape))
    if np.any(w < 0.) or not np.any(w > 0.):
        raise ValueError("site_weights must be non-negative with at least "
                         "one positive entry")
    if np.any(w[~spin] > 0.):
        raise ValueError("site_weights: the sites %s have no spin, so their "
                         "weight must be 0" % np.flatnonzero(~spin).tolist())
    return w


def _transform(M, U):
    """U^dagger M U for a sparse or dense M, in real arithmetic when U is
    real and M is real or purely imaginary (exact zeros, as edkondo)."""
    if not sp.issparse(M):
        M = np.asarray(M)
    if not np.iscomplexobj(U):
        if edkondo._imag_is_zero(M):
            Mr = M.real if not sp.issparse(M) else _part(M, np.real)
            return U.T @ (Mr @ U)
        if edkondo._real_part_is_zero(M):
            Mi = M.imag if not sp.issparse(M) else _part(M, np.imag)
            return 1j*(U.T @ (Mi @ U))
    if sp.issparse(M):
        M = sp.csr_matrix(M, dtype=complex)
    return np.conjugate(U.T) @ (M @ U)


def _part(M, part):
    c = M.tocoo() # a copy: M is not touched (see edkondo._values)
    return sp.csr_matrix((np.array(part(c.data), dtype=float),
                          (c.row, c.col)), shape=c.shape)


def _low_states(H, emax):
    """The lowest eigenpairs of the sparse H, sorted, enough of them that
    the last one lies more than emax above the first one."""
    dim = H.shape[0]
    k = min(K0, dim - 2)
    while k <= dim//3:
        w, v = algebra.hermitian_edge(H, k=k)
        if w[-1] - w[0] > emax:
            return w, v
        k = int(1.6*k) + 1
    if dim > DENSE_MAX:
        raise ValueError(
            "get_esr_spectrum(mode=\"ED\"): more than a third of the %d "
            "states lie within %.3g of the ground state, the energy the "
            "window and the temperature need, and a dense diagonalization "
            "of that size is not done; raise p_cut, lower T or narrow the "
            "window" % (dim, emax))
    return np.linalg.eigh(H.toarray())


def ed_spectrum(chain, V, D, emax, site_weights=None):
    """ESRSpectrum from ED, keeping the states up to emax above the lowest"""
    w = _weights(chain, site_weights)
    edobj = chain.get_ED_obj()
    H = edobj.get_hamiltonian()
    dim = H.shape[0]
    if dim <= algebra.maxsize:
        emu, vs = edkondo.eigenpairs(edobj) # real for a real H
        emu = np.asarray(emu, dtype=float)
        o = np.argsort(emu)
        emu, vs = emu[o], np.asarray(vs)[:, o]
    else:
        Hs = sp.csr_matrix(H)
        if edkondo._imag_is_zero(Hs):
            Hs = _part(Hs, np.real)
        emu, vs = _low_states(Hs, emax)
    e = emu - emu[0]
    keep = e <= emax
    U = np.ascontiguousarray(vs[:, keep])
    Vm = _transform(edobj.get_operator(V), U)
    Dm = _transform(edobj.get_operator(D), U)
    Sz, Sp = site_operators(chain)
    ops = [(w[k], edobj.get_operator(Sz[k]), edobj.get_operator(Sp[k]))
           for k in range(len(w)) if w[k] != 0.]
    return ESRSpectrum(e[keep], Vm, Dm, _ed_site_matrices(ops, U), route="ED",
                       reached=e[-1])


# The pair traces live in mpssum.py, where MPSBasis reads the Gram matrix
# and every one-site operator off them; the names stay here for the routes
# and the tests that use them.
from ..mpssum import local_operator, site_traces
from ..mpssum import PairTraces as _PairTraces


class _Charges():
    """The charges of a list of states: names, the integers q[a, i] of
    names[i] on state a, and leak[a], the largest <(N - q)^2> of the state"""
    def __init__(self, names, q, leak):
        self.names, self.q, self.leak = names, np.asarray(q), np.asarray(leak)

    def __getitem__(self, idx):
        return _Charges(self.names, self.q[idx], self.leak[idx])

    def mask(self, chain, op):
        """True where <a|op|b> can be nonzero: a and b have the same charge,
        for every charge op conserves"""
        same = np.ones((len(self.q), len(self.q)), dtype=bool)
        for i, name in enumerate(self.names):
            if _conserves(chain, op, name):
                same &= self.q[:, None, i] == self.q[None, :, i]
        return same

    def warn(self, stacklevel=4):
        """Warn when a state is not of definite charge"""
        bad = np.flatnonzero(self.leak > CHARGE_TOL)
        if len(bad) == 0: return
        warnings.warn(
            "get_esr_spectrum(mode=\"DMRG\"): %d of the states mix two values of "
            "%s, which H conserves (state %d with a weight of about %.2g in "
            "the other sectors), so its transitions and its relaxation are "
            "off by about that weight; converge the states further (maxm, "
            "nsweeps) or raise nstates"
            % (len(bad), " or ".join(self.names),
               bad[np.argmax(self.leak[bad])], np.max(self.leak)),
            RuntimeWarning, stacklevel=stacklevel)


def _conserves(chain, op, name):
    """Whether op is proven to conserve the charge `name` of the sites, or
    PARITY"""
    from ..multioperatortk import charge
    from ..multioperatortk.staticoperator import symbolic
    try:
        if name == PARITY:
            return _conserves_parity(chain, symbolic(op))
        return charge.multioperator_charge(chain, symbolic(op), (name,)) == (0,)
    except (TypeError, ValueError, AttributeError, NotImplementedError):
        return False # an operator with no terms to read


def _conserves_parity(chain, op):
    """Whether every term of op moves an even number of electrons"""
    from ..multioperator import obj2MO
    from ..multioperatortk import charge
    from ..pyitensor.sector import op_charge
    sites = charge.chain_sites(chain)
    for _, factors in charge.normal_terms(sites, obj2MO(op).to_terms()):
        q = [op_charge(sites, name, site, ("Nf",))
             for name, site in factors if name != "Id"]
        if any(x is None for x in q) or sum(x[0] for x in q) % 2 != 0:
            return False
    return True


def _block_charges(chain, w):
    """[(name, N, N^2)] of the charges of the site types that H and the spin
    operators of every site with a weight conserve, N the total charge: Nf
    on a fermion chain, its parity (PARITY, N = +-1) when H has a pairing
    term, nothing on a spin chain, where S^+ changes Sz. A charge the sector
    of the chain fixes already is left out."""
    from ..multioperatortk import charge
    out = []
    Sz, Sp = site_operators(chain)
    ops = [op for k in range(len(w)) if w[k] != 0. for op in (Sz[k], Sp[k])]
    fixed = dict(getattr(chain, "conserved_sector", None) or {})
    ops = [chain.hamiltonian] + ops
    names = charge.offered_qn_names(chain)
    for name in names:
        if name in fixed: continue
        if not all(_conserves(chain, op, name) for op in ops):
            continue
        N = charge.charge_operator(chain, name)
        if N is not None:
            out.append((name, N, N*N))
    if "Nf" in names and "Nf" not in fixed and "Pf" not in fixed and \
            not any(name == "Nf" for name, _, _ in out) and \
            all(_conserves(chain, op, PARITY) for op in ops):
        sites = charge.chain_sites(chain)
        P = 1.
        for i in range(sites.length()):
            if "Nf" in sites.site_type(i + 1).qn_names():
                P = P*chain.get_operator("F", i)
        out.append((PARITY, P, chain.get_operator("Id", 0)))
    return out


def _charge_rotation(e, Ns, N2s):
    """(R, e, q, leak, mixed) for orthonormal states with energies e, in
    whose span H is diagonal, and the matrices Ns of the charges that
    commute with H and N2s of their squares: the columns of R are the
    states of definite charge q (an integer per charge) with H diagonal
    inside each sector, sorted by their energies. Only the states that some
    N couples (CHARGE_MIX) are touched; mixed marks their columns."""
    from scipy.sparse.csgraph import connected_components
    n = len(e)
    adj = np.zeros((n, n), dtype=bool)
    for N in Ns:
        adj |= np.abs(N) > CHARGE_MIX
    lab = connected_components(adj, directed=False)[1]
    R = np.eye(n, dtype=complex)
    en = np.array(e, dtype=float)
    mixed = np.zeros(n, dtype=bool)
    for g in np.unique(lab):
        idx = np.flatnonzero(lab == g)
        if len(idx) == 1: continue
        mixed[idx] = True
        blocks = [np.eye(len(idx), dtype=complex)]
        for N in Ns: # split every block by the eigenvalues of N in it
            new = []
            for B in blocks:
                x, Y = np.linalg.eigh(_H(B) @ N[np.ix_(idx, idx)] @ B)
                x = np.round(x)
                new += [B @ Y[:, x == v] for v in np.unique(x)]
            blocks = new
        # H, diagonal in the states given, inside every block
        hb = [np.linalg.eigh(_H(B) @ (en[idx][:, None]*B)) for B in blocks]
        en[idx] = np.concatenate([x for x, _ in hb])
        R[np.ix_(idx, idx)] = np.hstack([B @ Y for B, (_, Y)
                                         in zip(blocks, hb)])
    o = np.argsort(en, kind="stable")
    R, en, mixed = R[:, o], en[o], mixed[o]
    q = np.zeros((n, len(Ns)), dtype=int)
    leak = np.zeros(n)
    for i, (N, N2) in enumerate(zip(Ns, N2s)):
        m1 = np.real(np.einsum("aj,ab,bj->j", R.conj(), N, R))
        m2 = np.real(np.einsum("aj,ab,bj->j", R.conj(), N2, R))
        q[:, i] = np.round(m1)
        leak = np.maximum(leak, m2 - 2.*m1*q[:, i] + q[:, i]**2)
    return R, en, q, leak, mixed


def _separate_charges(chain, ws, e, w):
    """(ws, e, charges) of the solved states with definite charges
    (_block_charges): two levels of different charge closer than the
    accuracy of the solve come out of it mixed, and the relaxation would
    then connect their sectors. charges is None when there is no such
    charge, and the states are then untouched."""
    from .. import mpssum
    found = _block_charges(chain, w)
    if not found:
        return ws, e, None
    basis = mpssum.MPSBasis(chain, ws)
    nrm = basis.norms()
    nn = np.outer(nrm, nrm) # the leak is a difference of terms of size N^2
    Ns = [basis.matrix(N, hermitian=True)/nn for _, N, _ in found]
    N2s = [basis.matrix(N2, hermitian=True)/nn for _, _, N2 in found]
    R, e, q, leak, mixed = _charge_rotation(e, Ns, N2s)
    out = [basis.contract(R[:, j]/nrm) if mixed[j]
           else ws[int(np.argmax(np.abs(R[:, j])))] for j in range(len(e))]
    return out, e, _Charges([name for name, _, _ in found], q, leak)


def _independent(chain, ws):
    """Whether the states ws are linearly independent (RANK_TOL)"""
    from .. import mpssum
    G = mpssum.MPSBasis(chain, ws).gram()
    d = np.sqrt(np.abs(np.real(np.diag(G))))
    return bool(np.linalg.eigvalsh(G/np.outer(d, d))[0] > RANK_TOL)


class SolvedStates():
    """The nstates lowest DMRG eigenstates, sorted, of definite charge
    (_separate_charges), with their energies e relative to the lowest. A
    request above the dimension of the space (the conserved sector, when one
    is set) takes all its states, and complete says that they are all here,
    so that no state can be missing whatever energy a spectrum needs."""
    def __init__(self, chain, nstates, w):
        from .. import excited
        dim = excited.space_dimension(chain)
        n = int(nstates)
        if dim is not None and dim > 0:
            n = min(n, int(dim))
        es, ws = chain.get_excited_states(n=n)
        es = np.real(np.asarray(es))
        if len(ws) < n:
            raise ValueError("get_esr_spectrum(mode=\"DMRG\"): asked for %d "
                             "states, the excited-state solver returned %d; "
                             "raise nstates, maxm or nsweeps" % (n, len(ws)))
        o = np.argsort(es)
        self.ws, self.e, self.charges = _separate_charges(
            chain, [ws[i] for i in o], es[o], w)
        self.e = self.e - self.e[0]
        self.complete = (dim is not None and n == dim
                         and _independent(chain, self.ws))

    def __len__(self):
        return len(self.ws)


def mps_spectrum(chain, V, D, emax, solved, site_weights=None):
    """ESRSpectrum from the lowest DMRG eigenstates, solved a
    SolvedStates. Raises when the highest of them is not above
    emax, unless they are every state of the space, so that no state below
    emax can be missing from the window, as long as the excited-state
    solver finds the states in order (the penalty method can skip a state
    of a sector its start does not reach; see get_excited_states)."""
    e = solved.e
    if not (solved.complete or e[-1] > emax):
        raise ValueError(
            "get_esr_spectrum(mode=\"DMRG\"): the %d lowest states reach "
            "%.4g above the ground state, but the window and the "
            "temperature need every state up to %.4g; raise nstates (or "
            "raise p_cut, lower T, narrow the window)"
            % (len(solved), e[-1], emax))
    keep = np.flatnonzero(e <= emax)
    spec = _states_spectrum(chain, [solved.ws[i] for i in keep], e[keep], V,
                            D, site_weights, route="DMRG", reached=e[-1],
                            charges=None if solved.charges is None
                            else solved.charges[keep])
    spec.complete = solved.complete and len(keep) == len(solved)
    spec.solved = len(solved)
    spec.charges = None if solved.charges is None else solved.charges[keep]
    return spec


def _states_spectrum(chain, ws, e, V, D, site_weights=None, route="DMRG",
                     reached=None, charges=None):
    """ESRSpectrum of a list of MPS states with energies e (relative to the
    lowest): normalized here, sigma from vev.energy_variance, and V, D and K
    from their matrix elements. The elements between two charges (_Charges)
    that the operator conserves are zero, and set to zero."""
    from .. import vev
    w = _weights(chain, site_weights)
    norms = np.array([np.sqrt(abs(chain.overlap(x, x))) for x in ws])
    ws = [x*(1./nx) for x, nx in zip(ws, norms)]
    n = len(ws)
    H = chain.hamiltonian
    sigma = np.array([np.sqrt(max(np.real(vev.energy_variance(chain, H, wf=x)), 0.))
                      for x in ws])

    def element(op):
        """<a|op|b> as a function of the two states. On the session
        backends the MPO is built once (StaticOperator), not once per
        matrix element as chain.aMb does for a MultiOperator: 1.7 times
        faster per element on 10 and 12 sites at maxm=64 on v3."""
        if (getattr(chain, "_session", None) is not None
                and chain.itensor_version in (2, 3, "python")):
            from ..multioperatortk.staticoperator import StaticOperator
            S = StaticOperator(op, chain)
            return S.aMb
        return lambda wa, wb: chain.aMb(wa, op, wb)

    def hermitian(op):
        amb = element(op)
        M = np.zeros((n, n), dtype=complex)
        for a in range(n):
            for b in range(a, n):
                M[a, b] = amb(ws[a], ws[b])
                M[b, a] = np.conjugate(M[a, b])
        return M

    def full(op):
        amb = element(op)
        M = np.zeros((n, n), dtype=complex)
        for a in range(n):
            for b in range(n):
                M[a, b] = amb(ws[a], ws[b])
        return M

    # every one-site operator from one sweep per pair of states, on the
    # backends that export site arrays; aMb otherwise, and for a drive or a
    # detection that is not a one-site operator
    Sz, Sp = site_operators(chain)
    pt = None
    if chain.itensor_version in (3, "python"):
        pt = _PairTraces(chain, ws)

    def matrix(op, herm=True):
        loc = local_operator(chain, op) if pt is not None else None
        if loc is not None:
            M = pt.matrix(*loc)
        else:
            M = hermitian(op) if herm else full(op)
        return M if charges is None else M*charges.mask(chain, op)

    Vm = matrix(V)
    Dm = matrix(D)
    site_matrices = [(k, matrix(Sz[k]), matrix(Sp[k], herm=False))
                     for k in range(len(w)) if w[k] != 0.]
    spec = ESRSpectrum(e, Vm, Dm,
                       [(w[k], z, p) for k, z, p in site_matrices],
                       sigma=sigma, route=route, reached=reached)
    # the normalized states and <a|S^z_k|b>, <a|S^+_k|b> between them, for
    # the closure guard of the Krylov route (_mps_guard)
    spec.states = ws
    spec.site_matrices = site_matrices
    return spec


class _ContractedStates():
    """The eigenstates of a coefficient spectrum as normalized MPS,
    contracted on first use (the session's default weighted sum, as the
    route did before it read the coefficients) and kept"""
    def __init__(self, chain, basis, C):
        self.chain, self.basis, self.C = chain, basis, C
        self._done = {}

    def __len__(self):
        return self.C.shape[1]

    def __getitem__(self, j):
        if j < 0:
            j += len(self)
        if j not in self._done:
            x = self.basis.contract(self.C[:, j])
            self._done[j] = x*(1./np.sqrt(abs(self.chain.overlap(x, x))))
        return self._done[j]


def _exact_apply(chain, W, b):
    """The MPS W|b> with nothing truncated: the site arrays of the MPO
    (left, bra, ket, right) and of b contracted site by site, the two
    links of each bond combined, and read back by mps_from_site_arrays,
    whose QR sweeps keep the state exactly (a bond is then at most what
    the sites on either side can hold). The density-matrix applications
    of the sessions floor at about 1e-8 of the norm of the result, which
    a variance read from the pairs of these vectors cannot afford."""
    from ..mps import MPS
    s = chain._session
    As = [np.asarray(x) for x in s.mps_site_arrays(b.cpp_handle)]
    out = []
    for Wl, A in zip(W, As):
        a, i, _, c = Wl.shape
        x, _, y = A.shape
        T = np.einsum("aijb,xjy->axiby", Wl, A).reshape(a*x, i, c*y)
        out.append(T)
    # one QR sweep from the left here, exact, so that each bond is at most
    # what the sites on its left can hold: v3's mps_from_site_arrays makes
    # one sweep from the right only, and without this its h_a kept twice
    # the bonds of "python"'s (64 against 32 on 10 spins at maxm=16),
    # which made the pairs of them the slow part of the read on v3
    for k in range(len(out) - 1):
        a, d, b = out[k].shape
        Q, R = np.linalg.qr(out[k].reshape(a*d, b))
        out[k] = Q.reshape(a, d, Q.shape[1])
        out[k + 1] = np.tensordot(R, out[k + 1], axes=(1, 0))
    return MPS(chain, cpp_handle=s.mps_from_site_arrays(out))


def _sum_sigma(chain, basis, C, e0, Hb):
    """sigma_j = ||(H - <H>_j)|psi_j>|| for psi_j = sum_a C[a, j] |b_a>
    (normalized), from the pairs of the vectors h_a = (H - e0)|b_a>,
    formed exactly (_exact_apply):

        var_j = c^H G2 c/n2 - mu_j^2,  mu_j = Re(c^H X c)/n2,

    G2[a, b] = <h_a|h_b>, X = Hb - e0 S with Hb[a, b] = <b_a|H|b_b> (the
    matrix the route diagonalized), n2 = c^H S c. Its rounding error is
    estimated as

        dvar_j = ROUNDOFF [sum_a |c_a|^2 (||h_a|| + |mu_j| ||b_a||)^2
                 + 2 |mu_j| sum_a |c_a|^2 (||h_a|| + |e0| ||b_a||) ||b_a||]/n2
                 + 2 sigma_j ROUNDOFF W_H sum_a |c_a| ||b_a||/sqrt(n2),

    ROUNDOFF the rounding of a pair element on L sites, 8 eps sqrt(L)
    (mpssum._roundoff), the first two terms the pair elements (the variance is a small
    difference of them, so it loses the digits of the cancellation twice;
    the second one is X, rounded on the scale of H b_a), the last the
    rounding of the vectors h_a, W_H the sum of the moduli of the
    coefficients of H - e0. Returns (sigma, dsigma), dsigma the half width
    of the range of sigma that var_j +- dvar_j gives."""
    from .. import multioperator
    from ..mpssum import _roundoff
    ROUNDOFF = _roundoff(chain)  # 8 eps sqrt(L), as MPSSum takes it
    s = chain._session
    from ..multioperatortk.staticoperator import symbolic
    Hs = symbolic(chain.hamiltonian) - e0*multioperator.identity()
    terms = Hs.to_terms()
    WH = float(sum(abs(c) for c, _ in terms))
    M = s.build_operator(terms)
    W = [np.asarray(x) for x in _mpo_site_arrays(chain, M)]
    h = [_exact_apply(chain, W, b).cpp_handle for b in basis.states]
    N = basis.n
    S = basis.gram()
    X = Hb - e0*S
    G2 = np.zeros((N, N), dtype=complex)
    for a in range(N):
        for c in range(a, N):
            G2[a, c] = s.overlap(h[a], h[c])
            G2[c, a] = np.conj(G2[a, c])
    nb = np.sqrt(np.abs(np.real(np.diag(S))))
    nh = np.sqrt(np.abs(np.real(np.diag(G2))))
    n2 = np.real(np.einsum("aj,ab,bj->j", C.conj(), S, C))
    mu = np.real(np.einsum("aj,ab,bj->j", C.conj(), X, C))/n2
    var = np.real(np.einsum("aj,ab,bj->j", C.conj(), G2, C))/n2 - mu**2
    sig = np.sqrt(np.maximum(var, 0.))
    c2 = np.abs(C)**2
    am = np.abs(mu)[None, :]
    dvar = ROUNDOFF*np.sum(c2*((nh[:, None] + am*nb[:, None])**2
                               + 2.*am*(nh + abs(e0)*nb)[:, None]
                               * nb[:, None]), axis=0)/n2
    dvar += 2.*sig*ROUNDOFF*WH*np.sum(np.abs(C)*nb[:, None],
                                      axis=0)/np.sqrt(n2)
    hi = np.sqrt(np.maximum(var, 0.) + dvar)
    lo = np.sqrt(np.maximum(var - dvar, 0.))
    return sig, 0.5*(hi - lo)


def _sigma_fallback(e, sig, dsig, ranges=()):
    """The states whose sigma is not known well enough from the
    coefficients: dsigma above SIGMA_TOL of sigma, or close enough to an
    edge of a test that reads it to change its outcome. The tests compare
    the split |e_m - e_n| of two states, minus or plus sigma_m + sigma_n,
    with a number: the degeneracy test of lineshape.Lines (minus, against
    DEG_TOL of the width of the spectrum; it also decides which pairs are
    lines there), and _line_finals for each range (lo, hi) of ranges (plus
    against lo, minus against hi)."""
    from . import lineshape
    bad = dsig > SIGMA_TOL*sig
    deg = lineshape.DEG_TOL*max(np.max(e) - np.min(e), 0.) + 1e-15
    gap = np.abs(e[:, None] - e[None, :])
    er = sig[:, None] + sig[None, :]
    der = dsig[:, None] + dsig[None, :]
    edges = [(-1., deg)]
    for lo, hi in ranges:
        edges += [(1., lo), (-1., hi)]
    near = np.zeros(gap.shape, dtype=bool)
    for sgn, x in edges:
        near |= np.abs(gap + sgn*er - x) <= der
    np.fill_diagonal(near, False)
    return bad | np.any(near, axis=1)


def _sum_spectrum(chain, basis, Cf, e, e0, V, D, Hop, site_weights=None,
                  route="KRYLOV", reached=None, ranges=(), charges=None):
    """ESRSpectrum of the eigenstates sum_a Cf[a, j] |b_a> of a basis
    (mpssum.MPSBasis), read from the coefficients: normalized by the Gram
    matrix, V, D and K as C^H O_b C with O_b the matrices of the basis
    (pair traces for a one-site operator), and sigma from the pairs of
    (H - e0)|b_a> (_sum_sigma). e are the energies relative to the lowest,
    e0 the absolute energy of the lowest, Hop the StaticOperator of H whose
    matrix the basis holds, ranges the (lo, hi) ranges that _line_finals
    will read sigma against. A state whose sigma is not known
    well enough from the coefficients (_sigma_fallback) is contracted and
    its sigma is vev.energy_variance, as the route did for every state;
    their number is sigma_fallback on the spectrum. No warning is given
    (the author's pick of 2026-12-02): the switch changes how an error bar
    is measured and nothing else, and a state converged to rounding always
    takes it. The states are contracted only when spec.states is read."""
    from .. import vev
    w = _weights(chain, site_weights)
    S = basis.gram()
    n2 = np.real(np.einsum("aj,ab,bj->j", Cf.conj(), S, Cf))
    C = Cf/np.sqrt(n2)
    n = C.shape[1]

    def matrix(op, herm=True):
        M = _H(C) @ basis.matrix(op, hermitian=herm) @ C
        return M if charges is None else M*charges.mask(chain, op)

    Vm = matrix(V)
    Dm = matrix(D)
    Sz, Sp = site_operators(chain)
    site_matrices = [(k, matrix(Sz[k]), matrix(Sp[k], herm=False))
                     for k in range(len(w)) if w[k] != 0.]
    sigma, dsig = _sum_sigma(chain, basis, C, e0,
                             basis.matrix(Hop, hermitian=True))
    states = _ContractedStates(chain, basis, C)
    fall = np.flatnonzero(_sigma_fallback(np.asarray(e), sigma, dsig,
                                          ranges))
    H = chain.hamiltonian
    for j in fall:
        sigma[j] = np.sqrt(max(np.real(vev.energy_variance(
            chain, H, wf=states[j])), 0.))
    spec = ESRSpectrum(e, Vm, Dm,
                       [(w[k], z, p) for k, z, p in site_matrices],
                       sigma=sigma, route=route, reached=reached)
    spec.states = states
    spec.site_matrices = site_matrices
    spec.sigma_fallback = len(fall)
    return spec


def _mpo_site_arrays(chain, M):
    """The site arrays (left link, bra, ket, right link) of an MPO of the
    chain's session (v3 or "python")"""
    if chain.itensor_version == "python":
        from ..pyitensor import task
        return task.mpo_arrays(M)
    return chain._session.mpo_site_arrays(M)


def _tangent_to_mps(ts, T):
    """The tangent vector sum_l A_1..A_{l-1} T_l B_{l+1}..B_L of the
    tangent space ts as MPS site arrays of twice the bond dimension: the
    bond carries whether T has been placed to the left (then B follows) or
    not (then A), so that site l is [[B_l, 0], [T_l, A_l]]."""
    from ..pyitensor import backend
    As = [np.asarray(backend.to_host(a)) for a in ts.As]
    Bs = [np.asarray(backend.to_host(b)) for b in ts.Bs]
    Ts = [np.asarray(backend.to_host(x)) for x in T]
    L = len(As)
    if L == 1:
        return [Ts[0]]
    out = []
    for l in range(L):
        A, B, X = As[l], Bs[l], Ts[l]
        a, d, b = A.shape
        dt = np.result_type(A, B, X)
        if l == 0:
            M = np.zeros((1, d, 2*b), dtype=dt)
            M[:, :, :b] = X
            M[:, :, b:] = A
        elif l == L - 1:
            M = np.zeros((2*a, d, 1), dtype=dt)
            M[:a] = B
            M[a:] = X
        else:
            M = np.zeros((2*a, d, 2*b), dtype=dt)
            M[:a, :, :b] = B
            M[a:, :, :b] = X
            M[a:, :, b:] = A
        out.append(M)
    return out


def _span_weight(chain, Q, p):
    """The weight of the unit MPS p in the span of the MPS Q"""
    G = np.array([[chain.overlap(a, b) for b in Q] for a in Q])
    c = np.array([chain.overlap(a, p) for a in Q])
    w = c.conj() @ np.linalg.pinv(G, rcond=SPAN_RCOND, hermitian=True) @ c
    return float(np.real(w))


def _drop_copies(chain, low, elow, finals, isline, efin, tol):
    """The final states of the lines (finals with isline), then the
    relaxation partners that are not copies of the vectors already kept: a
    partner with more than COPY_WEIGHT of its weight in the span of the
    states below the window, the lines and the partners kept before it
    within tol of its energy (efin, elow) is dropped. The tangent spaces
    of the populated states reach the same eigenstates, so most partners
    are copies: 52 of 60 on 14 spins (J = 30 GHz, T = 0.05 K), many of them
    poorly converged (true residuals up to 0.6 GHz). They left the common
    eigenproblem ill-conditioned and moved V and D of the ground state by
    3e-6 (an overlap cut of 1e-12 or 1e-8 instead of 1e-10 gave 6.3e-7 and
    4e-5 of the peak; keeping only the 23 partners with a true residual
    below ritz_tol, mostly well converged copies, 1.6e-7). With every
    partner the curve was 1.1e-6 of the peak off ED in 306 s, without the
    copies 1.6e-7 in 216 s, and 3.3e-7 without any partner, which misses
    two of the 58 states ED keeps; on 10 spins with no tip field in H,
    1.1e-6 and 4.8e-7. On both chains every copy had a weight of 0.994 or
    more and every partner kept had no vector within tol of its energy, so
    COPY_WEIGHT decides nothing there. The low states are already
    normalized."""
    def unit(w):
        return w*(1./np.sqrt(abs(chain.overlap(w, w))))
    ref = list(zip(low, elow))
    ref += [(unit(f), x) for f, l, x in zip(finals, isline, efin) if l]
    out = [f for f, l in zip(finals, isline) if l]
    for f, l, x in zip(finals, isline, efin):
        if l: continue
        fu = unit(f)
        near = [q for q, y in ref if abs(y - x) < tol]
        if near and _span_weight(chain, near, fu) > COPY_WEIGHT:
            continue
        out.append(f)
        ref.append((fu, x))
    return out


def check_mps_krylov(chain):
    """Refuse what mps_krylov_spectrum has no route for, before any solve"""
    if chain.itensor_version not in (3, "python"):
        raise NotImplementedError(
            "get_esr_spectrum(mode=\"DMRG\", submode=\"KRYLOV\") runs on "
            "itensor_version=3 and \"python\" only (got %r)"
            % (chain.itensor_version,))


def _drive_space(chain, Ms, Ws, Wv, nkry, top):
    """The tangent space that holds V|m> for a drive with terms on more
    than one MPS site (the spin of a spinful fermion spans its two
    spin-orbital sites). P V|m> is exact in the one-site tangent space for a
    sum of one-site terms only, so here the space is checked and enlarged as
    for the Kondo spectrum (taskdmrg._checked_space, for the lines below
    top), and the call raises when a part of V|m> stays outside."""
    from ..pyitensor import task
    from .. import taskdmrg
    space, check = taskdmrg._checked_space(Ms, Ws, [(Wv, Wv)], nkry, top,
                                           chain.maxm)
    if check is not None and check["missing"] > taskdmrg.MISSING_TOL:
        raise ValueError(
            "get_esr_spectrum(mode=\"DMRG\", submode=\"KRYLOV\"): %.2g of the "
            "weight of V|m> lies outside the largest tangent space of a "
            "populated state that was tried, so final states can be missing; "
            "use submode=None, the lowest eigenstates" % check["missing"])
    if isinstance(space, str):
        return task.TangentSpace(Ms, Ws,
                                 pad_bonds="full" if space == "full" else None)
    return space


def mps_krylov_spectrum(chain, V, D, emax, epop, window, kT, nkry, ritz_tol,
                        solved, site_weights=None, read=None):
    """ESRSpectrum on DMRG from the eigenstates below the window and the
    final states of the window lines found in the tangent space (TASK).

    The lowest DMRG eigenstates, solved a SolvedStates that is not
    complete, must reach max(epop, window[0]):
    the populated states, and the states below the window, into which the
    upper states of the lines relax (without the one empty state below
    the window of a 14-spin chain, the widths were 5% off and the curve
    8%). From every populated state m, a block Krylov space of nkry steps
    of P(H - E_m)P in the one-site tangent space of m, started from P V|m>
    (pyitensor/task.py), gives Ritz states; those on a line of the window
    (|<n|V|m>|^2 above LINE_TOL of the strongest line out of m) must have a
    tangent-space residual below ritz_tol, or the call raises and asks for
    more nkry. They are formed as MPS (_tangent_to_mps, truncated to maxm
    by a sum), together with the converged Ritz states between the window
    bottom and emax as relaxation partners, those that copy a vector
    already kept dropped (_drop_copies). H is diagonalized in the span of
    all of them and of the low states (generalized eigenproblem, linearly
    dependent directions dropped), and the eigenstates up to emax are
    formed as MPS sums and read as on the eigenstate route
    (_states_spectrum), sigma included for
    the states below the window and the final states of the window lines
    (the other eigenstates of the basis are relaxation partners, with
    sigma set to 0, as on ED).
    On 14 spins at J = 30 GHz, T = 0.05 K with a tip field it agrees with
    ED to 1.6e-7 of the peak, in 216 s on one core (189 s and 3.3e-7
    without the relaxation partners, which miss two of the 58 states).

    The partners above the window are only those the tangent spaces of the
    populated states reach from V|m>, so a sector that V and H never reach
    (the T+ and T- of an S-T0 line when the tip moment is along the field)
    is missing from them. There is no closing stage here, as there is on
    ED: seeding the tangent-space Krylov space with S^a_k|n> would take a
    start block of 3 vectors per site and final state, each with a store of
    nkry steps. _mps_guard checks the closure instead and raises, naming
    submode=None."""
    from ..pyitensor import task, backend
    from ..mps import MPS
    from ..multioperatortk.staticoperator import StaticOperator
    from .. import mpssum
    s = chain._session
    ecut = max(epop, window[0])
    w = _weights(chain, site_weights)
    ws, e = solved.ws, solved.e
    if not e[-1] > ecut:
        raise ValueError(
            "get_esr_spectrum(mode=\"DMRG\", submode=\"KRYLOV\"): the %d "
            "lowest states reach %.4g above the ground state, but every "
            "state below the window and every populated state, up to %.4g, "
            "is needed; raise nstates" % (len(ws), e[-1], ecut))
    low = [y*(1./np.sqrt(abs(chain.overlap(y, y))))
           for y, x in zip(ws, e) if x <= ecut]
    elow = e[e <= ecut]
    Ws = _mpo_site_arrays(chain, s.H if chain.itensor_version == "python"
                          else s.hamiltonian_mpo())
    Wv = _mpo_site_arrays(chain, s.build_operator(V.to_terms()))
    several = any(len({f[1] for f in fs}) > 1 for _, fs in V.to_terms())
    # the tangent-space Krylov space of every populated state, one at a
    # time: a store of nkry steps is about 0.5 GB on 14 spins at maxm=64,
    # so each is dropped before the next is built
    finals, isline, efin, nbad, nneed, worst = [], [], [], 0, 0, 0.
    for m, x in zip(low, elow):
        if x > epop: continue
        Ms = s.mps_site_arrays(m.cpp_handle)
        ts = (_drive_space(chain, Ms, Ws, Wv, int(nkry), window[1])
              if several else task.TangentSpace(Ms, Ws))
        b = ts.project_operator(Wv)
        store, cnt, Hq, (jl, R) = task.block_krylov(ts, [b], int(nkry),
                                                    residual=True)
        th, U = np.linalg.eigh(Hq)
        res = np.zeros(cnt)
        if len(R):
            Ul = U[jl:, :]
            res = np.sqrt(np.abs(np.einsum("jf,jk,kf->f", Ul.conj(), R, Ul)))
        ov = np.asarray(backend.to_host(
            backend.row_overlaps(store, ts.flat(b), cnt)))[:cnt]
        strength = np.abs(U.conj().T @ ov)**2
        inwin = ((np.abs(th) + res >= window[0])
                 & (np.abs(th) - res <= window[1]))
        strength = strength*inwin
        # relative to the strongest line of this populated state, so that
        # the final states of a weakly populated one are kept as well: they
        # are relaxation partners too (relative to the strongest line of
        # all, the curve was 1.9e-5 of the peak off on 10 spins, 2.3e-6 so)
        smax = np.max(strength) if len(strength) else 0.
        line = (strength > LINE_TOL*smax) & (smax > 0.)
        nneed += int(np.sum(line))
        bad = line & (res > ritz_tol)
        if np.any(bad):
            nbad += int(np.sum(bad))
            worst = max(worst, float(np.max(res[bad])))
        elif not nbad:
            # the converged Ritz states between the window bottom and emax
            # too, as relaxation partners: with the window lines alone a
            # chain without a tip field in H was 4.3e-5 of the peak off on
            # 10 spins (the states V never reaches), 1.1e-6 with them, for
            # 15% more time (a review of 2026-11-21); those that copy a
            # vector already in the basis are dropped after the loop
            # (_drop_copies)
            keep = line | ((res <= ritz_tol) & (x + th <= emax)
                           & (x + th > ecut))
            for k in np.flatnonzero(keep):
                T = task.ritz_vector((ts, store, cnt), U[:, k])
                h = s.mps_from_site_arrays(_tangent_to_mps(ts, T))
                h = s.sum_mps_weighted([h, h], [0.5, 0.5]) # truncated to maxm
                finals.append(MPS(chain, cpp_handle=h))
                isline.append(bool(line[k]))
                efin.append(float(x + th[k]))
        del ts, store, b
    if nbad:
        raise ValueError(
            "get_esr_spectrum(mode=\"DMRG\", submode=\"KRYLOV\"): %d of the "
            "%d final states of the lines in the window are not converged "
            "in the tangent space (largest residual %.3g, ritz_tol %.3g); "
            "raise nkry (%d)" % (nbad, nneed, worst, ritz_tol, nkry))
    finals = _drop_copies(chain, low, elow, finals, isline, efin, ritz_tol)
    # one basis: the low states and the final states, which are nearly
    # parallel when two populated states reach the same final state
    basis = mpssum.MPSBasis(chain, low + finals)
    basis.pair_traces()
    S = basis.gram()
    Hop = StaticOperator(chain.hamiltonian, chain)
    Hb = basis.matrix(Hop, hermitian=True)
    sv, Us = np.linalg.eigh(S)
    ind = sv > OVERLAP_CUT*np.max(sv)
    X = Us[:, ind]/np.sqrt(sv[ind])
    E, C = np.linalg.eigh(X.conj().T @ Hb @ X)
    Cf = X @ C
    # the eigenstates of definite charge, where two levels of different
    # charge are close (_separate_charges, on the coefficients here)
    charges = None
    found = _block_charges(chain, w)
    if found:
        Ns, N2s = [[_H(Cf) @ basis.matrix(x[k], hermitian=True) @ Cf
                    for x in found] for k in (1, 2)]
        R, E, q, leak, _ = _charge_rotation(E, Ns, N2s)
        Cf = Cf @ R
        charges = _Charges([name for name, _, _ in found], q, leak)
    sel = np.flatnonzero(E - E[0] <= emax)
    if charges is not None: charges = charges[sel]
    # The eigenstates are read from their coefficients on the basis
    # (_sum_spectrum): V, D, K and the norms from the pair traces, sigma
    # from the pairs of (H - E0)|b_a>, and no eigenstate is contracted into
    # one MPS, which was 40 to 80% of the call on "python" (10 to 14 spins)
    # and 21 to 37% on v3 (12 and 14 spins). The read is used on every
    # backend and at every size (the author's pick of 2026-12-02), so that
    # v3 and "python" take one route and raise in the same cases; where
    # maxm limits the bond of (H - E0)|b_a> its sigma is the slow part on
    # v3 (20 spins at maxm=32: the call 24% slower than with the
    # contraction, docs/development.md 4.12). When the closure guard runs
    # (_sector_blocked) it needs every final state as an MPS and its
    # matrix elements between the contracted states, so the states are
    # contracted and read as before.
    Sp = site_operators(chain)[1]
    if _sector_blocked(chain, [Sp[k] for k in range(len(w)) if w[k] != 0.]):
        states = [basis.contract(Cf[:, j]) for j in sel]
        spec = _states_spectrum(chain, states, E[sel] - E[sel][0], V, D,
                                site_weights, route="KRYLOV",
                                reached=e[-1], charges=charges)
    else:
        spec = _sum_spectrum(chain, basis, Cf[:, sel], E[sel] - E[sel][0],
                             E[sel][0], V, D, Hop, site_weights,
                             route="KRYLOV",
                             reached=e[-1],
                             ranges=(window, window if read is None else read),
                             charges=charges)
    # The energy error sigma counts for the states below the window and the
    # final states of the lines that are read (read: the window and
    # lineshape.READ_MARGIN half widths around it, reached give or take the
    # error of the two energies), whose positions matter. The other
    # eigenstates of the basis are relaxation partners or ends of lines
    # further out, which act through their tails, and those above the top
    # of the margin, where the basis does not span every eigenstate, are
    # mixtures: on 12 spins (cutoff 1e-14) their errors were 0.1 to 2 GHz
    # between 35.9 and 39.2 GHz, the same for an overlap cut of 1e-10,
    # 1e-7 or 1e-4, and in the degeneracy tolerance they made two of them a
    # "level crossing". As on ED (ed_krylov_spectrum), theirs is set to 0.
    if read is None:
        read = window
    ee = spec.e
    popm = ee <= epop
    line = _line_finals(ee, spec.V, spec.sigma, popm, read)
    finals = _line_finals(ee, spec.V, spec.sigma, popm, window)
    spec.sigma_measured = spec.sigma
    spec.sigma = np.where(line | (ee <= ecut), spec.sigma, 0.)
    if charges is not None: # of the states whose lines are read
        spec.charges = charges[line | (ee <= ecut)]
    _mps_guard(chain, spec, Hop, E[sel][0], finals, V,
               _weights(chain, site_weights), emax, kT)
    return spec


def _line_finals(e, V, err, popm, rng):
    """The final states of the lines out of the populated states (popm)
    whose position, give or take the error err of its two energies, lies in
    rng = (lo, hi), with |V_nm|^2 above LINE_TOL of the strongest such line
    out of the same m"""
    v2 = np.abs(V)**2
    de = np.abs(e[:, None] - e[None, :])
    er = err[:, None] + err[None, :]
    inwin = (de + er >= rng[0]) & (de - er <= rng[1])
    line = np.zeros(len(e), dtype=bool)
    for m in np.flatnonzero(popm):
        col = v2[:, m]*inwin[:, m]
        if np.max(col) > 0.:
            line |= col > LINE_TOL*np.max(col)
    return line


def _H(X):
    """The adjoint of a dense array, without a copy when it is real"""
    return X.conj().T if np.iscomplexobj(X) else X.T


def _witnesses(wk):
    """The witness operators of the closure guard for the weights wk (> 0)
    of the sites that relax: a list of (n, 3) arrays, the coefficients of
    each witness on (S^z_k, S^+_k, S^-_k) of those sites, and the factor
    that turns the sum of the measures of the witnesses into the measure of
    the Korringa kernel, sum_m K[m, n] delta(E - E_m) (see GUARD_TOL)"""
    wk = np.asarray(wk, dtype=float)
    scale = np.sqrt(np.column_stack([wk, 0.5*wk, 0.5*wk]))
    if scale.size <= GUARD_WITNESSES:
        out = []
        for i, a in np.ndindex(scale.shape):
            c = np.zeros(scale.shape)
            c[i, a] = scale[i, a]
            out.append(c)
        return out, 1.
    rng = np.random.default_rng(GUARD_SEED)
    out = [scale*rng.standard_normal(scale.shape)
           for _ in range(GUARD_WITNESSES)]
    return out, 1./GUARD_WITNESSES


def _guard_verdict(e, K, idx, kT, norm, miss_w, miss_r, nv, miss_v, label):
    """Raise when a final state of a window line sends more than GUARD_TOL
    of its relaxation rate into states below emax outside the basis, or
    when a second photon from it reaches such states; idx are the finals,
    norm, miss_w and miss_r the weight of the witnesses, and the weight and
    the rate of their parts outside the basis below emax, nv and miss_v the
    same weights for V|n>."""
    kept = np.zeros(len(idx))
    for j, n in enumerate(idx):
        others = np.arange(len(e)) != n
        kept[j] = np.sum(K[others, n]*rates.phi(e[n] - e[others], kT))
    bad = (miss_w > GUARD_TOL*norm) & (miss_r > GUARD_TOL*(kept + miss_r))
    if np.any(bad):
        share = miss_r/np.maximum(kept + miss_r, 1e-300)
        j = np.flatnonzero(bad)[np.argmax(share[bad])]
        raise ValueError(
            "get_esr_spectrum(%s): the final state of a line in the window "
            "at %.6g above the lowest state (in the units of H) sends %.3g of "
            "its relaxation rate into states below emax that the Krylov basis "
            "does not hold: the space reached from V|m> misses relaxation "
            "partners, for instance the other sectors of a quantum number of "
            "H that the drive conserves and the spin operators of the "
            "relaxation do not (a tip moment along the field). Use "
            "submode=None, the eigenstates up to the top of the window"
            % (label, e[idx[j]], share[j]))
    badv = miss_v > GUARD_TOL*nv
    if np.any(badv):
        share = miss_v/np.maximum(nv, 1e-300)
        j = np.flatnonzero(badv)[np.argmax(share[badv])]
        raise ValueError(
            "get_esr_spectrum(%s): the drive takes the final state of a line "
            "in the window at %.6g above the lowest state (in the units of H) "
            "into states below emax that the Krylov basis does not hold (%.3g "
            "of |V|n>|^2), the upper states of a second photon. Use "
            "submode=None, the eigenstates up to the top of the window"
            % (label, e[idx[j]], share[j]))


def _below_emax(th, om, e0, en, emax, kT):
    """The weight and the relaxation rate from a state at en (both relative
    to the lowest state) of the Ritz values th (absolute) and weights om of
    a Lanczos measure, counting those at most emax above the lowest state,
    e0 its absolute energy"""
    x = np.asarray(th) - e0
    below = x <= emax
    if not np.any(below):
        return 0., 0.
    om = np.asarray(om)[below]
    return float(np.sum(om)), float(np.sum(om*rates.phi(en - x[below], kT)))


def _mps_lanczos(chain, Hop, r, steps):
    """(theta, weight): the Ritz values of `steps` Lanczos steps of H (the
    StaticOperator Hop) from the MPS r, and their Gauss weights times
    ||r||^2, the quadrature of the spectral measure of r. Each new vector
    is orthogonalized against the two before it, as a weighted MPS sum
    truncated to the chain's maxm."""
    from ..mps import MPS
    s = chain._session
    n2 = float(np.real(chain.overlap(r, r)))
    if not n2 > 0.:
        return np.zeros(0), np.zeros(0)
    v = r*(1./np.sqrt(n2))
    prev, b = None, 0.
    alpha, beta = [], []
    for j in range(int(steps)):
        x = Hop*v
        a = float(np.real(chain.overlap(v, x)))
        alpha.append(a)
        if j == int(steps) - 1:
            break
        hs, cs = [x.cpp_handle, v.cpp_handle], [1.+0j, complex(-a)]
        if prev is not None:
            hs.append(prev.cpp_handle)
            cs.append(complex(-b))
        x = MPS(chain, cpp_handle=s.sum_mps_weighted(hs, cs))
        b = np.sqrt(max(float(np.real(chain.overlap(x, x))), 0.))
        top = max(np.max(np.abs(alpha)), max(beta) if beta else 0.)
        if not b > LANCZOS_BREAK*top:
            break
        beta.append(b)
        prev, v = v, x*(1./b)
    m = len(alpha)
    T = (np.diag(alpha) + np.diag(beta[:m - 1], 1)
         + np.diag(beta[:m - 1], -1))
    th, Y = np.linalg.eigh(T)
    return th, n2*np.abs(Y[0])**2


def _sector_blocked(chain, ops):
    """Whether H conserves a charge of the site types (Sz, Nf) that one of
    the operators ops changes, or the total spin along any axis
    (_conserves_a_spin_axis): the tangent spaces of the populated states
    then stay in the sectors V reaches from them, and the relaxation
    partners in the sectors next to those are never in them"""
    from ..multioperatortk import charge
    names = charge.conserved_qn_names(chain, chain.hamiltonian)
    for op in ops:
        if not names: break
        q = charge.multioperator_charge(chain, op, names)
        if q is None or any(x != 0 for x in q):
            return True
    return len(ops) > 0 and _conserves_a_spin_axis(chain)


def _conserves_a_spin_axis(chain):
    """Whether [H, n.S_tot] = 0 for some direction n, for instance a field
    along x or along a tilted tip moment: the Gram matrix of the three
    vectors [H, S^a_tot]|r>, |r> a random MPS (seed AXIS_SEED) and nothing
    truncated, then has a null vector n (below AXIS_TOL of the products it
    is a difference of)."""
    s = chain._session
    Ws = [np.asarray(x) for x in _mpo_site_arrays(
        chain, s.H if chain.itensor_version == "python"
        else s.hamiltonian_mpo())]
    rng = np.random.default_rng(AXIS_SEED)
    r = []
    for l, W in enumerate(Ws):
        shape = (1 if l == 0 else 2, W.shape[1], 1 if l == len(Ws) - 1 else 2)
        A = rng.standard_normal(shape) + 1j*rng.standard_normal(shape)
        r.append(A/np.linalg.norm(A))

    def apply(W, As):
        out = []
        for w, A in zip(W, As):
            T = np.einsum("aijb,xjy->axiby", w, A)
            a, x, i, b, y = T.shape
            out.append(T.reshape(a*x, i, b*y))
        return out

    def overlap(As, Bs):
        E = np.ones((1, 1))
        for A, B in zip(As, Bs):
            E = np.einsum("xy,xib->yib", E, A.conj())
            E = np.einsum("yib,yic->bc", E, B)
        return E[0, 0]

    Hr = apply(Ws, r)
    left, right = [], []
    for ops in (chain.Sx, chain.Sy, chain.Sz):
        M = [np.asarray(x) for x in _mpo_site_arrays(
            chain, s.build_operator(sum(list(ops)).to_terms()))]
        left.append(apply(Ws, apply(M, r)))
        right.append(apply(M, Hr))
    v = left + right
    G = np.array([[overlap(a, b) for b in v] for a in v])
    C = G[:3, :3] - G[:3, 3:] - G[3:, :3] + G[3:, 3:]
    # n is real, so n^T C n sees the real part of C only
    low = np.linalg.eigvalsh(np.real(0.5*(C + C.conj().T)))[0]
    return bool(low <= AXIS_TOL*np.real(np.trace(G)))


def _mps_guard(chain, spec, Hop, e0, finals, V, w, emax, kT):
    """The closure guard of mps_krylov_spectrum (see GUARD_TOL), with MPS:
    for each final state n of a window line, W|n> for every witness W and
    V|n>, minus their parts on the kept states (whose overlaps are the
    matrices the spectrum was read from), resolved in energy by GUARD_STEPS
    Lanczos steps. w are the site weights and e0 the absolute energy of the
    lowest kept state.

    It runs only when H conserves a charge of the site types that S^+_k
    changes, or the total spin along some axis (_sector_blocked), the case
    where whole sectors of partners are out of reach. Without them (a field
    that turns from site to site) the tangent spaces reach the partners, and those above the margin
    are kept when converged and dropped otherwise, by design (1.1e-6 of the
    peak on 10 spins); the guard would count the dropped ones as missing,
    and how often that would refuse a chain of the plan is not measured.
    A conserved quantity of another kind (a mirror of the chain) is not
    seen."""
    from ..mps import MPS
    from ..multioperatortk.staticoperator import StaticOperator
    idx = np.flatnonzero(finals)
    if len(idx) == 0:
        return
    s = chain._session
    states = spec.states
    ks = [k for k, _, _ in spec.site_matrices]
    Sz, Sp = site_operators(chain)
    if not _sector_blocked(chain, [Sp[k] for k in ks]):
        return
    wits, factor = _witnesses(np.asarray(w)[ks])

    def outside(Op, cols, n):
        """|phi|^2, and the weight and the rate below emax of the part of
        phi = Op|n> outside the kept states, cols[i] = <i|Op|n>"""
        phi = Op*states[n]
        n2 = float(np.real(chain.overlap(phi, phi)))
        big = np.flatnonzero(np.abs(cols)**2 > 1e-14*n2)
        if n2 - np.sum(np.abs(cols[big])**2) <= 1e-3*GUARD_TOL*n2:
            return n2, 0., 0.
        r = MPS(chain, cpp_handle=s.sum_mps_weighted(
            [phi.cpp_handle] + [states[i].cpp_handle for i in big],
            [1.+0j] + [complex(-cols[i]) for i in big]))
        th, om = _mps_lanczos(chain, Hop, r, GUARD_STEPS)
        return (n2,) + _below_emax(th, om, e0, spec.e[n], emax, kT)

    norm = np.zeros(len(idx))
    miss_w = np.zeros(len(idx))
    miss_r = np.zeros(len(idx))
    for c in wits:
        O = 0
        M = 0.
        for i, (k, z, p) in enumerate(spec.site_matrices):
            Sm = chain.Sx[k] - 1j*chain.Sy[k]
            for a, (op, mat) in enumerate(((Sz[k], z), (Sp[k], p),
                                           (Sm, p.conj().T))):
                if c[i, a] != 0.:
                    O = O + float(c[i, a])*op
                    M = M + float(c[i, a])*mat
        Ow = StaticOperator(O, chain)
        for j, n in enumerate(idx):
            n2, mw, mr = outside(Ow, M[:, n], n)
            norm[j] += factor*n2
            miss_w[j] += factor*mw
            miss_r[j] += factor*mr
    nv = np.zeros(len(idx))
    miss_v = np.zeros(len(idx))
    Vop = StaticOperator(V, chain)
    for j, n in enumerate(idx):
        nv[j], miss_v[j], _ = outside(Vop, spec.V[:, n], n)
    _guard_verdict(spec.e, spec.K, idx, kT, norm, miss_w, miss_r, nv, miss_v,
                   "mode=\"DMRG\", submode=\"KRYLOV\"")


def _orth(B, Q):
    """B projected twice on the complement of the columns of Q, and an
    orthonormal basis of what is left above DROP_TOL"""
    scale = float(np.max(np.linalg.norm(B, axis=0))) if B.size else 0.
    if scale == 0.:
        return B[:, :0]
    for _ in range(2):
        B = B - Q @ (Q.conj().T @ B)
    U, sv, _ = np.linalg.svd(B, full_matrices=False)
    return U[:, sv > DROP_TOL*scale]


def _rayleigh_ritz(Hs, Q, emax, width):
    """(theta, y, cand, res): the Ritz values theta (sorted) of H in the
    span of the orthonormal columns of Q, the Ritz vectors being Q @ y, and
    of the Ritz states up to emax + width above the lowest the ones whose
    residual ||(H - theta)|u>|| reaches below emax (an eigenvalue lies
    within it), with those residuals. H Q is formed CHUNK columns at a time
    and not kept."""
    N = Q.shape[1]
    Hk = np.empty((N, N), dtype=np.result_type(Q.dtype, Hs.dtype))
    QH = _H(Q)
    for c0 in range(0, N, CHUNK):
        Hk[:, c0:c0 + CHUNK] = QH @ (Hs @ Q[:, c0:c0 + CHUNK])
    theta, y = np.linalg.eigh(0.5*(Hk + _H(Hk)))
    del Hk
    cand = np.flatnonzero(theta - theta[0] <= emax + width)
    res = np.empty(len(cand))
    for c0 in range(0, len(cand), CHUNK):
        sel = cand[c0:c0 + CHUNK]
        U = Q @ y[:, sel]
        R = Hs @ U - U*theta[sel][None, :]
        res[c0:c0 + CHUNK] = np.linalg.norm(R, axis=0)
    inside = theta[cand] - theta[0] - res <= emax
    return theta, y, cand[inside], res[inside]


def _ed_lines(e, Vm, res, epop, kT, window, carry=None):
    """(popm, need): the populated states (up to epop above the lowest, and
    those with a weight in carry, the populations under the drive relative
    to the largest) and the final states of the lines in the window out of
    them, those n with |V_nm|^2 p_m above LINE_TOL of the strongest line and
    |E_n - E_m| in the window give or take the residual of n"""
    popm = e <= epop
    p = np.zeros(len(e))
    p[popm] = np.exp(-e[popm]/kT) if kT > 0. else (e[popm] == 0.)
    if carry is not None:
        p = np.maximum(p, carry)
        popm = popm | (carry > 0.)
    strength = np.abs(Vm)**2*p[None, :] # zero unless m is populated
    de = np.abs(e[:, None] - e[None, :])
    inwin = (de + res[:, None] >= window[0]) & (de - res[:, None] <= window[1])
    smax = np.max(strength*inwin) if strength.size else 0.
    line = inwin & (strength > LINE_TOL*smax) & (smax > 0.)
    return popm, np.any(line, axis=1)


def _move_weights(U, Uo, p):
    """The weights p of the Ritz states Uo on the Ritz states U of a larger
    space, zero where they are below half the smallest one of p"""
    q = np.abs(_H(U) @ Uo)**2 @ p
    q[q < 0.5*np.min(p[p > 0.])] = 0.
    return q


def _residuals(Hs, U, th, res, tol):
    """(H - th)|u> of the Ritz states U whose residual is above tol"""
    loose = res > tol
    return Hs @ U[:, loose] - U[:, loose]*th[loose][None, :]


def _check_finals(need, res, ritz_tol, nkry):
    bad = need & (res > ritz_tol)
    if np.any(bad):
        raise ValueError(
            "get_esr_spectrum(submode=\"KRYLOV\"): %d of the %d final states "
            "of the lines in the window are not converged (largest residual "
            "%.3g, ritz_tol %.3g); raise nkry (%d)"
            % (np.sum(bad), np.sum(need), np.max(res[bad]), ritz_tol, nkry))


def _sparse_operator(edobj, op):
    """The ED matrix of op as a csr matrix, real when its imaginary part is
    exactly zero"""
    M = sp.csr_matrix(edobj.get_operator(op))
    if edkondo._imag_is_zero(M):
        return _part(M, np.real)
    return sp.csr_matrix(M, dtype=complex)


def _closing_start(mats, X, rest=None):
    """The start of the closing stage: M X for every matrix of mats, and the
    columns of rest, or CLOSE_WIDTH random combinations of all of them when
    there are more than CLOSE_WIDTH (see CLOSE_WIDTH)"""
    nr = 0 if rest is None else rest.shape[1]
    if len(mats)*X.shape[1] + nr <= CLOSE_WIDTH:
        return np.hstack([M @ X for M in mats] + ([rest] if nr else []))
    rng = np.random.default_rng(CLOSE_SEED)
    out = 0.
    for M in mats:
        out = out + M @ (X @ rng.standard_normal((X.shape[1], CLOSE_WIDTH)))
    if nr:
        out = out + rest @ rng.standard_normal((nr, CLOSE_WIDTH))
    return out


def _project_out(X, Q1, blocks):
    """X projected twice on the complement of the columns of Q1 and of the
    blocks, and its coefficients on the blocks, stacked"""
    dt = np.result_type(X.dtype, Q1.dtype, *[b.dtype for b in blocks])
    X = X.astype(dt, copy=False)
    c = np.zeros((sum(b.shape[1] for b in blocks), X.shape[1]), dtype=dt)
    for _ in range(2):
        X = X - Q1 @ (_H(Q1) @ X)
        i = 0
        for b in blocks:
            d = _H(b) @ X
            X = X - b @ d
            c[i:i + b.shape[1]] += d
            i += b.shape[1]
    return X, c


def _closing_krylov(Hs, Q1, S0, nkry, top, tol):
    """An orthonormal basis Q2, orthogonal to the columns of Q1, of the
    block Krylov space of the compression of H to the complement of Q1,
    started from the columns of S0 (their part above DROP_TOL, _orth). It
    grows one block at a time, H B projected twice on the complement of Q1
    and of the space so far (the coefficients on the space are its
    projected matrix, as in krylovkondo.block_krylov), and stops when a
    block is empty (the space is exhausted), after nkry blocks, or once
    every Ritz state of the compression with an energy up to top (absolute),
    and the lowest one above it, has a residual below tol: the states the
    start reaches below emax are then converged, and more blocks would
    refine the ones above it. The residual is the norm of what the last
    block leaves outside the space, and it is checked each time the space
    has grown by CLOSE_GROWTH."""
    B = _orth(S0, Q1)
    blocks = []
    Hk = np.zeros((0, 0), dtype=np.result_type(Hs.dtype, Q1.dtype, B.dtype))
    n = checked = 0
    coupling = None
    for _ in range(int(nkry)):
        if B.shape[1] == 0: break # the space is exhausted
        k = B.shape[1]
        Hk = np.pad(Hk, ((0, k), (0, k)))
        if coupling is not None:
            Hk[n:n + k, n - coupling.shape[1]:n] = coupling
        blocks.append(B)
        n += k
        X = Hs @ B
        scale = float(np.max(np.linalg.norm(X, axis=0)))
        X, c = _project_out(X, Q1, blocks)
        Hk[:n, n - k:n] = c
        if scale > 0.:
            Ux, s, Vh = np.linalg.svd(X, full_matrices=False)
            keep = s > DROP_TOL*scale
            W = s[:, None]*Vh
        else:
            Ux, keep, W = X[:, :0], np.zeros(0, dtype=bool), np.zeros((0, k))
        B, coupling = Ux[:, keep], W[keep]
        if n >= CLOSE_GROWTH*checked:
            checked = n
            th, yk = np.linalg.eigh(0.5*(Hk + _H(Hk)))
            # the Ritz values come down from above as the space grows, so
            # the lowest one above top must be converged too: a start block
            # with most of its weight high up has none below top at first
            low = th <= top
            if not np.all(low):
                low[np.argmax(~low)] = True
            if np.all(np.linalg.norm(W @ yk[n - k:, low], axis=0) < tol):
                break
    if not blocks:
        return Q1[:, :0]
    return np.hstack(blocks)


def _lanczos_columns(Hs, R, steps):
    """For every column r of R: (theta, weight), the Ritz values of `steps`
    Lanczos steps of H from r, with full reorthogonalization, and their
    Gauss weights times ||r||^2 (the quadrature of the spectral measure of
    r); a recurrence stops at a coupling below LANCZOS_BREAK."""
    nrm = np.linalg.norm(R, axis=0)
    X = R/np.where(nrm > 0., nrm, 1.)[None, :]
    Vs = []
    alpha, beta = [], []
    for _ in range(int(steps)):
        Vs.append(X)
        W = Hs @ X
        alpha.append(np.real(np.sum(X.conj()*W, axis=0)))
        for _ in range(2):
            for Y in Vs:
                W = W - Y*np.sum(Y.conj()*W, axis=0)[None, :]
        b = np.linalg.norm(W, axis=0)
        beta.append(b)
        X = W/np.where(b > 0., b, 1.)[None, :]
    alpha, beta = np.array(alpha), np.array(beta)
    out = []
    for c in range(R.shape[1]):
        if not nrm[c] > 0.:
            out.append((np.zeros(0), np.zeros(0)))
            continue
        m = len(alpha)
        for j in range(len(alpha) - 1):
            top = max(np.max(np.abs(alpha[:j + 1, c])), np.max(beta[:j, c])
                      if j else 0.)
            if not beta[j, c] > LANCZOS_BREAK*top:
                m = j + 1
                break
        T = (np.diag(alpha[:m, c]) + np.diag(beta[:m - 1, c], 1)
             + np.diag(beta[:m - 1, c], -1))
        th, Y = np.linalg.eigh(T)
        out.append((th, nrm[c]**2*np.abs(Y[0])**2))
    return out


def _ed_guard(Hs, Vs, ops, U, e, e0, K, finals, emax, kT):
    """The closure guard of ed_krylov_spectrum (see GUARD_TOL): for each
    final state n of a window line, W|n> for every witness W and V|n>,
    minus their parts on the kept Ritz states U, resolved in energy by
    GUARD_STEPS Lanczos steps. ops are (k, w_k, S^z_k, S^+_k, S^-_k) of the
    sites that relax, and e0 the absolute energy of the lowest kept state."""
    idx = np.flatnonzero(finals)
    if len(idx) == 0:
        return
    Uf = U[:, idx]
    UH = _H(U)

    def outside(Phi):
        """per column: |phi|^2, and the weight and the rate below emax of
        the part of phi outside the kept states"""
        n2 = np.sum(np.abs(Phi)**2, axis=0)
        mw = np.zeros(len(idx))
        mr = np.zeros(len(idx))
        for c0 in range(0, len(idx), GUARD_CHUNK):
            R = Phi[:, c0:c0 + GUARD_CHUNK]
            for _ in range(2):
                R = R - U @ (UH @ R)
            r2 = np.sum(np.abs(R)**2, axis=0)
            run = np.flatnonzero(r2 > 1e-3*GUARD_TOL*n2[c0:c0 + GUARD_CHUNK])
            if len(run) == 0: continue
            for j, (th, om) in zip(run, _lanczos_columns(Hs, R[:, run],
                                                         GUARD_STEPS)):
                mw[c0 + j], mr[c0 + j] = _below_emax(th, om, e0, e[idx[c0 + j]],
                                                     emax, kT)
        return n2, mw, mr

    wits, factor = _witnesses([wk for _, wk, _, _, _ in ops])
    norm = np.zeros(len(idx))
    miss_w = np.zeros(len(idx))
    miss_r = np.zeros(len(idx))
    for c in wits:
        O = None
        for i, (_, _, z, p, m) in enumerate(ops):
            for a, M in enumerate((z, p, m)):
                if c[i, a] != 0.:
                    t = float(c[i, a])*M
                    O = t if O is None else O + t
        n2, mw, mr = outside(O @ Uf)
        norm += factor*n2
        miss_w += factor*mw
        miss_r += factor*mr
    nv, miss_v, _ = outside(Vs @ Uf)
    _guard_verdict(e, K, idx, kT, norm, miss_w, miss_r, nv, miss_v,
                   "submode=\"KRYLOV\"")


def ed_krylov_spectrum(chain, V, D, emax, epop, window, kT, nkry, ritz_tol,
                       site_weights=None, follow=None):
    """ESRSpectrum from the eigenstates up to max(epop, window[0]) above the
    lowest (the populated ones, up to epop, and every state below the
    window), the Ritz states of one block Krylov space started from V|m>
    for every populated m, and those of a closing block Krylov space, kept
    up to emax above the lowest state. window = (elo, ehi) is the energy
    range of the lines that are read (the frequency window and its margin,
    times h). Both spaces have at most nkry blocks.

    The final states of the lines in the window, those n with
    |V_nm|^2 p_m above LINE_TOL of the strongest for a populated m and
    |E_n - E_m| in the window, must be converged: their residual
    ||(H - theta)|u>|| below ritz_tol, so that an eigenvalue lies within
    it, or the call raises and asks for more nkry. The other Ritz states
    are kept as they are, as relaxation partners, whose energies and spin
    matrix elements are then approximate; this needs about half the Krylov
    space of asking every state below emax to converge (measured on 10 and
    12 spins), and their sigma is set to 0.

    The closing space starts from S^z_k|n>, S^+_k|n>, S^-_k|n> (every site
    k with a weight) and V|n>, for the states below the window and the
    converged final states n, orthogonal to everything before
    (_closing_start, _closing_krylov), and H is diagonalized again in the
    span of all of it. It holds the relaxation partners that the space of
    V|m> does not reach, the T+ and T- of an S-T0 line when the tip moment
    is along the field (2 of the 4 states of the dimer were kept without
    it, and its line came out -5.0 times the eigenstate one), and the upper
    states of a second photon (the |+1> of a saturated spin 1). The guard
    _ed_guard checks the closure at the end.

    follow makes the kept states follow the drive, as esrstm._ed_band does
    for the eigenstates: follow(spec) gives the population of every kept
    state under the drive, relative to the largest (0 where it is
    negligible), and the emax it needs. The states that carry some and have
    not started the closing space yet start it again, together with the
    residuals of the Ritz states below the new emax, until no new state
    carries population, one pass per photon. This is done up to
    algebra.maxsize states, where the space is at worst the whole one:
    above, following the weak populations of a 12-spin chain filled most of
    its 4096 states, for a change of 3e-6 of the curve, so the band stays
    emax there and followed is False on the result (esrstm warns)."""
    w = _weights(chain, site_weights)
    edobj = chain.get_ED_obj()
    Hs = sp.csr_matrix(edobj.get_hamiltonian())
    if edkondo._imag_is_zero(Hs):
        Hs = _part(Hs, np.real)
    dim = Hs.shape[0]
    if dim > algebra.maxsize:
        follow = None
    # every eigenstate below the window, into which the upper state of a
    # line relaxes, and every populated one (a 4-spin chain with an empty
    # Sz = -2 level below a line was 2.1e-2 of its peak off without it)
    ecut = max(epop, window[0])
    if dim <= algebra.maxsize:
        emu, vs = np.linalg.eigh(Hs.toarray())
    else:
        emu, vs = _low_states(Hs, ecut)
    low = emu - emu[0] <= ecut
    lowpop = (emu - emu[0] <= epop)[low]
    P = np.ascontiguousarray(vs[:, low])
    Vs = sp.csr_matrix(edobj.get_operator(V))
    if not edkondo._imag_is_zero(Vs) or np.iscomplexobj(P):
        Vs = sp.csr_matrix(Vs, dtype=complex)
        P = P.astype(complex)
        Hs = sp.csr_matrix(Hs, dtype=complex)
    else:
        Vs = _part(Vs, np.real)
    # the block Krylov space of V|m> for the populated m, orthogonal to the
    # eigenstates
    Q = P
    B = _orth(Vs @ P[:, lowpop], Q)
    for _ in range(int(nkry)):
        if B.shape[1] == 0: break # the space is exhausted
        Q = np.hstack([Q, B])
        B = _orth(Hs @ B, Q)
    # the Ritz states up to emax, and those above whose residual reaches
    # below it, tested up to one window width above emax
    width = window[1] - window[0]
    theta, y, cand, res = _rayleigh_ritz(Hs, Q, emax, width)
    U = Q @ y[:, cand]
    e = theta[cand] - theta[cand[0]]
    Vm = _transform(Vs, U)
    popm, need = _ed_lines(e, Vm, res, epop, kT, window)
    _check_finals(need, res, ritz_tol, nkry)
    # the closing stage, from the spin operators of every site that relaxes
    # and from V, applied to the states below the window and to the final
    # states of the window lines
    Sz, Sp = site_operators(chain)
    ops = []
    for k in range(len(w)):
        if w[k] == 0.: continue
        z = _sparse_operator(edobj, Sz[k])
        p = _sparse_operator(edobj, Sp[k])
        ops.append((k, w[k], z, p, sp.csr_matrix(_H(p))))
    mats = [M for _, _, z, p, m in ops for M in (z, p, m)] + [Vs]
    Dop = edobj.get_operator(D)
    seeds, rest, carry = np.hstack([P, U[:, need]]), None, None
    # an orthonormal basis of the states that have started it: a final state
    # can be a populated one, so the columns of seeds can repeat
    done = _orth(seeds, seeds[:, :0])
    while True:
        Q2 = _closing_krylov(Hs, Q, _closing_start(mats, seeds, rest), nkry,
                             theta[0] + emax, ritz_tol)
        if Q2.shape[1]:
            Q = np.hstack([Q, Q2])
            theta, y, cand, res = _rayleigh_ritz(Hs, Q, emax, width)
            Uo, U = U, Q @ y[:, cand]
            e = theta[cand] - theta[cand[0]]
            Vm = _transform(Vs, U)
            if carry is not None: # the weights on the new Ritz states
                carry = _move_weights(U, Uo, carry)
            popm, need = _ed_lines(e, Vm, res, epop, kT, window, carry)
            if carry is not None and np.any(res[need] > ritz_tol):
                # the closing space converges its own part of H only, so the
                # residuals of the new final states start it once more
                seeds, rest = U[:, :0], _residuals(Hs, U, theta[cand], res,
                                                   ritz_tol)
                continue
            _check_finals(need, res, ritz_tol, nkry)
        elif carry is not None:
            _check_finals(need, res, ritz_tol, nkry)
        del Q2
        Dm = _transform(Dop, U)
        lowk = e <= ecut
        sigma = np.where(need | popm | lowk, res, 0.)
        out = ESRSpectrum(e, Vm, Dm, _ed_site_matrices(
            [(wk, z, p) for _, wk, z, p, _ in ops], U), sigma=sigma,
                          route="KRYLOV", reached=theta[-1] - theta[0])
        out.sigma_measured = res
        out.emax = emax
        out.complete = len(e) == dim
        out.followed = follow is not None
        if follow is None or out.complete:
            break
        carry, top = follow(out)
        X = U[:, (carry > 0.) | need]
        left = X - done @ (_H(done) @ X)
        new = np.linalg.norm(left, axis=0)**2 > SEED_WEIGHT
        if not np.any(new) and not top > emax + ritz_tol:
            break
        seeds = X[:, new]
        done = np.hstack([done, _orth(seeds, done)])
        if top > emax + ritz_tol:
            emax = top
            theta, y, cand, res = _rayleigh_ritz(Hs, Q, emax, width)
            Uo, U = U, Q @ y[:, cand]
            carry = _move_weights(U, Uo, carry)
            e = theta[cand] - theta[cand[0]]
            Vm = _transform(Vs, U)
            popm, need = _ed_lines(e, Vm, res, epop, kT, window, carry)
        rest = _residuals(Hs, U, theta[cand], res, ritz_tol)
    _ed_guard(Hs, Vs, ops, U, e, theta[cand[0]], out.K, need, emax, kT)
    return out
