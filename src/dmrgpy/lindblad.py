"""Open quantum systems: the Lindbladian of a chain, its spectrum, its
steady state (Phase 2 of docs/clik_mps_lindblad_plan.md) and the evolution of
a density matrix.

The master equation

    d rho/dt = -i[H,rho] + sum_mu ( L_mu rho L_mu^dag
                                    - 1/2 {L_mu^dag L_mu, rho} )

is linear in rho. With |rho>> = sum rho_ab |a>|b> it becomes
d|rho>>/dt = L|rho>> with the generator

    L = -i (H x 1 - 1 x H^T)
        + sum_mu ( L_mu x L_mu^* - 1/2 L_mu^dag L_mu x 1
                   - 1/2 1 x (L_mu^dag L_mu)^T ),

an operator on a doubled chain whose sites alternate between the ket
(physical, 2i) and the bra (auxiliary, 2i+1) index of site i. That keeps a
nearest-neighbor H next-nearest-neighbor in L. Its eigenvalues have
Re(lambda) <= 0; the steady state is the eigenvector at lambda = 0 and the
dissipative gap is -Re(lambda_2).

An operator of a fermion chain is a matrix on the product basis once its
Jordan-Wigner strings are written out, and L needs nothing but A x 1 and
1 x B^T of such matrices. So the strings of each sublattice run over its own
sites only (_ket and _bra).
"""

import re

import numpy as np
from scipy import sparse

from . import multioperator


# Name of the transpose of each single-site operator name, with the sign
# it carries: Sy and ISy are antisymmetric matrices in the S^z basis, the
# ladder operators transpose into each other, P = i(Adag-A) is
# antisymmetric in the number basis, and every name listed as symmetric is
# a real symmetric matrix on every spin and boson site.
_TRANSPOSE = {"Sy": (-1.0, "Sy"), "ISy": (-1.0, "ISy"),
              "Sp": (1.0, "Sm"), "Sm": (1.0, "Sp"),
              "S+": (1.0, "S-"), "S-": (1.0, "S+"),
              "A": (1.0, "Adag"), "Adag": (1.0, "A"), "P": (-1.0, "P")}
_SYMMETRIC = {"Id", "Sx", "Sz", "Sx2", "Sy2", "Sz2", "S2", "N", "Nb",
              "X", "projUp", "projDn", "projUpi", "projDni", "projZ0"}
_PROJECTOR = re.compile(r"^N\d+$")


def _terms(O):
    """O as a MultiOperator, also when it is an MPO of toMPO(), which keeps
    its terms"""
    from .multioperatortk.staticoperator import symbolic
    return multioperator.obj2MO(symbolic(O))


def _transpose_name(name):
    if name in _TRANSPOSE:
        return _TRANSPOSE[name]
    if name in _SYMMETRIC or _PROJECTOR.match(name):
        return 1.0, name
    raise ValueError("Lindblad_Chain: no transpose known for the operator "
                     "name " + repr(name) + "; spin and boson operators "
                     "only")


def _rebuild(terms):
    out = multioperator.MultiOperator(term=False)
    out.op = terms
    out.i = len(terms) - 1
    return multioperator.obj2MO(out)


def transpose(mo):
    """O^T for a MultiOperator of spin or boson names: coefficients kept,
    each factor transposed, the factor order reversed."""
    terms = []
    for term in mo.op:
        c = term[0]
        factors = []
        for name, i in reversed(term[1:]):
            s, tname = _transpose_name(name)
            c = c * s
            factors.append([tname, i])
        terms.append([c] + factors)
    return _rebuild(terms)


def conjugate(mo):
    """O^* = (O^dagger)^T."""
    return transpose(mo.get_dagger())


def on_sublattice(mo, offset):
    """mo with site i moved to 2i+offset: 0 the physical, 1 the auxiliary
    sublattice of the doubled chain."""
    terms = []
    for term in mo.op:
        terms.append([term[0]] + [[name, 2 * i + offset]
                                  for name, i in term[1:]])
    return _rebuild(terms)


def _plain(sites):
    """Whether every site is a spin or a boson"""
    return all(2 <= s <= 6 or 100 < s < 200 for s in sites)


def _ket(chain, O):
    """O x 1, with explicit Jordan-Wigner strings"""
    if _plain(chain.sites):
        return on_sublattice(O, 0)
    from .thermalmps import doubled_operator
    return doubled_operator(O)


def _bra(chain, O):
    """1 x O^*, with explicit Jordan-Wigner strings"""
    if _plain(chain.sites):
        return on_sublattice(conjugate(O), 1)
    from .thermalmps import _mirrored
    return _mirrored(chain, O)


def _lindbladian(chain, H, jumps, signs=None):
    """vectorized_lindbladian() for a chain of any site types. signs: a
    factor of J X J^dag for each jump (odd_signs)."""
    if _plain(chain.sites):
        return vectorized_lindbladian(H, jumps)
    L = 0
    if H is not None and not (np.isscalar(H) and H == 0):
        L = -1j * (_ket(chain, H) - _bra(chain, H.get_dagger()))
    for J, sign in zip(jumps, signs or [1]*len(jumps)):
        JdJ = J.get_dagger() * J
        L = L + (sign * _ket(chain, J) * _bra(chain, J)
                 - 0.5 * _ket(chain, JdJ) - 0.5 * _bra(chain, JdJ))
    return L


def parity_parts(O):
    """(even, odd): O as the sum of a part with an even and one with an odd
    number of fermion operators, None for a part with no terms."""
    from .multioperatortk.canonical import parity
    out = ([], [])
    for term in multioperator.obj2MO(O).op:
        # a name of no known parity is not a fermion
        out[sum(parity(f[0]) or 0 for f in term[1:]) % 2].append(list(term))
    return tuple(_rebuild(t) if any(x[0] != 0 for x in t) else None
                 for t in out)


def odd_signs(jumps):
    """The sign of J X J^dag for each jump in the evolution of an X with an
    odd number of fermion operators, such as c rho in <c^dag(t) c>.

    An odd jump exchanges an electron with the environment, H_int = J b^dag
    + h.c., and b anticommutes with X: tracing b out gives -J X J^dag there
    and +J rho J^dag in the density matrix. With + the loss of an electron
    on one site would damp the operators of all the others."""
    out = []
    for J in jumps:
        even, odd = parity_parts(J)
        if even is not None and odd is not None:
            raise ValueError("Lindblad_Chain: a jump operator that mixes an "
                             "even and an odd number of fermion operators has "
                             "no correlators of odd operators")
        out.append(1 if odd is None else -1)
    return out


def vectorized_lindbladian(H, jumps):
    """The generator L of the module docstring as a MultiOperator on the
    doubled chain, for spins and bosons; H may be None or 0 for pure
    dissipation."""
    L = 0
    if H is not None and not (np.isscalar(H) and H == 0):
        L = -1j * (on_sublattice(H, 0) - on_sublattice(transpose(H), 1))
    for J in jumps:
        JdJ = J.get_dagger() * J
        L = L + (on_sublattice(J, 0) * on_sublattice(conjugate(J), 1)
                 - 0.5 * on_sublattice(JdJ, 0)
                 - 0.5 * on_sublattice(transpose(JdJ), 1))
    return L


def _doubled_chain(chain):
    """A chain of the same model with every site doubled, so that it also
    has the model's ED route: on itensor_version=3 when the chain is on 3
    (cliksession.py), on "python" otherwise."""
    from .bosonchain import Bosonic_Chain
    from .spinchain import Spin_Chain
    version = 3 if chain.itensor_version == 3 else "python"
    if isinstance(chain, Bosonic_Chain):
        maxnb = [m for m in chain.maxnb for _ in (0, 1)]
        return Bosonic_Chain(len(maxnb), maxnb=maxnb, itensor_version=version)
    if all(2 <= s <= 6 for s in chain.sites):
        return Spin_Chain([s for s in chain.sites for _ in (0, 1)],
                          itensor_version=version)
    from .manybodychain import Many_Body_Chain
    return Many_Body_Chain([s for s in chain.sites for _ in (0, 1)],
                           itensor_version=version)


EVOLVE_STEP = 0.1 # the first TDVP step of evolve_and_measure, in units of
# 1/rate_unit
EVOLVE_STEP_TOL = 1e-4 # the distance of the states of one dt with n and 2n
# TDVP steps, both of norm one, above which n is doubled. The trace does not
# see this error: from a Neel state, with a subspace expansion before each dt
# alone, the averages were wrong by 2e-3 at a trace right to 3e-7
EVOLVE_TRACE_STEP = 1e-5 # a dt that moves the trace by more is repeated
# with twice the TDVP steps. The truncation moves the trace too, and by more
# with more steps, so where the repetition does not help the bound is raised
EVOLVE_MAX_REFINE = 32 # the most TDVP steps, over the first number of them
EVOLVE_TRACE_TOL = 1e-3 # the total change of the trace above which it warns


EVOLVE_CHECK_MAXM = 2/3 # the part of maxm at which the evolution of a
# correlator is repeated, where a bond is full
EVOLVE_CHECK_TOL = 3e-3 # the distance of the two above which it warns. On 8
# sites of free fermions with loss at maxm=24 it was 8e-3, and the error of the
# correlator 1.2e-2 of the same unit
EVOLVE_ZERO = 1e-20 # B rho is zero when <B^dag B> is below this part of its
# average over all the states
EVOLVE_DECAYED = 1e-6 # the evolution of a spectrum ends where |B rho>> has
# decayed to this part of its norm


class EvolutionWarning(RuntimeWarning):
    """An evolved density matrix is not converged."""


def pure_density_arrays(arrays, maxdim, cutoff):
    """|psi><psi| as the site arrays (left, physical, right) of the doubled
    chain, ket and bra alternating, from the arrays of psi.

    The ket and the bra are independent, so the Schmidt values of a cut of
    the doubled chain are the products s_a s_b of those of the two cuts of
    psi, and the state is truncated by keeping the pairs (a, b) of largest
    product: at most maxdim, with a dropped weight up to cutoff."""
    B = [np.asarray(A, dtype=complex) for A in arrays]
    n = len(B)
    for i in range(n - 1):                 # left-canonical
        l, d, r = B[i].shape
        q, R = np.linalg.qr(B[i].reshape(l*d, r))
        B[i] = q.reshape(l, d, -1)
        B[i + 1] = np.tensordot(R, B[i + 1], axes=([1], [0]))
    B[-1] = B[-1]/np.linalg.norm(B[-1])
    s = [np.ones(1)]*(n + 1)               # s[i] on the left of site i
    for i in range(n - 1, 0, -1):          # Schmidt bases of the right part
        l, d, r = B[i].shape
        U, x, Vh = np.linalg.svd(B[i].reshape(l, d*r), full_matrices=False)
        x, U, Vh = x[x > 1e-14*x[0]], U[:, x > 1e-14*x[0]], Vh[x > 1e-14*x[0]]
        s[i] = x/np.linalg.norm(x)
        B[i] = Vh.reshape(-1, d, r)
        B[i - 1] = np.tensordot(B[i - 1], U*x, axes=([2], [0]))

    def pairs(x, y):
        p = np.outer(x, y).ravel()**2
        order = np.argsort(-p)
        kept = p[order]
        tail = np.cumsum(kept[::-1])[::-1]
        keep = min(max(1, int(np.count_nonzero(tail > cutoff))), maxdim)
        return np.unravel_index(order[:keep], (len(x), len(y)))
    out = []
    left = pairs(s[0], s[0])
    for i in range(n):
        middle = pairs(s[i + 1], s[i])     # after the ket of site i
        right = pairs(s[i + 1], s[i + 1])
        ket = B[i][left[0]][:, :, middle[0]]
        out.append(ket*(left[1][:, None] == middle[1][None, :])[:, None, :])
        bra = B[i].conj()[middle[1]][:, :, right[1]]
        out.append(bra*(middle[0][:, None] == right[0][None, :])[:, None, :])
        left = right
    return out


DT = 2.0 # the first guess of the step between snapshots, in units of
# 1/rate_unit; Lindblad_Chain.get_spectrum checks it on the steady state
STIFF = 10.0 # see rate_unit


class SteadyStateWarning(RuntimeWarning):
    """The evolution of a Lindblad spectrum did not reach the steady
    state, so its expectation values can be wrong."""


class GapWarning(RuntimeWarning):
    """The slowest decaying mode found in a Lindblad spectrum is not
    converged, so the dissipative gap can be wrong. A call
    without the warning can still have missed a slower mode."""


# The levels whose residual get_spectrum computes by default, the steady state
# and the modes after it: 2 to 5 percent of the solve on 2 to 4 sites.
RESIDUAL_LEVELS = 6
# The residual of the slowest mode over its |lambda| above which the gap is
# warned. On 10 random Lindbladians against the dense one, four gaps were 1e-2
# or more off. Three of them warn, with a residual of 0.3 to 3, and the six
# others are at most 6e-4 off without a warning. The fourth is silent, 3e-2
# off with a residual of 4e-6: the level found is an eigenvalue, and a slower
# mode was missed. A residual does not see that. That case came from the angle
# of a product start (clik.probe_alpha_max, expand), repaired since. Of 58
# seeded ones the worst gap without a warning is 4e-3 off, on a ring with
# several modes at the gap.
GAP_TOL = 0.05


def rate_unit(H, jumps):
    """The scale of the Lindbladian of H and the jumps that the first
    guess of the step is measured in: the largest coupling of H that
    moves the state, or rate of a jump that does (the square of its
    coefficient). Only these relax the populations. A term diagonal on
    its sites, a field, an Ising coupling or a dephasing jump, turns or
    damps the coherences and does not bring the steady state closer: a
    dephasing of 10 on an XX chain slows the relaxation to a rate of
    0.04, and spins in fields of 20 with a decay of 0.3 relax at 0.3. Such
    a term counts with 1/STIFF of its size only, since the cost of a step
    grows with it; the check of the steady state lengthens the step when
    that guess is short. When nothing moves the state the largest diagonal
    term is the unit."""
    from .krylovspectrum import moves, operator_terms
    relax, turn = 0.0, 0.0
    for O, power in [(H, 1)] + [(J, 2) for J in jumps]:
        for t in operator_terms(O):
            c = abs(complex(t[0]))**power
            if moves(t):
                relax = max(relax, c)
            else:
                turn = max(turn, c)
    if relax == 0.0:
        return turn if turn > 0.0 else 1.0
    return max(relax, turn/STIFF)


INDEX_CHARGE = "index" # the charge of start=, the sum of the local indices
STEADY_TOL = 1e-3 # the steady state is taken as reached when |lambda_0| is
# at most this times the slowest decay rate of the same spectrum. L has an
# exact eigenvalue 0, so |lambda_0| measures what the evolution left of the
# slow modes: on 4-site XX chains with a ZZ coupling, a drive at the ends
# and dephasing, and on 4 spins in strong fields with decay and pump, the
# error of <Sz> was 0.2 to 3 times that ratio, from 3e-6 at 9e-6 to 0.24 at
# 0.08. The time covered times the gap does not order those runs (3.6e-6
# off at 1.7, 3.1e-3 off at 1.5). Those ratios are to the slowest rate above
# |lambda_0| and without the factor of identity_weight. When the steady
# state is close to the identity, |lambda_0| is of second order in the
# error, see identity_weight.
STEP_GROW = 4.0 # the most the repetition lengthens the step: the cost of a
# run grows with its step


IDENTITY_FLOOR = 1e-2 # the smallest distance identity_weight divides by:
# below it lambda_0 is not resolved well enough to be divided by it


def identity_weight(M, overlaps, trace, gram_tol):
    """The factor by which |lambda_0| underestimates the error of the
    steady state, at least 1.

    <<1|L = 0, and (L - lambda_0) r_0 is orthogonal to the Krylov space,
    so for a normalized r_0

        |lambda_0| trace <= d ||(L - lambda_0) r_0||,

    trace = |<<1|r_0>>|/||1|| and d the distance of the normalized
    identity to the Krylov space. Where the steady state is the identity,
    as for every set of Hermitian jumps, d is itself the error of the
    steady state: |lambda_0| is then its square times a rate, and the
    residual is |lambda_0| trace/d. M is the Gram matrix of the snapshots
    and overlaps their overlaps with the normalized identity."""
    s, U = np.linalg.eigh((M + M.conj().T)/2)
    keep = s > gram_tol*s.max()
    inside = float(np.sum(np.abs(U[:, keep].conj().T @ overlaps)**2/s[keep]))
    d = max(np.sqrt(max(1.0 - inside, 0.0)), IDENTITY_FLOOR)
    return max(1.0, float(trace)/d)


def steady_certificate(lam, time, weight=1.0):
    """(weight |lambda_0|/rate, rate) for the eigenvalues lam of a
    Lindbladian, steady state first, and the weight of identity_weight:
    rate is the slowest decay rate found among the other modes, also when
    it is below |lambda_0|, the zero set (STEADY_ZERO_TOL) and the modes
    that do not decay left out, and 1/time when there is none.
    (inf, None) for an empty spectrum."""
    lam = np.asarray(lam)
    if len(lam) == 0:
        return np.inf, None
    l0 = abs(lam[0])
    rates = -lam[1:].real
    floor = STEADY_ZERO_TOL*float(np.max(np.abs(lam)))
    slow = rates[rates > floor]
    rate = float(np.min(slow)) if len(slow) else 1.0/time
    return float(weight*l0/rate), rate


def _longer(ratio):
    """The factor by which the repetition lengthens the step. The ratio of
    steady_certificate falls about exponentially with the time covered, so
    a decade below STEADY_TOL asks for the ratio of the two logarithms, at
    least 2 and at most STEP_GROW."""
    if not 0.0 < ratio < 1.0:
        return STEP_GROW
    return float(np.clip(np.log(0.1*STEADY_TOL)/np.log(ratio), 2.0,
                         STEP_GROW))


STEADY_ZERO_TOL = 1e-6 # a mode is in the zero set of L when |lambda| is at
# most this times the largest |lambda| of the spectrum returned
STEADY_TRACE_TOL = 1e-8 # and the steady state is the member of that set
# with the largest trace |Tr r|/sqrt(Tr 1) (r normalized), which must be
# at least this: every mode with lambda != 0 is traceless, since
# <<1|L = 0, so an imaginary mode (lambda = +-i w, Re = 0) tied with the
# zero set at rounding gave Tr r ~ 1e-16 and a steady state of inf
# (audit_2026_12_13)


def _steady_first(lam, rel_trace):
    """The order of the modes with the steady state first: the mode of
    largest real part, unless it carries no trace (below STEADY_TRACE_TOL),
    and then the member of the zero set (STEADY_ZERO_TOL) of largest
    relative trace; the others follow by decreasing real part. Warns when
    no mode of the zero set carries a trace, and when several do: the
    steady state is then not unique (a conserved quantity of L), and the
    one returned is one combination of them."""
    import warnings
    lam = np.asarray(lam)
    rel_trace = np.asarray(rel_trace, dtype=float)
    order = list(np.argsort(-lam.real, kind="stable"))
    if len(lam) == 0:
        return np.array(order, dtype=int)
    scale = float(np.max(np.abs(lam)))
    zero = [k for k in order if abs(lam[k]) <= STEADY_ZERO_TOL*scale]
    if not zero:
        zero = [int(np.argmin(np.abs(lam)))]
    k0 = order[0]
    if not rel_trace[k0] >= STEADY_TRACE_TOL:
        k0 = max(zero, key=lambda k: rel_trace[k])
    carriers = [k for k in zero if rel_trace[k] >= STEADY_TRACE_TOL]
    if len(carriers) > 1:
        warnings.warn("Lindblad_Chain: %d modes with lambda ~ 0 carry a "
                      "trace, so the steady state is not unique (a "
                      "conserved quantity of L) and the one returned is one "
                      "combination of them; set the conserved sector of the "
                      "chain, or give start= in the sector of the steady "
                      "state you want" % len(carriers),
                      RuntimeWarning, stacklevel=3)
    if not rel_trace[k0] >= STEADY_TRACE_TOL:
        warnings.warn("Lindblad_Chain: no mode with lambda ~ 0 carries a "
                      "trace (largest |Tr r|/sqrt(Tr 1) %.3g, bound %g), so "
                      "there is no steady state in this spectrum to "
                      "normalize; raise nk, or give start= in the sector of "
                      "the steady state" % (rel_trace[k0], STEADY_TRACE_TOL),
                      RuntimeWarning, stacklevel=3)
    order.remove(k0)
    return np.array([k0] + order, dtype=int)


def _cut(shapes, maxm):
    """Whether an MPS with site arrays of these shapes (left, site, right)
    has a bond at maxm that is smaller than the space on either side of it"""
    dims = [d for _, d, _ in shapes]
    left = np.cumprod(dims, dtype=float)
    right = np.cumprod(dims[::-1], dtype=float)[::-1]
    return any(shapes[k][2] >= maxm and shapes[k][2] < min(left[k], right[k+1])
               for k in range(len(shapes) - 1))


class Lindblad_Chain():
    """An open chain: H and the jump operators of a chain, its Lindbladian
    on the doubled chain, and the spectrum and steady state of it."""

    def __init__(self, chain, jumps, H=None):
        if H is None:
            H = chain.hamiltonian
        self.chain = chain          # the physical chain
        self.H = H if H is None or np.isscalar(H) else _terms(H)
        self.jumps = [_terms(J) for J in jumps]
        if not self.jumps:
            raise ValueError("Lindblad_Chain: give at least one jump "
                             "operator; without them use the chain itself")
        self.L = _lindbladian(chain, self.H, self.jumps)
        self.doubled = _doubled_chain(chain)
        self.doubled.maxm = chain.maxm
        self.doubled.cutoff = chain.cutoff
        self._spectrum = None
        self._spectrum_key,self._spectrum_kwargs = None,{}
        self._steady = None       # the steady state of the last spectrum
        self.certificate = None   # of the last DMRG spectrum

    def get_spectrum(self, nk=20, dt=None, alpha=None, gram_tol=1e-12,
                     seed=0, start=None, exact_residuals=None,
                     mode="DMRG", substeps=1):
        """(lam, res, obs): eigenvalues of L, largest real part first (the
        steady state, lambda ~ 0, comes first), the convergence estimate
        of each, and
        and obs(O, k) = Tr(O r_k)/Tr(r_k) for an
        operator O of the physical chain. Only the steady state has a
        nonzero trace, so for k > 0 obs gives Tr(O r_k) with ||r_k|| = 1.
        res[k] is the residual ||L r_k - lam_k r_k|| of the normalized mode
        for the first exact_residuals levels, RESIDUAL_LEVELS = 6 by default
        (True: every level, 0 or False: none), and the change of the level
        when the last snapshots are left out for the others. L is not
        normal, and for k > 0 that change can be 1e-4 of the residual, so
        only the residual says something about a decay rate. A GapWarning
        is raised when the residual of the slowest decaying mode is above
        GAP_TOL of its |lam|, and self.certificate["gap_residual"] holds
        the ratio. Only a chain whose compress_method is "deterministic"
        gives no residuals unless exact_residuals=True.
        DMRG is get_krylov_spectrum on the doubled chain
        (itensor_version="python", or 3 for a chain on 3); mode="ED"
        diagonalizes L: every level from a dense matrix while the density
        matrix has at most algebra.maxsize = 2000 entries (5 spins 1/2),
        and the nk slowest ones from a sparse matrix above.

        dt is the time step between snapshots. dt=None starts from 2 over
        the largest hopping or exchange of H or rate of a jump that moves
        the state (rate_unit), so that the spectrum scales with the units
        of H and of the rates. The real branch reaches the steady state
        only once nk*dt is several times the inverse dissipative gap: on a
        driven 4-site XXZ chain with a gap of 0.14, the steady state was
        1.4e-2 off at nk*dt=10 and 9e-7 off at nk*dt=40, hence 2 here
        against 0.5 for a Hamiltonian. The gap is not known before the
        run, so the run is checked: L has an exact eigenvalue 0, and
        |lambda_0| over the slowest decay rate found (steady_certificate,
        with the factor of identity_weight where the steady state is close
        to the identity) follows the error of the steady state. Above
        STEADY_TOL the default step is lengthened once, by a factor of 2
        to 4, and the run of smaller ratio is kept; a given dt is used as
        it is. A SteadyStateWarning says when the ratio of the result is
        still above the tolerance, and self.certificate holds it, with the
        step used and the number of repetitions.

        A conserved quantity of L (a strong symmetry) gives one
        steady state per sector, and random starts then find a degenerate
        set at lambda ~ 0. In a conserved sector of the chain
        (set_conserved_sector) that H and every jump keep, the spectrum is
        that of the density matrices of the sector, on ED and on DMRG; when
        one of them leaves it, the sector is not used. `start=(psi, phi)`
        chooses the sector and the start by hand on DMRG: two lists with one
        local basis state per physical site (the occupation, for bosons, and
        empty, up, down, double for the electrons of one site). It seeds
        the two branches with |psi><psi| and the traceless |psi><phi|
        instead of random states, as in arXiv:2509.07709. Both lie in the
        sector of psi when phi has the same charge, and the evolution
        keeps them there, so only that sector's steady state and modes
        appear. In a sector the second branch is kept traceless against
        the identity of the sector, when L conserves a charge that psi and
        phi share; otherwise against the full identity. In the first case the modes of other
        sectors are dropped from what is returned: the snapshots leak out
        of the sector at the level of 1e-6, and slowly decaying coherences
        between sectors then enter the Krylov space. On the seeded 5-site
        Bose-Hubbard check four of the five slowest Ritz values were such
        modes, with a charge variance of 2.4 to 8.8, against 2e-5 to 2e-3
        for every mode that matches ED. A mode is kept when its variance
        <(Q_ket - q)^2 + (Q_bra - q)^2> is at most 0.5.

        substeps is the number of TDVP steps per snapshot it starts from.
        Each step is checked against trace conservation and the count is
        doubled while a step fails, since a strongly dissipative L makes
        long TDVP steps unstable (the seeded 5-site Bose-Hubbard check at
        dt=0.5 needs more than one)."""
        self.certificate = None   # ED is exact, DMRG sets its own
        if mode == "ED":
            if start is not None: # the other keywords are numerics of the
                # Krylov route; start= picks which steady state is meant
                raise ValueError("Lindblad_Chain.get_spectrum: mode=\"ED\" "
                                 "diagonalizes L itself, so start= (the "
                                 "sector of the steady state on DMRG) is "
                                 "not read")
            out = self._spectrum_ed(nk)
        elif mode == "DMRG":
            out = self._spectrum_dmrg(nk, dt, alpha, gram_tol, seed, start,
                                      exact_residuals, substeps)
        else:
            raise ValueError("Lindblad_Chain: unrecognized mode " + repr(mode))
        self._spectrum = out
        self._spectrum_key = self._settings()
        self._spectrum_kwargs = dict(nk=nk, dt=dt, alpha=alpha,
                gram_tol=gram_tol, seed=seed, start=start,
                exact_residuals=exact_residuals, mode=mode,
                substeps=substeps)
        return out

    def _settings(self):
        """The settings of the doubled chain a DMRG spectrum depends on."""
        from .groundstate import solver_key
        return (self.doubled.itensor_version, solver_key(self.doubled),
                repr(self._sector()))

    def _sector(self, start=None):
        """The sector of a spectrum as a dict {charge: value}, None for the
        full space: that of the chain when H and every jump conserve its
        charges, or the conserved charges that the two product states of
        start share. With none of them, the sum of the indices of the local
        states (N of a boson, S - Sz of a spin), under INDEX_CHARGE."""
        from .multioperatortk.charge import (chain_sites, conserved_qn_names,
                                             offered_qn_names)
        given = getattr(self.chain, "conserved_sector", None)
        if start is None and not given:
            return None
        names = tuple(given) if start is None else offered_qn_names(self.chain)
        for O in [self.H] + self.jumps:
            if O is not None and not np.isscalar(O):
                names = tuple(conserved_qn_names(self.chain, O, names))
        if start is None:
            return dict(given) if len(names) == len(given) else None
        sites = chain_sites(self.chain)
        charges = [[sum(sites.state_charge(i + 1, s + 1, (name,))[0]
                        for i, s in enumerate(state)) for name in names]
                   for state in start]
        shared = {name: a for name, a, b in zip(names, *charges) if a == b}
        if not shared and _plain(self.chain.sites) \
                and sum(start[0]) == sum(start[1]):
            # H may keep a sum of charges alone, as the bosons plus Sz of a
            # spin that emits one; krylov_spectrum_dmrg checks that L keeps it
            return {INDEX_CHARGE: sum(start[0])}
        return shared or None

    def _free_charges(self, sector, psi):
        """The charges that H and every jump conserve, that the sector does
        not fix, and that take other values in it than in the product state
        psi: a start from psi sees one steady state of several"""
        from .multioperatortk.charge import (chain_sites, conserved_qn_names,
                                             offered_qn_names,
                                             sector_dimension)
        names = tuple(x for x in offered_qn_names(self.chain)
                      if x not in sector)
        for O in [self.H] + self.jumps:
            if names and O is not None and not np.isscalar(O):
                names = tuple(conserved_qn_names(self.chain, O, names))
        sites, whole = chain_sites(self.chain), None
        out = []
        for name in names:
            q = sum(sites.state_charge(i + 1, s + 1, (name,))[0]
                    for i, s in enumerate(psi))
            whole = whole or sector_dimension(self.chain, sector)
            if sector_dimension(self.chain, {**sector, name: q}) < whole:
                out.append(name)
        return out

    def _sector_start(self, sector, seed):
        """Two different product states of a sector, for start="""
        from .multioperatortk.charge import chain_sites
        from .pyitensor.sector import _uniform_arrangements
        plans = _uniform_arrangements(chain_sites(self.chain),
                                      sorted(sector.items()), 20, seed=seed)
        psi = plans.pop(1)
        for phi in plans:
            if phi != psi:
                return [[s - 1 for s in x] for x in (psi, phi)]
        raise ValueError("Lindblad_Chain: the sector %s has one state, so "
                         "its density matrix does not evolve" % (sector,))

    def steady_state_vev(self, O, **kwargs):
        """Tr(O rho_ss) in the normalized steady state, the eigenvector of
        largest real part; computes the spectrum if it was not yet, with
        get_spectrum's keywords, or if a setting of the doubled chain
        changed since. On DMRG the spectrum warns
        (SteadyStateWarning) when its evolution did not reach the steady
        state, and self.certificate holds the check."""
        self._update_spectrum(**kwargs)
        return self._spectrum[2](_terms(O), 0)

    def _update_spectrum(self, **kwargs):
        """The spectrum again, if it is not there, with new keywords, or when
        a setting of the doubled chain changed since"""
        if (self._spectrum is None or kwargs
                or self._spectrum_key != self._settings()):
            # after a change of settings, with the keywords of the last call
            self.get_spectrum(**(kwargs or self._spectrum_kwargs))

    def _steady_state(self, mode):
        """The steady state of trace one of the last get_spectrum() of this
        mode, or of a new one: a matrix on the full space of ED, or a state
        of the doubled chain and its residual ||L rho||/||rho||."""
        import warnings
        with warnings.catch_warnings():
            # a decaying mode that did not converge says nothing about it
            warnings.simplefilter("ignore", GapWarning)
            last = self._spectrum
            if self._spectrum is None or self._steady[0] != mode:
                self.get_spectrum(mode=mode)
            self._update_spectrum()
        if (mode == "DMRG" and self._spectrum is last
                and not self.certificate["converged"]):
            # a new spectrum has warned by itself
            warnings.warn("Lindblad_Chain: the steady state of the last "
                          "get_spectrum() is not converged, with an error of "
                          "about %.3g (tolerance %g); call it with a larger "
                          "nk or a longer dt" % (self.certificate["ratio"],
                                                 STEADY_TOL),
                          SteadyStateWarning, stacklevel=5)
        _, states, c = self._steady
        if mode == "ED":
            sector = getattr(self.chain, "conserved_sector", None)
            ed = self.chain.get_ED_obj() if sector else None
            cols = getattr(ed, "_sector_cols", None)
            if cols is not None and len(cols) == len(states):
                rows = np.array([ed.sector_embed(v) for v in states.T])
                states = np.array([ed.sector_embed(v) for v in rows.T])
            return states, 0.0
        from .mps import MPS
        dc = self.doubled
        out = None
        for k in np.argsort(-np.abs(c)):
            part = complex(c[k])*MPS(dc, cpp_handle=states[k])
            out = part if out is None else out + part
        L = dc.toMPO(self.L)
        res = (L*out).norm()/out.norm()
        return out.cpp_handle, float(res)

    def evolve_and_measure(self, operator=None, nt=100, dt=0.1, wf=None,
                           rho0=None, mode="DMRG", info=False, T=0.0):
        """(ts, values): values[n] = Tr[O rho(t_n)]/Tr rho(t_n), t_n = n dt,
        with rho(t) the solution of the master equation.

        operator: O, or a list of operators, which gives an array of shape
        (len(operator), nt) from one evolution.
        wf: the pure initial state, rho(0) = |wf><wf| (default: the ground
        state of the chain). rho0: an operator of the chain instead, the
        initial density matrix up to its trace: the identity for infinite
        temperature, or a product of projectors for a product state. T: the
        thermal state e^{-H/T}/Z of the Hamiltonian of the chain, which can
        differ from the H of the Lindbladian (a quench).
        A conserved sector of the chain only chooses its ground state: the
        jumps can leave it, so the evolution is in the full space.
        mode="ED": the exact evolution of the dense rho, for a small chain.

        On DMRG |rho>> is evolved on the doubled chain by two-site TDVP, at
        its bond dimension self.doubled.maxm and cutoff, with a subspace
        expansion before each TDVP step. dt is the time between
        measurements, and the number n of TDVP steps in it is chosen by two
        tests. At times that double, the states of n and 2n steps have to
        agree to EVOLVE_STEP_TOL. In every dt the trace, which the exact flow
        conserves and nothing here fixes, may change by EVOLVE_TRACE_STEP, or
        by what the truncation makes of it when more steps do not help. An
        EvolutionWarning says when it has moved by more than EVOLVE_TRACE_TOL.
        Where a bond is full the evolution runs a second time at
        EVOLVE_CHECK_MAXM of maxm, and the warning also says when the two
        differ by more than EVOLVE_CHECK_TOL of the size of the operator,
        sqrt(Tr[O^dag O]/Tr 1).
        info=True returns a dict as third output with "trace", Tr rho(t)/Tr
        rho(0) before the normalization, "step_error", the largest distance
        of the first test at the n that was kept, "start_error", what the
        bond dimension cuts of |wf><wf| in norm, "truncation", the difference
        of the two bond dimensions (on DMRG only), "substeps", the last n,
        "maxdim" and "converged"."""
        if operator is None:
            raise ValueError("Lindblad_Chain.evolve_and_measure: give the "
                             "operator")
        rho0 = self._check_start(wf, rho0, T)
        single = not isinstance(operator, (list, tuple))
        operators = [_terms(o)
                     for o in ([operator] if single else operator)]
        evolve = (self._evolve_ed if self._mode(mode) == "ED" else
                  self._evolve_dmrg)
        values, log = evolve(operators, int(nt), dt, wf, rho0, T)
        out = (dt*np.arange(int(nt)), values[0] if single else values)
        return out + (log,) if info else out

    def _check_start(self, wf, rho0, T):
        """rho0 as a MultiOperator or None, after a check that at most one of
        the three starts is given"""
        if (wf is not None) + (rho0 is not None) + bool(T) > 1:
            raise ValueError("Lindblad_Chain: wf=, rho0= and T= exclude each "
                             "other")
        if not float(T or 0.0) >= 0.0:
            raise ValueError("Lindblad_Chain: T must be >= 0, not %r" % (T,))
        if T and not self.chain.is_hermitian(self.chain.hamiltonian):
            from .capabilities import REFUSAL
            raise REFUSAL("Lindblad_Chain: T= needs a Hermitian Hamiltonian "
                          "of the chain, whose e^{-H/T} is the density matrix")
        return None if rho0 is None else _terms(rho0)

    def _initial_mps(self, wf, rho0, T=0.0):
        """|rho(0)>> on the session of the doubled chain."""
        from . import mpsinterop
        dc = self.doubled
        if T:
            from . import thermalmps
            # e^{-H/(2T')}|1>> at T' = T/2, of norm one
            return dc.import_mps(thermalmps.purified_state(
                self.chain, T/2)[1]).cpp_handle
        if rho0 is not None:
            from .mps import MPS
            one = MPS(dc, cpp_handle=self._identity())
            return dc.applyoperator(_ket(self.chain, rho0), one).cpp_handle
        if wf is None:
            wf = self.chain.get_gs(mode="DMRG")
        arrays = pure_density_arrays(mpsinterop.export_arrays(wf), dc.maxm,
                                     dc.cutoff)
        return mpsinterop.from_arrays(dc, arrays).cpp_handle

    def _stepper(self, L, maxm):
        """(expand, step) on the session of the doubled chain: a global
        subspace expansion of psi, and step(psi, z) = (exp(z L)|psi>
        normalized, the logarithm of its norm) by one TDVP step, at the bond
        dimension maxm."""
        dc = self.doubled
        hermitian = dc.is_hermitian(L)
        dc._session.set_sweep_params(maxm, dc.nsweeps, dc.cutoff, dc.noise)
        dc._session.set_mpomaxm(max(maxm, dc.mpomaxm))
        if dc.itensor_version == 3:
            from . import cliksession
            dc._session.set_verbose(dc.verbose)
            ops = cliksession.Session(dc, hermitian)
            ops.maxm = maxm
            G = ops.mpo(L)
            dc._session.set_sweep_params(maxm, dc.nsweeps, dc.cutoff, dc.noise)
            ops.centered = cliksession._Centered(ops, G, L)
            return (lambda psi: ops.expand(G, psi),
                    lambda psi, z: cliksession._step(ops, psi, G, z, 50))
        from .pyitensor import clik
        from .pyitensor import backend as bk
        G = dc._session._mpo(L.to_terms())

        def expand(psi):
            with bk.pad_bonds_suspended():
                return clik.global_subspace_expand(
                    G, psi, clik._GSE_ORDER, dc.cutoff, maxdim=maxm,
                    bond_maxdim=maxm, route="Lindblad evolution")
        return expand, lambda psi, z: clik._step(
            psi, G, z, dc.cutoff, maxm, 50, hermitian)

    def _propagate(self, X, Os, nt, dt, L, scale, maxm, schedule=None,
                   stop=0.0):
        """Evolve |X>>, an operator on the session, under L: a dict with

        values: Tr[O X(t_n)] for every MPO O of Os, shape (len(Os), nt)
        trace: Tr X(t_n)
        substeps: the TDVP steps taken in every dt
        step_error, least: the largest distance of the states of n and 2n
        steps where n was chosen, and the last n
        full: whether a bond reached maxm below its exact dimension

        scale is the size of Tr X that the changes of the trace are measured
        in. A schedule, the substeps of another run, is followed without the
        tests. The run ends where the norm of |X>> is below stop times the
        first one; steps is the number of times reached."""
        from .mps import MPS
        inner, sandwich, _ = self._algebra()
        one = self._identity()
        log = 0.5*np.log(abs(inner(X, X)))
        log0, cut = log, np.log(stop) if stop > 0.0 else -np.inf
        psi = (MPS(self.doubled, cpp_handle=X)*np.exp(-log)).cpp_handle
        expand, step = self._stepper(L, maxm)
        n = max(1, int(np.ceil(abs(dt)*rate_unit(self.H, self.jumps)
                               / EVOLVE_STEP)))
        values = np.zeros((len(Os), nt), dtype=complex)
        trace, taken = np.zeros(nt, dtype=complex), []

        def attempt(psi, before, n):
            """(state, log of its norm, change of the trace) of one dt"""
            total = 0.0
            try:
                with np.errstate(over="raise", invalid="raise"):
                    for _ in range(n):
                        psi, gain = step(expand(psi), dt/n)
                        total += gain
                    after = inner(one, psi)*np.exp(total)
            except (np.linalg.LinAlgError, FloatingPointError, RuntimeError):
                return None, 0.0, np.inf
            err = abs(after - before)*np.exp(log)/scale
            return psi, total, err if np.isfinite(err) else np.inf

        def distance(a, b):
            if a[0] is None or b[0] is None:
                return np.inf
            return np.sqrt(max(0.0, 2.0 - 2.0*inner(a[0], b[0]).real))
        most, least, step_error = EVOLVE_MAX_REFINE*n, n, 0.0
        bound = EVOLVE_TRACE_STEP
        for i in range(1, nt + 1):
            here = inner(one, psi)
            trace[i - 1] = here*np.exp(log)
            for k, O in enumerate(Os):
                values[k, i - 1] = sandwich(one, O, psi)*np.exp(log)
            if i == nt or log - log0 < cut:
                break
            if schedule is not None and i > len(schedule):
                break
            if schedule is not None:
                new, used = attempt(psi, here, schedule[i - 1]), schedule[i - 1]
            else:
                new, used = attempt(psi, here, n), n
            if schedule is None and i & (i - 1) == 0:    # i = 1, 2, 4, 8, ...
                finer = attempt(psi, here, 2*n)
                d = distance(new, finer)
                while d > EVOLVE_STEP_TOL and 2*n < most:
                    again = attempt(psi, here, 4*n)
                    closer = distance(finer, again)
                    if not closer < 0.5*d and np.isfinite(d):
                        break               # the truncation, not the step
                    finer, d, n = again, closer, 2*n
                least, step_error = n, max(step_error, d)
                new, used = finer, 2*n
            while schedule is None and new[2] > bound and used < most:
                again = attempt(psi, here, 2*used)
                if not again[2] < 0.5*new[2] and np.isfinite(new[2]):
                    bound = 2*new[2]        # the truncation again
                    break
                new, used = again, 2*used
                n = used
            if new[0] is None:
                raise RuntimeError(
                    "Lindblad_Chain: a step of dt=%.3g is unstable with %d "
                    "TDVP steps; reduce dt" % (dt, used))
            if new[2] < bound/16 and n > least:
                n = n//2
            taken.append(used)
            psi, log = new[0], log + new[1]
        arrays = self.doubled._session.mps_site_arrays(psi)
        return dict(values=values, trace=trace, substeps=taken, least=least,
                    step_error=step_error, last=n, steps=i,
                    full=_cut([np.shape(a) for a in arrays], maxm))

    def _evolve_dmrg(self, operators, nt, dt, wf, rho0, T=0.0):
        import warnings
        psi = self._initial_mps(wf, rho0, T)
        inner, _, mpo = self._algebra()
        one = self._identity()
        Os = [mpo(_ket(self.chain, O)) for O in operators]
        # |psi><psi| has norm one before it is cut to maxm, and neither the
        # trace nor the test of the step sees that cut
        norm = np.sqrt(abs(inner(psi, psi)))
        start_error = 0.0 if rho0 is not None or T else np.sqrt(
            max(0.0, 1.0 - norm**2))
        start = inner(one, psi)
        if not abs(start) > 1e-10*norm*np.sqrt(abs(inner(one, one))):
            raise ValueError("Lindblad_Chain.evolve_and_measure: the initial "
                             "density matrix has no trace")
        run = self._propagate(psi, Os, nt, dt, self.L, abs(start),
                              self.doubled.maxm)
        values = run["values"]/run["trace"]
        trace, step_error = run["trace"]/start, run["step_error"]
        truncation = 0.0
        if run["full"]:
            # the trace misses an error of the order of its own change
            rough = self._propagate(
                psi, Os, nt, dt, self.L, abs(start),
                max(2, int(EVOLVE_CHECK_MAXM*self.doubled.maxm)),
                schedule=run["substeps"])
            rough = rough["values"]/rough["trace"]
            for O, x, y in zip(operators, rough, values):
                size = abs(self._algebra()[1](one, mpo(_ket(
                    self.chain, O.get_dagger()*O)), one)/inner(one, one))
                truncation = max(truncation, float(
                    np.max(np.abs(x - y))/max(np.sqrt(size), 1e-300)))
        moved = np.flatnonzero(~(np.abs(trace - 1.0) <= EVOLVE_TRACE_TOL))
        if moved.size:
            warnings.warn(
                "Lindblad_Chain.evolve_and_measure: from t = %.3g on the trace "
                "of the density matrix, which the evolution conserves, has "
                "moved by more than %g, so the values at later times are not "
                "converged: raise maxm (now %d) or lower cutoff (now %.1g) of "
                "the chain before the Lindblad_Chain is built"
                % (moved[0]*dt, EVOLVE_TRACE_TOL, self.doubled.maxm,
                   self.doubled.cutoff), EvolutionWarning, stacklevel=3)
        if not truncation <= EVOLVE_CHECK_TOL:
            warnings.warn(
                "Lindblad_Chain.evolve_and_measure: a smaller bond dimension "
                "changes the values by %.1g of the size of the operator, so "
                "they are not converged: raise maxm (now %d) of the chain "
                "before the Lindblad_Chain is built"
                % (truncation, self.doubled.maxm), EvolutionWarning,
                stacklevel=3)
        if step_error > 10*EVOLVE_STEP_TOL:
            warnings.warn(
                "Lindblad_Chain.evolve_and_measure: the states of %d and %d "
                "TDVP steps per dt still differ by %.1g, so the values are "
                "not converged: raise maxm (now %d) of the chain before the "
                "Lindblad_Chain is built, or reduce dt"
                % (run["least"], 2*run["least"], step_error,
                   self.doubled.maxm), EvolutionWarning, stacklevel=3)
        if start_error > 10*EVOLVE_STEP_TOL:
            warnings.warn(
                "Lindblad_Chain.evolve_and_measure: the initial density "
                "matrix |wf><wf| is cut by %.1g in norm at the bond dimension "
                "of the doubled chain, so the values are not converged from "
                "t = 0 on: raise maxm (now %d) of the chain before the "
                "Lindblad_Chain is built"
                % (start_error, self.doubled.maxm),
                EvolutionWarning, stacklevel=3)
        return values, dict(trace=trace, step_error=step_error,
                            substeps=run["last"], start_error=start_error,
                            truncation=truncation, maxdim=self.doubled.maxm,
                            converged=not moved.size
                            and truncation <= EVOLVE_CHECK_TOL
                            and start_error <= 10*EVOLVE_STEP_TOL
                            and step_error <= 10*EVOLVE_STEP_TOL)

    def _ed_matrix(self, full=True):
        """matrix(O), the sparse matrix of an operator in ED: on the full
        space, or with full=False in the conserved sector of the chain"""
        chain = self.chain
        if full and getattr(chain, "conserved_sector", None):
            chain = chain.clone()
            chain.set_conserved_sector()
        if chain.hamiltonian is None:
            # the ED object of a fermion chain is built with a Hamiltonian
            chain = chain.clone()
            chain.set_hamiltonian(0*multioperator.identity())
        ed = chain.get_ED_obj()

        def matrix(op):
            return sparse.csr_matrix(ed.get_operator(op), dtype=complex)
        return matrix

    def _superoperator(self, matrix, signs=None):
        """The sparse L on vec(rho)_{ab} = rho_ab, row-major, so that A rho B
        is kron(A, B^T) vec(rho); signs as in _lindbladian"""
        Js = [matrix(J) for J in self.jumps]
        D = Js[0].shape[0]
        I = sparse.identity(D, format="csr", dtype=complex)
        L = sparse.csr_matrix((D*D, D*D), dtype=complex)
        if self.H is not None and not (np.isscalar(self.H) and self.H == 0):
            H = matrix(self.H)
            L = L - 1j*(sparse.kron(H, I) - sparse.kron(I, H.T))
        for J, sign in zip(Js, signs or [1]*len(Js)):
            JdJ = J.conj().T @ J
            L = L + (sign*sparse.kron(J, J.conj()) - 0.5*sparse.kron(JdJ, I)
                     - 0.5*sparse.kron(I, JdJ.T))
        return sparse.csr_matrix(L)

    def _initial_matrix(self, matrix, wf, rho0, T=0.0):
        """rho(0) as a dense matrix of trace one"""
        if T:
            return self._thermal_matrix(matrix, T)
        if rho0 is not None:
            rho = np.asarray(matrix(rho0).todense(), dtype=complex)
        else:
            v = self._ed_vector(wf)
            rho = np.outer(v, v.conj())
        if not abs(np.trace(rho)) > 1e-10*np.linalg.norm(rho):
            raise ValueError("Lindblad_Chain: the initial density matrix has "
                             "no trace")
        return rho/np.trace(rho)

    def _thermal_matrix(self, matrix, T):
        """e^{-H/T}/Z of the Hamiltonian of the chain, in its conserved
        sector when it has one"""
        ed = self.chain.get_ED_obj()
        H = ed.get_operator(self.chain.hamiltonian)
        H = H.toarray() if hasattr(H, "toarray") else np.asarray(H)
        e, V = np.linalg.eigh((H + H.conj().T)/2)
        w = np.exp(-(e - e[0])/T)
        if getattr(ed, "_sector_cols", None) is not None:
            V = np.array([ed.sector_embed(v) for v in V.T]).T
        return (V*(w/np.sum(w))) @ V.conj().T

    @staticmethod
    def _series_ed(L, X, nt, dt):
        """vec(X(t_n)) under L as rows"""
        from scipy.sparse.linalg import expm_multiply
        x = np.asarray(X, dtype=complex).ravel()
        if nt < 2:
            return x[None]
        return expm_multiply(L, x, start=0.0, stop=dt*(nt - 1), num=nt,
                             endpoint=True)

    def _evolve_ed(self, operators, nt, dt, wf, rho0, T=0.0):
        """The dense rho, L applied as matrix products"""
        matrix = self._ed_matrix()
        rho = self._initial_matrix(matrix, wf, rho0, T)
        D = len(rho)
        series = self._series_ed(self._superoperator(matrix), rho, nt, dt)
        trace = np.array([np.trace(r.reshape(D, D)) for r in series])
        values = np.zeros((len(operators), nt), dtype=complex)
        for k, O in enumerate(operators):
            row = np.asarray(matrix(O).T.todense()).ravel()  # Tr(O rho)
            values[k] = series @ row/trace
        return values, dict(trace=trace, step_error=0.0, start_error=0.0,
                            substeps=0, maxdim=D, converged=True)

    def two_time_correlator(self, name, nt=100, dt=0.1, wf=None, rho0=None,
                            T=0.0, mode="DMRG", info=False):
        """(ts, C): C[n] = <A(t_n) B(0)> = Tr[A e^{L t_n}(B rho)], t_n = n dt
        >= 0, for name=(A, B): the quantum regression theorem. rho is the
        steady state unless wf=, rho0= or T= gives it, as in
        evolve_and_measure; it is then the state at the time of B. The other
        order is <B A(t)> = conj <A^dag(t) B^dag>.

        The steady state is that of the last get_spectrum(), which is called
        with its defaults when there is none: call it with the keywords
        that the chain needs first.

        For fermions A and B may have an odd number of operators, as in
        <c^dag(t) c>. The environment of an odd jump, a lead, is then taken as
        fermions that anticommute with those of the chain (odd_signs).

        On DMRG |B rho>> evolves as in evolve_and_measure. The check of the
        trace sees nothing when B changes a charge, so where a bond is full
        the evolution runs a second time at EVOLVE_CHECK_MAXM of maxm, and
        an EvolutionWarning says when the two differ by more than
        EVOLVE_CHECK_TOL of sqrt(<A A^dag><B^dag B>), the size of C.
        info=True returns a dict as third output, with that difference as
        "truncation", "trace_error", "step_error", "start_error", which is
        the distance of C(0) from <A B>, "steady_residual", ||L rho||/||rho||,
        and "converged"."""
        A, B = (_terms(o) for o in name)
        rho0 = self._check_start(wf, rho0, T)
        steady = wf is None and rho0 is None and not T
        out = self._regression([(A, B)], int(nt), dt, wf, rho0, T, steady,
                               mode)
        values, log = out["series"][0] + out["constant"][0], out["log"]
        ts = dt*np.arange(int(nt))
        return (ts, values, log) if info else (ts, values)

    def get_dynamical_correlator(self, name=None, es=None, delta=5e-2,
                                 nt=None, dt=None, mode="DMRG", info=False):
        """(es, S): the spectrum of the fluctuations of the steady state,

            S(w) = 1/(2 pi) int dt e^{i w t - delta |t|} <A(t) B(0)>,

        for name=(A, B), the convention of the get_dynamical_correlator of a
        chain (dynamics.py) with the steady state in place of the ground
        state: a transition that takes the energy w is at +w, and the
        integral over w is <A B>. The lines have the width that the
        environment gives them, and delta is a broadening on top of it.

        mode="DMRG" transforms the two correlators <A(t) B> and
        <B^dag(t) A^dag>, whose conjugate is the one at -t, of
        two_time_correlator. dt=None is chosen from the energy of the
        lines, and nt=None ends at 6/delta or where the correlator has
        decayed. The constant <A><B> is a line at zero of width delta.
        mode="ED" solves with the matrix of L at every frequency."""
        from .cvm import check_delta
        check_delta(delta)
        if name is None:
            raise ValueError("Lindblad_Chain.get_dynamical_correlator: name "
                             "(the two-operator tuple) must be given")
        A, B = (_terms(o) for o in name)
        es = np.linspace(-1.0, 10.0, 800) if es is None else np.asarray(es)
        pairs = [(A, B)]
        from .multioperatortk import canonical
        if not canonical.is_dagger_pair(A, B):
            pairs.append((B.get_dagger(), A.get_dagger()))
        if self._mode(mode) == "ED":
            half, constant = self._regression_ed_spectrum(pairs, es, delta)
            log = dict(steady_residual=0.0, converged=True)
        else:
            half, constant, log = self._regression_dmrg_spectrum(
                pairs, es, delta, nt, dt)
        if len(half) == 1:
            half.append(half[0])
        out = (half[0] + np.conj(half[1]))/2
        out = out + constant*delta/np.pi/(es**2 + delta**2)
        return (es, out, log) if info else (es, out)

    def _mode(self, mode):
        if mode not in ("ED", "DMRG"):
            raise ValueError("Lindblad_Chain: unrecognized mode " + repr(mode))
        return "ED" if self.chain.get_mode(mode=mode) == "ED" else "DMRG"

    def _parts(self, A, B):
        """[(A', B', L, signs)]: the even and the odd parts of a pair, with
        the generator of each; a part with one operator only gives zero in a
        state of definite parity."""
        (Ae, Ao), (Be, Bo) = parity_parts(A), parity_parts(B)
        out = []
        if Ae is not None and Be is not None:
            out.append((Ae, Be, self.L, None))
        if Ao is not None and Bo is not None:
            signs = odd_signs(self.jumps)
            L = (self.L if all(x == 1 for x in signs) else
                 _lindbladian(self.chain, self.H, self.jumps, signs))
            out.append((Ao, Bo, L, signs))
        return out

    def _regression(self, pairs, nt, dt, wf, rho0, T, steady, mode):
        """Tr[A e^{Lt}(B rho)] of the pairs on the grid: "series", of B - <B>
        in the steady state and of B otherwise, "constant", what that leaves
        out, and "log", the checks of two_time_correlator."""
        if self._mode(mode) == "ED":
            matrix = self._ed_matrix()
            rho = (self._steady_state("ED")[0] if steady else
                   self._initial_matrix(matrix, wf, rho0, T))
            series = []
            for A, B in pairs:
                y = np.zeros(nt, dtype=complex)
                for A1, B1, _, signs in self._parts(A, B):
                    x = self._series_ed(self._superoperator(matrix, signs),
                                        matrix(B1) @ rho, nt, dt)
                    y += x @ np.asarray(matrix(A1).T.todense()).ravel()
                series.append(y)
            return dict(series=series, constant=[0.0]*len(pairs),
                        log=dict(converged=True, steady_residual=0.0))
        rho, trace, residual = self._start_dmrg(wf, rho0, T, steady)
        series, constant, logs = [], [], []
        for A, B in pairs:
            y, c, log = self._regression_dmrg(A, B, rho, trace, nt, dt, steady)
            series.append(y)
            constant.append(c)
            logs.append(log)
        log = {k: max(x[k] for x in logs) for k in logs[0]}
        log["steady_residual"] = residual
        log["converged"] = (self._warn_regression(log) and
                            (not steady or self.certificate["converged"]))
        return dict(series=series, constant=constant, log=log)

    def _start_dmrg(self, wf, rho0, T, steady):
        """(|rho>>, Tr rho, ||L rho||/||rho|| of a steady state)"""
        residual = 0.0
        if steady:
            rho, residual = self._steady_state("DMRG")
        else:
            rho = self._initial_mps(wf, rho0, T)
        inner = self._algebra()[0]
        one = self._identity()
        trace = inner(one, rho)
        if not abs(trace) > 1e-10*np.sqrt(abs(inner(rho, rho)
                                              * inner(one, one))):
            raise ValueError("Lindblad_Chain: the initial density matrix has "
                             "no trace")
        return rho, trace, residual

    def _regression_dmrg(self, A, B, rho, trace, nt, dt, steady, stop=0.0):
        """(series, constant, checks) of one pair on DMRG. The evolution ends
        where the norm of |B rho>> is below stop times the first one, with
        zeros after it."""
        inner, sandwich, mpo = self._algebra()
        dc, one = self.doubled, self._identity()
        from .mps import MPS
        rho = MPS(dc, cpp_handle=rho)

        def average(O):
            return sandwich(one, mpo(_ket(self.chain, O)), rho.cpp_handle)/trace
        series, constant = np.zeros(nt, dtype=complex), 0.0
        log = dict(truncation=0.0, trace_error=0.0, step_error=0.0,
                   start_error=0.0, steps=nt)
        for A, B, L, signs in self._parts(A, B):
            if steady and signs is None:
                b = average(B)
                constant = constant + average(A)*b
                B = B - complex(b)*multioperator.identity()
            a2 = abs(average(A*A.get_dagger()))
            size = np.sqrt(abs(average(B.get_dagger()*B)))
            X = dc.applyoperator(_ket(self.chain, B), rho).cpp_handle
            # against ||B||: |C| <= sqrt(<A A^dag>) size, and an electron
            # removed from an empty site leaves the rounding of the state
            full = abs(sandwich(one, mpo(_ket(self.chain, B.get_dagger()*B)),
                                one)/inner(one, one))
            if not size**2 > EVOLVE_ZERO*full:
                continue
            Om = [mpo(_ket(self.chain, A))]
            scale = size*abs(trace)
            run = self._propagate(X, Om, nt, dt, L, scale, dc.maxm, stop=stop)
            y = run["values"][0]/trace
            series += y
            unit = max(size*np.sqrt(a2), 1e-300)
            if run["full"]:
                rough = self._propagate(
                    X, Om, nt, dt, L, scale,
                    max(2, int(EVOLVE_CHECK_MAXM*dc.maxm)), stop=stop,
                    schedule=run["substeps"])["values"][0]/trace
                log["truncation"] = max(log["truncation"],
                                        np.max(np.abs(rough - y))/unit)
            log["start_error"] = max(log["start_error"],
                                     abs(y[0] - average(A*B))/unit)
            moved = np.abs(run["trace"] - run["trace"][0])[:run["steps"]]
            log["trace_error"] = max(log["trace_error"], np.max(moved)/scale)
            log["step_error"] = max(log["step_error"], run["step_error"])
            log["steps"] = run["steps"]
        return series, constant, log

    def _warn_regression(self, log):
        """Whether the checks of _regression_dmrg hold, with a warning when
        one does not"""
        import warnings
        bad = [text % log[key] for key, tol, text in (
            ("truncation", EVOLVE_CHECK_TOL,
             "a smaller bond dimension changes it by %.1g of its size"),
            ("start_error", EVOLVE_TRACE_TOL, "it starts %.1g off <A B>"),
            ("trace_error", EVOLVE_TRACE_TOL,
             "a conserved trace has moved by %.1g"),
            ("step_error", 10*EVOLVE_STEP_TOL,
             "twice the TDVP steps change the state by %.1g"),
        ) if not log[key] <= tol]
        if bad:
            warnings.warn(
                "Lindblad_Chain: the correlator is not converged (%s): raise "
                "maxm (now %d) of the chain before the Lindblad_Chain is "
                "built, or reduce dt" % ("; ".join(bad), self.doubled.maxm),
                EvolutionWarning, stacklevel=5)
        return not bad

    def _reach(self, X, L):
        """The energy scale of the lines of |X>>, ||L^3 X||/||X|| to the power
        1/3 (timedependent.excitation_reach)"""
        from .mps import MPS
        from .timedependent import REACH_ORDER
        dc = self.doubled
        Lop, v = dc.toMPO(L), MPS(dc, cpp_handle=X)
        n0 = v.norm()
        if not n0 > 0.0:
            return 0.0
        for _ in range(REACH_ORDER):
            v = Lop*v
        return float((v.norm()/n0)**(1.0/REACH_ORDER))

    def _regression_dmrg_spectrum(self, pairs, es, delta, nt, dt):
        """(half transforms, <A><B>, checks) from the time evolution"""
        from . import timedependent as td
        rho, trace, residual = self._start_dmrg(None, None, 0.0, True)
        if dt is None:
            from .mps import MPS
            reach = max([self._reach(self.doubled.applyoperator(
                _ket(self.chain, B1), MPS(self.doubled, cpp_handle=rho)
                ).cpp_handle, L)
                for A, B in pairs for _, B1, L, _ in self._parts(A, B)],
                default=0.0)
            dt = td.DEFAULT_DT
            while (dt*reach > td.REACH_PHASE*(1 + td.REACH_SLACK)
                   or dt*delta > td.DELTA_PHASE*(1 + td.REACH_SLACK)):
                dt = dt/2
        if nt is None:
            nt = max(2, int(6.0/delta/dt))
        half, logs = [], []
        for A, B in pairs:
            y, constant, log = self._regression_dmrg(
                A, B, rho, trace, nt, dt, True, stop=EVOLVE_DECAYED)
            if not half:
                first = constant
            n = log["steps"]
            decayed = n < nt
            # the transform of timedependent has the kernel e^{-iwt}
            half.append(np.conj(td._fourier_transform_correlator(
                dt*np.arange(nt), np.conj(y), dt, es=es, delta=delta,
                predict=not decayed, lp_order=min(20, max(1, nt//10)))[1]))
            logs.append(log)
        log = {k: max(x[k] for x in logs) for k in logs[0]}
        log.update(steady_residual=residual, dt=dt, nt=nt)
        log["converged"] = (self._warn_regression(log)
                            and self.certificate["converged"])
        return half, first, log

    def _regression_ed_spectrum(self, pairs, es, delta):
        """(half transforms, <A><B>) from (L + iw - delta)^{-1}"""
        from scipy.sparse.csgraph import connected_components
        from .algebra import algebra
        matrix = self._ed_matrix()
        rho = self._steady_state("ED")[0]
        half, constants = [], []
        for A, B in pairs:
            y, constant = np.zeros(len(es), dtype=complex), 0.0
            for A1, B1, _, signs in self._parts(A, B):
                a = np.asarray(matrix(A1).T.todense()).ravel()
                X = np.asarray(matrix(B1) @ rho)
                if signs is None:
                    b = np.trace(X)
                    constant += b*(a @ rho.ravel())
                    X = X - b*rho
                x = X.ravel()
                L = self._superoperator(matrix, signs)
                # the blocks of L that hold x
                label = connected_components(L, directed=False)[1]
                keep = np.flatnonzero(np.isin(label, np.unique(
                    label[np.abs(x) > 1e-14*np.max(np.abs(x), initial=0.0)])))
                if not len(keep):
                    continue
                L, x, a = L[keep][:, keep], x[keep], a[keep]
                y -= _resolvent(L, x, a, 1j*es - delta,
                                len(keep) <= algebra.maxsize)/np.pi
            half.append(y)
            constants.append(constant)
        return half, constants[0]

    def _ed_vector(self, wf):
        """The state wf (default: the ground state) as a vector of ED"""
        if wf is None:
            wf = self.chain.get_gs(mode="ED")
        if hasattr(wf, "v"):
            v = np.asarray(wf.v).ravel()
            cols = getattr(wf.MBO, "_sector_cols", None)
            if cols is not None:        # to the full space
                v = wf.MBO.sector_embed(v)
        elif hasattr(wf, "cpp_handle") or hasattr(wf, "jlmps"):
            raise ValueError("Lindblad_Chain.evolve_and_measure: mode=\"ED\" "
                             "takes a state of get_gs(mode=\"ED\")")
        else:
            v = np.asarray(wf)
        return v.ravel()/np.linalg.norm(v)

    def _krylov_run(self, nk, dt, substeps, alpha, gram_tol, seed, start,
                    exact_residuals):
        """One Krylov spectrum of L at the step dt, as a dict: the
        KrylovSpectrum (ks), the modes kept (lam, res, C), the traces of
        the snapshots and of the modes (traces, rel), |1>> (one), and the
        ratio and rate of steady_certificate."""
        import warnings
        from .krylovspectrum import _res, krylov_spectrum_dmrg
        sector = self._sector(start)
        if start is None and sector:
            start = self._sector_start(sector, seed)
        starts = None if start is None else self._seeds(*start)
        ks = krylov_spectrum_dmrg(self.doubled, self.L, nk=nk, dt=dt,
                                  alpha=alpha, gram_tol=gram_tol, seed=seed,
                                  starts=starts,
                                  exact_residuals=exact_residuals,
                                  traceless=True,
                                  sector_charge=(
                                      self._sector_identity(sector)
                                      if sector else None),
                                  substeps=substeps,
                                  project=(self._onto_sector(sector)
                                           if sector else None))
        lam, res, C = ks.eigenvalues, _res(ks), ks.coefficients
        kept = np.arange(len(lam))
        if sector and ks.sector_deflation:
            keep = self._outside_sector(ks, sector) <= 0.5
            lam, res, C = lam[keep], res[keep], C[:, keep]
            kept = kept[keep]
        inner = self._algebra()[0]
        one = self._identity()
        traces = np.array([inner(one, rho) for rho in ks.states])
        norms = np.sqrt(np.abs(np.einsum("ik,ij,jk->k", C.conj(), ks.M, C)))
        rel = np.abs(C.T @ traces)/np.maximum(norms, 1e-300)
        rel = rel/np.sqrt(abs(inner(one, one)))
        with warnings.catch_warnings():   # the run returned warns, once
            warnings.simplefilter("ignore")
            order = _steady_first(lam, rel)
        weight = 1.0
        if len(lam):
            # in a sector the identity is that of the sector, `part` of ||1||
            part = (np.sqrt(self._sector_fraction(sector))
                    if sector and ks.sector_deflation else 1.0)
            unit = np.sqrt(abs(inner(one, one)))*part
            weight = identity_weight(ks.M, np.conj(traces)/unit,
                                     rel[order[0]]/part, gram_tol)
        ratio, rate = steady_certificate(lam[order], max(nk - 1, 1)*dt,
                                         weight)
        return dict(ks=ks, lam=lam, res=res, C=C, traces=traces, rel=rel,
                    one=one, dt=float(dt), ratio=ratio, rate=rate, kept=kept)

    def _spectrum_dmrg(self, nk, dt, alpha, gram_tol, seed, start=None,
                       exact_residuals=None, substeps=1):
        import warnings
        levels = (RESIDUAL_LEVELS if exact_residuals is None else
                  0 if exact_residuals is True else int(exact_residuals))
        exact_residuals = exact_residuals is True
        given = dt is not None
        if not given:
            dt = DT / rate_unit(self.H, self.jumps)
        args = (alpha, gram_tol, seed, start, exact_residuals)
        run = self._krylov_run(nk, dt, substeps, *args)
        repetitions = 0
        if not given and nk > 2 and not run["ratio"] <= STEADY_TOL:
            # one repetition at a longer step; a run that fails there, or
            # ends further from the steady state, leaves the first one
            repetitions = 1
            try:
                again = self._krylov_run(nk, dt*_longer(run["ratio"]),
                                         max(substeps, run["ks"].substeps),
                                         *args)
            except (RuntimeError, ArithmeticError, ValueError,
                    np.linalg.LinAlgError):
                again = None
            if again is not None and again["ratio"] < run["ratio"]:
                run = again
        sector = self._sector() if start is None else None
        if sector:
            free = self._free_charges(sector,
                                      self._sector_start(sector, seed)[0])
            if free:
                warnings.warn(
                    "Lindblad_Chain: H and the jumps also conserve %s, which "
                    "the conserved sector of the chain does not fix, so the "
                    "steady state is not unique and the one returned is that "
                    "of one value; fix it with set_conserved_sector()"
                    % " and ".join(free), RuntimeWarning, stacklevel=3)
        ks, lam, res, C = run["ks"], run["lam"], run["res"], run["C"]
        traces, one = run["traces"], run["one"]
        order = _steady_first(lam, run["rel"])
        lam, res, C = lam[order], res[order], C[:, order]
        true = (res if exact_residuals else
                ks.exact_residuals(run["kept"][order][:levels]))
        if true is not None and not exact_residuals:
            res = np.concatenate([true, res[levels:]])
        converged = bool(run["ratio"] <= STEADY_TOL)
        self.certificate = dict(ratio=run["ratio"], rate=run["rate"],
                                converged=converged, dt=run["dt"],
                                first_dt=float(dt), repetitions=repetitions)
        if true is not None:
            self._check_gap(lam, true, nk, run["dt"])
        if not converged and len(lam):
            if given or not repetitions:
                tail = ""
            elif run["dt"] != dt:
                tail = (" (the default step, %.3g at first, was lengthened "
                        "once)" % dt)
            else:
                tail = (" (a run at a longer step failed or ended further "
                        "from the steady state)")
            warnings.warn(
                "Lindblad_Chain: the evolution did not reach the steady "
                "state: |lambda_0| = %.3g, zero in the exact one, against "
                "a slowest decay rate found of %.3g puts the error of an "
                "expectation value at about %.3g (tolerance %g). "
                "nk*dt = %.3g has to cover several times the inverse of "
                "the slowest rate: give a longer dt, or a larger nk%s"
                % (abs(lam[0]), run["rate"], run["ratio"], STEADY_TOL,
                   nk*run["dt"], tail),
                SteadyStateWarning, stacklevel=3)
        inner, sandwich, mpo = self._algebra()
        self._steady = ("DMRG", ks.states, C[:, 0]/(C[:, 0] @ traces))

        def obs(O, k):
            Om = mpo(_ket(self.chain, _terms(O)))
            t = np.array([sandwich(one, Om, rho) for rho in ks.states])
            c = C[:, k]
            value = c @ t
            tr = c @ traces
            if k == 0:
                return value / tr
            return value / np.sqrt(abs(np.vdot(c, ks.M @ c)))
        return lam, res, obs

    def _check_gap(self, lam, res, nk, dt):
        """The residual of the slowest decaying mode over its |lam| into the
        certificate, and a GapWarning when it is above GAP_TOL."""
        import warnings
        floor = STEADY_ZERO_TOL*float(np.max(np.abs(lam), initial=0.0))
        slow = [k for k in range(1, min(len(lam), len(res)))
                if -lam[k].real > floor]
        if not slow:
            return
        k = min(slow, key=lambda k: -lam[k].real)
        ratio = float(res[k]/abs(lam[k]))
        self.certificate["gap_residual"] = ratio
        if ratio > GAP_TOL:
            warnings.warn(
                "Lindblad_Chain: the slowest decaying mode is not "
                "converged: at lambda = %s its residual is %.2g, %.2g of "
                "|lambda|, and the dissipative gap can be off by as much "
                "(tolerance %g). Raise nk (now %d), or change dt (now "
                "%.3g) or maxm (now %d), until the level does not move"
                % (np.array2string(lam[k], precision=4), res[k], ratio,
                   GAP_TOL, nk, dt, self.doubled.maxm),
                GapWarning, stacklevel=4)

    def _algebra(self):
        """(inner, sandwich, mpo) on the doubled chain's session."""
        dc = self.doubled
        if dc.itensor_version == 3:
            s = dc._session
            return (lambda a, b: complex(s.overlap(a, b)),
                    lambda a, A, b: complex(s.overlap_aMb_operator(a, A, b)),
                    lambda op: dc.toMPO(op).cpp_handle)
        from .pyitensor.mpsalgebra import inner
        return (inner, inner, lambda op: dc._session._mpo(op.to_terms()))

    def _identity(self):
        """|1>> of the doubled chain."""
        dc = self.doubled
        if dc.itensor_version == 3:
            return dc._session.doubled_identity_mps()
        from .pyitensor.vectorize import identity_mps
        return identity_mps(dc._session.sites)

    def _sector_projectors(self, sector):
        """The projections of a state of the doubled chain on the charges of
        a sector on the ket and on the bra side"""
        from .thermalmps import _site_charges, sector_projector
        if INDEX_CHARGE in sector:
            from .multioperatortk.charge import chain_sites
            sites = chain_sites(self.chain)
            dims = [sites.dim(i) for i in range(1, sites.length() + 1)]
            ket = [q for d in dims for q in (np.arange(d), np.zeros(d, int))]
            target = [int(sector[INDEX_CHARGE])]
        else:
            ket, *target = _site_charges(self.chain, sector=sector)
        # the ket is on the even sites, the ancillas hold zeros
        bra = [q for i in range(0, len(ket), 2) for q in (ket[i+1], ket[i])]
        return [sector_projector(self.doubled, keys, *target)
                for keys in (ket, bra)]

    def _sector_identity(self, sector):
        """|1_q>>, the identity of a sector on the doubled chain"""
        from .mps import MPS
        project = self._sector_projectors(sector)[0]
        return project(MPS(self.doubled,
                           cpp_handle=self._identity())).cpp_handle

    def _onto_sector(self, sector):
        """The projection of a handle on the sector, ket and bra. Every other
        sector has a steady state too, so a rounding error that reaches one
        does not decay, and the steps can make it grow."""
        from .mps import MPS
        ket, bra = self._sector_projectors(sector)
        return lambda x: bra(ket(MPS(self.doubled, cpp_handle=x))).cpp_handle

    def _outside_sector(self, ks, sector):
        """The weight of every Ritz vector of ks outside the sector, on the
        ket or on the bra side, from the overlaps of the stored snapshots
        with their projections. It is one for a mode of another sector, and
        the leak of the snapshots for a mode of the sector."""
        onto = self._onto_sector(sector)
        inside = [onto(x) for x in ks.states]
        inner = self._algebra()[0]
        P = np.array([[inner(a, b) for b in inside] for a in ks.states])
        C = ks.coefficients
        num = np.einsum("ik,ij,jk->k", C.conj(), P, C)
        den = np.einsum("ik,ij,jk->k", C.conj(), ks.M, C)
        return 1 - (num / den).real

    def _sector_fraction(self, sector):
        """The share of the basis states of the chain in the sector"""
        from .multioperatortk.charge import chain_sites, sector_dimension
        sites, total = chain_sites(self.chain), 1
        if INDEX_CHARGE in sector:
            count = np.ones(1)
            for i in range(1, sites.length() + 1):
                count = np.convolve(count, np.ones(sites.dim(i)))
            return float(count[int(sector[INDEX_CHARGE])]/np.sum(count))
        for i in range(1, sites.length() + 1):
            total *= sites.dim(i)
        return sector_dimension(self.chain, sector)/total

    def _seeds(self, psi, phi):
        """Local vectors of |psi>|psi> and |psi>|phi> on the doubled chain."""
        n = len(self.chain.sites)
        if len(psi) != n or len(phi) != n:
            raise ValueError("Lindblad_Chain: start=(psi, phi) needs one "
                             "basis state per site, %d of them" % n)
        dc = self.doubled
        if dc.itensor_version == 3:
            dim = dc._session.site_dim
        else:
            dim = dc._session.sites.dim

        def basis(k, j):
            v = np.zeros(dim(k), dtype=complex)
            v[j] = 1.0
            return v
        p = [basis(2 * i + o, psi[i]) for i in range(n) for o in (1, 2)]
        u = [basis(2 * i + 1, psi[i]) if o == 1 else basis(2 * i + 2, phi[i])
             for i in range(n) for o in (1, 2)]
        return p, u

    def _spectrum_ed(self, nk=20):
        """The levels of L on the physical Hilbert space, vec(rho)_{ab} =
        rho_ab row-major, so that A rho B is kron(A, B^T) vec(rho): all of
        them from a dense L up to algebra.maxsize entries of rho, and the nk
        slowest ones from a sparse L above (_sparse_modes)."""
        from .algebra import algebra
        sector = self._sector()
        matrix = self._ed_matrix(full=sector is None)
        L = self._superoperator(matrix)
        D = int(round(np.sqrt(L.shape[0])))
        if D * D <= algebra.maxsize:
            L = L.toarray()
            lam, V = np.linalg.eig(L)
        else:
            lam, V = _sparse_modes(L, max(int(nk), 2))
        V = V / np.linalg.norm(V, axis=0)
        rel = np.abs(np.trace(V.reshape(D, D, -1)))/np.sqrt(D)
        order = _steady_first(lam, rel)
        lam, V = lam[order], V[:, order]
        res = np.linalg.norm(L @ V - V * lam, axis=0)
        self._steady = ("ED", V[:, 0].reshape(D, D)/np.trace(
            V[:, 0].reshape(D, D)), None)

        def element(O):
            """O between the states of the sector, also when it leaves it"""
            if sector is None:
                return matrix(O)
            cols = self.chain.get_ED_obj()._sector_cols
            return self._ed_matrix()(O)[cols][:, cols]

        def obs(O, k):
            R = V[:, k].reshape(D, D)
            value = np.sum((element(_terms(O)) @ R).diagonal())
            return value / np.trace(R) if k == 0 else value
        return lam, res, obs


ED_BLOCK = 1000    # a block of L up to this size is diagonalized as a dense
# matrix by _sparse_modes
ED_DENSE = 5000    # and up to this size when the first sparse search does not
# converge. Under a weak dissipation every mode decays slowly, so the filter
# needs a time of many 1/rates, and more work than the dense matrix: 5 spins
# with decays of 1e-3 ran for minutes, against seconds
ED_STEP = 30.0     # the time T of its filter exp(T L), over the 1-norm of L
ED_TOL = 1e-11     # the accuracy of the eigenvectors of the filter


def _sparse_modes(L, n):
    """(lam, V): the n eigenvalues of largest real part of the sparse
    Lindbladian L on the row-major vec(rho), and their eigenvectors.

    L falls into the blocks of its graph (eigenblocks.find_blocks), one per
    difference of charge of the ket and the bra when H and the jumps have a
    charge. In a block the slowest modes are the largest eigenvalues of
    exp(T L), which the Arnoldi iteration finds first. A shift-invert
    search orders by |lambda - sigma|, so it misses a slow mode that turns
    fast. A block where this does not converge at the first time T is
    diagonalized as a dense matrix up to ED_DENSE entries.

    <<1|L = 0 holds in every block with diagonal entries of rho, so the
    steady state found first is taken out of the space exactly, and a second
    zero mode of the same block is then found as a traceless one. It is
    returned with a trace, for the check of _steady_first."""
    from .edtk.eigenblocks import find_blocks
    size = L.shape[0]
    D = int(round(np.sqrt(size)))
    blocks = find_blocks(L) or [np.arange(size)]
    lams, vecs = [], []
    for b in blocks:
        one = (b % (D + 1) == 0).astype(float)
        Lb = L[b][:, b] if len(blocks) > 1 else L
        found = None
        if len(b) > ED_BLOCK:
            found = _slowest(Lb, n, one if np.any(one) else None)
        if found is None:
            lam, V = np.linalg.eig(Lb.toarray())
            pick = _slow_first(lam, _traces(V, b, D), D)[:n]
            found = lam[pick], V[:, pick]
        lam, V = found
        lams.append(lam)
        vecs.append((b, V))
    where = [(i, k) for i, lam in enumerate(lams) for k in range(len(lam))]
    lam = np.concatenate(lams)
    trace = np.concatenate([_traces(V, b, D) for b, V in vecs])
    pick = _slow_first(lam, trace, D)[:n]
    out = np.zeros((size, len(pick)), dtype=complex)
    for j, m in enumerate(pick):
        i, k = where[m]
        out[vecs[i][0], j] = vecs[i][1][:, k]
    return lam[pick], out


def _resolvent(L, x, a, zs, dense):
    """a (L + z)^{-1} x for every z of zs"""
    out = np.zeros(len(zs), dtype=complex)
    if dense:
        from scipy.linalg import schur, solve_triangular
        R, Q = schur(L.toarray(), output="complex")
        x, a, one = Q.conj().T @ x, a @ Q, np.eye(len(x))
        for i, z in enumerate(zs):
            out[i] = a @ solve_triangular(R + z*one, x)
        return out
    from scipy.sparse.linalg import splu
    one = sparse.identity(len(x), format="csc", dtype=complex)
    for i, z in enumerate(zs):
        out[i] = a @ splu(sparse.csc_matrix(L) + z*one).solve(x)
    return out


def _traces(V, b, D):
    """|Tr r| of the columns of V, normalized, on the entries b of vec(rho)"""
    return (abs(np.sum(V[b % (D + 1) == 0], axis=0))
            / np.linalg.norm(V, axis=0))


def _slow_first(lam, trace, D):
    """The order of the modes by decreasing real part, with the zero modes
    that carry a trace before all the others: a part of the system that no
    jump reaches gives many modes without decay, and a symmetry many zero
    modes without a trace."""
    steady = ((abs(lam) <= STEADY_ZERO_TOL*np.max(np.abs(lam)))
              & (trace >= STEADY_TRACE_TOL*np.sqrt(D)))
    return np.lexsort((-lam.real, ~steady))


def _slowest(L, n, one=None):
    """(lam, V) of the n slowest modes of one block of _sparse_modes; one
    is the identity in it, None in a block without diagonal entries. None
    when the search does not converge in a block of at most ED_DENSE entries."""
    from scipy.sparse.linalg import (ArpackNoConvergence, LinearOperator,
                                     eigs, expm_multiply)
    size = L.shape[0]
    T = ED_STEP/float(np.max(abs(L).sum(axis=0)))
    rng = np.random.default_rng(0)

    def search(k, clean, mean=False):
        x0 = clean(rng.normal(size=size) + 1j*rng.normal(size=size))
        # longer times for a gap far below the norm of L
        for longer in (1.,) if size <= ED_DENSE else (1., 8., 64.):
            A = (longer*T*L).tocsc()
            trace = complex(A.diagonal().sum())

            def apply(x):
                x = clean(np.asarray(x, dtype=complex).reshape(size))
                y = clean(expm_multiply(A, x, traceA=trace))
                # the mean with x leaves the zero mode as the only one of size
                # 1, also next to modes that turn and do not decay
                return 0.5*(x + y) if mean else y
            E = LinearOperator((size, size), matvec=apply, dtype=complex)
            try:
                return eigs(E, k=k, which="LM", v0=x0, tol=ED_TOL,
                            ncv=min(size - 1, max(2*k + 1, 40)),
                            maxiter=30)[1]
            except ArpackNoConvergence:
                pass
        if size <= ED_DENSE: return None
        raise RuntimeError("Lindblad_Chain, mode=\"ED\": the sparse search "
                           "did not converge for a block of %d entries of "
                           "the density matrix" % size)
    V, clean = None, lambda x: x
    if one is not None:
        steady = search(1, clean, mean=True)
        if steady is None: return None
        steady = steady[:, 0]
        trace0 = one @ steady

        def clean(x): return x - steady*((one @ x)/trace0)
        V = steady[:, None]
        n = n - 1
    X = search(min(n, size//4), clean)
    if X is None: return None
    # the levels of L itself in the space found: those of exp(T L) carry
    # their imaginary part modulo 2 pi/T
    Q = np.linalg.qr(X)[0]
    lam, Y = np.linalg.eig(Q.conj().T @ (L @ Q))
    X = Q @ Y
    if one is not None:
        zero = abs(lam) <= STEADY_ZERO_TOL*np.max(np.abs(lam))
        X[:, zero] += V
        lam, X = np.append(0.0, lam), np.hstack([V, X])
    return lam, X
