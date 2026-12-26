"""METTS: Minimally Entangled Typical Thermal States.

Reference: E.M. Stoudenmire and Steven R. White, "Minimally entangled
typical thermal state algorithms", New J. Phys. 12, 055026 (2010),
arXiv:1002.1305.

Algorithm (paper's Sec. 2):

  1. Start from a classical product state (CPS) |i>: an unentangled
     product of single-site basis states (not necessarily the
     computational/Sz basis -- any product of single-site vectors
     counts, e.g. |+x> at some sites).
  2. Imaginary-time evolve it by half the inverse temperature:
         |phi_i> = e^{-beta H/2} |i> / || e^{-beta H/2} |i> ||.
     Every operator expectation value <A> is estimated as the average of
     <phi_i|A|phi_i> over many samples i, because
         Tr[A e^{-beta H}] / Tr[e^{-beta H}]
           = sum_i <i|e^{-beta H/2} A e^{-beta H/2}|i>
             / sum_i <i|e^{-beta H}|i>
     for *any* complete CPS basis {|i>} (Eq. (1)-(2) of the paper), and
     the specific Markov chain built by repeatedly collapsing |phi_i>
     back down to a new CPS |i'> with probability |<i'|phi_i>|^2 has
     exactly this Boltzmann-weighted ensemble as its stationary
     distribution (Eq. (3)-(5)): each |phi_i> sampled from that chain is
     already properly weighted, so a plain (unweighted) sample average
     of <phi_i|A|phi_i> converges to the thermal average -- no importance
     reweighting needed, unlike generic Monte Carlo.
  3. Collapse |phi_i> to a new CPS by sequential ("perfect") sampling: a
     single left-to-right sweep samples one site at a time from its exact
     conditional marginal (given the sites already sampled to its left),
     using only the local MPS tensor -- never the full 2^N amplitude
     vector -- because canonicalizing to site 1 makes every site to the
     right already right-orthonormal, i.e. the partial trace over "the
     rest of the chain" needed for that marginal is already built into
     the tensor's own gauge (see collapse_to_cps() below; this is the
     same "perfect sampling from an MPS" trick as Ferris & Vidal, PRB 85,
     165146 (2012), and ITensor's own MPS::sample()).
  4. Alternate the collapse basis between two mutually unbiased choices
     (e.g. Sz and Sx for spin-1/2) from one sample to the next: collapsing
     repeatedly in the *same* basis lets the Markov chain get trapped for
     many steps in that basis's symmetry sector (the paper's Sec. 3.3),
     inflating the autocorrelation time; alternating fixes this in
     practice for the models the paper tests.

This module works with plain pyitensor MPS/MPO objects (mpscontainer.py)
and tdvp.py's TDVP stepper -- imaginary time is just tdvp_step()'s own
complex-dt generalization with dt=-1j*dtau (dt purely imaginary <->
tdvp_step's usual real-time exp(-i*dt*H); dt purely real <-> the decaying
exp(-dtau*H) imaginary-time propagator wanted here, since forward/backward
half-sweep coefficients -1j*(dt/2) and +1j*(dt/2) become -dtau/2 and
+dtau/2 respectively for dt=-1j*dtau -- a real, negative forward exponent,
i.e. genuine decay, not rotation). See chain.py's Chain.metts_vev() for how
this is wired into the rest of the engine (H and the observables' MPOs are
each built once from MultiOperator terms and reused across every sample).
"""

import multiprocessing

import numpy as np

from . import backend as bk
from .dmrg import _all_right_environments, _extend_right
from .index import Index, reseed_id_counter_past
from .mpscontainer import MPO, MPS, _link_at
from .mpsalgebra import applyMPO, inner, mpo_is_hermitian, real_copy
from .mpsalgebra import sum as chain_sum
from .tdvp import _gauge_center, _stored_right_environments, tdvp_step
from .tensor import ITensor, noPrime


def _site_operator_matrix(sites, opname, i):
    """The (dim,dim) matrix of single-site operator `opname` at (1-based)
    site i, in the convention that plain matrix-vector multiplication
    reproduces exactly what sites.op(opname,i) does when contracted into
    an MPS tensor -- obtained by actually invoking that same contraction
    on each basis vector, rather than re-deriving sites/base.py's
    unprimed-in/primed-out convention algebraically here."""
    s = sites.si(i)
    d = s.dim
    op = sites.op(opname, i)
    out = np.zeros((d, d), dtype=complex)
    for a in range(d):
        vec = np.zeros(d, dtype=complex)
        vec[a] = 1.0
        ket = ITensor((s,), vec)
        res = noPrime(op * ket, "Site")
        out[:, a] = bk.to_host(res.array)
    return out


def _eigenbasis(sites, opname, i):
    """(eigvals, eigvecs) of the named single-site Hermitian operator at
    site i, eigvecs as columns expressed in the site's native
    (computational) basis, by np.linalg.eigh. A name that is not
    Hermitian (S+, C, ...) raises, since eigh reads only one triangle of
    the matrix and would collapse onto the eigenbasis of another
    operator."""
    M = _site_operator_matrix(sites, opname, i)
    if np.linalg.norm(M - M.conj().T) > 1e-12*np.linalg.norm(M):
        raise ValueError("METTS collapse basis operator %r is not Hermitian "
                         "at site %d, the collapse needs a Hermitian one"
                         % (opname, i))
    return np.linalg.eigh(M)


def _build_eigcache(sites, basis_ops):
    """{(opname, i): (evals, evecs)} for every (opname, site) pair the
    sampling run will ever need, computed once up front. Without this,
    random_cps()/collapse_to_cps() would recompute the same operator's
    eigendecomposition from scratch at every site on every one of the
    nwarmup+nsamples Markov-chain iterations, even though a given
    (opname, i)'s eigenbasis never changes across the whole run -- with
    n sites and O(200-300) iterations that's tens of thousands of
    redundant eigh() calls for no reason."""
    n = sites.length()
    return {(opname, i): _eigenbasis(sites, opname, i)
            for opname in set(basis_ops) for i in range(1, n + 1)}


def product_state(sites, vectors):
    """An MPS product state (bond dimension 1 throughout) from a list of
    per-site complex vectors (vectors[i-1], length sites.dim(i)). Trivial
    dim-1 Link indices are still built between neighboring sites so this
    looks, to every downstream routine (mpsalgebra.inner, MPS.position,
    tdvp_step, ...), like any other MPS in this engine -- see
    mpscontainer.py's own module docstring on why interior sites always
    carry a Link-tagged index here. Inside backend.real_arithmetic() a
    state with no imaginary part comes in float64."""
    n = sites.length()
    links = [Index(1, tags="Link,l={}".format(k + 1)) for k in range(n - 1)]
    tensors = []
    for i in range(1, n + 1):
        s = sites.si(i)
        vec = np.asarray(vectors[i - 1], dtype=complex).reshape(-1)
        inds = []
        if i > 1:
            inds.append(links[i - 2])
        inds.append(s)
        if i < n:
            inds.append(links[i - 1])
        shape = tuple(ind.dim for ind in inds)
        tensors.append(ITensor(tuple(inds), vec.reshape(shape)))
    mps = MPS(tensors)
    mps.center = 1
    real = real_copy(mps) if bk.real_ok() else None
    return mps if real is None else real


def random_cps(sites, opname, rng, eigcache=None):
    """A random classical product state: at each site, uniformly pick one
    eigenstate of the named single-site operator (e.g. "Sz"). Valid seed
    for the METTS Markov chain regardless of choice -- the chain's
    stationary distribution doesn't depend on the starting CPS (paper,
    Sec. 2), only how many warmup steps are needed to reach it.

    eigcache: optional {(opname, i): (evals, evecs)} from
    _build_eigcache(), used instead of recomputing on every call."""
    n = sites.length()
    vectors = []
    for i in range(1, n + 1):
        _, evecs = eigcache[(opname, i)] if eigcache is not None else _eigenbasis(sites, opname, i)
        k = rng.integers(0, sites.dim(i))
        vectors.append(evecs[:, k].copy())
    return product_state(sites, vectors)


def collapse_to_cps(psi, sites, opname, rng, eigcache=None):
    """Sequential ("perfect") sampling collapse of MPS `psi` onto a new
    classical product state built from eigenstates of the single-site
    Hermitian operator `opname` (e.g. "Sz" or "Sx") -- the paper's
    "quantum measurement" collapse step (Sec. 2.2), generalized from a
    single qubit measurement to the whole chain via one left-to-right
    sweep.

    Canonicalizing to site 1 first (work.position(1)) makes every site
    i>1 right-orthonormal; contracting the running "collapsed-so-far"
    vector L into site i's tensor and reading off
    sum_{right link} |<eigenstate k|tensor>|^2 then gives exactly the
    marginal probability of outcome k at site i *conditioned on* the
    outcomes already sampled to its left -- no explicit partial trace is
    needed because right-orthonormality already performs it. This means
    the full N-site joint distribution is sampled exactly (up to the
    original MPS's own truncation), never requiring the full
    exponentially-sized amplitude vector.

    eigcache: optional {(opname, i): (evals, evecs)} from
    _build_eigcache(), used instead of recomputing on every call.

    Returns (new_cps_mps, outcomes): outcomes[i-1] is the sampled
    eigenvalue (float) at site i, for diagnostics only.
    """
    n = sites.length()
    xp = bk.xp()
    work = psi.copy()
    work.position(1)
    vectors = []
    outcomes = []
    L = None  # running collapsed-prefix amplitude, an ITensor over the current left link, or None at site 1
    for i in range(1, n + 1):
        evals, evecs = eigcache[(opname, i)] if eigcache is not None else _eigenbasis(sites, opname, i)
        T = work.A(i)
        if L is not None:
            T = L * T
        s = sites.si(i)
        right_link = next((ind for ind in T.inds if ind != s), None)
        if right_link is not None:
            mat = T.transpose_to((s, right_link))
        else:
            mat = T.transpose_to((s,)).reshape(s.dim, 1)
        # `mat` is whatever array library the engine is running on
        # (backend.py), so every step from here to `L` uses that namespace
        # rather than np.* -- on NumPy these are the identical calls in the
        # identical order, and on a device they are the difference between
        # a resident (d,chi) amplitude block and one that makes a silent
        # round trip per site, per collapse, per sample. `evecs` stays on
        # the host: it is the d x d eigenbasis, needed there anyway for
        # rng.choice and for the product state built below.
        rot = bk.asarray(evecs.conj().T) @ mat  # amplitude of each eigenbasis outcome, per remaining right-link value
        probs_raw = xp.sum(xp.abs(rot) ** 2, axis=1)
        # The one host round trip of this loop, and it is O(d) rather than
        # O(d*chi): rng.choice needs the probabilities, and a data-dependent
        # multinomial draw is host work.
        probs_host = np.asarray(bk.to_host(probs_raw), dtype=float)
        total = probs_host.sum()
        p = probs_host / total
        p = p / p.sum()  # re-normalize away roundoff so rng.choice never complains
        k = int(rng.choice(s.dim, p=p))
        vectors.append(evecs[:, k].copy())
        outcomes.append(float(evals[k]))
        if right_link is not None:
            # rot[k] and probs_raw[k] both still live wherever `mat` did,
            # so the collapsed-prefix amplitude never leaves the device.
            L = ITensor((right_link,), rot[k, :] / xp.sqrt(probs_raw[k]))
    new_cps = product_state(sites, vectors)
    return new_cps, outcomes


# leading steps preceded by an expansion, of each sample in imaginary time
# and of both of its states in real time
GSE_STEPS = 2
GSE_CUTOFF = 1e-8 # cutoff of that expansion, the tdvp_gse_cutoff default


def _step_shift(psi, H, dt):
    """The constant one imaginary-time step takes out of H: the energy of
    psi, or 0 when |dt| times it is below 1. exp(-tau H) scales the state
    by e^{-tau E}, which the normalization after the step drops, but which
    leaves the range of a double when H holds a large constant. v3's
    Chain::metts_tdvp_step has the same rule."""
    e = complex(inner(psi, H, psi)).real / complex(inner(psi, psi)).real
    return e if abs(dt * e) > 1.0 else 0.0


def _energy_at_site_one(psi, H, envs):
    """<psi|H|psi>/<psi|psi>, with psi brought to its centre on site 1:
    the right environments of psi closed with the tensor of site 1, whose
    norm is that of psi. envs is the env_cache of tdvp_step: the
    environments the last step left in it serve here when they are still
    those of psi, otherwise they are built and left for the next step."""
    _gauge_center(psi, 1)
    env = _stored_right_environments(envs, psi, H)
    if env is None:
        env = _all_right_environments(H, psi)
        n = psi.length()
        envs["right"] = (tuple(H.A(k) for k in range(1, n + 1)),
                         tuple(psi.A(k) for k in range(1, n + 1)), env)
    R, bra = env[2]
    closed, _ = _extend_right(R, bra, H, psi, 1)
    return complex(closed.scalar()).real / _norm_at_site_one(psi)**2


def _norm_at_site_one(psi):
    """The norm of a state whose centre is on site 1."""
    return float(bk.to_host(bk.xp().linalg.norm(psi.A(1).array)))


def _minus_constant(H, e):
    """The MPO of H - e, nothing truncated (one more state per bond)."""
    n = H.length()
    links = [None] + [Index(1, tags="Link") for _ in range(n - 1)] + [None]
    tensors = []
    for i in range(1, n + 1):
        phys = [ind for ind in H.A(i).inds if ind.hastags("Site")]
        inds = tuple(ind for ind in [links[i - 1]] + phys + [links[i]]
                     if ind is not None)
        tensors.append(ITensor(inds, bk.eye(phys[0].dim).reshape(
            tuple(ind.dim for ind in inds))))
    return chain_sum(H, MPO(tensors) * (-e))


def _expand(psi, H, dt, order, maxdim):
    """psi with its bonds enlarged by a global subspace expansion of Krylov
    order `order` (gse.py), the same state. The Krylov vectors are those of
    H minus the energy of psi under the rule of _step_shift for a step dt:
    H psi = E psi + (H - E) psi, and the relative cutoff on H psi drops the
    second part, which holds every new direction, once its weight
    (Delta H/E)^2 is below the cutoff. v3's Chain::metts_expand is the
    same."""
    from .gse import global_subspace_expand
    e = _step_shift(psi, H, dt)
    K = H if e == 0.0 else _minus_constant(H, e)
    with bk.pad_bonds_suspended():
        return global_subspace_expand(K, psi, order, GSE_CUTOFF,
                                      maxdim=maxdim, bond_maxdim=maxdim,
                                      route="METTS")


def _expand_real_time(psi, H, dt, order, maxdim):
    """_expand before a real-time step, where it is needed: some bond of
    psi is below min(maxdim, the local space on either side). Under
    backend.set_pad_bonds every bond has the pad width, whatever its rank,
    so there the expansion always runs (it drops the padding first). A zero
    state has no Krylov vector and is returned as it is."""
    from ..timedependent import bonds_below_full
    n = psi.length()
    links = [_link_at(psi, b, b + 1).dim for b in range(1, n)]
    dims = [next(ind.dim for ind in psi.A(i).inds if ind.hastags("Site"))
            for i in range(1, n + 1)]
    if not bk.pad_bonds() and not bonds_below_full(dims, links, maxdim):
        return psi
    if not abs(inner(psi, psi)) > 0.0:
        return psi
    return _expand(psi, H, dt, order, maxdim)


def imaginary_time_evolve(psi, H, dbeta_half, nsteps, cutoff, maxdim, niter=30,
                          hermitian=None, implicit=None, gse_order=0,
                          grading=None):
    """Evolve psi by e^{-dbeta_half*H}, via nsteps of imaginary-time TDVP
    (dt=-1j*(dbeta_half/nsteps) passed to tdvp_step's own -i*dt real-time
    convention -- see this module's docstring for why that gives genuine
    decay rather than rotation), renormalizing after every step since
    imaginary-time evolution isn't norm-preserving (unlike the real-time
    case tdvp_step was originally written for). `hermitian` is
    tdvp_step's, decided here once for all nsteps when None.

    gse_order > 1 enlarges the bonds of psi before each of the first
    GSE_STEPS steps by a global subspace expansion of that Krylov order
    (gse.py), which leaves the state itself unchanged. A METTS sample
    starts from a product state, and the two-site update of TDVP, or of
    the implicit route, sees a term of H only through the two sites it
    updates: a term that reaches beyond two neighbours (S_0.S_2, the
    closing bond of a ring, Sx_0 Sx_1 Sx_2) acts on the product state
    as a mean field and cannot open the bonds it crosses. The sample
    then stays close to the product state, and the thermal average came
    out 18.7% too high on a spin-1 star and 1.4 to 2.2% on Heisenberg
    rings of 4 to 8 sites (2026-12-10 audit). Measured with the exact
    METTS Markov chain of the spin-1 star at T=1: one expansion of
    order 3 left 1.3e-3 of <H> on TDVP and 2.7e-2 on the implicit route
    (whose first step on the logarithmic grid is short), an expansion
    before each of the first two steps leaves 1e-5 and 2.4e-4, the
    second one acting on the state the first step entangled.
    The expansion takes its own cutoff, GSE_CUTOFF, as TDVP_GSE does:
    on v3 the expansion at the chain's cutoff of 1e-12 kept directions
    of rounding size at the ends of the chain, where the bond already
    holds the whole space, and changed the state (fidelity 0.95 on the
    spin-1 star). v3's Chain::metts_imaginary_evolve does the same.

    grading is that of a conserved sector: the state is projected on the
    sector after each step, since e^{-tau H} multiplies the weight that
    rounding puts outside by e^{2 tau (E_sector - E_0)}."""
    if dbeta_half == 0: return psi
    def expand(psi):
        return _expand(psi, H, dbeta_half / nsteps, gse_order, maxdim)
    nexpand = GSE_STEPS if gse_order > 1 else 0
    if implicit is not None:
        # the implicit steps of a logarithmic grid (implicit.py,
        # arXiv:2606.02930): `implicit` is the plan imaginarytime.py
        # builds, one list of betas per step, and replaces the TDVP steps
        from .implicit import implicit_step
        for k, betas in enumerate(implicit["steps"]):
            if k < nexpand: psi = expand(psi)
            psi = implicit_step(psi, H, betas, implicit["shift"], cutoff,
                                maxdim, nsweeps=implicit["nsweeps"],
                                tol=implicit["tol"],
                                krylov=implicit["krylov"],
                                maxiter=implicit["maxiter"],
                                shift_energy=implicit["shift_energy"])
            if grading is not None: psi = grading.project(psi)
        return psi
    if hermitian is None:
        hermitian = mpo_is_hermitian(H)
    dt = -1j * (dbeta_half / nsteps)
    # One set of right environments per step: those a step leaves are the
    # ones the next step starts from, and they give the energy of its shift
    # (the rule of _step_shift). An expansion changes the tensors, and they
    # are then built again.
    envs = {}
    for k in range(nsteps):
        if k < nexpand: psi = expand(psi)
        e = _energy_at_site_one(psi, H, envs)
        psi = tdvp_step(psi, H, dt, cutoff=cutoff, maxdim=maxdim, niter=niter,
                        hermitian=hermitian, env_cache=envs,
                        shift=e if abs(dt * e) > 1.0 else 0.0)
        psi.set_A(1, psi.A(1) * (1.0 / _norm_at_site_one(psi)))
        if grading is not None:
            psi, envs = grading.project(psi), {}
    return psi


class LocalSweep:
    """<phi|A|phi> of many operators from one sweep over phi. The served
    operators are sums of terms on at most two sites; their one-site and
    two-site values are read off the transfer environments of phi, with no
    MPO. values are those of <phi|A|phi> as inner() gives them, phi not
    renormalized. Every step takes the namespace of backend.py, and the
    values come to the host in one transfer per sample.

    terms: {position of the operator in the list: its _local_terms}; nops:
    the length of that list, for which measure() returns one entry each,
    zero for an operator that is not served."""

    def __init__(self, sites, terms, nops):
        self.served = frozenset(terms)
        self.nops = nops
        self.keys = sorted({key for t in terms.values() for _, key in t})
        where = {key: v for v, key in enumerate(self.keys)}
        entries = [(k, where[key], c) for k, t in terms.items() for c, key in t]
        self.rows = np.array([e[0] for e in entries], dtype=int)
        self.cols = np.array([e[1] for e in entries], dtype=int)
        self.coefs = np.array([e[2] for e in entries], dtype=complex)
        self.mats = {}
        for i, names in {op for key in self.keys for op in key}:
            M = np.eye(sites.dim(i), dtype=complex)
            for name in names:  # the written order, the last acts first
                M = M @ _site_operator_matrix(sites, name, i)
            self.mats[(i, names)] = bk.asarray(M)

    def folds(self, n):
        """Site tensors that one sweep over n sites folds: both families of
        environments, a block per one-site operator, and the walk from the
        left operator of the pairs to their last right one."""
        last = {}
        for key in self.keys:
            if len(key) == 2:
                last[key[0]] = key[1][0]  # the keys are sorted
        return 2 * n + len(self.mats) + sum(b - op[0] for op, b in last.items())

    def measure(self, phi):
        xp = bk.xp()
        n = phi.length()
        A = [None] * (n + 1)  # (left link, site, right link)
        for i in range(1, n + 1):
            left, right = _link_at(phi, i, i - 1), _link_at(phi, i, i + 1)
            s = next(ind for ind in phi.A(i).inds if ind.hastags("Site"))
            arr = phi.A(i).transpose_to(
                tuple(ind for ind in (left, s, right) if ind is not None))
            A[i] = arr.reshape(left.dim if left is not None else 1, s.dim,
                               right.dim if right is not None else 1)

        # environments and blocks are (ket link, bra link); an operator
        # matrix is (out, in) and acts on the ket
        def fold_left(E, i, op=None):
            T = xp.tensordot(E, A[i], (0, 0))  # bra link, site, ket link
            if op is None:
                return xp.tensordot(T, A[i].conj(), ([0, 1], [0, 1]))
            T = xp.tensordot(T, self.mats[op], (1, 1))  # bra, ket, site
            return xp.tensordot(T, A[i].conj(), ([0, 2], [0, 1]))

        def fold_right(E, i, op=None):
            T = xp.tensordot(A[i], E, (2, 0))  # ket link, site, bra link
            if op is None:
                return xp.tensordot(T, A[i].conj(), ([1, 2], [1, 2]))
            T = xp.tensordot(T, self.mats[op], (1, 1))  # ket, bra, site
            return xp.tensordot(T, A[i].conj(), ([2, 1], [1, 2]))

        one = bk.asarray(np.ones((1, 1), dtype=complex))
        L, R = [one] * (n + 1), [one] * (n + 1)  # L[i]: 1..i, R[i]: i+1..n
        for i in range(1, n):
            L[i] = fold_left(L[i - 1], i)
        for i in range(n, 0, -1):
            R[i - 1] = fold_right(R[i], i)
        blocks = {}  # an operator on site i closed on its right

        def block(op):
            if op not in blocks:
                blocks[op] = fold_right(R[op[0]], op[0], op)
            return blocks[op]

        out, left, at, run = [], None, 0, None
        for key in self.keys:
            if len(key) == 0:  # a constant
                out.append(R[0][0, 0])
            elif len(key) == 1:
                out.append(xp.sum(L[key[0][0] - 1] * block(key[0])))
            else:  # the pairs of one left operator follow each other
                if key[0] != left:
                    left, at = key[0], key[0][0]
                    run = fold_left(L[at - 1], at, left)
                while at + 1 < key[1][0]:
                    at += 1
                    run = fold_left(run, at)
                out.append(xp.sum(run * block(key[1])))
        values = np.zeros(self.nops, dtype=complex)
        if out:
            np.add.at(values, self.rows,
                      self.coefs * bk.to_host(xp.stack(out))[self.cols])
        return values


def _local_terms(terms, n):
    """The terms (MultiOperator.to_terms()) of an operator on n sites as
    [(coefficient, ((site, names), ...))], sites ascending, when each acts
    on at most two sites, and None otherwise, or when a factor is fermionic
    (its name starts with C) and the MPO builder threads its string."""
    out = []
    for coef, factors in terms:
        by_site = {}
        for name, i in factors:
            if name.startswith("C") or not 1 <= i <= n:
                return None
            if name != "Id":
                by_site.setdefault(i, []).append(name)
        if len(by_site) > 2:
            return None
        out.append((complex(coef), tuple((i, tuple(names)) for i, names
                                         in sorted(by_site.items()))))
    return out


def local_sweep(sites, terms_ops):
    """The LocalSweep of the operators of terms_ops that it can measure,
    or None when one MPO each folds fewer site tensors, n per operator: a
    single operator, or a few that hold all pairs. v3's
    Chain::metts_local_sweep has the same rule."""
    n = sites.length()
    local = {k: _local_terms(terms, n) for k, terms in enumerate(terms_ops)}
    local = {k: terms for k, terms in local.items() if terms is not None}
    if len(local) < 2:
        return None
    sweep = LocalSweep(sites, local, len(terms_ops))
    return sweep if sweep.folds(n) <= n * len(local) else None


def _real_hamiltonian(H, eigcache, initial_cps, implicit, gse_order):
    """H as an MPO of float64 arrays (chain._real_mpo) when every sample of
    a Markov chain is real, None otherwise: H is a real operator, and so is
    every collapse basis (that of Sy is not) and the state given. Only for
    the plain TDVP steps on the host."""
    from . import chain as _chainmod
    if (not _chainmod.REAL_ARITHMETIC or bk.is_device()
            or implicit is not None or gse_order > 1):
        return None
    if any(np.any(np.imag(evecs)) for _, evecs in eigcache.values()):
        return None
    with bk.real_arithmetic():
        if initial_cps is not None and real_copy(initial_cps) is None:
            return None
        return _chainmod._real_mpo(H)


def _metts_single_chain(H, sites, ops, beta, nsamples, nwarmup,
                         dbeta_half_step, cutoff, maxdim, basis_ops,
                         initial_cps, seed, niter, implicit=None, gse_order=3,
                         sweep=None):
    """One full METTS Markov chain (nwarmup discarded + nsamples retained
    iterations), sequential -- the body metts_thermal_average() always ran
    before njobs= was added. Returns (means, stderrs, nsamples) -- the
    trailing nsamples is only needed by _pool_chain_results() below, to
    weight/combine several independent chains' statistics correctly.
    `sweep` (local_sweep()) measures the operators whose entry in ops is
    None. Real samples run in float64 (_real_hamiltonian)."""
    rng = np.random.default_rng(seed)
    beta_half = beta / 2.0
    nsteps = max(1, int(np.ceil(beta_half / dbeta_half_step)))
    eigcache = _build_eigcache(sites, basis_ops)
    nbasis = len(basis_ops)
    samples = [[] for _ in ops]
    total_iters = nwarmup + nsamples
    herm = mpo_is_hermitian(H)  # once, not per step; see tdvp_step
    Hr = _real_hamiltonian(H, eigcache, initial_cps, implicit, gse_order)
    if Hr is not None:
        H = Hr

    with bk.real_arithmetic(Hr is not None):
        if initial_cps is None:
            cps = random_cps(sites, basis_ops[0], rng, eigcache)
        else:
            cps = initial_cps if Hr is None else real_copy(initial_cps)
        for it in range(total_iters):
            phi = imaginary_time_evolve(cps, H, beta_half, nsteps, cutoff, maxdim, niter=niter,
                                        hermitian=herm, implicit=implicit,
                                        gse_order=gse_order)
            if it >= nwarmup:
                local = sweep.measure(phi) if sweep is not None else None
                for j, A in enumerate(ops):
                    samples[j].append(local[j] if A is None else inner(phi, A, phi))
            basis = basis_ops[it % nbasis]
            cps, _ = collapse_to_cps(phi, sites, basis, rng, eigcache)

    means, stderrs = [], []
    for vals in samples:
        arr = np.array(vals)
        means.append(arr.mean())
        stderrs.append(arr.std(ddof=1) / np.sqrt(len(arr)) if len(arr) > 1 else 0.0)
    return means, stderrs, nsamples


def _max_index_id(sites, H, ops, initial_cps=None):
    """Highest Index.id reachable from sites/H/ops/initial_cps -- see
    index.py's reseed_id_counter_past() docstring for why
    _run_chain_worker() below needs this before it lets this (freshly
    spawned) process mint any Index of its own. initial_cps is normally
    None here (metts_thermal_average() rejects initial_cps together with
    njobs>1, the only caller of _run_chain_worker), but is still scanned
    -- not just H/sites/ops -- so this stays correct if that guard is
    ever relaxed, or if _run_chain_worker() is ever called directly with
    a real initial_cps (as tests/test_metts_vev.py's own collision
    regression test does)."""
    max_id = -1
    for i in range(1, sites.length() + 1):
        max_id = max(max_id, sites.si(i).id)
    chains = [H] + [A for A in ops if A is not None]
    if initial_cps is not None:
        chains.append(initial_cps)
    for chain in chains:
        for i in range(1, chain.length() + 1):
            for ind in chain.A(i).inds:
                max_id = max(max_id, ind.id)
    return max_id


def _run_chain_worker(args):
    """Top-level (picklable) target for multiprocessing.Pool -- a bound
    method or closure wouldn't survive pickling under the 'spawn' start
    method, so this just unpacks a plain tuple and calls
    _metts_single_chain() directly. Reseeds this worker's own Index id
    counter first, past every id already present in the H/sites/ops/
    initial_cps it just received (see index.py's reseed_id_counter_past()
    for why a freshly spawned worker's ids otherwise restart at 0 and can
    silently collide with those -- confirmed directly, this used to make
    njobs>1 raise "shape-mismatch for sum" deep inside a worker's own
    tensor contraction, or worse, silently mismatch same-dimension legs)."""
    H, sites, ops, initial_cps = args[0], args[1], args[2], args[10]
    reseed_id_counter_past(_max_index_id(sites, H, ops, initial_cps))
    return _metts_single_chain(*args)


def _pool_chain_results(results, nops):
    """Combine several independent chains' (means, stderrs, nsamples)
    triples into the single (means, stderrs) pair metts_thermal_average()
    would have returned had all chains' retained samples been pooled into
    one flat array -- without ever needing the raw per-sample values
    themselves (each chain only reports its own mean/stderr/count).

    Exact, not approximate: writing v_k = stderr_k^2 * n_k for chain k's
    own (ddof=1) sample variance and M for the pooled mean, the identity
    sum_i |x_i - M|^2 = sum_k [ (n_k-1)*v_k + n_k*|m_k - M|^2 ]
    holds for any partition of a dataset into groups (the cross term
    sum_{i in k} (x_i - m_k) vanishes since m_k is group k's own mean) --
    this holds equally for complex-valued samples (METTS <Op> can have a
    small numerical-noise imaginary part) since |.|^2 is still the
    relevant squared norm and the same orthogonality argument applies."""
    means_out, stderrs_out = [], []
    ns = np.array([n for _, _, n in results], dtype=float)
    N = ns.sum()
    for j in range(nops):
        chain_means = np.array([means[j] for means, _, _ in results], dtype=complex)
        chain_stderr = np.array([stderrs[j] for _, stderrs, _ in results], dtype=float)
        chain_vars = chain_stderr ** 2 * ns
        M = np.sum(ns * chain_means) / N
        SS = np.sum((ns - 1) * chain_vars + ns * np.abs(chain_means - M) ** 2)
        var_pooled = SS / (N - 1) if N > 1 else 0.0
        means_out.append(M)
        stderrs_out.append(np.sqrt(var_pooled / N) if N > 0 else 0.0)
    return means_out, stderrs_out


def metts_thermal_average(H, sites, ops, beta, nsamples, nwarmup=20,
                           dbeta_half_step=0.05, cutoff=1e-10, maxdim=200,
                           basis_ops=("Sz",), initial_cps=None, seed=None,
                           niter=30, njobs=1, implicit=None, gse_order=3,
                           sweep=None):
    """Estimate Tr[A e^{-beta H}]/Tr[e^{-beta H}] for each MPO A in `ops`
    via METTS sampling (arXiv:1002.1305). An entry of `ops` is None where
    `sweep`, a LocalSweep over the same list, measures the operator.

    beta: inverse temperature (1/T).
    nsamples: number of retained METTS samples, after nwarmup discarded
        equilibration steps of the Markov chain.
    dbeta_half_step: TDVP imaginary-time step size for the e^{-beta H/2}
        evolution, split into ceil((beta/2)/dbeta_half_step) equal steps.
    basis_ops: sequence of single-site operator names to cycle the
        collapse basis over, one per sample (e.g. ("Sz","Sx") for
        spin-1/2 -- see module docstring on why alternation matters).
    initial_cps: an MPS product state seeding the chain; a random CPS in
        basis_ops[0] if not given. Not supported together with njobs>1
        (each parallel chain seeds its own independent random CPS -- a
        single shared starting point wouldn't make sense split across
        several otherwise-independent Markov chains).
    njobs: run njobs independent METTS Markov chains in separate worker
        processes (multiprocessing.Pool) instead of one -- nsamples is
        split as evenly as possible across them, each with its own
        nwarmup equilibration (a fresh chain has no warmup to share) and
        an independently-seeded RNG derived from `seed` via
        numpy.random.SeedSequence.spawn(), then their statistics are
        combined exactly via _pool_chain_results() (no raw samples need
        crossing the process boundary). This trades more total warmup
        work (njobs*nwarmup steps instead of one chain's nwarmup) for
        wall-clock time on a multi-core machine -- worth it whenever
        nsamples/njobs is comfortably bigger than nwarmup, which is
        exactly the profiled bottleneck: METTS's per-sample cost here is
        dominated by this pure-Python tensor engine's own Python-level
        bookkeeping overhead (see tdvp.py/tensor.py), not shared BLAS
        work that would otherwise make multiprocessing redundant. njobs=1
        (the default) is unchanged from before this parameter existed --
        same single-process sequential chain, same seed reproducibility.
    gse_order: Krylov order of the expansion of each product state before
        its evolution (see imaginary_time_evolve). 0 skips it, which is
        right only when every term of H acts on at most two neighbouring
        sites; vevtk/mettsvev.py decides this from the terms.

    Returns (means, stderrs): means[j] is the sample mean of ops[j],
    stderrs[j] its naive iid standard error over the nsamples retained
    samples. METTS samples are Markov-correlated, so this underestimates
    the true error unless dbeta_half_step/nwarmup are generous enough
    that consecutive samples actually decorrelate (paper, Sec. 3.3).
    """
    if beta < 0: # zero is T=inf, the average over product states
        raise ValueError("metts_thermal_average: beta (1/T) must be >= 0, got %r" % (beta,))
    if not basis_ops:
        raise ValueError("metts_thermal_average: basis_ops must be non-empty")
    if nsamples < 1:
        raise ValueError("metts_thermal_average: nsamples must be >= 1, got %r" % (nsamples,))
    if njobs < 1:
        raise ValueError("metts_thermal_average: njobs must be >= 1, got %r" % (njobs,))

    if njobs > 1 and bk.is_device():
        raise ValueError(
            "%s: njobs>1 is not supported on the %s backend. The worker "
            "processes are started with 'spawn', so each one re-imports "
            "pyitensor with the default NumPy backend rather than "
            "inheriting this process's device selection -- the chains "
            "would silently run on the host, which is exactly the "
            "quietly-became-a-CPU-run failure backend.py exists to "
            "prevent (and several processes sharing one GPU is not what "
            "you want anyway). Use njobs=1 on a device, or "
            "backend.set_backend(\"numpy\") to parallelize on the host."
            % ('metts_thermal_average', bk.backend_name()))

    if njobs == 1:
        means, stderrs, _ = _metts_single_chain(
            H, sites, ops, beta, nsamples, nwarmup, dbeta_half_step,
            cutoff, maxdim, basis_ops, initial_cps, seed, niter, implicit,
            gse_order, sweep)
        return means, stderrs

    if initial_cps is not None:
        raise ValueError("metts_thermal_average: initial_cps is not supported together with njobs>1")

    base, extra = divmod(nsamples, njobs)
    chunk_sizes = [base + (1 if k < extra else 0) for k in range(njobs)]
    chunk_sizes = [n for n in chunk_sizes if n > 0]
    if len(chunk_sizes) == 1:
        means, stderrs, _ = _metts_single_chain(
            H, sites, ops, beta, chunk_sizes[0], nwarmup, dbeta_half_step,
            cutoff, maxdim, basis_ops, None, seed, niter, implicit,
            gse_order, sweep)
        return means, stderrs

    seeds = np.random.SeedSequence(seed).spawn(len(chunk_sizes))
    tasks = [
        (H, sites, ops, beta, n_local, nwarmup, dbeta_half_step, cutoff,
         maxdim, basis_ops, None, seeds[k], niter, implicit, gse_order,
         sweep)
        for k, n_local in enumerate(chunk_sizes)
    ]
    # 'spawn', not the Linux default 'fork': confirmed directly this
    # matters, not just a style preference. fork()ing a Pool worker from a
    # parent process that has already run any numpy/scipy linear algebra
    # (which every caller here has -- at minimum this module's own eigh()
    # calls) duplicates whatever internal BLAS/OpenMP thread-pool state
    # that parent has already spun up; the classic fork-after-threading
    # hazard applies even though this process itself never touched the
    # threading module. Measured directly on a 6-site chain, nsamples=200:
    # the default fork-based Pool got monotonically *slower* as njobs grew
    # (34s/62s/73s/100s for njobs=1/2/4/8 -- each extra worker added
    # contention, not throughput), while 'spawn' (a fresh interpreter per
    # worker, no inherited thread-pool state) gave the expected
    # monotonic speedup on the same machine/workload (33s/21s/17s/14s).
    with multiprocessing.get_context("spawn").Pool(len(chunk_sizes)) as pool:
        results = pool.map(_run_chain_worker, tasks)
    return _pool_chain_results(results, len(ops))


# -- Dynamical METTS (real-time finite-T correlators), arXiv:2405.18484 --
#
# Wang, McClarty, Dankova, Honecker & Wietek, "Spectroscopy and complex-time
# correlations using minimally entangled typical thermal states" (2024),
# Sec. II / Algorithm 1. Generalizes the static thermal_average above from
# <A>_beta to the two-time correlator C_AB(t) = <A(t)B>_beta =
# <e^{iHt} A e^{-iHt} B>_beta, following the exact same METTS Markov chain
# (imaginary_time_evolve + collapse_to_cps): for each retained sample
# |psi_i>, define
#   |v_i(0)> = B|psi_i>,  |w_i(0)> = |psi_i>,
#   C^i(t) = <w_i(t)|A|v_i(t)>,
# and real-time-evolve |v_i(t)> and |w_i(t)> independently (both under H,
# via tdvp_step with dt real -- this module's own -i*dt convention, see
# the module docstring, already makes a purely real dt give genuine
# rotation rather than decay, i.e. real time). A plain (unweighted)
# average of C^i(t) over samples converges to C_AB(t), for exactly the
# same reason metts_thermal_average()'s plain average of <phi|A|phi>
# converges to <A>_beta -- the METTS Markov chain's stationary
# distribution already carries the Boltzmann weight p_i/Z (paper's
# Eq. (3)-(5), Sec. 2 above), no importance reweighting needed.
#
# No Fourier transform/windowing is done here -- this returns the raw
# time-domain samples/statistics; the frequency-domain spectral function
# (paper's Eq. (eq:mettspectral), via a Hann-windowed FFT, Sec. "Spectral
# analysis and windowing") is left to the caller (see
# vevtk/mettsdynamicalcorrelator.py), mirroring how timedependent.py's
# evolution_dmrg_DC returns (ts,cs) and dynamical_correlator() does its
# own separate FFT step on top.


def _metts_dynamical_single_chain(H, sites, A, B, beta, nt, dt, nsamples,
                                   nwarmup, dbeta_half_step, cutoff, maxdim,
                                   basis_ops, initial_cps, seed, niter,
                                   tdvp_cutoff, tdvp_maxdim, tdvp_niter,
                                   implicit=None, gse_order=3):
    """One full METTS Markov chain (nwarmup discarded + nsamples retained
    iterations) producing the time-dependent correlator C^i(t) for every
    retained sample -- the dynamical analog of _metts_single_chain()
    above. Returns (means, stderrs, nsamples): means/stderrs are complex/
    real arrays of length nt."""
    rng = np.random.default_rng(seed)
    beta_half = beta / 2.0
    nsteps = max(1, int(np.ceil(beta_half / dbeta_half_step)))
    eigcache = _build_eigcache(sites, basis_ops)

    cps = initial_cps if initial_cps is not None else random_cps(sites, basis_ops[0], rng, eigcache)

    nbasis = len(basis_ops)
    samples = np.zeros((nsamples, nt), dtype=complex)
    kept = 0
    total_iters = nwarmup + nsamples
    herm = mpo_is_hermitian(H)  # once, not per step; see tdvp_step
    # The two-site step sees a term of H only through the two sites it
    # updates, so where the terms that move the excitation of B|phi> skip a
    # site, it never leaves the site of B. The first steps in real time are
    # preceded by the expansion of the imaginary-time leg.
    nexpand = GSE_STEPS if gse_order > 1 else 0
    for it in range(total_iters):
        phi = imaginary_time_evolve(cps, H, beta_half, nsteps, cutoff, maxdim, niter=niter,
                                    hermitian=herm, implicit=implicit,
                                    gse_order=gse_order)
        if it >= nwarmup:
            v = applyMPO(B, phi, cutoff=tdvp_cutoff, maxdim=tdvp_maxdim)
            v.noPrime("Site")
            w = phi.copy()
            for k in range(nt):
                samples[kept, k] = inner(w, A, v)
                if k < nt - 1:
                    if k < nexpand:
                        v = _expand_real_time(v, H, dt, gse_order, tdvp_maxdim)
                        w = _expand_real_time(w, H, dt, gse_order, tdvp_maxdim)
                    v = tdvp_step(v, H, dt, cutoff=tdvp_cutoff, maxdim=tdvp_maxdim, niter=tdvp_niter,
                                  hermitian=herm)
                    w = tdvp_step(w, H, dt, cutoff=tdvp_cutoff, maxdim=tdvp_maxdim, niter=tdvp_niter,
                                  hermitian=herm)
            kept += 1
        basis = basis_ops[it % nbasis]
        cps, _ = collapse_to_cps(phi, sites, basis, rng, eigcache)

    means = samples.mean(axis=0)
    if nsamples > 1:
        stderrs = samples.std(axis=0, ddof=1) / np.sqrt(nsamples)
    else:
        stderrs = np.zeros(nt)
    return means, stderrs, nsamples


def _run_dynamical_chain_worker(args):
    """Top-level (picklable) target for multiprocessing.Pool, mirroring
    _run_chain_worker() above -- same reseed-past-every-existing-Index.id
    rationale (index.py's reseed_id_counter_past()), scanning H/sites/A/B
    (and initial_cps, normally None here) rather than a single-op list."""
    H, sites, A, B, initial_cps = args[0], args[1], args[2], args[3], args[13]
    reseed_id_counter_past(_max_index_id(sites, H, [A, B], initial_cps))
    return _metts_dynamical_single_chain(*args)


def _pool_chain_results_dynamical(results, nt):
    """Combine several independent chains' (means, stderrs, nsamples)
    triples (each means/stderrs now length-nt arrays) into pooled
    (means, stderrs) arrays -- elementwise application of
    _pool_chain_results()'s same exact pooled-variance identity, one time
    point at a time (that identity holds independently at every t)."""
    ns = np.array([n for _, _, n in results], dtype=float)
    N = ns.sum()
    chain_means = np.array([means for means, _, _ in results], dtype=complex)  # (nchains, nt)
    chain_stderr = np.array([stderrs for _, stderrs, _ in results], dtype=float)  # (nchains, nt)
    chain_vars = chain_stderr ** 2 * ns[:, None]
    M = np.sum(ns[:, None] * chain_means, axis=0) / N
    SS = np.sum((ns[:, None] - 1) * chain_vars + ns[:, None] * np.abs(chain_means - M[None, :]) ** 2, axis=0)
    var_pooled = SS / (N - 1) if N > 1 else np.zeros(nt)
    stderrs_out = np.sqrt(var_pooled / N) if N > 0 else np.zeros(nt)
    return M, stderrs_out


def metts_dynamical_correlator(H, sites, A, B, beta, nt, dt, nsamples,
                                nwarmup=20, dbeta_half_step=0.05,
                                cutoff=1e-10, maxdim=200,
                                basis_ops=("Sz", "Sx"), initial_cps=None,
                                seed=None, niter=30,
                                tdvp_cutoff=None, tdvp_maxdim=None,
                                tdvp_niter=50, njobs=1, implicit=None,
                                gse_order=3):
    """Estimate the real-time finite-temperature correlator
    C_AB(t) = <A(t)B>_beta = <e^{iHt} A e^{-iHt} B>_beta via dynamical
    METTS sampling (arXiv:2405.18484, Sec. II, Algorithm 1).

    H, A, B: already-built MPOs (e.g. from Chain.build_operator()) -- A,
        B used exactly as given (no conjugation/dagger), matching
        edtk/dynamics.py's dynamical_correlator_ED/dynamical_correlator_kpm
        convention this is meant to be validated against.
    beta: inverse temperature (1/T).
    nt, dt: number of real-time measurements and the (uniform) time step
        between them, i.e. C(t) is returned at t=0,dt,...,(nt-1)*dt --
        same convention as timedependent.py's evolution_dmrg_DC(nt,dt).
    nsamples, nwarmup, dbeta_half_step, cutoff, maxdim, basis_ops,
        initial_cps, seed, niter: as in metts_thermal_average() above --
        control the shared METTS Markov chain (imaginary-time sampling)
        each retained sample's correlator is measured from.
    tdvp_cutoff, tdvp_maxdim, tdvp_niter: TDVP truncation controls for the
        *real-time* evolution of |v_i(t)>/|w_i(t)> specifically -- default
        to `cutoff`/`maxdim`/50 (the real-time evolution typically wants a
        looser cutoff and a larger bond dimension than the imaginary-time
        sampling step, since |v_i(t)>/|w_i(t)> generically become more
        entangled than the METTS states |psi_i> themselves, see the
        paper's Sec. "Time-evolution using matrix product states";
        exposed separately rather than reusing cutoff/maxdim outright).
    njobs: as in metts_thermal_average() above -- run njobs independent
        Markov chains in parallel worker processes and pool statistics
        (itensor_version="python" only).
    gse_order: as in metts_thermal_average() above; the first GSE_STEPS
        real-time steps of |v_i> and |w_i> take the expansion too.

    Returns (means, stderrs): means[k] is the sample-averaged C_AB(k*dt)
    (complex), stderrs[k] its naive iid standard error over nsamples --
    see metts_thermal_average()'s own docstring for the same
    Markov-correlation caveat (likely optimistic unless dbeta_half_step/
    nwarmup are generous enough for samples to decorrelate).
    """
    if beta < 0:
        raise ValueError("metts_dynamical_correlator: beta (1/T) must be >= 0, got %r" % (beta,))
    if not basis_ops:
        raise ValueError("metts_dynamical_correlator: basis_ops must be non-empty")
    if nsamples < 1:
        raise ValueError("metts_dynamical_correlator: nsamples must be >= 1, got %r" % (nsamples,))
    if nt < 1:
        raise ValueError("metts_dynamical_correlator: nt must be >= 1, got %r" % (nt,))
    if njobs < 1:
        raise ValueError("metts_dynamical_correlator: njobs must be >= 1, got %r" % (njobs,))

    if njobs > 1 and bk.is_device():
        raise ValueError(
            "%s: njobs>1 is not supported on the %s backend. The worker "
            "processes are started with 'spawn', so each one re-imports "
            "pyitensor with the default NumPy backend rather than "
            "inheriting this process's device selection -- the chains "
            "would silently run on the host, which is exactly the "
            "quietly-became-a-CPU-run failure backend.py exists to "
            "prevent (and several processes sharing one GPU is not what "
            "you want anyway). Use njobs=1 on a device, or "
            "backend.set_backend(\"numpy\") to parallelize on the host."
            % ('metts_dynamical_correlator', bk.backend_name()))
    if tdvp_cutoff is None: tdvp_cutoff = cutoff
    if tdvp_maxdim is None: tdvp_maxdim = maxdim

    if njobs == 1:
        means, stderrs, _ = _metts_dynamical_single_chain(
            H, sites, A, B, beta, nt, dt, nsamples, nwarmup, dbeta_half_step,
            cutoff, maxdim, basis_ops, initial_cps, seed, niter,
            tdvp_cutoff, tdvp_maxdim, tdvp_niter, implicit, gse_order)
        return means, stderrs

    if initial_cps is not None:
        raise ValueError("metts_dynamical_correlator: initial_cps is not supported together with njobs>1")

    base, extra = divmod(nsamples, njobs)
    chunk_sizes = [base + (1 if k < extra else 0) for k in range(njobs)]
    chunk_sizes = [n for n in chunk_sizes if n > 0]
    if len(chunk_sizes) == 1:
        means, stderrs, _ = _metts_dynamical_single_chain(
            H, sites, A, B, beta, nt, dt, chunk_sizes[0], nwarmup, dbeta_half_step,
            cutoff, maxdim, basis_ops, None, seed, niter,
            tdvp_cutoff, tdvp_maxdim, tdvp_niter, implicit, gse_order)
        return means, stderrs

    seeds = np.random.SeedSequence(seed).spawn(len(chunk_sizes))
    tasks = [
        (H, sites, A, B, beta, nt, dt, n_local, nwarmup, dbeta_half_step,
         cutoff, maxdim, basis_ops, None, seeds[k], niter,
         tdvp_cutoff, tdvp_maxdim, tdvp_niter, implicit, gse_order)
        for k, n_local in enumerate(chunk_sizes)
    ]
    # 'spawn', not fork -- see metts_thermal_average()'s own comment on
    # this same choice above (fork-after-BLAS-threading hazard).
    with multiprocessing.get_context("spawn").Pool(len(chunk_sizes)) as pool:
        results = pool.map(_run_dynamical_chain_worker, tasks)
    return _pool_chain_results_dynamical(results, nt)
