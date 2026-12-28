"""Effective low-energy Hamiltonians by projection onto a few eigenstates.

The construction is: take the `n` lowest eigenstates of `self.hamiltonian`,
project the Hamiltonian onto the manifold they span, and fit that
projected matrix as a real linear combination of the same projections of a
chosen set of operators. The fitted coefficients are the effective
couplings.

Three things about this are easy to get wrong, and are handled explicitly
here rather than left to the caller:

* **The manifold must be closed.** Cutting `n` inside a degenerate
  multiplet leaves a manifold that is not invariant under the model's own
  symmetries, and the fit then returns plausible-looking couplings that
  mean nothing (on a Hubbard dimer, whose low manifold is a singlet plus a
  3-fold triplet, `n=3` returned couplings ~50x the correct ones). Every
  entry point here checks the cut and raises rather than returning that.
* **The fit is linear**, so it is solved as a linear least-squares problem
  with a rank check, not with a nonlinear optimizer from a random start.
  See `fit_matrix`.
* **The eigenstates must be orthonormal.** ED's are to machine precision;
  DMRG's overlap-penalty excited states are not, so the basis is
  Lowdin-orthonormalized when it needs to be. See `orthonormalize`.

The model space. Without `projector=`, the operators are fitted inside the
span of the eigenstates themselves. That is an effective Hamiltonian only
when the operators act in that same space. When they act in a smaller
model space (the spin operators of a Hubbard chain act on the singly
occupied states), pass its projector Q, and the fit is the des Cloizeaux
effective Hamiltonian: the eigenstates are projected, Q|psi_n>, Lowdin
orthonormalized into |n~>, and H_eff = sum_n E_n |n~><n~| is fitted with
the operators represented on the |n~>. This H_eff has exactly the
eigenvalues E_n, so it reproduces the low-energy spectrum. Without the
projector, the Hubbard dimer fit gives J = (E_T-E_S)/(1/4+3w/4), with w
the singly occupied weight of the singlet, 40% above the splitting at U=t;
with it, J = E_T-E_S at every U. See `single_occupancy_projector`.
"""
import numpy as np


# Relative tolerance for calling two consecutive eigenvalues degenerate,
# i.e. for deciding that a manifold cut falls inside a multiplet, in units
# of the manifold's own energy spread.
DEGENERACY_TOL = 1e-6

# Accuracy of the levels of each solver over the energy scale of H
# (groundstate.energy_scale): two levels closer than this are one, and
# couplings below it are not resolved (keep_couplings).
LEVEL_ACCURACY = {"ED": 1e-12, "DMRG": 1e-7}

# Above this deviation from the identity, the eigenstate Gram matrix is
# considered non-orthonormal and the basis is Lowdin-orthonormalized.
ORTHONORMALITY_TOL = 1e-10


def single_occupancy_projector(self):
    """The projector on the states with exactly one electron on every
    orbital, as a list of the commuting local projectors
    Nup_i + Ndn_i - 2 Nup_i Ndn_i, one per orbital (their product is the
    projector). This is the model space of the spin operators of a
    Hubbard chain at half filling, to be passed as `projector=`."""
    return [self.Nup[i] + self.Ndn[i] - 2*self.Nup[i]*self.Ndn[i]
            for i in range(len(self.Nup))]


def project_manifold(ws, projector):
    """Project the orthonormal eigenstates `ws` onto the model space and
    Lowdin-orthonormalize them (des Cloizeaux). `projector` is a
    MultiOperator, or a list of commuting MultiOperators applied in turn.
    The symmetric Lowdin step keeps |n~> tied to |psi_n>, so that
    H_eff = sum_n E_n |n~><n~| is the matrix <psi_n|H|psi_m> in the |n~>
    basis."""
    if projector is None: return list(ws)
    factors = list(projector) if isinstance(projector, (list, tuple)) \
        else [projector]
    out = []
    for w in ws:
        for q in factors: w = q*w
        out.append(w)
    return orthonormalize(out, what="model space")


def level_accuracy(self, mode, e0):
    """The energy below which the levels of this chain are not told apart
    on the solver that answers mode (LEVEL_ACCURACY), and that of an exact
    solve, their rounding. e0 is the lowest level, whose rounding counts
    when a constant in H makes it large."""
    from .groundstate import energy_scale
    scale = max(energy_scale(self, e0), abs(e0))
    return (LEVEL_ACCURACY[self.get_mode(mode=mode)]*scale,
            LEVEL_ACCURACY["ED"]*scale)


def get_manifold(self, n, mode="DMRG", degeneracy_tol=DEGENERACY_TOL):
    """Return the `n` lowest eigenstates as an orthonormal basis
    `(es, ws)`, refusing to return one that cuts a degenerate multiplet.

    One extra state is computed so the gap *across* the cut can be seen.
    If `es[n] - es[n-1]` is negligible against the manifold's own energy
    spread, or within the accuracy of the levels, the retained states are
    not a symmetry-invariant subspace and any effective Hamiltonian fitted
    on them is meaningless -- so this raises ValueError, naming the nearest
    values of `n` that do cut cleanly, rather than returning numbers that
    cannot be trusted.
    """
    if n < 1: raise ValueError("get_manifold: n must be at least 1")
    try:
        es, ws = self.get_excited_states(n=n+1, mode=mode)
    except Exception: # cannot reach n+1 states (e.g. n+1 > Hilbert dim)
        import warnings
        warnings.warn("effectivehamiltonian: could not compute state n+1="
                      + str(n+1) + ", so the manifold at n=" + str(n)
                      + " could not be checked for a degeneracy cut -- the "
                      "returned couplings are only meaningful if that cut "
                      "happens to be clean")
        es, ws = self.get_excited_states(n=n, mode=mode)
        return np.array(es).real, list(ws)[:n]
    es = np.array(es).real
    ws = list(ws)
    if len(es) > n: # the extra state is available: check the cut
        # both in the units of H, so that a small H is judged as a large one
        same = max(degeneracy_tol*abs(es[n-1]-es[0]),
                   level_accuracy(self, mode, es[0])[0])
        gap = es[n]-es[n-1]
        if gap <= same:
            safe = [k for k in range(1, len(es)) if es[k]-es[k-1] > same]
            raise ValueError(
                "effectivehamiltonian: n=%d cuts a degenerate multiplet "
                "(E[%d]=%.12g and E[%d]=%.12g differ by %.3g). The retained "
                "states are then not a symmetry-invariant subspace, and the "
                "fitted couplings would be meaningless. Values of n that do "
                "cut cleanly here: %s"
                % (n, n-1, es[n-1], n, es[n], gap,
                   safe if safe else "none among the states computed"))
    return es[:n], orthonormalize(ws[:n])


def orthonormalize(ws, tol=ORTHONORMALITY_TOL, what=None):
    """Return an orthonormal basis spanning the same space as `ws`.

    `get_representation` assumes <psi_i|psi_j> = delta_ij. ED satisfies
    that to machine precision, but DMRG's excited states come from the
    overlap-penalty method and are only approximately orthogonal (~1e-9 on
    a small chain, and worse as system size or bond dimension grow), so
    the Gram matrix is checked and, when it needs to be, the basis is
    Lowdin-orthonormalized (S^-1/2, the orthonormal basis closest to the
    original one).

    The returned objects are linear combinations of the inputs, which
    every backend's MPS supports through __add__/__mul__.
    """
    ne = len(ws)
    S = np.zeros((ne, ne), dtype=np.complex128)
    for i in range(ne):
        for j in range(ne):
            S[i, j] = ws[i].overlap(ws[j])
    if np.max(np.abs(S-np.identity(ne))) < tol:
        return list(ws) # already orthonormal, nothing to do
    evals, evecs = np.linalg.eigh(S)
    if np.min(evals) <= 1e-10*max(np.max(evals), 0.0):
        msg = ("effectivehamiltonian: the eigenstates are linearly "
               "dependent (Gram matrix eigenvalues from %.3g to %.3g) and "
               "cannot span a manifold" % (np.min(evals), np.max(evals)))
        if what is not None:
            msg += ("; after projection on the " + what + ", so either n "
                    "exceeds the dimension of the model space or the "
                    "projector annihilates some of the states")
        raise ValueError(msg)
    sinvhalf = evecs@np.diag(1.0/np.sqrt(evals))@evecs.conj().T
    # built term by term starting from the first one, rather than with
    # sum(): the ED backend's State has no __radd__, so summing from the
    # implicit integer 0 raises TypeError
    out = []
    for i in range(ne):
        w = sinvhalf[0, i]*ws[0]
        for j in range(1, ne): w = w + sinvhalf[j, i]*ws[j]
        out.append(w)
    return out


def get_effective_hamiltonian_coefficients(self, mode="DMRG", n=4,
        tol=1e-4, operators=None, projector=None):
    """Fit the projected Hamiltonian with a caller-supplied list of
    operators, and return one coefficient per operator (in the same
    order), zero where the fit put no weight.

    `tol` is the magnitude, relative to the largest coefficient, below
    which a fitted coefficient is reported as exactly zero. `projector` is
    the model space (see the module docstring); None fits inside the span
    of the eigenstates.
    """
    if operators is None:
        raise ValueError("get_effective_hamiltonian_coefficients requires an "
                         "explicit list of operators to fit the projected "
                         "Hamiltonian with (operators=...)")
    es, ws = get_manifold(self, n, mode=mode)
    vs = project_manifold(ws, projector) # model-space basis |n~>
    ops = {i: operators[i] for i in range(len(operators))}
    opm = {key: get_representation(vs, ops[key]) for key in ops}
    # H on the eigenstates themselves: sum_n E_n |n~><n~| in the |n~> basis
    h = get_representation(ws, self.hamiltonian)
    opm["Id"] = np.identity(len(es)) # the overall energy offset
    coef = keep_couplings(fit_matrix(h, opm, cutoff=0.0), tol,
                          *level_accuracy(self, mode, es[0]))
    # one entry per requested operator: a coefficient that fell below the
    # cutoff must come back as 0.0, not shorten the list and silently
    # misalign it against `operators`
    return [coef.get(i, 0.0) for i in range(len(operators))]


def get_effective_hamiltonian_couplings(self, mode="DMRG", n=4,
        method="single", tol=1e-4, operators=None, projector=None):
    """Fit the projected Hamiltonian with the *pairwise products* of a set
    of single-site operators, and return a dict keyed by the pair.

    `operators`: dict of {name: MultiOperator} to build the products from;
    defaults to every Sx/Sy/Sz of the chain (`get_projection_operators`).

    `method` picks which operator the products actually mean, and the two
    are genuinely different operators rather than one being an
    optimization of the other:

    * `"single"` builds `P A P B P` -- the product of the two *projected*
      operators. Cheap (one projection per operator, then matrix
      products), and equal to the below only when the manifold happens to
      be closed under `A`.
    * `"full"` builds `P (A B) P` -- the projection of the product, the
      operator the notation suggests, as the overlaps of `A^dag |n~>` with
      `B |n~>`: one application of each operator, and one overlap per pair
      of operators and of states. In a conserved sector `A` alone may leave
      it, so there each product is applied as one operator.

    Note that a product of two Hermitian matrices is not itself Hermitian,
    so with either method the fit basis is not Hermitian even though the
    target is; the anti-Hermitian parts have to cancel among themselves.

    `tol` is the magnitude, relative to the largest coupling, below which a
    fitted coupling is dropped.
    `projector` is the model space (see the module docstring); None fits
    inside the span of the eigenstates.

    Products that are (nearly) one matrix on the manifold enter the fit
    once, and one parallel to the identity counts as the energy offset and
    is not returned. A, B and B, A name one coupling; if any other product shares the
    matrix of one with a nonzero coupling, the data do not say which of
    them carries it, and ValueError names them.

    A product left out, nearly parallel to the identity for example, can
    still carry a part of H that the others do not. The call then warns,
    with the share of H on the manifold that the couplings miss
    (LOST_SHARE).
    """
    es, ws = get_manifold(self, n, mode=mode)
    vs = project_manifold(ws, projector) # model-space basis |n~>
    op = get_projection_operators(self) if operators is None else operators
    opm = dict()
    if method == "single":
        for key in op: opm[key] = get_representation(vs, op[key])
    elif method != "full":
        raise ValueError("get_effective_hamiltonian_couplings: method must be "
                         "'single' or 'full', got "+repr(method))
    applied = method == "full" and not self.conserved_sector
    if applied: left, right = applied_operators(vs, op)
    ops = {"Id": np.identity(len(es))}
    same = dict() # the products left out, by the one kept in their place
    every = [ops["Id"]] # all of them, for the share of H they reach
    for key1 in op: # use just the quadratic operators
        for key2 in op:
            if method == "single":
                m = opm[key1]@opm[key2]
            elif applied: # <n~|A B|m~> = <A^dag n~|B m~>
                m = np.array([[a.overlap(b) for b in right[key2]]
                              for a in left[key1]], dtype=np.complex128)
            else:
                m = get_representation(vs, op[key1]*op[key2])
            if np.sum(np.abs(m)) < 1e-7: continue # zero on the manifold
            every.append(m)
            kept = parallel_matrix(m, ops)
            if kept is None: ops[(key1, key2)] = m
            elif kept != "Id" and {key1, key2} != set(kept):
                same.setdefault(kept, []).append((key1, key2))
    h = get_representation(ws, self.hamiltonian)
    coef = keep_couplings(fit_matrix(h, ops, cutoff=0.0), tol,
                          *level_accuracy(self, mode, es[0]))
    unclear = [[key]+same[key] for key in coef if key in same]
    if unclear:
        raise ValueError(
            "effectivehamiltonian: the couplings are not determined, since "
            "these products are the same matrix on this manifold, or nearly, "
            "and share one coupling: %s. Pass operators= with fewer operators, fit one "
            "product of each group with get_heff(operators=...), or take a "
            "larger manifold (bigger n)."
            % "; ".join(", ".join("*".join(map(str, k)) for k in group)
                        for group in unclear))
    warn_lost_share(h, list(ops.values()), every,
                    level_accuracy(self, mode, es[0])[0])
    return coef


# share of the traceless part of H on the manifold that the couplings may
# miss, next to a fit with every product, before
# get_effective_hamiltonian_couplings warns
LOST_SHARE = 0.1


def warn_lost_share(h, kept, every, accuracy):
    """Warn when the products left out of a fit (every is all of them) carry a part of h that the
    ones kept do not reach."""
    def vector(m): # without its energy offset
        return matrix2vector(m - np.trace(m)/len(m)*np.identity(len(m)))
    y = vector(np.asarray(h))

    def residual(ms): # with every product at one size, a small one counts
        vs = [vector(np.asarray(m)) for m in ms]
        vs = [v/np.linalg.norm(v) for v, m in zip(vs, ms)
              if np.linalg.norm(v) > 1e-9*np.linalg.norm(m)]
        if not vs: return np.linalg.norm(y)
        D = np.array(vs).T
        return np.linalg.norm(y - D@np.linalg.lstsq(D, y, rcond=1e-6)[0])
    size = np.linalg.norm(y)
    if size <= len(h)*accuracy: return
    lost = (residual(kept) - residual(every))/size
    if lost > LOST_SHARE:
        import warnings
        warnings.warn("effectivehamiltonian: these couplings miss %.0f%% of "
                      "the Hamiltonian on this manifold, which products "
                      "nearly parallel to the identity or to another one "
                      "carry. Fit them with get_heff(operators=...), or take "
                      "a larger manifold (bigger n)" % (100*lost),
                      RuntimeWarning, stacklevel=3)


def applied_operators(vs, op):
    """({key: A^dag |v> of every v}, {key: A |v> of every v}) for the dict
    op of operators A; one list serves both for an A proven Hermitian"""
    from .multioperator import MultiOperator
    left, right = dict(), dict()
    for key in op:
        a = op[key]
        right[key] = [a*v for v in vs]
        if type(a) == MultiOperator and a.is_hermitian():
            left[key] = right[key]
        else:
            ad = a.get_dagger()
            left[key] = [ad*v for v in vs]
    return left, right


def keep_couplings(coef, tol, accuracy, rounding):
    """The couplings of a fit above tol times the largest one, without the
    energy offset "Id". When all of them are below rounding, that of an
    exact solve, they are zero and none is returned. When they are below
    accuracy, that of the levels they were fitted to (level_accuracy), they
    are returned with a warning: a large term of H, for instance a penalty
    on the charge, makes this accuracy a pessimistic one."""
    coef = {key: c for key, c in coef.items() if key != "Id"}
    big = max([np.abs(c) for c in coef.values()]+[0.0])
    if big <= rounding: return dict()
    if big <= accuracy:
        import warnings
        warnings.warn("effectivehamiltonian: the largest coupling, %.3g, is "
                      "below the accuracy %.3g expected of these levels, so "
                      "the couplings may be numerical noise; check them with "
                      "mode=\"ED\" or with a larger nsweeps and maxm"
                      % (big, accuracy), RuntimeWarning, stacklevel=4)
    return {key: c for key, c in coef.items() if np.abs(c) > tol*big}


def get_effective_hamiltonian(self, tol=1e-3, **kwargs):
    """Compute the effective Hamiltonian and return its latex form, without
    the couplings below tol times the largest one"""
    coef = get_effective_hamiltonian_couplings(self, tol=min(tol, 1e-4),
                                               **kwargs)
    return dict2latex(coef, tol=tol) # return the latex form


def dict2latex(d, tol=1e-3):
    """Transform the dictionary of couplings into a latex display block,
    with every coupling normalized by the largest one."""
    if len(d) < 1: return r"H = 0" + "\n"
    cs = [d[key] for key in d] # coefficients
    cmax = np.max(np.abs(cs)) # maximum value
    if cmax <= 0.0: return r"H = 0" + "\n" # nothing to normalize by
    # three decimals, and at least three digits in small units
    cmax = np.round(cmax, max(3, 2-int(np.floor(np.log10(cmax)))))
    terms = [] # the surviving terms, with their own signs
    for key in d: # loop
        c = np.round(d[key]/cmax, 3) # round the number
        if np.abs(c) < tol: continue
        names = key if isinstance(key, tuple) else (str(key),)
        terms.append((c, "  ".join(names)))
    if len(terms) < 1: return r"H = 0" + "\n"
    # the sign becomes the separator, so a negative coupling reads
    # "- 0.587 ..." rather than "+ -0.587 ...", and the last term no
    # longer trails a dangling "+"; the prefactor lives inside the math
    # block rather than in front of it
    body = ("-  " if terms[0][0] < 0 else "") + str(abs(terms[0][0])) \
        + "  " + terms[0][1]
    for c, name in terms[1:]:
        body += "\n" + ("-" if c < 0 else "+") + "  " + str(abs(c)) \
            + "  " + name
    return r"\[" + "\n" + "H = " + str(cmax) + r" \left(" + "\n" \
        + body + "\n" + r"\right)" + "\n" + r"\]" + "\n"


def get_projection_operators(self):
    """The single-site spin operators of every site of the chain, keyed by
    a latex-ish name.

    The site count comes from the length of the chain's own Sx list, not
    from self.ns: for Spinful_Fermionic_Chain those differ (self.ns counts
    the two interleaved spinless sites per orbital, while Sx has one entry
    per orbital), and hardcoding self.ns//2 -- as this used to -- silently
    covered only the first half of the sites of every *other* class,
    including Spin_Chain.
    """
    op = dict() # dictionary
    for i in range(len(self.Sx)):
        op["S^x_"+str(i+1)] = self.Sx[i]
        op["S^y_"+str(i+1)] = self.Sy[i]
        op["S^z_"+str(i+1)] = self.Sz[i]
    return op # return operators


def get_representation(ws, op):
    """Return the representation of a certain operator"""
    ne = len(ws)
    h = np.zeros((ne, ne), dtype=np.complex128)
    for j in range(ne):
        w = op*ws[j] # one application per state
        for i in range(ne):
            h[i, j] = ws[i].overlap(w)
    return h # return matrix


def parallel_matrix(m, ops):
    """The key of the first matrix of ops that is nearly parallel to m
    (nonzero), or None.

    A cheap pre-filter only, which keeps the fit's design matrix small. It
    is *not* what makes the fit well posed -- pairwise near-orthogonality
    does not imply linear independence -- that is fit_matrix's own rank
    check -- and the caller has to judge the products it leaves out.
    """
    v = matrix2vector(m)
    for key in ops: # loop over the other matrices
        o = ops[key] # get the matrix
        vo = matrix2vector(o) # convert to vector
        proj = v.dot(vo)/(np.sqrt(v.dot(v))*np.sqrt(vo.dot(vo)))
        if np.abs(proj) > 0.98: return key
    return None


def matrix2vector(m):
    """Flatten a complex matrix into a real vector, stacking real and
    imaginary parts. The dot product of two such vectors is the real
    Frobenius inner product Re Tr(A^dag B)."""
    n = m.shape[0] # get the dimension
    v = np.zeros(2*n**2) # to a vector
    v[0:n**2] = m.reshape(n**2).real
    v[n**2:2*n**2] = m.reshape(n**2).imag
    return v


# Relative size below which a singular value of the candidate matrices counts
# as zero. DMRG states are not exact, so a dependent set shows 1e-12 to 1e-10
# there and not machine precision (2026-12-28).
RANK_TOL = 1e-6


def fit_matrix(h, d, cutoff=1e-4):
    """Fit a matrix with a dictionary of matrices: find real x minimizing
    ||h - sum_i x_i d_i||, and return {key: x_i} for the coefficients
    above `cutoff`.

    This is an ordinary linear least-squares problem, and is solved as
    one. It used to be handed to scipy.optimize.minimize from an unseeded
    np.random.random start, which cost about eight digits of accuracy
    (measured residual 3.5e-6 against lstsq's 1.4e-14 on the same system)
    and made the result irreproducible: two successive calls differed by
    ~2.6e-5, enough for a coupling near `cutoff` to be returned by one
    call and dropped by the next, changing the key set of the result.

    Raises ValueError if the candidate matrices are linearly dependent on
    this manifold. That case has no unique answer -- the coefficients can
    be shifted by anything in the null space without changing the fit --
    so returning one arbitrary representative would be reporting a
    specific set of couplings that the data does not actually determine.
    """
    keys = list(d) # fix an order; dicts preserve insertion order
    D = np.array([matrix2vector(d[key]) for key in keys]).T
    y = matrix2vector(h)
    x, _, rank, sv = np.linalg.lstsq(D, y, rcond=RANK_TOL)
    if rank < len(keys):
        raise ValueError(
            "effectivehamiltonian: the %d candidate operators are linearly "
            "dependent on this manifold (rank %d, so %d null directions), so "
            "no unique set of couplings exists -- the fit could be shifted by "
            "any null-space vector without changing its residual. Use fewer "
            "or more independent operators, or a larger manifold (bigger n)."
            % (len(keys), rank, len(keys)-rank))
    out = dict()
    for i, key in enumerate(keys): # loop over the operators
        if np.abs(x[i]) > cutoff:
            out[key] = x[i]
    return out # return the coefficients
