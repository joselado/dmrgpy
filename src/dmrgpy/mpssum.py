"""A sum of states kept as a list: the uncontracted MPS.

MPSSum is sum_a c_a |b_a> with the states b_a and the coefficients c_a
kept apart. Nothing is contracted into one MPS, so nothing is truncated
to maxm: an overlap or a matrix element is a sum over pairs of states,

    <x|O|y> = sum_ab conj(x_a) y_b <b_a|O|b_b>,

with the pair elements <b_a|O|b_b> computed once and kept on the basis.
Several sums on one basis with different coefficient vectors share them,
which is what makes many matrix elements cheap: the eigenvectors of H in
a basis of N states are N coefficient vectors over one basis, and every
matrix element between them is a product of small matrices. contract()
gives the one MPS when it is needed, through the session's weighted sum.

The states are those of the chain: MPS of itensor_version 2, 3 and
"python", julia_live MPS, and ED vectors. A basis holds states of one
kind.

Exact against truncation, not against cancellation. Each pair element
carries a rounding error of about ROUNDOFF times the norms of its two
states (times the scale of the operator), so a quantity that is linear in
a sum whose coefficients cancel, x = (b - a)/eps with b = a + eps c, loses
the digits once, as the exact direct sum does, while a quadratic one, the
norm <x|x> or an expectation value <x|O|x>, loses them twice: an error of
about 1e-16/eps^2 relative, against 1e-16/eps for the exact sum. Each
quadratic quantity therefore comes with an estimate of that error,

    error = ROUNDOFF w sum_a |c_a|^2 ||b_a||^2,

the standard deviation of the sum of independent rounding errors of the
pair elements, w the largest |<b_a|O|b_b>|/(||b_a|| ||b_b||) (1 for the
overlap). When error/(w <x|x>) is above `tol` the method switches to the
contracted exact sum (contract(method="exact"), which loses the digits
once) and warns naming the switch, on the backends that have one ("python"
and v3 outside a conserved sector, and ED, whose sum is exact); elsewhere
it returns the pair value and warns with the estimate. info=True also
returns the estimate in a dict. A bilinear quantity between two different
sums, or between a sum and a state, loses its digits once either way, and
only reports the estimate.

The contraction for the fallback is truncated once to the chain's maxm
and cutoff, as every exact sum of the sessions is: it trades the
cancellation for the truncation error of one SVD sweep.
"""
import warnings

import numpy as np

# The rounding error of one pair element <b_a|O|b_b>, in units of
# ||b_a|| ||b_b|| times the scale of the operator. One overlap of two
# random MPS of 8 to 12 sites at bond 2 to 16 was off its dense value by
# 0.05 to 0.22 eps in median and at most 0.57 eps (d22, v3 and "python"),
# but the norm of the cancelling sum of floor.py, x = (b - a)/eps with
# b = a + eps c, was off by 0.86 to 1.08 times eps sum_a |c_a|^2 ||b_a||^2
# in median and by at most 4.06 times it over 30 seeds and eps = 1e-2,
# 1e-4, 1e-6: the near-parallel pairs of a cancellation round worse than
# random ones. With 8 eps the estimate is twice that worst case.
ROUNDOFF = 8.*np.finfo(float).eps
# The default tolerance of a quadratic quantity (norm, expectation value):
# above it the estimate of the relative error of the pair route makes the
# method switch to the contracted exact sum. 1e-8 is the floor of the
# default (density-matrix) sum of "python" relative to its inputs.
TOL = 1e-8


def _kind(wf):
    """"ED", "julia" or "session" (an MPS of v2, v3 or "python")"""
    from .edtk.edchain import State
    if isinstance(wf, State):
        return "ED"
    if hasattr(wf, "jlmps"):
        return "julia"
    if getattr(wf, "cpp_handle", None) is not None:
        return "session"
    raise TypeError("MPSSum: a state of the chain is needed (an MPS or an "
                    "ED State), got %s" % type(wf).__name__)


def _isnumber(x):
    return isinstance(x, (int, float, complex, np.number)) \
        and not isinstance(x, bool)


def _operator_key(op):
    """A hashable key of an operator for the caches of a basis"""
    from .multioperator import MultiOperator
    if isinstance(op, MultiOperator):
        terms = op.to_terms()
        return ("MO", tuple((complex(c), tuple((str(n), int(i))
                                                for n, i in fs))
                            for c, fs in terms))
    return ("object", id(op))


def site_traces(Aa, Ab):
    """G[k][s, t] = <a| with the site-k legs open |b> (s the bra leg, t the
    ket leg) for every site k, from the site arrays of the two MPS: one
    left and one right sweep of the overlap, so that <a|O_k|b> =
    sum_st O[s, t] G[k][s, t] for every one-site operator at once."""
    L = len(Aa)
    left = [None]*(L + 1)
    left[0] = np.ones((1, 1))
    for l in range(L):
        X = np.tensordot(left[l], Ab[l], axes=(1, 0)) # (x, t, y')
        left[l + 1] = np.tensordot(Aa[l].conj(), X, axes=([0, 1], [0, 1]))
    right = np.ones((1, 1))
    G = [None]*L
    for l in range(L - 1, -1, -1):
        X = np.tensordot(Ab[l], right, axes=(2, 1)) # (y, t, x')
        Y = np.tensordot(left[l], X, axes=(1, 0)) # (x, t, x')
        G[l] = np.tensordot(Aa[l].conj(), Y, axes=([0, 2], [0, 2]))
        right = np.tensordot(Aa[l].conj(), X, axes=([1, 2], [1, 2]))
    return G


def local_operator(chain, op):
    """(site, matrix) of an operator whose terms all act on one MPS site k:
    the d x d matrix (bra, ket) o with op = 1 x ... x o x ... x 1, read off
    its MPO as the partial trace over every other site, divided by their
    dimensions (one site at a time), which holds for any bond dimension of
    the MPO. None for an operator on several sites (a spinful fermion's S
    spans the two spin-orbital sites) or on a backend that does not export
    MPO arrays."""
    if chain.itensor_version not in (3, "python"):
        return None
    try:
        terms = op.to_terms()
    except Exception:
        return None
    sites = {f[1] for _, fs in terms for f in fs}
    if len(sites) != 1:
        return None
    k = sites.pop() - 1 # to_terms counts from 1
    s = chain._session
    M = s.build_operator(terms)
    if chain.itensor_version == "python":
        from .pyitensor import task
        Ws = task.mpo_arrays(M)
    else:
        Ws = s.mpo_site_arrays(M)
    Ws = [np.asarray(W) for W in Ws]
    left = np.ones(1)
    for W in Ws[:k]:
        left = left @ (np.einsum("aiib->ab", W)/W.shape[1])
    right = np.ones(1)
    for W in Ws[:k:-1]:
        right = (np.einsum("aiib->ab", W)/W.shape[1]) @ right
    return k, np.einsum("a,aijb,b->ij", left, Ws[k], right)


class PairTraces():
    """site_traces for every pair a <= b of a list of MPS, and the matrices
    of one-site operators from them: one sweep per pair instead of one per
    pair and operator (the n sites of a Korringa kernel take 3n/2
    operators)."""
    def __init__(self, chain, ws):
        s = chain._session
        arrs = [[np.asarray(x) for x in s.mps_site_arrays(w.cpp_handle)]
                for w in ws]
        n = len(arrs)
        self.n = n
        self.G = {}
        for a in range(n):
            for b in range(a, n):
                self.G[a, b] = site_traces(arrs[a], arrs[b])

    def matrix(self, site, O):
        M = np.zeros((self.n, self.n), dtype=complex)
        for (a, b), G in self.G.items():
            M[a, b] = np.sum(O*G[site])
            if a != b:
                M[b, a] = np.sum(O*G[site].T.conj())
        return M

    def gram(self):
        S = np.zeros((self.n, self.n), dtype=complex)
        for (a, b), G in self.G.items():
            S[a, b] = np.trace(G[0])
            S[b, a] = np.conj(S[a, b])
        return S


class MPSBasis():
    """A list of states of one chain and the pair elements computed between
    them: the Gram matrix and the matrix of every operator asked for, each
    filled only where a sum needed it. Every MPSSum on the basis shares
    them."""
    def __init__(self, chain, states):
        states = list(states)
        if not states:
            raise ValueError("MPSBasis: at least one state is needed")
        kinds = {_kind(w) for w in states}
        if len(kinds) != 1:
            raise TypeError("MPSBasis: the states must be of one kind (all "
                            "MPS or all ED vectors), got %s" % sorted(kinds))
        self.kind = kinds.pop()
        self.chain = chain
        # a "python" MPS is mutable (TDVP sets its tensors in place), so the
        # basis keeps its own copies of the handles; the C++ handles are
        # never mutated, and copy() there is a shallow copy
        from .mps import MPS
        self.states = [w.copy() if isinstance(w, MPS) else w for w in states]
        self._empty(len(self.states))

    def _empty(self, n):
        self.n = n
        self._gram = np.zeros((n, n), dtype=complex)
        self._gmask = np.zeros((n, n), dtype=bool)
        self._ops = {}
        self._traces = None
        self._vectors = None

    def sum(self, coefs, tol=None):
        """The MPSSum with the coefficients coefs on this basis"""
        return MPSSum(self, coefs, tol=tol)

    # ---------------------------------------------------- pair elements

    def _traces_ok(self):
        """Whether one-site operators are read off pair traces: MPS of v3
        or "python" outside a conserved sector"""
        c = self.chain
        return (self.kind == "session"
                and c.itensor_version in (3, "python")
                and not getattr(c, "conserved_sector", None))

    def pair_traces(self):
        """The site traces of every pair (PairTraces), computed once; v3 and
        "python" only. Once they exist, the Gram matrix and the matrix of a
        one-site operator are read off them."""
        if self._traces is None:
            if self.kind != "session" or \
                    self.chain.itensor_version not in (3, "python"):
                raise NotImplementedError(
                    "pair traces need MPS of itensor_version=3 or \"python\"")
            self._traces = PairTraces(self.chain, self.states)
            self._gram = self._traces.gram()
            self._gmask[:] = True
        return self._traces

    def _ed_vectors(self):
        if self._vectors is None:
            self._vectors = np.column_stack([np.asarray(w.v)
                                             for w in self.states])
        return self._vectors

    def _pair_overlap(self):
        c = self.chain
        if self.kind == "session":
            s = c._session
            return lambda x, y: s.overlap(x.cpp_handle, y.cpp_handle)
        return lambda x, y: c.overlap(x, y)

    def gram(self, idx=None):
        """S[a, b] = <b_a|b_b> on the rows and columns idx (all by
        default), computing the entries not known yet"""
        idx = np.arange(self.n) if idx is None else np.asarray(idx)
        sub = np.ix_(idx, idx)
        if not np.all(self._gmask[sub]):
            if self.kind == "ED":
                V = self._ed_vectors()
                self._gram = V.conj().T @ V
                self._gmask[:] = True
            else:
                ov = self._pair_overlap()
                for i, a in enumerate(idx):
                    for b in idx[i:]:
                        lo, hi = min(a, b), max(a, b)
                        if self._gmask[lo, hi]:
                            continue
                        x = complex(ov(self.states[lo], self.states[hi]))
                        self._gram[lo, hi] = x
                        self._gram[hi, lo] = np.conj(x)
                        self._gmask[lo, hi] = self._gmask[hi, lo] = True
        return self._gram[sub]

    def norms(self, idx=None):
        """||b_a|| for the states idx (all by default), from the diagonal
        of the Gram matrix only"""
        idx = np.arange(self.n) if idx is None else np.asarray(idx)
        if self.kind == "ED":
            self.gram()
        else:
            ov = self._pair_overlap()
            for a in idx:
                if not self._gmask[a, a]:
                    self._gram[a, a] = complex(ov(self.states[a],
                                                  self.states[a]))
                    self._gmask[a, a] = True
        return np.sqrt(np.abs(np.real(self._gram[idx, idx])))

    def matrix(self, op, idx=None, hermitian=None):
        """M[a, b] = <b_a|op|b_b> on the rows and columns idx (all by
        default), computing the entries not known yet. A one-site operator
        on v3 and "python" is read off the pair traces (all pairs at once);
        anything else is one matrix element per pair, with the MPO built
        once. hermitian=True computes the upper triangle only (None: True
        when op is a MultiOperator whose Hermiticity the canonical form
        proves)."""
        from .multioperator import MultiOperator
        idx = np.arange(self.n) if idx is None else np.asarray(idx)
        sub = np.ix_(idx, idx)
        key = _operator_key(op)
        entry = self._ops.get(key)
        if entry is None:
            # the operator is kept with its matrix, so that the id() of an
            # operator object stays its own while it is a key
            entry = [op, np.zeros((self.n, self.n), dtype=complex),
                     np.zeros((self.n, self.n), dtype=bool)]
            self._ops[key] = entry
        _, M, mask = entry
        if np.all(mask[sub]):
            return M[sub]
        if self.kind == "ED":
            V = self._ed_vectors()
            A = self.states[0].MBO.MO2matrix(op)
            M[:] = V.conj().T @ (A @ V)
            mask[:] = True
            return M[sub]
        if isinstance(op, MultiOperator) and (self._traces is not None
                                              or self._traces_ok()):
            loc = local_operator(self.chain, op)
            if loc is not None:
                M[:] = self.pair_traces().matrix(*loc)
                mask[:] = True
                return M[sub]
        if hermitian is None:
            hermitian = isinstance(op, MultiOperator) and \
                bool(op.is_hermitian())
        amb = _pair_element(self.chain, self.kind, op)
        for i, a in enumerate(idx):
            for b in (idx[i:] if hermitian else idx):
                if mask[a, b]:
                    continue
                x = complex(amb(self.states[a], self.states[b]))
                M[a, b] = x
                mask[a, b] = True
                if hermitian:
                    M[b, a] = np.conj(x)
                    mask[b, a] = True
        return M[sub]

    def cross(self, other, op=None, idx=None, jdx=None):
        """X[a, b] = <b_a|op|o_b> between the states idx of this basis and
        the states jdx of another one (the overlap for op None), computed
        on the spot and not kept"""
        idx = np.arange(self.n) if idx is None else np.asarray(idx)
        jdx = np.arange(other.n) if jdx is None else np.asarray(jdx)
        if other.kind != self.kind:
            raise TypeError("MPSSum: states of different kinds (%s and %s)"
                            % (self.kind, other.kind))
        if other.chain is not self.chain:
            raise ValueError("MPSSum: the states belong to different chains")
        if self.kind == "ED":
            U = self._ed_vectors()[:, idx]
            V = other._ed_vectors()[:, jdx]
            if op is not None:
                V = self.states[0].MBO.MO2matrix(op) @ V
            return U.conj().T @ V
        f = self._pair_overlap() if op is None else \
            _pair_element(self.chain, self.kind, op)
        X = np.zeros((len(idx), len(jdx)), dtype=complex)
        for i, a in enumerate(idx):
            for j, b in enumerate(jdx):
                X[i, j] = complex(f(self.states[a], other.states[b]))
        return X

    def scale(self, op, idx=None):
        """w = max |<b_a|op|b_b>|/(||b_a|| ||b_b||) over idx: the scale of
        the operator on the span (1 for None, the overlap)"""
        if op is None:
            return 1.
        idx = np.arange(self.n) if idx is None else np.asarray(idx)
        return _scale(self.matrix(op, idx), self.norms(idx),
                      self.norms(idx))

    # ------------------------------------------------------ combinations

    def union(self, other):
        """A basis with the states of self and then those of other, with
        the known pair elements of both copied into their blocks (the cross
        blocks are computed when a sum needs them)"""
        if other is self:
            return self
        if other.kind != self.kind:
            raise TypeError("MPSSum: cannot add sums of states of different "
                            "kinds (%s and %s)" % (self.kind, other.kind))
        if other.chain is not self.chain:
            raise ValueError("MPSSum: the two sums belong to different "
                             "chains")
        out = MPSBasis.__new__(MPSBasis)
        out.kind = self.kind
        out.chain = self.chain
        out.states = self.states + other.states
        n1 = self.n
        out._empty(self.n + other.n)
        for b, o in ((self, 0), (other, n1)):
            sl = slice(o, o + b.n)
            out._gram[sl, sl] = b._gram
            out._gmask[sl, sl] = b._gmask
        for key in set(self._ops) | set(other._ops):
            op = (self._ops.get(key) or other._ops.get(key))[0]
            M = np.zeros((out.n, out.n), dtype=complex)
            mask = np.zeros((out.n, out.n), dtype=bool)
            for b, o in ((self, 0), (other, n1)):
                if key in b._ops:
                    sl = slice(o, o + b.n)
                    M[sl, sl] = b._ops[key][1]
                    mask[sl, sl] = b._ops[key][2]
            out._ops[key] = [op, M, mask]
        return out

    def has_exact_sum(self):
        """Whether contract(method="exact") exists for these states: ED
        (a sum of vectors), "python", and v3 outside a conserved sector"""
        if self.kind == "ED":
            return True
        c = self.chain
        return (self.kind == "session"
                and c.itensor_version in (3, "python")
                and not getattr(c, "conserved_sector", None))

    def contract(self, coefs, method=None):
        """sum_a coefs[a] |b_a> as one state of the chain, over the states
        with a coefficient that is not zero: the session's weighted sum at
        the chain's maxm and cutoff (method passed through: None for the
        default sum, "exact" for the direct sum truncated once); the sum of
        the vectors on ED; pairwise sums on v2 and julia_live, which have no
        exact sum."""
        coefs = np.asarray(coefs, dtype=complex).reshape(-1)
        idx = np.flatnonzero(coefs != 0.)
        if len(idx) == 0:
            idx = np.arange(1) # the zero state, as 0 times the first one
        states = [self.states[a] for a in idx]
        cs = [complex(z) for z in coefs[idx]]
        c = self.chain
        if self.kind == "ED":
            if method not in (None, "exact", "pairwise", "densitymatrix"):
                raise ValueError("contract: unknown method %r" % (method,))
            from .edtk.edchain import State
            v = self._ed_vectors()[:, idx] @ np.array(cs)
            return State(v, self.states[0].MBO)
        s = getattr(c, "_session", None)
        if self.kind == "session" and hasattr(s, "sum_mps_weighted"):
            from .mps import MPS
            if method == "exact" and getattr(c, "conserved_sector", None):
                from . import capabilities
                raise capabilities.REFUSAL(
                    "contract(method=\"exact\"): the exact sum is not "
                    "available in a conserved sector")
            s.set_sweep_params(c.maxm, c.nsweeps, c.cutoff, c.noise)
            hs = [w.cpp_handle for w in states]
            if method is None:
                h = s.sum_mps_weighted(hs, cs)
            else:
                h = s.sum_mps_weighted(hs, cs, method=method)
            return MPS(c, cpp_handle=h).copy()
        if method not in (None, "pairwise"):
            from . import capabilities
            raise capabilities.REFUSAL(
                "contract(method=%r): itensor_version=%r has no weighted "
                "sum of that kind; method=None sums the states pairwise"
                % (method, c.itensor_version))
        out = None
        for w, z in zip(states, cs):
            t = w*z
            out = t if out is None else c.summps(out, t)
        return out


def _pair_element(chain, kind, op):
    """<x|op|y> as a function of two states, with the operator built once"""
    from .multioperator import MultiOperator
    if kind == "julia":
        from .mpsalgebra import _julia_mpo
        from .mpsjulialive.juliasession import Main
        M = _julia_mpo(chain, op)
        return lambda x, y: Main.aMb(x.jlmps, M, y.jlmps)
    from .multioperatortk.staticoperator import StaticOperator
    if isinstance(op, MultiOperator) and kind == "session":
        op = StaticOperator(op, chain)
    if isinstance(op, StaticOperator):
        return op.aMb
    return lambda x, y: chain.aMb(x, op, y)


def _scale(M, n1, n2):
    """max |M[a, b]|/(n1[a] n2[b]) over the entries with both norms > 0"""
    nn = np.outer(n1, n2)
    ok = nn > 0.
    if not np.any(ok):
        return 0.
    return float(np.max(np.abs(M[ok])/nn[ok]))


# Above this many states with a coefficient, a quadratic quantity does not
# fall back to the exact sum: it holds (sum of bond dimensions) x d x (bond
# dimension) numbers per site (the rule of mpsalgebra: the ESR Krylov basis
# has hundreds of states), and the value is returned with a warning
EXACT_SUM_MAX = 16


class MPSSum():
    """sum_a c_a |b_a>, kept as the list of pairs (see the module
    docstring). Build one with chain.mps_sum(states, coefs), or with
    MPSBasis(chain, states).sum(coefs) to put several on one basis.

    tol: the relative tolerance of the quadratic quantities (norm,
    expectation values): above it the estimate of the error of the pair
    route makes the method switch to the contracted exact sum and warn
    (TOL by default)."""
    def __init__(self, basis, coefs, tol=None):
        coefs = np.asarray(coefs, dtype=complex).reshape(-1)
        if len(coefs) != basis.n:
            raise ValueError("MPSSum: %d coefficients for %d states"
                             % (len(coefs), basis.n))
        self.basis = basis
        self.coefs = coefs
        self.tol = TOL if tol is None else float(tol)
        if not self.tol > 0.:
            raise ValueError("MPSSum: tol must be positive, got %r" % (tol,))

    @property
    def chain(self):
        return self.basis.chain

    @property
    def states(self):
        return list(self.basis.states)

    def __len__(self):
        return self.basis.n

    def with_coefficients(self, coefs):
        """The sum with the coefficients coefs on the same basis, so that
        it shares every pair element computed so far"""
        return MPSSum(self.basis, coefs, tol=self.tol)

    def _support(self):
        return np.flatnonzero(self.coefs != 0.)

    # ---------------------------------------------------------- algebra

    def _as_sum(self, x):
        if isinstance(x, MPSSum):
            return x
        if isinstance(x, (int, float)) and not isinstance(x, bool) and x == 0:
            return None
        _kind(x)
        return MPSSum(MPSBasis(self.chain, [x]), [1.], tol=self.tol)

    def __add__(self, x):
        y = self._as_sum(x)
        if y is None:
            return self
        if y.basis is self.basis:
            return MPSSum(self.basis, self.coefs + y.coefs, tol=self.tol)
        b = self.basis.union(y.basis)
        return MPSSum(b, np.concatenate([self.coefs, y.coefs]), tol=self.tol)

    def __radd__(self, x):
        y = self._as_sum(x)
        if y is None:
            return self
        return y + self

    def __neg__(self):
        return MPSSum(self.basis, -self.coefs, tol=self.tol)

    def __sub__(self, x):
        y = self._as_sum(x)
        return self if y is None else self + (-y)

    def __rsub__(self, x):
        return (-self).__add__(x)

    def __mul__(self, z):
        if _isnumber(z):
            return MPSSum(self.basis, complex(z)*self.coefs, tol=self.tol)
        return NotImplemented

    def __rmul__(self, z):
        if _isnumber(z):
            return self*z
        return self.apply(z)

    def __truediv__(self, z):
        return self*(1./z)

    def apply(self, op):
        """op applied to every state of the sum, with the same
        coefficients: each application is the chain's own (truncated to
        maxm on DMRG, as op*psi is)"""
        from .multioperator import MultiOperator
        c = self.chain
        if isinstance(op, MultiOperator):
            new = [c.applyoperator(op, w) for w in self.basis.states]
        else:
            new = [op*w for w in self.basis.states]
        return MPSSum(MPSBasis(c, new), self.coefs, tol=self.tol)

    def contract(self, method=None):
        """The sum as one state of the chain, through the session's weighted
        sum (method passed through; see MPSBasis.contract)"""
        return self.basis.contract(self.coefs, method=method)

    # ----------------------------------------------- the pair quantities

    def _bilinear(self, other, op):
        """(<self|op|other>, its error estimate, the scale w of op) for an
        MPSSum other"""
        i, j = self._support(), other._support()
        x, y = self.coefs[i], other.coefs[j]
        if other.basis is self.basis:
            idx = np.union1d(i, j)
            M = self.basis.gram(idx) if op is None else \
                self.basis.matrix(op, idx)
            pos = {a: k for k, a in enumerate(idx)}
            M = M[np.ix_([pos[a] for a in i], [pos[b] for b in j])]
            w = self.basis.scale(op, idx)
            n1, n2 = self.basis.norms(i), self.basis.norms(j)
        else:
            M = self.basis.cross(other.basis, op, i, j)
            n1, n2 = self.basis.norms(i), other.basis.norms(j)
            w = 1. if op is None else _scale(M, n1, n2)
        val = np.vdot(x, M @ y)
        err = ROUNDOFF*w*np.sqrt(np.sum(np.abs(x)**2*n1**2)
                                 * np.sum(np.abs(y)**2*n2**2))
        return complex(val), float(err), float(w)

    def _quadratic(self, op, what, tol):
        """(<self|op|self>, <self|self>, info) with the fallback to the
        contracted exact sum above tol"""
        tol = self.tol if tol is None else float(tol)
        num, enum, w = self._bilinear(self, op)
        if op is None:
            den, eden = num, enum
        else:
            den, eden, _ = self._bilinear(self, None)
        # the error of <self|op|self> relative to w <self|self>, the scale
        # it is compared with, and that of <self|self> itself
        ref = w*abs(den)
        rel = enum/ref if ref > 0. else np.inf
        rel = max(rel, eden/abs(den) if abs(den) > 0. else np.inf)
        info = dict(error=enum, relative_error=rel, tol=tol,
                    fallback=None, terms=len(self._support()))
        if rel <= tol:
            return num, den, info
        if self.basis.has_exact_sum() and \
                len(self._support()) <= EXACT_SUM_MAX:
            warnings.warn(
                "MPSSum.%s: the pair overlaps of this sum lose about %.2g of "
                "the result to the cancellation of its coefficients "
                "(estimate), above tol=%.3g; switched to the contracted exact "
                "sum, contract(method=\"exact\"), truncated once to maxm"
                % (what, rel, tol), RuntimeWarning, stacklevel=3)
            c = self.chain
            x = self.contract(method="exact")
            den = complex(c.overlap(x, x))
            num = den if op is None else complex(c.aMb(x, op, x))
            info["fallback"] = "exact sum"
            return num, den, info
        why = ("itensor_version=%r has no exact sum to fall back on"
               % (self.chain.itensor_version,)) \
            if not self.basis.has_exact_sum() else \
            ("the sum has %d states, above EXACT_SUM_MAX=%d for the exact "
             "sum" % (len(self._support()), EXACT_SUM_MAX))
        warnings.warn(
            "MPSSum.%s: the pair overlaps of this sum lose about %.2g of the "
            "result to the cancellation of its coefficients (estimate), above "
            "tol=%.3g, and %s; the value is returned as it is"
            % (what, rel, tol, why), RuntimeWarning, stacklevel=3)
        return num, den, info

    def norm2(self, info=False, tol=None):
        """<self|self> (see the module docstring for the estimate and the
        fallback)"""
        num, _, inf = self._quadratic(None, "norm2", tol)
        val = float(np.real(num))
        return (val, inf) if info else val

    def norm(self, info=False, tol=None):
        """sqrt(<self|self>)"""
        num, _, inf = self._quadratic(None, "norm", tol)
        val = float(np.sqrt(max(np.real(num), 0.)))
        return (val, inf) if info else val

    def expectation(self, op, info=False, tol=None):
        """<self|op|self>/<self|self>"""
        num, den, inf = self._quadratic(op, "expectation", tol)
        val = num/den
        return (val, inf) if info else val

    def matrix_element(self, op, ket=None, info=False, tol=None):
        """<self|op|ket>, ket an MPSSum or a state; with ket None (or self)
        a quadratic quantity, with the fallback of norm()"""
        if ket is None or ket is self:
            num, _, inf = self._quadratic(op, "matrix_element", tol)
            return (num, inf) if info else num
        return self._linear(ket, op, info)

    def overlap(self, ket, info=False):
        """<self|ket>, ket an MPSSum or a state; ket self is norm2()"""
        if ket is self:
            return self.norm2(info=info)
        return self._linear(ket, None, info)

    def dot(self, ket):
        return self.overlap(ket)

    def _linear(self, ket, op, info):
        """A bilinear quantity: it loses the digits of a cancellation once,
        as the exact sum does, so it only reports the estimate"""
        ket = self._as_sum(ket)
        val, err, _ = self._bilinear(ket, op)
        inf = dict(error=err, relative_error=None, tol=self.tol,
                   fallback=None, terms=len(self._support()))
        return (val, inf) if info else val
