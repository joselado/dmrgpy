"""An uncontracted operator: a sum of MPO terms kept as a set.

    O = sum_k c_k W_k^(n_k) ... W_k^(2) W_k^(1) + s

Each term is a coefficient c_k times a product of MPO layers, the first
layer acting first, and s is a scalar. Nothing is ever added or multiplied
into one MPO: the sum and the products are never compressed, so O is the
operator it says it is to round-off, at any size and any cutoff. The
coefficients and the scalar stay numbers outside the tensors, so changing
them (a frequency, a shift) does not touch any environment.

What it gives:

* `matrix_element(a, b)` = <a|O|b> and `expect(x)` = <x|O|x>, by one
  environment walk per term, with nothing truncated;
* the environments of a sweep (`right_environments`, `extend_left`,
  `extend_right`), one per term with a shared bra link, and the local
  two-site action (`two_site_matvec`), the sum of the local actions of the
  terms plus s times the vector.

The variational correction vector (ddmrg.py) is the first consumer, with
O = H H - 2c H + (c^2 + eta^2): the projection of (H-c)^2 + eta^2 onto the
tangent space of the state, which is bounded below by eta^2 by
construction. A product of two layers costs about D/2 times a single MPO
of bond dimension D^2 would, and the environments of a two-layer term
carry D^2 MPO channels.

Layers inside one term get fresh link indices and their middle physical
legs sit at prime level MID_PLEV + k, so the same MPO object can appear
twice in one term (H H) without its legs meeting. The last layer ends at
prime level 1, so every downstream contraction sees the convention of a
single MPO. Every array comes from the active backend (pyitensor/backend.py)
and nothing is written in place, so the class runs on the GPU as well.
"""

from . import backend as bk
from . import kernels
from .mpsalgebra import _fresh_link_copy, _link_at
from .tensor import ITensor, contract_many, dag
from .tensor import prime as _t_prime

MID_PLEV = 100  # prime level of the k-th middle physical leg of a product


def _relabel_layers(layers):
    """Site tensors of each layer of a product, relabeled so that they
    chain: layer k maps prime level p_k to p_{k+1}, p_0 = 0, p_n = 1 and
    p_k = MID_PLEV + k in between, with fresh link indices per layer. A
    single layer is returned as it is."""
    n = len(layers)
    length = layers[0].length()
    for W in layers:
        if W.length() != length:
            raise ValueError("OperatorSet: the layers of a term have "
                             "different lengths")
    if n == 1:
        return [[layers[0].A(i)] for i in range(1, length + 1)]
    plev = [0] + [MID_PLEV + k for k in range(1, n)] + [1]
    out = [[] for _ in range(length)]
    for k, W in enumerate(layers):
        links = {}

        def relabel(ind):
            if ind.hastags("Site"):
                return ind.setprime(plev[k] if ind.plev == 0 else plev[k + 1])
            if ind not in links:
                links[ind] = ind.sim()
            return links[ind]
        for i in range(1, length + 1):
            T = W.A(i)
            out[i - 1].append(ITensor(tuple(relabel(ind) for ind in T.inds),
                                      T.array))
    return out


def _bra_piece(x, i, left_bra, right_bra):
    """x.A(i) as one bra piece of an environment: its links replaced by
    the given bra links (fresh ones where None), its site leg primed, and
    conjugated. Returns (piece, left_bra, right_bra)."""
    T = x.A(i)
    old_l, old_r = _link_at(x, i, i - 1), _link_at(x, i, i + 1)
    if old_l is not None and left_bra is None:
        left_bra = old_l.sim()
    if old_r is not None and right_bra is None:
        right_bra = old_r.sim()
    inds = []
    for ind in T.inds:
        if old_l is not None and ind == old_l:
            inds.append(left_bra)
        elif old_r is not None and ind == old_r:
            inds.append(right_bra)
        else:
            inds.append(ind)
    piece = dag(_t_prime(ITensor(tuple(inds), T.array), "Site"))
    return piece, left_bra, right_bra


class OperatorSet:
    """sum_k coef_k * (product of MPO layers)_k + scalar, never contracted
    into one MPO. `terms` is a sequence of (coef, [MPO, ...]) with the
    first MPO of each list acting first."""

    def __init__(self, terms=(), scalar=0.0):
        self.coefs = []
        self.pieces = []  # pieces[k][i-1]: the site tensors of term k at i
        self.scalar = scalar
        self._length = None
        for coef, layers in terms:
            self.add(coef, *layers)

    def add(self, coef, *layers):
        if not layers:
            raise ValueError("OperatorSet.add: a term needs at least one "
                             "MPO layer; a number goes in the scalar")
        n = layers[0].length()
        if self._length is not None and n != self._length:
            raise ValueError("OperatorSet.add: the terms have different "
                             "lengths")
        self._length = n
        self.coefs.append(coef)
        self.pieces.append(_relabel_layers(list(layers)))
        return self

    def length(self):
        return self._length

    def nterms(self):
        return len(self.coefs)

    def with_coefficients(self, coefs, scalar):
        """The same terms with new numbers: the site tensors are shared,
        nothing is rebuilt."""
        if len(coefs) != len(self.coefs):
            raise ValueError("OperatorSet.with_coefficients: %d numbers for "
                             "%d terms" % (len(coefs), len(self.coefs)))
        out = OperatorSet(scalar=scalar)
        out.coefs = list(coefs)
        out.pieces = self.pieces
        out._length = self._length
        return out

    # -- <a|O|b> --------------------------------------------------------
    def term_matrix_elements(self, a, b):
        """[<a|P_k|b> for every term k] (without coefficients) and <a|b>."""
        n = b.length()
        if a.length() != n or n != self._length:
            raise ValueError("OperatorSet: the states and the operator have "
                             "different lengths")
        bra = _fresh_link_copy(a)
        pieces_bra = [dag(_t_prime(T, "Site")) for T in bra]
        out = []
        for term in self.pieces:
            env = None
            for i in range(1, n + 1):
                p = [env, pieces_bra[i - 1]] + term[i - 1] + [b.A(i)]
                env = contract_many([q for q in p if q is not None])
            out.append(complex(env.scalar()))
        env = None
        for i in range(1, n + 1):
            p = [env, dag(bra[i - 1]), b.A(i)]
            env = contract_many([q for q in p if q is not None])
        return out, complex(env.scalar())

    def matrix_element(self, a, b):
        """<a|O|b>, with nothing truncated."""
        vals, ov = self.term_matrix_elements(a, b)
        return sum(c*v for c, v in zip(self.coefs, vals)) + self.scalar*ov

    def expect(self, x):
        """<x|O|x>, not divided by <x|x>."""
        return self.matrix_element(x, x)

    # -- environments of a sweep -----------------------------------------
    #
    # An environment is (tensors, bra_link): one tensor per term, all built
    # against the same bra piece, so they share the dangling bra link.
    def extend_left(self, env, x, i):
        Ls, Lbra = env
        bra, _, Rbra = _bra_piece(x, i, Lbra, None)
        T = x.A(i)
        new = []
        for k, term in enumerate(self.pieces):
            L = None if Ls is None else Ls[k]
            p = [L, bra] + term[i - 1] + [T]
            new.append(contract_many([q for q in p if q is not None]))
        return new, Rbra

    def extend_right(self, env, x, i):
        Rs, Rbra = env
        bra, Lbra, _ = _bra_piece(x, i, None, Rbra)
        T = x.A(i)
        new = []
        for k, term in enumerate(self.pieces):
            R = None if Rs is None else Rs[k]
            p = [R, bra] + term[i - 1] + [T]
            new.append(contract_many([q for q in p if q is not None]))
        return new, Lbra

    def right_environments(self, x):
        """{i: env} for i = N+1..2, env[N+1] = (None, None)."""
        n = x.length()
        env = {n + 1: (None, None)}
        for i in range(n, 1, -1):
            env[i] = self.extend_right(env[i + 1], x, i)
        return env

    def left_environments(self, x):
        """{i: env} for i = 0..N-1, env[0] = (None, None)."""
        n = x.length()
        env = {0: (None, None)}
        for i in range(1, n):
            env[i] = self.extend_left(env[i - 1], x, i)
        return env

    def two_site_matvec(self, Lenv, Renv, x, i):
        """The local action at bond (i, i+1): sum_k coef_k P_k,eff v +
        scalar v, on flat arrays shaped like x.A(i)*x.A(i+1). Returns
        (matvec, order_in, shape, x0), as dmrg.two_site_heff does."""
        Ls, Lbra = Lenv
        Rs, Rbra = Renv
        Ti, Tj = x.A(i), x.A(i + 1)
        left_link = _link_at(x, i, i - 1)
        right_link = _link_at(x, i + 1, i + 2)
        s_i = next(ind for ind in Ti.inds if ind.hastags("Site"))
        s_j = next(ind for ind in Tj.inds if ind.hastags("Site"))
        order_in = (([left_link] if left_link else []) + [s_i, s_j]
                    + ([right_link] if right_link else []))
        shape = tuple(ind.dim for ind in order_in)
        x0 = (Ti * Tj).transpose_to(order_in).reshape(-1)
        order_out = (([Lbra] if Lbra else []) + [s_i.prime(1), s_j.prime(1)]
                     + ([Rbra] if Rbra else []))
        mvs = []
        for k, term in enumerate(self.pieces):
            L = None if Ls is None else Ls[k]
            R = None if Rs is None else Rs[k]
            p = [L] + term[i - 1] + term[i] + [R]
            mvs.append(kernels.make_matvec([q for q in p if q is not None],
                                           order_in, shape, order_out))
        coefs, s = list(self.coefs), self.scalar

        def matvec(v):
            out = coefs[0]*mvs[0](v)
            for c, mv in zip(coefs[1:], mvs[1:]):
                out = out + c*mv(v)
            if s != 0.0:
                out = out + s*v
            return out
        return matvec, order_in, shape, x0


def from_mpo(W):
    """A single MPO as a one-term set."""
    return OperatorSet([(1.0, [W])])

