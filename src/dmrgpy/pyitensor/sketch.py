"""The compressed sum of MPO-MPS products by a random sketch: successive
randomized compression (SRC).

Reference: C. Camano, E. N. Epperly and J. A. Tropp, "Successive randomized
compression: A randomized algorithm for the compressed MPO-MPS product",
arXiv:2504.06475, Quantum 10, 2022 (2026): Algorithm 1, the sum of several
products of their Sec. 3.6 and the oversampling of their Sec. 3.4. The
authors' code was not used.

compress_sum() returns sum_i c_i K_i|x_i>, with K_i an MPO or the identity,
at bond dimension maxdim, in three sweeps:

1. Sketch. Left to right, every term is contracted with L random product
   states on the sites to the left of each bond, the same for every term.
2. Range. Right to left, the sum on (site, kept bond) is sampled with the
   sketch of its left part, and the new tensor is the Q of a QR of the
   samples. The product is never formed at its full bond dimension, and no
   density matrix is, so the cost is linear in the MPO bond dimension and
   small components are not squared below rounding.
3. Truncation. Left to right, from the bond dimension L down to maxdim and
   the cutoff, with the Schmidt values of the sketched state.

The third sweep is not optional in a recursion. Without it one step is
only 3 to 5 times worse than the density-matrix route, but the error
grows: 500 KPM moments of a 30-site Heisenberg chain at kpmmaxm=128 were
off by 6e-2 of the peak of the curve, against 1.4e-4 with the
density-matrix route.

A sketch has no block structure, so the output of a state in a conserved
sector is in the sector only up to rounding and truncation, as that of
every dense route here is.

Every array is one of xp, the array namespace the caller gives, so the
kernels run on a device (kpmdevice.py jits them)."""

import numpy as np

from .svd import _truncate, _scipy_linalg

# The sketch of Sec. 3.4 of the paper: max(1.5 chi, chi + 10)
OVERSAMPLING = 1.5
OVERSAMPLING_MIN = 10


def sketch_dim(dim):
    """The number of product states that resolves a bond dimension dim"""
    return max(int(np.ceil(OVERSAMPLING * dim)), dim + OVERSAMPLING_MIN)


def random_states(rng, number, dim, complex_=False):
    """number random vectors of length dim with E[w w^dag] = 1, as rows.
    They are uniform on the sphere of norm sqrt(dim), not Gaussian as in
    the paper: the norm of a product of Gaussian vectors spreads over
    orders of magnitude on a long chain, and a sample of small norm is a
    lost one."""
    w = rng.standard_normal((number, dim))
    if complex_:
        w = w + 1j * rng.standard_normal((number, dim))
    return w * (np.sqrt(dim) / np.linalg.norm(w, axis=1))[:, None]


# -- kernels, one per site. Layouts: an MPS tensor x[a,s,b], an MPO tensor
# w[k,o,s,r] or None for the identity; the sketch of a term s[l,a,k] (k=1
# for the identity) and its right carry p[b,r,c], c the kept bond. A
# kernel takes tuples with one entry per term. The s of an MPS tensor may
# be a pair (s,t) whose second leg the MPO does not touch, which is how a
# product of two MPOs is a state of twice the sites (compress_product).

def left_site(xp, sketches, ws, xs, omega):
    """The sketches of every term moved over one site, divided by one
    common norm"""
    out, total = [], 0.0
    for s, w, x in zip(sketches, ws, xs):
        l, a, k = s.shape
        _, d, b = x.shape
        t = s.transpose(0, 2, 1).reshape(l * k, a) @ x.reshape(a, d * b)
        if w is None:
            t = xp.matmul(omega.reshape(l, 1, d), t.reshape(l, d, b))
            t = t.reshape(l, b, 1)
        else:
            _, o, m, r = w.shape
            e = d // m
            ow = (omega.reshape(l, o, e).transpose(0, 2, 1).reshape(l * e, o)
                  @ w.transpose(1, 0, 2, 3).reshape(o, k * m * r))
            if e > 1:       # [l,t,k,s,r] -> [l,k,s,t,r]
                ow = ow.reshape(l, e, k * m, r).transpose(0, 2, 1, 3)
            t = xp.matmul(t.reshape(l, k * d, b).transpose(0, 2, 1),
                          ow.reshape(l, k * d, r))
        out.append(t)
        total = total + xp.sum(xp.abs(t) ** 2)
    f = 1.0 / xp.sqrt(xp.where(total > 0, total, 1.0))
    return tuple(t * f for t in out)


def carried(xp, ws, xs, carries):
    """Every term of one site with the kept basis on its right, as
    matrices [(a k),(o c)]"""
    out = []
    for w, x, p in zip(ws, xs, carries):
        a, d, b = x.shape
        _, r, c = p.shape
        if w is None:
            out.append((x.reshape(a * d, b) @ p.reshape(b, c))
                       .reshape(a, d * c))
            continue
        k, o, m, _ = w.shape
        e = d // m
        t = (x.reshape(a * d, b) @ p.reshape(b, r * c))
        if e > 1:           # [a,s,t,r,c] -> [a,s,r,t,c]
            t = t.reshape(a * m, e, r, c).transpose(0, 2, 1, 3)
        t = xp.matmul(w.reshape(k * o, m * r), t.reshape(a, m * r, e * c))
        out.append(t.reshape(a * k, o * e * c))
    return tuple(out)


def sample(xp, sketches, mats, number):
    """The samples of the sum, as columns [(o c), l]"""
    y = 0.0
    for s, m in zip(sketches, mats):
        y = y + s[:number].reshape(number, -1) @ m
    return y.T


def project(xp, mats, u, ws):
    """The carries to the next site, in the basis of the columns of u"""
    uc, out = xp.conj(u), []
    for m, w in zip(mats, ws):
        k = 1 if w is None else w.shape[0]
        out.append((m @ uc).reshape(m.shape[0] // k, k, u.shape[1]))
    return tuple(out)


def gram(xp, carry, x):
    """carry x as a matrix [(a s),b], and its Gram matrix"""
    _, d, b = x.shape
    m = (carry @ x.reshape(x.shape[0], d * b)).reshape(carry.shape[0] * d, b)
    g = xp.conj(m).T @ m
    return m, 0.5 * (g + xp.conj(g).T)


def _qr(y, xp=np):
    if xp is not np:
        return xp.linalg.qr(y)[0]
    return _scipy_linalg().qr(y, mode="economic", overwrite_a=True,
                              check_finite=False)[0]


def _host_eigh(g):
    v, u = _scipy_linalg().eigh(g, driver="evd", overwrite_a=True,
                                check_finite=False)
    return v[::-1], u[:, ::-1]


def out_dim(w, x):
    """The dimension of the site leg of w x"""
    return (x.shape[1] if w is None
            else w.shape[1] * (x.shape[1] // w.shape[2]))


def rank_bounds(terms):
    """The largest rank of the sum on each bond j|j+1: the dimension of
    either side, and the sum of the bond dimensions of the terms"""
    n = len(terms[0][2])
    dims = [out_dim(w, x) for w, x in
            zip(terms[0][1] or [None] * n, terms[0][2])]
    left, right = [1], [1]
    for j in range(n - 1):
        left.append(min(left[-1] * dims[j], 1 << 40))
        right.append(min(right[-1] * dims[n - 1 - j], 1 << 40))
    out = []
    for j in range(n - 1):
        b = 0
        for _, w, x in terms:
            b += x[j].shape[2] * (1 if w is None else w[j].shape[3])
        out.append(min(left[j + 1], right[n - 1 - j], b))
    return out


def compress_sum(terms, maxdim, cutoff, rng, guess=None, xp=np):
    """sum_i c_i K_i|x_i> at bond dimension at most maxdim, on arrays of
    xp. On a device the products and the QR run there, and one eigh per
    bond runs on the host, where it is faster for these sizes.

    terms: a list of (c, W, X), X the site arrays x[a,s,b] of an MPS and W
        those of an MPO, w[k,o,s,r], or None for the identity.
    maxdim, cutoff: the largest bond dimension, and the largest weight one
        bond discards, relative to the norm of the result, as everywhere in
        pyitensor. maxdim=None asks for the rank bound, an exact sum.
    rng: a numpy Generator.
    guess: the bond dimension expected, which sets the first size of the
        sketch. One that turns out too small for what the cutoff keeps is
        drawn again at twice the size.

    Returns the site arrays, left-orthogonal on sites 1..n-1."""
    rank = rank_bounds(terms)
    full, size = _sizes(rank, maxdim, guess)
    ws, xs = _site_tuples(terms)
    dtype, coefs = _arithmetic(terms, [c for c, _, _ in terms])
    single = dtype in (np.float32, np.complex64)
    real = np.float32 if single else np.float64
    while True:
        out, short = _once(coefs, ws, xs, rank, size, maxdim, cutoff, rng,
                           dtype, real, xp)
        if not short or size >= full:
            return out
        size = min(full, 2 * size)


def compress_sum_norms(terms, coef_lists, maxdim, cutoff, seed=0,
                       guess=None, xp=np):
    """The norm of sum_i c_i K_i|x_i> for each list c of coef_lists, each
    equal to the norm of what compress_sum returns for the terms with that
    list, the same guess and np.random.default_rng(seed); guess=None starts
    at the largest size of the sketch. terms: as in compress_sum, whose
    own coefficients are not read. The first sweep of a size of the sketch
    draws the random states and reads no coefficient, so it runs once for
    every list, and only the two sweeps after it run once per list. Every
    list goes through the same sizes in the same order as compress_sum, so
    the norms are those of the calls one by one. Returns a host array."""
    rank = rank_bounds(terms)
    full, first = _sizes(rank, maxdim, guess)
    ws, xs = _site_tuples(terms)
    groups = {}
    for k, cs in enumerate(coef_lists):
        if len(cs) != len(terms):
            raise ValueError("compress_sum_norms: one coefficient per term "
                             "is needed")
        dtype, coefs = _arithmetic(terms, cs)
        groups.setdefault(np.dtype(dtype), []).append((k, coefs))
    res = np.full(len(coef_lists), -1.0)
    for dtype, todo in groups.items():
        single = dtype in (np.float32, np.complex64)
        real = np.float32 if single else np.float64
        rng = np.random.default_rng(seed)
        size = first
        while todo:
            sk = _left_sketches(len(terms), ws, xs, size, rng, dtype, real,
                                xp)
            wait = []
            for k, coefs in todo:
                out, short = _finish(coefs, ws, xs, rank, size, maxdim,
                                     cutoff, sk, dtype, xp)
                if not short or size >= full:
                    res[k] = float(np.asarray(xp.linalg.norm(out[-1])))
                else:
                    wait.append((k, coefs))
            todo = wait
            size = min(full, 2 * size)
    return res


def _sizes(rank, maxdim, guess):
    """The largest size of the sketch of a sum, and the first one"""
    top = max(rank + [1])
    full = min(top, sketch_dim(min(top, int(maxdim)))) if maxdim else top
    size = full if guess is None else min(full, sketch_dim(int(guess)))
    return full, size


def _site_tuples(terms):
    """The MPO and the MPS arrays of every term, site by site"""
    n = len(terms[0][2])
    ws = [tuple(None if w is None else w[j] for _, w, _ in terms)
          for j in range(n)]
    xs = [tuple(x[j] for _, _, x in terms) for j in range(n)]
    return ws, xs


def _arithmetic(terms, coefs):
    """The dtype of the sum of the terms with coefficients coefs, and the
    coefficients as the sweeps take them: real unless one is complex"""
    dtype = np.result_type(*[x[0].dtype for _, _, x in terms],
                           *[w[0].dtype for _, w, _ in terms if w is not None])
    if any(np.iscomplexobj(c) and np.imag(c) != 0 for c in coefs):
        dtype = np.result_type(dtype, np.complex64)
    else:
        coefs = [np.real(c) for c in coefs]
    return dtype, coefs


def compress_product(w2, w1, maxdim, cutoff, rng, xp=np):
    """The MPO of w2 w1, w1 acting first, on site arrays w[k,o,s,r]: w1 is
    read as a state of the pairs (o,s). The cutoff is relative to the
    Frobenius norm of the product, as in mpsalgebra.nmultMPO."""
    x = [w.reshape(w.shape[0], -1, w.shape[3]) for w in w1]
    guess = 2 * max(w.shape[3] for w in list(w1) + list(w2))
    out = compress_sum([(1.0, w2, x)], maxdim, cutoff, rng, guess=guess,
                       xp=xp)
    return [t.reshape(t.shape[0], a.shape[1], b.shape[2], t.shape[2])
            for t, a, b in zip(out, w2, w1)]


def _once(coefs, ws, xs, rank, size, maxdim, cutoff, rng, dtype, real,
          xp=np):
    """One pass with `size` product states: (site arrays, whether a bond
    kept so much that the sketch was too small for it)"""
    sk = _left_sketches(len(coefs), ws, xs, size, rng, dtype, real, xp)
    return _finish(coefs, ws, xs, rank, size, maxdim, cutoff, sk, dtype, xp)


def _left_sketches(nterms, ws, xs, size, rng, dtype, real, xp=np):
    """The first sweep of a pass: the sketches of every term on each bond.
    It draws the random states and reads no coefficient."""
    n = len(xs)
    sk = [tuple(xp.ones((size, 1, 1), dtype) for _ in range(nterms))]
    for j in range(n - 1):
        d = out_dim(ws[j][0], xs[j][0])
        omega = xp.asarray(random_states(rng, size, d).astype(real))
        sk.append(left_site(xp, sk[-1], ws[j], xs[j], omega))
    return sk


def _finish(coefs, ws, xs, rank, size, maxdim, cutoff, sk, dtype, xp=np):
    """The second and the third sweep of a pass on the sketches sk of
    _left_sketches: (site arrays, whether a bond kept so much that the
    sketch was too small for it)"""
    n = len(xs)
    number = [min(size, r) for r in rank]     # samples of each bond
    carries = tuple(xp.full((1, 1, 1), c, dtype=dtype) for c in coefs)
    out = [None] * n
    for j in range(n - 1, -1, -1):
        mats = carried(xp, ws[j], xs[j], carries)
        c = carries[0].shape[2]
        if j == 0:
            total = mats[0]
            for m in mats[1:]:
                total = total + m
            out[0] = total.reshape(1, -1, c)
            break
        u = _qr(sample(xp, sk[j], mats, number[j - 1]), xp)
        out[j] = u.T.reshape(u.shape[1], -1, c)
        carries = project(xp, mats, u, ws[j])
    short = False
    carry = xp.ones((1, 1), dtype)
    double = np.complex128 if np.issubdtype(dtype, np.complexfloating) else np.float64
    for j in range(n - 1):
        m, g = gram(xp, carry.astype(double), out[j].astype(double))
        values, v = _host_eigh(np.array(g))
        s = np.sqrt(np.clip(values, 0.0, None))
        keep, _ = _truncate(s, cutoff, maxdim, 1)
        if s[0] > 0:        # a direction of rounding only has no left vector
            keep = max(1, min(keep, int(np.count_nonzero(s > 1e-14 * s[0]))))
        if number[j] < rank[j] and sketch_dim(keep) > number[j]:
            short = True
            if maxdim is None or size < min(max(rank), sketch_dim(maxdim)):
                return None, True
        vk, sk_ = xp.asarray(v[:, :keep].copy()), xp.asarray(s[:keep].copy())
        left = (m @ vk) / xp.where(sk_ > 0, sk_, 1.0)
        carry = sk_[:, None] * vk.conj().T
        d = out[j].shape[1]
        out[j] = left.reshape(m.shape[0] // d, d, keep).astype(dtype)
    last = out[n - 1]
    out[n - 1] = (carry @ last.reshape(last.shape[0], -1).astype(double)
                  ).reshape(carry.shape[0], last.shape[1], last.shape[2]).astype(dtype)
    return out, short
