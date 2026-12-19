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
    ws, xs = _site_tuples(terms, xp)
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
    ws, xs = _site_tuples(terms, xp)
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


def _site_tuples(terms, xp=np):
    """The MPO and the MPS arrays of every term, site by site; on a device
    the bonds of the MPS arrays padded with zeros (_padded_states)"""
    n = len(terms[0][2])
    ws = [tuple(None if w is None else w[j] for _, w, _ in terms)
          for j in range(n)]
    if xp is not np:
        xs = _padded_states(terms, xp)
        extra = count_bucket(len(terms)) - len(terms)
        if extra:   # zero states, so that a kernel sees few term counts
            ws = [w + (None,) * extra for w in ws]
            xs = [x + (zero_state(out_dim(ws[j][0], x[0]), x[0].dtype),)
                  * extra for j, x in enumerate(xs)]
        return ws, xs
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
    if xp is not np:
        return _left_sketches_device(nterms, ws, xs, size, rng, dtype, real)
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
    if xp is not np:
        return _finish_device(coefs, ws, xs, rank, size, maxdim, cutoff, sk,
                              dtype)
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


# -- the three sweeps on a device. Under JAX every array operation is a
# dispatch of about 50 us, and each kernel above is 10 to 30 small
# operations, so a sum of 60 sites was some 10^4 dispatches, most of them
# reshapes. On a device the same kernels run under jax.jit, one call per
# site (kpmdevice._jit: full precision, no autotuner), and the host keeps
# the eigh of each bond, as on NumPy. A kernel compiles once per shape of
# its inputs, so the bonds of the input states are padded with zeros to a
# multiple of DEVICE_BOND_STEP above it, and so are the kept columns of the
# third sweep; a padded entry meets only zeros, so the padding is exact.
# The size of the sketch, the samples of each bond and the bond dimension
# kept are read off the real shapes, so the draws and the decisions are
# those of NumPy and the result is NumPy's to rounding. The QR of the
# samples is never padded: a QR completes zero directions into live ones.

DEVICE_BOND_STEP = 8
KERNEL_CALLS = {}       # the calls of each device kernel, for diagnostics


def _bucket(b):
    """The bond dimension b padded for the device kernels: b itself up to
    DEVICE_BOND_STEP, the next multiple of it above"""
    step, b = int(DEVICE_BOND_STEP or 0), int(b)
    return b if (step <= 0 or b <= step) else -(-b // step) * step


def _call(fn, static=()):
    """fn under jax.jit (kpmdevice._jit), counted in KERNEL_CALLS"""
    from .kpmdevice import _jit
    kernel, name = _jit(fn, static), fn.__name__

    def run(*args):
        KERNEL_CALLS[name] = KERNEL_CALLS.get(name, 0) + 1
        return kernel(*args)
    return run


def count_bucket(m):
    """m rounded up to 1, 2, 3, 4, 6, 8, 12, 16, 24, ...: the number of
    terms of a sum, or of states of an overlap matrix, that a device kernel
    sees. The extra ones are zero states, which add exact zeros, so a
    recursion with a growing number of terms (the Arnoldi of nhfilter.py,
    2 to 17) compiles each kernel for a few counts only"""
    m = int(m)
    b = 1
    while b < m:
        b = b + 1 if b < 2 else (b // 2 * 3 if b & (b - 1) == 0 else b // 3 * 4)
    return b


_ZERO_STATES = {}


def zero_state(d, dtype):
    """A zero site array (1, d, 1) on the device, kept per (d, dtype)"""
    import jax
    key = (int(d), np.dtype(dtype).str)
    z = _ZERO_STATES.get(key)
    if z is None:
        z = _ZERO_STATES[key] = jax.device_put(np.zeros((1, int(d), 1),
                                                        np.dtype(dtype)))
    return z


def _jnp():
    import jax.numpy as jnp
    return jnp


def _double(dtype):
    return (np.complex128 if np.issubdtype(dtype, np.complexfloating)
            else np.float64)


def _padded_states(terms, xp):
    """The MPS arrays of every term, site by site, with their bonds padded
    to _bucket; a state shared by several terms is padded once"""
    n = len(terms[0][2])
    done, out = {}, [[] for _ in range(n)]
    for _, _, X in terms:
        if id(X) not in done:      # X is held by terms for the whole call
            done[id(X)] = [_pad_bonds(xp, t) for t in X]
        for j in range(n):
            out[j].append(done[id(X)][j])
    return [tuple(o) for o in out]


def _pad_bonds(xp, t):
    a, d, b = t.shape
    pa, pb = _bucket(a), _bucket(b)
    if (pa, pb) == (a, b):
        return t
    return xp.pad(t, ((0, pa - a), (0, 0), (0, pb - b)))


def _dev_left(sketches, ws, xs, omega):
    return left_site(_jnp(), sketches, ws, xs, omega)


def _dev_samples(sketches, ws, xs, carries, number):
    """The terms of the last site with the kept basis on their right, and
    `number` samples of their sum"""
    xp = _jnp()
    mats = carried(xp, ws, xs, carries)
    return mats, sample(xp, sketches, mats, number)


def _dev_next(mats, u, ws, c, sketches, ws2, xs2, number):
    """The site tensor of site j from the basis u (the QR of its samples),
    the carries to site j-1, and that site's terms and samples"""
    xp = _jnp()
    carries = project(xp, mats, u, ws)
    mats2 = carried(xp, ws2, xs2, carries)
    return (u.T.reshape(u.shape[1], -1, c), mats2,
            sample(xp, sketches, mats2, number))


def _dev_first(mats, u, ws, c, ws0, xs0):
    """The site tensors of site 1 from its basis u, and of site 0, which
    holds the sum"""
    xp = _jnp()
    carries = project(xp, mats, u, ws)
    mats0 = carried(xp, ws0, xs0, carries)
    total = mats0[0]
    for m in mats0[1:]:
        total = total + m
    return (u.T.reshape(u.shape[1], -1, c),
            total.reshape(1, -1, u.shape[1]))


def _dev_gram(x):
    """gram() of the first bond, whose carry is 1"""
    xp = _jnp()
    double = _double(x.dtype)
    return gram(xp, xp.ones((1, 1), double), x.astype(double))


def _dev_kept(m, vs, d, dtype):
    """The site tensor of one bond in the kept basis and the carry to the
    next: vs holds the kept vectors and, in its last row, their singular
    values, zero in the padded columns"""
    xp = _jnp()
    vk, sk = vs[:-1], xp.real(vs[-1])
    left = (m @ vk) / xp.where(sk > 0, sk, 1.0)
    carry = sk[:, None] * xp.conj(vk).T
    return (left.reshape(m.shape[0] // d, d, vk.shape[1]).astype(dtype),
            carry)


def _dev_qr(y):
    """The QR of the samples on the device (backend.set_sketch_factor)"""
    return _jnp().linalg.qr(y)[0]


def _dev_eigh(g):
    """_host_eigh on the device: eigenvalues in descending order"""
    xp = _jnp()
    values, v = xp.linalg.eigh(g)
    return values[::-1], v[:, ::-1]


def _dev_vs(v, s, keep, width):
    """The vs of _dev_kept from a device eigh: the first keep vectors and
    their singular values in `width` columns, zero beyond keep (keep is
    traced, so that one kernel serves every keep of one width)"""
    xp = _jnp()
    extra = max(0, width - v.shape[1])
    if extra:
        v, s = xp.pad(v, ((0, 0), (0, extra))), xp.pad(s, (0, extra))
    on = xp.arange(width) < keep
    vk = xp.where(on[None, :], v[:, :width], 0)
    return xp.concatenate([vk, xp.where(on, s[:width], 0)[None, :]
                           .astype(v.dtype)])


def _dev_cut(m, vs, nxt, d, dtype):
    """One bond of the third sweep, and gram() of the next"""
    t, carry = _dev_kept(m, vs, d, dtype)
    m2, g2 = gram(_jnp(), carry, nxt.astype(m.dtype))
    return t, m2, g2


def _dev_cut_last(m, vs, last, d, dtype):
    """The last bond of the third sweep, and the last site"""
    t, carry = _dev_kept(m, vs, d, dtype)
    a = last.astype(m.dtype)
    out = (carry @ a.reshape(a.shape[0], -1)).reshape(
        carry.shape[0], a.shape[1], a.shape[2]).astype(dtype)
    return t, out


def _left_sketches_device(nterms, ws, xs, size, rng, dtype, real):
    """_left_sketches on a device: the random states of every site drawn
    first, in the order of the NumPy sweep, and moved in one transfer"""
    import jax
    n, nterms = len(xs), len(xs[0])     # with the zero states
    omegas = jax.device_put(
        [random_states(rng, size, out_dim(ws[j][0], xs[j][0])).astype(real)
         for j in range(n - 1)])
    sk = [jax.device_put(tuple(np.ones((size, 1, 1), dtype)
                               for _ in range(nterms)))]
    step = _call(_dev_left)
    for j in range(n - 1):
        sk.append(step(sk[-1], ws[j], xs[j], omegas[j]))
    return sk


def _finish_device(coefs, ws, xs, rank, size, maxdim, cutoff, sk, dtype):
    """_finish on a device: one kernel per site of the second sweep, and
    per bond of the third, whose eigh runs on the host"""
    import jax
    n = len(xs)
    number = [min(size, r) for r in rank]
    coefs = list(coefs) + [0.0] * (len(xs[0]) - len(coefs))   # zero states
    carries = jax.device_put(tuple(np.full((1, 1, 1), c, dtype=dtype)
                                   for c in coefs))
    out = [None] * n
    # the second sweep: the QR of the samples of each site runs on the
    # host, as on NumPy (a QR of 118 x 59 took 3.3 ms in a kernel on the
    # RTX A2000, against about 0.1 ms on one core), so the kernel of site
    # j makes its tensor, the carries and the samples of site j-1
    from .backend import sketch_factor
    on_card = sketch_factor() == "device"
    qr = _call(_dev_qr) if on_card else (
        lambda y: jax.device_put(_qr(np.array(y))))
    nxt, first = _call(_dev_next, (3, 7)), _call(_dev_first, (3,))
    mats, y = _call(_dev_samples, (4,))(sk[n - 1], ws[n - 1], xs[n - 1],
                                         carries, number[n - 2])
    c = 1
    for j in range(n - 1, 0, -1):
        u = qr(y)
        if j > 1:
            out[j], mats, y = nxt(mats, u, ws[j], c, sk[j - 1], ws[j - 1],
                                  xs[j - 1], number[j - 2])
        else:
            out[1], out[0] = first(mats, u, ws[1], c, ws[0], xs[0])
        c = u.shape[1]
    short = False
    dt = np.dtype(dtype)
    cut, cut_last = _call(_dev_cut, (3, 4)), _call(_dev_cut_last, (3, 4))
    m, g = _call(_dev_gram)(out[0])
    prev, last = 1, None
    eigh, kept = _call(_dev_eigh), _call(_dev_vs, (3,))
    for j in range(n - 1):
        if on_card:
            values, v = eigh(g)
            values = np.asarray(values)     # the one transfer of the bond
        else:
            values, v = _host_eigh(np.array(g))
        s = np.sqrt(np.clip(values, 0.0, None))
        keep, _ = _truncate(s, cutoff, maxdim, 1)
        if s[0] > 0:        # a direction of rounding only has no left vector
            keep = max(1, min(keep, int(np.count_nonzero(s > 1e-14 * s[0]))))
        if number[j] < rank[j] and sketch_dim(keep) > number[j]:
            short = True
            if maxdim is None or size < min(max(rank), sketch_dim(maxdim)):
                return None, True
        if on_card:
            vs = kept(v, jax.device_put(s), keep, _bucket(keep))
        else:
            vs = np.zeros((v.shape[0] + 1, _bucket(keep)), dtype=v.dtype)
            vs[:-1, :keep] = v[:, :keep]
            vs[-1, :keep] = s[:keep]
            vs = jax.device_put(vs)
        d = out[j].shape[1]
        if j < n - 2:
            t, m, g = cut(m, vs, out[j + 1], d, dt)
        else:
            t, last = cut_last(m, vs, out[n - 1], d, dt)
        out[j] = (t if (t.shape[0], t.shape[2]) == (prev, keep)
                  else t[:prev, :, :keep])
        prev = keep
    out[n - 1] = last if last.shape[0] == prev else last[:prev]
    return out, short
