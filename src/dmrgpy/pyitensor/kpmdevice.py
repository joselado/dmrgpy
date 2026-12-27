"""The Chebyshev recursion of KPM on a device: with the whole engine there
(backend.set_backend("jax")), or alone, with the rest of the chain on
NumPy (backend.set_kpm_backend("jax")). The second is the one to take for
a correlator: the ground state, the band edges and the operators are many
small eager kernels under JAX, which compile for minutes on a long chain.

The host recursion (chain.Chain._kpm_moments_full/_accelerated) makes
every vector T_{k+1} = 2 H T_k - T_{k-1} in two truncations, an apply and
a sum, each with one eigh per site. On a card that is the wrong shape: a
small eigh costs about 10 ms there whatever the card (12.7 ms at 256 x 256
on an RTX A2000, against 3.0 ms on one core), so its 60 eighs per step
were most of a 30-site recursion, and the eager products between them paid
one dispatch each. This module does the same recursion with

* one density-matrix pass per step: the left environments of the direct
  sum (2 H T_k) + (-T_{k-1}) are its three blocks <Hx|Hx>, <y|Hx> and
  <y|y>, and one backward sweep truncates the sum itself, with one eigh
  per site. The truncation is the one of the density-matrix apply and sum
  (cutoff relative to the weight of the result, at most kpmmaxm), so the
  moments agree with the host ones to the truncation, not to rounding;
* the eigh where it is faster, the host or the device, measured once per
  matrix size and kept (backend.set_kpm_eigh forces one of them);
* every product of a site fused into one jitted kernel, with the bonds
  padded with zeros to a power of two that holds them (at most kpmmaxm),
  so the kernels are compiled once per size and a recursion whose cutoff
  keeps small bonds does not pay for kpmmaxm. A step whose bonds outgrow
  the size is done again at the next one, which compiles less than mixing
  the two. backend.set_pad_bonds is not needed, and not read;
* optionally, the products in single precision
  (backend.set_kpm_precision("single")), for a card with slow float64.

Every vector it makes has orthogonality center 1 and is right-orthogonal
on its kept directions, as an output of the density-matrix apply is."""

import copy
import functools
import time

import numpy as np

from . import backend as bk
from .index import Index
from .svd import _truncate, _scipy_linalg

# The smallest bond the vectors are padded to, at the ends of the chain
_EDGE = 16
# Below this size the host eigh is always taken: no device is faster.
_EIGH_MEASURE_MIN = 128
_EIGH_CHOICE = {}   # (size, dtype) -> "host" or "device", as measured


def supported(m, vectors):
    """Whether the recursion of the MPO m on these MPS fits the kernels:
    at least two sites, one site leg per tensor, a link on every bond."""
    from .mpsalgebra import _link_at
    n = m.length()
    if n < 2:
        return False
    for v in vectors:
        if v.length() != n:
            return False
        for j in range(1, n + 1):
            if sum(1 for i in v.A(j).inds if i.hastags("Site")) != 1:
                return False
            if j < n and _link_at(v, j, j + 1) is None:
                return False
    return True


class _Grow(Exception):
    """A bond of a step needs more than the padded size"""


def _size_for(dim, kpmmaxm):
    """The padded size that holds a bond dimension: a power of two, or
    kpmmaxm when that is smaller"""
    s = _EDGE
    while s < dim:
        s *= 2
    return max(dim, min(s, kpmmaxm))


def _xp():
    """The array namespace of the recursion"""
    if bk.kpm_backend() == "jax" and bk.backend_name() != "jax":
        import jax
        jax.config.update("jax_enable_x64", True)
        return jax.numpy
    return bk.xp()


def _sync(a):
    import jax
    return jax.block_until_ready(a)


# -- kernels, one per site and jitted. Layouts: x[a,s,b], w[k,o,s,r],
# env_xx[a,k,k',a'], env_xy[a,k,p] and env_yy[p,p'], ket legs first.

def _env_site(env_xx, env_xy, env_yy, x, w, q, y):
    xp = _xp()
    a, d, b = x.shape
    k, o, _, r = w.shape
    p, _, c = y.shape
    xt = x.transpose(1, 2, 0).reshape(d * b, a)
    xc = xp.conj(x).reshape(a * d, b)
    yc = xp.conj(y).reshape(p * d, c)
    t = (xt @ env_xx.reshape(a, k * k * a)).reshape(d, b, k * k, a)
    t = q.T @ t.transpose(0, 2, 1, 3).reshape(d * k * k, b * a)
    t = t.reshape(r * r, d, b, a).transpose(2, 0, 3, 1).reshape(b * r * r, a * d)
    new_xx = (t @ xc).reshape(b, r, r, b)
    t = (xt @ env_xy.reshape(a, k * p)).reshape(d, b, k, p)
    t = (w.transpose(3, 1, 2, 0).reshape(r * o, d * k)
         @ t.transpose(0, 2, 1, 3).reshape(d * k, b * p))
    t = t.reshape(r, o, b, p).transpose(2, 0, 3, 1).reshape(b * r, p * o)
    new_xy = (t @ yc).reshape(b, r, c)
    t = (env_yy.T @ y.reshape(p, d * c)).reshape(p * d, c)
    return new_xx, new_xy, t.T @ yc


def _carry_products(x, w, y, px, py):
    """The tensors of site j with the kept basis on their right bond:
    (H x)[(a k),(o c)] and y[p,(o c)], from the carries px[b,r,c] and
    py[q,c]."""
    a, d, b = x.shape
    k, o, _, r = w.shape
    p, _, q = y.shape
    c = px.shape[2]
    t = (x.reshape(a * d, b) @ px.reshape(b, r * c)).reshape(a, d * r, c)
    t = w.reshape(k * o, d * r) @ t.transpose(1, 0, 2).reshape(d * r, a * c)
    hx = t.reshape(k, o, a, c).transpose(2, 0, 1, 3).reshape(a * k, o * c)
    return hx, (y.reshape(p * d, q) @ py).reshape(p, d * c)


def _rho_site(env_xx, env_xy, env_yy, x, w, y, px, py):
    """The density matrix of site j on (o c), and the two products."""
    xp = _xp()
    a, k, p = x.shape[0], w.shape[0], y.shape[0]
    hx, yy = _carry_products(x, w, y, px, py)
    n = hx.shape[1]
    hc = xp.conj(hx)
    hcp = hc.reshape(a, k, n).transpose(1, 0, 2).reshape(k * a, n)
    yc = xp.conj(yy)
    xy = env_xy.reshape(a * k, p)
    rho = (hx.T @ (env_xx.reshape(a * k, k * a) @ hcp + xy @ yc)
           + yy.T @ (xp.conj(xy).T @ hc + env_yy @ yc))
    return 0.5 * (rho + xp.conj(rho).T), hx, yy


def _cut_site(hx, yy, u, a, k, o):
    """The new site tensor and the carries to the next site"""
    xp = _xp()
    uc = xp.conj(u)
    n, keep = u.shape
    return (u.T.reshape(keep, o, n // o), (hx @ uc).reshape(a, k, keep),
            yy @ uc)


def _first_site(x, w, y, px, py):
    hx, yy = _carry_products(x, w, y, px, py)
    return (hx + yy).reshape(1, w.shape[1], px.shape[2])


def _overlap_site(env, bra, ket):
    """<bra|ket>, env[p,a] with the bra leg first"""
    xp = _xp()
    p, d, q = bra.shape
    a, _, b = ket.shape
    t = (env @ ket.reshape(a, d * b)).reshape(p * d, b)
    return xp.conj(bra).reshape(p * d, q).T @ t


def _norm2(x):
    return _xp().vdot(x, x)


def _eigh_desc(rho):
    """(values, vectors) in descending order, in double precision as on the
    host: a basis orthonormal only to single precision would add its error
    at every site of every step"""
    xp = _xp()
    double = xp.complex128 if xp.iscomplexobj(rho) else xp.float64
    values, vectors = xp.linalg.eigh(rho.astype(double))
    return values[::-1], vectors[:, ::-1]


def _keep_columns(vectors, keep, dim, dtype):
    xp = _xp()
    u = vectors[:, :dim].astype(dtype)
    return xp.where(xp.arange(dim)[None, :] < keep, u, xp.zeros_like(u))


# -- kernels of the sketched step (sketch.py's three sweeps). Nothing in
# the first two sweeps depends on a value, so they never wait for the host.

def _sketch_site(s, t, x, w, y, omega):
    """The sketches of H x, s[l,a,k], and of y, t[l,p], moved over one site
    and divided by one common norm"""
    xp = _xp()
    l = omega.shape[0]
    a, d, b = x.shape
    k, o, _, r = w.shape
    p, _, c = y.shape
    u = (s.transpose(0, 2, 1).reshape(l * k, a)
         @ x.reshape(a, d * b)).reshape(l, k * d, b)
    ow = (omega @ w.transpose(1, 0, 2, 3).reshape(o, k * d * r)
          ).reshape(l, k * d, r)
    s = xp.matmul(u.transpose(0, 2, 1), ow)
    v = (t @ y.reshape(p, d * c)).reshape(l, d, c)
    t = xp.sum(omega[:, :, None] * v, axis=1)
    f = xp.sum(xp.abs(s) ** 2) + xp.sum(xp.abs(t) ** 2)
    f = 1.0 / xp.sqrt(xp.where(f > 0, f, 1.0))
    return s * f, t * f


def _range_site(x, w, y, px, py, s, t, m):
    """The right-orthogonal tensor of one site of the sum, from m samples,
    and the carries to the next site"""
    xp = _xp()
    hx, yy = _carry_products(x, w, y, px, py)
    rows = s[:m].reshape(m, -1) @ hx + t[:m] @ yy
    q = xp.linalg.qr(rows.T, mode="reduced")[0]
    return _cut_site(hx, yy, q, x.shape[0], w.shape[0], w.shape[1])


def _metric_site(env, u, q):
    """The site tensor with its left bond in the kept basis u, and the
    metric of its right bond. env is the metric of the left part in that
    basis: the right part is orthonormal, so the eigenvectors of the metric
    truncate the state, and nothing is divided by a small weight."""
    xp = _xp()
    a, d, b = q.shape
    t = (u.T @ q.reshape(a, d * b)).reshape(-1, d, b)
    k = t.shape[0]
    et = (env.T @ t.reshape(k, d * b)).reshape(k * d, b)
    g = et.T @ xp.conj(t).reshape(k * d, b)
    return t, 0.5 * (g + xp.conj(g).T)


def _truncate_site(t, g, u):
    """The site tensor with its right bond in the kept basis u, and the
    metric there"""
    xp = _xp()
    a, d, b = t.shape
    uc = xp.conj(u)
    return (t.reshape(a * d, b) @ uc).reshape(a, d, -1), uc.T @ (g @ u)


def _last_site(u, q):
    a, d, b = q.shape
    return (u.T @ q.reshape(a, d * b)).reshape(-1, d, b)


_KERNELS = {}
# XLA's autotuner compiles and times many variants of every product of a
# kernel: up to 25 s for one kernel on an RTX A2000, for the same run time
# in double precision (6.1 ms with and without it at bond dimension 128).
_COMPILER_OPTIONS = {"xla_gpu_autotune_level": 0}
_OPTIONS_OK = None


def _compiler_options():
    """_COMPILER_OPTIONS when this JAX and its XLA take them, {} otherwise:
    tried once on a trivial kernel, since an unknown option raises only
    when a kernel compiles"""
    global _OPTIONS_OK
    if _OPTIONS_OK is None:
        import jax
        try:
            _sync(jax.jit(lambda a: a + 1,
                          compiler_options=dict(_COMPILER_OPTIONS))(1.0))
            _OPTIONS_OK = True
        except Exception:
            _OPTIONS_OK = False
    return dict(_COMPILER_OPTIONS) if _OPTIONS_OK else {}


def _jit(fn, static=()):
    """fn under jax.jit, always on here since the shapes are padded"""
    if _xp() is np:
        return fn
    if fn not in _KERNELS:
        import jax
        options = _compiler_options()

        # XLA multiplies float32 matrices with a 10-bit mantissa (TF32) on
        # an Ampere or newer card unless the full precision is asked for
        @functools.wraps(fn)
        def full_precision(*args):
            with jax.default_matmul_precision("highest"):
                return fn(*args)
        jitted = (jax.jit(full_precision, static_argnums=static,
                          compiler_options=options)
                  if options else jax.jit(full_precision, static_argnums=static))
        _KERNELS[fn] = jitted
    return _KERNELS[fn]


def _host_eigh(rho):
    """(values, vectors) in descending order, in double precision"""
    a = np.array(rho)
    if not np.all(np.isfinite(a)):
        raise RuntimeError("KPM: a density matrix of the recursion has "
                           "non-finite entries")
    a = a.astype(np.complex128 if np.iscomplexobj(a) else np.float64)
    values, vectors = _scipy_linalg().eigh(a, driver="evd", check_finite=False,
                                           overwrite_a=True)
    return values[::-1], vectors[:, ::-1]


def _eigh_place(rho):
    """Where the eigh of this size runs: forced by backend.set_kpm_eigh,
    the host below _EIGH_MEASURE_MIN, and otherwise the faster of the two,
    timed once on this matrix (the first device call compiles and is not
    timed)."""
    mode = bk.kpm_eigh()
    if mode != "auto":
        return mode
    size = rho.shape[0]
    if size < _EIGH_MEASURE_MIN or _xp() is np:
        return "host"
    key = (size, str(rho.dtype))
    if key not in _EIGH_CHOICE:
        fn = _jit(_eigh_desc)
        _sync(fn(rho))
        best = {}
        for name, run in (("device", lambda: _sync(fn(rho))),
                          ("host", lambda: _host_eigh(rho))):
            times = []
            for _ in range(2):
                t = time.perf_counter()
                run()
                times.append(time.perf_counter() - t)
            best[name] = min(times)
        _EIGH_CHOICE[key] = min(best, key=best.get)
    return _EIGH_CHOICE[key]


class _Vector(list):
    """The site arrays of a vector made by a step: on every bond the
    columns beyond min(rank bound, size) are zero"""


class _Recursion:
    """The scaled MPO as arrays, and the step of the recursion on lists of
    site arrays x[a,s,b]."""

    def __init__(self, m, template, kpmmaxm, cutoff, complex_=False,
                 sketch=False):
        """complex_=True keeps complex arrays when the MPO and the template
        are real, for vectors shared with another recursion. sketch=True
        truncates every step by a random sketch (_sketched_step)."""
        self._rng = np.random.default_rng(0) if sketch else None
        from .mpsalgebra import _apply_densitymatrix_legs
        xp = _xp()
        self.n = n = m.length()
        self.kpmmaxm, self.cutoff = int(kpmmaxm), cutoff
        Ks, xs, kl, _, s_in, s_out = _apply_densitymatrix_legs(m, template)
        self.sites = s_in
        w = []
        for j in range(n):
            legs = (([kl[j - 1]] if j > 0 else []) + [s_out[j], s_in[j]]
                    + ([kl[j]] if j < n - 1 else []))
            w.append(Ks[j].transpose_to(legs).reshape(
                kl[j - 1].dim if j > 0 else 1, s_out[j].dim, s_in[j].dim,
                kl[j].dim if j < n - 1 else 1))
        complex_ = complex_ or any(xp.iscomplexobj(t) for t in w) or any(
            xp.iscomplexobj(t.array) for t in xs)
        single = bk.kpm_precision() == "single"
        self.dtype = np.dtype({(False, False): np.float64,
                               (False, True): np.complex128,
                               (True, False): np.float32,
                               (True, True): np.complex64}[single, complex_])
        self._set_mpo(w)
        # the largest rank a bond can have, from the sites on either side
        dims = [s.dim for s in s_in]
        left, right = [1], [1]
        for j in range(n - 1):
            left.append(min(left[-1] * dims[j], 1 << 40))
            right.append(min(right[-1] * dims[n - 1 - j], 1 << 40))
        self.cap = [min(left[j], right[n - j]) for j in range(1, n)]
        self._size = [_size_for(1, self.kpmmaxm)]

    def _set_mpo(self, w):
        """The MPO arrays w[k,o,s,r] and the square of each, formed in
        double and then converted"""
        xp = _xp()
        self.w, self.q = [], []
        for t in w:
            k, o, d, r = t.shape
            q = np.einsum("kosr,lotq->sklrqt", bk.to_host(t),
                          np.conj(bk.to_host(t))).reshape(d * k * k, r * r * d)
            self.w.append(xp.asarray(t).astype(self.dtype))
            self.q.append(xp.asarray(q).astype(self.dtype))

    @property
    def size(self):
        """The padded bond dimension, one for every recursion that shares
        its vectors (share, identity): a vector is padded, and cut back to
        its padding, at the size of the recursion that reads it"""
        return self._size[0]

    @size.setter
    def size(self, value):
        self._size[0] = value

    def share(self, other):
        """Take the padded size of another recursion of the same chain"""
        self._size = other._size
        return self

    def identity(self):
        """The recursion of the identity, whose step is the sum of two
        vectors, at the same size"""
        out = copy.copy(self)
        out._set_mpo([np.eye(t.shape[2])[None, :, :, None] for t in self.w])
        return out

    def arrays(self, psi):
        from .mpsalgebra import _mps_arrays_lpr_device
        xp = _xp()
        x = [xp.asarray(t).astype(self.dtype)
             for t in _mps_arrays_lpr_device(psi)]
        self.size = max(self.size, _size_for(max(t.shape[2] for t in x),
                                             self.kpmmaxm))
        return x

    def mps(self, x):
        """The vector as an MPS with center 1, for the sector projection"""
        from .tensor import ITensor
        from .mpscontainer import MPS
        n = self.n
        links = [Index(x[j].shape[2], tags="Link,l={}".format(j + 1))
                 for j in range(n - 1)]
        out = []
        for j in range(n):
            legs = (([links[j - 1]] if j > 0 else []) + [self.sites[j]]
                    + ([links[j]] if j < n - 1 else []))
            t = x[j] if bk.is_device() else bk.to_host(x[j])
            out.append(ITensor(legs, t.reshape([i.dim for i in legs])))
        psi = MPS(out)
        psi.center = 1
        return psi

    def _bond(self, j):
        """The padded dimension of the bond on the right of site j: one of
        _EDGE, size/4 and size, the smallest that holds every vector, so
        that the ends of the chain add few shapes. Without size/4 a step
        at 128 is 17% slower on 30 sites (RTX A2000)"""
        need = min(self.cap[j], self.size)
        for s in (min(_EDGE, self.size), self.size // 4):
            if need <= s:
                return s
        return self.size

    def _pad(self, x):
        """x with its bonds at their padded dimensions. A vector made by a
        step loses the zero columns that a smaller size gave it; any other
        is never cut."""
        xp = _xp()
        n = self.n
        if isinstance(x, _Vector):
            x = [t[:self._bond(j - 1) if j > 0 else 1, :,
                   :self._bond(j) if j < n - 1 else 1]
                 if (j > 0 and t.shape[0] > self._bond(j - 1))
                 or (j < n - 1 and t.shape[2] > self._bond(j)) else t
                 for j, t in enumerate(x)]
        dims = ([1] + [max(x[j].shape[2], self._bond(j))
                       for j in range(n - 1)] + [1])
        out = []
        for j, t in enumerate(x):
            da, db = dims[j] - t.shape[0], dims[j + 1] - t.shape[2]
            out.append(xp.pad(t, ((0, da), (0, 0), (0, db))) if da or db else t)
        return out

    def step(self, x, y, alpha, beta):
        """alpha H x + beta y, truncated to kpmmaxm and the cutoff"""
        while True:
            try:
                return self._step(self._pad(x), self._pad(y), alpha, beta)
            except _Grow as ex:
                self.size = _size_for(ex.args[0], self.kpmmaxm)

    def _sketched_step(self, x, y, alpha, beta):
        """The step by the sketch of sketch.py, at 1.5 times the padded
        bond dimension, and the truncation from there. One eigh per site of
        that size, against one of d times the bond dimension for the
        density matrix, and no environment that grows with the square of
        the MPO bond dimension."""
        from .sketch import sketch_dim, random_states
        n, w = self.n, self.w
        xp = _xp()
        size = sketch_dim(self.size)
        real = np.float32 if self.dtype in (np.float32, np.complex64) else np.float64
        omega = [xp.asarray(random_states(self._rng, size, t.shape[1])
                            .astype(real)) for t in w[:-1]]
        # the samples of each bond: no more than its rank, and than the rows
        # of the QR that makes them a basis
        number = [min(size, c) for c in self.cap]
        for j in range(n - 1, 0, -1):
            right = number[j] if j < n - 1 else 1
            number[j - 1] = min(number[j - 1], w[j].shape[1] * right)
        one = xp.ones((1, 1), dtype=self.dtype)
        sk = [(xp.ones((size, 1, 1), self.dtype), xp.ones((size, 1), self.dtype))]
        sketch_site, range_site = _jit(_sketch_site), _jit(_range_site, (7,))
        for j in range(n - 1):
            sk.append(sketch_site(*sk[-1], x[j], w[j], y[j], omega[j]))
        px, py = (alpha * one).reshape(1, 1, 1), beta * one
        out = [None] * n
        for j in range(n - 1, 0, -1):
            out[j], px, py = range_site(x[j], w[j], y[j], px, py, *sk.pop(),
                                        number[j - 1])
        out[0] = _jit(_first_site)(x[0], w[0], y[0], px, py)
        u = env = xp.ones((1, 1), dtype=self.dtype)
        metric, cut = _jit(_metric_site), _jit(_truncate_site)
        for j in range(n - 1):
            t, g = metric(env, u, out[j])
            u = self._truncated_basis(g, j + 1)
            out[j], env = cut(t, g, u)
        out[-1] = _jit(_last_site)(u, out[-1])
        return _Vector(out)

    def _step(self, x, y, alpha, beta):
        if self._rng is not None:
            return self._sketched_step(x, y, alpha, beta)
        n, w = self.n, self.w
        xp = _xp()
        one = xp.ones((1, 1), dtype=self.dtype)
        envs = [(one.reshape(1, 1, 1, 1), one.reshape(1, 1, 1), one)]
        env_site = _jit(_env_site)
        for j in range(n - 1):
            envs.append(env_site(*envs[-1], x[j], w[j], self.q[j], y[j]))
        px, py = (alpha * one).reshape(1, 1, 1), beta * one
        rho_site, cut_site = _jit(_rho_site), _jit(_cut_site, (3, 4, 5))
        out = [None] * n
        for j in range(n - 1, 0, -1):
            rho, hx, yy = rho_site(*envs[j], x[j], w[j], y[j], px, py)
            envs[j] = None
            u = self._truncated_basis(rho, j)
            out[j], px, py = cut_site(hx, yy, u, x[j].shape[0], *w[j].shape[:2])
        out[0] = _jit(_first_site)(x[0], w[0], y[0], px, py)
        return _Vector(out)

    def _truncated_basis(self, rho, j):
        """The kept eigenvectors of rho as columns, padded with zero
        columns to the bond dimension of this bond"""
        dim = rho.shape[0]
        place = _eigh_place(rho) if dim >= self._bond(j - 1) else "host"
        if place == "host":
            values, vectors = _host_eigh(rho)
        else:
            values, vectors = _jit(_eigh_desc)(rho)
            values = bk.to_host(values)
            if not np.all(np.isfinite(values)):
                raise RuntimeError("KPM: the eigh of a density matrix failed "
                                   "on the device")
        keep, _ = _truncate(np.sqrt(np.clip(values, 0.0, None)), self.cutoff,
                            min(dim, self.kpmmaxm, self.cap[j - 1]), 1)
        if keep > self.size:
            raise _Grow(keep)
        pad = self._bond(j - 1)
        if place == "host":
            u = np.zeros((dim, pad), dtype=self.dtype)
            u[:, :keep] = vectors[:, :keep]
            return _xp().asarray(u)
        return _jit(_keep_columns, (2, 3))(vectors, keep, pad, self.dtype)

    def overlap(self, bra, ket):
        """<bra|ket> as a device scalar"""
        bra, ket = self._pad(bra), self._pad(ket)
        env = _xp().ones((1, 1), dtype=self.dtype)
        site = _jit(_overlap_site)
        for p, a in zip(bra, ket):
            env = site(env, p, a)
        return env[0, 0]


def _real_operands(m, vi, vj):
    """The MPO and the vectors with real tensors when the operator and the
    vectors are real (chain._real_mpo, mpsalgebra.real_copy), as they came
    otherwise: complex products cost four times the real ones"""
    from .chain import _real_mpo
    from .mpsalgebra import real_copy
    with bk.real_arithmetic():
        vectors = [None if v is None else real_copy(v) for v in (vi, vj)]
        if vectors[0] is None or (vj is not None and vectors[1] is None):
            return m, vi, vj
        real = _real_mpo(m)
    return (m, vi, vj) if real is None else (real, *vectors)


def moments(m, vi, vj, n, kpmmaxm, cutoff, check, project=None, sketch=False):
    """The Chebyshev moments <vj|T_k(m)|vi>, what chain.py's host
    recursions return: (moments, direct). With vj None the two vectors are
    the same one and two moments are read per step, and direct holds
    <vi|T_k|vi> read directly (the doubling check); otherwise direct is a
    chain.PairGap. check(moment, bound) raises on a diverging recursion, and
    project, when given, projects an MPS in place (a conserved sector).
    sketch=True truncates by a random sketch."""
    m, vi, vj = _real_operands(m, vi, vj)
    rec = _Recursion(m, vi, kpmmaxm, cutoff, sketch=sketch)

    def projected(x):
        if project is None:
            return x
        psi = rec.mps(x)
        project(psi)
        return rec.arrays(psi)

    v0 = rec.arrays(vi)
    w0 = v0 if vj is None else rec.arrays(vj)
    # H|v> outgrows |v>, so the recursion starts one size above it and the
    # kernels of the smaller size are never compiled
    rec.size = _size_for(rec.size + 1, rec.kpmmaxm)
    am, a = v0, projected(rec.step(v0, v0, 1.0, 0.0))
    norm = bk.scalar(rec.overlap(v0, v0)).real
    if vj is not None:
        norm = np.sqrt(abs(norm * bk.scalar(rec.overlap(w0, w0)).real))
    bound = abs(norm)
    mu0, mu1 = bk.scalar(rec.overlap(w0, v0)), bk.scalar(rec.overlap(w0, a))
    out, direct = [mu0, mu1], [mu0, mu1]
    if vj is not None:
        from .chain import PairGap
        direct = PairGap(bk.scalar(rec.overlap(v0, v0)), n)

    def judge(x): # x has center 1, so its norm is the one of its first tensor
        direct.add(x, lambda y: bk.scalar(rec.overlap(v0, y)),
                   lambda y: bk.scalar(_jit(_norm2)(y[0])))
    if vj is not None:
        judge(a)
    for _ in range(n // 2 if vj is None else n):
        ap = projected(rec.step(a, am, 2.0, -1.0))
        if vj is None:
            # a has center 1, so its norm is the one of its first tensor
            aa = _jit(_norm2)(a[0])
            new = (2.0 * bk.scalar(aa) - mu0,
                   2.0 * bk.scalar(rec.overlap(a, ap)) - mu1)
            direct.append(bk.scalar(rec.overlap(v0, ap)))
        else:
            new = (bk.scalar(rec.overlap(w0, ap)),)
            judge(ap)
        for mu in new:
            out.append(mu)
            check(mu, bound)
        am, a = a, ap
    return out, direct


def nh_moments(hs, hsd, wfa, wfb, n, kpmmaxm, cutoff, sketch=False,
               project=None):
    """The moments of the non-Hermitian KPM, those of chain.py's
    Chain.nhkpm_moments, with one density-matrix pass per sum: four
    H x - y steps and one sum of two vectors per moment, against four
    applies and five sums on the host. hs and hsd are the MPOs of the
    scaled operator and of its adjoint.

    The scaled operator (z - H)/E_max is complex, so the kernels are too.
    This recursion has no doubling identity to check its moments with, so
    nothing flags an error of backend.set_kpm_precision("single") here; on
    30 sites at kpmmaxm=128 and 60 moments they moved by 2.6e-5 of the
    largest one, and by 1e-4 with the sketch
    (docs/gpu_cpu_performance.md). project, when given, projects an MPS in
    place (a conserved sector), as in moments()."""
    op = _Recursion(hs, wfa, kpmmaxm, cutoff, complex_=True, sketch=sketch)
    adj = _Recursion(hsd, wfa, kpmmaxm, cutoff, complex_=True,
                     sketch=sketch).share(op)
    add = op.identity()

    def step(rec, *args):
        x = rec.step(*args)
        if project is None:
            return x
        psi = op.mps(x)
        project(psi)
        return op.arrays(psi)
    v, w = op.arrays(wfa), op.arrays(wfb)
    op.size = _size_for(op.size + 1, op.kpmmaxm)
    alpha0 = step(adj, v, v, 1.0, 0.0)
    alpha1 = step(op, alpha0, v, 2.0, -1.0)
    vn0, vn1 = v, step(op, v, v, 2.0, 0.0)
    mu = [bk.scalar(op.overlap(w, vn0))]
    for _ in range(1, n):
        alpha0 = step(adj, alpha1, alpha0, 2.0, -1.0)
        t = step(adj, vn1, vn0, 2.0, -1.0)
        vn0 = step(add, alpha1, t, 2.0, 1.0)
        alpha1 = step(op, alpha0, alpha1, 2.0, -1.0)
        vn1 = step(op, vn0, vn1, 2.0, -1.0)
        mu.append(bk.scalar(op.overlap(w, vn0)))
    return mu
