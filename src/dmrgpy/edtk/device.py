"""Where the sparse exact-diagonalization routes run: on the host with
SciPy (the default) or on a GPU through JAX.

    from dmrgpy.edtk import device
    device.set_backend("jax")      # "numpy", the default, goes back

The switch is global and separate from pyitensor's
(`pyitensor.backend.set_backend`), so ED can run on the card while the
pure-Python MPS backend stays on the CPU. Three routes move, and only
for a Hermitian matrix of dimension MIN_DIM or more:

* the Chebyshev moments of the ED KPM (`algebra/kpm.py`'s
  get_moments_vivj, the dynamical correlator and the distribution);
* the Krylov solve inside each round of `algebra._deflated_lowest_hermitian`
  (ground and excited states, and the top of the spectrum the KPM window
  needs); the deflation, the acceptance of a level and the residual check
  around it stay on the host and are the same code on both routes;
* the real-time step of `edtk/tdtk.py` (`expm_multiply` on the host,
  a Chebyshev expansion here).

These are products of a sparse matrix with a vector, limited by memory
bandwidth rather than by double-precision arithmetic, so a consumer card
with slow float64 gains too. Everything is float64 or complex128; the
switch raises when JAX cannot give double precision. A non-Hermitian
matrix stays on the host and warns once (`_warn_host`). Below MIN_DIM the
host is used without a word: the answer is the same to rounding, and a
small matrix costs more in compilation (one per shape) than it gains.

The matrix is passed to every jitted kernel as an argument, never
captured: a captured matrix is a constant to XLA, which then spends
minutes folding it (measured 3 minutes at dimension 2^20).
"""
import warnings
import numpy as np

_NAME = "numpy"
_JAX = None
_KERNELS = {}
_WARNED = set()

# The smallest dimension sent to the device. At 2^10 the device loses to
# one CPU core (dispatch and compilation), at 2^14 it already wins by 3
# on the KPM loop (RTX A2000, 2026-12-09).
MIN_DIM = 1 << 12

# Thick-restart Lanczos of lowest_hermitian: the Krylov basis size, and
# the number of restarts before the round goes back to ARPACK with a
# warning.
LANCZOS_MIN_BASIS = 40
LANCZOS_MAX_RESTARTS = 5000


def set_backend(name):
    """Select where the sparse ED routes run: "numpy" (the host, the
    default) or "jax". Raises rather than falling back: a GPU run that
    quietly became a CPU run is a timing that lies."""
    global _NAME, _JAX
    if name == "numpy":
        _NAME = "numpy"
        return
    if name != "jax":
        raise ValueError("unknown ED device backend %r: use 'numpy' or "
                         "'jax'" % (name,))
    try:
        import jax
    except ImportError as err:
        raise ImportError("device.set_backend('jax') needs the jax "
                          "package") from err
    jax.config.update("jax_enable_x64", True)
    if jax.numpy.zeros(1).dtype != np.float64:
        raise RuntimeError("jax does not give float64 arrays; ED needs "
                           "double precision")
    _JAX = jax
    _NAME = "jax"


def get_backend():
    """The active name, "numpy" or "jax"."""
    return _NAME


def device_info():
    if _NAME == "numpy":
        return "numpy (host)"
    return "jax: %s" % ", ".join(str(d) for d in _JAX.devices())


def on_device(dim):
    """Whether a matrix of this dimension goes to the device."""
    return _NAME == "jax" and dim >= MIN_DIM


def _warn_host(what):
    """Warn once per route that it stays on the host with the switch on."""
    if _NAME != "jax" or what in _WARNED:
        return
    _WARNED.add(what)
    warnings.warn("%s runs on the host: the ED device switch "
                  "(dmrgpy.edtk.device.set_backend('jax')) covers Hermitian "
                  "matrices only" % what, RuntimeWarning, stacklevel=3)


def upload(h, dtype):
    """A SciPy sparse matrix as a device BCSR matrix of this dtype."""
    import scipy.sparse as sp
    from jax.experimental import sparse as jsp
    h = sp.csr_matrix(h, dtype=dtype)
    h.sort_indices()
    out = jsp.BCSR.from_scipy_sparse(h)
    assert out.dtype == dtype
    return out


def _kernels():
    if _KERNELS:
        return _KERNELS
    import functools
    jax = _JAX
    jnp = jax.numpy
    lax = jax.lax

    @functools.partial(jax.jit, static_argnums=3)
    def kpm(M, vi, vj, n):
        """mu_k = <vj|T_k(M)|vi>, k < n, by the same recursion as the
        host loop (kpm.get_moments_vivj_python)."""
        a0 = vi
        a1 = M @ vi
        mus = jnp.zeros(n, jnp.complex128)
        mus = mus.at[0].set(jnp.vdot(vj, a0)).at[1].set(jnp.vdot(vj, a1))

        def body(k, c):
            am, a, mus = c
            ap = 2. * (M @ a) - am
            return a, ap, mus.at[k].set(jnp.vdot(vj, ap))
        return lax.fori_loop(2, n, body, (a0, a1, mus))[2]

    @jax.jit
    def expand(M, V, sigma, Q, C, p):
        """Lanczos steps p..m-1 of A = P M P + sigma V V^dag, P = 1-V V^dag
        (V may carry zero columns, which leave A unchanged). Q holds m+1
        columns, the ones above p zero on entry; C[:, j] collects the
        Gram-Schmidt coefficients Q^dag A q_j, and C[j+1, j] the norm of
        what is left. Two passes of classical Gram-Schmidt against the
        whole basis keep Q orthonormal to rounding."""
        m = C.shape[1]

        def A(x):
            c = V.conj().T @ x
            y = M @ (x - V @ c)
            y = y - V @ (V.conj().T @ y)
            return y + sigma * (V @ c)

        def body(j, carry):
            Q, C = carry
            q = lax.dynamic_index_in_dim(Q, j, axis=1, keepdims=False)
            w = A(q)
            c1 = Q.conj().T @ w
            w = w - Q @ c1
            c2 = Q.conj().T @ w
            w = w - Q @ c2
            beta = jnp.linalg.norm(w)
            qn = jnp.where(beta > 0, w / jnp.where(beta > 0, beta, 1.), 0.)
            Q = lax.dynamic_update_index_in_dim(Q, qn, j + 1, axis=1)
            col = (c1 + c2).at[j + 1].set(beta)
            C = lax.dynamic_update_index_in_dim(C, col, j, axis=1)
            return Q, C
        return lax.fori_loop(p, m, body, (Q, C))

    @jax.jit
    def restart(Q, Y):
        """Keep the Ritz vectors Q Y as the first columns, the residual
        direction after them, and zero the rest."""
        m = Q.shape[1] - 1
        p = Y.shape[1]
        X = Q[:, :m] @ Y
        Qn = jnp.zeros_like(Q)
        Qn = Qn.at[:, :p].set(X).at[:, p].set(Q[:, m])
        return Qn

    @jax.jit
    def ritz(Q, Y):
        return Q[:, :Y.shape[0]] @ Y

    @jax.jit
    def chebyshev(M, w, coef, centre, radius):
        """sum_k coef[k] T_k((M-centre)/radius) w."""
        def B(x):
            return (M @ x - centre * x) / radius
        t0 = w
        t1 = B(w)
        acc = coef[0] * t0 + coef[1] * t1

        def body(k, c):
            tm, t, acc = c
            tp = 2. * B(t) - tm
            return t, tp, acc + coef[k] * tp
        return lax.fori_loop(2, coef.shape[0], body, (t0, t1, acc))[2]

    _KERNELS.update(kpm=kpm, expand=expand, restart=restart, ritz=ritz,
                    chebyshev=chebyshev)
    return _KERNELS


def kpm_moments(m, vi, vj, n):
    """The n Chebyshev moments <vj|T_k(m)|vi> on the device, as a host
    complex128 array, checked against the same bound as the host loop
    (kpm.check_kpm_moment). The check runs after the loop on the whole
    array, and a moment that is not finite also fails it, since a
    diverging recursion overflows to nan and abs(nan) > bound is False."""
    from ..algebra import kpm as kpmmod
    jnp = _JAX.numpy
    M = upload(m, np.complex128)
    vi = np.asarray(vi, dtype=np.complex128).reshape(-1)
    vj = np.asarray(vj, dtype=np.complex128).reshape(-1)
    bound = np.sqrt(np.abs(np.vdot(vi, vi).real * np.vdot(vj, vj).real))
    mus = np.asarray(_kernels()["kpm"](M, jnp.asarray(vi), jnp.asarray(vj),
                                        int(n)))
    assert mus.dtype == np.complex128
    bad = ~np.isfinite(mus[1:]) | (
        np.abs(mus[1:]) > kpmmod.KPM_MOMENT_BOUND_FACTOR * bound)
    if np.any(bad):
        raise RuntimeError(kpmmod.KPM_DIVERGENCE_MESSAGE)
    return mus


def lowest_hermitian(M, V, sigma, k, dtype, eigsh_fallback):
    """The k lowest eigenpairs of A = P M P + sigma V V^dag on the device,
    by a thick-restart Lanczos with full reorthogonalization, returned on
    the host as eigsh returns them, (values, (dim,k) vectors).

    M is a device matrix (upload), V a host (dim, nv) array whose zero
    columns do nothing. The stop is the Ritz residual |beta y_m| of every
    wanted pair at most eps times the spectral extent of T, max_j|theta_j|,
    the rounding floor of the residual. A stop relative to the level's own
    |theta_i| (ARPACK's at tol=0, floored at eps^(2/3)) cannot be reached
    for a level near zero: the AKLT chain (E0=0) ran the whole restart
    budget, about 200 s against 0.09 s on the host, before the fallback
    (2026-12-10 audit). When LANCZOS_MAX_RESTARTS is spent the round is
    handed to eigsh_fallback() with a warning."""
    jnp = _JAX.numpy
    K = _kernels()
    dim = M.shape[0]
    m = min(max(2 * k + 20, LANCZOS_MIN_BASIS), dim - 1)
    keep = min(k + max((m - k) // 2, 1), m - 1)
    rdtype = np.float64
    eps = np.finfo(rdtype).eps
    rng = np.random.default_rng()
    q0 = rng.standard_normal(dim)
    if dtype == np.complex128:
        q0 = q0 + 1j * rng.standard_normal(dim)
    q0 = (q0 / np.linalg.norm(q0)).astype(dtype)
    Q = jnp.zeros((dim, m + 1), dtype).at[:, 0].set(jnp.asarray(q0))
    Vd = jnp.asarray(np.asarray(V, dtype=dtype))
    sg = jnp.asarray(float(sigma), dtype=rdtype)
    T = np.zeros((m, m), dtype)
    p = 0
    for _ in range(LANCZOS_MAX_RESTARTS):
        Q, C = K["expand"](M, Vd, sg, Q, jnp.zeros((m + 1, m), dtype), p)
        C = np.asarray(C)
        for j in range(p, m):
            T[:j + 1, j] = C[:j + 1, j]
            T[j, :j] = np.conjugate(C[:j, j])
        T[np.diag_indices(m)] = T.diagonal().real
        theta, Y = np.linalg.eigh(T)
        beta = abs(C[m, m - 1])
        res = beta * np.abs(Y[m - 1, :k])
        if np.all(res <= eps * np.max(np.abs(theta))):
            X = np.asarray(K["ritz"](Q, jnp.asarray(Y[:, :k])))
            return theta[:k], X
        Q = K["restart"](Q, jnp.asarray(Y[:, :keep]))
        T = np.zeros((m, m), dtype)
        T[:keep, :keep] = np.diag(theta[:keep])
        p = keep
    warnings.warn("device Lanczos: %d restarts without convergence, this "
                  "round goes back to ARPACK" % LANCZOS_MAX_RESTARTS,
                  RuntimeWarning, stacklevel=2)
    return eigsh_fallback()


def _gershgorin(h):
    """An interval holding the spectrum of the Hermitian h: (centre,
    half-width) of [min(d-r), max(d+r)], d the diagonal and r the sum of
    the moduli of the other entries of each row. A constant offset moves
    the centre and leaves the width, so the expansion below does not grow
    with it."""
    d = np.real(h.diagonal())
    r = np.asarray(abs(h).sum(axis=1)).reshape(-1) - np.abs(h.diagonal())
    lo, hi = float(np.min(d - r)), float(np.max(d + r))
    return 0.5 * (lo + hi), max(0.5 * (hi - lo), 0.)


def _bessel_coefficients(x):
    """Chebyshev coefficients of e^{i x y} on y in [-1,1]
    (Jacobi-Anger): J_0(x), then 2 i^k J_k(x), cut where every further
    |J_k(x)| is below 1e-18; past k > x the Bessel functions fall faster
    than geometrically, so the tail is at rounding."""
    from scipy.special import jv
    x = abs(x)
    nmin = int(np.ceil(x)) + 2
    k = nmin
    while abs(jv(k, x)) > 1e-18 or k < nmin:
        k += 1
    ks = np.arange(k + 2)
    coef = 2. * (1j ** ks) * jv(ks, x)
    coef[0] = jv(0, x)
    return coef


class Stepper:
    """w -> e^{+i t h} w on the device, for one fixed Hermitian h and t:
    the matrix is uploaded once and every step reuses it. A Chebyshev
    expansion in (h-centre)/radius over the Gershgorin interval, with the
    phase e^{i t centre} taken out exactly."""

    def __init__(self, h, t):
        jnp = _JAX.numpy
        centre, radius = _gershgorin(h)
        self.n = h.shape[0]
        self.phase = np.exp(1j * t * centre)
        if radius == 0.:  # h is centre times the identity
            radius = 1.
            coef = np.array([1., 0.], dtype=np.complex128)
        else:
            coef = _bessel_coefficients(t * radius)
            if t < 0:  # J_k(-x) = (-1)^k J_k(x)
                coef = coef * (-1.) ** np.arange(coef.size)
        self.M = upload(h, np.complex128)
        self.coef = jnp.asarray(coef)
        self.centre = jnp.asarray(centre)
        self.radius = jnp.asarray(radius)

    def __call__(self, w):
        jnp = _JAX.numpy
        w = np.asarray(w, dtype=np.complex128)
        shape = w.shape
        out = _kernels()["chebyshev"](self.M, jnp.asarray(w.reshape(-1)),
                                      self.coef, self.centre, self.radius)
        return (self.phase * np.asarray(out)).reshape(shape)
