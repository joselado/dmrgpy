"""Which array library pyitensor's ITensors are made of: NumPy (the
default, and the only one before this module existed) or JAX, so the whole
engine can run on a GPU.

Design, and why it is this small
-------------------------------
The port needed exactly one property to be cheap: **arrays must stay on
the device**. Phase 0 of docs/pyitensor_gpu_port_plan.md measured, on an
NVIDIA H200, that a single host->device->host round trip for one
theta-sized array costs *more* than the two-site matvec it would feed
(22.0 ms vs 8.3 ms at chi=1024). Anything that converts per call loses
however fast the device is -- which is precisely why the pre-existing
per-call JAX path in kernels.py made GPU runs 5-11x *slower*.

So there is exactly one conversion point in the whole engine:
ITensor.__init__ (via asarray below). Everything built from a converted
array stays on the device, because every operation pyitensor performs on
tensor data is either an ndarray *method* (`.transpose`, `.reshape`,
`.conj`, `@`, arithmetic operators) -- which NumPy and JAX both provide
with identical semantics -- or one of the handful of free functions
routed through this module. That is why the diff for this port is small:
most of tensor.py never needed a namespace at all.

Host round trips are confined to three places, all of them O(1) or
O(chi) rather than O(chi^2):

* `scalar()` -- an energy, an overlap, a Lanczos alpha/beta;
* `to_host()` on a singular-value vector, so svd.py's truncation rule
  (a cumulative sum plus data-dependent branching, worthless on a device)
  runs on the host;
* measurement results on their way back to Python.

The dispatch floor, and the two knobs that fight it
--------------------------------------------------
Eager array operations carry a per-call dispatch floor -- measured at
~0.35 ms for eager jnp on the H200, versus ~0.07 ms for the same kernel
under `jax.jit`. That floor is why the device cannot win at small bond
dimension no matter how fast it is: a KPM run at kpmmaxm=40 issues ~20k
operations, so ~7 s of pure dispatch against a 5.8 s CPU baseline. It
amortizes away as chi grows (at kpmmaxm=160 the same dispatch is ~7% of a
103 s CPU run), which is the large-bond-dimension story the rest of the
port tells.

Two knobs lower that floor, and they only work together:

* `set_pad_bonds(K)` freezes every MPS bond at K, so the engine stops
  minting a fresh array shape every time a bond dimension changes;
* `set_jit()` + `jit()` fuse the hot composites -- a contraction's
  transpose+reshape+matmul, svd()'s Gram+eigh, a Lanczos reorthogonal-
  ization -- into a single XLA kernel each, so one dispatch replaces
  three to thirty.

`jax.jit` retraces per input shape (the same trap kernels.py's numba
section describes with the same cause), which is exactly what padding
removes; and padding on its own only reduces how many *eager* kernels get
compiled, it does not reduce how many get *dispatched*. Hence the default
`set_jit("auto")`: jit turns itself on precisely when `set_pad_bonds` has
made it safe, and stays off otherwise. Either can be forced.

Usage
-----
    from dmrgpy.pyitensor import backend
    backend.set_backend("jax")      # or "numpy" (default)
    print(backend.device_info())

Switch before building a chain: existing ITensors keep whatever array
type they were made with, and mixing the two in one contraction is not
supported (it would silently transfer per call, the exact thing this
module exists to avoid).
"""

import contextlib

import numpy as np

_NAME = "numpy"
_XP = np
_JAX = None


def set_backend(name):
    """Select the array library for arrays created from now on. "numpy"
    (default) or "jax". Raises rather than falling back silently -- a
    GPU run that quietly became a CPU run is a benchmark that lies."""
    global _NAME, _XP, _JAX, _SETROW
    _JIT_CACHE.clear()
    _SETROW = None   # jitted wrappers are bound to one array library
    if name == "numpy":
        _NAME, _XP, _JAX = "numpy", np, None
        return _NAME
    if name == "jax":
        import jax
        # Must precede the first array: JAX silently makes everything
        # complex64 otherwise, and this engine is complex128 throughout.
        jax.config.update("jax_enable_x64", True)
        import jax.numpy as jnp
        _NAME, _XP, _JAX = "jax", jnp, jax
        return _NAME
    raise ValueError("unknown pyitensor backend %r (have: numpy, jax)" % name)


def backend_name():
    return _NAME


def xp():
    """The active array namespace. Resolve once per function, never per
    element -- this is a global lookup on a hot path otherwise."""
    return _XP


def is_device():
    """True when arrays live somewhere a host pointer cannot reach."""
    return _NAME != "numpy"


@contextlib.contextmanager
def host():
    """Run a block on NumPy whatever the backend: for a small step of a
    device method that costs less on the host than a kernel compiled for
    every new shape on the card (the gauge sweeps of TASK). Arrays made
    inside are NumPy arrays; the caller moves what it keeps to the device
    after the block."""
    global _NAME, _XP
    saved = (_NAME, _XP)
    _NAME, _XP = "numpy", np
    try:
        yield
    finally:
        _NAME, _XP = saved


def device_info():
    if _NAME == "numpy":
        return "numpy (host)"
    return "jax: %s" % ", ".join(str(d) for d in _JAX.devices())


# Inside real_arithmetic() a real array stays real (float64) instead of
# being made complex. Only the variational solves of a real Hamiltonian from
# a real start turn it on (Chain.gs_energy), where every array the sweep
# makes is real by construction, so nothing complex is ever written into a
# real store there; everywhere else the engine stays complex128 as before.
_REAL_OK = False


class real_arithmetic:
    """Context manager: keep real arrays real in asarray() while it is
    active. A sweep of a real H from a real state then runs in float64,
    about twice as fast as in complex128 (60-site Heisenberg chain at
    maxm=128: 33.3 s to 15.1 s, the same energy to 1e-12)."""

    def __init__(self, on=True):
        self.on = bool(on)

    def __enter__(self):
        global _REAL_OK
        self._prev = _REAL_OK
        _REAL_OK = self.on
        return self

    def __exit__(self, *exc):
        global _REAL_OK
        _REAL_OK = self._prev
        return False


def real_ok():
    return _REAL_OK


def asarray(a):
    """The single conversion point of the whole engine (ITensor.__init__).
    A host array becomes a device array here and stays there; a device
    array passes through untouched. Everything is complex128, except a
    real array inside real_arithmetic(), which stays float64."""
    if _REAL_OK:
        dt = getattr(a, "dtype", None)
        if dt is None:
            a = np.asarray(a)
            dt = a.dtype
        if not np.issubdtype(dt, np.complexfloating):
            return _XP.asarray(a, dtype=np.float64)
    return _XP.asarray(a, dtype=complex)


def zeros(shape):
    return _XP.zeros(shape, dtype=complex)


def zeros_for(shape, arrays):
    """A zero store for the values of `arrays`: float64 inside
    real_arithmetic() when every one of them is real, complex128 otherwise,
    so a complex value is never written into a real store."""
    if _REAL_OK and not any(_XP.iscomplexobj(a) for a in arrays):
        return _XP.zeros(shape, dtype=np.float64)
    return _XP.zeros(shape, dtype=complex)


def eye(n):
    return _XP.eye(n, dtype=complex)


def to_host(a):
    """Device -> host. Every call is a synchronization point, so keep them
    O(chi) or smaller; see this module's docstring."""
    return np.asarray(a)


def scalar(a):
    """One number back to Python (energy, overlap, Lanczos coefficient)."""
    return complex(np.asarray(a))


def setblock(arr, idx, value):
    """arr[idx] = value, functionally.

    NumPy assigns in place and returns the same buffer; JAX arrays are
    immutable, so this returns a *new* array via .at[].set(). Callers must
    therefore use the return value rather than relying on mutation --
    mpsalgebra.py's direct-sum construction is the only place in the
    engine that needs it."""
    if _NAME == "numpy":
        arr[idx] = value
        return arr
    return arr.at[idx].set(value)


_SETROW = None


def setrow(arr, i, value):
    """arr[i] = value on a preallocated (rows, N) store, returning the
    array to use from now on.

    In place on NumPy. On JAX `setblock`'s `.at[].set()` would allocate a
    second store per write, which for a Krylov basis of a few hundred
    tangent vectors (task.py) doubles a peak that is already tens of GB;
    here the update is jitted with the store donated, so XLA writes the
    row into the same buffer on a device that supports donation (GPU, TPU;
    the CPU backend copies and JAX warns). The row index is traced, so
    there is one compilation per store shape, not one per row. The caller
    must drop every other reference to `arr`, a donated buffer is invalid
    afterwards."""
    global _SETROW
    if _NAME == "numpy":
        arr[i] = value
        return arr
    if _SETROW is None:
        _SETROW = _JAX.jit(lambda a, k, v: a.at[k].set(v.astype(a.dtype)),
                           donate_argnums=(0,))
    return _SETROW(arr, i, value)


_ROWS_FN = {}
# Bytes of store read per chunk by row_overlaps/project_rows on JAX.
_ROWS_CHUNK_BYTES = 1 << 28


def _rows_chunked(store, w, count, subtract):
    """The JAX path of row_overlaps/project_rows: one jitted loop over row
    chunks of the store, stopping at `count`, so that no product ever takes
    the whole store as an operand. On a 606 x 4.29e6 complex Krylov store
    (41.6 GB, a ten-cell TASK run on an 80 GB card) the eager
    `w - (Q @ w*)^* @ Q` failed allocating exactly one more store; a chunk
    bounds any such copy at _ROWS_CHUNK_BYTES, and the zero rows above
    `count` of a preallocated store are not read at all. A chunk that would
    run past the end is moved back to fit and its repeated rows are masked
    out, since dynamic_slice clamps rather than pads."""
    rows, N = store.shape
    if rows == 0:
        return _XP.zeros(0, _XP.result_type(store.dtype, w.dtype)), w
    chunk = int(max(1, min(rows, _ROWS_CHUNK_BYTES // max(1, N * store.dtype.itemsize))))
    key = (chunk, subtract)
    if key not in _ROWS_FN:
        jnp, lax = _XP, _JAX.lax

        def fn(store, w, count):
            rows, N = store.shape
            nch = (count + chunk - 1) // chunk
            wc = w.conj()

            def block(k):
                start = k * chunk
                s = jnp.minimum(start, rows - chunk)
                Qk = lax.dynamic_slice(store, (s, 0), (chunk, N))
                idx = s + jnp.arange(chunk)
                return Qk, idx, (idx >= start) & (idx < count)

            dtype = jnp.result_type(store.dtype, w.dtype)

            def overlaps(k, c):
                Qk, idx, valid = block(k)
                ck = jnp.where(valid, (Qk @ wc).conj(), 0)
                return c.at[idx].add(ck.astype(dtype))

            c = lax.fori_loop(0, nch, overlaps, jnp.zeros(rows, dtype))
            if not subtract:
                return c, w

            def remove(k, v):
                Qk, idx, valid = block(k)
                return v - jnp.where(valid, c[idx], 0) @ Qk

            return c, lax.fori_loop(0, nch, remove, w.astype(dtype))

        _ROWS_FN[key] = _JAX.jit(fn)
    return _ROWS_FN[key](store, w, count)


def row_overlaps(store, w, count):
    """The overlaps <q_i|w> with the first `count` rows q_i of a (rows, N)
    store, as an array of length `count` on NumPy and of length `rows` on
    JAX (zero from `count` on). See _rows_chunked for why the JAX path
    walks the store in chunks."""
    if _NAME == "numpy":
        Q = store[:count]
        if np.iscomplexobj(w) and not np.iscomplexobj(Q):
            # a real store times a complex vector makes NumPy copy the
            # whole store as complex (measured: twice its size at peak)
            return Q @ w.real + 1j * (Q @ w.imag)
        return (Q @ w.conj()).conj()
    return _rows_chunked(store, w, count, False)[0]


def project_rows(store, w, count):
    """(c, w - sum_i c_i q_i) with c_i = <q_i|w> over the first `count`
    rows of a (rows, N) store of orthonormal rows: one classical
    Gram-Schmidt pass, c as in row_overlaps."""
    if _NAME == "numpy":
        Q = store[:count]
        if np.iscomplexobj(w) and not np.iscomplexobj(Q):
            c = Q @ w.real + 1j * (Q @ w.imag)  # no complex copy of Q
            return c, w - (c.real @ Q + 1j * (c.imag @ Q))
        c = (Q @ w.conj()).conj()
        return c, w - c @ Q
    return _rows_chunked(store, w, count, True)


def project_rows_many(store, W, count):
    """project_rows on every row w_k of a (p, N) stack W at once: (C,
    W - C Q) with C[k, i] = <q_i|w_k> over the first `count` rows q_i of
    the store, C of shape (p, count) on NumPy and (p, rows) on JAX (zero
    from `count` on, as row_overlaps). It is one classical Gram-Schmidt
    pass for each row, the same arithmetic as p calls of project_rows
    up to the order of the sums.

    On NumPy the pass is two matrix products, each reading the store once
    for the whole stack: p calls of project_rows read it 2p times, and a
    block Krylov step of TASK on a long head is bound by that reading, not
    by the flops. A real store meets a complex stack by its real and
    imaginary parts, made contiguous so that the products go to BLAS,
    never by a complex copy of the store. On JAX the rows go one by one
    through the chunked loop of project_rows, which bounds every copy of
    the store."""
    p = W.shape[0]
    if _NAME == "numpy":
        Q = store[:count]
        if count == 0:
            return np.zeros((p, 0), dtype=np.result_type(store.dtype,
                                                         W.dtype)), W
        if np.iscomplexobj(W) and not np.iscomplexobj(Q):
            Qt = Q.T
            C = (np.ascontiguousarray(W.real) @ Qt
                 + 1j * (np.ascontiguousarray(W.imag) @ Qt))
            return C, W - (np.ascontiguousarray(C.real) @ Q
                           + 1j * (np.ascontiguousarray(C.imag) @ Q))
        if np.iscomplexobj(Q):
            C = (W.conj() @ Q.T).conj()
        else:
            C = W @ Q.T
        return C, W - C @ Q
    out = [_rows_chunked(store, W[k], count, True) for k in range(p)]
    return (_XP.stack([c for c, _ in out]),
            _XP.stack([w for _, w in out]))


_PAD_BONDS = None


def set_pad_bonds(dim):
    """Pad every MPS bond produced by svd() up to exactly `dim` with zero
    singular values (None = off, the default and the historical behavior).

    This exists for one reason: XLA compiles a kernel per distinct
    (operation, shape), and DMRG/KPM mint a new shape every time a bond
    dimension changes. Measured on CPU at n=6/maxm=20, a single
    ground-state solve triggered 672 compilations costing 18.4 s of a
    29.1 s run. Freezing every bond at one dimension collapses that shape
    zoo to a single entry per operation, so each kernel is compiled once
    and every later call reuses it.

    It is exact, not an approximation. The padding appends *zero*
    singular values and zero vectors after the truncation has already
    chosen what to keep, so the represented state is unchanged: the extra
    columns of U and rows of V contract to zero in the state and in every
    overlap or expectation value built from it (but see the one-site TDVP
    paragraph below for an algorithm they are not inert for). It is not
    free, though -- near the chain edges the true bond dimension is
    2, 4, 8, ... and padding those up to `dim` does arithmetic on blocks
    that are known to be zero. On a device that trade is usually worth it
    (uniform shapes, one compile, better occupancy); on the host it is
    pure waste, which is why it is opt-in rather than automatic.

    Padding happens after the factorization, never before, so the Gram
    route's `Vh = (W^dag M) / S` division is only ever taken over the
    singular values that survived truncation -- forcing mindim up to
    `dim` instead would divide by ~0 and push every call into the exact-
    SVD fallback, which is the one primitive a GPU is worst at.

    Exact for the state is not the same as exact for every algorithm run
    on it, and one-site TDVP is where the two part. Its per-site split is
    a QR (svd.py's qr_split), which is not rank-revealing, so it completes
    the padded zero directions into live orthonormal basis vectors that
    the next local evolution then populates: a padded tevol_method=
    "TDVP_GSE" run was one-site TDVP on the bond-dimension-`dim` manifold,
    with the Krylov expansion adding nothing at `dim`=maxm, instead of the
    method it asked for (2026-09-24 audit, finding 16: 0.49 away from the
    unpadded trajectory in <Sz_0>(t) with tdvp_gse_sweeps=0, 4e-6 at the
    default 3). So the one-site route is exempted, the way the MPO is (see
    pad_bonds_suspended): chain.py's quench_tdvp_gse/
    evolve_and_measure_tdvp_gse strip the padded zeros from the evolved
    state once at trajectory entry, and Chain.global_subspace_expand and
    every one-site step run with padding suspended. The strip keys on the
    state rather than on this flag, so a state padded earlier and evolved
    after the flag was cleared, or inside pad_bonds_suspended(), is
    stripped too, while with the flag off a state with no zero singular
    value is left bit for bit as it is (2026-09-24b audit, finding 18).
    The padded run then
    follows the unpadded one, to roundoff without expansion and to ~1e-7
    with it (the expansion's truncation sees the two runs' different
    gauges). The price is that the one-site route gets no frozen shapes
    (it never kept them anyway: qr_split un-padded the edge bonds on the
    first step), so under jax with set_jit on it traces once per bond
    dimension it grows through, as an unpadded run does, while the ground
    state before it and the measurements after it keep their padding.
    Chain.tdvp_step(num_center=1), which tdz.py
    drives one step per call, is suspended too but strips nothing, since a
    strip per step would delete the zero-weight directions the expansion
    exists to add; a TDZ run with tdvp_gse_sweeps=0 therefore still starts
    one-site TDVP from the padded state. Two-site TDVP, TEBD, DMRG, KPM
    and every measurement are unaffected by padding to roundoff, measured.
    """
    global _PAD_BONDS
    _PAD_BONDS = int(dim) if dim else None
    return _PAD_BONDS


def pad_bonds():
    return _PAD_BONDS


@contextlib.contextmanager
def pad_bonds_suspended(suspend=True):
    """Run a block with `set_pad_bonds` temporarily off.

    Padding exists to stop the engine minting a fresh array shape every
    time a bond dimension changes. An *operator's* bonds never change:
    the Hamiltonian MPO is built once and its shape is the same on every
    sweep, so padding buys nothing there and costs a great deal --
    measured on a 12-site next-nearest-neighbour spin chain,
    `set_pad_bonds(60)` took the Hamiltonian MPO from bond dimension 8 to
    60, i.e. 7.5x the MPO bond `w` that the two-site matvec's dominant
    O(chi^3 d^2 w) term is linear in, and that every environment tensor
    carries. On a 6 GB GTX 1060 that turned a padded ground state at
    maxm=60 into a 1.77 GiB allocation the card could not serve, so XLA
    fell back to a slower plan and the solve never finished; the same
    padding on an H200 is only an invisible constant factor, which is why
    it survived the original port. `mpscontainer._Chain` uses this so MPS
    bonds are still padded (they do vary, which is the whole point) while
    MPO bonds are not.
    """
    global _PAD_BONDS
    if not suspend:
        yield
        return
    saved = _PAD_BONDS
    _PAD_BONDS = None
    try:
        yield
    finally:
        _PAD_BONDS = saved


_JIT_MODE = "auto"
_JIT_CACHE = {}


def set_jit(mode="auto"):
    """Whether the hot composites registered through `jit()` below are
    compiled with `jax.jit` (True), left eager (False), or decided by
    `set_pad_bonds` ("auto", the default).

    Why "auto" is tied to padding. Jitting a composite replaces three to
    thirty eager dispatches with one, which is the single biggest lever on
    the ~0.35 ms/call floor that keeps a device from winning below
    chi ~ 120-160. But `jax.jit` traces once per distinct input *shape*,
    and DMRG mints a new shape every time a bond dimension changes -- so
    without `set_pad_bonds` the compile cost can exceed everything the
    fusion saves (measured on CPU at n=6/maxm=20: 672 compilations, 18.4 s
    of a 29.1 s run, already in eager mode). Padding collapses that shape
    zoo to one entry per operation, which is exactly the precondition jit
    needs; neither knob is worth much without the other.

    Forcing it is legitimate in both directions: True for a long run at
    fixed bond dimension that never padded (the shapes are stable anyway),
    False to isolate a compile-time effect while benchmarking.

    Never applies to the NumPy backend: `jit()` hands back the plain
    Python function there, so the host path is unchanged and costs one
    global comparison per call."""
    global _JIT_MODE
    if mode not in (True, False, "auto"):
        raise ValueError("set_jit: mode must be True, False or \"auto\", got %r" % (mode,))
    _JIT_MODE = mode
    return _JIT_MODE


def jit_mode():
    return _JIT_MODE


def jit_enabled():
    """Whether `jit()`-registered composites are currently compiled."""
    if _NAME != "jax":
        return False
    if _JIT_MODE == "auto":
        return _PAD_BONDS is not None
    return bool(_JIT_MODE)


def jit(fn, static_argnums=()):
    """Register `fn` as a hot composite: a wrapper that runs it under
    `jax.jit` when jitting is enabled, and calls it directly otherwise.

    The decision is made per call rather than at import, because the
    backend, the padding and the jit mode are all process-wide state a
    caller may change between two chains. That costs one string comparison
    per call -- nothing against a contraction, and *nothing at all* on
    NumPy, which is the path that must not regress.

    `static_argnums` marks the arguments that are shapes/flags rather than
    arrays, so XLA specializes on them instead of trying to trace them.
    They must be hashable (tuples, not lists)."""
    key = (fn, static_argnums)

    def wrapper(*args):
        if _NAME == "jax" and jit_enabled():
            compiled = _JIT_CACHE.get(key)
            if compiled is None:
                compiled = _JAX.jit(fn, static_argnums=static_argnums)
                _JIT_CACHE[key] = compiled
            return compiled(*args)
        return fn(*args)

    wrapper.__name__ = getattr(fn, "__name__", "jitted")
    wrapper.__doc__ = fn.__doc__
    return wrapper


def compilations():
    """How many distinct (function, shape) kernels the jitted composites
    have traced so far -- the number `set_pad_bonds` exists to collapse.
    Returns None when jitting is off. Diagnostic only; benchmarks/gpu/
    reads it to report compile pressure alongside wall time."""
    if not jit_enabled():
        return None
    total = 0
    for compiled in _JIT_CACHE.values():
        try:
            total += compiled._cache_size()
        except Exception:      # private API, version-dependent
            return None
    return total


_KPM_PRECISION = "double"
_KPM_EIGH = "auto"
_KPM_BACKEND = None


def set_kpm_backend(name=None):
    """Run only the KPM recursion under another array library: "jax" keeps
    the chain on NumPy and moves the scaled MPO and the first vectors to
    the device for the recursion (kpmdevice.py), from which only the
    moments come back. None (default) runs it where the engine is
    (set_backend). Raises when JAX is not installed."""
    global _KPM_BACKEND
    if name not in (None, "numpy", "jax"):
        raise ValueError("set_kpm_backend: %r is not None, numpy or jax" % (name,))
    if name == "jax":
        import jax
        jax.config.update("jax_enable_x64", True)
    _KPM_BACKEND = None if name == "numpy" else name
    return _KPM_BACKEND


def kpm_backend():
    """Where the KPM recursion runs: "numpy" or "jax"."""
    return _KPM_BACKEND or _NAME


def set_compile_cache(folder):
    """Keep the kernels that JAX compiles in this folder, so that the next
    process that runs the same shapes on the same card loads them instead
    of compiling. None turns it off. It is JAX's own persistent cache, with
    the lower bound on the compile time of a stored kernel removed, since
    these kernels take about a second each. Call it before the first
    calculation."""
    import jax
    jax.config.update("jax_compilation_cache_dir",
                      None if folder is None else str(folder))
    jax.config.update("jax_persistent_cache_min_compile_time_secs",
                      1.0 if folder is None else 0.0)


def set_kpm_precision(name="double"):
    """The precision of the products of the KPM recursion on a device
    (kpmdevice.py): "double" (default) or "single". Single is for a card
    with slow float64: an RTX A2000 multiplies two 1024 x 1024 matrices 73
    times faster in float32. The eigh of the density matrices stays in
    double, on the host and on the device. A density matrix formed in single
    precision resolves a weight of about 1e-7 of the vector and not 1e-12,
    so the moments carry an error of that origin next to the one of
    kpmmaxm (docs/gpu_cpu_performance.md has both). Only the recursion on
    a device reads it, and the NumPy backend does not."""
    global _KPM_PRECISION
    if name not in ("double", "single"):
        raise ValueError("set_kpm_precision: %r is not double or single" % (name,))
    _KPM_PRECISION = name
    return _KPM_PRECISION


def kpm_precision():
    return _KPM_PRECISION


_TASK_PRECISION = "double"


def set_task_precision(name="double"):
    """The precision of the products of every TASK run through
    nrgmps.task_poles_from_inputs on a device (a cluster head, inline and
    in nrgclustermps.finish_task, nrgmps.task_poles and the TASK of the
    spin route): "double" (default) or "single". Single runs
    the applications of P(H-E0)P in float32 (task.TangentSpace,
    precision="single"), for a card with slow float64; the gauge, the
    environments, the starts, E0, the Krylov store and the projected
    matrix stay in double. Each run then estimates what single precision
    does to the curve it feeds, and warns, naming this setting, when that
    is above a tenth of the tolerance of its Krylov stop. Only a device
    reads it: on NumPy the run is the double one to the bit."""
    global _TASK_PRECISION
    if name not in ("double", "single"):
        raise ValueError("set_task_precision: %r is not double or single"
                         % (name,))
    _TASK_PRECISION = name
    return _TASK_PRECISION


def task_precision():
    return _TASK_PRECISION


def set_kpm_eigh(place="auto"):
    """Where the KPM recursion on a device diagonalizes its density
    matrices: "host", "device", or "auto" (default), which times both once
    per matrix size and keeps the faster."""
    global _KPM_EIGH
    if place not in ("auto", "host", "device"):
        raise ValueError("set_kpm_eigh: %r is not auto, host or device" % (place,))
    _KPM_EIGH = place
    return _KPM_EIGH


def kpm_eigh():
    return _KPM_EIGH


_SKETCH_FACTOR = "host"


def set_sketch_factor(place="host"):
    """Where a sketched sum on a device (sketch.py) makes the QR of its
    samples and the eigh of its Gram matrices: "host" (default) or
    "device". On the RTX A2000, whose float64 is slow, the host is faster
    (a QR of 118 x 59 took 3.3 ms in a kernel against about 0.2 ms on one
    core); a card with fast float64 may not be, so time both there. The
    results agree to rounding."""
    global _SKETCH_FACTOR
    if place not in ("host", "device"):
        raise ValueError("set_sketch_factor: %r is not host or device"
                         % (place,))
    _SKETCH_FACTOR = place
    return _SKETCH_FACTOR


def sketch_factor():
    return _SKETCH_FACTOR


def sync(a):
    """Block until `a` is actually computed. JAX dispatch is asynchronous,
    so any timing that does not call this measures enqueue, not compute."""
    if _NAME == "jax" and a is not None:
        _JAX.block_until_ready(a)
    return a
