"""Where the KPM recursion of itensor_version="julia_live" runs: the CPU
(the default) or an NVIDIA GPU through CUDA.jl.

The switch is global and is set before the first julia_live chain is
built, as the switches of the "python" backend (pyitensor/backend.py) and
of ED (edtk/device.py), which have the same verb:

    from dmrgpy.mpsjulialive import device
    device.set_backend("cuda")    # "cpu", the default, goes back
    print(device.device_info())

Only the Chebyshev recursion moves (kpm_device.jl, reached from
mpsjulialive/dynamics.py's two wrappers through kpm_moments below): the
scaled MPO and the first vectors are copied to the card once, the products
of the recursion run there, and only the moments come back. Each step is
one density-matrix pass over 2 H T_k - T_{k-1}, with one eigh per site,
on the host or on the card, whichever a short timing finds faster
(set_eigh). The same code runs on the CPU when the switch is off, and
kpm.jl's recursion, an apply and then a sum, is the one of a conserved
sector. The ground state, the band edges, the exact first moments and the
sector windows stay on the CPU. set_precision("single") runs the products
in single precision, for a card with slow double precision.

A recursion of a conserved sector stays on the CPU, with a
DeviceFallbackWarning: its block-sparse QN tensors run on the card and
give the same moments, but 7 to 11 times slower than on one CPU core (a
30-site Heisenberg chain at Sz=0 and kpmmaxm 128 took 1148 s on a V100,
warm, against 101 s, and the CPU sector run is also faster than the dense
run on the card, 144 s with real tensors; docs/gpu_cpu_performance.md).
The non-Hermitian KPM (nonhermitian/kpm.py, nhkpm.jl) is not ported either
and warns the same way. The decision keys on whether the MPO carries
quantum numbers, so the in-sector route and the cross-sector route of
kpmsector.py take it alike. If a block-sparse path on the card later beats
the CPU, the rule moves then.

CUDA.jl is not a dependency of dmrgpy, since it is large and useless
without a card. set_backend("cuda") loads it from the Julia environment of
juliacall and raises ImportError when it is not there, with the line that
adds it. The device copy keeps the element type (Float64 or ComplexF64),
unlike CUDA.cu, which makes everything single precision. Scalar indexing
of a device array is turned off (CUDA.allowscalar(false)), so a code path
that would loop over a device array element by element raises instead of
running slowly; the setting is global in Julia and stays after
set_backend("cpu").

Julia's signal handlers. Julia raises segmentation faults on purpose for
its GC safepoints, and with CUDA.jl loaded these reach a process in which
Julia does not handle signals, which is juliacall's default: a 30-site
KPM recursion on a V100 died with "Segmentation fault (core dumped)"
twice, and ran through with PYTHON_JULIACALL_HANDLE_SIGNALS=yes. juliacall
reads the option once, when it is first imported, from
-X juliacall-handle-signals first and from the environment variable
otherwise, and accepts only the exact strings yes and no. So
set_backend("cuda") sets the variable when juliacall is not imported yet
(it is imported lazily, by the first julia_live chain) and neither is
given, accepts an exact yes, and raises RuntimeError for anything else.
Once juliacall runs it reads the value Julia was started with
(juliacall.CONFIG["opt_handle_signals"]) and raises RuntimeError unless it
is yes. The cost is Python's own signal handling: from then on Ctrl-C does
not raise KeyboardInterrupt for the rest of the process, and
set_backend("cpu") does not undo it. When the switch fails or is
interrupted before Julia starts, the variable it set is removed again. CPU sessions
that never ask for the GPU never set it.

A V100 (compute capability 7.0) needs a CUDA 12 runtime: CUDA 13 dropped
it, and CUDA.jl takes the newest runtime the driver supports unless the
project pins one, CUDA.set_runtime_version!(v"12.6") in Julia."""

import os
import sys
import warnings

_NAME = "cpu"
_PRECISION = "double"
_EIGH = "auto"

# the UUID of CUDA.jl in the General registry, for the install hint
CUDA_UUID = "052768ef-5323-5732-b1bb-66c8b64840ba"

SIGNALS = "PYTHON_JULIACALL_HANDLE_SIGNALS"


class DeviceFallbackWarning(UserWarning):
    """A recursion asked for the GPU runs on the CPU: a sector, where the
    CPU is faster, or a recursion with no GPU route. A filter turns it
    into an error for a benchmark that must not fall back."""


class DeviceUnavailableError(RuntimeError):
    """set_backend("cuda") finds no GPU it can use: no working card, or a
    Julia that already runs without its signal handlers. A failure of the
    copy to a working card is a plain RuntimeError."""


def set_backend(name):
    """Select where the KPM recursion of julia_live runs from now on:
    "cpu" (default) or "cuda". When the GPU cannot be used it raises
    rather than running on the CPU, as the other two switches do: a GPU
    run that quietly became a CPU run is a benchmark that lies. A
    recursion that is faster on the CPU (a sector) or not ported (the
    non-Hermitian KPM) runs there with a DeviceFallbackWarning."""
    global _NAME
    if name == "cpu":
        _NAME = "cpu"
        return _NAME
    if name != "cuda":
        raise ValueError("unknown julia_live device backend %r (have: cpu, "
                         "cuda)" % (name,))
    _NAME = "cpu" # until every step below has passed
    we_set = _julia_handles_signals()
    try:
        from .juliasession import Main
    except BaseException:
        # Ctrl-C during the first start of Julia included
        if we_set and "juliacall" not in sys.modules:
            os.environ.pop(SIGNALS, None)
        raise
    try:
        Main.seval("using CUDA")
    except Exception as ex:
        msg = _first_line(ex)
        if ("not found" in msg or "not installed" in msg
                or "not seem to be installed" in msg):
            raise ImportError(
                "set_backend(\"cuda\") needs the Julia package CUDA.jl in "
                "the Julia environment of juliacall (%s). Add it with: "
                "import juliapkg; juliapkg.add(\"CUDA\", \"%s\"); "
                "juliapkg.resolve()" % (msg, CUDA_UUID)) from None
        raise RuntimeError(
            "set_backend(\"cuda\"): CUDA.jl is installed but could not be "
            "loaded: %s" % msg) from None
    if not bool(Main.seval("CUDA.functional()")):
        raise DeviceUnavailableError(
            "set_backend(\"cuda\"): CUDA.jl loads but finds no usable GPU "
            "(CUDA.functional() is false). Run on a node with a GPU; on an "
            "older card such as a V100 pin a CUDA 12 runtime with "
            "CUDA.set_runtime_version!(v\"12.6\").")
    try:
        Main.seval("CUDA.allowscalar(false)")
        Main.seval("dmrgpy_to_cuda(x) = "
                   "ITensors.NDTensors.Adapt.adapt(CUDA.CuArray, x)")
        Main.seval("dmrgpy_hasqns(x) = any(ITensors.hasqns, x)")
        # one small copy now, so that a broken copy fails here and not
        # inside a correlator: it must land on the card, in Float64 (a
        # fixed tensor, so Julia's random stream is not touched)
        ok = bool(Main.seval(
            "let t = dmrgpy_to_cuda(ITensors.ITensor([1.0, 2.0], "
            "ITensors.Index(2))); "
            "eltype(t) == Float64 && "
            "ITensors.NDTensors.data(ITensors.storage(t)) isa CUDA.CuArray end"))
    except Exception as ex:
        raise RuntimeError("set_backend(\"cuda\"): copying a tensor to the "
                           "GPU failed: %s" % _first_line(ex)) from None
    if not ok:
        raise RuntimeError("set_backend(\"cuda\"): a tensor copied to the GPU "
                           "is not a Float64 CuArray")
    _NAME = "cuda"
    return _NAME


XOPTION = "juliacall-handle-signals"


def _signals_requested():
    """The value juliacall will read for its signal option, and where from:
    -X juliacall-handle-signals first, the environment variable otherwise
    (juliacall/__init__.py's option())."""
    v = sys._xoptions.get(XOPTION)
    if v is not None:
        return v, "-X %s=%s" % (XOPTION, v)
    v = os.environ.get(SIGNALS)
    if v is not None:
        return v, "%s=%s" % (SIGNALS, v)
    return None, None


def _julia_handles_signals():
    """Make sure Julia handles its own signals, or raise. Before juliacall
    is imported the variable is set when nothing was given (returns True,
    the caller undoes it if Julia then does not start); afterwards the
    value Julia was started with is read."""
    jc = sys.modules.get("juliacall")
    if jc is None:
        value, where = _signals_requested()
        if value is None:
            os.environ[SIGNALS] = "yes"
            return True
        if value == "yes":
            return False
        raise DeviceUnavailableError(
            "set_backend(\"cuda\") needs Julia's signal handlers, and %s "
            "asks for %r (juliacall accepts exactly yes or no). Remove it or "
            "make it yes: without the handlers a GC safepoint of Julia ends "
            "the process with a segmentation fault once CUDA.jl is loaded."
            % (where, value))
    config = getattr(jc, "CONFIG", {})
    if config.get("init") is False:
        # Python hosted by Julia: Julia runs as itself, with its handlers
        return False
    used = config.get("opt_handle_signals")
    if used != "yes":
        raise DeviceUnavailableError(
            "set_backend(\"cuda\") needs Julia's signal handlers, and Julia "
            "already runs without them (juliacall started with "
            "handle-signals=%s). Call set_backend(\"cuda\") before the first "
            "julia_live chain is built, or set %s=yes before Python starts: "
            "without them a GC safepoint of Julia ends the process with a "
            "segmentation fault once CUDA.jl is loaded." % (used or "no", SIGNALS))
    return False


def set_precision(name="double"):
    """The precision of the products of the KPM recursion on the GPU:
    "double" (default) or "single", for a card with slow float64. The same
    switch as pyitensor.backend.set_kpm_precision, which says what single
    costs in accuracy. The CPU recursion does not read it."""
    global _PRECISION
    if name not in ("double", "single"):
        raise ValueError("set_precision: %r is not double or single" % (name,))
    _PRECISION = name
    return _PRECISION


def set_eigh(place="auto"):
    """Where the recursion on the GPU diagonalizes its density matrices:
    "host", "device", or "auto" (default), which times both once per
    matrix size and keeps the faster."""
    global _EIGH
    if place not in ("auto", "host", "device"):
        raise ValueError("set_eigh: %r is not auto, host or device" % (place,))
    _EIGH = place
    return _EIGH


def get_backend():
    return _NAME


def is_device():
    """True when the KPM recursion runs on a GPU."""
    return _NAME != "cpu"


def device_info():
    if _NAME == "cpu":
        return "julia_live: cpu"
    from .juliasession import Main
    return "julia_live: cuda, %s" % str(Main.seval("CUDA.name(CUDA.device())"))


def to_device(x):
    """x (an ITensors MPS or MPO) on the selected device: x itself on the
    CPU, a copy with the same element type on the GPU."""
    if _NAME == "cpu":
        return x
    from .juliasession import Main
    return Main.dmrgpy_to_cuda(x)


def warn_not_ported(what):
    """A recursion with no GPU route runs on the CPU while the switch is
    on: say so."""
    if _NAME != "cpu":
        warnings.warn("julia_live: %s has no GPU route and runs on the CPU "
                      "although device.set_backend(\"cuda\") is on" % what,
                      DeviceFallbackWarning, stacklevel=3)


def julia_error_as_runtime(ex):
    """A Julia error of a recursion as the RuntimeError the other backends
    raise (juliacall.JuliaError must not reach the caller), with the whole
    message of Julia; the caller chains the JuliaError as its cause."""
    if type(ex).__name__ != "JuliaError":
        return ex
    return RuntimeError("julia_live: %s" % str(ex).strip())


def kpm_operands(H, *vectors):
    """The scaled MPO and the first vectors of a KPM recursion where it
    runs: on the GPU when the switch is on and the tensors are dense, and
    as they are otherwise. A sector (QN tensors) stays on the CPU with a
    DeviceFallbackWarning."""
    if _NAME == "cpu":
        return (H,) + vectors
    from .juliasession import Main
    if bool(Main.dmrgpy_hasqns(H)):
        warnings.warn(
            "julia_live: the KPM recursion of a conserved sector stays on "
            "the CPU, where block-sparse QN tensors are 7 to 11 times "
            "faster than on the GPU; device.set_backend(\"cuda\") moves "
            "only dense recursions", DeviceFallbackWarning, stacklevel=3)
        return (H,) + vectors
    return tuple(to_device(x) for x in (H,) + vectors)


def kpm_moments(H, vi, vj, n, kpmmaxm, kpmcutoff):
    """(moments, direct) of the recursion on plain arrays (kpm_device.jl),
    on the device selected, from CPU operands; vj None for an
    autocorrelator, whose moments come in pairs. None when the operands
    do not fit it, a sector above all, and kpm.jl's recursion is the one
    to take; with the GPU on, a sector warns (DeviceFallbackWarning)."""
    from .juliasession import Main
    vectors = (vi,) if vj is None else (vi, vj)
    ops = kpm_operands(H, *vectors)
    if not bool(Main.kpm_moments_supported(H, *vectors)):
        return None
    gpu = _NAME != "cpu"
    return Main.kpm_moments_device(ops[0], ops[1],
                                   None if vj is None else ops[2], n, kpmmaxm,
                                   kpmcutoff, gpu and _PRECISION == "single",
                                   _EIGH if gpu else "host")


def _first_line(ex):
    s = str(ex).strip().splitlines()
    return s[0] if s else type(ex).__name__
