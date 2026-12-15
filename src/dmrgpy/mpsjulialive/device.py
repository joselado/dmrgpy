"""Where the KPM recursion of itensor_version="julia_live" runs: the CPU
(the default) or an NVIDIA GPU through CUDA.jl.

The switch is global and is set before the first julia_live chain is
built, as the switches of the "python" backend (pyitensor/backend.py) and
of ED (edtk/device.py), which have the same verb:

    from dmrgpy.mpsjulialive import device
    device.set_backend("cuda")    # "cpu", the default, goes back
    print(device.device_info())

Only the Chebyshev recursion moves (kpm.jl's kpm_moments_full and
kpm_moments_accelerated, reached from mpsjulialive/dynamics.py's two
wrappers): the scaled MPO and the first vectors are copied to the card
once, every apply, sum and overlap of the recursion then runs there, and
only the moments, scalars, come back. The ground state, the band edges,
the exact first moments and the sector windows stay on the CPU.

A recursion of a conserved sector stays on the CPU, with a
DeviceFallbackWarning: its block-sparse QN tensors run on the card and
give the same moments, but about 10 times slower than on one CPU core (a
30-site Heisenberg chain at Sz=0 and kpmmaxm 128 took 1186 s on a V100
against 101 s, and the CPU sector run is also faster than the dense run
on the card, 179 s; docs/gpu_cpu_performance.md). The decision keys on
whether the MPO carries quantum numbers, so the in-sector route and the
cross-sector route of kpmsector.py take it alike. If a block-sparse path
on the card later beats the CPU, the rule moves then.

CUDA.jl is not a dependency of dmrgpy, since it is large and useless
without a card. set_backend("cuda") loads it from the Julia environment of
juliacall and raises ImportError when it is not there, with the line that
adds it. The device copy keeps the element type (Float64 or ComplexF64),
unlike CUDA.cu, which makes everything single precision. Scalar indexing
of a device array is turned off (CUDA.allowscalar(false)), so a code path
that would loop over a device array element by element raises instead of
running slowly.

Julia's signal handlers. Julia raises segmentation faults on purpose for
its GC safepoints, and with CUDA.jl loaded these reach a process in which
Julia does not handle signals, which is juliacall's default: a 30-site
KPM recursion on a V100 died with "Segmentation fault (core dumped)"
twice, and ran through with PYTHON_JULIACALL_HANDLE_SIGNALS=yes. The
variable is read when juliacall is first imported, so set_backend("cuda")
sets it when juliacall is not imported yet (it is imported lazily, by the
first julia_live chain), and raises RuntimeError when Julia already runs
without it, or when the variable was set to something else by the caller.
The cost is Python's own signal handling: from then on Ctrl-C does not
raise KeyboardInterrupt for the rest of the process, and
set_backend("cpu") does not undo it, nor does a set_backend("cuda") that
raises afterwards (no CUDA.jl, no card), since Julia has started by then.
CPU sessions that never ask for the GPU never set it.

A V100 (compute capability 7.0) needs a CUDA 12 runtime: CUDA 13 dropped
it, and CUDA.jl takes the newest runtime the driver supports unless the
project pins one, CUDA.set_runtime_version!(v"12.6") in Julia."""

import os
import sys
import warnings

_NAME = "cpu"

# the UUID of CUDA.jl in the General registry, for the install hint
CUDA_UUID = "052768ef-5323-5732-b1bb-66c8b64840ba"

SIGNALS = "PYTHON_JULIACALL_HANDLE_SIGNALS"


class DeviceFallbackWarning(UserWarning):
    """A recursion asked for the GPU runs on the CPU, where it is faster;
    a filter turns it into an error for a benchmark that must not fall
    back."""


def set_backend(name):
    """Select where the KPM recursion of julia_live runs from now on:
    "cpu" (default) or "cuda". Raises rather than falling back, as the
    other two switches do: a GPU run that quietly became a CPU run is a
    benchmark that lies."""
    global _NAME
    if name == "cpu":
        _NAME = "cpu"
        return _NAME
    if name != "cuda":
        raise ValueError("unknown julia_live device backend %r (have: cpu, "
                         "cuda)" % (name,))
    _julia_handles_signals()
    from .juliasession import Main
    try:
        Main.seval("using CUDA")
    except Exception as ex:
        raise ImportError(
            "set_backend(\"cuda\") needs the Julia package CUDA.jl in the "
            "Julia environment of juliacall, and it could not be loaded "
            "(%s). Add it with: import juliapkg; juliapkg.add(\"CUDA\", "
            "\"%s\"); juliapkg.resolve()" % (_first_line(ex), CUDA_UUID)
        ) from None
    if not bool(Main.seval("CUDA.functional()")):
        raise RuntimeError(
            "set_backend(\"cuda\"): CUDA.jl loads but finds no usable GPU "
            "(CUDA.functional() is false). Run on a node with a GPU; on an "
            "older card such as a V100 pin a CUDA 12 runtime with "
            "CUDA.set_runtime_version!(v\"12.6\").")
    Main.seval("CUDA.allowscalar(false)")
    Main.seval("dmrgpy_to_cuda(x) = "
               "ITensors.NDTensors.Adapt.adapt(CUDA.CuArray, x)")
    Main.seval("dmrgpy_hasqns(x) = any(ITensors.hasqns, x)")
    _NAME = "cuda"
    return _NAME


def _julia_handles_signals():
    """Make sure Julia will handle its own signals, or raise. Before
    juliacall is imported the variable is set unless the caller set it;
    afterwards it can no longer change, so it must already be yes."""
    value = os.environ.get(SIGNALS)
    if "juliacall" not in sys.modules:
        if value is None:
            os.environ[SIGNALS] = "yes"
            return
        if value.strip().lower() == "yes":
            return
        raise RuntimeError(
            "set_backend(\"cuda\") needs Julia's signal handlers, and %s is "
            "set to %r. Unset it or set it to yes: without them a GC "
            "safepoint of Julia ends the process with a segmentation fault "
            "once CUDA.jl is loaded." % (SIGNALS, value))
    if value is None or value.strip().lower() != "yes":
        raise RuntimeError(
            "set_backend(\"cuda\") needs Julia's signal handlers, and Julia "
            "already runs without them (juliacall was imported with %s=%r). "
            "Call set_backend(\"cuda\") before the first julia_live chain is "
            "built, or set %s=yes before importing dmrgpy: without them a "
            "GC safepoint of Julia ends the process with a segmentation "
            "fault once CUDA.jl is loaded." % (SIGNALS, value, SIGNALS))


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
            "the CPU, where block-sparse QN tensors are about 10 times "
            "faster than on the GPU; device.set_backend(\"cuda\") moves "
            "only dense recursions", DeviceFallbackWarning, stacklevel=3)
        return (H,) + vectors
    return tuple(to_device(x) for x in (H,) + vectors)


def _first_line(ex):
    s = str(ex).strip().splitlines()
    return s[0] if s else type(ex).__name__
