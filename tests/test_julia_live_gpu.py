"""The KPM recursion of itensor_version="julia_live" on a GPU
(mpsjulialive/device.py). Skipped unless Julia, CUDA.jl and a working GPU
are all there.

On dense sites the scaled MPO and the vectors are copied to the card and
the recursion runs there: at 8 sites with kpmmaxm=40 no bond is cut by
kpmmaxm, so its moments are those of the CPU recursion to rounding, on
the accelerated and on the full route. A recursion of a conserved sector,
on block-sparse QN tensors, stays on the CPU, where it is faster, warns,
and gives the curve of ED.

The switch turns on Julia's signal handlers, which can only happen before
Julia starts, so in a session where an earlier test started it these
tests skip; run them alone, or the whole suite with
PYTHON_JULIACALL_HANDLE_SIGNALS=yes, on a node with a GPU."""
import importlib.util
import shutil
import warnings

import numpy as np
import pytest

from dmrgpy import spinchain

ES = np.linspace(-2.0, 8.0, 401)
DELTA = 0.15


@pytest.fixture
def cuda_device():
    if importlib.util.find_spec("juliacall") is None:
        pytest.skip("requires juliacall")
    # before the switch, which sets Julia's signal option when Julia has
    # not started yet: on a machine with no NVIDIA driver nothing is set
    if shutil.which("nvidia-smi") is None:
        pytest.skip("no NVIDIA driver on this machine")
    from dmrgpy.mpsjulialive import device
    try:
        device.set_backend("cuda")
    except (ImportError, device.DeviceUnavailableError) as ex:
        # a broken copy to a working card is a RuntimeError, and fails
        pytest.skip("no usable GPU for julia_live: %s" % ex)
    yield device
    device.set_backend("cpu")


def _xxz_chain(field, n=8):
    """XXZ chain in a uniform field, which conserves Sz only"""
    sc = spinchain.Spin_Chain([2]*n)
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
            + 0.6*sc.Sz[i]*sc.Sz[i+1] for i in range(n-1))
    h = h + sum(field*sc.Sz[i] for i in range(n))
    sc.set_hamiltonian(h)
    return sc


def _julia(sc):
    sc.setup_julia()
    sc.maxm, sc.nsweeps = 40, 10
    return sc


@pytest.mark.parametrize("accelerate", [True, False],
                         ids=["accelerated", "full"])
def test_dense_moments_on_the_card_are_the_cpu_ones(cuda_device, accelerate):
    """The Chebyshev moments <a|T_k(X)|a> of a = Sz_2|GS> at zero field,
    X = H/5, from the same operator and the same state on both devices.
    The operands the recursion receives are checked to be on the card, and
    a fallback to the CPU fails the test."""
    from dmrgpy.mpsjulialive import dynamics as jd
    from dmrgpy.mpsjulialive.device import DeviceFallbackWarning
    from dmrgpy.mpsjulialive.juliasession import Main
    from dmrgpy.mpsjulialive.mpo import MPO
    sc = _julia(_xxz_chain(0.0))
    sc.kpmmaxm = 40
    a = sc.applyoperator(sc.Sz[2], sc.get_gs())
    X = sc.hamiltonian*0.2
    on_card = Main.seval("x -> all(t -> ITensors.NDTensors.data("
                         "ITensors.storage(t)) isa CUDA.CuArray, x)")
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeviceFallbackWarning)
        operands = cuda_device.kpm_operands(MPO(X, MBO=sc).jlmpo, a.jlmps)
    assert all(bool(on_card(x)) for x in operands)
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeviceFallbackWarning)
        mg = jd.general_kpm_moments(sc, X, a, a, 60, accelerate)
    cuda_device.set_backend("cpu")
    mc = jd.general_kpm_moments(sc, X, a, a, 60, accelerate)
    assert np.max(np.abs(mg - mc)) < 1e-10*abs(mc[0])


def test_dense_curve_on_the_card_matches_ed(cuda_device):
    """<Sz_2 Sz_2> at zero field against ED, to the window of the short
    band-edge solve of DMRG, which sets the number of moments (6e-4 of the
    peak on the CPU too)."""
    from dmrgpy.mpsjulialive.device import DeviceFallbackWarning
    sc = _julia(_xxz_chain(0.0))
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeviceFallbackWarning)
        _, y = sc.get_dynamical_correlator(name=(sc.Sz[2], sc.Sz[2]),
                                           es=ES, delta=DELTA)
    ref = _xxz_chain(0.0)
    _, ye = ref.get_dynamical_correlator(name=(ref.Sz[2], ref.Sz[2]),
                                         es=ES, delta=DELTA, mode="ED")
    y, ye = np.asarray(y), np.asarray(ye)
    assert np.max(np.abs(y - ye)) < 2e-3*np.max(np.abs(ye))


def test_sector_recursion_stays_on_the_cpu(cuda_device):
    """(Sx_2, Sx_5) at Sz=0 in a field of 0.3: two channels, at Sz=+2 and
    Sz=-2, on QN tensors. They stay on the CPU with a warning, and the
    curve is the one of ED, whose windows are exact here."""
    from dmrgpy.mpsjulialive.device import DeviceFallbackWarning
    ref = _xxz_chain(0.3)
    ref.set_conserved_sector(Sz=0)
    _, ye = ref.get_dynamical_correlator(name=(ref.Sx[2], ref.Sx[5]), es=ES,
                                         delta=DELTA, mode="ED")
    sc = _julia(_xxz_chain(0.3))
    sc.set_conserved_sector(Sz=0)
    with pytest.warns(DeviceFallbackWarning):
        _, y = sc.get_dynamical_correlator(name=(sc.Sx[2], sc.Sx[5]),
                                           es=ES, delta=DELTA)
    y, ye = np.asarray(y), np.asarray(ye)
    assert np.max(np.abs(y - ye)) < 1e-6*np.max(np.abs(ye))
