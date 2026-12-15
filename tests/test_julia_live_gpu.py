"""The KPM recursion of itensor_version="julia_live" on a GPU
(mpsjulialive/device.py). Skipped unless Julia, CUDA.jl and a working GPU
are all there.

On dense sites the scaled MPO and the vectors are copied to the card and
the recursion runs there: at 8 sites with maxm=40 nothing is truncated, so
the curve is the one of the CPU recursion in the same process to
rounding. A recursion of a conserved sector, on block-sparse QN tensors,
stays on the CPU, where it is faster, warns, and gives the curve of ED.

The switch turns on Julia's signal handlers, which can only happen before
Julia starts, so in a session where an earlier test started it these
tests skip; run them alone, or the whole suite with
PYTHON_JULIACALL_HANDLE_SIGNALS=yes, on a node with a GPU."""
import importlib.util

import numpy as np
import pytest

from dmrgpy import spinchain

ES = np.linspace(-2.0, 8.0, 401)
DELTA = 0.15


@pytest.fixture
def cuda_device():
    if importlib.util.find_spec("juliacall") is None:
        pytest.skip("requires juliacall")
    from dmrgpy.mpsjulialive import device
    try:
        device.set_backend("cuda")
    except (ImportError, RuntimeError) as ex:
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


def test_dense_recursion_on_the_card_is_the_cpu_one(cuda_device):
    """<Sz_2 Sz_2> at zero field, where the ground state is a singlet well
    separated from the rest. The windows of the two calls come from the
    same converged solves, so the curves agree to rounding; against ED
    they agree to the window of the short band-edge solve, which sets the
    number of moments (6e-4 of the peak on the CPU too)."""
    sc = _julia(_xxz_chain(0.0))
    pair = (sc.Sz[2], sc.Sz[2])
    _, yg = sc.get_dynamical_correlator(name=pair, es=ES, delta=DELTA)
    cuda_device.set_backend("cpu")
    _, yc = sc.get_dynamical_correlator(name=pair, es=ES, delta=DELTA)
    ref = _xxz_chain(0.0)
    _, ye = ref.get_dynamical_correlator(name=(ref.Sz[2], ref.Sz[2]),
                                         es=ES, delta=DELTA, mode="ED")
    yg, yc, ye = np.asarray(yg), np.asarray(yc), np.asarray(ye)
    peak = np.max(np.abs(ye))
    assert np.max(np.abs(yg - yc)) < 1e-8*peak
    assert np.max(np.abs(yg - ye)) < 2e-3*peak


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
