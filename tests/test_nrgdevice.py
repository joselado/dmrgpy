"""Tests of the device route of the NRG forward pass (nrgdevice, phase 1
of section 8 of docs/new_methods/impurity_cluster_nrg/mps_gpu_plan.md):
the eigh of the blocks and the products of _carry and _site_f through
PyTorch give the poles of the host route. device="torch:cpu" runs the
same code on the CPU, so these run without a card; the last test runs
on a CUDA card when there is one."""

import warnings

import numpy as np
import pytest

from dmrgpy import nrgdevice, nrgspectral
from test_impurity_cluster_nrg import random_cluster, resolvent

torch = pytest.importorskip("torch")

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")


def poles(st, device, T, **kw):
    return nrgspectral.impurity_poles(st, 0.03, n=16, D=0.5, keep=kw.pop(
        "keep", 60), T=T, bins_per_decade=None, device=device, **kw)


def agree(r, rr, tol):
    """The resolvent of every operator, the energies of the shells and the
    sum rule of r against rr."""
    for name in rr.by_operator:
        a = resolvent(*r.by_operator[name])
        b = resolvent(*rr.by_operator[name])
        assert np.max(np.abs(a - b)) < tol*np.max(np.abs(b)), name
    assert r.nshells == rr.nshells
    assert np.max(np.abs(r.E0 - rr.E0)) < tol*np.max(np.abs(rr.E0))
    assert np.array_equal(r.nkept, rr.nkept)
    assert r.total == pytest.approx(rr.total, abs=tol)


@pytest.mark.parametrize("T", [0.0, 0.002])
@pytest.mark.parametrize("store", ["lean", "full"])
def test_the_device_route_on_the_cpu_gives_the_host_poles(T, store,
                                                          monkeypatch):
    """With DEVICE_MIN = 1 and FLOP_MIN = 0 every block and every product
    of the forward pass goes through the device code, here PyTorch on the
    CPU: the poles are those of the host to the rounding of the two
    eigensolvers, on a Hubbard cluster of four orbitals cut at keep 60
    over 16 shells, at T = 0 and T > 0, with the lean and the full
    store."""
    monkeypatch.setattr(nrgdevice, "DEVICE_MIN", 1)
    monkeypatch.setattr(nrgdevice, "FLOP_MIN", 0)
    st = random_cluster("hub", 0)
    rr = poles(st, None, T, store=store)
    r = poles(st, "torch:cpu", T, store=store)
    agree(r, rr, 1e-10)


def test_the_thresholds_split_host_and_device(monkeypatch):
    """At the default thresholds the small blocks of this cluster stay on
    the host, and a threshold between them sends part of the shell to the
    device: the poles are the same either way."""
    st = random_cluster("hub", 1)
    rr = poles(st, None, 0.0)
    monkeypatch.setattr(nrgdevice, "DEVICE_MIN", 20)
    monkeypatch.setattr(nrgdevice, "FLOP_MIN", 2e4)
    calls = {"eigh": 0, "stacked": 0}
    eigh, stacked = nrgdevice.TorchDevice.eigh, nrgdevice.TorchDevice.stacked

    def count_eigh(self, H):
        calls["eigh"] += H.shape[0] >= nrgdevice.DEVICE_MIN
        return eigh(self, H)

    def count_stacked(self, left, right):
        calls["stacked"] += 1
        return stacked(self, left, right)
    monkeypatch.setattr(nrgdevice.TorchDevice, "eigh", count_eigh)
    monkeypatch.setattr(nrgdevice.TorchDevice, "stacked", count_stacked)
    r = poles(st, "torch:cpu", 0.0)
    assert calls["eigh"] > 0 and calls["stacked"] > 0
    agree(r, rr, 1e-10)


def test_device_validation():
    """An unknown device raises; "torch" without a CUDA card warns and runs
    on the host, with the host's poles."""
    st = random_cluster("hub", 0)
    with pytest.raises(ValueError, match="device must be one of"):
        poles(st, "cuda", 0.0)
    if torch.cuda.is_available():
        return
    rr = poles(st, None, 0.0)
    with pytest.warns(RuntimeWarning, match="runs on the host"):
        r = poles(st, "torch", 0.0)
    agree(r, rr, 1e-14)


@pytest.mark.skipif(not torch.cuda.is_available(), reason="no CUDA card")
@pytest.mark.parametrize("T", [0.0, 0.002])
def test_the_card_gives_the_host_poles(T):
    """On a CUDA card, at the default thresholds and at keep 400, where the
    largest blocks of a shell are above DEVICE_MIN: the poles of the host
    to the rounding of cuSOLVER against LAPACK."""
    st = random_cluster("hub", 0)
    rr = poles(st, None, T, keep=400)
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        r = poles(st, "torch", T, keep=400)
    agree(r, rr, 1e-9)
