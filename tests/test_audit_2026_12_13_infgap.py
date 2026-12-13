"""Two findings of the 2026-12-13 hunt on infinite chains.

- excitation_gap() took the minimum of the band over its momentum grid
  and never refined it, so a band whose minimum lies between two grid
  points came back too high by the grid (6.2e-3, 6.6% of the gap, below).
  It now refines the grid minimum with a bounded scalar minimization.
- summps of two normalized states is the cat state of the capability row
  infinite.cat_state, "no" on every backend, so it raises
  capabilities.REFUSAL (NotImplementedError); v3 and "python" raised the
  RuntimeError of the degenerate transfer matrix, julia_live already
  NotImplementedError.
"""
import warnings

import numpy as np
import pytest

from dmrgpy import capabilities, cppext, infinitechain

_NEEDS_V3 = pytest.mark.skipif(
    not cppext.available(3),
    reason="requires the compiled mpscpp3 (ITensor v3) extension")
BACKENDS = ["python", pytest.param(3, marks=_NEEDS_V3)]

# Field-polarized XX chain with a Dzyaloshinskii-Moriya term,
#   H = -2 sum (Sx Sx + Sy Sy) + 4 dm sum (Sx_n Sy_n+1 - Sy_n Sx_n+1)
#       - 2 g sum Sz,
# a product ground state, exact at maxm=1, with the band
#   E(k) = 2 (g - cos k) +- 4 dm sin k,  min_k E = 2 g - 2 sqrt(1 + 4 dm^2).
# With 2 dm = tan(pi/40) the minimum sits at k = -+pi/40, half way between
# two points of the default grid linspace(-pi, pi, 41), which gives 2 g - 2.
G = 1.05
DM = 0.5 * np.tan(np.pi / 40)
EXACT_GAP = 2 * G - 2 * np.sqrt(1 + 4 * DM ** 2)


def _dm_chain(backend):
    ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version=backend)
    ic.gs_method = "vumps"
    ic.maxm, ic.etol = 1, 1e-12
    h = -2 * ic.SxC[0] * ic.SxR[0]
    h = h + (-2) * ic.SyC[0] * ic.SyR[0]
    h = h + 4 * DM * ic.SxC[0] * ic.SyR[0]
    h = h + (-4 * DM) * ic.SyC[0] * ic.SxR[0]
    h = h + (-2 * G) * ic.SzC[0]
    ic.set_hamiltonian(h)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ic.gs_energy()
    return ic


@pytest.mark.parametrize("backend", BACKENDS)
def test_excitation_gap_finds_a_minimum_between_grid_points(backend):
    ic = _dm_chain(backend)
    ks = np.linspace(-np.pi, np.pi, 41)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        grid = min(float(np.real(ic.excitation_energies(k, n=1)[0]))
                   for k in ks)
        gap = ic.excitation_gap()
        coarse = ic.excitation_gap(ks=np.linspace(-np.pi, np.pi, 9))
        single = ic.excitation_gap(ks=[0.0])
    assert grid - EXACT_GAP > 5e-3   # the grid alone misses the minimum
    assert gap == pytest.approx(EXACT_GAP, abs=1e-8)
    # the keyword is the scan, the refinement follows it
    assert coarse == pytest.approx(EXACT_GAP, abs=1e-8)
    # a single momentum has no cell to refine in: E(0) = 2 (g - 1)
    assert single == pytest.approx(2 * G - 2, abs=1e-8)


def test_excitation_gap_does_not_refine_a_flat_band():
    """E(k) = B at every k for a field alone: every grid point is a local
    minimum of the noise, and none is worth a refinement."""
    ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version="python")
    ic.gs_method = "vumps"
    ic.maxm = 1
    ic.set_hamiltonian(2.0 * ic.SzC[0])
    calls = []
    energies = ic.excitation_energies

    def counted(k, n=1):
        calls.append(k)
        return energies(k, n=n)

    ic.excitation_energies = counted
    assert ic.excitation_gap() == pytest.approx(2.0, abs=1e-8)
    assert len(calls) == 41


def _tfim(g, backend, gs_method):
    ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version=backend)
    ic.gs_method = gs_method
    ic.maxm = 2
    ic.etol = 1e-11
    ic.maxiter = 200
    ic.set_hamiltonian(-4.0 * ic.SxC[0] * ic.SxR[0] - 2.0 * g * ic.SzC[0])
    ic.gs_energy()
    return ic


@pytest.mark.parametrize("backend,gs_method", [
    ("python", "vumps"), ("python", "idmrg"),
    pytest.param(3, "vumps", marks=_NEEDS_V3)])
def test_summps_of_two_normalized_states_is_the_refusal(backend, gs_method):
    assert capabilities.status("infinite.cat_state", backend) == capabilities.NO
    a, b = _tfim(1.5, backend, gs_method), _tfim(2.0, backend, gs_method)
    with pytest.raises(capabilities.REFUSAL, match="cat state") as info:
        a.summps(b)
    # the degenerate transfer matrix is kept as the cause
    assert isinstance(info.value.__cause__, RuntimeError)
    assert not isinstance(info.value.__cause__, NotImplementedError)


def test_summps_on_julia_live_is_the_same_refusal():
    """julia_live refuses before any Julia is started."""
    assert capabilities.status("infinite.cat_state", "julia_live") == \
        capabilities.NO
    ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version="julia_live")
    ic.set_hamiltonian(ic.SzC[0] * ic.SzR[0] + ic.SxC[0])
    with pytest.raises(capabilities.REFUSAL):
        ic.summps(ic)
