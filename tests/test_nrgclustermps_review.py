"""Regressions of the review of 2026-12-11 of nrgclustermps and the device
route of nrgspectral (a Fable read of the merge 768e4965): a decoupled
last Wilson site gave a spectrum with no poles, the plain basis of a
doublet head joined two different averages without a warning, the charge
scan chose an edge sector or an unresolved one silently, _site_f on the
device crashed on an empty list, and a head chain could be built with no
coupling or on a v3 without its extension."""

import warnings

import numpy as np
import pytest

from dmrgpy import cppext, nrgclustermps, nrgdevice, nrgspectral
from test_impurity_cluster_nrg import CLUSTERS
from test_nrgclustermps import TD, hcluster, wilson

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")


def dimer_head(n=4, mu=0.0, v=(0.6, 0.8), maxm=64):
    eps, t = wilson(n)
    return nrgclustermps.cluster_head_chain(
        hcluster(CLUSTERS["dimer"]), list(v), TD, eps, t, mu=mu,
        itensor_version="python", maxm=maxm)


def test_a_decoupled_last_site_keeps_the_poles():
    """A Wilson chain whose last hopping is zero (a decoupled site, which
    the forward pass accepts) gave an infinite window of the fade join,
    a NaN share for every pole and two empty arrays. The window now reads
    the slope of the nonzero hoppings only, and is checked before any
    tail runs."""
    fc = dimer_head(5, v=(1.0, 0.0))
    c, _ = nrgclustermps.sector_state(fc, 7)
    eps, t = wilson(5)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        r = nrgclustermps.head_tail_poles(
            c, 1, {"o0": 0}, keep=None, nkry=10,
            wilson=(np.append(eps, 0.0), np.append(t, 0.0)))
    assert np.isfinite(r.window) and r.window > 1.0
    assert len(r.by_operator["o0_up"][0]) > 0
    assert np.sum(r.weight) > 0.5
    with pytest.raises(ValueError, match="finite and above 1"):
        nrgclustermps.head_tail_poles(c, 1, {"o0": 0}, keep=None,
                                      window=np.inf)


def test_window_is_checked_only_when_the_fade_uses_it():
    """With join="cut" no window enters, so a chain with fewer than three
    hoppings after k0 is not refused for it; with the fade it is, before
    the tail runs."""
    fc = dimer_head(4)
    c, _ = nrgclustermps.sector_state(fc, 5)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        r = nrgclustermps.head_tail_poles(c, 1, {"o1": 1}, keep=None,
                                          join="cut", nkry=10)
    assert r.window is None
    with pytest.raises(ValueError, match="three nonzero Wilson hoppings"):
        nrgclustermps.head_tail_poles(c, 1, {"o1": 1}, keep=None, nkry=10)


def test_the_plain_basis_of_a_doublet_head_warns_with_task():
    """The plain left basis of a doublet member is not closed under the
    flip, so its tail is not the spin average that TASK gives above
    w_join: head_tail_poles says so and names the joined basis."""
    fc = dimer_head(4)
    c, _ = nrgclustermps.sector_state(fc, 5)
    with pytest.warns(RuntimeWarning, match="not closed under the flip"):
        nrgclustermps.head_tail_poles(c, 1, {"o1": 1}, keep=None,
                                      basis="plain", Lambda=2.0, nkry=10)


def test_the_charge_scan_goes_on_past_its_edge(monkeypatch):
    """With mu = 1.5 both orbitals of the dimer want two electrons, so the
    lowest sector of the first span (n0 - 1 to n0 + 1 = 5..7) is its upper
    edge. The scan goes on (SCAN_EXTEND) to Nf = 8 and 9 and finds Nf = 8,
    inside 5..9, with no warning (measured, 2026-12-12). With no sector
    allowed beyond the first span it stops at Nf = 7 and warns naming
    span, as before."""
    fc = dimer_head(4, mu=1.5, maxm=32)
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        c, e0, en = nrgclustermps.charge_scan(fc)
    assert c.head_sector["Nf"] == 8
    assert c.head_scan["span"] == (5, 9) and c.head_scan["extended"] == 2
    assert not [w for w in wl if "at the edge of the scan" in str(w.message)]
    monkeypatch.setattr(nrgclustermps, "SCAN_EXTEND", 0)
    with pytest.warns(RuntimeWarning, match="at the edge of the scan"):
        c, e0, en = nrgclustermps.charge_scan(fc)
    assert c.head_sector["Nf"] == max(k[0] for k in en) == 7


def test_site_f_on_the_device_with_no_piece(monkeypatch):
    """A pair of labels with no piece in _site_f gave torch.cat of an
    empty list on the device when FLOP_MIN <= 0; it is the zero block of
    the host now."""
    pytest.importorskip("torch")
    monkeypatch.setattr(nrgdevice, "FLOP_MIN", 0)
    monkeypatch.setattr(nrgdevice, "DEVICE_MIN", 1)
    E = {(0, 0): np.array([0.0]), (2, 2): np.array([0.0])}
    st = nrgspectral.StartShell(E, {1: {}, -1: {}}, {}, {}, omega=1.0)
    host = nrgspectral.iterate(st, [0.0], [1.0], keep=None)
    dev = nrgspectral.iterate(st, [0.0], [1.0], keep=None,
                              device="torch:cpu")
    for lab in host[-1].e:
        assert np.allclose(np.sort(host[-1].e[lab]), np.sort(dev[-1].e[lab]),
                           atol=1e-14)


def test_head_chain_refusals_and_default_backend():
    """A head with no coupling is refused, as the exact route refuses it,
    a k0 or a tip that is not an integer is refused, and the default
    backend is cppext.default_backend(), "python" where v3 is not
    compiled."""
    eps, t = wilson(4)
    with pytest.raises(ValueError, match="not coupled to the bath"):
        nrgclustermps.cluster_head_chain(hcluster(CLUSTERS["dimer"]),
                                         [0.0, 0.0], TD, eps, t,
                                         itensor_version="python")
    with pytest.raises(ValueError, match="not coupled to the bath"):
        nrgclustermps.cluster_head_chain(hcluster(CLUSTERS["dimer"]),
                                         [1.0, 0.0], 0.0, eps, t,
                                         itensor_version="python")
    fc = nrgclustermps.cluster_head_chain(hcluster(CLUSTERS["dimer"]),
                                          [1.0, 0.0], TD, eps, t)
    expect = cppext.default_backend()
    assert fc.itensor_version == expect
    c, _ = nrgclustermps.sector_state(dimer_head(4), 5)
    with pytest.raises(ValueError, match="k0 must be"):
        nrgclustermps.handover_shell(c, 1.0, {"o1": 1})
    with pytest.raises(ValueError, match="the orbital must be an index"):
        nrgclustermps.handover_shell(c, 1, {"o1": True})


def test_tip_task_poles_is_read_once_per_head(monkeypatch):
    """TASK does not depend on the tail, so a second call on the same head
    with the same orbital and nkry reads the kept result: no new Krylov
    space, the same poles, and a copy that the caller can change."""
    from dmrgpy import nrgmps
    c, _ = nrgclustermps.sector_state(dimer_head(4), 5)
    calls = []
    task = nrgmps.task_poles_from_inputs

    def counted(*a, **kw):
        calls.append(1)
        return task(*a, **kw)
    monkeypatch.setattr(nrgmps, "task_poles_from_inputs", counted)
    p1 = nrgclustermps.tip_task_poles(c, 1, nkry=10)
    n1 = len(calls)
    p1["weight"][:] = 0.0
    p2 = nrgclustermps.tip_task_poles(c, 1, nkry=10)
    assert n1 == 2 and len(calls) == 2
    assert np.sum(p2["weight"]) > 0.5
    nrgclustermps.tip_task_poles(c, 1, nkry=12)
    assert len(calls) == 4
