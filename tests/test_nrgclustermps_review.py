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

from dmrgpy import cppext, nrgclustermps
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
    tail runs. The head at maxm 16."""
    fc = dimer_head(5, v=(1.0, 0.0), maxm=16)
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
