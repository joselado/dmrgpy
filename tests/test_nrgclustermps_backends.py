"""The MPS head route of the cluster NRG on v3 against "python" at a size
that ED cannot reach, the second-backend check of the capability row
stm.nrg_cluster_mps (CLAUDE.md, "A new physics method is validated"):
the trimer of tests/test_impurity_cluster_nrg.py coupled through two of
its orbitals, with a head of 6 Wilson sites (9 sites, 4^9 states), the
same call on both backends."""

import warnings

import numpy as np
import pytest

from dmrgpy import cppext, nrgclustermps, nrgspectral
from test_impurity_cluster_nrg import CLUSTERS
from test_nrgclustermps import hcluster

pytestmark = [pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning"),
    pytest.mark.skipif(not cppext.available(3),
                       reason="needs the v3 extension")]

D = 0.5
GAMMA = np.pi*0.17**2/(2.0*D)
KW = dict(nh=6, k0=2, n=30, Lambda=2.0, D=D, mu=0.1, maxm=48, keep=400,
          nkry=60, T=0.0)
ES = np.concatenate([-np.logspace(-0.3, -4, 60), [0.0],
                     np.logspace(-4, -0.3, 60)])


def test_v3_and_python_give_the_same_cluster_curve():
    """cluster_poles of the trimer (v = 0.6, 0, 0.8, tips on orbitals 0
    and 2) on v3 and on "python": the same lowest sector, head energies
    within the convergence of a DMRG solve at maxm 48, and curves of both
    tips that agree in units of their peak. The difference measures the
    two DMRG solves and the two TASK spectra; the NRG tail is the same
    code. On a head of 8 Wilson sites at maxm 64 (18 minutes) the head
    energies agreed to 3.1e-9 and the curves to 6.8e-3 and 1.26e-2 of
    their peak. This smaller head (the author's pick of 2026-12-11, for
    the time of the suite) takes 1.7 minutes, with the head energies
    within 1.2e-8 and the curves within 3.2e-3 and 2.4e-3 of their peak,
    with the plain basis of a 2Sz = 0 head on both. Since 2026-12-13 that
    basis is closed under the flip of all spins (audit_2026_12_13): v3,
    whose truncation keeps whole multiplets, joins nothing (46 states),
    and "python" joins 6 directions (54 states), which moves its curve
    toward the exact route (0.4035 against 0.4222 of the peak off over the
    whole range, v3 0.4243). Over three seeds of "python" against three v3
    calls the curves agreed to 3.3e-2 of their peak at most. Both are about
    0.4 of the peak off the exact route at this maxm, so the bound, twice
    the largest, is the spread of the starts and of the two truncations,
    not the accuracy of either."""
    tips = {"o0": 0, "o2": 2}
    out = {}
    for version in (3, "python"):
        np.random.seed(0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            out[version] = nrgclustermps.cluster_poles(
                hcluster(CLUSTERS["trimer"]), [0.6, 0.0, 0.8], GAMMA, tips,
                itensor_version=version, **KW)
    a, b = out[3], out["python"]
    assert a.sector == b.sector
    de = abs(a.head_energy - b.head_energy)
    floor = nrgspectral.FLOOR*max(a.tail.omega_n[-1], b.tail.omega_n[-1])
    devs = {}
    for name in tips:
        key = name + "_up"
        ca = nrgspectral.curve(ES, *a.by_operator[key], T=0.0,
                               omega_N=a.tail.omega_n[-1], b=0.6,
                               floor=floor)
        cb = nrgspectral.curve(ES, *b.by_operator[key], T=0.0,
                               omega_N=b.tail.omega_n[-1], b=0.6,
                               floor=floor)
        devs[key] = float(np.max(np.abs(ca - cb))/np.max(np.abs(ca)))
    print("head energies %.12f %.12f (diff %.2e), curve deviations %s, "
          "chi %d %d" % (a.head_energy, b.head_energy, de, devs, a.chi,
                         b.chi))
    assert de < 1e-6*max(1.0, abs(a.head_energy))
    assert max(devs.values()) < 0.07
