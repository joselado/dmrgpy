"""The half head of basis_change, warm from the full head (_half_state,
the author's pick of 2026-12-17): the state of the full head in its
sector, cut to maxm//2 by an SVD sweep and swept at maxm//2 in the same
sector. The cold route solved the sector again from a random start, so
basis_change carried the noise of the start.

The truncated head is the dimer of test_nrgclustermps.py on 5 Wilson
sites at Nf = 7, solved at maxm 24 where the exact state needs 64, so
the half head at maxm 12 is truncated. The exact head is exact_head of
test_nrgclustermps.py, whose half at maxm 32 holds the state exactly."""

import copy
import warnings

import numpy as np
import pytest

from dmrgpy import mps, nrgclustermps
from test_impurity_cluster_nrg import CLUSTERS
from test_nrgclustermps import TD, VERSIONS, exact_head, hcluster, wilson

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

NF = 7


def truncated_head(version):
    eps, t = wilson(5)
    fc = nrgclustermps.cluster_head_chain(hcluster(CLUSTERS["dimer"]),
                                          [1.0, 0.0], TD, eps, t, mu=0.3,
                                          itensor_version=version, maxm=24,
                                          nsweeps=10)
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", message="the DMRG ground state did not converge")
        return nrgclustermps.sector_state(fc, NF)


def cut_energy(c, m):
    """<H> of the start of the warm half: the state of c in its sector,
    on a new session of its source, cut to m states per bond."""
    sec = c.head_sector
    x = copy.deepcopy(nrgclustermps._source_of(c))
    x.maxm = m
    x.set_conserved_sector(Nf=sec["Nf"], Sz=sec["Sz"])
    h = x._session.rebase_sector_mps(c.head_sector_wf.cpp_handle, m)
    wf = mps.MPS(x, cpp_handle=h)
    return float(np.real(x.vev(x.hamiltonian, wf=wf)))


def sector_moments(h, nf):
    """<(N - Nf)^2> and 2<S^z> of the promoted state of h."""
    N = sum(h.Nup[i] + h.Ndn[i] for i in range(h.ns))
    S = sum(h.Sz[i] for i in range(h.ns))
    return (float(np.real(h.vev((N - nf)*(N - nf)))),
            float(np.real(2*h.vev(S))))


@pytest.mark.parametrize("version", VERSIONS)
def test_warm_half_lies_between_the_full_state_and_its_cut(version):
    """The warm half is in the sector of the full state, and its energy
    lies between that of the full state and that of its start, the full
    state cut to maxm 12: the sweeps at maxm 12 only lower the energy of
    the cut. It is at or below every cold half solved from a random
    start, and a second warm half from the same full state is the same
    state.

    Measured on d22 (2026-12-17), seed 0: the full state at -2.29997,
    the warm half 4.8e-3 above it on both backends, the cut 3e-4 above
    the warm half (v3 and "python"), the warm half 4e-16 (v3) and
    1.7e-11 ("python") below the best of four cold halves, whose spread
    is 2e-15 (v3) and 3e-7 ("python"); <(N - Nf)^2> 2e-14, two warm
    halves equal to the bit."""
    np.random.seed(0)
    c, e0 = truncated_head(version)
    h = nrgclustermps._half_state(c)
    assert h.maxm == 12 and h.head_sector == c.head_sector
    n2, sz2 = sector_moments(h, NF)
    assert abs(n2) < 1e-10 and sz2 == pytest.approx(1.0, abs=1e-10)
    e_cut = cut_energy(c, 12)
    assert e0 - 1e-10 <= h.head_energy <= e_cut + 1e-10
    assert h.head_energy - e0 > 1e-4 # the half is truncated
    cold = [nrgclustermps.sector_state(nrgclustermps._source_of(c), NF,
                                       maxm=12, nsweeps=c.nsweeps)[1]
            for _ in range(2)]
    assert h.head_energy <= min(cold) + 1e-9
    c.head_half = {}
    again = nrgclustermps._half_state(c)
    assert again.head_energy == pytest.approx(h.head_energy, abs=1e-12)


@pytest.mark.parametrize("version", VERSIONS)
def test_basis_change_of_an_exact_head_is_at_rounding(version):
    """On the exact head the cut to maxm 32 drops nothing, so the warm
    half is the full state and basis_change is the change of the tail
    between two calls on one state, at rounding.

    Measured on d22 (2026-12-17): ..."""
    np.random.seed(0)
    c = exact_head(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        r, info = nrgclustermps.head_tail_poles(c, 0, {"o0": 0}, info=True,
                                                keep=None, Lambda=2.0,
                                                task=False)
    (ch,) = c.head_half.values()
    assert ch.head_energy == pytest.approx(c.head_energy, abs=1e-10)
    assert info["basis_change"]["max"] < 1e-8


@pytest.mark.parametrize("version", ["python"])
def test_basis_change_of_a_truncated_head_is_reproducible(version):
    """Two calls of head_tail_poles(info=True) on one truncated head,
    with the half head solved again in between, give the same
    basis_change: the half head carries no start of its own.

    Measured on d22 (2026-12-17): ..."""
    np.random.seed(0)
    c, _ = truncated_head(version)
    kw = dict(keep=None, Lambda=2.0, nkry=30)
    out = []
    for _ in range(2):
        c.head_half = {}
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            r, info = nrgclustermps.head_tail_poles(c, 1, {"o0": 0},
                                                    info=True, **kw)
        out.append(info["basis_change"]["max"])
    assert out[0] > nrgclustermps.BASIS_CHANGE_TOL
    assert out[1] == pytest.approx(out[0], abs=1e-8)
