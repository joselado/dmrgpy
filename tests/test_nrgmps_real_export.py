"""Regressions of the real gauge of a head state below its exact bond
dimension (nrgmps.real_export, 2026-12-11).

The dense sector solve of "python" is complex, and under truncation its
sweeps do not pin the phases of the weakly weighted directions of the
state. nrgmps.real_gauge then refused the state at its fixed tolerance of
1e-4: the triplet head of test_nrgclustermps_su2.py at maxm 12 of 32 gave
residuals of 6.9e-4, 1.3e-4 and 3e-9 for the seeds 0, 1 and 2 (Triton,
22228965 and the diagnostic after it), on master too, while v3, which
sweeps in reals, passed on every seed. The part that the real gauge
removes is the imaginary part of the state, 2.75e-7 of its weight at
most, against a truncation of 1.4e-3. Export now accepts a residual above
the tolerance when the removed weight is within the truncation of the
solve, and refuses it otherwise."""

import numpy as np
import pytest

from dmrgpy import nrgclustermps, nrgmps
from dmrgpy.pyitensor import task
from test_nrgclustermps import VERSIONS
from test_nrgclustermps_su2 import (MAXM_TRUNCATED, NF, TIPS, solved,
                                    triplet_chain)

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("seed", (0, 1, 2))
def test_a_truncated_head_is_handed_over(version, seed):
    """The head at maxm 12 of 32 and 10 sweeps is exported and handed
    over on both backends, for every basis and every start. The export
    keeps its certificate: a residual within REAL_TOL, or a removed
    weight within the truncation of the solve. On "python" the energy of
    the real state is that of the solved one to the removed weight times
    the width of the spectrum (it was 2.4e-7 and 1.5e-8 lower for a
    removed weight of 2.75e-7 and 1.8e-8)."""
    np.random.seed(seed)
    fc = triplet_chain(version, MAXM_TRUNCATED, nsweeps=10)
    c, e0 = solved(fc, NF, 0)
    ex = nrgmps.Export(c)
    last = ex.L - 1
    allowed = nrgmps.truncation_weight(c, last)
    assert (ex.real_residual <= nrgmps.REAL_TOL
            or ex.real_dropped <= allowed)
    assert all(not np.iscomplexobj(A) for A in ex.As)
    norm2 = ex.overlap(ex, last)[0, 0]
    assert norm2 == pytest.approx(1.0, abs=1e-7)
    if version == 3: # real arrays, nothing to remove
        assert ex.real_residual == 0.0 and ex.real_dropped == 0.0
    else:
        # the record of the solve, kept across the promotion to dense
        # indices (measured 1.4e-3 to 1.7e-3 for the bound)
        assert c.head_sweep["energy"] == e0
        assert allowed > 1e-6
        energy = ex.block_matrix(nrgmps.block_hamiltonian(c, last),
                                 last)[0, 0]/norm2
        assert abs(energy - e0) <= 10.0*ex.real_dropped + 1e-9
    for basis in ("plain", "joined", "enriched"):
        r = nrgclustermps.tail_poles(c, 1, TIPS, keep=None, basis=basis,
                                     states=None, su2=False)
        w = np.asarray(r.by_operator["o0_up"][1])
        # v3 truncates whole groups of degenerate singular values, so its
        # bond can stop one multiplet (at most 3 states here) below maxm:
        # 11 of 12 in some starts, seen after the other nrgmps tests
        assert r.chi >= MAXM_TRUNCATED - (2 if version == 3 else 0)
        assert np.all(np.isfinite(w)) and np.sum(w) > 0.0


def dense(Ms):
    """The vector of the MPS arrays Ms (chi_left, d, chi_right)."""
    v = Ms[0].reshape(Ms[0].shape[1], -1)
    for M in Ms[1:]:
        v = np.tensordot(v, M, axes=(-1, 0))
        v = v.reshape(-1, M.shape[2])
    return v.reshape(-1)


def mixture(delta, seed=3, L=4, d=2):
    """|a> + i delta |b>, a and b real normalized product states, as the
    arrays of an MPS of bond 2. Its left bases are closed under
    conjugation, so all that is not real is the relative phase."""
    rng = np.random.RandomState(seed)
    a = [rng.randn(d) for _ in range(L)]
    b = [rng.randn(d) for _ in range(L)]
    a = [x/np.linalg.norm(x) for x in a]
    b = [x/np.linalg.norm(x) for x in b]
    Ms = []
    for j in range(L):
        if j == 0:
            M = np.zeros((1, d, 2), dtype=complex)
            M[0, :, 0], M[0, :, 1] = a[j], 1j*delta*b[j]
        elif j == L - 1:
            M = np.zeros((2, d, 1), dtype=complex)
            M[0, :, 0], M[1, :, 0] = a[j], b[j]
        else:
            M = np.zeros((2, d, 2), dtype=complex)
            M[0, :, 0], M[1, :, 1] = a[j], b[j]
        Ms.append(M)
    return Ms


def gauged(Ms):
    As, _, Cs = task.mixed_gauge([M.copy() for M in Ms])
    return [np.asarray(A) for A in As], [np.asarray(C) for C in Cs]


def test_real_export_takes_what_the_truncation_explains():
    """On |a> + i delta |b> with delta = 1e-2 the real gauge removes a
    weight of order delta^2, at least the imaginary weight of the state
    at its best phase, (1 - |<conj psi|psi>|)/2. With no truncation to
    explain it the state is refused, as before; with enough it comes
    back real and normalized, and dropped is the weight it lost."""
    Ms = mixture(1e-2)
    v = dense(Ms)
    v = v/np.linalg.norm(v)
    best = 0.5*(1.0 - abs(np.dot(v, v)))
    As, Cs = gauged(Ms)
    with pytest.raises(RuntimeError, match="not real up to a phase"):
        nrgmps.real_export(As, Cs)
    out, res, dropped = nrgmps.real_export(As, Cs, allowed=1.0)
    assert res > nrgmps.REAL_TOL
    assert all(not np.iscomplexobj(A) for A in out)
    assert best*(1.0 - 1e-8) - 1e-13 <= dropped < 0.1
    r = dense(out)
    assert np.linalg.norm(r) == pytest.approx(1.0, abs=1e-12)
    assert 1.0 - abs(np.vdot(r, v))**2 == pytest.approx(dropped, abs=1e-12)
    with pytest.raises(RuntimeError, match="truncation of its solve"):
        nrgmps.real_export(As, Cs, allowed=0.5*dropped)


def test_real_export_refuses_a_complex_mixture():
    """|a> + i |b> is not real up to a phase: the real gauge would remove
    a weight of order one, far above the truncation of any solve that
    is worth handing over."""
    As, Cs = gauged(mixture(1.0))
    with pytest.raises(RuntimeError, match="not real up to a phase"):
        nrgmps.real_export(As, Cs, allowed=1e-2)


def test_truncation_weight_reads_the_sweep_record():
    """The bound is the largest discarded weight of the last sweep times
    the number of bonds, and zero for a state with no sweep record."""
    class Chain(object):
        gs_certificate = None
    c = Chain()
    assert nrgmps.truncation_weight(c, 5) == 0.0
    c.gs_certificate = dict(truncerr=2e-4)
    assert nrgmps.truncation_weight(c, 5) == pytest.approx(1e-3)
    c.gs_certificate = dict(truncerr=None)
    assert nrgmps.truncation_weight(c, 5) == 0.0


def test_the_sweep_record_of_a_head_follows_its_state():
    """A head promoted to dense indices loses gs_certificate at its first
    read (a set state has none), so sector_state and head_state keep the
    record of the solve with its energy (keep_sweep_record). It counts
    while the chain still has that energy, and not for a state set or
    solved on the chain afterwards."""
    class Chain(object):
        gs_certificate = dict(truncerr=3e-4)
    c = Chain()
    nrgmps.keep_sweep_record(c, -2.0)
    assert c.head_sweep == dict(truncerr=3e-4, energy=-2.0)
    c.gs_certificate = None # the first read after the promotion
    c.e0 = -2.0 + 1e-13
    assert nrgmps.truncation_weight(c, 5) == pytest.approx(1.5e-3)
    c.e0 = -1.9 # another state on the chain
    assert nrgmps.truncation_weight(c, 5) == 0.0
    c.e0 = -2.0
    c.gs_certificate = dict(truncerr=1e-5) # a new solve has its own record
    assert nrgmps.truncation_weight(c, 5) == pytest.approx(5e-5)
    c.gs_certificate = None
    nrgmps.keep_sweep_record(c, -2.0) # a solve with no record keeps none
    assert c.head_sweep is None
    assert nrgmps.truncation_weight(c, 5) == 0.0
