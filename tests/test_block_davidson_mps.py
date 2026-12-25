"""algebra/blockdavidson.py's block_davidson_mps: Phase 3 of
docs/nh_eigensolver_plan.md, the block Davidson solver on MPS. The gate
itself ran on 10 sites (docs/nh_eigensolver_plan/phase3_gate*.out); these
tests pin the same properties on smaller chains: the returned levels are
the lowest of dense eig as a set, the returned residual is the measured one
of the returned state, a converged pair is below the tolerance, a pair the
bond dimension limits is returned with a warning that names maxm, and the
distance to the level is below 50 times the residual, the factor of the
gate.
"""
import warnings

import numpy as np
import pytest
import scipy.linalg as dlg
import scipy.sparse as sp

from dmrgpy import cppext
from dmrgpy.algebra import algebra, blockdavidson
from dmrgpy.mpsalgebra import residual_norm_untruncated

from test_block_davidson import pt_chain, nonreciprocal_chain


BACKENDS = ["python"] + ([3] if cppext.available(3) else [])


def _exact(chain_fn, n):
    ed, _ = chain_fn(n)
    w = dlg.eigvals(sp.csr_matrix(ed.get_ED_obj().get_hamiltonian()).toarray())
    return w[algebra.eigen_order(w)]


def _mps_chain(chain_fn, n, backend, maxm, cutoff=1e-12):
    ch, h = chain_fn(n)
    if backend == "python": ch.setup_python()
    else: ch.setup_cpp(version=backend)
    ch.maxm, ch.cutoff = maxm, cutoff
    ch.set_hamiltonian(h)
    return ch, h


def _check_levels(es, rs, wo, rscale, e_id):
    """Every returned value is matched to a distinct exact level, at a
    distance below 50 times its absolute residual, and the matched exact
    levels are the lowest ones: their real parts, exact values and not
    computed ones, are those of the first len(es) levels of dense eig to
    1e-8, so a skipped level fails unless it is tied in real part with a
    returned one."""
    left = list(wo)
    matched = []
    for e, r in zip(es, rs):
        d = [abs(e - x) for x in left]
        k = int(np.argmin(d))
        assert d[k] < 50 * r * (rscale + abs(e - e_id)) + 1e-10, (e, d[k], r)
        matched.append(left.pop(k))
    assert np.allclose(np.sort(np.real(matched)),
                       np.sort(np.real(wo[:len(es)])), atol=1e-8, rtol=0)


def _check_pairs(ch, h, es, xs, rs, rscale, e_id, independent=True):
    """The returned energy is the Rayleigh quotient of the returned state,
    and the returned residual is its residual at that energy: once through
    the session's untruncated residual_norm, which the solver uses, and
    once through <x|H^dag H|x> - |E|^2 with H^dag H as its own MPO, which
    shares nothing with the solver (its floor in double precision is a
    residual of about 1e-7)."""
    hh = h.get_dagger() * h
    for e, x, r in zip(es, xs, rs):
        assert abs(x.dot(x) - 1.) < 1e-8
        assert abs(complex(x.aMb(h, x)) - e) < 1e-10 * (1 + abs(e))
        rr = residual_norm_untruncated(ch, h, x, x * complex(e))
        ra = r * (rscale + abs(e - e_id))
        assert rr == pytest.approx(ra, rel=1e-3)
        if independent:
            r2 = (complex(x.aMb(hh, x)) - abs(e)**2).real
            assert abs(np.sqrt(max(r2, 0.)) - ra) < 0.05 * ra + 3e-7, (r2, ra)


@pytest.mark.parametrize("backend", BACKENDS)
def test_nonreciprocal_converges_and_matches_ed(backend):
    n, nwant = 6, 2
    wo = _exact(nonreciprocal_chain, n)
    ch, h = _mps_chain(nonreciprocal_chain, n, backend, maxm=64)
    with warnings.catch_warnings():
        warnings.simplefilter("error") # a converged run is silent
        es, xs, rs, info = blockdavidson.block_davidson_mps(ch, h, nwant)
    assert info["converged"]
    assert len(es) >= nwant
    tol = max(blockdavidson.MPS_TOL_MIN,
              blockdavidson.MPS_CUTOFF_FACTOR * np.sqrt(ch.cutoff))
    assert np.all(rs <= tol)
    rscale, e_id = blockdavidson._scale(h)
    _check_levels(es, rs, wo, rscale, e_id)
    _check_pairs(ch, h, es, xs, rs, rscale, e_id)


def test_pt_degenerate_copies_python():
    """The PT chain has levels with one real part, two of them exactly
    degenerate: both copies come back, as independent states."""
    n, nwant = 6, 4
    wo = _exact(pt_chain, n)
    ch, h = _mps_chain(pt_chain, n, "python", maxm=64)
    es, xs, rs, info = blockdavidson.block_davidson_mps(ch, h, nwant, seed=1)
    assert info["converged"]
    rscale, e_id = blockdavidson._scale(h)
    _check_levels(es, rs, wo, rscale, e_id)
    _check_pairs(ch, h, es, xs, rs, rscale, e_id)
    G = np.array([[a.dot(b) for b in xs] for a in xs])
    # measured 0.26 (seed 1): the two copies of the degenerate level have
    # an overlap of about 0.6; a state returned twice would give 0
    assert np.linalg.svd(G, compute_uv=False).min() > 0.1


@pytest.mark.parametrize("backend", BACKENDS)
def test_truncated_pair_is_returned_with_a_warning_naming_maxm(backend):
    """At maxm=2 the 6-site PT chain cannot hold its eigenstates: the
    measured residuals stay above the tolerance, the stall triggers the
    measurement, and the pair comes back locked with a warning that names
    the bond dimension, never as converged."""
    ch, h = _mps_chain(pt_chain, 6, backend, maxm=2)
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        es, xs, rs, info = blockdavidson.block_davidson_mps(ch, h, 1, mmax=12)
    assert not info["converged"]
    assert info["locked"] and info["measures"] >= blockdavidson.MPS_MEASURES
    msgs = [str(w.message) for w in wl if "block_davidson_mps" in str(w.message)]
    assert any("maxm=2" in m for m in msgs), msgs
    tol = max(blockdavidson.MPS_TOL_MIN,
              blockdavidson.MPS_CUTOFF_FACTOR * np.sqrt(ch.cutoff))
    assert np.max(rs) > tol
    rscale, e_id = blockdavidson._scale(h)
    _check_pairs(ch, h, es, xs, rs, rscale, e_id, independent=False)


def test_budget_without_truncation_is_not_blamed_on_maxm():
    """At maxm=64 nothing truncates on 6 sites, so a pair that does not
    reach an unreachable tolerance is never locked: the run ends on the
    budget, says so, and does not name maxm."""
    ch, h = _mps_chain(nonreciprocal_chain, 6, "python", maxm=64)
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        es, xs, rs, info = blockdavidson.block_davidson_mps(ch, h, 2,
                tol=1e-14, maxmv=120)
    assert not info["converged"] and not info["locked"]
    msgs = [str(w.message) for w in wl if "block_davidson_mps" in str(w.message)]
    assert any("budget" in m for m in msgs), msgs
    assert not any("maxm=" in m for m in msgs), msgs
    rscale, e_id = blockdavidson._scale(h)
    _check_pairs(ch, h, es, xs, rs, rscale, e_id, independent=False)


def test_direction_sum_python():
    n, nwant = 6, 2
    wo = _exact(nonreciprocal_chain, n)
    ch, h = _mps_chain(nonreciprocal_chain, n, "python", maxm=64)
    es, xs, rs, info = blockdavidson.block_davidson_mps(ch, h, nwant,
            direction="sum")
    assert info["converged"]
    rscale, e_id = blockdavidson._scale(h)
    _check_levels(es, rs, wo, rscale, e_id)


def test_refusals():
    ch, h = _mps_chain(nonreciprocal_chain, 4, "python", maxm=16)
    with pytest.raises(ValueError, match="direction"):
        blockdavidson.block_davidson_mps(ch, h, 1, direction="krylov")
    with pytest.raises(ValueError, match="mmax"):
        blockdavidson.block_davidson_mps(ch, h, 2, mmax=10)
    ch.set_conserved_sector(Nf=2)
    with pytest.raises(ValueError): # H leaves the sector
        blockdavidson.block_davidson_mps(ch, h + ch.C[0]*ch.C[1], 1)
    ed, h = nonreciprocal_chain(4)
    ed.itensor_version = 2
    with pytest.raises(NotImplementedError, match="python"):
        blockdavidson.block_davidson_mps(ed, h, 1)


def test_jax_backend_agrees_with_numpy():
    """The solver takes no array namespace of its own: on pyitensor's JAX
    backend (on the CPU here) it returns the levels and residuals of the
    NumPy run, within the solver's own tolerance."""
    pytest.importorskip("jax")
    from dmrgpy.pyitensor import backend as bk
    n, nwant = 4, 1
    out = {}
    try:
        for name in ("numpy", "jax"):
            bk.set_backend(name)
            ch, h = _mps_chain(nonreciprocal_chain, n, "python", maxm=64)
            es, xs, rs, info = blockdavidson.block_davidson_mps(ch, h, nwant)
            assert info["converged"]
            out[name] = (np.sort_complex(np.asarray(es)), rs)
    finally:
        bk.set_backend("numpy")
    tol = max(blockdavidson.MPS_TOL_MIN,
              blockdavidson.MPS_CUTOFF_FACTOR * np.sqrt(1e-12))
    # a conjugate pair has two levels with one real part, so sort_complex
    # orders it by rounding: match each level to its nearest partner
    a, b = out["jax"][0], out["numpy"][0]
    dist = np.abs(a[:, None] - b[None, :])
    assert np.all(dist.min(axis=1) < 50 * tol)
    assert np.all(dist.min(axis=0) < 50 * tol)
    assert np.all(out["jax"][1] <= tol)
