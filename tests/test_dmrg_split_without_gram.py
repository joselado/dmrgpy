"""The local solves of pyitensor's dmrg() and dmrg_excited() split the
two-site tensor by the thin SVD with no attempt at svd()'s Gram route
(dmrg._DMRG_SPLIT_GRAM), which on most bulk bonds was thrown away for the
exact SVD anyway. These tests hold the split against svd() with its Gram
route: the same kept dimension, discarded weight and truncated tensor, both
sides orthonormal, a real split that stays real; and check that a sweep
never calls the Gram route while every other caller still does."""

import numpy as np
import pytest

from dmrgpy import spinchain
from dmrgpy.pyitensor import backend as bk
from dmrgpy.pyitensor import dmrg as dm
import importlib
svdmod = importlib.import_module("dmrgpy.pyitensor.svd")
from dmrgpy.pyitensor.mpsalgebra import randomMPS
from dmrgpy.pyitensor.mpscontainer import _link_at
from dmrgpy.pyitensor.tensor import ITensor


def _state(real, seed):
    """A random 10-site spin-1/2 MPS at bond dimension 32, and a random
    two-site tensor at bond (5, 6), whose left and right blocks are 32
    and 32 states, so that svd()'s Gram route applies to it."""
    np.random.seed(seed)
    sc = spinchain.Spin_Chain([2] * 10, itensor_version="python")
    sc.set_hamiltonian(sum(sc.Sz[k] * sc.Sz[k + 1] for k in range(9)))
    psi = randomMPS(sc._session.sites, 32)
    i = 5
    theta = psi.A(i) * psi.A(i + 1)
    rng = np.random.default_rng(seed)
    shape = tuple(ind.dim for ind in theta.inds)
    a = rng.standard_normal(shape) * np.exp(-rng.uniform(0, 3, shape))
    if not real:
        a = a + 1j * rng.standard_normal(shape)
    return psi, i, ITensor(theta.inds, a)


def _dense(T, inds):
    return np.asarray(T.transpose_to(list(inds)))


@pytest.mark.parametrize("real", [False, True])
@pytest.mark.parametrize("direction", ["right", "left"])
@pytest.mark.parametrize("cutoff,maxdim", [(1e-3, 12), (1e-12, None)])
def test_split_agrees_with_the_gram_route(real, direction, cutoff, maxdim):
    with bk.real_arithmetic(real):
        psi, i, theta = _state(real, 3)
        left_link = _link_at(psi, i, i - 1)
        s_i = next(ind for ind in psi.A(i).inds if ind.hastags("Site"))
        U, S, V, spec_ref = svdmod.svd(theta, [left_link, s_i], cutoff=cutoff,
                                       maxdim=maxdim)
        ref = U * S * V
        spec = dm._apply_local_update(psi, i, theta, cutoff, maxdim,
                                      direction, gram=False)
        A, B = psi.A(i), psi.A(i + 1)
        out = A * B
    order = list(theta.inds)
    keep = len(spec.eigs())
    assert keep == len(spec_ref.eigs())
    assert spec.truncerr == pytest.approx(spec_ref.truncerr, rel=1e-8,
                                          abs=1e-15)
    assert np.max(np.abs(_dense(out, order) - _dense(ref, order))) < 1e-10
    bond = next(ind for ind in B.inds if ind in A.inds)
    if direction == "right":
        m = _dense(A, [left_link, s_i, bond]).reshape(-1, keep)
        assert psi.center == i + 1
    else:
        m = _dense(B, [bond] + [ind for ind in B.inds if ind != bond])
        m = m.reshape(keep, -1).conj().T
        assert psi.center == i
    assert np.max(np.abs(m.conj().T @ m - np.eye(keep))) < 1e-12
    want = np.float64 if real else np.complex128
    assert A.array.dtype == want and B.array.dtype == want


def test_a_sweep_never_tries_the_gram_route(monkeypatch):
    """Inside the local splits of a ground-state solve the Gram route is
    never entered; the same solve still uses it elsewhere (svd() of the
    random start and of the canonical forms), so the spy does count."""
    inside = [False]
    in_split, outside = [], []
    gram = svdmod._gram_spectrum
    update = dm._apply_local_update

    def spy_gram(*args):
        (in_split if inside[0] else outside).append(1)
        return gram(*args)

    def spy_update(*args, **kwargs):
        inside[0] = True
        try:
            return update(*args, **kwargs)
        finally:
            inside[0] = False

    monkeypatch.setattr(svdmod, "_gram_spectrum", spy_gram)
    monkeypatch.setattr(dm, "_apply_local_update", spy_update)
    n = 12
    sc = spinchain.Spin_Chain(["1/2"] * n, itensor_version="python")
    sc.set_hamiltonian(sum(sc.SS(k, k + 1) for k in range(n - 1)))
    sc.maxm, sc.nsweeps = 32, 3
    np.random.seed(1)
    sc.gs_energy(mode="DMRG")
    assert not in_split
    psi, i, theta = _state(False, 4)
    left_link = _link_at(psi, i, i - 1)
    s_i = next(ind for ind in psi.A(i).inds if ind.hastags("Site"))
    svdmod.svd(theta, [left_link, s_i])
    assert outside
