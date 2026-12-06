"""kernels.make_matvec(in_place=True), which the DMRG local solves and the
Hermitian TDVP steps use, runs the effective-Hamiltonian chain by a plan in
which the vector is never transposed (_plan_vector_in_place). These tests
hold it against the plain ITensor contraction of the same chain, for the
two-site, one-site and zero-site chains, at the edges and in the bulk, real
and complex, and check that a chain it cannot lay out falls back to the
transposing plan, that the default keeps the transposing plan bit for bit,
and that a TDVP step asks for the in-place plan only when its generator is
Hermitian (the non-Hermitian steps, the Lindbladian among them, keep the
transposing plan)."""

import numpy as np
import pytest

from dmrgpy.pyitensor import backend as bk
from dmrgpy.pyitensor import kernels
from dmrgpy.pyitensor.index import Index
from dmrgpy.pyitensor.tensor import ITensor


def _rand(rng, inds, real):
    shape = tuple(ind.dim for ind in inds)
    a = rng.standard_normal(shape)
    if not real:
        a = a + 1j * rng.standard_normal(shape)
    return ITensor(tuple(inds), a)


def _chain(nsite, left, right, real, seed):
    """pieces, order_in, order_out of an nsite effective Hamiltonian, with
    or without the left and right environments."""
    rng = np.random.default_rng(seed)
    chi_l, chi_r, w, d = 7, 5, 4, 3
    l = Index(chi_l, tags="Link")
    r = Index(chi_r, tags="Link")
    lb, rb = l.sim(), r.sim()
    sites = [Index(d, tags="Site") for _ in range(nsite)]
    links = [Index(w, tags="MPOLink") for _ in range(nsite + 1)]
    pieces = []
    order_in, order_out = [], []
    if left:
        pieces.append(_rand(rng, (l, links[0], lb), real))
        order_in.append(l)
        order_out.append(lb)
    for k, s in enumerate(sites):
        inds = ([links[k]] if (left or k > 0) else []) + [s, s.prime(1)] + \
               ([links[k + 1]] if (right or k < nsite - 1) else [])
        pieces.append(_rand(rng, inds, real))
        order_in.append(s)
        order_out.append(s.prime(1))
    if right:
        pieces.append(_rand(rng, (links[nsite], r, rb), real))
        order_in.append(r)
        order_out.append(rb)
    if nsite == 0:
        # the bond chain: L and R share the MPO link
        pieces[1] = _rand(rng, (links[0], r, rb), real)
    return pieces, order_in, order_out


def _reference(pieces, order_in, order_out, v):
    t = ITensor(tuple(order_in), v.reshape(tuple(i.dim for i in order_in)))
    for p in pieces:
        t = t * p
    return t.transpose_to(list(order_out)).reshape(-1)


@pytest.mark.parametrize("real", [False, True])
@pytest.mark.parametrize("nsite,left,right", [
    (2, True, True), (2, False, True), (2, True, False),
    (1, True, True), (1, False, True), (1, True, False), (0, True, True)])
def test_in_place_plan_matches_the_contraction(real, nsite, left, right):
    with bk.real_arithmetic(real):
        pieces, order_in, order_out = _chain(nsite, left, right, real, 5)
        assert kernels._plan_vector_in_place(pieces, order_in, order_out) is not None
        shape = tuple(i.dim for i in order_in)
        rng = np.random.default_rng(1)
        v = rng.standard_normal(int(np.prod(shape)))
        if not real:
            v = v + 1j * rng.standard_normal(v.size)
        mv = kernels._make_matvec_planned(pieces, order_in, shape, order_out,
                                          in_place=True)
        y = mv(v)
        y_ref = _reference(pieces, order_in, order_out, v)
    assert y.dtype == (np.float64 if real else np.complex128)
    assert np.max(np.abs(y - y_ref)) < 1e-12 * np.max(np.abs(y_ref))


def test_a_chain_with_no_contiguous_block_falls_back():
    """A piece that contracts two legs which are not next to each other in
    the vector has no in-place layout; the transposing plan takes it."""
    rng = np.random.default_rng(2)
    a, b, c = Index(3), Index(4), Index(5)
    a2, c2 = a.prime(1), c.prime(1)
    P = _rand(rng, (a, c, a2, c2), False)
    order_in, order_out = [a, b, c], [a2, b, c2]
    assert kernels._plan_vector_in_place([P], order_in, order_out) is None
    v = rng.standard_normal(60) + 0j
    y = kernels._make_matvec_planned([P], order_in, (3, 4, 5), order_out,
                                     in_place=True)(v)
    y_ref = _reference([P], order_in, order_out, v)
    assert np.max(np.abs(y - y_ref)) < 1e-12 * np.max(np.abs(y_ref))


def test_the_default_keeps_the_transposing_plan_bit_for_bit():
    pieces, order_in, order_out = _chain(2, True, True, False, 9)
    shape = tuple(i.dim for i in order_in)
    v = np.random.default_rng(4).standard_normal(int(np.prod(shape))) + 0j
    steps, final_perm = kernels._plan_contraction_chain(pieces, order_in,
                                                        order_out)
    plan, operands = [], []
    for perm_a, shape_a2, perm_b, shape_b2, step_shape, arr in steps:
        operands.append(arr.transpose(perm_b).reshape(shape_b2))
        plan.append((perm_a, perm_a == tuple(range(len(perm_a))), shape_a2,
                     step_shape))
    y_old = kernels._matvec_chain_impl(
        v, tuple(operands), shape, tuple(plan), final_perm,
        final_perm == tuple(range(len(final_perm))))
    y = kernels.make_matvec(pieces, order_in, shape, order_out)(v)
    assert np.array_equal(y, y_old)


def _tdvp_plans(monkeypatch, nonhermitian, num_center):
    """The in_place argument of every matvec one TDVP step builds, on a
    6-site Heisenberg chain, with a non-Hermitian onsite term or not."""
    from dmrgpy import spinchain
    from dmrgpy.pyitensor import tdvp
    n = 6
    sc = spinchain.Spin_Chain(["S=1/2"] * n, itensor_version="python")
    h = sum(sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
            + sc.Sz[i] * sc.Sz[i + 1] for i in range(n - 1))
    sc.maxm = 8
    sc.set_hamiltonian(h)
    psi = sc.get_gs().cpp_handle.copy()
    if nonhermitian:
        h = h + 0.3j * sc.Sz[0]
    H = sc._session._mpo(h.to_terms())
    seen = []
    real = kernels.make_matvec

    def spy(*a, **k):
        seen.append(k.get("in_place", False))
        return real(*a, **k)

    monkeypatch.setattr(kernels, "make_matvec", spy)
    with bk.pad_bonds_suspended():
        tdvp.tdvp_step(psi, H, 0.05, cutoff=1e-12, maxdim=8,
                       num_center=num_center)
    return seen


@pytest.mark.parametrize("num_center", [2, 1])
def test_a_hermitian_tdvp_step_takes_the_in_place_plan(monkeypatch,
                                                       num_center):
    """Two-site (two-site and one-site chains) and one-site TDVP (one-site
    and zero-site chains): every local matvec of a Hermitian step is the
    in-place one, every one of a non-Hermitian step the transposing one."""
    seen = _tdvp_plans(monkeypatch, False, num_center)
    assert seen and all(seen)
    seen = _tdvp_plans(monkeypatch, True, num_center)
    assert seen and not any(seen)


def test_the_tdvp_switch_turns_the_in_place_plan_off(monkeypatch):
    from dmrgpy.pyitensor import tdvp
    monkeypatch.setattr(tdvp, "IN_PLACE_HERMITIAN", False)
    seen = _tdvp_plans(monkeypatch, False, 2)
    assert seen and not any(seen)
