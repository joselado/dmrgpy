"""Regressions of the 2026-12-13 hunt over the infinite chain.

* The grouped VUMPS correlator of `"python"` (`pyitensor.vumps.
  two_point_correlator`, one- and two-site cells with nearest-cell
  couplings) built two rank-4 (D,D,D,D) transfer tensors per call once the
  separation passed one cell, 16*D^4 bytes each. It now walks the grouped
  AR matrix-free, and must give the number of the sequential reader
  (`pyitensor.vumps_ms.two_point_correlator`) on the same state.
* `overlap` took a dense `eigvals` of the composed D^2 x D^2 transfer
  matrix; it is now a matrix-free Arnoldi above `idmrg._DENSE_EIG_MAX`
  and must give the same spectral radius.
* `vev`/`correlator` (and every other reader) reused the stored state
  after a change of `maxm`, and returned the old bond dimension's number
  bit for bit. A reader now solves again when the settings the solve read
  have changed (`Infinite_Many_Body_Chain._stored_state_holds`), and only
  then.
"""
import tracemalloc
import types
import warnings

import numpy as np
import pytest

from dmrgpy import cppext
from dmrgpy import infinitechain
from dmrgpy.pyitensor import idmrg
from dmrgpy.pyitensor import vumps
from dmrgpy.pyitensor import vumps_ms
from dmrgpy.pyitensor.sites import SiteX

BACKENDS = ["python",
            pytest.param(3, marks=pytest.mark.skipif(
                not cppext.available(3), reason="needs the mpscpp3 extension"))]


# -- the grouped correlator against the sequential one ------------------------

def _rice_mele(maxm):
    """Rice-Mele chain on a two-site cell: hoppings 1.0 and 0.45, onsite
    energies +-0.35, spinless fermions. Gapped, so VUMPS converges at a
    small bond dimension, and fermionic, so the Jordan-Wigner string on the
    crossed cells is exercised."""
    t, eps = (1.0, 0.45), (0.35, -0.35)
    ic = infinitechain.Infinite_Many_Body_Chain([0, 0], itensor_version="python")
    ic.gs_method = "vumps"
    ic.maxm, ic.maxiter, ic.etol, ic.vumps_nrestarts = maxm, 200, 1e-11, 2
    g = ic.get_operator
    h = 0
    for i in range(2):
        j, grp = (i + 1, "C") if i == 0 else (0, "R")
        h = h + t[i] * (g("Cdag", i, "C") * g("C", j, grp)
                        + g("Cdag", j, grp) * g("C", i, "C"))
        h = h + eps[i] * g("N", i, "C")
    ic.set_hamiltonian(h)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        ic.gs_energy()
    return ic


def _per_site_tensors(res):
    """The per-site tensors of a grouped two-site VUMPS state, exact (no
    truncation): the grouped index is i0*d1 + i1 (site 0 slowest, the order
    of `vumps._embed_group_operator`), and an SVD of AR as a
    (D d0) x (d1 D) matrix splits it into AR0 = U S and AR1 = Vh, with Vh
    square and unitary when d0 = d1. AC0 = AC Vh^dag puts the centre on
    site 0, and the SVD of AC itself gives AC1 = S Vh with the centre on
    site 1."""
    D = res.AR.shape[0]
    d0, d1 = res.sites_uc.dim(1), res.sites_uc.dim(2)
    assert d0 == d1
    U, S, Vh = np.linalg.svd(res.AR.reshape(D * d0, d1 * D), full_matrices=False)
    k = S.size
    AR0 = (U * S).reshape(D, d0, k)
    AR1 = Vh.reshape(k, d1, D)
    AC_mat = res.AC.reshape(D * d0, d1 * D)
    AC0 = (AC_mat @ Vh.conj().T).reshape(D, d0, k)
    _U2, S2, Vh2 = np.linalg.svd(AC_mat, full_matrices=False)
    AC1 = (S2[:, None] * Vh2).reshape(S2.size, d1, D)
    # The sequential reader walks AR only to the right of the centre: AR1
    # after AC0 (on the Vh bond) and AR0 after AC1 (on the cell boundary).
    # What is left of AC1 is the left-isometric U2, so it closes to the
    # identity as the reader assumes.
    return [AC0, AC1], [AR0, AR1]


@pytest.mark.parametrize("pair", [("N", "N"), ("Cdag", "C")])
def test_grouped_correlator_equals_sequential(pair):
    """Same number to 1e-12 for every r up to three cells past the first
    one, from both sites of the cell. PREDICTION: agreement at about 1e-14,
    as measured on random tensors (cand1: 4.4e-15 to 1.6e-14)."""
    ic = _rice_mele(12)
    res = ic._vumps_result
    assert not getattr(res, "multisite", False)
    AC_list, AR_list = _per_site_tensors(res)
    a, b = pair
    for p_i in (0, 1):
        for r in range(0, 8):
            grouped = vumps.two_point_correlator(res, a, p_i, b, r)
            seq = vumps_ms.two_point_correlator(
                AC_list, AR_list, res.sites_uc, 2, a, p_i, b, r)
            assert abs(grouped - seq) < 1e-12, (pair, p_i, r, grouped, seq)


def _random_one_site_state(D, seed):
    rng = np.random.default_rng(seed)
    AC = rng.normal(size=(D, 2, D)) + 1j * rng.normal(size=(D, 2, D))
    AR = (rng.normal(size=(D, 2, D)) + 1j * rng.normal(size=(D, 2, D))) / np.sqrt(D)
    res = types.SimpleNamespace(n_uc=1, sites_uc=SiteX([2]), AC=AC, AR=AR,
                                multisite=False)
    return res


def test_grouped_correlator_equals_sequential_on_random_tensors():
    """The two formulas are the same for any tensors (only the trace
    closure is used), so random AC/AR at D=24 isolate the reader."""
    res = _random_one_site_state(24, 1)
    for r in (1, 2, 3, 4):
        grouped = vumps.two_point_correlator(res, "Sz", 0, "Sz", r)
        seq = vumps_ms.two_point_correlator([res.AC], [res.AR], res.sites_uc,
                                            1, "Sz", 0, "Sz", r)
        assert abs(grouped - seq) <= 1e-12 * max(1.0, abs(seq))


def test_grouped_correlator_builds_no_rank4_tensor(monkeypatch):
    """No einsum to a (D,D,D,D) transfer tensor, and a tracemalloc peak
    below 4*16*D^3 bytes at D=24 (the rank-4 tensor alone is 16*D^4 =
    5.3 MB there; cand1 measured a 10.7 MB peak before the change).
    PREDICTION: peak about 0.1 MB."""
    D = 24
    res = _random_one_site_state(D, 2)
    vumps.two_point_correlator(res, "Sz", 0, "Sz", 3)   # warm-up
    real_einsum = np.einsum

    def guarded(subscripts, *operands, **kwargs):
        if isinstance(subscripts, str) and subscripts.replace(" ", "").endswith("->lLrR"):
            raise AssertionError("rank-4 transfer tensor built: " + subscripts)
        return real_einsum(subscripts, *operands, **kwargs)

    monkeypatch.setattr(np, "einsum", guarded)
    tracemalloc.start()
    try:
        vumps.two_point_correlator(res, "Sz", 0, "Sz", 3)
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert peak < 4 * 16 * D**3, peak


# -- overlap: matrix-free spectral radius ------------------------------------

def _dense_radius(Es):
    T4 = idmrg._compose_chain(Es)
    n = T4.shape[0] * T4.shape[1]
    return float(np.max(np.abs(np.linalg.eigvals(T4.reshape(n, n)))))


def _no_dense_route(monkeypatch):
    """Make the dense fallback raise, so a test of the Arnoldi route cannot
    pass through it silently."""
    def refuse(_Es):
        raise AssertionError("the dense route ran")
    monkeypatch.setattr(idmrg, "_compose_chain", refuse)


@pytest.mark.parametrize("n_uc,D_ket,D_bra", [(1, 12, 12), (2, 10, 10),
                                               (1, 12, 9)])
def test_spectral_radius_matches_dense(monkeypatch, n_uc, D_ket, D_bra):
    """Self and mixed chains, the mixed one with different bond dimensions
    on the two sides, all above the dense threshold (n = 100 to 144).
    PREDICTION: relative difference about 1e-14, and ARPACK converges at
    k=1 on these random chains."""
    rng = np.random.default_rng(3)

    def cell(D):
        return [(rng.normal(size=(D, 2, D)) + 1j * rng.normal(size=(D, 2, D)))
                / np.sqrt(2 * D) for _ in range(n_uc)]

    ket, bra = cell(D_ket), cell(D_bra)
    chains = [idmrg._transfer_chain(ket, n_uc),
              idmrg._transfer_chain(ket, n_uc, bra_list=bra)]
    dense = [_dense_radius(Es) for Es in chains]
    _no_dense_route(monkeypatch)
    for Es, ref in zip(chains, dense):
        assert infinitechain._transfer_spectral_radius(Es) == pytest.approx(
            ref, rel=1e-10)


def _tfim(g, maxm, backend="python", gs_method="vumps"):
    ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version=backend)
    ic.gs_method = gs_method
    ic.maxm, ic.maxiter, ic.etol, ic.vumps_nrestarts = maxm, 200, 1e-11, 2
    ic.set_hamiltonian(-4.0 * ic.SxC[0] * ic.SxR[0] - 2.0 * g * ic.SzC[0])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        ic.gs_energy()
    return ic


def test_overlap_radius_on_solved_states(monkeypatch):
    """On solved TFIM states at maxm=12 (a 144 x 144 transfer matrix,
    above the dense threshold): two different states, and a state in the
    ordered phase against its spin-flipped copy, built by hand as
    (2 Sz) applied to the physical leg of AL (the tied pair of opposite
    sign). The Arnoldi radius equals the dense one, and the public
    self-overlap is 1 with the dense route switched off. PREDICTION: ARPACK
    converges at k=1 on the tied pair too, and the radii agree to 1e-12."""
    a, b, ordered = _tfim(1.5, 12), _tfim(2.5, 12), _tfim(0.5, 12)
    AL_a, AL_b = a._vumps_result.AL, b._vumps_result.AL
    AL_o = ordered._vumps_result.AL
    two_sz = 2 * a._vumps_result.sites_uc.site_type(1).matrix("Sz")
    AL_f = two_sz.T @ AL_o                      # einsum('io,lir->lor')
    chains = [idmrg._transfer_chain([AL_a], 1),
              idmrg._transfer_chain([AL_a], 1, bra_list=[AL_b]),
              idmrg._transfer_chain([AL_o], 1, bra_list=[AL_f])]
    dense = [_dense_radius(Es) for Es in chains]
    _no_dense_route(monkeypatch)
    for Es, ref in zip(chains, dense):
        assert infinitechain._transfer_spectral_radius(Es) == pytest.approx(
            ref, rel=1e-10, abs=1e-12)
    assert a.overlap(a) == pytest.approx(1.0, abs=1e-8)


# -- a stored state is used only with the settings it was solved with ---------

def _aklt(backend, maxm):
    """The AKLT chain, H = sum S.S + (1/3)(S.S)^2 on S=1 sites, whose exact
    ground state has bond dimension 2: energy -2/3 per site and
    <Sz_0 Sz_r> = (4/3)(-1/3)^r. At maxm=1 the best state is a product
    state with <Sz Sz>_r = <Sz>^2, far from it."""
    ic = infinitechain.Infinite_Spin_Chain(["1"], itensor_version=backend)
    Sc = [ic.SxC[0], ic.SyC[0], ic.SzC[0]]
    Sr = [ic.SxR[0], ic.SyR[0], ic.SzR[0]]
    h = 0
    for x in range(3):
        h = h + Sc[x] * Sr[x]
    for x in range(3):
        for y in range(3):
            h = h + (1. / 3.) * Sc[x] * Sc[y] * Sr[x] * Sr[y]
    ic.set_hamiltonian(h)
    ic.gs_method = "vumps"
    ic.maxm, ic.maxiter, ic.etol, ic.vumps_nrestarts = maxm, 300, 1e-12, 3
    return ic


def _quiet(f, *args):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return f(*args)


@pytest.mark.parametrize("backend", BACKENDS)
def test_a_change_of_maxm_solves_again(backend):
    """The measured case (cand2), on a model whose answer at the new maxm
    is exact and so does not depend on the random start: a solve at
    maxm=1, then maxm=2, then a correlator. It must be that of a fresh
    maxm=2 chain to 1e-10 and the exact AKLT value, and ic.e0 that of the
    new solve. PREDICTION: c(r=2) = 4/27 = 0.148148 to 1e-9 on both
    backends; the stale value was about 0 (a product state)."""
    ic = _aklt(backend, 1)
    _quiet(ic.gs_energy)
    stale = [complex(_quiet(ic.correlator, "Sz", 0, "Sz", r)) for r in (1, 2, 3)]
    ic.maxm = 2
    after = [complex(_quiet(ic.correlator, "Sz", 0, "Sz", r)) for r in (1, 2, 3)]
    fresh_chain = _aklt(backend, 2)
    _quiet(fresh_chain.gs_energy)
    fresh = [complex(_quiet(fresh_chain.correlator, "Sz", 0, "Sz", r))
             for r in (1, 2, 3)]
    for r, c_after, c_fresh in zip((1, 2, 3), after, fresh):
        assert abs(c_after - c_fresh) < 1e-10
        assert c_after.real == pytest.approx((4. / 3.) * (-1. / 3.) ** r, abs=1e-8)
    assert abs(stale[1] - after[1]) > 1e-3
    assert ic.e0 == pytest.approx(-2. / 3., abs=1e-8)
    assert _quiet(ic.vev, "Sz", 0) == pytest.approx(0.0, abs=1e-8)


def _count_solves(ic):
    calls = []
    solve = ic.gs_energy

    def counting():
        calls.append(1)
        return solve()

    ic.gs_energy = counting
    return calls


def _read(ic):
    _quiet(ic.vev, "Sz", 0)
    _quiet(ic.correlator, "Sz", 0, "Sz", 2)


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("gs_method", ["vumps", "idmrg"])
def test_no_new_solve_when_nothing_changed(backend, gs_method):
    """No solve while the settings are those of the stored state, one solve
    after a change of a setting the solve reads, and none after a change of
    one it does not read (cutoff on VUMPS, verbose everywhere)."""
    ic = _tfim(1.5, 4, backend=backend, gs_method=gs_method)
    calls = _count_solves(ic)
    _read(ic)
    _read(ic)
    assert len(calls) == 0
    ic.verbose = ic.verbose
    ic.maxm = 4                      # the same value: nothing changed
    _read(ic)
    assert len(calls) == 0
    ic.cutoff = 1e-9
    _read(ic)
    assert len(calls) == (1 if gs_method == "idmrg" else 0)
    ic.maxm = 5
    _read(ic)
    _read(ic)
    assert len(calls) == (2 if gs_method == "idmrg" else 1)


def test_a_switch_of_gs_method_solves_again():
    ic = _tfim(1.5, 4, gs_method="vumps")
    calls = _count_solves(ic)
    ic.gs_method = "idmrg"
    _read(ic)
    assert len(calls) == 1
    _read(ic)
    assert len(calls) == 1


def test_a_derived_state_is_never_solved_again():
    """A chain from apply_operator holds a state that depends on no
    setting, and gs_energy refuses it: a change of maxm there must not
    reach gs_energy."""
    ic = _tfim(1.5, 4)
    same = ic.apply_operator(ic.get_operator("Id", 0))
    same.maxm = 7
    calls = _count_solves(same)
    _read(same)
    assert len(calls) == 0
