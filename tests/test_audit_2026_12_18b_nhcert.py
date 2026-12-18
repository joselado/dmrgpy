"""Regressions for finding 4 of the 2026-12-18b hole hunt: the certificate
of a non-Hermitian pair is its exact residual.

The certificate of NH-DMRG and of the imaginary-time route,
max(||H r - E r||, ||H^dag l - E* l||)/(c + |E - e_id|), was formed with
MPS products and sums truncated at maxm and cutoff. Where maxm limits the
pair it read 2.5 to 21 times low, and on the Heisenberg chain with
0.3i Sz_0 pairs passed with no warning at a true residual of 1.6 to 14
times the tolerance. The truncated residual still decides the retries and
the route; the stored certificate, the backward error and the warning use
the residual formed with nothing truncated.

The reference is the residual of the same pair formed densely: both MPS
contracted to vectors of 2^n amplitudes from their site arrays and the ED
matrix of H applied, with the basis map fixed by expectation values of
the pair. It is compared at 2%, since the exact residual on v3 and
"python" may be the norm of a random sketch, low by less than 1%."""

import itertools
import warnings

import numpy as np
import pytest
import scipy.sparse as sp

from dmrgpy import cppext, nhdmrg, spinchain

VERSIONS = [
    pytest.param("python", id="python"),
    pytest.param(3, id="v3", marks=pytest.mark.skipif(
        not cppext.available(3),
        reason="requires the compiled mpscpp3 (ITensor v3) extension")),
]
TOL = 1e-4  # the default tolerance of the certificate


def _chain(n, maxm, version, cutoff=None):
    """The Heisenberg chain with an imaginary field 0.3i on its first site"""
    sc = spinchain.Spin_Chain([2] * n, itensor_version=version)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1] \
            + sc.Sz[i] * sc.Sz[i + 1]
    h = h + 0.3j * sc.Sz[0]
    sc.set_hamiltonian(h)
    sc.maxm = maxm
    if cutoff is not None:
        sc.cutoff = cutoff
    return sc, h


def _ed(sc, op):
    return sp.csr_matrix(sc.get_ED_obj().get_operator(op))


def _vector(sc, psi):
    v = np.ones((1, 1), dtype=complex)
    for a in sc._session.mps_site_arrays(psi.cpp_handle):
        a = np.asarray(a)
        v = np.einsum("sl,lpr->spr", v, a).reshape(-1, a.shape[2])
    return v[:, 0]


def _dense_pair(sc, h, psil, psir):
    """The pair as vectors of the ED basis: of the four maps (sites
    reversed or not, local basis flipped or not) the one that gives the
    pair's own <Sz_0>, <Sz_n-1>, <Sx_0 Sy_1> and <l|H|r>"""
    n = sc.ns
    ops = [sc.Sz[0], sc.Sz[n - 1], sc.Sx[0] * sc.Sy[1]]
    want = [psir.aMb(o, psir) for o in ops] + [psil.aMb(h, psir)]
    M = _ed(sc, h)
    mats = [_ed(sc, o) for o in ops]
    vr0, vl0 = _vector(sc, psir), _vector(sc, psil)
    best = None
    for rev, flip in itertools.product((False, True), (False, True)):
        def to_ed(v):
            t = v.reshape((2,) * n)
            if flip:
                t = t[(slice(None, None, -1),) * n]
            if rev:
                t = t.transpose(list(range(n))[::-1])
            return t.reshape(-1)
        vr, vl = to_ed(vr0), to_ed(vl0)
        got = [np.vdot(vr, O @ vr) for O in mats] + [np.vdot(vl, M @ vr)]
        miss = max(abs(a - b) for a, b in zip(got, want))
        if best is None or miss < best[0]:
            best = (miss, vr, vl)
    assert best[0] < 1e-10
    return M, best[1], best[2]


def _dense_certificate(sc, h, E, psil, psir, A=None):
    """max(||H r - E A r||, ||H^dag l - E* A l||) over the certificate's
    scale, with A the identity or a metric"""
    M, vr, vl = _dense_pair(sc, h, psil, psir)
    if A is None:
        rscale, e_id = nhdmrg._residual_scale(h.to_terms())
        den = rscale + abs(E - e_id)
        Ar, Al = vr, vl
    else:
        rscale, shift, a_scale = nhdmrg._generalized_residual_scale(
            h.to_terms(), A.to_terms())
        den = rscale + abs(E - shift) * a_scale
        Am = _ed(sc, A)
        Ar, Al = Am @ vr, Am @ vl
    dr = np.linalg.norm(M @ vr - E * Ar)
    dl = np.linalg.norm(M.conj().T @ vl - np.conj(E) * Al)
    return max(dr, dl) / den


def _stored_pair(sc):
    psil, wf0 = sc.nh_left_wf, sc.wf0
    return psil, wf0 * (1. / psil.dot(wf0))


def _runtime_warnings(f):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        out = f()
    return out, [str(x.message) for x in w
                 if issubclass(x.category, RuntimeWarning)]


@pytest.mark.parametrize("version", VERSIONS)
def test_gs_energy_warns_when_maxm_limits_the_pair(version):
    """8 sites at maxm=8: the level is right, the pair is not an eigenpair
    to 1e-4. The truncated certificate read 7.8e-5 and passed with no
    warning; the exact one is 8.6e-4, and the dense residual agrees."""
    np.random.seed(0)
    sc, h = _chain(8, 8, version)
    e_ed = min(np.linalg.eigvals(_ed(sc, h).toarray()), key=lambda z: z.real)
    E, msgs = _runtime_warnings(sc.gs_energy)
    assert abs(E - e_ed) < 1e-4
    assert any("maxm" in m for m in msgs)
    assert sc._gs_unconverged is not None
    dense = _dense_certificate(sc, h, E, *_stored_pair(sc))
    assert dense > TOL
    assert sc._nh_last_residual[0] == pytest.approx(dense, rel=0.02)


@pytest.mark.parametrize("version", [VERSIONS[1]])
def test_a_converged_pair_passes_with_its_exact_residual(version):
    """10 sites at maxm=64, where nothing is truncated: the stored
    certificate is the dense residual, far below 1e-4, and nothing warns."""
    np.random.seed(0)
    sc, h = _chain(10, 64, version)
    E, msgs = _runtime_warnings(sc.gs_energy)
    assert msgs == []
    assert sc._gs_unconverged is None
    dense = _dense_certificate(sc, h, E, *_stored_pair(sc))
    assert dense < TOL
    assert sc._nh_last_residual[0] == pytest.approx(dense, rel=0.02, abs=1e-12)


@pytest.mark.parametrize("version", VERSIONS)
def test_nhdmrg_warns_when_maxm_limits_the_pair(version):
    """nhdmrg() itself, 8 sites at maxm=8: its stored certificate is the
    dense residual of the pair it returns, and it warns naming maxm."""
    np.random.seed(0)
    sc, h = _chain(8, 8, version)
    (E, psil, psir), msgs = _runtime_warnings(lambda: nhdmrg.nhdmrg(sc))
    dense = _dense_certificate(sc, h, E, psil, psir)
    assert dense > TOL
    assert any("maxm" in m for m in msgs)
    assert sc._nh_last_residual[0] == pytest.approx(dense, rel=0.02)


@pytest.mark.parametrize("version", VERSIONS)
def test_generalized_warns_when_maxm_limits_the_pair(version):
    """H psi = lambda A psi with A = 1 + 0.2 Sz_0, 8 sites at maxm=8: the
    truncated certificate read 8.9e-5 and passed silently; the dense
    residual is 7.4e-4, and the solve warns naming maxm."""
    np.random.seed(3)
    sc, h = _chain(8, 8, version)
    A = 1.0 + 0.2 * sc.Sz[0]
    _, msgs = _runtime_warnings(lambda: sc.gs_energy_generalized(A))
    dense = _dense_certificate(sc, h, sc.lam_generalized, *_stored_pair(sc),
                               A=A)
    assert dense > TOL
    assert any("maxm" in m for m in msgs)
    assert sc._nh_last_generalized[0] == pytest.approx(dense, rel=0.02)


@pytest.mark.parametrize("version", [VERSIONS[0]])
def test_a_large_cutoff_sets_the_floor_of_the_certificate(version):
    """At cutoff=1e-7 and a maxm that does not limit the pair, its residual
    is about sqrt(cutoff), above 1e-4: the pair is as good as the cutoff
    allows, and is not flagged. The stored certificate is still the dense
    residual."""
    np.random.seed(0)
    sc, h = _chain(8, 16, version, cutoff=1e-7)
    E, msgs = _runtime_warnings(sc.gs_energy)
    dense = _dense_certificate(sc, h, E, *_stored_pair(sc))
    assert TOL < dense < 5 * np.sqrt(1e-7)
    assert msgs == []
    assert sc._gs_unconverged is None
    assert sc._nh_last_residual[0] == pytest.approx(dense, rel=0.02)


@pytest.mark.parametrize("version", [VERSIONS[1]])
def test_the_floor_of_a_large_cutoff_does_not_hide_maxm(version):
    """At cutoff=1e-8 a pair that maxm limits (8 sites, maxm=8, a true
    residual of 8.6e-4) still warns naming maxm: the floor is 5
    sqrt(cutoff), 5e-4, from a measured 0.7 to 1.6 sqrt(cutoff). The 30
    sqrt(cutoff) of the excited-state check passed it with no warning
    from a cutoff of 1e-9."""
    np.random.seed(0)
    sc, h = _chain(8, 8, version, cutoff=1e-8)
    E, msgs = _runtime_warnings(sc.gs_energy)
    dense = _dense_certificate(sc, h, E, *_stored_pair(sc))
    assert dense > 5 * np.sqrt(1e-8)
    assert any("maxm" in m for m in msgs)
    assert sc._gs_unconverged is not None
