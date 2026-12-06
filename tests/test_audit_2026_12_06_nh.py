"""Regressions for the "nh" cluster of the 2026-12-06 hole hunt: the
non-Hermitian eigensolvers.

- nh-1: on itensor_version="python" a non-Hermitian ground state inside a
  conserved sector that does not hold the global level of smallest real
  part returned the level of another sector (gs_energy, nhdmrg,
  get_excited_states(n=1), gs_energy_generalized), an exact eigenpair
  that the certificate passed: 0.86 off on the 6-site non-reciprocal
  chain at Nf=2, with <N> = 3. The sweep now keeps the pair graded.
- nh-2: get_gs_degeneracy() of a non-Hermitian H on DMRG searched the
  levels nearest 1.2*e0, which moves with H -> H + c and misses the
  partner of a conjugate pair; it now counts the lowest levels.
- nh-3: when both routes of the default non-Hermitian gs_energy() miss
  the certificate, the pair of smaller backward error is kept, not the
  one of smaller certificate, which carries sqrt(kappa).
- nh-4: submode="EX" on ED built the matrix of H, A and B at every
  matrix element.
- nh-5: submode="EX" on ED took its left states from a sort of
  H^dagger, and lost those of a kept level inside a set of levels with
  one real part (a raise, or wrong residues silently).

The anchors are exact: scipy eigenvalues of the ED matrix (restricted to
the sector, EDchain.MO2matrix restricts it), the dual basis inv(VR)^dag,
the Hermitian twin of the Hatano-Nelson chain; never another MPS
backend, since v3 stalls on some levels tied in real part."""

import contextlib
import io

import numpy as np
import pytest
import scipy.linalg as sla

from dmrgpy import cppext, fermionchain, spinchain

VERSIONS = [
    pytest.param("python", id="python"),
    pytest.param(3, id="v3", marks=pytest.mark.skipif(
        not cppext.available(3),
        reason="requires the compiled mpscpp3 (ITensor v3) extension")),
]


def _quiet(f):
    with contextlib.redirect_stdout(io.StringIO()):
        return f()


def _dense(m):
    return m.toarray() if hasattr(m, "toarray") else np.asarray(m)


# ---------------------------------------------------------------- nh-1

def _nonreciprocal(n, version, sector):
    """Non-reciprocal hopping, a staggered imaginary potential and a
    nearest-neighbour interaction; the global level of smallest real part
    has N = n/2."""
    fc = fermionchain.Fermionic_Chain(n)
    if version is None:
        fc.mode = "ED"
    elif version == "python":
        fc.setup_python()
    else:
        fc.setup_cpp(version=version)
    h = 0
    for i in range(n - 1):
        h = h + 1.0 * fc.Cdag[i] * fc.C[i + 1] + 0.6 * fc.Cdag[i + 1] * fc.C[i]
    for i in range(n):
        h = h + 1j * 0.7 * (-1)**i * fc.N[i]
    for i in range(n - 1):
        h = h + 0.5 * (fc.N[i] - 0.5) * (fc.N[i + 1] - 0.5)
    fc.set_conserved_sector(**sector)
    fc.maxm = 64
    fc.nsweeps = 12
    fc.set_hamiltonian(h)
    return fc, sum(fc.N)


def _pt_xx(n, version, sector):
    """PT-symmetric XX chain, i 0.3 (-1)^i Sz_i; the global level has
    Sz = 0."""
    sc = spinchain.Spin_Chain(["S=1/2"] * n)
    if version is None:
        sc.mode = "ED"
    elif version == "python":
        sc.setup_python()
    else:
        sc.setup_cpp(version=version)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
    for i in range(n):
        h = h + 1j * 0.3 * (-1)**i * sc.Sz[i]
    sc.set_conserved_sector(**sector)
    sc.maxm = 64
    sc.nsweeps = 12
    sc.set_hamiltonian(h)
    return sc, 2 * sum(sc.Sz)


def _sector_levels(make, n, sector, metric=None):
    """The levels of the sector, smallest real part first: eigvals of the
    restricted ED matrix (generalized against the metric when given)."""
    ch, _ = make(n, None, sector)
    ed = ch.get_ED_obj()
    h = _dense(ed.MO2matrix(ch.hamiltonian))
    if metric is None:
        w = sla.eigvals(h)
    else:
        w = sla.eigvals(h, _dense(ed.MO2matrix(metric(ch))))
    return w[np.argsort(w.real, kind="stable")]


def _level_distance(e, w):
    """Distance of e to the level of smallest real part, or to its
    conjugate (both members of a conjugate pair are the answer)."""
    return min(abs(e - w[0]), abs(e - np.conj(w[0])))


@pytest.mark.parametrize("draw", [0, 7, 23])
@pytest.mark.parametrize("make,sector,target", [
    (_nonreciprocal, dict(Nf=2), 2),
    (_pt_xx, dict(Sz=4), 4),
])
def test_python_nh_ground_state_stays_in_its_sector(make, sector, target,
                                                   draw):
    """gs_energy, the state it leaves, get_excited(n=1) and nhdmrg() on
    "python" in a sector without the global level, from three starts (the
    start of a sector solve is drawn from the session's counter, which
    np.random.seed does not reach). Before the fix: -2.1714-0.8510j with
    <N> = 3 for the exact -2.0484, and -1.3961-0.2012j with <2Sz> = 0 for
    -0.8496."""
    from dmrgpy.pyitensor.grading import Grading
    n = 6
    w = _sector_levels(make, n, sector)
    ch, q = make(n, "python", sector)
    ch._session._sector_draws = draw
    e = _quiet(ch.gs_energy)
    assert _level_distance(e, w) < 1e-8
    assert ch._nh_last_residual[0] < 1e-8
    assert ch.vev(q).real == pytest.approx(target, abs=1e-8)
    ch, q = make(n, "python", sector)
    ch._session._sector_draws = draw
    e1 = _quiet(lambda: ch.get_excited(n=1))[0]
    assert _level_distance(e1, w) < 1e-8
    ch, q = make(n, "python", sector)
    ch._session._sector_draws = draw
    e2, psil, psir = _quiet(ch.nhdmrg)
    assert _level_distance(e2, w) < 1e-8
    # the mechanism: both states of the pair are graded, so in the sector
    # exactly
    g = ch._session._grading()
    assert isinstance(g, Grading)
    assert g.is_graded(psir.cpp_handle) and g.is_graded(psil.cpp_handle)


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("sector", [dict(Nf=3), dict(Nf=4)])
def test_nh_ground_state_in_a_sector_at_ten_sites(version, sector):
    """10 sites: the state left the sector within two sweeps, with or
    without truncation. Nf=3 holds a real level (the Nf=5 level
    -3.7641+1.3928j came back for -3.3175), Nf=4 a conjugate pair, where
    a charge penalty in place of the grading did not certify once in 25
    attempts."""
    n = 10
    w = _sector_levels(_nonreciprocal, n, sector)
    ch, q = _nonreciprocal(n, version, sector)
    e = _quiet(ch.gs_energy)
    assert _level_distance(e, w) < 1e-8
    assert ch.vev(q).real == pytest.approx(sector["Nf"], abs=1e-8)


@pytest.mark.parametrize("version", VERSIONS)
def test_nh_generalized_problem_stays_in_its_sector(version):
    """gs_energy_generalized with a non-Hermitian H and A = 1 + 0.2 N_0 at
    6 sites, Nf=2: "python" returned the Nf=3 value -2.0971-0.9108j for
    the exact -1.9589-0.0484j."""
    n, sector = 6, dict(Nf=2)
    metric = lambda ch: 1 + 0.2 * ch.N[0]
    w = _sector_levels(_nonreciprocal, n, sector, metric=metric)
    ch, q = _nonreciprocal(n, version, sector)
    lam = _quiet(lambda: ch.gs_energy_generalized(metric(ch)))
    assert _level_distance(lam, w) < 1e-8
    assert ch.vev(q).real == pytest.approx(2, abs=1e-8)


# ---------------------------------------------------------------- nh-2

def _nonreciprocal_offset(n, version, offset):
    fc, _ = _nonreciprocal_free(n, version)
    h = fc.hamiltonian + offset
    fc.set_hamiltonian(h)
    return fc


def _nonreciprocal_free(n, version):
    """The chain of _nonreciprocal without a sector."""
    fc = fermionchain.Fermionic_Chain(n)
    if version is None:
        fc.mode = "ED"
    elif version == "python":
        fc.setup_python()
    else:
        fc.setup_cpp(version=version)
    h = 0
    for i in range(n - 1):
        h = h + 1.0 * fc.Cdag[i] * fc.C[i + 1] + 0.6 * fc.Cdag[i + 1] * fc.C[i]
    for i in range(n):
        h = h + 1j * 0.7 * (-1)**i * fc.N[i]
    for i in range(n - 1):
        h = h + 0.5 * (fc.N[i] - 0.5) * (fc.N[i + 1] - 0.5)
    fc.maxm = 64
    fc.nsweeps = 12
    fc.set_hamiltonian(h)
    return fc, sum(fc.N)


@pytest.mark.parametrize("version", VERSIONS)
def test_nh_gs_degeneracy_is_shift_invariant(version):
    """get_gs_degeneracy() of a non-Hermitian H on DMRG counts the levels
    of smallest real part, the same for H and H + c and the same as
    mode="ED" (the ground level of this 4-site chain is a conjugate pair,
    2.0102 with the absolute window of before 2026-12-06, 2 now). It searched the levels nearest
    1.2*e0, and returned 1.01 for H + 3 and the degeneracy of a
    mid-spectrum level for H + 10."""
    ref = _nonreciprocal_offset(4, None, 0.).get_gs_degeneracy(mode="ED")
    for offset in (0., 3., 10.):
        ch = _nonreciprocal_offset(4, version, offset)
        deg = _quiet(ch.get_gs_degeneracy)
        assert deg == pytest.approx(ref, abs=2e-3), offset


@pytest.mark.parametrize("version", VERSIONS)
def test_nh_gs_degeneracy_takes_dmode_on_dmrg(version):
    """dmode="complex" counts the levels at the complex value of the
    ground level, 1 for a conjugate pair; on DMRG it raised TypeError
    from eigenvalue_degeneracy, while mode="ED" took it."""
    ref = _nonreciprocal_offset(4, None, 0.).get_gs_degeneracy(
        mode="ED", dmode="complex")
    ch = _nonreciprocal_offset(4, version, 0.)
    deg = _quiet(lambda: ch.get_gs_degeneracy(dmode="complex"))
    assert deg == pytest.approx(ref, abs=2e-3)
    assert deg == pytest.approx(1.0, abs=2e-2)


def test_gs_degeneracy_refuses_an_unknown_mode():
    """An unknown mode returned None."""
    ch = _nonreciprocal_offset(4, None, 0.)
    with pytest.raises(ValueError, match="mode"):
        ch.get_gs_degeneracy(mode="dmrg")


@pytest.mark.parametrize("version", [VERSIONS[1]])
def test_nh_gs_degeneracy_counts_the_copies_of_the_pt_chain(version):
    """The PT-symmetric XX chain of 6 sites: four levels share the
    smallest real part (E0 twice, E0 +- i gamma), one of them an exact
    copy that the Arnoldi search finds by rounding only."""
    sc, _ = _pt_xx(6, version, {})  # no sector
    assert _quiet(sc.get_gs_degeneracy) == pytest.approx(4.0, abs=2e-3)


# ---------------------------------------------------------- nh-4, nh-5

def _pt_ed(n=6, g=0.3):
    sc = spinchain.Spin_Chain(["S=1/2"] * n)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
    for i in range(n):
        h = h + 1j * g * (-1)**i * sc.Sz[i]
    sc.mode = "ED"
    sc.set_hamiltonian(h)
    return sc


def _fm_ed(n=8, g=0.2):
    """Ferromagnetic Heisenberg chain in an imaginary field: nine distinct
    levels -1.75 + 0.2 i m share the smallest real part."""
    sc = spinchain.Spin_Chain(["S=1/2"] * n)
    h = 0
    for i in range(n - 1):
        h = h - (sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
                 + sc.Sz[i] * sc.Sz[i + 1])
    for i in range(n):
        h = h + 1j * g * sc.Sz[i]
    sc.mode = "ED"
    sc.set_hamiltonian(h)
    return sc


_ES = np.linspace(-1., 6., 60)
_DELTA = 0.2


def _ex_reference(ch, a, b, nlev):
    """EX's convention, <GS|a (z-H)^-1 b|GS> with <GS| the conjugate of
    the chain's right ground state, summed over the nlev lowest levels
    (eigen_order) with the dual basis inv(VR)^dag as left states."""
    from dmrgpy.algebra import algebra
    ed = ch.get_ED_obj()
    H = _dense(ed.MO2matrix(ch.hamiltonian))
    w, VR = np.linalg.eig(H)
    o = algebra.eigen_order(w)
    w, VR = w[o], VR[:, o]
    VL = np.linalg.inv(VR).conj().T
    gs = ch.get_gs().v
    gs = gs / np.linalg.norm(gs)
    e_ref = np.vdot(gs, H @ gs)
    A, B = _dense(ed.MO2matrix(a)), _dense(ed.MO2matrix(b))
    c1 = [np.vdot(gs, A @ VR[:, k]) for k in range(nlev)]
    c2 = [np.vdot(VL[:, k], B @ gs) for k in range(nlev)]
    ee = w[:nlev] - e_ref
    adv = sum(c1[k] * c2[k] / (_ES - ee[k] + 1j * _DELTA) for k in range(nlev))
    ret = sum(c2[k] * c1[k] / (_ES - ee[k] - 1j * _DELTA) for k in range(nlev))
    return 1j * (adv - ret) / (2 * np.pi)


@pytest.mark.parametrize("make,nex,nlev,j", [
    # cuts that run before and after
    (_pt_ed, 20, 20, 0), (_pt_ed, 20, 20, 1),
    # raised: the left states of the kept 4-fold level at -0.2012i missing
    (_pt_ed, 28, 28, 0), (_pt_ed, 28, 28, 1),
    # returned wrong residues silently, 5.4e-2 and 0.134 off; the kept
    # part of the 8-fold level at 0 has zero residue for these pairs, so
    # the 28 lowest levels are the answer
    (_pt_ed, 31, 28, 0), (_pt_ed, 33, 28, 0), (_pt_ed, 33, 28, 1),
    # raised: nine distinct levels share the smallest real part
    (_fm_ed, 1, 1, 0), (_fm_ed, 2, 2, 0),
])
def test_ex_on_ed_takes_the_left_states_by_eigenvalue(make, nex, nlev, j):
    """submode="EX" on ED for a non-Hermitian H took its left states from
    the n+6 lowest states of H^dagger, whose order inside a set of levels
    with one real part is reversed with respect to H."""
    ch = make()
    y = ch.get_dynamical_correlator(submode="EX", name=(ch.Sz[0], ch.Sz[j]),
                                    es=_ES, delta=_DELTA, nex=nex)[1]
    ref = _ex_reference(ch, ch.Sz[0], ch.Sz[j], nlev)
    assert np.max(np.abs(y - ref)) < 1e-9 * max(1., np.max(np.abs(ref)))


def test_ex_on_an_ill_conditioned_chain():
    """The left states of the open Hatano-Nelson chain at t_r/t_l = 0.1, 8
    sites, nex=20 (a clean cut, levels with kappa up to 8.5e4): the
    measured check of the left states passes and the residues are the
    dual-basis ones."""
    ch = _hatano_nelson(8, 0.1, "ED")
    for j in (0, 1):
        y = ch.get_dynamical_correlator(submode="EX", name=(ch.C[0], ch.Cdag[j]),
                                        es=_ES, delta=_DELTA, nex=20)[1]
        ref = _ex_reference(ch, ch.C[0], ch.Cdag[j], 20)
        assert np.max(np.abs(y - ref)) < 1e-8 * np.max(np.abs(ref))


def test_ex_left_state_cache_follows_the_hamiltonian():
    """The left states are kept with the cached basis, so a new
    Hamiltonian on the same chain gives the answer of a fresh chain."""
    ch = _hatano_nelson(8, 0.3, "ED")
    call = lambda c: c.get_dynamical_correlator(
        submode="EX", name=(c.C[0], c.Cdag[1]), es=_ES, delta=_DELTA, nex=12)[1]
    call(ch)
    fresh = _hatano_nelson(8, 0.6, "ED")
    ch.set_hamiltonian(fresh.hamiltonian)
    assert np.max(np.abs(call(ch) - call(fresh))) < 1e-12


@pytest.mark.parametrize("make,nex,size", [(_pt_ed, 31, 10), (_fm_ed, 1, 100)])
def test_ex_left_states_above_maxsize(make, nex, size, monkeypatch):
    """Above algebra.maxsize the left states come from ARPACK, widened
    until its values pass the real part of the cut. The basis is solved
    densely first, so that only the left states take that branch."""
    from dmrgpy.algebra import algebra
    ch = make()
    call = lambda: ch.get_dynamical_correlator(
        submode="EX", name=(ch.Sz[0], ch.Sz[0]), es=_ES, delta=_DELTA,
        nex=nex)[1]
    call()
    ch.get_ED_obj()._dcex_left_cache = None
    sizes = []
    lowest = algebra.lowest_states

    def spy(h, n=10, **kw):
        if h.shape[0] > algebra.maxsize:
            sizes.append(n)
        return lowest(h, n=n, **kw)
    monkeypatch.setattr(algebra, "lowest_states", spy)
    monkeypatch.setattr(algebra, "maxsize", size)
    y = call()
    monkeypatch.setattr(algebra, "maxsize", 2000)
    assert len(sizes) >= 2  # the search was widened
    ref = _ex_reference(ch, ch.Sz[0], ch.Sz[0], 28 if nex == 31 else nex)
    assert np.max(np.abs(y - ref)) < 1e-9 * max(1., np.max(np.abs(ref)))


def test_biorthogonal_coefficients_refuse_a_rank_deficient_group():
    """One left state of the span of four right states, and three left
    states orthogonal to all four: no rotation of them is biorthogonal.
    The product M^dag G^+ M had its smallest singular value at 1e-18 to
    1e-16, above the old threshold of 1e-24, and the function returned
    left states with |L'^dag R - 1| of 2.6 to 7.1."""
    from dmrgpy.algebra.blockdavidson import _biorthogonal_coefficients
    rng = np.random.default_rng(1)
    Q, _ = np.linalg.qr(rng.normal(size=(40, 8)) + 1j * rng.normal(size=(40, 8)))
    R = Q[:, :4]
    l0 = R @ (rng.normal(size=4) + 1j * rng.normal(size=4))
    L = np.column_stack([l0 / np.linalg.norm(l0), Q[:, 4:7]])
    with pytest.raises(ValueError, match="orthogonal"):
        _biorthogonal_coefficients(L.conj().T @ R, L.conj().T @ L)


def test_ex_on_ed_builds_each_operator_once(monkeypatch):
    """With nex=8 one call of EX on ED built H, A and B at every one of its
    3*nex^2 matrix elements; now three builds per call, and the left states
    are kept with the basis."""
    from dmrgpy.edtk import edchain
    ch = _pt_ed()
    call = lambda j: ch.get_dynamical_correlator(
        submode="EX", name=(ch.Sz[0], ch.Sz[j]), es=_ES, delta=_DELTA, nex=8)
    call(0)  # the basis
    builds = []
    orig = edchain.EDchain.MO2matrix
    monkeypatch.setattr(edchain.EDchain, "MO2matrix",
                        lambda self, m: builds.append(1) or orig(self, m))
    import dmrgpy.dcex as dcex
    left = []
    true_left = dcex._true_left_states
    monkeypatch.setattr(dcex, "_true_left_states",
                        lambda *a: left.append(1) or true_left(*a))
    call(1)
    assert len(builds) <= 4
    assert len(left) == 0


# ---------------------------------------------------------------- nh-3

def test_backward_error_is_the_certificate_without_sqrt_kappa():
    """On an exact eigenpair of an ill-conditioned level the certificate
    (states with <l|r> = 1, ||l|| = ||r||) is the backward error times
    sqrt(kappa): the choice between two failing pairs reads the backward
    error, the pass or fail test the certificate."""
    from dmrgpy import nhdmrg as fnh
    fc = fermionchain.Fermionic_Chain(8)
    fc.mode = "ED"
    h = 0
    for i in range(7):
        h = h + 0.05 * fc.Cdag[i] * fc.C[i + 1] + fc.Cdag[i + 1] * fc.C[i]
    for i in range(7):
        h = h + 0.5 * (fc.N[i] - 0.5) * (fc.N[i + 1] - 0.5)
    fc.set_hamiltonian(h)
    H = _dense(fc.get_ED_obj().MO2matrix(h))
    w, vl, vr = sla.eig(H, left=True, right=True)
    k = int(np.argmin(w.real))
    r, l = vr[:, k], vl[:, k]
    ov = np.vdot(l, r)
    kappa = np.linalg.norm(l) * np.linalg.norm(r) / abs(ov)
    assert kappa > 1e3  # the skin effect: an ill-conditioned level
    from dmrgpy.edtk.edchain import State
    ed = fc.get_ED_obj()
    # a pair 1e-6 off along a random direction, normalized as nhdmrg's
    rng = np.random.default_rng(0)
    d = rng.normal(size=r.shape) + 1j * rng.normal(size=r.shape)
    r2 = r / np.linalg.norm(r) + 1e-6 * d / np.linalg.norm(d)
    l2 = l / np.linalg.norm(l)
    s = np.sqrt(np.vdot(l2, r2))
    R, L = State(r2 / s, ed), State(l2 / np.conj(s), ed)
    E = complex(np.vdot(L.v, H @ R.v) / np.vdot(L.v, R.v))
    Hc, Hcd, up, rscale, e_id = fnh.certificate_scales(fc.hamiltonian)
    cert = fnh._certificate(Hc, Hcd, up, rscale, e_id, E, L, R)
    b, kap = fnh.backward_error(Hc, Hcd, up, rscale, e_id, E, L, R)
    assert kap == pytest.approx(kappa, rel=1e-3)
    assert cert / b == pytest.approx(np.sqrt(kappa), rel=0.5)


def _hatano_nelson(n, tr, version):
    """The open interacting Hatano-Nelson chain, hoppings t_r and 1; its
    levels are those of the Hermitian twin with hopping sqrt(t_r), an
    exact similarity, and its ground level has kappa 1.2e6 at 10 sites and
    t_r = 0.05 (the skin effect)."""
    fc = fermionchain.Fermionic_Chain(n)
    if version is None:  # the Hermitian twin, on ED
        t = np.sqrt(tr)
        tr, tl = t, t
        fc.mode = "ED"
    elif version == "ED":  # the chain itself, on ED
        tl = 1.0
        fc.mode = "ED"
    else:
        tl = 1.0
        if version == "python":
            fc.setup_python()
        else:
            fc.setup_cpp(version=version)
    h = 0
    for i in range(n - 1):
        h = h + tr * fc.Cdag[i] * fc.C[i + 1] + tl * fc.Cdag[i + 1] * fc.C[i]
    for i in range(n - 1):
        h = h + 0.5 * (fc.N[i] - 0.5) * (fc.N[i + 1] - 0.5)
    fc.maxm = 64
    fc.nsweeps = 12
    fc.set_hamiltonian(h)
    return fc


@pytest.mark.parametrize("seed", [0, 1])
@pytest.mark.parametrize("version", VERSIONS)
def test_nh_gs_keeps_the_pair_of_smaller_backward_error(version, seed):
    """Both routes miss the certificate on the 10-site Hatano-Nelson chain
    at t_r/t_l = 0.05: the imaginary-time pair is 0.016 to 0.018 from E0,
    and NH-DMRG stalls below the spectrum. The certificate, which carries
    sqrt(kappa), kept the stalled pair, 0.38 to 0.71 off; the backward
    error keeps the other, with its warning and the unconverged mark."""
    e0 = np.linalg.eigvalsh(_dense(_hatano_nelson(10, 0.05, None)
                                   .get_ED_obj().get_hamiltonian()))[0]
    np.random.seed(seed)
    fc = _hatano_nelson(10, 0.05, version)
    with pytest.warns(RuntimeWarning):
        e = _quiet(fc.gs_energy)
    assert abs(e - e0) < 0.05
    assert fc._gs_unconverged is not None
    b, kappa = fc._nh_last_backward
    assert b < 0.05 and kappa > 1e5
