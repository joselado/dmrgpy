"""Regressions for the "nh" cluster of the 2026-12-06 hole hunt: the
non-Hermitian eigensolvers.

- nh-1: on itensor_version="python" a non-Hermitian ground state inside a
  conserved sector that does not hold the global level of smallest real
  part returned the level of another sector (gs_energy, nhdmrg,
  get_excited_states(n=1), gs_energy_generalized), an exact eigenpair
  that the certificate passed: 0.86 off on the 6-site non-reciprocal
  chain at Nf=2, with <N> = 3. The sweep now keeps the pair graded.

Every anchor is scipy.linalg.eigvals of the ED matrix restricted to the
sector (EDchain.MO2matrix restricts it), never another MPS backend: v3
stalls on some levels tied in real part."""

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
    2.0102 with the default delta). It searched the levels nearest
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
