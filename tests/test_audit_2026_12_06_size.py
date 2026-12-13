"""Regressions of three findings of the size benchmark of 2026-12-06.

- get_gs_degeneracy() weighed each level with an absolute window of
  about 0.1, so it counted the lowest excitations of a chain as
  degenerate (1.24 for the unique ground state of a 12-site XX chain on
  ED, 1.97 at 16 sites) and changed when H was multiplied by a number;
  its level loop asked for more states while the count stayed at least
  n, and did not end in 420 s at 40 sites. The window is now relative to
  the energy scale per site of H and to the accuracy of the levels, and
  the loop doubles its request up to nmax.
- kpmmaxm was 50 whatever maxm, and nothing warned when the truncation
  of the Chebyshev vectors limited the spectrum (1.3% off at 24 sites,
  3.5% at 40). It now follows maxm and the accelerated recursion checks
  its own truncation.
- get_magnetization() raised in a conserved Sz sector, because Sx and Sy
  do not conserve Sz; their expectation values are exact zeros there.
"""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain

MPS_VERSIONS = [
    pytest.param("python", id="python"),
    pytest.param(3, id="v3", marks=pytest.mark.skipif(
        not cppext.available(3),
        reason="requires the compiled mpscpp3 (ITensor v3) extension")),
]
ALL = MPS_VERSIONS + [pytest.param("ED", id="ED")]


def _spin_chain(n, version, maxm=64):
    sc = spinchain.Spin_Chain(["S=1/2"] * n)
    if version == "ED":
        sc.mode = "ED"
    elif version == "python":
        sc.setup_python()
    else:
        sc.setup_cpp(version=version)
    sc.maxm = maxm
    return sc


def _xx(n, version, scale=1.0, maxm=64):
    sc = _spin_chain(n, version, maxm)
    sc.set_hamiltonian(scale * sum(sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
                                   for i in range(n - 1)))
    return sc


def _quiet(f):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return f()


# ------------------------------------------------------------ degeneracy

def test_degeneracy_of_a_unique_ground_state_is_one_at_any_scale():
    """XX chain of 12 sites, unique ground state and a gap of 0.12 to a
    doublet: the count was 1.2422 at scale 1 and 1.0000 at scale 10."""
    for scale in (0.1, 1.0, 10.0):
        sc = _xx(12, "ED", scale)
        d = _quiet(lambda: sc.get_gs_degeneracy(mode="ED"))
        assert d == pytest.approx(1.0, abs=1e-6), scale


def _ed_degeneracy(build, n):
    sc = _spin_chain(n, "ED")
    sc.set_hamiltonian(build(sc, n))
    return sc.get_gs_degeneracy(mode="ED")


def test_degeneracy_counts_the_multiplets_on_ed():
    """Heisenberg 12 (singlet), XX 13 (a zero
    mode, Sz = +-1/2), TFIM at g=0.5
    on 12 sites (two levels split by 3.7e-4, then a gap of 1.08) and the
    ferromagnet of 6 sites (7 levels)."""
    heis = lambda sc, n: sum(sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
                             + sc.Sz[i] * sc.Sz[i + 1] for i in range(n - 1))
    xx = lambda sc, n: sum(sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
                           for i in range(n - 1))
    tfim = lambda sc, n: (-4 * sum(sc.Sx[i] * sc.Sx[i + 1] for i in range(n - 1))
                          - 2 * 0.5 * sum(sc.Sz))
    ferro = lambda sc, n: -1.0 * heis(sc, n)
    assert _ed_degeneracy(heis, 12) == pytest.approx(1.0, abs=1e-6)
    assert _ed_degeneracy(xx, 13) == pytest.approx(2.0, abs=1e-6)  # zero mode
    assert _ed_degeneracy(tfim, 12) == pytest.approx(2.0, abs=1e-3)
    assert _ed_degeneracy(ferro, 6) == pytest.approx(7.0, abs=1e-6)


@pytest.mark.parametrize("version", MPS_VERSIONS)
def test_degeneracy_of_the_xx_chain_on_dmrg(version):
    """XX chain on DMRG, 12 sites on python and 16 on v3: 1, where the
    absolute window gave 1.24 and 1.97."""
    sc = _xx(12 if version == "python" else 16, version)
    assert _quiet(sc.get_gs_degeneracy) == pytest.approx(1.0, abs=1e-3)


def test_degeneracy_loop_is_bounded_by_nmax():
    """The 13 levels of the 12-site ferromagnet with nmax=8: the count
    stops at 8 and warns naming nmax."""
    sc = _spin_chain(12, "ED")
    sc.set_hamiltonian(-1.0 * sum(sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
                                  + sc.Sz[i] * sc.Sz[i + 1] for i in range(11)))
    with pytest.warns(RuntimeWarning, match="nmax"):
        d = sc.get_gs_degeneracy(mode="ED", nmax=8)
    assert d == pytest.approx(8.0, abs=1e-6)
    assert sc.get_gs_degeneracy(mode="ED") == pytest.approx(13.0, abs=1e-6)


# ------------------------------------------------------------------ KPM

def test_kpmmaxm_follows_maxm():
    """kpmmaxm=None (the default) is the chain's maxm at the call; a number
    fixes it. It was 50 whatever maxm, and then at least 50."""
    from dmrgpy.kpmdmrg import kpm_bond_dimension
    sc = _spin_chain(4, "python", maxm=128)
    assert sc.kpmmaxm is None
    assert kpm_bond_dimension(sc) == 128
    sc.maxm = 30
    assert kpm_bond_dimension(sc) == 30
    sc.kpmmaxm = 20
    assert kpm_bond_dimension(sc) == 20


def _kpm_warnings(version, kpmmaxm):
    sc = _xx(16, version)
    sc.kpmmaxm = kpmmaxm
    _quiet(sc.gs_energy)
    with warnings.catch_warnings(record=True) as W:
        warnings.simplefilter("always")
        sc.get_dynamical_correlator(name=(sc.Sz[7], sc.Sz[7]),
                                    es=np.linspace(-0.5, 2.5, 50), delta=0.1)
    return [w for w in W if "kpmmaxm" in str(w.message)]


@pytest.mark.parametrize("version", [MPS_VERSIONS[1]])
def test_kpm_warns_when_the_chebyshev_vectors_are_truncated(version):
    """16-site XX chain at delta=0.1: kpmmaxm=8 warns naming kpmmaxm,
    kpmmaxm=64 does not."""
    assert len(_kpm_warnings(version, 8)) == 1
    assert len(_kpm_warnings(version, 64)) == 0


@pytest.mark.parametrize("version,rows", [
    pytest.param("python", ((20, 1),), id="python-warns"),
    pytest.param("python", ((20, 1), (64, 0)), id="python-both")])
def test_the_default_kpmmaxm_below_50_warns_when_it_truncates(version, rows):
    """kpmmaxm left at None takes maxm, also below 50: on the 16-site XX
    chain maxm=20 truncates the Chebyshev vectors (doubling gap 3e-2) and
    warns naming kpmmaxm=20; maxm=64 does not (gap 1e-5). The default
    suite runs the warning half, the full suite both."""
    for maxm, nwarn in rows:
        sc = _xx(16, version, maxm=maxm)
        _quiet(sc.gs_energy)
        with warnings.catch_warnings(record=True) as W:
            warnings.simplefilter("always")
            sc.get_dynamical_correlator(name=(sc.Sz[7], sc.Sz[7]),
                    es=np.linspace(-0.5, 2.5, 50), delta=0.1)
        W = [w for w in W if "kpmmaxm" in str(w.message)]
        assert len(W) == nwarn
        if nwarn: assert "kpmmaxm=%d" % maxm in str(W[0].message)


# --------------------------------------------------- magnetization


@pytest.mark.parametrize("version", [MPS_VERSIONS[0], ALL[2]])
def test_magnetization_in_an_sz_sector(version):
    """Heisenberg chain of 4 sites in the sector of one flipped spin
    (Sz=2 in units of 1/2): <Sx> = <Sy> = 0 exactly, <Sz> as vev()."""
    sc = _spin_chain(4, version)
    sc.set_hamiltonian(sum(sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
                           + sc.Sz[i] * sc.Sz[i + 1] for i in range(3)))
    sc.set_conserved_sector(Sz=2)
    mode = "ED" if version == "ED" else "DMRG"
    m = _quiet(lambda: sc.get_magnetization(mode=mode))
    assert np.all(m[0] == 0.0) and np.all(m[1] == 0.0)
    mz = [sc.vev(sc.Sz[i], mode=mode).real for i in range(4)]
    assert m[2] == pytest.approx(mz, abs=1e-8)
    assert np.sum(m[2]) == pytest.approx(1.0, abs=1e-6)


@pytest.mark.parametrize("version", [MPS_VERSIONS[1]])
def test_magnetization_of_the_native_hubbard_chain_in_a_sector(version):
    """Native Hubbard chain of 4 sites at Nf=4, Sz=0: <Sx> = <Sy> = 0
    exactly, <Sz> = 0 by the spin-flip symmetry, and the onsite pairing
    is an exact zero."""
    fc = fermionchain.Spinful_Fermionic_Chain_Native(4)
    if version == "ED":
        fc.mode = "ED"
    elif version == "python":
        fc.setup_python()
    else:
        fc.setup_cpp(version=version)
    fc.maxm = 64
    h = 0
    for i in range(3):
        h = h - (fc.Cdagup[i] * fc.Cup[i + 1] + fc.Cdagdn[i] * fc.Cdn[i + 1])
    h = h + h.get_dagger()
    h = h + 4.0 * sum(fc.Nup[i] * fc.Ndn[i] for i in range(4))
    fc.set_hamiltonian(h)
    fc.set_conserved_sector(Nf=4, Sz=0)
    mode = "ED" if version == "ED" else "DMRG"
    m = _quiet(lambda: fc.get_magnetization(mode=mode))
    assert m.shape == (4, 3)
    assert np.all(m[:, 0] == 0.0) and np.all(m[:, 1] == 0.0)
    assert m[:, 2] == pytest.approx(0.0, abs=1e-6)
    # <c_dn c_up> changes Nf by 2: an exact zero as well, where it raised
    p = _quiet(lambda: fc.get_onsite_pairing(mode=mode))
    assert len(p) == 4 and np.all(p == 0.0)


def test_profile_vevs_keeps_the_conserving_part():
    """Sx + Sz in an Sz sector is measured as Sz, S+ is an exact zero, and
    without a sector nothing changes."""
    from dmrgpy import correlator
    sc = _spin_chain(4, "ED")
    sc.set_hamiltonian(sum(sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
                           + sc.Sz[i] * sc.Sz[i + 1] for i in range(3))
                       + 0.3 * sc.Sz[0])
    sc.set_conserved_sector(Sz=2)
    out = correlator.profile_vevs(sc, [sc.Sx[0] + sc.Sz[0],
                                       sc.get_operator("S+", 1)], mode="ED")
    assert out[0] == pytest.approx(sc.vev(sc.Sz[0], mode="ED"), abs=1e-10)
    assert out[1] == 0.0


def test_magnetization_of_the_spinful_chain_in_an_sz_sector_on_ed():
    """Spinful_Fermionic_Chain (spinless sites, an Sz sector on ED only)
    of 3 orbitals at Nf=3, Sz=1 (one more up than down): <Sx> = <Sy> = 0
    exactly, and the <Sz> profile sums to 1/2."""
    fc = fermionchain.Spinful_Fermionic_Chain(3)
    fc.mode = "ED"
    h = 0
    for i in range(2):
        h = h - (fc.Cdagup[i] * fc.Cup[i + 1] + fc.Cdagdn[i] * fc.Cdn[i + 1])
    h = h + h.get_dagger()
    h = h + 2.0 * sum(fc.Nup[i] * fc.Ndn[i] for i in range(3))
    fc.set_hamiltonian(h)
    fc.set_conserved_sector(Nf=3, Sz=1)
    m = _quiet(lambda: fc.get_magnetization(mode="ED"))
    assert np.all(m[:, 0] == 0.0) and np.all(m[:, 1] == 0.0)
    assert np.sum(m[:, 2]) == pytest.approx(0.5, abs=1e-8)
