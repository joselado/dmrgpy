"""Real arithmetic and shared contractions of the "python" backend (hunt of
2026-12-23): the excited states of a conserved sector and the
state-averaged ones in float64, the four-point tensor in float64 with half
of its shapes, and the density matrices of one and two sites from one
contraction ("python" and v3). Each against ED or an exact limit, and
against the route it replaces."""
import numpy as np
import pytest

from dmrgpy import cppext, densitymatrix, fermionchain, spinchain
from dmrgpy.pyitensor import chain as pch
from dmrgpy.pyitensor import fourpoint, sadmrg

needs_v3 = pytest.mark.skipif(not cppext.available(3),
                              reason="no compiled mpscpp3 extension")
VERSIONS = ["python", pytest.param(3, marks=needs_v3)]


def _spins(labels, version="python", dm=0.0, field=(0.0, 0.0)):
    """Anisotropic Heisenberg chain in a staggered z field; dm and a y field
    make the state complex"""
    sc = spinchain.Spin_Chain(labels, itensor_version=version)
    n = len(labels)
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
        h = h + 0.6*sc.Sz[i]*sc.Sz[i+1]
        if dm:
            h = h + dm*(sc.Sx[i]*sc.Sy[i+1] - sc.Sy[i]*sc.Sx[i+1])
    for i in range(n):
        h = h + 0.3*np.cos(1.7*i)*sc.Sz[i]
    h = h + field[0]*sc.Sx[0] + field[1]*sc.Sy[n-1]
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = 40, 12
    return sc


def _hubbard(n):
    fc = fermionchain.Spinful_Fermionic_Chain_Native(n,
                                                     itensor_version="python")
    h = 0
    for i in range(n-1):
        h = h + fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagdn[i]*fc.Cdn[i+1]
    h = h + h.get_dagger()
    for i in range(n):
        h = h + 2.0*fc.Nup[i]*fc.Ndn[i] + 0.2*i*(fc.Nup[i] + fc.Ndn[i])
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps = 40, 14
    return fc


def _fermions(n, version="python", phase=0.4):
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h = 0
    for i in range(n-1):
        h = h + np.exp(1j*phase*(i+1))*fc.Cdag[i]*fc.C[i+1]
    h = h + 0.5*fc.Cdag[0]*fc.C[2]  # the phases are not a gauge
    h = h + h.get_dagger()
    for i in range(n-1):
        h = h + 0.8*fc.N[i]*fc.N[i+1]
    for i in range(n):
        h = h + (0.2*(-1)**i - 0.4)*fc.N[i]
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps = 40, 12
    return fc


@pytest.mark.parametrize("make,sector", [
    (lambda: _spins(["1/2"]*8), {"Sz": 0}),
    (lambda: _spins(["1/2"]*8, dm=0.3), {"Sz": 0}),
    (lambda: _hubbard(4), {"Nf": 4, "Sz": 0}),
], ids=["real spins", "complex spins", "hubbard"])
def test_excited_states_of_a_sector(make, sector, monkeypatch, request):
    # the dense route; the charge blocks are in test_sector_block_excited.py
    from dmrgpy.pyitensor import qndmrg
    monkeypatch.setattr(qndmrg, "ENABLED", False)
    dtypes = []
    solve = pch.dmrg_excited

    def probe(psi, *args, **kwargs):
        out = solve(psi, *args, **kwargs)
        dtypes.extend(psi.A(i).array.dtype for i in range(1, psi.length()+1))
        return out
    monkeypatch.setattr(pch, "dmrg_excited", probe)
    c = make()
    c.set_conserved_sector(**sector)
    ed = np.sort(np.real(c.get_excited(n=3, mode="ED")))
    real = "complex" not in request.node.callspec.id
    for seed in (1, 2):
        np.random.seed(seed)
        c = make()
        c.set_conserved_sector(**sector)
        es, ws = c.get_excited_states(n=3, purify=False)
        assert np.sort(np.real(es)) == pytest.approx(ed, abs=1e-6)
        gram = np.array([[c.overlap(a, b) for b in ws] for a in ws])
        assert gram == pytest.approx(np.eye(3), abs=1e-4)
    assert set(dtypes) == {np.dtype(float if real else complex)}


@pytest.mark.parametrize("dm", [0.0, 0.3])
def test_state_averaged_states(dm, monkeypatch):
    dtypes = []
    solve = sadmrg.dmrg_state_averaged

    def probe(*args, **kwargs):
        es, ws = solve(*args, **kwargs)
        dtypes.extend(w.A(i).array.dtype for w in ws
                      for i in range(1, w.length()+1))
        return es, ws
    monkeypatch.setattr(sadmrg, "dmrg_state_averaged", probe)
    sc = _spins(["1/2"]*8, dm=dm)
    ed = np.sort(np.real(sc.get_excited(n=4, mode="ED")))
    es = np.sort(np.real(sc.get_excited(n=4, method="state_averaged")))
    assert es == pytest.approx(ed, abs=1e-8)
    assert set(dtypes) == {np.dtype(complex if dm else float)}


@pytest.mark.parametrize("phase", [0.0, 0.4])
def test_four_point_tensor(phase, monkeypatch):
    fc = _fermions(6, phase=phase)
    ed = np.asarray(fc.get_gs(mode="ED").get_four_correlation_tensor())
    wf = fc.get_gs()
    dtypes = []
    arrays = fourpoint._arrays_lpr

    def probe(psi):
        out = arrays(psi)
        dtypes.extend(a.dtype for a in out)
        return out
    monkeypatch.setattr(fourpoint, "_arrays_lpr", probe)
    T = wf.get_four_correlation_tensor(ctmode="batched")
    assert T == pytest.approx(ed, abs=1e-6)
    assert set(dtypes) == {np.dtype(complex if phase else float)}
    monkeypatch.setattr(pch, "REAL_ARITHMETIC", False)
    assert wf.get_four_correlation_tensor(ctmode="batched") == pytest.approx(
        T, abs=1e-12)
    # a complex state that mixes the two fermion parities
    mixed = wf + 0.7j*(fc.Cdag[1]*wf) + 0.4*(fc.C[4]*wf)
    assert mixed.get_four_correlation_tensor(ctmode="batched") == \
        pytest.approx(mixed.get_four_correlation_tensor(ctmode="fold"),
                      abs=1e-10)


def test_four_point_tensor_of_native_spinful_sites():
    fc = _hubbard(3)
    wf = fc.get_gs()
    assert wf.get_four_correlation_tensor(ctmode="batched") == pytest.approx(
        wf.get_four_correlation_tensor(ctmode="fold"), abs=1e-10)


def _check_density_matrices(c, wf, pairs):
    """The matrices of one contraction against one vev per element"""
    for i, j in pairs:
        # None would be the fallback to the reference itself
        assert densitymatrix._contracted_dms(c, wf, i, j) is not None
        one = densitymatrix.site_and_pair_dms(c, wf, i, j)
        ref = (densitymatrix._elementwise_dm(c, wf, i),
               densitymatrix._elementwise_dm(c, wf, j),
               densitymatrix._elementwise_dm(c, wf, i, j))
        for a, b in zip(one, ref):
            assert a == pytest.approx(b, abs=1e-8)
        assert densitymatrix.reduced_dm_projective(c, wf, i) == \
            pytest.approx(ref[0], abs=1e-8)
        assert np.max(np.abs(ref[2] - np.diag(np.diag(ref[2])))) > 1e-3


def _check_against_ed(c, wf, pairs):
    we = c.get_gs(mode="ED")
    for i, j in pairs:
        assert c.get_mutual_information(wf, i, j) == pytest.approx(
            c.get_mutual_information(we, i, j), abs=1e-5)
        assert c.get_pair_entropy(wf, i, j) == pytest.approx(
            c.get_pair_entropy(we, i, j), abs=1e-5)


@pytest.mark.parametrize("version", VERSIONS)
def test_density_matrices_of_spin_one_half(version):
    sc = _spins(["1/2"]*6, version, field=(0.3, 0.2))
    wf = sc.get_gs()
    _check_density_matrices(sc, wf, [(0, 1), (4, 1), (5, 0)])
    _check_against_ed(sc, wf, [(0, 1), (4, 1), (0, 5), (4, 5)])


@pytest.mark.parametrize("version", VERSIONS)
def test_density_matrices_of_mixed_spins(version):
    """A spin 1 next to spins 1/2, with a complex state"""
    sc = _spins(["1/2", "1", "1/2", "1"], version, field=(0.3, 0.2))
    wf = sc.get_gs()
    _check_density_matrices(sc, wf, [(2, 1)])
    _check_against_ed(sc, wf, [(3, 1)])


@pytest.mark.parametrize("version", VERSIONS)
def test_singlets_of_spin_five_halves(version):
    """Two uncoupled dimers: a site of a singlet has entropy log(6), the
    two sites of a dimer 2 log(6) of mutual information, and sites of
    different dimers none"""
    sc = spinchain.Spin_Chain(["5/2"]*4, itensor_version=version)
    sc.set_hamiltonian(sc.SS(0, 1) + sc.SS(2, 3))
    sc.maxm, sc.nsweeps = 30, 12
    wf = sc.get_gs()
    assert sc.get_site_entropy(wf, 1) == pytest.approx(np.log(6), abs=1e-5)
    assert sc.get_mutual_information(wf, 0, 1) == pytest.approx(
        2*np.log(6), abs=1e-5)
    assert sc.get_mutual_information(wf, 2, 1) == pytest.approx(0, abs=1e-5)


@pytest.mark.parametrize("sector", [{}, {"Nf": 3}], ids=["dense", "Nf"])
@pytest.mark.parametrize("version", VERSIONS)
def test_density_matrices_of_fermions(version, sector):
    fc = _fermions(6, version)
    if sector:
        fc.set_conserved_sector(**sector)
    wf = fc.get_gs()
    _check_density_matrices(fc, wf, [(1, 2), (1, 4), (4, 1), (5, 0)])
    _check_against_ed(fc, wf, [(1, 4), (3, 0)])
    if not sector:
        # a state of two parities: the elements odd in the fermions carry
        # the string to the end of the chain
        mixed = (wf + 0.7j*(fc.Cdag[1]*wf) + 0.4*(fc.C[4]*wf)).normalize()
        assert abs(fc.vev(fc.C[3], wf=mixed)) > 1e-3
        _check_density_matrices(fc, mixed, [(1, 4), (4, 1), (3, 2)])
