"""Regressions for the third hole hunt of 2026-12-06 (lens metts-lattice):
the METTS collapse basis guard.

1. A basis whose collapse states are only moved by H, on an H whose moves
   depend on the state of the neighbours (a kinetic constraint), is
   refused unless the guard can show that H connects every product state
   of the basis. On the PXP-type chain sum_i P_dn(i-1) Sx_i P_dn(i+1)
   + 0.3 sum_i Sz_i, basis_ops=("Sz",) was accepted and gave <H> = -0.305,
   -1.956, -1.903 by seed on "python" (exact -1.6748), each seed frozen in
   the fragment of its first sample. A basis connected only through
   moves that depend on other sites (an East chain) mixes slowly, and is
   refused as well (the author's pick; it warned before).
2. On a Z3 or Z4 clock chain the projector names Proj0, Proj1, ... collapse
   onto the number states, so the samples keep sum_k N_k mod Z. The guard
   read them by their distinct eigenvalues and accepted ("Proj0",):
   <Prod Tau + h.c.> = 2 or -1 at stderr 0 for an exact 0.2910.
3. A term on a support above 256 states sent the guard to the random MPO
   witness (15 to 35 s at 20 spins, 149 s at 100) although a product term
   has exact label changes."""
import numpy as np
import warnings

import pytest
from scipy.sparse.csgraph import connected_components

from dmrgpy import parafermionchain, spinchain
from dmrgpy.vevtk import mettsvev
from dmrgpy.vevtk.mettsvev import _check_basis, _site_types


@pytest.fixture(autouse=True)
def _seed():
    np.random.seed(0)


@pytest.fixture
def no_witness(monkeypatch):
    """fail if the guard draws the random witness state"""
    def refuse(self, *a, **k):
        raise RuntimeError("the guard drew the random witness")
    monkeypatch.setattr(spinchain.Spin_Chain, "random_state", refuse)


def pxp(n=6, extra=0.):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    Pd = [0.5 - sc.Sz[i] for i in range(n)]
    h = 0
    for i in range(n):
        t = sc.Sx[i]
        if i > 0: t = Pd[i-1]*t
        if i < n-1: t = t*Pd[i+1]
        h = h + t + extra*sc.Sx[i]
    h = h + sum(0.3*sc.Sz[i] for i in range(n))
    sc.set_hamiltonian(h)
    return sc


def test_pxp_with_one_diagonal_name_is_refused():
    with pytest.raises(ValueError, match="cannot show"):
        _check_basis(pxp(), ("Sz",))


@pytest.mark.parametrize("basis", [("Sx",), ("Sz", "Sx")])
def test_pxp_with_a_mixing_basis_is_accepted(basis):
    _check_basis(pxp(), basis)


def test_pxp_plus_free_flips_is_accepted():
    """an unconstrained Sx_i next to the constrained one: every site
    flips in every context, so ("Sz",) samples every state"""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _check_basis(pxp(extra=0.5), ("Sz",))


def east(n=5):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    h = sc.Sx[0] + sum((0.5 + sc.Sz[i-1])*sc.Sx[i] for i in range(1, n))
    h = h + sum(0.3*sc.Sz[i] for i in range(n))
    sc.set_hamiltonian(h)
    return sc


def test_a_constraint_seeded_by_a_free_site_is_refused():
    """East-type chain: site 0 flips freely, site i flips only when site
    i-1 is up. It is connected, through site 0, but it mixes slowly: 60
    samples of seed 2 on "python" kept <Sz_4> = -0.5 at stderr 0 for an
    exact -0.131 at T=0.5. It was accepted with a warning, and is refused
    since the author's pick of 2026-12-06, naming a mixing basis"""
    with pytest.raises(ValueError, match="conditional moves") as err:
        _check_basis(east(), ("Sz",))
    assert 'basis_ops=("Sz","Sx")' in str(err.value)
    assert 'mode="ED"' in str(err.value)


def test_a_constraint_seeded_by_a_free_site_takes_a_mixing_basis():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _check_basis(east(), ("Sz", "Sx"))


def _dense(sc, MO):
    types = _site_types(sc)
    D = int(np.prod([t.dim for t in types]))
    out = np.zeros((D, D), dtype=complex)
    for term in MO.op:
        M = np.eye(D, dtype=complex)
        for (name, k) in term[1:]:
            if name == "Id": continue
            F = np.ones((1, 1))
            for j, t in enumerate(types):
                F = np.kron(F, np.asarray(t.matrix(name), dtype=complex).T
                            if j == k else np.eye(t.dim))
            M = M @ F
        out += term[0]*M
    return out


def _components(sc, name):
    """connected components of H in the product basis of eigh(name) on
    each site, the basis the "python" sampler collapses onto"""
    H = _dense(sc, sc.hamiltonian)
    B = np.ones((1, 1))
    for t in _site_types(sc):
        B = np.kron(B, np.linalg.eigh(
            np.asarray(t.matrix(name), dtype=complex).T)[1])
    A = np.abs(B.conj().T @ H @ B) > 1e-9*np.abs(H).max()
    return connected_components(A, directed=False)[0]


def test_an_accepted_single_name_basis_is_connected():
    """random constrained spin-1/2 models on 4 sites: whenever the guard
    accepts ("Sz",) or ("Sx",), H connects every product state of that
    basis. The fuzz also has to refuse at least the fragmented ones it
    meets, which the old guard accepted"""
    rng = np.random.default_rng(3)
    n, refused, fragmented = 4, 0, 0
    for trial in range(60):
        sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
        P = [[0.5 - sc.Sz[i], 0.5 + sc.Sz[i]] for i in range(n)]
        h = sum(rng.normal()*sc.Sz[i] for i in range(n))
        for i in range(n):
            if rng.random() < 0.5: continue
            t = sc.Sx[i]
            for j in (i-1, i+1):
                if 0 <= j < n and rng.random() < 0.7:
                    t = P[j][rng.integers(2)]*t
            h = h + rng.normal()*t
        for i in range(n-1):
            if rng.random() < 0.3:
                h = h + rng.normal()*sc.Sx[i]*sc.Sx[i+1]
            if rng.random() < 0.3:
                h = h + rng.normal()*sc.Sz[i]*sc.Sz[i+1]
        sc.set_hamiltonian(h)
        for name in ("Sz", "Sx"):
            nc = _components(sc, name)
            fragmented += nc > 1
            try:
                _check_basis(sc, (name,))
            except ValueError:
                refused += 1
                continue
            assert nc == 1, (trial, name, nc)
    assert fragmented > 0 and refused >= fragmented


def potts(Z, n=4):
    sc = parafermionchain.Parafermionic_Chain(n, Z=Z, itensor_version="python")
    h = 0
    for i in range(n-1):
        h = h - (sc.Sig[i]*sc.Sigd[i+1] + sc.Sigd[i]*sc.Sig[i+1])
    for i in range(n):
        h = h - 0.6*(sc.Tau[i] + sc.Taud[i])
    sc.set_hamiltonian(h)
    return sc


@pytest.mark.parametrize("Z", [3, 4])
@pytest.mark.parametrize("basis", [("Proj0",), ("Proj1",), ("Proj2",),
                                   ("Proj0", "Proj1")])
def test_projector_names_on_a_clock_chain_are_refused(Z, basis):
    with pytest.raises(ValueError, match="Z%d|Z2" % Z):
        _check_basis(potts(Z), basis)


def test_number_name_on_a_clock_chain_keeps_its_message():
    with pytest.raises(ValueError, match=r"Z3 symmetry exp\(2 pi i Q/3\)"):
        _check_basis(potts(3), ("N",))


def _big_term_chain(n, nbig, conserving):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    pairs = [(i, j) for i in range(n) for j in range(i+1, n)]
    if conserving: # keeps Sz: hopping and a 9-site Sz string
        h = sum(sc.Sx[i]*sc.Sx[j] + sc.Sy[i]*sc.Sy[j] for i, j in pairs)
        t = 0.2
        for k in range(nbig): t = t*sc.Sz[k]
    else: # breaks Sz with no Z_m left
        h = sum(sc.Sx[i]*sc.Sx[j] for i, j in pairs)
        h = h + sum(0.3*sc.Sz[i] for i in range(n)) + 0.4*sc.Sx[n-1]
        t = 0.2
        for k in range(nbig): t = t*sc.Sx[k]
    sc.set_hamiltonian(h + t)
    return sc


def test_a_large_product_term_is_read_exactly(no_witness):
    """a 9-site product term (512 states) no longer sends the guard to
    the random witness: accepted when H breaks Sz, refused when it
    keeps it"""
    _check_basis(_big_term_chain(12, 9, False), ("Sz",))
    with pytest.raises(ValueError, match="charge Sz|sum_i Sz_i"):
        _check_basis(_big_term_chain(12, 9, True), ("Sz",))


def test_two_products_on_one_large_support_stay_inexact(monkeypatch):
    """two products on the same 9-site support can cancel: they are
    summed sparsely since 2026-12-10, which is exact, and only a sum too
    dense for that (here with _SPARSE_NNZ lowered) keeps the witness, as
    _split_by_support says"""
    sc = spinchain.Spin_Chain(["S=1/2"]*10, itensor_version="python")
    a, b = 1., 1.
    for k in range(9): a = a*sc.Sx[k]; b = b*sc.Sy[k]
    sc.set_hamiltonian(a + b + sc.Sz[9])
    types = _site_types(sc)
    groups = mettsvev._local_groups(sc.hamiltonian, types)
    pieces, large, exact = mettsvev._split_by_support(groups)
    assert exact and not large
    assert isinstance(pieces[tuple(range(9))], mettsvev._SparsePiece)
    monkeypatch.setattr(mettsvev, "_SPARSE_NNZ", 1000)
    pieces, large, exact = mettsvev._split_by_support(groups)
    assert not exact
    sc.set_hamiltonian(a + sc.Sz[9])
    groups = mettsvev._local_groups(sc.hamiltonian, types)
    assert mettsvev._split_by_support(groups)[2]


def test_a_term_that_cancels_to_rounding_is_not_a_move():
    """(Sx+iSy)^2 vanishes on spin 1/2, so H below is a constant. Its
    expanded terms cancel in the pieces to rounding, which the guard read
    as moves relative to that rounding, and accepted ("Sx",), with every
    product state its own fragment (found by the fuzz of this fix)"""
    sc = spinchain.Spin_Chain(["S=1/2", "S=1"], itensor_version="python")
    pp = [(sc.Sx[k] + 1j*sc.Sy[k])*(sc.Sx[k] + 1j*sc.Sy[k]) for k in (0, 1)]
    t = 1.59*pp[0]*pp[1] + 0.45*sc.Sz[0]*sc.Sz[0]
    sc.set_hamiltonian(t + t.get_dagger())
    with pytest.raises(ValueError):
        _check_basis(sc, ("Sx",))


def test_two_sites_that_only_move_together_are_accepted():
    """spin 1 pair with moves that change both sites at once, connected
    with no single free site: the pair step of the closure sees it"""
    sc = spinchain.Spin_Chain(["S=1", "S=1"], itensor_version="python")
    p = [sc.Sx[k] + 1j*sc.Sy[k] for k in (0, 1)]
    t = 2.94*sc.Sx[0]*p[1] + 0.15*p[0]*p[1]*p[1] + 0.73*sc.Sy[0]*p[1]
    sc.set_hamiltonian(t + t.get_dagger())
    assert _components(sc, "Sz") == 1
    with warnings.catch_warnings(): # no condition on other sites
        warnings.simplefilter("error")
        _check_basis(sc, ("Sz",))
