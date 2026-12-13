"""Regressions for the second hole hunt of 2026-12-06 (cluster
nh-metts-misc): the METTS collapse basis guard refuses a basis frozen in
a symmetry that H keeps with a weight of its own on each site. Before the
fix it tested the chain's charges and each basis name summed uniformly
over the sites only, so it let through ("Sz",) on a spin coupled to a
transverse-field Ising chain by Sz_0 Sz_1 alone (<2Sz_0> = +-1 by seed at
stderr 0, exact 0) and ("Sz",) on an Ising chain with Sx Sx Sx triples,
which keeps 4Sz_1Sz_2 and 8Sz_0Sz_2Sz_3 (<4Sz_1Sz_2> = +-1 at stderr 0,
exact -0.4621 at T=0.5)."""
import numpy as np
import pytest

from dmrgpy import cppext, spinchain
from dmrgpy.vevtk.mettsvev import _Lattice, _check_basis

V3 = pytest.mark.skipif(not cppext.available(3),
    reason="requires the compiled mpscpp3 (ITensor v3) extension")
KW = dict(maxm=16, nsweeps=4, cutoff=1e-12)
T = 0.5


@pytest.fixture(autouse=True)
def _seed():
    np.random.seed(0) # the random witness of the guard


def ising_impurity(v, n=4):
    """a transverse-field Ising chain on sites 1..n-1, and site 0 coupled
    to it by Sz_0 Sz_1 only: H keeps Sz_0"""
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=v, **KW)
    h = sum(sc.Sz[i]*sc.Sz[i+1] for i in range(n-1))
    h = h + sum(0.8*sc.Sx[i] for i in range(1, n))
    sc.set_hamiltonian(h)
    return sc, h


def ising_triples(v, n=4):
    """Ising plus Sx Sx Sx on three neighbours: every term flips an odd
    number of spins, so the sum of Sz is broken with no Z_m left, but H
    keeps 4Sz_1Sz_2 and 8Sz_0Sz_2Sz_3"""
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=v, **KW)
    h = sum(sc.Sz[i]*sc.Sz[i+1] for i in range(n-1))
    h = h + sum(0.5*sc.Sx[i]*sc.Sx[i+1]*sc.Sx[i+2] for i in range(n-2))
    sc.set_hamiltonian(h)
    return sc, h


def spin1_impurity(v, n=4):
    """the same as ising_impurity on spin 1, with a single-ion anisotropy
    on site 0: H keeps every function of Sz_0, which has three levels"""
    sc = spinchain.Spin_Chain(["S=1"]*n, itensor_version=v, **KW)
    h = sum(sc.Sz[i]*sc.Sz[i+1] for i in range(n-1)) + 0.3*sc.Sz[0]*sc.Sz[0]
    h = h + sum(0.8*sc.Sx[i] for i in range(1, n))
    sc.set_hamiltonian(h)
    return sc, h


def y_impurity(v, n=4, couple="Sy"):
    """ising_impurity turned to y, with a complex collapse basis: H keeps
    Sy_0 when site 0 couples by Sy_0 Sy_1, and nothing when it couples by
    Sx_0 Sx_1"""
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=v, **KW)
    h = sum(sc.Sy[i]*sc.Sy[i+1] for i in range(1, n-1))
    h = h + (sc.Sy[0]*sc.Sy[1] if couple == "Sy" else sc.Sx[0]*sc.Sx[1])
    h = h + sum(0.8*sc.Sz[i] for i in range(1, n))
    sc.set_hamiltonian(h)
    return sc, h


def y_impurity_x(v):
    return y_impurity(v, couple="Sx")


FROZEN = [
    pytest.param("python", ising_impurity, ("Sz",),
                 "the charge sum_k a_k n_k .* a = \\{0: -?1\\}",
                 id="python-ising-impurity"),
    pytest.param(3, ising_triples, ("Sz",),
                 "the parity prod_k exp\\(i pi n_k\\)",
                 id="3-ising-triples", marks=V3),
    pytest.param("python", spin1_impurity, ("Sz",),
                 "the charge sum_k a_k\\(n_k\\)", id="python-spin1-impurity"),
    pytest.param("python", y_impurity, ("Sy",),
                 "eigenvalue of Sy on site k and a = \\{0: -?1\\}",
                 id="python-y-impurity-Sy"),
]


@pytest.mark.parametrize("v,chain,basis,match", FROZEN)
def test_metts_vev_refuses_a_basis_frozen_in_a_weighted_symmetry(
        v, chain, basis, match):
    sc, h = chain(v)
    with pytest.raises(ValueError, match=match) as err:
        sc.metts_vev(h, T, nsamples=4, nwarmup=1, basis_ops=basis, seed=1)
    assert str(err.value).startswith("metts_vev:")


def tfim(v, n=4):
    """the field on every site: H keeps prod_i 2Sx_i, which does not
    commute with Sz, so ("Sz",) samples every sector"""
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=v, **KW)
    h = sum(sc.Sz[i]*sc.Sz[i+1] for i in range(n-1))
    h = h + sum(0.8*sc.Sx[i] for i in range(n))
    sc.set_hamiltonian(h)
    return sc, h


# Controls. The names with Sy check the complex eigenbasis of a name.
MIXING = [(ising_triples, ("Sy", "Sz")), (tfim, ("Sz",)),
          (y_impurity_x, ("Sy",))]
MIXING_IDS = ["ising-triples-Sy", "tfim-Sz", "y-impurity-x-Sy"]


@pytest.mark.parametrize("chain,basis", MIXING, ids=MIXING_IDS)
@pytest.mark.parametrize("v", ["python"])
def test_a_basis_that_mixes_passes_the_guard(v, chain, basis):
    sc, h = chain(v)
    _check_basis(sc, basis)
    _check_basis(sc, basis, caller="metts_dynamical_correlator")


def _signs(*vs):
    """every sign pattern of the nonzero entries of each vector"""
    out = []
    for v in vs:
        nz = [i for i, c in enumerate(v) if c]
        for bits in range(2**len(nz)):
            w = list(v)
            for j, i in enumerate(nz):
                if bits >> j & 1: w[i] = -w[i]
            out.append(w)
    return out


def _lattice(dim, vectors):
    L = _Lattice(dim)
    for v in vectors: L.add({i: c for i, c in enumerate(v) if c})
    return L


def test_the_lattice_finds_each_kind_of_symmetry():
    # the whole of Z^2: nothing conserved
    assert _lattice(2, [(1, 0), (1, 1)]).character() is None
    # ising_impurity: the moves miss site 0, a U(1) on that site
    m, a = _lattice(4, _signs((0, 1, 0, 0), (0, 0, 1, 0),
                              (0, 0, 0, 1))).character()
    assert m == 0 and a in ({0: 1}, {0: -1})
    # ising_triples: Z2 x Z2, any character is even on both triples
    gens = [(1, 1, 1, 0), (0, 1, 1, 1)]
    m, a = _lattice(4, _signs(*gens)).character()
    w = np.array([a.get(i, 0) for i in range(4)])
    assert m == 2 and np.any(w % 2)
    assert all(np.dot(w, g) % 2 == 0 for g in gens)
    # a lattice of index 3: (2,1) and (1,2)
    m, a = _lattice(2, [(2, 1), (1, 2)]).character()
    w = np.array([a.get(i, 0) for i in range(2)])
    assert m == 3 and np.any(w % 3) and np.dot(w, (2, 1)) % 3 == 0
    # index 6: the character has prime order
    m, a = _lattice(1, [(6,)]).character()
    assert m == 2 and a == {0: 1}
