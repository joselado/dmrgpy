"""Regressions for the hole hunt of 2026-12-10 (lens boson-metts): METTS.

1. Each METTS sample starts from a product state, and the two-site update
   of TDVP (or of the implicit route) sees a term of H only through the
   two sites it updates. A term that reaches beyond two neighbours acts on
   the product state as a mean field and never opens the bonds it
   crosses, so the samples stayed close to product states. The METTS
   Markov chain built exactly from the library's own evolution of each
   product state (no sampling) gave <H> 20.7% above thermal ED on a
   spin-1/2 star (S0.S2 + S2.S3 + 0.8 Sx1 Sx2 + 0.4 sum Sx, T=1), 18.7% on
   the spin-1 star and 1.4% on a Heisenberg ring of 4 sites, on "python"
   and v3, and the implicit route as much. When a term of H skips a site,
   each sample now takes a global subspace expansion (Krylov order 3)
   before each of its first two steps; one expansion left 1.3e-3 (TDVP)
   and 2.7e-2 (implicit) on the spin-1 star.
2. The METTS guard sent a boson hopping with 17 states per site (289 on
   its support, above the dense cap of 256) to the products it reads one
   by one, dropped the move, and refused a plain Bose-Hubbard chain with
   ("N",) as a kinetic constraint, after 26.7 s of random witness at 6
   sites. Such a group is now summed sparsely, so its moves are exact.

The tests of part 1 use the exact Markov chain of the reviewer: every
product state of both bases is evolved by the session's metts_evolve, the
transition matrices |<j|phi_i>|^2 are formed, and the stationary <H> is
compared with thermal ED. No METTS statistics enter."""
import io
import contextlib
import itertools
import time
import warnings

import numpy as np
import pytest

from dmrgpy import bosonchain, cppext, spinchain
from dmrgpy.imaginarytime import metts_plan, session_plan_kwargs
from dmrgpy.vevtk import mettsvev
from dmrgpy.vevtk.mettsvev import _check_basis


BACKENDS = ["python",
            pytest.param(3, marks=pytest.mark.skipif(
                not cppext.available(3), reason="v3 extension not built"))]


def model(sc, kind, n):
    X, Y, Z = sc.Sx, sc.Sy, sc.Sz
    heis = lambda i, j, J=1.0: J*(X[i]*X[j] + Y[i]*Y[j] + Z[i]*Z[j])
    if kind == "star":   # site 1 is touched by Sx only, S0.S2 skips it
        h = heis(0, 2) + heis(2, 3) + 0.8*X[1]*X[2]
    elif kind == "ring":
        h = sum(heis(i, (i+1) % n) for i in range(n))
    elif kind == "J1J2":
        h = sum(heis(i, i+1) for i in range(n-1)) + \
            sum(heis(i, i+2, 0.5) for i in range(n-2))
    elif kind == "triple":
        h = sum(X[i]*X[i+1]*X[i+2] for i in range(n-2))
    elif kind == "open":
        h = sum(heis(i, i+1) for i in range(n-1))
    elif kind == "field":
        h = 0*X[0]
    return h + 0.4*sum(X[i] for i in range(n))


def chain(kind, n=4, spin=2, backend="python"):
    sc = spinchain.Spin_Chain([spin]*n, itensor_version=backend)
    sc.set_hamiltonian(model(sc, kind, n))
    return sc


def stationary_energy(MB, T, gse_order, itime="tdvp", basis=("Sz", "Sx")):
    """<H> of the METTS Markov chain with no sampling noise: the
    stationary distribution of the chain of collapses, alternating the
    two bases, from the session's own evolution of each product state"""
    s = MB._session
    s.set_sweep_params(MB.maxm, MB.nsweeps, MB.cutoff, MB.noise)
    hterms = MB.hamiltonian.to_terms()
    s.set_hamiltonian(hterms)
    kw = session_plan_kwargs(MB, metts_plan(MB, T, itime, None, 0.05))
    types = mettsvev._site_types(MB)
    vec = {b: [np.linalg.eigh(t.matrix(b))[1] for t in types] for b in basis}
    labs = list(itertools.product(*[range(len(t.matrix("Sz"))) for t in types]))
    prod = {b: [s.product_mps([list(vec[b][k][:, l[k]].astype(complex))
                               for k in range(MB.ns)]) for l in labs]
            for b in basis}
    phis = {b: [s.metts_evolve(p, T, 0.05, 30, gse_order=gse_order, **kw)
                for p in prod[b]] for b in basis}
    E = {b: np.array([s.overlap_aMb(p, hterms, p).real for p in phis[b]])
         for b in basis}
    def trans(a, b):
        P = np.array([[abs(s.overlap(q, p))**2 for q in prod[b]]
                      for p in phis[a]])
        return P/P.sum(1, keepdims=True)
    Pab, Pba = trans(*basis), trans(*basis[::-1])
    vals, vl = np.linalg.eig((Pab @ Pba).T)
    pa = np.real(vl[:, np.argmin(abs(vals - 1))])
    pa /= pa.sum()
    return 0.5*(pa @ E[basis[0]] + (pa @ Pab) @ E[basis[1]])


def thermal(MB, T):
    return float(np.real(MB.vev(MB.hamiltonian, mode="ED", T=T)))


@pytest.mark.parametrize("kind,order", [("open", 0), ("triple", 3)])
def test_expansion_is_taken_when_a_term_skips_a_site(kind, order):
    # a term on two neighbours is seen whole by the update of its bond; a
    # contiguous three-site term is not, so it counts as skipping too
    assert mettsvev.expansion_order(chain(kind, n=5)) == order


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("kind,before", [("star", 0.1152)])
def test_metts_chain_is_thermal_when_a_term_skips_a_site(backend, kind,
                                                         before):
    sc = chain(kind, backend=backend)
    exact = thermal(sc, 1.0)
    order = mettsvev.expansion_order(sc)
    assert order == 3
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fixed = stationary_energy(sc, 1.0, order)
        # the bias of the plain evolution is the same number on both
        # backends, so it is recorded on v3 only
        plain = stationary_energy(sc, 1.0, 0) if backend == 3 else None
    assert abs(fixed - exact) < 1e-4
    if plain is not None:
        assert plain - exact == pytest.approx(before, abs=2e-3) # the bias pinned


@pytest.mark.parametrize("backend", BACKENDS)
def test_implicit_route_takes_the_expansion_too(backend):
    # the default below T of about 0.12; forced here at T=1. Without the
    # expansion the star is 0.112 high, with it 0.0015 (the implicit
    # route's own error at this plan)
    sc = chain("star", backend=backend)
    exact = thermal(sc, 1.0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fixed = stationary_energy(sc, 1.0, mettsvev.expansion_order(sc),
                                  itime="implicit")
    assert abs(fixed - exact) < 5e-3


@pytest.mark.parametrize("backend", BACKENDS)
def test_spin_one_star_needs_the_second_expansion(backend):
    # one expansion left 1.3e-3 here with TDVP
    sc = chain("star", spin=3, backend=backend)
    exact = thermal(sc, 1.0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fixed = stationary_energy(sc, 1.0, mettsvev.expansion_order(sc))
    assert abs(fixed - exact) < 1e-4


@pytest.mark.skipif(not cppext.available(3), reason="v3 extension not built")
def test_spin_one_star_on_the_implicit_route():
    # one expansion left 2.7e-2 here, whatever its order; the second one
    # leaves the route's own error, 2.4e-4 (1.5e-3 on the open chain)
    sc = chain("star", spin=3, backend=3)
    exact = thermal(sc, 1.0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fixed = stationary_energy(sc, 1.0, mettsvev.expansion_order(sc),
                                  itime="implicit")
    assert abs(fixed - exact) < 2e-3


@pytest.mark.parametrize("backend", BACKENDS[:1])
def test_nearest_neighbour_chain_is_unchanged(backend):
    # no term skips a site, so no expansion and the same numbers as the
    # plain evolution: metts_vev at a fixed seed equals the session called
    # with gse_order=0
    sc = chain("open", n=5, backend=backend)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        got = sc.metts_vev(sc.hamiltonian, T=1.0, nsamples=3, nwarmup=1,
                           seed=7, itime="tdvp")
        s = sc._session
        kw = dict(njobs=1) if backend == "python" else {}
        means, _ = s.metts_vev([sc.hamiltonian.to_terms()], 1.0, 3, 1, 0.05,
                               ["Sz", "Sx"], 7, 30, gse_order=0, **kw)
    assert got[0] == means[0]


def boson_chain(n, nb):
    bc = bosonchain.Bosonic_Chain(n, maxnb=[nb]*n, itensor_version="python")
    h = sum(-1.0*(bc.Adag[i]*bc.A[i+1] + bc.Adag[i+1]*bc.A[i])
            for i in range(n-1))
    h = h + sum(0.5*(bc.N[i]*bc.N[i] - bc.N[i]) - 0.2*bc.N[i]
                for i in range(n))
    bc.set_hamiltonian(h + 0.3*bc.X[0])
    return bc


def test_boson_hopping_above_the_dense_cap_is_read_exactly(monkeypatch):
    # 17 states per site, 289 on the support of a hopping: summed
    # sparsely, so ("N",) is accepted as at 16 states, with no witness
    def refuse(self, *a, **k):
        raise RuntimeError("the guard drew the random witness")
    monkeypatch.setattr(bosonchain.Bosonic_Chain, "random_state", refuse)
    bc = boson_chain(6, 17)
    t0 = time.time()
    with contextlib.redirect_stdout(io.StringIO()):
        _check_basis(bc, ("N",))
    assert time.time() - t0 < 5.


def test_a_move_the_guard_cannot_read_is_named_as_such(monkeypatch):
    # with the move cap lowered below the 289 states of a hopping, the
    # refusal says that the guard did not read a move, not that H has a
    # kinetic constraint
    monkeypatch.setattr(mettsvev, "_MAX_CONTEXT", 200)
    with pytest.raises(ValueError, match="cannot show the basis connected") \
            as e:
        with contextlib.redirect_stdout(io.StringIO()):
            _check_basis(boson_chain(4, 17), ("N",))
    assert "above the 200 read" in str(e.value)
    assert "(a kinetic constraint, as P Sx P)" not in str(e.value)
