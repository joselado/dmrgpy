"""Holes filled on 2026-12-28, ground states and excited states."""

import warnings

import numpy as np
import pytest
import scipy.linalg as sla
import scipy.sparse as sp

from dmrgpy import cppext, fermionchain, spinchain

V3 = pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="the v3 extension is not compiled"))


def _fermions(L, seed, loss):
    """Random complex hoppings of any reach and interactions, and the matrix"""
    r = np.random.default_rng(seed)
    t = np.triu(r.normal(size=(L, L)) + 1j*r.normal(size=(L, L)), 1)
    t = t + t.conj().T + np.diag(r.normal(size=L))
    V = np.triu(r.normal(size=(L, L)), 1)
    T = t + 1j*loss*np.diag(r.normal(size=L))

    def ham(c):
        return (sum(complex(T[i, j])*c.Cdag[i]*c.C[j]
                    for i in range(L) for j in range(L))
                + sum(V[i, j]*c.N[i]*c.N[j]
                      for i in range(L) for j in range(i + 1, L)))
    a = [np.array([[0, 1], [0, 0]]), np.diag([1, -1]), np.eye(2)]

    def an(i):
        out = np.eye(1)
        for k in range(L):
            out = np.kron(out, a[0] if k == i else a[1] if k < i else a[2])
        return out
    C = [an(i) for i in range(L)]
    N = [x.T@x for x in C]
    M = (sum(T[i, j]*C[i].T@C[j] for i in range(L) for j in range(L))
         + sum(V[i, j]*N[i]@N[j] for i in range(L) for j in range(i + 1, L)))
    return ham, M, np.diag(sum(N)).round().astype(int), N[0]


@pytest.mark.parametrize("version", [V3, "python"])
@pytest.mark.parametrize("nf", [None, 2])
def test_solves_next_to_a_cbe_ground_state(version, nf):
    """dmrg_method="CBE" raised for the excited states, the generalized
    problem and a non-Hermitian H, although the chain can solve them"""
    L = 5
    for loss in (0.0, 0.4):
        ham, M, q, N0 = _fermions(L, 3, loss)
        keep = np.arange(2**L) if nf is None else np.where(q == nf)[0]
        M, A = M[np.ix_(keep, keep)], 1.5 + 0.2*np.diag(N0)[keep]
        e = np.linalg.eigvals(M)
        e = e[np.argsort(e.real)]
        lam = np.linalg.eigvals(M/A[:, None])
        c = fermionchain.Fermionic_Chain(L, itensor_version=version)
        c.set_hamiltonian(ham(c))
        if nf is not None:
            c.set_conserved_sector(Nf=nf)
        c.dmrg_method = "CBE"
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            assert c.gs_energy() == pytest.approx(e[0], abs=1e-6)
            es = np.array(c.get_excited(n=3))
            es = es[np.argsort(es.real)]
            assert es == pytest.approx(e[:3], abs=1e-5)
            got = c.gs_energy_generalized(1.5 + 0.2*c.N[0])
        assert got == pytest.approx(lam[np.argmin(lam.real)], abs=1e-6)


@pytest.mark.parametrize("version", [V3, "python"])
def test_sector_solve_with_the_hamiltonian_as_an_mpo(version):
    """The checks of the blocks of a sector read the terms of H and skipped an
    H of toMPO(): one particle in two groups of sites that no term joins
    stayed in the wrong group, 1.3 too high with no warning"""
    m = np.diag([-1.0]*4 + [0.0]*4)
    for i in range(7):
        m[i, i + 1] = m[i + 1, i] = 0.1 if i < 3 else 0.0 if i == 3 else 1.5
    for _ in range(6):
        c = fermionchain.Fermionic_Chain(8, itensor_version=version)
        c.set_hamiltonian(c.toMPO(sum(m[i, j]*c.Cdag[i]*c.C[j]
                                      for i in range(8) for j in range(8)
                                      if m[i, j] != 0)))
        c.set_conserved_sector(Nf=1)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            assert c.gs_energy() == pytest.approx(
                np.linalg.eigvalsh(m)[0], abs=1e-6)


def _odd_spins(seed, version, L=7, P=1e4):
    """Seven spins under P Sz^2 in a random field: Sz = 1/2 and -1/2 pay the
    same and the field joins them, so the bond states mix values of Sz.
    Returns the matrix of H, a metric A and its matrix, and the chain"""
    r = np.random.default_rng(seed)
    J, h = r.uniform(0.5, 1.5, L - 1), 0.5*r.normal(size=(3, L))
    a = 0.2*r.normal(size=L)
    s = [np.array([[0, 1], [1, 0]])/2, np.array([[0, -1j], [1j, 0]])/2,
         np.diag([0.5, -0.5])]
    S = [[np.kron(np.kron(np.eye(2**i), x), np.eye(2**(L - 1 - i)))
          for i in range(L)] for x in s]
    c = spinchain.Spin_Chain(["S=1/2"]*L, itensor_version=version)

    def ham(X, mul):
        return (sum(J[i]*mul(X[a][i], X[a][i + 1])
                    for a in range(3) for i in range(L - 1))
                + sum(h[a, i]*X[a][i] for a in range(3) for i in range(L))
                + P*mul(sum(X[2]), sum(X[2])))
    c.set_hamiltonian(ham([c.Sx, c.Sy, c.Sz], lambda x, y: x*y))
    return (ham(S, np.matmul), 1 + sum(a[i]*c.Sx[i] for i in range(L)),
            np.eye(2**L) + sum(a[i]*S[0][i] for i in range(L)), c)


@pytest.mark.parametrize("mpo", [False, True])
@pytest.mark.parametrize("version", [V3, "python"])
def test_odd_spins_under_a_penalty_in_a_transverse_field(version, mpo):
    """v3 was 2e-3 to 5e-2 off, and up to 1.2 off for an H of toMPO()"""
    for seed in range(2):
        H, _, _, c = _odd_spins(seed, version)
        if mpo:
            c.set_hamiltonian(c.toMPO(c.hamiltonian))
        e = np.linalg.eigvalsh(H)[:3]
        assert c.gs_energy() == pytest.approx(e[0], abs=1e-6)
        assert np.sort(c.get_excited(n=3).real) == pytest.approx(e, abs=1e-5)


@pytest.mark.parametrize("version", [V3, "python"])
def test_other_solvers_of_odd_spins_under_a_penalty(version):
    """The generalized solve was 1e-2 to 6 off on "python" and up to 0.5 off
    on v3 with no warning, and CBE up to 0.8 off with one"""
    for seed in range(2):
        H, A, a, c = _odd_spins(seed, version, P=1e6)
        assert c.gs_energy_generalized(A) == pytest.approx(
            sla.eigh(H, a, eigvals_only=True, subset_by_index=[0, 0])[0],
            abs=1e-6, rel=0)
        c = _odd_spins(seed, version)[3]
        c.dmrg_method = "CBE"
        assert c.gs_energy() == pytest.approx(
            np.linalg.eigvalsh(_odd_spins(seed, version)[0])[0],
            abs=1e-6, rel=0)


def test_cutoff_under_a_penalty():
    """The weight that a split drops costs up to the diagonal of H, 1e7 here:
    at the default cutoff the energy was 5e-7 off with no warning. The
    reference is H between the states of Sz = 1/2 and -1/2, with the second
    order in 1/P"""
    L, P = 11, 1e7
    s = [sp.csr_matrix(x) for x in ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]],
                                    [[1, 0], [0, -1]])]
    S = [[sp.kron(sp.kron(sp.identity(2**i), x/2), sp.identity(2**(L - 1 - i)),
                  format="csr") for i in range(L)] for x in s]
    cost = P*(sum(S[2]).diagonal().real**2 - 0.25)
    low, high = np.where(cost < 1)[0], np.where(cost > 1)[0]
    for seed in (2, 3):
        r = np.random.default_rng(seed)
        J, h = r.uniform(0.5, 1.5, L - 1), 2.0*r.normal(size=(3, L))

        def ham(X, mul):
            return (sum(J[i]*mul(X[a][i], X[a][i + 1])
                        for a in range(3) for i in range(L - 1))
                    + sum(h[a, i]*X[a][i] for a in range(3) for i in range(L)))
        H = ham(S, lambda x, y: x@y)[low]
        B = H[:, high]
        e = np.linalg.eigvalsh((H[:, low] - B@sp.diags(1/cost[high])
                                @ B.conj().T).toarray())[0] + P/4
        c = spinchain.Spin_Chain(["S=1/2"]*L, itensor_version="python")
        c.set_hamiltonian(ham([c.Sx, c.Sy, c.Sz], lambda x, y: x*y)
                          + P*sum(c.Sz)*sum(c.Sz))
        assert c.gs_energy() == pytest.approx(e, abs=2e-7, rel=0)


@pytest.mark.parametrize("version", [V3, "python"])
def test_penalty_on_a_part_of_the_chain_in_a_sector(version):
    """A penalty on three of eight spins is not a function of the Sz of the
    sector, so the bond states of one charge mix what they pay: "python" was
    0.02 to 0.4 off, with a warning"""
    L, P = 8, 1e6
    up = np.array([[0, 1], [0, 0]])
    Sp, Sz = [[np.kron(np.kron(np.eye(2**i), x), np.eye(2**(L - 1 - i)))
               for i in range(L)] for x in (up, np.diag([0.5, -0.5]))]
    sector = np.where(np.abs(np.diag(sum(Sz))) < 0.1)[0]
    for seed in range(3):
        r = np.random.default_rng(seed)
        J = np.triu(r.normal(size=(L, L)) + 1j*r.normal(size=(L, L)), 1)
        h, part = r.normal(size=L), r.permutation(L)[:3]
        H = sum(J[i, j]*Sp[i]@Sp[j].T for i in range(L) for j in range(L))
        T = sum(Sz[i] for i in part)
        H = H + H.conj().T + sum(h[i]*Sz[i] for i in range(L)) + P*T@T
        c = spinchain.Spin_Chain(["S=1/2"]*L, itensor_version=version)
        p = [c.Sx[i] + 1j*c.Sy[i] for i in range(L)]
        h2 = sum(J[i, j]*p[i]*p[j].get_dagger()
                 for i in range(L) for j in range(i + 1, L))
        T = sum(c.Sz[i] for i in part)
        c.set_hamiltonian(h2 + h2.get_dagger()
                          + sum(h[i]*c.Sz[i] for i in range(L)) + P*T*T)
        c.set_conserved_sector(Sz=0)
        assert c.gs_energy() == pytest.approx(
            np.linalg.eigvalsh(H[np.ix_(sector, sector)])[0], abs=1e-6, rel=0)


def _electrons(seed, version, P=1e6, L=4):
    """Electrons in random hoppings and fields under a penalty on the filling
    of two sites that n0 and n0+1 pay equally"""
    r = np.random.default_rng(seed)
    t = np.triu(r.normal(size=(L, L)) + 1j*r.normal(size=(L, L)), 1)
    U, m, h = 3*r.normal(size=L), r.normal(size=L), 0.5*r.normal(size=L)
    c = fermionchain.Spinful_Fermionic_Chain(L, itensor_version=version)
    H = sum(U[i]*c.Nup[i]*c.Ndn[i] + (m[i] + h[i])*c.Nup[i]
            + (m[i] - h[i])*c.Ndn[i] for i in range(L))
    for i in range(L):
        for j in range(i + 1, L):
            x = complex(t[i, j])*(c.Cdagup[i]*c.Cup[j] + c.Cdagdn[i]*c.Cdn[j])
            H = H + x + x.get_dagger()
    T = c.Nup[0] + c.Ndn[0] + c.Nup[2] + c.Ndn[2]
    c.set_hamiltonian(H + P*T*T - P*(2*int(r.integers(1, 4)) + 1)*T)
    return c


@pytest.mark.parametrize("version", [V3, "python"])
def test_levels_and_gap_under_a_penalty_of_two_equal_fillings(version):
    """The purification of the excited states divided out no overlap, so the
    truncation of their sums was multiplied by the penalty, and levels and
    gap came out 1e-2 off with no warning"""
    c = _electrons(0, version)
    ref = np.sort(c.get_excited(n=2, mode="ED"))
    assert c.get_gap() == pytest.approx(ref[1] - ref[0], abs=2e-5)
    c = _electrons(1, version)
    c.set_conserved_sector(Nf=4)
    ref = np.sort(c.get_excited(n=3, mode="ED"))
    assert np.sort(c.get_excited(n=3)) == pytest.approx(ref, abs=2e-5)


@pytest.mark.parametrize("version", [V3, "python"])
def test_nonhermitian_penalty(version):
    """The imaginary time of a non-Hermitian ground state was counted in units
    of the penalty: 0.5 to 4 off with no warning"""
    for seed in range(2):
        H, _, _, c = _odd_spins(seed, version, L=5, P=1e6)
        g = 0.4*np.random.default_rng(seed + 10).normal(size=5)
        sz = [np.kron(np.kron(np.eye(2**i), np.diag([0.5, -0.5])),
                      np.eye(2**(4 - i))) for i in range(5)]
        e = np.linalg.eigvals(H + 1j*sum(g[i]*sz[i] for i in range(5)))
        c.set_hamiltonian(c.hamiltonian
                          + 1j*sum(g[i]*c.Sz[i] for i in range(5)))
        assert c.gs_energy() == pytest.approx(e[np.argmin(e.real)], abs=1e-6)


@pytest.mark.parametrize("version", [V3, "python"])
def test_nonhermitian_levels_of_a_small_space(version):
    """A search of n levels needs a space of n+2 states and raised in a
    smaller one, where ED answered"""
    for nf, n in ((1, 3), (3, 4), (None, 3)):
        L = 4 if nf is not None else 2
        ham, M, q, _ = _fermions(L, 2, 0.6)
        keep = np.arange(2**L) if nf is None else np.where(q == nf)[0]
        e = np.linalg.eigvals(M[np.ix_(keep, keep)])
        e = e[np.argsort(e.real)][:n]
        c = fermionchain.Fermionic_Chain(
            L, itensor_version="python" if L == 2 else version)
        c.set_hamiltonian(ham(c))
        if nf is not None:
            c.set_conserved_sector(Nf=nf)
        es, ws = c.get_excited_states(n=n)
        es = np.array(es)[np.argsort(np.real(es))]
        assert es == pytest.approx(e, abs=1e-8)
        assert max(np.abs((c.hamiltonian*w).overlap(c.hamiltonian*w)
                          - abs(w.aMb(c.hamiltonian, w))**2).max()
                   for w in ws) < 1e-8


def _penalized_fermions(P, unit, L=6):
    """Random complex hoppings and interactions under P (N - 5/2)^2, with the
    densities of the penalty written as Cdag C, all times unit. Returns the
    levels over unit and a function that sets H on a chain"""
    ham, M, q, _ = _fermions(L, 4, 0.0)
    levels = np.linalg.eigvalsh(M + P*np.diag((q - 2.5)**2))

    def put(c):
        Q = sum(c.Cdag[i]*c.C[i] for i in range(L)) - 2.5
        c.set_hamiltonian(unit*(ham(c) + P*Q*Q))
        return c
    return levels, put


@pytest.mark.parametrize("version", [V3, "python"])
def test_penalty_written_with_creation_and_annihilation(version):
    """A density written as Cdag C was taken for a term that moves something,
    so a penalty of them was not seen: v3 was 0.6 off with no warning"""
    for mpo in (False, True):
        e, put = _penalized_fermions(1e6, 1.0)
        c = put(fermionchain.Fermionic_Chain(6, itensor_version=version))
        if mpo:
            c.set_hamiltonian(c.toMPO(c.hamiltonian))
        assert c.gs_energy() == pytest.approx(e[0], abs=1e-6, rel=0)
        assert np.sort(c.get_excited(n=3)) == pytest.approx(
            e[:3], abs=1e-6, rel=0)


@pytest.mark.parametrize("version", [V3, "python"])
def test_levels_under_a_penalty_in_a_large_unit(version):
    """The matrix of H between the excited states was taken for a
    non-Hermitian one by its rounding, and the levels were 2 units off"""
    e, put = _penalized_fermions(1e6, 1e4)
    for _ in range(3):
        c = put(fermionchain.Fermionic_Chain(6, itensor_version=version))
        assert np.sort(c.get_excited(n=3))/1e4 == pytest.approx(
            e[:3], abs=1e-5, rel=0)


@pytest.mark.parametrize("version", [V3, "python"])
def test_rediagonalization_of_a_repeated_state(version):
    """Two excited states that are one state stopped the diagonalization in
    their span with an exception of scipy"""
    from dmrgpy.algebra.krylov import rediagonalize
    c = _odd_spins(0, version, L=5, P=0.0)[3]
    es, ws = c.get_excited_states(n=2)
    got, _ = rediagonalize(c.hamiltonian, [ws[0], ws[1], ws[0]])
    assert got == pytest.approx(es, abs=1e-8)


def test_nonhermitian_levels_under_a_moderate_penalty():
    """Loss, and a penalty of 100 times the hopping: the imaginary time ended
    in units of the penalty, and the lowest level of get_nh_levels() was up to
    2e-2 off with no warning"""
    L, P = 6, 100.0
    for seed in range(4):
        ham, M, q, _ = _fermions(L, seed, 2.0)
        n0 = 2.0 + 0.5*(seed % 2)
        e = np.linalg.eigvals(M + P*np.diag((q - n0)**2))
        e = e[np.argmin(e.real)]
        c = fermionchain.Fermionic_Chain(L, itensor_version="python")
        Q = sum(c.N) - n0
        c.set_hamiltonian(ham(c) + P*Q*Q)
        assert c.gs_energy() == pytest.approx(e, abs=1e-6)
        assert c.get_nh_levels()[0][0] == pytest.approx(e, abs=2e-3)


@pytest.mark.parametrize("version", [V3, "python"])
def test_order_of_the_nonhermitian_levels_under_a_penalty(version):
    """A state of the penalty in the search made levels 2 units apart a tie,
    ordered by Im E, and get_excited skipped the third one with no warning"""
    L, P = 6, 1e6
    r = np.random.default_rng(3)
    t = np.diag(np.linspace(-2.5, 2.5, L) + 0.6j*np.linspace(1, -1, L)**2
                + 0.9j*r.normal(size=L))
    t = t + 0.7*(np.eye(L, k=1) + np.eye(L, k=-1))
    e = np.linalg.eigvals(t)
    e = e[np.argsort(e.real)]
    c = fermionchain.Fermionic_Chain(L, itensor_version=version)
    Q = sum(c.N) - 1.0
    c.set_hamiltonian(sum(complex(t[i, j])*c.Cdag[i]*c.C[j]
                          for i in range(L) for j in range(L) if t[i, j])
                      + P*Q*Q)
    got = np.array(c.get_excited(n=4))
    assert got == pytest.approx(e[:4], abs=1e-3)


def _solve(c):
    """gs_energy() and whether it warned"""
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        e = c.gs_energy()
    return e, any(issubclass(x.category, RuntimeWarning) for x in w)


@pytest.mark.parametrize("version", [V3, "python"])
def test_wrong_state_under_a_penalty_that_is_not_diagonal_warns(version):
    """P (Sx_tot - m)^2 holds the sweeps at a wrong state that does not change:
    0.1 to 3 off with P=1e6 and no warning. A right energy at P=100 is quiet"""
    L = 6
    s = [np.array([[0, 1], [1, 0]])/2, np.array([[0, -1j], [1j, 0]])/2,
         np.diag([0.5, -0.5])]
    S = [[np.kron(np.kron(np.eye(2**i), x), np.eye(2**(L - 1 - i)))
          for i in range(L)] for x in s]
    r = np.random.default_rng(1)
    J, h = np.triu(r.normal(size=(3, L, L)), 1), 0.5*r.normal(size=(3, L))

    def ham(X, P):
        Q = sum(X[0]) - (0.5*np.eye(2**L) if X is S else 0.5)
        dot = (lambda a, b: a@b) if X is S else (lambda a, b: a*b)
        return (sum(J[a, i, j]*dot(X[a][i], X[a][j]) for a in range(3)
                    for i in range(L) for j in range(i + 1, L))
                + sum(h[a, i]*X[a][i] for a in range(3) for i in range(L))
                + P*dot(Q, Q))
    for P in (1e2, 1e6):
        exact = np.linalg.eigvalsh(ham(S, P))[0]
        c = spinchain.Spin_Chain(["S=1/2"]*L, itensor_version=version)
        c.set_hamiltonian(ham([c.Sx, c.Sy, c.Sz], P))
        e, warned = _solve(c)
        if e == pytest.approx(exact, abs=1e-5, rel=0): assert not warned
        elif abs(e - exact) > 1e-3: assert warned


@pytest.mark.parametrize("version", [V3, "python"])
def test_diagonal_penalties_that_are_right_do_not_warn(version):
    """The check in the units of the hoppings is quiet on a right state"""
    for P in (1e4, 1e6):
        e, put = _penalized_fermions(P, 1.0)
        c = put(fermionchain.Fermionic_Chain(6, itensor_version=version))
        got, warned = _solve(c)
        assert got == pytest.approx(e[0], abs=1e-5, rel=0) and not warned
        assert c.gs_certificate["penalty"]["lowering"] < 1e-5


def test_stuck_state_in_a_sector_under_a_penalty_warns():
    """A penalty on all sites but one freezes that site, and the block sweeps
    of "python" stopped 1e-3 to 4e-3 above the ground state with no warning"""
    L, skip = 8, 3
    part = [i for i in range(L) if i != skip]
    occ = np.array([[(k >> (L - 1 - i)) & 1 for i in range(L)]
                    for k in range(2**L)])
    keep = np.where(occ.sum(axis=1) == 4)[0]
    for seed in (4, 6):
        ham, M, _, _ = _fermions(L, seed, 0.0)
        M = M + 1e6*np.diag((occ[:, part].sum(axis=1) - 6.0)**2)
        exact = np.linalg.eigvalsh(M[np.ix_(keep, keep)])[0]
        c = fermionchain.Fermionic_Chain(L, itensor_version="python")
        Q = sum(c.N[i] for i in part) - 6.0
        c.set_hamiltonian(ham(c) + 1e6*Q*Q)
        c.set_conserved_sector(Nf=4)
        e, warned = _solve(c)
        assert warned or e == pytest.approx(exact, abs=1e-4, rel=0)
