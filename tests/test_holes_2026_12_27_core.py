"""Ground states, excited levels and averages that came out wrong with no
warning (2026-12-27). The reference is a dense matrix built here, or ED."""
import warnings

import numpy as np
import pytest

from dmrgpy import bosonchain, cppext, groundstate, mixedchain, spinchain

V3 = pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))
S = {"x": np.array([[0, .5], [.5, 0]]), "y": np.array([[0, -.5j], [.5j, 0]]),
     "z": np.diag([.5, -.5])}


def at(o, j, dims):
    """The matrix o on site j of a chain with these local dimensions"""
    left, right = np.prod(dims[:j], dtype=int), np.prod(dims[j+1:], dtype=int)
    return np.kron(np.kron(np.eye(left), o), np.eye(right))


def spins(n):
    return [[at(S[a], j, [2]*n) for j in range(n)] for a in "xyz"]


def penalized(seed, n, P):
    """A random chain with couplings of order 1 plus P (Sz_tot - m)^2, as a
    function of its operators, the product and the identity"""
    rng = np.random.default_rng(seed)
    J, hz = rng.normal(size=(n-1, 2)), rng.normal(size=n)/2
    m = int(rng.integers(-1, 2))

    def h(x, y, z, mul, one):
        q = sum(z[j] for j in range(n)) - m*one
        return (sum(J[i, 0]*(mul(x[i], x[i+1]) + mul(y[i], y[i+1]))
                    + J[i, 1]*mul(z[i], z[i+1]) for i in range(n-1))
                + sum(hz[j]*z[j] for j in range(n)) + P*mul(q, q))
    return h


def spin_chain(h, n, version):
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    c.set_hamiltonian(h(c.Sx, c.Sy, c.Sz, lambda a, b: a*b, 1))
    return c


@pytest.mark.parametrize("version,purify", [("python", True), (3, False)])
def test_levels_under_a_large_penalty(version, purify):
    """The local solves stopped relative to the penalty, which is in no level:
    0.11 off at P = 1e7 on "python"."""
    if version == 3 and not cppext.available(3):
        pytest.skip("needs the v3 extension")
    for seed in (1, 2, 3):
        h = penalized(seed, 6, 1e7)
        exact = np.linalg.eigvalsh(h(*spins(6), np.matmul, np.eye(64)))[:3]
        c = spin_chain(h, 6, version)
        assert c.get_excited(n=3, purify=purify) == pytest.approx(exact,
                                                                  abs=1e-5)


def test_couplings_next_to_a_penalty_are_in_the_operator():
    """The operator was cut at 1e-7 of its norm, which the penalty sets: the
    ground state of eight spins at P = 1e4 was 3.4e-4 off on "python"."""
    h = penalized(4, 8, 1e4)
    exact = np.linalg.eigvalsh(h(*spins(8), np.matmul, np.eye(256)))[0]
    assert spin_chain(h, 8, "python").gs_energy() == pytest.approx(exact,
                                                                   abs=1e-6)
    # a particle on three sites next to N_i^2 N_j^2: -sqrt(2) g exactly, 0 before
    c, g = bosonchain.Bosonic_Chain(3, maxnb=[10]*3, itensor_version="python"), 2e-5
    t = sum(c.Adag[i]*c.A[i+1] for i in range(2))
    c.set_hamiltonian(sum(c.N[i]*c.N[i]*c.N[i+1]*c.N[i+1] for i in range(2))
                      + g*(t + t.get_dagger()) + sum(.1*n*n - .1*n for n in c.N))
    assert c.gs_energy()/g == pytest.approx(-np.sqrt(2), abs=1e-3)


@pytest.mark.parametrize("version", ["python", V3])
def test_fields_on_the_sites_that_a_penalty_leaves_out(version):
    """No term moves anything between two sites, and the fields of order 1 were
    cut from the operator of "python" at P = 1e7. The last two spins
    are free, and the others have total Sz = 0."""
    n, P = 6, 1e7
    r = np.random.default_rng(1)
    hx, hz = r.normal(size=n), .3*r.normal(size=n)
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    q = sum(c.Sz[:4])
    c.set_hamiltonian(P*q*q + hx[4]*c.Sx[4] + hx[5]*c.Sx[5]
                      + sum(hz[i]*c.Sz[i] for i in range(n)))
    z = np.sort(hz[:4])
    exact = .5*(z[:2].sum() - z[2:].sum()) - .5*sum(np.hypot(hx[4:], hz[4:]))
    assert c.gs_energy() == pytest.approx(exact, abs=1e-6)


@pytest.mark.parametrize("version", ["python", V3])
def test_conjugate_gradient_next_to_a_large_constant(version):
    """omega + E0 - H holds the couplings next to a constant of 1e7 in H. The
    curve of v3 was off by its own peak."""
    n, eta, C = 5, .3, 1e7
    x, y, z = spins(n)

    def h(x, y, z, mul):
        return (sum(mul(x[i], x[i+1]) + mul(y[i], y[i+1])
                    + .7*mul(z[i], z[i+1]) for i in range(n-1))
                + .3*z[0] - .2*z[3])
    H = h(x, y, z, np.matmul)
    e, v = np.linalg.eigh(H)
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    c.set_hamiltonian(h(c.Sx, c.Sy, c.Sz, lambda a, b: a*b) + C)
    e0 = c.gs_energy()
    for w in (.4, 1.1):
        r = np.linalg.solve((w + 1j*eta + e[0])*np.eye(2**n) - H, z[2]@v[:, 0])
        exact = -np.vdot(z[2]@v[:, 0], r).imag/np.pi
        got = c._session.cvm_dynamical_correlator(
            c.Sz[2].to_terms(), c.Sz[2].to_terms(), w, eta, e0, 1e-8, 1000)
        assert got == pytest.approx(exact, abs=1e-4)


def bosons(levels, g, version):
    """H = sum_i (N_i^4 - N_i^3) and a hopping g: (chain, dense matrix)"""
    n = len(levels)
    c = bosonchain.Bosonic_Chain(n, maxnb=levels, itensor_version=version)
    h, H = 0, 0
    for i, d in enumerate(levels):
        N, k = c.N[i], np.arange(d)
        h = h + N*N*N*N - N*N*N
        H = H + at(np.diag(k**4. - k**3), i, levels)
    for i in range(n-1):
        t = g*c.Adag[i]*c.A[i+1]
        a = [at(np.diag(np.sqrt(np.arange(1, levels[j])), 1), j, levels)
             for j in (i, i+1)]
        h, H = h + t + t.get_dagger(), H + g*(a[0].T@a[1] + a[1].T@a[0])
    c.set_hamiltonian(h)
    return c, H


@pytest.mark.parametrize("levels,g,version", [
    ([30, 30], .3, "python"), ([30, 30], 1e-3, "python"),
    ([8, 8, 8], .05, "python"), pytest.param([8, 8, 8], .05, 3, marks=V3.marks)])
def test_very_anharmonic_bosons(levels, g, version):
    """The solve ended with five or more bosons on a site, E = 384 to 1000 for
    an exact -g: the first sweeps chose a wrong particle number."""
    for seed in range(3):
        np.random.seed(seed)
        c, H = bosons(levels, g, version)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            e = c.gs_energy()
        assert e == pytest.approx(np.linalg.eigvalsh(H)[0], abs=1e-6)


def test_levels_of_an_electron_and_two_spins_state_averaged():
    """One electron, S^z free: the block of states settled without the ground
    state in some of the starts."""
    for seed in range(6):
        rng = np.random.RandomState(seed)
        np.random.seed(seed)
        c = mixedchain.Mixed_Spin_Fermion_Chain(["F", "S=3/2", "S=1"],
                                                itensor_version="python")
        h = 0
        for i, j in ((0, 1), (1, 2), (0, 2)):
            a, b = rng.normal(size=2)
            h = h + a*(c.Sx[i]*c.Sx[j] + c.Sy[i]*c.Sy[j]) + b*c.Sz[i]*c.Sz[j]
        c.set_hamiltonian(h + sum(x*c.Sz[i] for i, x in
                                  enumerate(rng.normal(size=3))))
        c.set_conserved_sector(Nf=1)
        exact = c.get_excited(n=2, mode="ED")
        assert c.get_excited(n=2, method="state_averaged") == pytest.approx(
            exact, abs=1e-6)


@pytest.mark.parametrize("version", ["python", V3])
def test_the_certificate_is_that_of_the_state_returned(version, monkeypatch):
    """A second solve that does not end lower is dropped, and the certificate
    of the first one stays with its state."""
    c = spinchain.Spin_Chain(["S=1/2"]*6, itensor_version=version)
    c.set_hamiltonian(sum(c.Sz[i]*c.Sz[i+1] + .6*(c.Sx[i]*c.Sx[i+1]
                          + c.Sy[i]*c.Sy[i+1]) for i in range(5)))
    c.set_conserved_sector(Sz=0)
    probe = groundstate._probe_blocks
    monkeypatch.setattr(groundstate, "_sector_block_starts",
                        lambda self: [groundstate._sector_product_bound(self)[:2]])
    monkeypatch.setattr(groundstate, "_probe_blocks", lambda self, starts:
                        (-100., probe(self, starts)[1]))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        e = c.gs_energy()
    assert e == pytest.approx(c.gs_energy(mode="ED"), abs=1e-8)
    assert c.gs_certificate["energy"] == pytest.approx(e, abs=1e-8)
    assert c.gs_certificate["converged"]


@pytest.mark.parametrize("version", ["python", V3])
def test_a_level_under_a_penalty_is_right_or_warns(version):
    """Mixed spins under P = 3.6e3: the second level of "python" was 3.5e-3 to
    1.6e-2 off with no warning. The weight on the states found before followed
    the penalty, and so did the check of the variance."""
    def chain():
        r, n = np.random.RandomState(102), 5
        kinds = ["S=1/2", "S=1", "S=3/2"]
        c = spinchain.Spin_Chain([kinds[k] for k in r.randint(0, 3, size=n)],
                                 itensor_version=version)
        P, h = 10**r.uniform(2, 5), 0
        for i in range(n-1):
            a, b, _ = r.normal(size=3)
            h = h + a*(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1]) + b*c.Sz[i]*c.Sz[i+1]
        q = sum(c.Sz) - (sum(x % 2 == 0 for x in c.sites) % 2)*.5
        c.set_hamiltonian(h + P*q*q + sum(.4*r.normal()*z for z in c.Sz))
        return c
    exact = chain().get_excited(n=3, mode="ED")
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        e = chain().get_excited(n=3)
    assert np.abs(e - exact).max() < 1e-5 or len(w) > 0


def test_no_level_is_skipped_between_the_blocks_of_a_penalty():
    """Seven spins in random fields with two penalties. The states that pay
    nothing are joined only by flips of three spins that pay on the way, and
    a random start stayed in one of those blocks: a level was skipped with no
    warning, in some of the solves."""
    def h(x, z, mul, one, model):
        r = np.random.default_rng(model)
        P, out = 10**r.uniform(3.5, 5.5), 0
        for i in range(7):
            out = out + r.normal()*x[i]
            out = out + .5*r.normal()*z[i]
        a, b = z[0] + z[1] + z[2] - .5*one, z[1] + z[6]
        return out + P*mul(a, a) + P*mul(b, b)
    x, _, z = spins(7)
    for model, seed in ((33, 0), (43, 4), (2, 1)):  # each skipped a level
        exact = np.linalg.eigvalsh(h(x, z, np.matmul, np.eye(128), model))[:4]
        np.random.seed(seed)
        c = spinchain.Spin_Chain(["S=1/2"]*7, itensor_version="python")
        c.set_hamiltonian(h(c.Sx, c.Sz, lambda a, b: a*b, 1., model))
        assert np.sort(c.get_excited(n=4)) == pytest.approx(exact, abs=1e-5)


def test_the_low_product_states_of_a_penalty():
    """The states and the matrix of H between them, against ED for
    three electronic sites in a sector and the energy of an MPS."""
    from dmrgpy import fermionchain
    from dmrgpy.pyitensor import sector
    from dmrgpy.pyitensor.mpsalgebra import inner
    r = np.random.default_rng(3)
    c = fermionchain.Spinful_Fermionic_Chain(3, itensor_version="python")
    h = 0
    for i in range(3):
        h = h + 200*c.Nup[i]*c.Ndn[i] + r.normal()*c.Nup[i]
        for j in range(i):
            t = r.normal() + 1j*r.normal()
            for d, a in ((c.Cdagup, c.Cup), (c.Cdagdn, c.Cdn)):
                h = h + t*d[i]*a[j] + np.conj(t)*d[j]*a[i]
    c.set_hamiltonian(h)
    c.set_conserved_sector(Nf=3)
    c.get_gs()
    s = c._session
    plans, H = sector.low_product_states(s.sites, s.sector,
                                         s._ampo(s._h_terms), 100, 1e9)
    exact = c.get_excited(n=4, mode="ED")
    assert np.linalg.eigvalsh(H)[:4] == pytest.approx(exact, abs=1e-8)
    x = r.normal(size=len(H)) + 1j*r.normal(size=len(H))
    x = x/np.linalg.norm(x)
    psi = sector.superposition_mps(s.sites, s.sector, plans, x, 100)
    assert inner(psi, s.H, psi) == pytest.approx(np.vdot(x, H@x), abs=1e-7)
