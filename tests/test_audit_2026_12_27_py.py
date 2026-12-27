"""The "python" backend next to a term far larger than the levels: a penalty of
1e2 to 1e7 or a high power of a boson operator (2026-12-27 audit, findings 17
and 34). The references are dense matrices built here."""
import numpy as np
import pytest

from dmrgpy import fermionchain, spinchain
from dmrgpy.bosonchain import SpinBoson_Chain

S = [np.array([[0, .5], [.5, 0]]), np.array([[0, -.5j], [.5j, 0]]),
     np.diag([.5, -.5])]


def at(ops, dims):
    """The product of the matrices ops = {site: matrix}"""
    out = np.eye(1)
    for i, d in enumerate(dims):
        out = np.kron(out, ops.get(i, np.eye(d)))
    return out


def pair_penalty(x, y, z, mul, P):
    """Six spins with P (S^z_0 + S^z_5)^2. The states that pay nothing are two
    blocks that no term joins without a payment."""
    J = [1., .7, 1.2, .9, .6]
    q = z[0] + z[5]
    return (sum(J[i]*mul(a[i], a[i+1]) for a in (x, y, z) for i in range(5))
            + .37*z[0] + .21*x[3] + P*mul(q, q))


def two_values(x, y, z, mul, P):
    """An odd number of spins with P (S^z)^2: S^z = 1/2 and -1/2 pay the same,
    and fields along x and y join them. H is complex."""
    J = [1., -.7, 1.2, .8, .9, -1.1][:len(z)-1]
    q = sum(z[1:], z[0])
    h = sum(J[i]*(mul(x[i], x[i+1]) + mul(y[i], y[i+1])) + .6*mul(z[i], z[i+1])
            + .5*(mul(x[i], y[i+1]) - mul(y[i], x[i+1])) for i in range(len(J)))
    return h + .4*y[1] + .3*x[2] + .2*z[3] + P*mul(q, q)


@pytest.mark.parametrize("model,L,P,n,method", [
    (pair_penalty, 6, 1e6, 5, "state_averaged"),
    (pair_penalty, 6, 1e7, 5, "state_averaged"),
    (two_values, 5, 1e4, 3, "state_averaged"),
    (two_values, 7, 1e4, 2, "penalty")])
def test_levels_under_a_large_penalty(model, L, P, n, method):
    """The state-averaged solve kept one of the two blocks: a level was 0.1 to
    0.9 off in more than half of the starts. With two values of the charge the
    levels were up to 0.2 off, with a warning."""
    ops = [[at({i: s}, [2]*L) for i in range(L)] for s in S]
    exact = np.linalg.eigvalsh(model(*ops, np.matmul, P))[:n]
    for seed in range(4 if method == "state_averaged" else 1):
        np.random.seed(seed)
        c = spinchain.Spin_Chain(["S=1/2"]*L, itensor_version="python")
        c.set_hamiltonian(model(c.Sx, c.Sy, c.Sz, lambda a, b: a*b, P))
        c.maxm, c.nsweeps = 32, 12
        e = np.sort(np.real(c.get_excited(n=n, method=method)))
        assert e == pytest.approx(exact, abs=1e-5)


def test_ground_state_with_two_values_of_a_penalized_charge():
    """P was off the diagonal of the local problems, and the energy was 1e-2 to
    4e-2 off, with a warning."""
    ops = [[at({i: s}, [2]*7) for i in range(7)] for s in S]
    exact = np.linalg.eigvalsh(two_values(*ops, np.matmul, 1e4))[0]
    c = spinchain.Spin_Chain(["S=1/2"]*7, itensor_version="python")
    c.set_hamiltonian(two_values(c.Sx, c.Sy, c.Sz, lambda a, b: a*b, 1e4))
    assert c.gs_energy() == pytest.approx(exact, abs=1e-6)


def spinful_sites(cr, an, mul, P):
    """Three spinful sites in a field along x with P (S^z)^2, the densities
    written as Cdag C. The hopping is complex."""
    n = [mul(cr[i], an[i]) for i in range(6)]
    h = sum(2.*mul(n[2*j], n[2*j+1]) for j in range(3))
    h = h + sum(e*n[i] for i, e in enumerate([.3, -.2, .5, .1, -.4, .25]))
    for j in range(3):
        h = h + .2*(j+1)*(mul(cr[2*j], an[2*j+1]) + mul(cr[2*j+1], an[2*j]))
    for i, t in enumerate([.8+.5j, .8+.5j, -.6+.5j, -.6+.5j]):
        h = h + t*mul(cr[i], an[i+2]) + np.conj(t)*mul(cr[i+2], an[i])
    q = .5*(n[0] + n[2] + n[4] - n[1] - n[3] - n[5])
    return h + P*mul(q, q)


def test_levels_under_a_penalty_written_with_cdag_c():
    """Cdag C did not count as a diagonal term, the penalty set the scale of
    the stops, and the levels were 1e-5 to 2e-4 off with no warning."""
    P, low = 1e6, np.array([[0., 1.], [0., 0.]])
    an = [at({**{k: np.diag([1., -1.]) for k in range(i)}, i: low}, [2]*6)
          for i in range(6)]
    exact = np.linalg.eigvalsh(
        spinful_sites([a.T for a in an], an, np.matmul, P))[:4]
    c = fermionchain.Fermionic_Chain(6, itensor_version="python")
    c.set_hamiltonian(spinful_sites(c.Cdag, c.C, lambda a, b: a*b, P))
    c.maxm, c.nsweeps = 32, 12
    e = np.sort(np.real(c.get_excited(n=4, method="penalty")))
    assert e == pytest.approx(exact, abs=1e-6)


def boson_and_spins(levels, p, lam):
    """A chain of a boson and three spins, lam X^p + N_0 S^z_3 on it, and the
    two matrices of the boson: lam X^p + N/2 for S^z_3 = +-1/2"""
    c = SpinBoson_Chain(["B", "S=1/2", "S=1/2", "S=1/2"],
                        maxnb=[levels, None, None, None])
    c.setup_python()
    h = c.X[0]
    for _ in range(p-1):
        h = h*c.X[0]
    a = np.diag(np.sqrt(np.arange(1., levels)), 1)
    x = lam*np.linalg.matrix_power(a + a.T, p)
    return c, lam*h + c.N[0]*c.Sz[3], [x + s*a.T@a for s in (.5, -.5)]


@pytest.mark.parametrize("levels,p,J", [(4, 6, 1e-5), (20, 6, 1e-2),
                                        (40, 6, .05), (30, 4, 1e-3)])
def test_weak_terms_next_to_a_power_of_a_boson_are_in_the_operator(levels, p, J):
    """J S^z_1 S^z_2 and the fields were cut out of the operator, all of J/4 in
    the product state with no boson."""
    c, h, mats = boson_and_spins(levels, p, 1.)
    c.maxm = 20
    c.set_hamiltonian(c.N[0] + c.Sz[1] + c.Sz[2] + c.Sz[3])
    w = c.get_gs()  # no boson, the spins down
    for term, value in ((c.Sz[1]*c.Sz[2], .25), (c.Sz[1], -.5)):
        got = np.real(c.aMb(w, h + J*term, w)) - mats[1][0, 0]
        assert got == pytest.approx(J*value, rel=1e-3)


def test_ground_state_with_a_weak_coupling_next_to_a_power_of_a_boson():
    """0.1 X^4 on 60 levels and J = 1e-4: the energy was J/4 too high, with
    parallel spins, and with no warning."""
    J = 1e-4
    c, h, mats = boson_and_spins(60, 4, .1)
    c.maxm, c.nsweeps = 20, 40
    c.set_hamiltonian(h + c.N[0] + J*c.Sz[1]*c.Sz[2] + .1*J*c.Sx[1])
    n = np.diag(np.arange(60.))
    # the two spins: the lowest level of J z z + 0.1 J x
    pair = J*at({0: S[2], 1: S[2]}, [2, 2]) + .1*J*at({0: S[0]}, [2, 2])
    exact = min(np.linalg.eigvalsh(m + n)[0] for m in mats) \
        + np.linalg.eigvalsh(pair)[0]
    assert c.gs_energy() == pytest.approx(exact, abs=1e-7)
