"""The "python" backend next to a high power of a boson operator (2026-12-27
audit, finding 17). The references are dense matrices built here."""
import numpy as np
import pytest

from dmrgpy.bosonchain import SpinBoson_Chain

S = [np.array([[0, .5], [.5, 0]]), np.array([[0, -.5j], [.5j, 0]]),
     np.diag([.5, -.5])]


def at(ops, dims):
    """The product of the matrices ops = {site: matrix}"""
    out = np.eye(1)
    for i, d in enumerate(dims):
        out = np.kron(out, ops.get(i, np.eye(d)))
    return out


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
