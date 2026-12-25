"""Open systems, quenches and generalized eigenvalues on routes that used to
raise: against free fermions, dense matrices and ED."""
import numpy as np
import pytest
import scipy.linalg as sla

from dmrgpy import cppext, fermionchain, spinchain, timedependent
from dmrgpy.lindblad import Lindblad_Chain

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]


def _dense(chain, O):
    m = chain.get_ED_obj().get_operator(O)
    return np.asarray(m.toarray() if hasattr(m, "toarray") else m,
                      dtype=complex)


def _generator(H, jumps):
    """The dense L on the row-major vec(rho)"""
    one = np.eye(len(H))
    L = -1j*(np.kron(H, one) - np.kron(one, H.T))
    for J in jumps:
        n = J.conj().T @ J
        L += np.kron(J, J.conj()) - (np.kron(n, one) + np.kron(one, n.T))/2
    return L


def _spins(version):
    """An XXZ chain with a chiral term, a drive at the ends and dephasing"""
    c = spinchain.Spin_Chain([2]*3, itensor_version=version)
    h = sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1] + 0.5*c.Sz[i]*c.Sz[i+1]
            + 0.3*(c.Sx[i]*c.Sy[i+1] - c.Sy[i]*c.Sx[i+1]) for i in range(2))
    c.set_hamiltonian(h + 0.3*c.Sz[0])
    jumps = [0.8*(c.Sx[0] + 1j*c.Sy[0]), 0.7*(c.Sx[2] - 1j*c.Sy[2]),
             0.5*c.Sz[1]]
    return c, jumps


@pytest.mark.parametrize("version", BACKENDS)
def test_two_time_correlators_of_free_fermions_with_gain_and_loss(version):
    """c_i(t) of a quadratic Lindbladian obeys dc/dt = W c, so <c_i(t) c_j^dag>
    and <c_i^dag(t) c_j> are propagators times the correlation matrix, and the
    density correlator follows from Wick's theorem. This fixes the sign of
    the jumps on operators with an odd number of fermions."""
    n = 3
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h = np.zeros((n, n), dtype=complex)
    for i in range(n - 1):
        h[i, i+1], h[i+1, i] = -np.exp(0.3j), -np.exp(-0.3j)
    c.set_hamiltonian(sum(h[i, j]*c.Cdag[i]*c.C[j]
                          for i in range(n) for j in range(n) if h[i, j]))
    lc = Lindblad_Chain(c, [c.Cdag[0], 0.7*c.C[1], 0.8*c.C[2]])
    gain, loss = np.array([1, 0, 0]), np.array([0, 0.49, 0.64])
    W = -1j*h - np.diag(gain + loss)/2
    G = sla.solve_sylvester(W.conj(), W.T, -np.diag(gain).astype(complex))
    ts = 0.5*np.arange(4)
    U = np.array([sla.expm(W*t) for t in ts])
    hole = (U @ (np.eye(n) - G.T))[:, 0, 2]
    particle = (U.conj() @ G)[:, 0, 2]
    for pair, exact in (((c.C[0], c.Cdag[2]), hole),
                        ((c.Cdag[0], c.C[2]), particle),
                        ((c.N[0], c.N[2]),
                         G[0, 0]*G[2, 2] + particle*hole)):
        for mode in ("ED", "DMRG"):
            _, y = lc.two_time_correlator(pair, nt=4, dt=0.5, mode=mode)
            assert y == pytest.approx(exact, abs=1e-5)


@pytest.mark.parametrize("version", BACKENDS)
def test_thermal_state_as_the_start_of_an_open_evolution(version):
    c, jumps = _spins(version)
    h0 = c.hamiltonian
    h = h0 + 0.4*c.Sx[1]
    lc = Lindblad_Chain(c, jumps, H=h)
    T, ts = 0.6, 0.4*np.arange(5)
    rho = sla.expm(-_dense(c, h0)/T)
    rho = rho/np.trace(rho)
    L = _generator(_dense(c, h), [_dense(c, J) for J in jumps])
    A, B = c.Sz[0] + 0.2*c.Sy[1], c.Sx[0]*c.Sy[2]

    def series(X, O):
        return np.array([np.trace(_dense(c, O) @ (sla.expm(L*t) @ X.ravel())
                                  .reshape(rho.shape)) for t in ts])
    for mode in ("ED", "DMRG"):
        _, y = lc.evolve_and_measure([A, B], nt=5, dt=0.4, T=T, mode=mode)
        assert y == pytest.approx(np.array([series(rho, A), series(rho, B)]),
                                  abs=1e-5)
        _, y = lc.two_time_correlator((A, B), nt=5, dt=0.4, T=T, mode=mode)
        assert y == pytest.approx(series(_dense(c, B) @ rho, A), abs=1e-5)


@pytest.mark.parametrize("version", BACKENDS)
def test_spectrum_of_a_steady_state(version):
    """(L + iw - delta)^{-1} of the dense generator, for a pair whose spectrum
    is complex"""
    c, jumps = _spins(version)
    lc = Lindblad_Chain(c, jumps)
    A, B, delta = c.Sz[0], c.Sz[2] + 0.5*c.Sz[0], 0.8
    es = np.linspace(-3, 3, 13)
    L = _generator(_dense(c, c.hamiltonian), [_dense(c, J) for J in jumps])
    w, V = np.linalg.eig(L)
    rho = V[:, np.argmax(w.real)].reshape(8, 8)
    rho = rho/np.trace(rho)
    one = np.eye(64)

    def half(a, b):
        x, y = (b @ rho).ravel(), a.T.ravel()
        return np.array([-y @ np.linalg.solve(L + (1j*e - delta)*one, x)
                         for e in es])/np.pi
    a, b = _dense(c, A), _dense(c, B)
    exact = (half(a, b) + half(b.conj().T, a.conj().T).conj())/2
    for mode, tol in (("ED", 1e-9), ("DMRG", 3e-3)):
        _, y = lc.get_dynamical_correlator((A, B), es=es, delta=delta,
                                           mode=mode)
        assert y == pytest.approx(exact, abs=tol*np.max(np.abs(exact)))


def test_open_fermions_without_a_hamiltonian_of_the_chain():
    """The loss of electrons at a rate g: <N>(t) = e^{-g t}, and in the empty
    steady state <c(t) c^dag> = e^{-i e t - g t/2}"""
    c, g, e = fermionchain.Fermionic_Chain(2), 0.5, 0.3
    lc = Lindblad_Chain(c, [np.sqrt(g)*c.C[0], c.C[1]], H=e*c.N[0])
    ts, y = lc.evolve_and_measure(c.N[0], rho0=c.N[0], nt=4, dt=0.5, mode="ED")
    assert y == pytest.approx(np.exp(-g*ts), abs=1e-10)
    ts, y = lc.two_time_correlator((c.C[0], c.Cdag[0]), nt=4, dt=0.5, mode="ED")
    assert y == pytest.approx(np.exp(-1j*e*ts - g*ts/2), abs=1e-10)
