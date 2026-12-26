"""Open systems, quenches and generalized eigenvalues on routes that used to
raise: against free fermions, dense matrices and ED."""
import warnings

import numpy as np
import pytest
import scipy.linalg as sla

from dmrgpy import cppext, fermionchain, spinchain, timedependent
from dmrgpy.lindblad import Lindblad_Chain, SteadyStateWarning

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


@pytest.mark.parametrize("version", BACKENDS)
def test_quench_correlator_of_non_reciprocal_electrons(version):
    """<GS|A e^{i(H-E0)t} B|GS> of a Hubbard chain with a hopping that is not
    reciprocal, against ED, for operators with a Jordan-Wigner string"""
    c = fermionchain.Spinful_Fermionic_Chain(3, itensor_version=version)
    h = sum(2*(c.Nup[i] - 0.5)*(c.Ndn[i] - 0.5) for i in range(3))
    for i in range(2):
        for a, b in ((c.Cup, c.Cdagup), (c.Cdn, c.Cdagdn)):
            h = h + 1.3*np.exp(0.2j)*b[i]*a[i+1] + 0.8*b[i+1]*a[i]
    c.set_hamiltonian(h + 0.1*c.Nup[0] - 0.2j*c.Ndn[1])
    name = (c.Cup[0], c.Cdagup[1])
    x = timedependent.evolution_DC(c, name=name, nt=8, dt=0.1, mode="ED")[1]
    y = timedependent.evolution_DC(c, name=name, nt=8, dt=0.1)[1]
    assert y == pytest.approx(x, abs=1e-5)


@pytest.mark.parametrize("sector", [None, 2])
def test_generalized_eigenvalue_of_a_non_hermitian_hamiltonian_on_ed(sector):
    c = fermionchain.Fermionic_Chain(4)
    h = sum(1.3*np.exp(0.2j)*c.Cdag[i]*c.C[i+1] + 0.8*c.Cdag[i+1]*c.C[i]
            + 0.6*c.N[i]*c.N[i+1] for i in range(3)) - 0.3j*c.N[1]
    c.set_hamiltonian(h)
    N = 2 + sum(c.N[i]*c.N[i+1] for i in range(3)) + 0.4*c.N[0]
    H, M = _dense(c, h), _dense(c, N)
    if sector is not None:
        charge = np.diag(_dense(c, sum(c.N))).real
        keep = np.flatnonzero(np.abs(charge - sector) < 1e-9)
        H, M = H[np.ix_(keep, keep)], M[np.ix_(keep, keep)]
    w = sla.eigvals(H, M)
    if sector is not None:
        c.set_conserved_sector(Nf=sector)
    e = c.gs_energy_generalized(N, mode="ED")
    assert e == pytest.approx(w[np.argmin(w.real)], abs=1e-9)


@pytest.mark.parametrize("version", BACKENDS)
def test_generalized_state_of_two_sites_is_the_one_the_readers_measure(version):
    c = fermionchain.Fermionic_Chain(2, itensor_version=version)
    c.set_hamiltonian(1.3*np.exp(0.2j)*c.Cdag[0]*c.C[1] + 0.8*c.Cdag[1]*c.C[0]
                      - 0.3*c.N[0] - 0.2j*c.N[1])
    N = 1 + 2*c.N[0]
    w, v = sla.eig(_dense(c, c.hamiltonian), _dense(c, N))
    k = np.argmin(w.real)
    assert c.gs_energy_generalized(N) == pytest.approx(w[k], abs=1e-7)
    x = v[:, k]/np.linalg.norm(v[:, k])
    assert c.vev(c.N[0]) == pytest.approx(
        np.vdot(x, _dense(c, c.N[0]) @ x), abs=1e-6)


@pytest.mark.parametrize("n", [1, 5])
def test_non_hermitian_levels_on_ed(n):
    """Every level of a short chain, one site included, where the sweeps have
    no update to make"""
    c = spinchain.Spin_Chain([2]*n, itensor_version="python")
    h = sum(c.Sx[i]*c.Sx[i+1] + 0.7*c.Sy[i]*c.Sz[i+1] for i in range(n - 1))
    c.set_hamiltonian(h + 0.8*c.Sx[0] + 0.6j*c.Sz[0] + 0.1*c.Sy[n - 1])
    w = np.linalg.eigvals(_dense(c, c.hamiltonian))
    es, rs = c.get_nh_levels(**({} if n == 1 else {"mode": "ED"}))
    assert np.sort_complex(np.round(es, 8)) == pytest.approx(
        np.sort_complex(np.round(w, 8)), abs=1e-7)
    assert np.all(np.diff(es.real) > -1e-9) and np.max(rs) < 1e-12


@pytest.mark.skipif(not cppext.available(3), reason="needs the v3 extension")
def test_metts_on_v3_in_two_processes():
    """The pooled averages of two Markov chains against ED"""
    c = spinchain.Spin_Chain([2]*4, itensor_version=3)
    c.set_hamiltonian(sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1]
                          + c.Sz[i]*c.Sz[i+1] for i in range(3))
                      + 0.4*sum(c.Sz))
    T, A = 1.0, c.Sz[0]
    ops = [c.hamiltonian, c.Sz[1]]
    out = c.metts_vev(ops, T, nsamples=200, nwarmup=20, seed=5, njobs=2)
    for O, (mean, err) in zip(ops, out):
        assert abs(mean - c.vev(O, T=T, mode="ED")) < max(5*err, 0.03)
    H = _dense(c, c.hamiltonian)
    e, U = np.linalg.eigh(H)
    p = np.exp(-e/T)/np.sum(np.exp(-e/T))
    a = np.abs(U.conj().T @ _dense(c, A) @ U)**2
    ts, mean, err = c.metts_dynamical_correlator(
        (A, A), T, nt=6, dt=0.3, nsamples=60, nwarmup=10, seed=5, njobs=2,
        tdvp_cutoff=1e-8, tdvp_maxdim=20)
    exact = np.array([np.sum(p[:, None]*a*np.exp(
        1j*(e[:, None] - e[None])*t)) for t in ts])
    assert np.all(np.abs(mean - exact) < np.maximum(5*err, 0.03))


@pytest.mark.skipif(not cppext.available(3), reason="needs the v3 extension")
def test_real_time_truncation_of_metts_on_v3():
    """At bond dimension one the two real-time evolutions are mean-field
    ones, and the samples are those of the chain all the same"""
    c = spinchain.Spin_Chain([2]*4, itensor_version=3)
    c.set_hamiltonian(sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1]
                          + 1.5*c.Sz[i]*c.Sz[i+1] for i in range(3)))

    def run(**kw):
        return c.metts_dynamical_correlator((c.Sz[1], c.Sz[1]), 0.5, nt=5,
                                            dt=0.4, nsamples=4, nwarmup=2,
                                            seed=3, **kw)[1]
    plain = run()
    assert run(tdvp_maxdim=16, tdvp_cutoff=1e-13) == pytest.approx(
        plain, abs=1e-6)
    assert np.max(np.abs(run(tdvp_maxdim=1) - plain)) > 1e-3
    assert run() == pytest.approx(plain, abs=1e-10)


@pytest.mark.parametrize("version", BACKENDS)
def test_block_davidson_in_a_conserved_sector(version):
    from dmrgpy.algebra import blockdavidson
    c = fermionchain.Fermionic_Chain(6, itensor_version=version)
    h = sum(1.3*np.exp(0.2j)*c.Cdag[i]*c.C[i+1] + 0.8*c.Cdag[i+1]*c.C[i]
            + 0.6*c.N[i]*c.N[i+1] for i in range(5)) - 0.3j*c.N[1]
    c.set_hamiltonian(h)
    H, charge = _dense(c, h), np.diag(_dense(c, sum(c.N))).real
    keep = np.flatnonzero(np.abs(charge - 2) < 1e-9)
    w = np.linalg.eigvals(H[np.ix_(keep, keep)])
    c.set_conserved_sector(Nf=2)
    es, xs, rs, info = blockdavidson.block_davidson_mps(c, h, 3)
    assert info["converged"]
    assert es[:3] == pytest.approx(w[np.argsort(w.real)][:3], abs=1e-5)


@pytest.mark.parametrize("version", BACKENDS)
def test_quench_correlator_that_leaves_the_sector(version):
    """<GS|C e^{i(H-E0)t} C^dag|GS> with the state of a sector that does not
    hold the global ground state, against dense matrices"""
    c = fermionchain.Fermionic_Chain(5, itensor_version=version)
    hop = sum(np.exp(0.3j)*c.Cdag[i]*c.C[i+1] for i in range(4))
    c.set_hamiltonian(hop + hop.get_dagger()
                      + 0.8*sum(c.N[i]*c.N[i+1] for i in range(4)))
    H, charge = _dense(c, c.hamiltonian), np.diag(_dense(c, sum(c.N))).real
    A, B = _dense(c, c.C[0]), _dense(c, c.Cdag[2])
    keep = np.flatnonzero(np.abs(charge - 1) < 1e-9)
    e, U = np.linalg.eigh(H[np.ix_(keep, keep)])
    g = np.zeros(len(H), dtype=complex)
    g[keep] = U[:, 0]
    c.set_conserved_sector(Nf=1)
    exact = [np.vdot(g, A @ sla.expm(0.2j*k*(H - e[0]*np.eye(len(H)))) @ B @ g)
             for k in range(6)]
    for mode in ("ED", "DMRG"):
        y = timedependent.evolution_DC(c, name=(c.C[0], c.Cdag[2]), nt=6,
                                       dt=0.2, mode=mode)[1]
        assert y == pytest.approx(np.array(exact), abs=1e-6)


def test_metts_at_infinite_temperature():
    c = spinchain.Spin_Chain([2]*3, itensor_version="python")
    c.set_hamiltonian(c.Sx[0]*c.Sx[1] + c.Sz[1]*c.Sz[2] + 0.5*c.Sz[0])
    H = _dense(c, c.hamiltonian)
    mean, err = c.metts_vev(c.hamiltonian*c.hamiltonian, np.inf, nsamples=200,
                            nwarmup=2, seed=1)
    assert abs(mean - np.trace(H @ H)/8) < 5*err


def test_open_fermions_without_a_hamiltonian_of_the_chain():
    """The loss of electrons at a rate g: <N>(t) = e^{-g t}, and in the empty
    steady state <c(t) c^dag> = e^{-i e t - g t/2}"""
    c, g, e = fermionchain.Fermionic_Chain(2), 0.5, 0.3
    lc = Lindblad_Chain(c, [np.sqrt(g)*c.C[0], c.C[1]], H=e*c.N[0])
    ts, y = lc.evolve_and_measure(c.N[0], rho0=c.N[0], nt=4, dt=0.5, mode="ED")
    assert y == pytest.approx(np.exp(-g*ts), abs=1e-10)
    ts, y = lc.two_time_correlator((c.C[0], c.Cdag[0]), nt=4, dt=0.5, mode="ED")
    assert y == pytest.approx(np.exp(-1j*e*ts - g*ts/2), abs=1e-10)


def _hatano_nelson_spins(n, version):
    c = spinchain.Spin_Chain([2]*n, itensor_version=version)
    sp = [c.Sx[i] + 1j*c.Sy[i] for i in range(n)]
    sm = [c.Sx[i] - 1j*c.Sy[i] for i in range(n)]
    c.set_hamiltonian(sum(0.8*sp[i]*sm[i+1] + 0.3*sm[i]*sp[i+1]
                          + 0.4*c.Sz[i]*c.Sz[i+1] for i in range(n-1))
                      + 0.3j*c.Sz[1] + 0.5*c.Sz[3])
    return c


def _projected(c, H, v, tau):
    """The normalized e^{-tau H} v, in the block of Sz that v lives in"""
    q = np.diag(_dense(c, sum(c.Sz))).real
    b = np.flatnonzero(np.isclose(q, q[np.argmax(np.abs(v))]))
    h = H[np.ix_(b, b)]
    x = np.zeros(len(v), dtype=complex)
    x[b] = sla.expm(-tau*(h - np.min(np.linalg.eigvals(h).real)*np.eye(len(b)))
                ) @ v[b]
    return x/np.linalg.norm(x)


@pytest.mark.parametrize("version", BACKENDS)
def test_imaginary_time_of_a_non_hermitian_hamiltonian(version):
    c = _hatano_nelson_spins(5, version)
    H, ops = _dense(c, c.hamiltonian), [c.Sz[0], c.Sx[1]*c.Sx[2]]
    h = c.hamiltonian
    c.set_hamiltonian(sum((-1)**i*c.Sz[i] for i in range(5)))
    e, V = np.linalg.eigh(_dense(c, c.hamiltonian))
    neel, wf = np.where(np.abs(V[:, 0]) > 0.5, V[:, 0], 0), c.get_gs()
    c.set_hamiltonian(h)
    taus, y = c.evolve_imaginary_time_and_measure(ops, wf, 2., nsteps=2)
    for k in (len(taus)//2, -1):
        x = _projected(c, H, neel, taus[k])
        assert y[k] == pytest.approx([np.vdot(x, _dense(c, o) @ x)
                                      for o in ops], abs=1e-6)


def test_long_imaginary_time_from_another_sector_on_ed():
    """One flipped spin never reaches the lowest level, of another Sz"""
    from dmrgpy.edtk.edchain import State
    c = _hatano_nelson_spins(5, "python")
    H = _dense(c, c.hamiltonian)
    q = np.diag(_dense(c, sum(c.Sz))).real
    v = np.where(np.isclose(q, 1.5), np.arange(1., 33.), 0.)
    ops = [c.Sz[0], c.Sx[1]*c.Sx[2]]
    y = c.evolve_imaginary_time_and_measure(
        ops, State(v, c.get_ED_obj()), 40., mode="ED")[1][-1]
    x = _projected(c, H, v, 40.)
    assert y == pytest.approx([np.vdot(x, _dense(c, o) @ x) for o in ops],
                              abs=1e-8)


@pytest.mark.parametrize("version", BACKENDS)
def test_steady_state_of_electrons_in_a_sector(version):
    """Jumps that move the electrons without changing Nf and Sz: every sector
    has its own steady state, the zero mode of L on the matrices of the
    sector"""
    c = fermionchain.Spinful_Fermionic_Chain_Native(2, itensor_version=version)
    hop = np.exp(0.3j)*c.Cdagup[0]*c.Cup[1] + 0.8*c.Cdagdn[0]*c.Cdn[1]
    h = hop + hop.get_dagger() + 1.5*c.Nup[1]*c.Ndn[1] + 0.4*c.Nup[0]
    c.set_hamiltonian(h)
    jumps = [0.9*c.Cdagup[1]*c.Cup[0], 0.7*c.Cdagdn[0]*c.Cdn[1]]
    ops = [c.Nup[0], c.Ndn[0], c.Cdagup[0]*c.Cup[1]]
    b = np.flatnonzero(np.isclose(np.diag(_dense(c, sum(c.Nup))).real, 1)
                       & np.isclose(np.diag(_dense(c, sum(c.Ndn))).real, 1))
    H, Js, Os = (
        [_dense(c, x)[np.ix_(b, b)] for x in xs] for xs in ([h], jumps, ops))
    lam, V = np.linalg.eig(_generator(H[0], Js))
    rho = V[:, np.argmin(np.abs(lam))].reshape(len(b), len(b))
    rho = rho/np.trace(rho)
    c.maxm = 16
    c.set_conserved_sector(Nf=2, Sz=0)
    lc = Lindblad_Chain(c, jumps)
    gap = -np.sort(lam.real)[-2]
    assert -lc.get_spectrum()[0][1].real == pytest.approx(gap, abs=1e-3)
    for O, dense in zip(ops, Os):
        assert lc.steady_state_vev(O) == pytest.approx(
            np.trace(dense @ rho), abs=1e-4)
    obs = lc.get_spectrum(mode="ED")[2]    # the flip leaves the sector
    assert obs(ops[0] + c.Cdagup[0]*c.Cdn[0], 0) == pytest.approx(
        np.trace(Os[0] @ rho), abs=1e-9)


@pytest.mark.parametrize("mode, version", [("ED", "python"), ("DMRG", "python"),
    pytest.param("DMRG", 3, marks=BACKENDS[1].marks)])
def test_quench_of_a_thermal_state_with_losses(mode, version):
    """rho(t) = K rho(0) K^dagger/Tr, K = e^{-iht} of a non-Hermitian h, from
    the thermal state of interacting fermions with a flux"""
    c, T = fermionchain.Fermionic_Chain(4, itensor_version=version), 0.7
    hop = sum(np.exp(0.4j)*c.Cdag[i]*c.C[i+1] for i in range(3))
    H = hop + hop.get_dagger() + 0.8*c.N[1]*c.N[2] + 0.3*c.N[0]
    c.set_hamiltonian(H)
    h = H + 0.5*c.Cdag[0]*c.C[1] - 0.6j*c.N[2]
    A, O = c.Cdag[1], c.Cdag[0]*c.C[2] + c.N[0]
    dense = {k: _dense(c, x) for k, x in dict(H=H, h=h, A=A, O=O).items()}
    rho = sla.expm(-dense["H"]/T)
    rho = rho/np.trace(rho)
    for start in (None, A):
        r = rho if start is None else dense["A"] @ rho @ dense["A"].conj().T
        ref = []
        for t in 0.3*np.arange(4):
            K = sla.expm(-1j*t*dense["h"])
            x = K @ r @ K.conj().T
            ref.append(np.trace(dense["O"] @ x)*np.trace(r)/np.trace(x))
        kw = dict(mode=mode, nt=4, dt=0.3, h=h, T=T)
        y = (timedependent.evolve_and_measure(c, operator=O, **kw)
             if start is None else
             timedependent.evolution_ABA(c, A=A, B=O, **kw))[1]
        assert y == pytest.approx(np.array(ref), abs=1e-5)


@pytest.mark.parametrize("sector", [None, 2])
@pytest.mark.parametrize("mode, version", [("ED", "python"), ("DMRG", "python"),
    pytest.param("DMRG", 3, marks=BACKENDS[1].marks)])
def test_correlator_in_time_of_a_thermal_state(mode, version, sector):
    """Tr[rho A e^{iHt} B e^{-iHt}] of interacting fermions with a flux, also
    for the hole that leaves the canonical ensemble of a sector"""
    c, T = fermionchain.Fermionic_Chain(4, itensor_version=version), 0.7
    hop = sum(np.exp(0.4j)*c.Cdag[i]*c.C[i+1] for i in range(3))
    c.set_hamiltonian(hop + hop.get_dagger() + 0.8*c.N[1]*c.N[2] + 0.3*c.N[0])
    H, A, B = (_dense(c, x) for x in (c.hamiltonian, c.Cdag[0], c.C[2]))
    rho = sla.expm(-H/T)
    if sector is not None:
        n = np.diag(_dense(c, sum(c.N))).real
        rho = rho*np.isclose(n, sector)
        c.set_conserved_sector(Nf=sector)
    rho = rho/np.trace(rho)
    ts, y = timedependent.evolution_DC(c, mode=mode, name=(c.Cdag[0], c.C[2]),
                                       nt=4, dt=0.4, T=T)
    ref = [np.trace(rho @ A @ sla.expm(1j*t*H) @ B @ sla.expm(-1j*t*H))
           for t in ts]
    assert y == pytest.approx(np.array(ref), abs=1e-5)


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("sector", [None, {"Nf": 2}])
def test_thermal_averages_of_a_non_hermitian_hamiltonian(version, sector):
    """Tr[e^{-H/T} O]/Tr e^{-H/T} of a non-reciprocal chain with a loss, from
    the dense exponential, for one operator, its square and the matrix
    <c_i^dag c_j>, which is not Hermitian"""
    n, T = 4, 0.5
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    c.set_hamiltonian(sum(
        1.3*np.exp(0.3j)*c.Cdag[i]*c.C[i+1] + 0.7*np.exp(-0.3j)*c.Cdag[i+1]*c.C[i]
        + 0.6*c.N[i]*c.N[i+1] for i in range(n - 1)) + 0.3j*c.N[1] + 5.0)
    rho = sla.expm(-(_dense(c, c.hamiltonian) - 5.0*np.eye(2**n))/T)
    if sector:
        inside = np.isclose(np.diag(_dense(c, sum(c.N))), sector["Nf"])
        rho = rho*np.outer(inside, inside)
    rho /= np.trace(rho)
    C = [_dense(c, x) for x in c.C]
    exact = [[np.trace(rho @ a.conj().T @ b) for b in C] for a in C]
    O = c.N[0] + c.Cdag[0]*c.C[2]
    dense = _dense(c, O)
    if sector:
        c.set_conserved_sector(**sector)
    assert c.vev(O, T=T) == pytest.approx(np.trace(rho @ dense), abs=1e-5)
    assert c.vev(O, T=T, npow=2) == pytest.approx(
        np.trace(rho @ dense @ dense), abs=1e-5)
    assert c.get_correlation_matrix(T=T, mode="DMRG") == pytest.approx(
        np.array(exact), abs=1e-5)


@pytest.mark.parametrize("version", BACKENDS)
def test_metts_basis_that_the_sites_do_not_have(version):
    c = fermionchain.Fermionic_Chain(3, itensor_version=version)
    c.set_hamiltonian(sum(c.Cdag[i]*c.C[i+1] + c.Cdag[i+1]*c.C[i]
                          for i in range(2)))
    with pytest.raises(ValueError):
        c.metts_vev(c.N[0], T=1.0, nsamples=2, basis_ops=("Sz", "Sx"))


@pytest.mark.parametrize("version", BACKENDS)
def test_steady_state_of_a_sector_with_another_conserved_charge(version):
    """The electrons of a sector of Nf keep Sz too, one steady state for each
    value. The one returned depends on the start, which has to be said, on
    DMRG as on ED, and not when Sz is fixed as well."""
    c = fermionchain.Spinful_Fermionic_Chain_Native(2, itensor_version=version)
    h = c.Cdagup[0]*c.Cup[1] + c.Cdagdn[0]*c.Cdn[1]
    c.set_hamiltonian(h + h.get_dagger()
                      + 1.3*sum(c.Nup[i]*c.Ndn[i] for i in range(2)))
    lc = Lindblad_Chain(c, [0.8*x for x in c.Nup + c.Ndn]
                        + [0.7*c.Cdagup[0]*c.Cup[1] + 0.5*c.Cdagdn[0]*c.Cdn[1]])
    for sector, several in (({"Nf": 2}, True), ({"Nf": 2, "Sz": 0}, False)):
        c.set_conserved_sector(**sector)
        for mode in ("ED", "DMRG"):
            with warnings.catch_warnings(record=True) as log:
                warnings.simplefilter("always")
                lc.get_spectrum(nk=12, mode=mode)
            assert any(w.category is RuntimeWarning for w in log) == several


@pytest.mark.parametrize("version", BACKENDS)
def test_thermal_average_of_a_strongly_non_reciprocal_chain(version):
    """The left and the right state are nearly orthogonal, with an overlap of
    4e-3, which amplifies what the cutoff leaves out of them"""
    n, T = 4, 0.5
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    c.set_hamiltonian(sum(
        8*np.exp(0.3j)*c.Cdag[i]*c.C[i+1] + 0.4*c.Cdag[i+1]*c.C[i]
        + 0.6*c.N[i]*c.N[i+1] for i in range(n - 1)) + 0.3j*c.N[1])
    rho = sla.expm(-_dense(c, c.hamiltonian)/T)
    O = c.N[1] + c.Cdag[1]*c.C[0]
    exact = np.trace(rho @ _dense(c, O))/np.trace(rho)
    assert c.vev(O, T=T) == pytest.approx(exact, abs=1e-3)


def test_correlator_of_a_steady_state_that_was_not_reached():
    """A spectrum too short for a slow relaxation: every call on it says so"""
    c, jumps = _spins("python")
    lc = Lindblad_Chain(c, [0.1*J for J in jumps])
    with pytest.warns(SteadyStateWarning):
        lc.get_spectrum(nk=6, dt=1.0)
    for _ in range(2):
        with pytest.warns(SteadyStateWarning):
            info = lc.two_time_correlator((c.Sz[0], c.Sz[0]), nt=2,
                                          info=True)[2]
        assert not info["converged"]


def test_thermal_average_in_a_sector_warns_when_maxm_is_too_small():
    """The estimate of the truncation is as large as the error, about 1e-2
    here; the empty states that the projection leaves hid it"""
    from dmrgpy.thermalmps import ThermalTruncationWarning
    n = 8
    c = fermionchain.Fermionic_Chain(n, itensor_version="python")
    hop = sum(c.Cdag[i]*c.C[i+1] for i in range(n - 1))
    c.set_hamiltonian(hop + hop.get_dagger())
    c.set_conserved_sector(Nf=4)
    c.maxm = 10
    with pytest.warns(ThermalTruncationWarning):
        c.vev(c.N[0], T=0.5)


@pytest.mark.parametrize("mode", ["ED", "DMRG"])
def test_thermal_average_of_an_operator_that_leaves_the_sector(mode):
    c = fermionchain.Fermionic_Chain(3, itensor_version="python")
    c.set_hamiltonian(sum(c.Cdag[i]*c.C[i+1] + c.Cdag[i+1]*c.C[i]
                          for i in range(2)))
    c.set_conserved_sector(Nf=1)
    with pytest.raises(ValueError):
        c.vev(c.N[0] + c.C[1], T=0.5, mode=mode)


@pytest.mark.parametrize("mode", ["ED", "DMRG"])
def test_open_evolution_from_no_thermal_state(mode):
    """e^{-H/T} of a non-Hermitian H is not a density matrix; ED took the
    Hermitian part of H"""
    c = spinchain.Spin_Chain([2]*3, itensor_version="python")
    c.set_hamiltonian(sum(c.Sz[i]*c.Sz[i+1] for i in range(2)) + 0.3j*c.Sz[0])
    lc = Lindblad_Chain(c, [c.Sz[1]], H=c.Sx[0])
    with pytest.raises(NotImplementedError):
        lc.evolve_and_measure(c.Sz[0], nt=2, dt=0.1, T=0.5, mode=mode)


@pytest.mark.parametrize("version", BACKENDS)
def test_operators_of_tompo_read_as_the_sums_they_come_from(version):
    c = fermionchain.Fermionic_Chain(4, itensor_version=version)
    hop = sum(np.exp(0.3j)*c.Cdag[i]*c.C[i+1] for i in range(3))
    c.set_hamiltonian(hop + hop.get_dagger() + 0.5*c.N[0]*c.N[1])
    O, A = c.Cdag[0]*c.C[1], 1.0 + 0.2*c.N[0]
    jumps = [0.5*c.C[0], 0.4*c.Cdag[3]]

    def values(f, mode):
        lc = Lindblad_Chain(c, [f(J) for J in jumps])
        return [c.vev(f(O), T=0.6, mode=mode),
                c.gs_energy_generalized(f(A), mode=mode),
                lc.evolve_and_measure(f(O), nt=3, dt=0.2, T=0.5,
                                      mode=mode)[1][-1],
                lc.two_time_correlator((f(c.Cdag[0]), f(c.C[1])), nt=3, dt=0.2,
                                       T=0.5, mode=mode)[1][-1]]
    assert np.array(values(c.toMPO, "DMRG")) == pytest.approx(
        np.array(values(lambda x: x, "ED")), abs=1e-5)
