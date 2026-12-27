"""Non-Hermitian Hamiltonians: spectra and quenches from a thermal state, a
pair that changes the charge in a conserved sector, the lowest generalized
level, and the truncation of an evolved density matrix, against dense
matrices and free fermions."""
import warnings

import numpy as np
import pytest
import scipy.linalg as sla

from dmrgpy import fermionchain, nhfilter, spinchain, timedependent
from dmrgpy.algebra import kpm
from dmrgpy.lindblad import EvolutionWarning, Lindblad_Chain

SOLVERS = [("ED", "python"), ("DMRG", "python"), ("DMRG", 3)]
ES, DELTA = np.array([-1.5, 0.2, 1.3]), 0.4


def fermions(n, version, seed=1):
    """Complex non-reciprocal hoppings, a repulsion and losses"""
    rng = np.random.RandomState(seed)
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h = 0
    for i in range(n - 1):
        h = h + (1 + 0.3*rng.randn())*np.exp(0.4j)*c.Cdag[i]*c.C[i+1]
        h = h + (0.8 + 0.3*rng.randn())*np.exp(-0.4j)*c.Cdag[i+1]*c.C[i]
        h = h + 0.7*c.N[i]*c.N[i+1]
    for i in range(n):
        h = h + (0.3*rng.randn() - 0.15j*rng.rand())*c.N[i]
    c.set_hamiltonian(h)
    c.maxm, c.nsweeps = 40, 12
    return c, h


def dense(c, *ops):
    ed = c.get_ED_obj()
    return [np.asarray(ed.MO2matrix(o).todense(), dtype=complex) for o in ops]


def thermal(H, T):
    e0 = np.min(np.linalg.eigvals(H).real)
    rho = sla.expm(-(H - e0*np.eye(len(H)))/T)
    return rho/np.trace(rho)


def resolvent(H, rho, a, b, zs):
    """Tr[rho a (z - [H,.])^-1 b]"""
    one = np.eye(len(H))
    L = np.kron(H, one) - np.kron(one, H.T)
    return np.array([(rho @ a).T.ravel() @ np.linalg.solve(
        z*np.eye(len(L)) - L, b.ravel()) for z in zs])


@pytest.mark.parametrize("mode,version", SOLVERS)
def test_thermal_spectra(mode, version):
    c, h = fermions(3, version)
    A, B, T = c.C[0], c.Cdag[2], 0.7
    H, a, b = dense(c, h, A, B)
    rho = thermal(H, T)
    ref = 0.5j/np.pi*(resolvent(H, rho, a, b, ES + 1j*DELTA)
                      - resolvent(H, rho, a, b, ES - 1j*DELTA))
    _, y = c.get_dynamical_correlator(name=(A, B), T=T, submode="CVM", es=ES,
                                      delta=DELTA, mode=mode)
    assert y == pytest.approx(ref, abs=2e-5)
    X = c.N[0] + 0.5*(c.Cdag[1]*c.C[2] + c.Cdag[2]*c.C[1])
    x, w = c.get_distribution(X=X, T=T, delta=0.05, mode=mode)
    assert np.trapezoid(w*x, x) == pytest.approx(
        np.trace(rho @ dense(c, X)[0]), abs=5e-3)


@pytest.mark.parametrize("mode,version", SOLVERS)
def test_thermal_green_function_of_free_fermions_with_loss(mode, version):
    """[(w + i delta - t)^-1]_ij at every temperature"""
    n, rng = 4, np.random.RandomState(2)
    t = np.diag(0.4*rng.randn(n) - 0.3j*rng.rand(n))
    t = t + np.diag(1 + 0.2j*rng.randn(n-1), 1) + np.diag(0.6*np.ones(n-1), -1)
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    c.set_hamiltonian(sum(complex(t[i, j])*c.Cdag[i]*c.C[j]
                          for i in range(n) for j in range(n) if t[i, j] != 0))
    c.maxm = 40
    _, G = c.get_gr(i=0, j=1, T=0.6, es=ES, delta=DELTA, mode=mode)
    ref = [np.linalg.inv((w + 1j*DELTA)*np.eye(n) - t)[0, 1] for w in ES]
    assert G == pytest.approx(np.array(ref), abs=2e-5)


@pytest.mark.parametrize("mode,version", SOLVERS)
def test_quench_from_the_thermal_state(mode, version):
    c, h = fermions(3, version)
    q = h + 0.5*(c.Cdag[0]*c.C[2] + c.Cdag[2]*c.C[0]) + 0.4*c.N[1]
    O, A, T, nt, dt = [c.N[0], c.Cdag[0]*c.C[1]], c.Cdag[1], 0.8, 6, 0.1
    H, Q, a, *o = dense(c, h, q, A, *O)
    U, rho = sla.expm(-1j*dt*Q), thermal(H, T)

    def path(r):
        out, size = [], np.trace(r)
        for _ in range(nt):
            out.append([np.trace(r @ x)/np.trace(r)*size for x in o])
            r = U @ r @ U.conj().T
        return np.array(out)
    _, y = timedependent.evolve_and_measure(c, operator=O, h=q, T=T, nt=nt,
                                            dt=dt, mode=mode)
    assert y == pytest.approx(path(rho), abs=2e-5)
    _, y = timedependent.evolution_ABA(c, A=A, B=O, h=q, T=T, nt=nt, dt=dt,
                                       mode=mode)
    assert y == pytest.approx(path(a @ rho @ a.conj().T), abs=2e-5)


@pytest.mark.parametrize("mode,version", SOLVERS)
def test_pair_that_changes_the_charge_in_a_sector(mode, version):
    c, h = fermions(4, version, seed=3)
    A, B, scale = c.C[0], c.Cdag[2], 14.0
    H, a, b = dense(c, h, A, B)
    idx = np.flatnonzero(np.isclose(np.diag(dense(c, sum(c.N))[0]).real, 2))
    e, R = np.linalg.eig(H[np.ix_(idx, idx)])
    k = np.argmin(e.real)
    r, l = np.zeros(len(H), complex), np.zeros(len(H), complex)
    r[idx], l[idx] = R[:, k], np.linalg.inv(R)[k].conj()
    ref = [kpm.get_spec_kpm_nh(H, e[k] + w + 1j*DELTA, b @ r,
                               a.conj().T @ l, scale, n=60) for w in ES]
    c.set_conserved_sector(Nf=2)
    _, y = c.get_dynamical_correlator(name=(A, B), submode="KPM", es=ES, n=60,
                                      delta=DELTA, E_max=scale, mode=mode)
    assert y == pytest.approx(np.array(ref), abs=2e-4)
    # the sum over the levels of Nf=3, with the conjugate of |R> as bra
    r = r/np.linalg.norm(r)

    def G(z):
        return r.conj() @ a @ np.linalg.solve(z*np.eye(len(H)) - H, b @ r)
    ref = [0.5j/np.pi*(G(e[k] + w + 1j*DELTA) - G(e[k] + w - 1j*DELTA))
           for w in ES]
    _, y = c.get_dynamical_correlator(name=(A, B), submode="EX", es=ES,
                                      delta=DELTA, mode=mode)
    assert y == pytest.approx(np.array(ref), abs=2e-4)


@pytest.mark.parametrize("mode,version", SOLVERS)
def test_loss_that_acts_only_in_the_sector_the_pair_reaches(mode, version):
    """A two-body loss is zero with one particle, where H is Hermitian, and
    the added particle feels it"""
    T, n = 0.7, 4
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h = sum(c.Cdag[i]*c.C[i+1] + c.Cdag[i+1]*c.C[i] for i in range(n-1))
    h = h + sum(0.3*i*c.N[i] for i in range(n))
    h = h + sum((0.5 - 0.8j)*c.N[i]*c.N[i+1] for i in range(n-1))
    c.set_hamiltonian(h)
    H, a, b = dense(c, h, c.C[1], c.Cdag[2])
    idx = np.flatnonzero(np.isclose(np.diag(dense(c, sum(c.N))[0]).real, 1))
    block = np.ix_(idx, idx)
    ground, rho = np.zeros_like(H), np.zeros_like(H)
    v = np.linalg.eigh(H[block])[1][:, 0]
    ground[block], rho[block] = np.outer(v, v.conj()), thermal(H[block], T)
    c.set_conserved_sector(Nf=1)
    for t, r in ((0.0, ground), (T, rho)):
        ref = (resolvent(H, r, a, b, ES + 1j*DELTA)
               - resolvent(H, r, b, a, -ES - 1j*DELTA))
        _, y = c.get_gr(i=1, j=2, es=ES, delta=DELTA, T=t, mode=mode)
        assert y == pytest.approx(ref, abs=1e-5)
    ref = 0.5j/np.pi*(resolvent(H, rho, a, b, ES + 1j*DELTA)
                      - resolvent(H, rho, a, b, ES - 1j*DELTA))
    _, y = c.get_dynamical_correlator(name=(c.C[1], c.Cdag[2]), submode="CVM",
                                      es=ES, delta=DELTA, T=T, mode=mode)
    assert y == pytest.approx(ref, abs=1e-5)
    ts, y = timedependent.evolution_DC(c, name=(c.C[1], c.Cdag[2]), T=T,
                                       nt=3, dt=0.1, mode=mode)
    ref = [np.trace(rho @ a @ sla.expm(1j*t*H) @ b @ sla.expm(-1j*t*H))
           for t in ts]
    assert y == pytest.approx(np.array(ref), abs=1e-4)
    if mode == "DMRG": # its real-time leg keeps the norm of B|phi>
        with pytest.raises(ValueError):
            c.metts_dynamical_correlator((c.C[1], c.Cdag[2]), T, nt=2,
                                         nsamples=2)


@pytest.mark.parametrize("version", ["python", 3])
def test_lowest_level_with_a_metric_that_does_not_commute(version):
    """The iteration over lambda rests at the second level, 4e-4 higher"""
    n, rng = 4, np.random.RandomState(4)
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h, a = 0, 1
    for i in range(n - 1):
        t1, t2 = rng.randn(2)
        h = h + t1*c.Cdag[i]*c.C[i+1] + t2*c.Cdag[i+1]*c.C[i]
        h = h + rng.randn()*c.N[i]*c.N[i+1]
    for i in range(n):
        h = h + (rng.randn() + 0.5j*rng.randn())*c.N[i]
    for i in range(n):
        a = a + 3*rng.rand()*c.N[i]
    c.set_hamiltonian(h)
    c.maxm, c.nsweeps = 30, 20
    levels = sla.eig(*dense(c, h, a), right=False)
    assert complex(c.gs_energy_generalized(a)).real == pytest.approx(
        np.min(levels.real), abs=1e-6)


@pytest.mark.parametrize("mode,version", SOLVERS)
def test_thermal_density_matrix_of_a_site(mode, version):
    c, h = fermions(3, version)
    c.set_hamiltonian(h + 0.4*(c.C[0]*c.C[1] + c.Cdag[1]*c.Cdag[0]))
    H, *ops = dense(c, c.hamiltonian, c.N[1], c.Cdag[0]*c.C[1])
    rho = thermal(H, 0.7)
    d = c.get_rdm(i=1, T=0.7, mode=mode)
    assert np.trace(d) == pytest.approx(1, abs=1e-8)
    assert d[1, 1] == pytest.approx(np.trace(rho @ ops[0]), abs=1e-6)
    sc = spinchain.Spin_Chain(["1/2"]*3, itensor_version=version)
    h = sum(sc.Sx[i]*sc.Sx[i+1] + (0.6 + 0.3j)*sc.Sz[i]*sc.Sz[i+1]
            for i in range(2)) + 0.4j*sc.Sy[0] + 0.5*sc.Sx[1]
    sc.set_hamiltonian(h)
    H, x, y = dense(sc, h, sc.Sx[1], sc.Sy[1])
    rho = thermal(H, 0.7)
    d = sc.get_rdm(i=1, T=0.7, mode=mode)
    assert d[1, 0] == pytest.approx(np.trace(rho @ (x + 1j*y)), abs=1e-6)
    assert d[0, 1] == pytest.approx(np.trace(rho @ (x - 1j*y)), abs=1e-6)


@pytest.mark.parametrize("version", ["python", 3])
def test_filter_that_misses_the_vacuum(version, monkeypatch):
    """The vacuum is the lowest level, at 0, and the filter runs on an H that
    lifts it by 5, as random starts with no weight on it do"""
    n = 5
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    t = np.diag(np.ones(n-1), 1) + np.diag(0.8*np.ones(n-1), -1) + 0j
    t += np.diag(-0.1j*np.arange(n))
    t -= np.eye(n)*(np.min(np.linalg.eigvals(t).real) - 0.05)
    h = sum(complex(t[i, j])*c.Cdag[i]*c.C[j]
            for i in range(n) for j in range(n) if t[i, j] != 0)
    lift = 5
    for i in range(n):
        lift = lift*(1 - c.N[i])
    run = nhfilter.ground_pair
    monkeypatch.setattr(nhfilter, "ground_pair",
                        lambda self, H, **kw: run(self, H + lift, **kw))
    c.set_hamiltonian(h)
    c.maxm, c.nh_gs_method = 30, "filter"
    assert complex(c.gs_energy()) == pytest.approx(0, abs=1e-5)
    assert c.vev(sum(c.N)).real == pytest.approx(0, abs=1e-4)


@pytest.mark.parametrize("version", ["python", 3])
def test_evolution_that_the_bond_dimension_cuts_warns(version):
    """Free fermions that lose particles at every site: the values are off,
    or the bond dimension is enough and nothing warns"""
    n = 4
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    c.set_hamiltonian(sum(c.Cdag[i]*c.C[i+1] + c.Cdag[i+1]*c.C[i]
                          for i in range(n-1)))
    rho0 = 1
    for i in range(n):
        rho0 = rho0*(c.N[i] if i % 2 else 1 - c.N[i])
    u = sla.expm(-0.3j*3*(np.eye(n, k=1) + np.eye(n, k=-1)))
    G = np.exp(-0.2*0.9)*np.sum(np.abs(u[:, 1::2])**2, axis=1)
    for maxm in (4, 16):
        c.maxm = maxm
        L = Lindblad_Chain(c, [np.sqrt(0.2)*x for x in c.C])
        with warnings.catch_warnings(record=True) as seen:
            warnings.simplefilter("always")
            _, y, log = L.evolve_and_measure(list(c.N), nt=4, dt=0.3,
                                             rho0=rho0, info=True)
        off = np.max(np.abs(np.asarray(y)[:, -1] - G))
        assert log["converged"] == (off < 1e-3) == (maxm == 16)
        assert log["converged"] or any(
            issubclass(w.category, EvolutionWarning) for w in seen)


@pytest.mark.parametrize("itensor_version", [3, "python"])
def test_a_metric_that_is_not_positive_is_refused(itensor_version):
    """A = Sz_0 + 1/2 has a kernel, and the levels found for it were often not
    the lowest ones"""
    from dmrgpy import spinchain
    sc = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version=itensor_version)
    h = sum(sc.Sx[i]*sc.Sx[i+1] + 0.6*sc.Sz[i]*sc.Sz[i+1] for i in range(3))
    sc.set_hamiltonian(h + 0.3j*sc.Sz[1] + 0.4*sum(sc.Sx))
    sc.maxm, sc.nsweeps = 20, 8
    with pytest.raises(RuntimeError):
        sc.gs_energy_generalized(sc.Sz[0] + 0.5)


@pytest.mark.parametrize("native", [False, True])
@pytest.mark.parametrize("mode", ["ED", "DMRG"])
def test_thermal_profiles_are_the_traces(mode, native):
    """get_density, its fluctuation and get_magnetization with T= dropped the
    imaginary part of Tr[rho O] of a non-Hermitian chain, that vev has"""
    model = fermionchain.Spinful_Fermionic_Chain_Native if native \
        else fermionchain.Spinful_Fermionic_Chain
    fc = model(2, itensor_version="python")
    h = 0
    for i in range(2):
        h = h + 2.*fc.Nup[i]*fc.Ndn[i] - (0.8 + 0.5j*i)*fc.Nup[i] \
            - 0.4*fc.Ndn[i] + 0.3*fc.Sx[i]
    h = h - fc.Cdagup[0]*fc.Cup[1] - 0.5*fc.Cdagup[1]*fc.Cup[0]
    h = h - fc.Cdagdn[0]*fc.Cdn[1] - 0.5*fc.Cdagdn[1]*fc.Cdn[0]
    fc.set_hamiltonian(h)
    ed = fc.get_ED_obj()
    mat = lambda o: np.asarray(ed.get_operator(o).todense())
    w, v = np.linalg.eig(mat(h))
    rho = v @ np.diag(np.exp(-(w - np.min(w.real))/0.7)) @ np.linalg.inv(v)
    tr = lambda o: np.trace(rho @ mat(o))/np.trace(rho)
    n = np.array([tr(N) for N in fc.Ntot])
    n2 = np.array([tr(N*N) for N in fc.Ntot])
    m = np.array([[tr(S[i]) for S in (fc.Sx, fc.Sy, fc.Sz)] for i in range(2)])
    assert np.max(np.abs(n.imag)) > 1e-2
    kw = dict(T=0.7, mode=mode)
    assert fc.get_density(**kw) == pytest.approx(n, abs=1e-5)
    assert fc.get_density_fluctuation(**kw) == pytest.approx(n2 - n**2, abs=1e-5)
    assert fc.get_magnetization(**kw) == pytest.approx(m, abs=1e-5)
