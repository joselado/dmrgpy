"""Sums of close MPOs, TEBD gates, non-Hermitian real time, the stop of the
variational correction vector and the one-sweep correlation matrix, on
itensor_version=3 and "python", against dense matrices, ED and free fermions."""
import numpy as np
import pytest
import scipy.linalg as sla

from dmrgpy import cppext, fermionchain, infinitechain, spinchain, timedependent

needs_v3 = pytest.mark.skipif(not cppext.available(3),
                              reason="needs the itensor_version=3 extension")
BACKENDS = ["python", pytest.param(3, marks=needs_v3, id="v3")]

SX = np.array([[0, .5], [.5, 0]])
SY = np.array([[0, -.5j], [.5j, 0]])
SZ = np.diag([.5, -.5])


def _op(o, i, n):
    return np.kron(np.kron(np.eye(2**i), o), np.eye(2**(n-1-i)))


def _heisenberg(sc, n):
    return sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
               for i in range(n-1))


def _loss(sc, n, k):
    """Loss of rate k on the up spins of the odd sites."""
    return sum(-1j*k*(sc.Sz[i] + 0.5) for i in range(1, n, 2))


def _dense(n, k=0.0):
    """H of the two functions above and the Neel state, down on even sites."""
    h = sum(_op(o, i, n) @ _op(o, i+1, n)
            for i in range(n-1) for o in (SX, SY, SZ))
    for i in range(1, n, 2):
        h = h - 1j*k*(_op(SZ, i, n) + 0.5*np.eye(2**n))
    v = np.zeros(2**n, complex)
    v[int("10"*(n//2), 2)] = 1.0
    return h, v


def _exact(n, k, nt, dt, site):
    """<O>(t) of the normalized state e^{-iHt}|Neel>."""
    h, v = _dense(n, k)
    U, O, out = sla.expm(-1j*dt*h), _op(SZ, site, n), []
    for _ in range(nt):
        out.append(np.vdot(v, O @ v).real)
        v = U @ v
        v = v/np.linalg.norm(v)
    return np.array(out)


def _neel(version, n, sector=None):
    sc = spinchain.Spin_Chain([2]*n, itensor_version=version)
    sc.maxm, sc.cutoff = 32, 1e-12
    sc.set_hamiltonian(sum((-1)**i*sc.Sz[i] for i in range(n)))
    if sector is not None:
        sc.set_conserved_sector(**sector)
    return sc, sc.get_gs()


def _evolve(sc, wf, h, method, nt, dt, site=2):
    sc.tevol_method = method
    return np.real(timedependent.evolve_and_measure(
        sc, operator=sc.Sz[site], nt=nt, dt=dt, h=h, wf=wf)[1])


@pytest.mark.parametrize("version", BACKENDS)
def test_difference_of_two_close_mpos(version):
    """[MPO(H + eps V) - MPO(H)]/eps is V."""
    n = 8
    sc = spinchain.Spin_Chain([2]*n, itensor_version=version)
    h = _heisenberg(sc, n) + 0.5*sum((-1)**i*sc.Sz[i] for i in range(n))
    sc.maxm, sc.nsweeps = 40, 10
    sc.set_hamiltonian(h)
    wf = sc.get_gs()
    mh = sc.toMPO(h)
    for eps, tol in ((1e-6, 1e-6), (1e-7, 1e-5)):
        for i in (0, 3, 7):
            d = sc.toMPO(h + eps*sc.Sz[i]) - mh
            assert complex(sc.aMb(wf, d, wf)).real/eps == pytest.approx(
                complex(sc.vev(sc.Sz[i])).real, abs=tol)


@pytest.mark.parametrize("version", BACKENDS)
def test_tebd_does_not_see_a_constant_of_h(version):
    n, nt, dt = 6, 21, 0.1
    sc, wf = _neel(version, n)
    h = _heisenberg(sc, n)
    plain = _evolve(sc, wf, h, "TEBD", nt, dt)
    shifted = _evolve(sc, wf, h + 800.0, "TEBD", nt, dt)
    assert np.max(np.abs(shifted - plain)) < 1e-8
    # the Trotter error is 2e-4
    assert np.max(np.abs(shifted - _exact(n, 0.0, nt, dt, 2))) < 1e-3


@needs_v3
def test_tebd_gates_of_a_lossy_chain():
    """The v3 gates against the dense expm of "python", large complex trace."""
    n, nt, dt = 6, 11, 0.1
    out = []
    for version in ("python", 3):
        sc, wf = _neel(version, n)
        h = _heisenberg(sc, n) + _loss(sc, n, 5.0) + 800.0
        out.append(_evolve(sc, wf, h, "TEBD", nt, dt))
    assert np.max(np.abs(out[0] - out[1])) < 1e-5


@pytest.mark.parametrize("version", BACKENDS)
def test_strong_loss_in_real_time(version):
    """A loss of 10 J, where Lanczos local steps end unconverged."""
    n, nt, dt = 8, 13, 0.1
    sc, wf = _neel(version, n)
    h = _heisenberg(sc, n) + _loss(sc, n, 10.0)
    out = _evolve(sc, wf, h, "TDVP", nt, dt)
    # the TDVP error at this step is 1.3e-4
    assert np.max(np.abs(out - _exact(n, 10.0, nt, dt, 2))) < 1e-3


@pytest.mark.parametrize("version", BACKENDS)
def test_biorthogonal_evolution_with_loss(version):
    """The Arnoldi steps of v3 against the dense evolution, at a loss where
    the Lanczos ones still converge: the choice changes no number."""
    n, nt, dt, k = 6, 9, 0.1, 2.0
    sc, wf = _neel(version, n)
    h = _heisenberg(sc, n) + _loss(sc, n, k)
    sc.set_hamiltonian(h)
    out = sc.evolve_and_measure_biorthogonal(sc.Sz[2], wf, nt=nt, dt=dt)[1]
    H, v = _dense(n, k)
    O, ref = _op(SZ, 2, n), []
    for t in dt*np.arange(nt):
        r = sla.expm(-1j*t*H) @ v
        l = sla.expm(-1j*t*H.conj().T) @ v
        ref.append(np.vdot(l, O @ r)/np.vdot(l, r))
    assert np.max(np.abs(np.asarray(out) - np.array(ref))) < 1e-3


@pytest.mark.parametrize("version", BACKENDS)
def test_auto_integrator_in_a_sector(version):
    n, nt, dt = 6, 11, 0.1
    sc, wf = _neel(version, n, sector=dict(Sz=0))
    out = _evolve(sc, wf, _heisenberg(sc, n), "AUTO", nt, dt)
    assert np.max(np.abs(out - _exact(n, 0.0, nt, dt, 2))) < 1e-3


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("cell,maxiter,error", [(3, 20, NotImplementedError),
                                                (1, 1, ValueError)])
def test_idmrg_refuses_what_it_cannot_solve(version, cell, maxiter, error):
    ic = infinitechain.Infinite_Spin_Chain(["1/2"]*cell, itensor_version=version)
    ic.gs_method, ic.maxm, ic.maxiter = "idmrg", 4, maxiter
    ic.set_hamiltonian(sum(ic.SzC[i]*ic.SzC[i+1] for i in range(cell-1))
                       + ic.SzC[cell-1]*ic.SzR[0] + 0.5*ic.SxC[0])
    with pytest.raises(error):
        ic.gs_energy()


@pytest.mark.parametrize("version", BACKENDS)
def test_correction_vector_stops_at_the_exact_spectrum(version):
    n, es, eta = 8, np.array([0.4, 1.2, 2.0]), 0.2
    sc = spinchain.Spin_Chain([2]*n, itensor_version=version)
    sc.set_hamiltonian(_heisenberg(sc, n) + 0.3*sc.Sz[0])
    sc.maxm, sc.nsweeps = 40, 12
    sc.cvm_maxm, sc.cvm_nsweeps, sc.cvm_solver = 40, 6, "variational"
    kw = dict(name=(sc.Sz[3], sc.Sz[3]), es=es, delta=eta)
    y = np.real(sc.get_dynamical_correlator(mode="DMRG", submode="CVM", **kw)[1])
    ref = np.real(sc.get_dynamical_correlator(mode="ED", submode="INV", **kw)[1])
    assert np.max(np.abs(y - ref)) < 1e-6*np.max(np.abs(ref))


def test_correction_vector_stop_is_the_full_schedule(monkeypatch):
    """At a bond dimension that truncates, the early stop moves the weight by
    less than the truncation loss the route reports."""
    from dmrgpy.pyitensor import ddmrg
    n, es = 10, np.array([0.5, 1.5])
    sc = spinchain.Spin_Chain([2]*n, itensor_version="python")
    sc.set_hamiltonian(_heisenberg(sc, n))
    sc.maxm, sc.nsweeps = 32, 8
    sc.cvm_maxm, sc.cvm_nsweeps, sc.cvm_solver = 12, 6, "variational"
    kw = dict(name=(sc.Sz[5], sc.Sz[5]), es=es, delta=0.3, mode="DMRG",
              submode="CVM", info=True)
    _, y, rep = sc.get_dynamical_correlator(**kw)
    monkeypatch.setattr(ddmrg, "_settled", lambda sweeps: False)
    _, full, rep6 = sc.get_dynamical_correlator(**kw)
    assert max(len(w) for w in rep["W"]) < 6
    assert all(len(w) == 6 for w in rep6["W"])
    y, full = np.real(y), np.real(full)
    loss = np.maximum(rep6["truncation_loss"], 1e-5)
    assert np.all(np.abs(y - full) < loss*np.abs(full))


@needs_v3
@pytest.mark.parametrize("sector", [None, dict(Nf=5)])
def test_correlation_matrix_of_free_fermions(sector):
    n = 10
    m = np.zeros((n, n), complex)
    for i in range(n-1):
        m[i, i+1] = np.exp(0.7j)*(1.0 + 0.1*i)
        m[i+1, i] = np.conj(m[i, i+1])
    m[0, 0], m[4, 4] = 0.4, -0.3
    e, u = np.linalg.eigh(m)
    m = m - 0.5*(e[4] + e[5])*np.eye(n)   # five levels below zero
    ref = u[:, :5].conj() @ u[:, :5].T
    fc = fermionchain.Fermionic_Chain(n, itensor_version=3)
    fc.maxm, fc.nsweeps = 40, 14
    fc.set_hamiltonian(sum(m[i, j]*fc.Cdag[i]*fc.C[j]
                           for i in range(n) for j in range(n) if m[i, j] != 0))
    if sector:
        fc.set_conserved_sector(**sector)
    wf = fc.get_gs()
    out = fc._session.correlation_matrix_sweep(wf.cpp_handle)
    pairs = fc._session.correlation_matrix(wf.cpp_handle)
    assert np.max(np.abs(out - pairs)) < 1e-11
    assert np.max(np.abs(out - ref)) < 1e-5
