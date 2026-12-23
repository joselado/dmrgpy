"""Hunt 13 of 2026-12-23: a Hamiltonian given as an MPO in the readers that
build operators from its terms, the levels of a sector in which H is a
constant, and the faster ED routes, each against an exact reference
(docs/audit_2026_12_23_hole_hunt.md)."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain, timedependent
from dmrgpy.edtk import timedependent as edtd

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="ITensor v3 is not compiled"))]


def _spins(n, itensor_version="python", dm=0.4):
    """A complex H whose ground state is not degenerate."""
    sc = spinchain.Spin_Chain(["1/2"]*n, itensor_version=itensor_version)
    h = 0.3*sc.Sz[0] + 0.2*sc.Sx[1]
    for i in range(n-1):
        h = h + sc.SS(i, i+1)
        h = h + dm*(sc.Sx[i]*sc.Sy[i+1] - sc.Sy[i]*sc.Sx[i+1])
    return sc, h


def _eig(sc, h):
    """energies, states and the function that gives a matrix"""
    c = sc.copy()
    c.set_hamiltonian(h)
    mat = lambda o: np.asarray(c.get_ED_obj().MO2matrix(o).todense())
    e, u = np.linalg.eigh(mat(h))
    return e, u, mat


@pytest.mark.parametrize("itensor_version", BACKENDS)
@pytest.mark.parametrize("method", ["TDVP", "MPO"])
def test_evolution_with_the_hamiltonian_as_an_mpo(itensor_version, method):
    n, nt, dt = 4, 6, 0.05
    sc, h = _spins(n, itensor_version)
    e, u, mat = _eig(sc, h)
    sc.maxm, sc.nsweeps = 16, 10
    sc.set_hamiltonian(sc.toMPO(h))
    sc.tevol_method = method
    psi0 = sc.get_gs()
    # the state after a kick: H evolves it, with the sign of the time
    wf = sc.applyoperator(sc.Sx[0] + 1j*sc.Sy[2], psi0)
    _, x = timedependent.evolve_and_measure(sc, operator=sc.Sy[1], wf=wf,
                                            nt=nt, dt=dt)
    v = u.conj().T@mat(sc.Sx[0] + 1j*sc.Sy[2])@u[:, 0]
    O = u.conj().T@mat(sc.Sy[1])@u
    ref = [np.vdot(w, O@w) for w in (np.exp(-1j*e*k*dt)*v for k in range(nt))]
    tol = 1e-6 if method == "TDVP" else 1e-4  # the Taylor step has an error
    assert np.max(np.abs(np.array(x) - np.array(ref))) < tol


@pytest.mark.parametrize("itensor_version", BACKENDS)
def test_fluctuation_with_the_hamiltonian_as_an_mpo(itensor_version):
    """<(H-<H>)^2> of a state that is not an eigenstate."""
    sc, h = _spins(5, itensor_version)
    e, u, mat = _eig(sc, h)
    sc.maxm, sc.nsweeps = 16, 10
    sc.set_hamiltonian(sc.toMPO(h) if itensor_version == 3 else h)
    from dmrgpy.vev import energy_variance
    wf = sc.applyoperator(sc.Sx[0], sc.get_gs())
    v = mat(sc.Sx[0])@u[:, 0]
    v = v/np.linalg.norm(v)
    H = mat(h)
    ref = np.vdot(v, H@(H@v)).real - np.vdot(v, H@v).real**2
    assert abs(energy_variance(sc, sc.hamiltonian, wf=wf) - ref) < 1e-6
    # and another H, given as an MPO
    k = sc.toMPO(h + 0.7*sc.Sx[3])
    K = mat(h + 0.7*sc.Sx[3])
    ref = np.vdot(v, K@(K@v)).real - np.vdot(v, K@v).real**2
    assert abs(energy_variance(sc, k, wf=wf) - ref) < 1e-6


@pytest.mark.parametrize("itensor_version", BACKENDS)
@pytest.mark.parametrize("submode, kw", [("TD", dict(dt=0.05)), ("CVM", {}),
                                         ("CVM_explicit", {})])
def test_spectrum_with_the_hamiltonian_as_an_mpo(itensor_version, submode, kw):
    sc, h = _spins(4, itensor_version)
    e, u, mat = _eig(sc, h)
    sc.maxm, sc.nsweeps = 16, 10
    sc.set_hamiltonian(sc.toMPO(h))
    es, delta = np.array([0.5, 1.2, 2.0]), 0.3
    _, y = sc.get_dynamical_correlator(name=(sc.Sx[0], sc.Sx[0]), es=es,
                                       delta=delta, submode=submode, **kw)
    m = np.abs(u.conj().T@mat(sc.Sx[0])@u[:, 0])**2
    ref = delta/np.pi/((es[:, None] - (e - e[0]))**2 + delta**2)@m
    tol = 2e-2 if submode == "TD" else 1e-4
    assert np.max(np.abs(np.real(y) - ref)) < tol*np.max(ref)


@pytest.mark.skipif(not cppext.available(3), reason="ITensor v3 is not compiled")
def test_time_step_with_the_hamiltonian_as_an_mpo():
    """Couplings of 40: the default step of 0.1 folds the lines above 31,
    and the rule that shortens it did not read an MPO."""
    es, out = np.linspace(20, 100, 41), []
    for mpo in (False, True):
        sc = spinchain.Spin_Chain(["1/2"]*4, itensor_version=3)
        h = sum(40.*sc.SS(i, i+1) for i in range(3))
        sc.set_hamiltonian(sc.toMPO(h) if mpo else h)
        out.append(np.real(sc.get_dynamical_correlator(
            name=(sc.Sz[0], sc.Sz[0]), es=es, delta=2., submode="TD")[1]))
    assert np.max(out[0]) > 1e-4
    assert np.max(np.abs(out[0] - out[1])) < 2e-2*np.max(out[0])


@pytest.mark.parametrize("itensor_version", BACKENDS)
def test_levels_of_a_sector_with_one_energy_are_orthogonal(itensor_version):
    """One electron on orbitals of one level and no hopping: H is a constant
    in the sector, and the states have to span it all the same."""
    n = 4
    fc = fermionchain.Fermionic_Chain(n, itensor_version=itensor_version)
    h = 0
    for i in range(n): h = h + 0.7*fc.N[i]
    for i in range(n-1): h = h + 1.1*fc.N[i]*fc.N[i+1]
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps = 10, 10
    fc.set_conserved_sector(Nf=1)
    es, ws = fc.get_excited_states(n=n, purify=False)
    assert np.max(np.abs(np.array(es) - 0.7)) < 1e-8
    g = np.array([[a.dot(b) for b in ws] for a in ws])
    assert np.max(np.abs(g - np.eye(n))) < 1e-3


def test_ed_evolution_against_the_eigenvectors():
    """Blocks of steps, over a time long against 1/bandwidth, with two
    states that differ (A and C) and an observable that sees the sign of the
    time."""
    n, nt, dt = 6, 150, 0.3
    sc, h = _spins(n)
    e, u, mat = _eig(sc, h)
    sc.set_hamiltonian(h)
    ed = sc.get_ED_obj()
    psi = ed.get_gs_array()
    A, B, C = sc.Sx[0], sc.Sy[2], sc.Sx[0] + 1j*sc.Sz[4]
    ts, x = edtd.evolution_ABC(ed, h, A=A, B=B, C=C, nt=nt, dt=dt)
    a, c = (u.conj().T@mat(o)@psi for o in (A, C))
    O = u.conj().T@mat(B)@u
    ref = np.array([np.vdot(np.exp(-1j*e*t)*c, O@(np.exp(-1j*e*t)*a))
                    for t in dt*np.arange(nt)])
    assert np.allclose(ts, dt*np.arange(nt))
    assert np.max(np.abs(ref.imag)) > 1e-3 and np.max(np.abs(ref)) > 1e-2
    assert np.max(np.abs(x - ref)) < 1e-10


def test_ed_four_point_tensor_is_that_of_wick():
    n = 5
    rng = np.random.RandomState(3)
    m = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
    m = m + m.conj().T
    fc = fermionchain.Fermionic_Chain(n, itensor_version="python")
    h = 0
    for i in range(n):
        for j in range(n): h = h + m[i, j]*fc.Cdag[i]*fc.C[j]
    fc.set_hamiltonian(h)
    T = fc.get_gs(mode="ED").get_four_correlation_tensor()
    e, u = np.linalg.eigh(m)
    P = np.conj(u[:, e < 0])@u[:, e < 0].T  # <c+_i c_j>
    Q = np.eye(n) - P.T  # <c_j c+_k>
    ref = np.einsum("ij,kl->ijkl", P, P) + np.einsum("il,jk->ijkl", P, Q)
    assert np.max(np.abs(T - ref)) < 1e-10


@pytest.mark.parametrize("t", [0.7, 300.0])
def test_ed_exponential_against_the_eigenvectors(t):
    """A short time takes the product with the vector, a long one the dense
    exponential."""
    sc, h = _spins(6)
    e, u, mat = _eig(sc, h)
    sc.set_hamiltonian(h)
    wf = sc.applyoperator(sc.Sx[0], sc.get_gs(mode="ED"))
    x = sc.exponential(1j*t*h, wf, mode="ED").v
    ref = u@(np.exp(1j*t*e)*(u.conj().T@wf.v))
    assert np.max(np.abs(x - ref)) < 1e-9


@pytest.mark.parametrize("itensor_version", BACKENDS)
def test_levels_of_a_sector_with_fields_only(itensor_version):
    """One spin up in different fields: every state is a block of its own,
    and a solve could stay in one that was already found."""
    n = 5
    for seed in range(4):
        x = np.random.default_rng(seed).uniform(0.5, 1.5, size=n)
        sc = spinchain.Spin_Chain(["1/2"]*n, itensor_version=itensor_version)
        sc.set_hamiltonian(sum(float(x[i])*sc.Sz[i] for i in range(n)))
        sc.maxm, sc.nsweeps = 10, 10
        sc.set_conserved_sector(Sz=2 - n)
        with warnings.catch_warnings():
            # the ground state can start in a wrong block, is solved again
            # and says so
            warnings.simplefilter("ignore")
            es, _ = sc.get_excited_states(n=n, purify=False)
        exact = np.sort(x - np.sum(x)/2)
        assert np.sort(np.real(es)) == pytest.approx(exact, abs=1e-6)
