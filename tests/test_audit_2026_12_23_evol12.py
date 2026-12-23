"""Evolutions by two-site steps from a product state under terms that skip a
site, in imaginary time, in real time and biorthogonal, against dense
matrices and one-body propagators, and the norm of the MPO-Taylor steps."""
import warnings

import numpy as np
import pytest
import scipy.linalg as sla

from dmrgpy import cppext, fermionchain, spinchain, timedependent
from dmrgpy.mps import MPS

BACKENDS = [pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="v3 extension not compiled")), "python"]


def _dense(c, op):
    M = c.get_ED_obj().MO2matrix(op)
    return np.array(M.todense() if hasattr(M, "todense") else M)


def _product_mps(c, states):
    """The product state with the given basis state on every site"""
    arrays = []
    for s in states:
        A = np.zeros((1, 2, 1), dtype=complex)
        A[0, s, 0] = 1.
        arrays.append(A)
    return MPS(c, cpp_handle=c._session.mps_from_site_arrays(arrays)).copy()


def _hubbard(fc, L, U):
    h = sum(U*fc.Nup[i]*fc.Ndn[i] for i in range(L))
    for i in range(L-1):
        for c, cd in ((fc.Cup, fc.Cdagup), (fc.Cdn, fc.Cdagdn)):
            h = h + cd[i]*c[i+1] + cd[i+1]*c[i]
    return h


# -------------------------------------------------------- imaginary time

@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("start", [
    [1, 0, 0, 1, 1, 0],         # a Neel state
    [1, 1, 1, 1, 0, 0, 0, 0]])  # two full orbitals next to two empty ones
def test_imaginary_time_of_a_hubbard_chain_from_a_product_state(backend,
                                                                start):
    """On interleaved spinless sites every hopping skips a site"""
    L = len(start)//2
    fc = fermionchain.Spinful_Fermionic_Chain(L, itensor_version=backend)
    fc.maxm, fc.nsweeps = 32, 10
    h = _hubbard(fc, L, 2.)
    fc.set_hamiltonian(h)
    op = fc.Nup[L-1]
    taus, vals = fc.evolve_imaginary_time_and_measure(
        [h, op], _product_mps(fc, start), 10.)
    w, U = np.linalg.eigh(_dense(fc, h))
    O = _dense(fc, op)
    dens = [np.diag(_dense(fc, n)).real for n in fc.N]
    k0 = np.argmin(sum(np.abs(d-s) for d, s in zip(dens, start)))
    amp = U[k0].conj()
    # the lowest level that the start holds
    w = w - np.min(w[np.abs(amp) > 1e-8])
    E0 = np.linalg.eigvalsh(_dense(fc, h))[0] - np.min(w)
    W = np.max(w) - np.min(w)
    amp = np.where(np.abs(amp) > 1e-8, amp, 0.)
    for t, (e, v) in zip(taus, vals):
        a = amp*np.exp(-t*np.where(amp != 0., w, 0.))
        psi = U@a/np.linalg.norm(a)
        exact = np.sum(np.abs(a)**2*w)/np.sum(np.abs(a)**2) + E0
        assert abs(e - exact) < 5e-3*W
        assert abs(v - np.vdot(psi, O@psi)) < 1e-2


@pytest.mark.parametrize("backend", BACKENDS)
def test_imaginary_time_carries_an_electron_along_the_chain(backend):
    """One electron on the end orbital of six: the ground state needs five
    hoppings, more than the expansions of the first two steps reach (the
    lowest level on five orbitals is 0.07 higher)"""
    L = 6
    fc = fermionchain.Spinful_Fermionic_Chain(L, itensor_version=backend)
    fc.maxm = 8
    h = 1.5*sum(fc.N)
    for i in range(L-1):
        h = h - fc.Cdagup[i]*fc.Cup[i+1] - fc.Cdagup[i+1]*fc.Cup[i]
    fc.set_hamiltonian(h)
    wf = _product_mps(fc, [1] + [0]*(2*L-1))
    _, e = fc.evolve_imaginary_time_and_measure(h, wf, 30., shift=-0.4)
    assert e[0].real == pytest.approx(1.5, abs=1e-8)
    assert e[-1].real == pytest.approx(1.5-2.*np.cos(np.pi/(L+1)), abs=2e-3)


# ------------------------------------------------------------- real time

@pytest.mark.parametrize("backend", BACKENDS)
def test_real_time_carries_a_particle_along_the_chain(backend):
    """A particle on the end site of a chain with hopping i to i+2 only
    arrives at the other end as the one-body propagator says"""
    L, nt, dt = 7, 41, 0.1
    fc = fermionchain.Fermionic_Chain(2*L, itensor_version=backend)
    fc.maxm = 8
    h = sum(fc.Cdag[2*i]*fc.C[2*i+2] + fc.Cdag[2*i+2]*fc.C[2*i]
            for i in range(L-1))
    fc.set_hamiltonian(h)
    wf = _product_mps(fc, [1] + [0]*(2*L-1))
    ts, n = timedependent.evolve_and_measure(
        fc, operator=fc.N[2*L-2], wf=wf, nt=nt, dt=dt)
    w, U = np.linalg.eigh(np.eye(L, k=1) + np.eye(L, k=-1))
    exact = np.array([abs(np.sum(U[-1]*np.exp(-1j*w*t)*U[0]))**2
                      for t in ts])
    assert np.max(exact) > 0.1
    assert np.max(np.abs(np.array(n) - exact)) < 2e-2


@pytest.mark.parametrize("backend", BACKENDS)
def test_biorthogonal_evolution_with_long_range_couplings(backend):
    """<L|O|R>/<L|R> of a lossy chain with couplings between all spins, from
    a tilted product state"""
    n, nt, dt = 6, 21, 0.1
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=backend)
    h0 = sum((0.3+0.1*i)*sc.Sz[i] + (0.4-0.07*i)*sc.Sx[i] for i in range(n))
    h = 0.7j*sc.Sz[0] + 0.5*sc.Sx[0]
    for i in range(n):
        for j in range(i+1, n):
            h = h + (sc.Sx[i]*sc.Sx[j] + sc.Sy[i]*sc.Sy[j]
                     + sc.Sz[i]*sc.Sz[j])*(1./(j-i))
    sc.set_hamiltonian(h0)
    wf = sc.get_gs()
    sc.set_hamiltonian(h)
    _, vals = sc.evolve_and_measure_biorthogonal(sc.Sz[3], wf, nt=nt, dt=dt)
    H, O = _dense(sc, h), _dense(sc, sc.Sz[3])
    r = np.linalg.eigh(_dense(sc, h0))[1][:, 0].astype(complex)
    l = r.copy()
    UR, UL = sla.expm(-1j*dt*H), sla.expm(-1j*dt*H.conj().T)
    exact = []
    for _ in range(nt):
        exact.append(np.vdot(l, O@r)/np.vdot(l, r))
        r, l = UR@r, UL@l
    assert np.max(np.abs(vals - np.array(exact))) < 1e-3


# ------------------------------------------------------ MPO-Taylor steps

@pytest.mark.parametrize("route", ["state", "correlator"])
@pytest.mark.parametrize("backend", BACKENDS)
def test_taylor_steps_that_lose_the_norm_are_reported(backend, route):
    """The norm is conserved, so a step too long for the Taylor series
    warns, and a short one is silent and gives the exact values"""
    n, nt = 4, 20
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=backend)
    sc.maxm, sc.tevol_method = 20, "MPO"
    h0 = sum((-1)**i*sc.Sz[i] for i in range(n))
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
            for i in range(n-1))
    sc.set_hamiltonian(h0)
    wf = sc.get_gs()
    sc.set_hamiltonian(h)

    def run(dt):
        with warnings.catch_warnings(record=True) as seen:
            warnings.simplefilter("always")
            if route == "state":
                _, v = timedependent.evolve_and_measure(
                    sc, operator=sc.Sz[0], wf=wf, nt=nt, dt=dt)
            else:
                _, v = timedependent.evolution_dmrg_DC(
                    sc, name=(sc.Sz[0], sc.Sz[0]), nt=nt, dt=dt)
        return np.array(v), [x for x in seen
                             if "conserves" in str(x.message)]
    assert len(run(0.5)[1]) == 1
    v, seen = run(0.02)
    assert not seen
    w, U = np.linalg.eigh(_dense(sc, h))
    O = _dense(sc, sc.Sz[0])
    if route == "state":
        psi = np.linalg.eigh(_dense(sc, h0))[1][:, 0]
        psis = [U@(np.exp(-0.02j*k*w)*(U.conj().T@psi)) for k in range(nt)]
        exact = [np.vdot(p, O@p) for p in psis]
        assert np.max(np.abs(v - exact)) < 1e-3
    else:
        m = np.abs(U.conj().T@O@U[:, 0])**2
        exact = [np.sum(m*np.exp(-0.02j*k*(w-w[0]))) for k in range(nt)]
        # up to the sign convention of the time
        assert min(np.max(np.abs(v - exact)),
                   np.max(np.abs(v - np.conj(exact)))) < 1e-3
