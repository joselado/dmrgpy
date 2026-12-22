"""Exponentials of an operator on a state, imaginary time of a start outside
the sector of the ground state, and the extrapolated KPM moments, against
dense matrices."""
import warnings

import numpy as np
import pytest
import scipy.linalg as sla

from dmrgpy import cppext, fermionchain, spinchain
from dmrgpy.mps import MPS

BACKENDS = [pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="v3 extension not compiled")), "python"]


def _heisenberg(sc, Js):
    return sum(J*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                  + sc.Sz[i]*sc.Sz[i+1]) for i, J in enumerate(Js))


def _dense(sc, op):
    M = sc.get_ED_obj().MO2matrix(op)
    return np.array(M.todense() if hasattr(M, "todense") else M)


# ------------------------------------------------ extrapolated KPM moments

@pytest.mark.parametrize("solver", ["ED", "DMRG"])
def test_extrapolated_kpm_keeps_the_weight(solver):
    """B = sum_i (-1)^i Sz_i has <B^2> > 1. The extrapolated correlator
    integrates to <B^2>, and C[sB,sB] = s^2 C[B,B]"""
    pytest.importorskip("statsmodels")
    n = 6
    es = np.linspace(-1.5, 5., 1001)
    out = []
    for s in (1., 0.25):
        sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
        sc.maxm, sc.nsweeps = 16, 10
        h = _heisenberg(sc, [1.]*(n-1))
        sc.set_hamiltonian(h)
        B = s*sum((-1)**i*sc.Sz[i] for i in range(n))
        sc.kpm_extrapolate, sc.kpm_extrapolate_mode = True, "plain"
        _, y = sc.get_dynamical_correlator(submode="KPM", mode=solver,
                                           name=(B, B), es=es, delta=0.2)
        out.append(np.real(y)/s**2)
    w, U = np.linalg.eigh(_dense(sc, h))
    weight = np.linalg.norm(_dense(sc, 4*B)@U[:, 0])**2
    assert weight > 1.5
    assert np.sum(out[0])*(es[1]-es[0]) == pytest.approx(weight, rel=2e-2)
    assert np.max(np.abs(out[0]-out[1])) < 1e-2*np.max(out[0])


# ------------------------------------------- imaginary time in a sector

def _product_mps(c, states):
    """The product state with the given basis state on every site"""
    arrays = []
    for s in states:
        A = np.zeros((1, 2, 1), dtype=complex)
        A[0, s, 0] = 1.
        arrays.append(A)
    return MPS(c, cpp_handle=c._session.mps_from_site_arrays(arrays)).copy()


def _spins(backend):
    sc = spinchain.Spin_Chain(["S=1/2"]*8, itensor_version=backend)
    return sc, _heisenberg(sc, [1.]*7), sum(sc.Sz), sc.Sz


def _fermions(backend):
    fc = fermionchain.Fermionic_Chain(6, itensor_version=backend)
    h = -1.*sum(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]
                for i in range(5))
    return fc, h, sum(fc.N), fc.N


@pytest.mark.parametrize("model,backend,start,tau", [
    pytest.param(_spins, 3, [0, 1, 0, 0, 1, 0, 1, 0], 1000.,
                 marks=BACKENDS[0].marks),
    pytest.param(_fermions, 3, [0, 1, 0, 0, 1, 0], 1000.,
                 marks=BACKENDS[0].marks),
    pytest.param(_spins, 3, [0, 1, 0, 1, 0, 1, 0, 1], 1000.,
                 marks=BACKENDS[0].marks),
    (_fermions, "python", [0, 1, 0, 0, 1, 0], 100.)])
def test_imaginary_time_ends_in_the_lowest_level_of_the_start(
        model, backend, start, tau):
    """A product state of Sz=+1, or of N=2 where the ground state has N=3,
    follows e^{-tau H} inside its sector at long times, and so does a start
    in the sector of the ground state"""
    c, h, Q, densities = model(backend)
    c.set_hamiltonian(h)
    wf = _product_mps(c, start)
    taus, vals = c.evolve_imaginary_time_and_measure([h, Q], wf, tau)
    # the dense sector: the basis states with the charge of the start, and
    # the one with its site occupations
    dens = [np.diag(_dense(c, d)).real for d in densities]
    here = [c.aMb(wf, d, wf).real for d in densities]
    q = np.sum(dens, axis=0)
    sec = np.where(np.abs(q-sum(here)) < 1e-6)[0]
    k0 = np.argmin(sum(np.abs(d-x) for d, x in zip(dens, here)))
    w, U = np.linalg.eigh(_dense(c, h)[np.ix_(sec, sec)])
    amp = np.abs(U[np.where(sec == k0)[0][0]])
    for t, (e, charge) in zip(taus, vals):
        assert charge.real == pytest.approx(sum(here), abs=1e-6)
        if t < 8.: continue
        p = (amp*np.exp(-t*(w-w[0])))**2
        assert e.real == pytest.approx(np.sum(p*w)/np.sum(p), abs=1e-3)
    assert vals[-1][0].real == pytest.approx(w[0], abs=1e-6)


@pytest.mark.parametrize("backend", BACKENDS)
def test_imaginary_time_leaves_a_state_with_a_small_admixture(backend):
    """Spins against a field, where only the first one can turn: the start
    holds the lower state at an amplitude of 5e-5, and the ground state,
    with all the spins turned, not at all"""
    n = 8
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=backend)
    h = -1.*sum(sc.Sz) + 1e-4*sc.Sx[0]
    sc.set_hamiltonian(h)
    wf = _product_mps(sc, [1]*n)
    _, e = sc.evolve_imaginary_time_and_measure(h, wf, 100.)
    assert e[0].real == pytest.approx(0.5*n, abs=1e-6)
    assert e[-1].real == pytest.approx(0.5*(n-1)-0.5*np.sqrt(1.+1e-8),
                                       abs=1e-5)


# ------------------------------------------------ exponentials on a state

def _product_start(backend, ups, cutoff=None):
    """The chain and the product state of the given spins, as the ground
    state of a field, on DMRG and as an ED vector"""
    sc = spinchain.Spin_Chain(["S=1/2"]*len(ups), itensor_version=backend)
    if cutoff is not None: sc.cutoff = cutoff
    sc.set_hamiltonian(sum((-1. if u else 1.)*sc.Sz[i]
                           for i, u in enumerate(ups)))
    return sc, sc.get_gs(), np.array(sc.get_gs(mode="ED").v, dtype=complex)


@pytest.mark.parametrize("backend", BACKENDS)
def test_exponential_keeps_a_weak_bond(backend):
    """The spin that crosses a link of 0.005 between two trimers"""
    sc, wf, v = _product_start(backend, [1, 1, 1, 0, 0, 0])
    h = _heisenberg(sc, [1., 1., 0.005, 1., 1.])
    left = sc.Sz[0] + sc.Sz[1] + sc.Sz[2]
    out = sc.exponential(-2j*h, wf)
    ref = sla.expm(-2j*_dense(sc, h))@v
    exact = 1.5 - np.vdot(ref, _dense(sc, left)@ref).real
    assert exact > 1e-6
    assert 1.5 - sc.aMb(out, left, out).real == pytest.approx(exact, rel=2e-2)


@pytest.mark.parametrize("backend", BACKENDS)
def test_exponential_at_a_loose_cutoff(backend):
    """A Neel state under the Heisenberg chain at cutoff=1e-8 moves"""
    n = 8
    sc, wf, v = _product_start(backend, [i % 2 == 0 for i in range(n)], 1e-8)
    h = _heisenberg(sc, [1.]*(n-1))
    M = sum((-1)**i*sc.Sz[i] for i in range(n))
    out = sc.exponential(-0.5j*h, wf)
    ref = sla.expm(-0.5j*_dense(sc, h))@v
    assert sc.aMb(out, M, out).real == pytest.approx(
        np.vdot(ref, _dense(sc, M)@ref).real, abs=1e-2)


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("dt,kw", [(0.7, {}), (-0.7, {}), (-1j, {}),
                                   (0.4-0.6j, {}), (-1j, dict(nt0=6))])
def test_exponential_against_the_dense_matrix(backend, dt, kw):
    """Norm, overlap with the start and a local spin of exp(dt h)|psi>, h
    with a constant in it, for a real, an imaginary and a complex dt"""
    from dmrgpy.mpsalgebra import exponential_dmrg
    sc, wf, v = _product_start(backend, [1, 0, 1, 1, 0, 0])
    h = _heisenberg(sc, [1., 0.6, 1., 0.8, 1.]) + 0.3*sc.Sz[2] + 1.5
    out = exponential_dmrg(sc, h, wf, dt=dt, **kw)
    ref = sla.expm(dt*_dense(sc, h))@v
    n2 = np.vdot(ref, ref).real
    assert sc.overlap(out, out).real == pytest.approx(n2, rel=1e-5)
    assert abs(sc.overlap(wf, out)-np.vdot(v, ref)) < 1e-5*np.sqrt(n2)
    assert sc.aMb(out, sc.Sz[1], out).real == pytest.approx(
        np.vdot(ref, _dense(sc, sc.Sz[1])@ref).real, abs=1e-5*n2)


@pytest.mark.parametrize("backend", BACKENDS)
def test_too_few_steps_are_raised(backend):
    """nt0=1 for a time far beyond one polynomial step"""
    sc, wf, v = _product_start(backend, [1, 0, 1, 0])
    h = 4.*_heisenberg(sc, [1.]*3)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = sc.exponential(-2j*h, wf, nt0=1)
    ref = sla.expm(-2j*_dense(sc, h))@v
    assert abs(sc.overlap(wf, out)-np.vdot(v, ref)) < 1e-5


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("nt0", [4, 8])
def test_number_of_steps_with_the_band_on_one_side(backend, nt0):
    """The filled chain under h = 2 sum_i N_i, whose band [0, 8] is not
    centred on the constant part of h: exp(-2i h) is the phase e^{-16i}"""
    fc = fermionchain.Fermionic_Chain(4, itensor_version=backend)
    fc.set_hamiltonian(-1.*sum(fc.N))
    wf = fc.get_gs()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = fc.exponential(-2j*2.*sum(fc.N), wf, nt0=nt0)
    assert abs(fc.overlap(wf, out)-np.exp(-16j)) < 1e-3


@pytest.mark.parametrize("backend", BACKENDS)
def test_evolve_wf_at_times_in_any_order(backend):
    """exp(i t h)|psi> at increasing, decreasing and negative times"""
    from dmrgpy.timeevolution import evolve_WF
    sc, wf, v = _product_start(backend, [1, 0, 1, 0, 1])
    h = _heisenberg(sc, [1.]*4)
    ts = [0., 1., 0.4, -0.8]
    H = _dense(sc, h)
    for t, w in zip(ts, evolve_WF(h, wf, ts=ts)):
        ref = sla.expm(1j*t*H)@v
        assert abs(sc.overlap(wf, w)-np.vdot(v, ref)) < 1e-5
        assert sc.aMb(w, sc.Sz[2], w).real == pytest.approx(
            np.vdot(ref, _dense(sc, sc.Sz[2])@ref).real, abs=1e-5)
