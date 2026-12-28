"""Real and imaginary time (docs/compatibility_holes_2026_12_28.md). The
references are dense matrices."""
import warnings

import numpy as np
import pytest
from scipy.linalg import expm

from dmrgpy import (bosonchain, fermionchain, mpsinterop, spinchain,
                    timedependent, timeevolution)

VERSIONS = [3, "python"]


def _dense(c, *ops):
    return [np.asarray(c.toMPO(x, mode="ED").SO.todense()) for x in ops]


def _spins(v, n=4):
    """A spin chain with a Dzyaloshinskii-Moriya term, so H is complex"""
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=v)
    h = sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1] + .7*c.Sz[i]*c.Sz[i+1]
            + .3*(c.Sx[i]*c.Sy[i+1] - c.Sy[i]*c.Sx[i+1]) for i in range(n-1))
    return c, h


@pytest.mark.parametrize("version", VERSIONS)
def test_a_jump_of_the_drive_close_to_the_end_of_a_step(version):
    """step_error is above the error of the average for a jump of h(t) in the
    last or the first hundredth of a step, and zero for one between two steps"""
    dt, nt, V = .2, 12, 10.
    for part in (.99, .97, .01, 1.):
        c, h = _spins(version)
        x = sum(c.Sx) + .3*c.Sz[0]
        start = h + .5*c.Sz[0] - .4*c.Sz[2]
        c.set_hamiltonian(start)
        when, O = (5 + part)*dt, c.Sy[2]*c.Sx[1]
        ts, out, info = timedependent.evolve_and_measure(
            c, operator=O, h=lambda t: h + (V if t >= when else 0.)*x,
            nt=nt, dt=dt, info=True)
        m0, mh, mx, mO = _dense(c, start, h, x, O)
        psi = expm(-1j*mh*when) @ np.linalg.eigh(m0)[1][:, 0]
        psi = expm(-1j*(mh + V*mx)*((nt-1)*dt - when)) @ psi
        error = abs(out[-1] - np.vdot(psi, mO @ psi))
        if part == 1.:
            assert error < 1e-6 and info["step_error"] < 1e-4
        else:
            assert 1e-4 < error < info["step_error"] < .2


def _lossy_bosons(v, g):
    c = bosonchain.Bosonic_Chain(4, itensor_version=v)
    h = sum(np.exp(.4j)*c.Adag[i]*c.A[i+1] for i in range(3))
    x = sum(c.A[i] + c.Adag[i] for i in range(4))
    h = h + h.get_dagger() + .06*x
    loss = -1j*g*sum((1 + .1*i)*c.N[i] for i in range(4))
    start = h + sum(1.3*c.N[i]*c.N[i] - 4.*c.N[i] for i in range(4)) + .3*x
    return c, start, h + loss, [c.N[1], c.Adag[0]*c.A[1], c.A[2]]


@pytest.mark.parametrize("version", VERSIONS)
def test_a_loss_that_takes_the_state_away(version):
    """The norm falls by e^-18, and with it the state against what the
    truncations drop, of the start too: the averages were 0.48 off with no
    sign of it"""
    c, start, h, ops = _lossy_bosons(version, 2.)
    c.set_hamiltonian(start)
    c.maxm, nt, dt = 64, 41, .05
    ts, out, info = timedependent.evolve_and_measure(
        c, operator=ops, h=h, nt=nt, dt=dt, info=True)
    m0, mh, *mops = _dense(c, start, h, *ops)
    U, psi, ref = expm(-1j*dt*mh), np.linalg.eigh(m0)[1][:, 0], []
    for k in range(nt):
        ref.append([np.vdot(psi, O @ psi) for O in mops])
        psi = U @ psi
        psi = psi/np.linalg.norm(psi)
    assert np.max(np.abs(out - np.array(ref))) < 1e-4
    assert info["converged"]


@pytest.mark.parametrize("version", VERSIONS)
def test_imaginary_time_from_a_small_admixture_on_every_site(version):
    """Each of 8 spins in a tilted field has an amplitude of 0.01 on its lower
    level: the start holds the ground state with 1e-16, which takes over"""
    n, a, th = 8, .01, .7
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    c.set_hamiltonian(-1*sum(np.cos(th)*c.Sz[i] + np.sin(th)*c.Sx[i]
                             for i in range(n)))
    site = a*np.array([np.cos(th/2), np.sin(th/2)]) \
        + np.sqrt(1 - a*a)*np.array([-np.sin(th/2), np.cos(th/2)])
    wf = mpsinterop.from_arrays(c, [site.reshape(1, 2, 1) + 0j]*n)
    taus, e = c.evolve_imaginary_time_and_measure([c.hamiltonian], wf, 20.)[:2]
    x = a*a*np.exp(2.*np.array(taus))
    exact = -n/2.*(x - (1 - a*a))/(x + (1 - a*a))
    assert np.max(np.abs(np.array(e)[:, 0] - exact)) < 5e-3


@pytest.mark.parametrize("version", VERSIONS)
def test_imaginary_time_in_another_sector_stays_there(version):
    """The start has Sz=2 and no part of the ground state, so it goes to the
    lowest level with Sz=2 although the evolution is long"""
    c = spinchain.Spin_Chain(["S=1/2"]*6, itensor_version=version)
    c.set_hamiltonian(sum(a[i]*a[i+1] for a in (c.Sx, c.Sy, c.Sz)
                          for i in range(5)))
    up, dn = [np.array(x, dtype=complex).reshape(1, 2, 1)
              for x in ((1, 0), (0, 1))]
    wf = mpsinterop.from_arrays(c, [up, up, dn, up, up, up])
    e = np.array(c.evolve_imaginary_time_and_measure(
        [c.hamiltonian], wf, 100.)[1])[-1, 0]
    # one magnon on 6 sites, H - E_ferro is half of the graph Laplacian
    exact = 5/4. - (1. + np.cos(np.pi/6))
    assert abs(e - exact) < 1e-5


def _thermal_models(v, kind):
    if kind == "fermions":  # with a flux and a pairing, so H is complex
        c = fermionchain.Fermionic_Chain(4, itensor_version=v)
        h = sum(np.exp(.4j)*c.Cdag[i]*c.C[i+1] + .3j*c.C[i]*c.C[i+1]
                for i in range(3))
        h = h + h.get_dagger() + sum(c.N[i]*c.N[i+1] for i in range(3)) \
            - .8*c.N[0]
        return c, h, [c.N[1], c.Cdag[2]*c.C[3], 1.], c.Cdag[2]
    c = bosonchain.Bosonic_Chain(3, itensor_version=v)
    h = sum(np.exp(.4j)*c.Adag[i]*c.A[i+1] for i in range(2))
    h = h + h.get_dagger() + sum(c.N[i]*c.N[i] - 1.5*c.N[i] for i in range(3))
    return c, h, [c.N[1], c.Adag[0]*c.A[1], 1.], c.Adag[1]


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("kind", ["fermions", "bosons"])
def test_metts_of_fermions_and_bosons(version, kind):
    """The grand canonical average, with no basis_ops="""
    T = 1.
    c, h, ops, B = _thermal_models(version, kind)
    c.set_hamiltonian(h)
    out = c.metts_vev([c.toMPO(ops[0])] + ops[1:], T=T, nsamples=150,
                      nwarmup=5, seed=3)
    e, u = np.linalg.eigh(_dense(c, h)[0])
    p = np.exp(-(e - e[0])/T)
    rho = (u*(p/np.sum(p))) @ u.conj().T
    for (mean, err), O in zip(out[:2], _dense(c, *ops[:2])):
        assert err < .06 and abs(mean - np.trace(rho @ O)) < 4*err + .01
    assert abs(out[2][0] - 1.) < 1e-10
    ts, C, err = c.metts_dynamical_correlator((B.get_dagger(), B), T, nt=4,
                                              dt=.2, nsamples=60, nwarmup=5,
                                              seed=3)
    mb, mh = _dense(c, B, h)
    U = expm(-1j*ts[-1]*mh)
    exact = np.trace(rho @ U.conj().T @ mb.conj().T @ U @ mb)
    assert abs(C[-1] - exact) < 4*err[-1] + .01 and err[-1] < .3


@pytest.mark.parametrize("version", VERSIONS)
def test_several_operators_of_a_biorthogonal_evolution(version):
    c, h = _spins(version)
    ops = [c.Sz[1], c.Sx[0]*c.Sx[1] + .2j*c.Sz[2], c.Sx[3]]
    c.set_hamiltonian(h + .5*c.Sz[0] + .3*c.Sx[1])
    wf = c.get_gs()
    h1 = h + .4j*c.Sz[0] - .2*c.Sz[3]
    c.set_hamiltonian(h1)
    ts, out = c.evolve_and_measure_biorthogonal(ops, wf, nt=9, dt=.1)
    m0, m1, *mops = _dense(c, h + .5*c.Sz[0] + .3*c.Sx[1], h1, *ops)
    psi = np.linalg.eigh(m0)[1][:, 0]
    for t, x in zip(ts, out):
        right, left = expm(-1j*t*m1) @ psi, expm(-1j*t*m1.conj().T) @ psi
        exact = [np.vdot(left, O @ right)/np.vdot(left, right) for O in mops]
        assert np.max(np.abs(x - np.array(exact))) < 1e-5


@pytest.mark.parametrize("driven", [False, True])
def test_the_final_state_of_an_evolution_on_ed(driven):
    c, h = _spins(3)
    c.set_hamiltonian(h + .5*c.Sz[0])
    lossy = h - .3j*c.Sz[1]
    out = [timedependent.evolve_and_measure(
        c, operator=c.Sx[0]*c.Sx[1], h=(lambda t: lossy + t*c.Sz[2]) if driven
        else lossy, nt=10, dt=.05, mode=mode, return_wf=True)
        for mode in ("ED", "DMRG")]
    z = [w.dot((c.toMPO(c.Sz[2], mode="ED") if k == 0 else c.Sz[2])*w)/w.dot(w)
         for k, w in enumerate(x[2] for x in out)]
    assert np.max(np.abs(out[0][1] - out[1][1])) < 1e-4
    assert abs(z[0] - z[1]) < 1e-4


@pytest.mark.parametrize("version", VERSIONS)
def test_local_quench_far_below_the_gap(version):
    """rho -> A rho A^dagger at T = 0.02 on 4 fermions, where the purified
    state is close to a product of few states: the two-site steps of the first
    times left an error of 1e-3 for ever"""
    n = 4
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)

    def model(phase, u):
        h = -1*sum(np.exp(1j*phase)*c.Cdag[i]*c.C[i+1] for i in range(n-1))
        return h + h.get_dagger() + u*sum(c.N[i]*c.N[i+1]
                                          for i in range(n-1)) - .8*c.N[0]
    H, h, T = model(.4, 1.), model(-.7, 2.), .02
    A = c.Cdag[2]
    B = c.N[1] + 1j*c.Cdag[2]*c.C[3] - 1j*c.Cdag[3]*c.C[2]
    c.set_hamiltonian(H)
    c.maxm = 64
    ts, out = timedependent.evolution_ABA(c, A=A, B=B, h=h, T=T, nt=30, dt=.1)
    mH, mh, mA, mB = _dense(c, H, h, A, B)
    e, u = np.linalg.eigh(mH)
    p = np.exp(-(e - e[0])/T)
    rho = mA @ (u*(p/np.sum(p))) @ u.conj().T @ mA.conj().T
    exact = []
    for t in ts:
        U = expm(-1j*t*mh)
        exact.append(np.trace(U @ rho @ U.conj().T @ mB))
    assert np.max(np.abs(out - np.array(exact))) < 1e-5


def test_a_symmetry_that_the_truncation_breaks_is_warned():
    """The start is odd under the flip of all the spins and the ground state is
    even. What the truncation makes of it takes over after a long time"""
    c = spinchain.Spin_Chain(["S=1/2"]*8, itensor_version=3)
    c.set_hamiltonian(sum(a[i]*a[i+1] for a in (c.Sx, c.Sy, c.Sz)
                          for i in range(7)))
    up, dn = [np.array(x, dtype=complex).reshape(1, 2, 1)
              for x in ((1, 0), (0, 1))]
    a, b = [mpsinterop.from_arrays(c, x*4) for x in ([up, dn], [dn, up])]
    with warnings.catch_warnings():  # the lowest odd level is a triplet
        warnings.simplefilter("error")
        e = c.evolve_imaginary_time_and_measure([c.hamiltonian], a - b, 15.)
    levels = np.linalg.eigvalsh(_dense(c, c.hamiltonian)[0])
    assert abs(np.array(e[1])[-1, 0] - levels[1]) < 1e-3
    with pytest.warns(RuntimeWarning):
        c.evolve_imaginary_time_and_measure([c.hamiltonian], a - b, 300.)


@pytest.mark.parametrize("version", VERSIONS)
def test_exponential_under_a_loss(version):
    """exp(-i t h)|psi> of the same lossy bosons: averages were 0.45 off"""
    c, start, h, ops = _lossy_bosons(version, 1.)
    c.set_hamiltonian(start)
    c.maxm, c.nsweeps, c.cutoff = 64, 20, 1e-20
    wf = c.get_gs()
    c.cutoff = 1e-12
    out = c.exponential(-2j*h, wf)
    m0, m, *mo = _dense(c, start, h, *ops)
    psi = expm(-2j*m)@np.linalg.eigh(m0)[1][:, 0]
    n = np.vdot(psi, psi)
    assert out.dot(out) == pytest.approx(n, rel=1e-2)
    for x, y in zip(ops, mo):
        assert abs(out.dot(x*out)/out.dot(out) - np.vdot(psi, y@psi)/n) < 1e-3


@pytest.mark.parametrize("version", VERSIONS)
def test_several_times_under_a_loss(version):
    """evolve_WF gives the states of the same evolution at each time"""
    c, start, h, ops = _lossy_bosons(version, 1.)
    c.set_hamiltonian(start)
    c.maxm, c.nsweeps, c.cutoff = 64, 20, 1e-20
    wf = c.get_gs()
    c.cutoff = 1e-12
    m0, m, *mo = _dense(c, start, h, *ops)
    ts = [2., 1.]
    for t, out in zip(ts, timeevolution.evolve_WF(-1*h, wf, ts)):
        psi = expm(-1j*t*m)@np.linalg.eigh(m0)[1][:, 0]
        n = np.vdot(psi, psi).real
        assert out.dot(out) == pytest.approx(n, rel=1e-2)
        for x, y in zip(ops, mo):
            assert abs(out.dot(x*out)/out.dot(out)
                       - np.vdot(psi, y@psi)/n) < 1e-3


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("driven", [False, True])
def test_the_same_loss_on_every_site(version, driven):
    """With a conserved Sz it changes the norm and no average, although the
    truncation of the singlet mixes the sectors a little and a state with
    another Sz grows by e^16 against it"""
    n = 8
    c, h = _spins(version, n)
    h = h + .8*sum(c.Sx[i]*c.Sx[i+2] + c.Sy[i]*c.Sy[i+2] for i in range(n-2))
    start = sum(a[i]*a[i+1] for a in (c.Sx, c.Sy, c.Sz) for i in range(n-1))
    c.set_hamiltonian(start)
    ops, g = [c.Sz[2]*c.Sz[3], c.Sx[1]*c.Sy[2]], 2.
    lossy = h - 1j*g*sum(c.Sz)
    out = timedependent.evolve_and_measure(c, operator=ops, nt=21, dt=.1,
            h=(lambda t: h - 2j*g*np.sin(t)*sum(c.Sz)) if driven else lossy)[1]
    m0, mh, *mo = _dense(c, start, h, *ops)
    psi, U = np.linalg.eigh(m0)[1][:, 0], expm(-.1j*mh)
    for x in out:
        assert np.max(np.abs(x - [np.vdot(psi, O@psi) for O in mo])) < 1e-4
        psi = U@psi


def test_metts_of_bosons_with_many_levels():
    """Two neighbouring sites have more states than a block of the collapse"""
    c, small = [bosonchain.Bosonic_Chain(3, maxnb=m, itensor_version="python")
                for m in (18, 6)]
    hs = []
    for x in (c, small):
        h = sum(np.exp(.4j)*x.Adag[i]*x.A[i+1] for i in range(2))
        hs.append(h + h.get_dagger()
                  + sum(x.N[i]*x.N[i] - 1.5*x.N[i] for i in range(3)))
    c.set_hamiltonian(hs[0])
    mean, err = c.metts_vev(c.N[1], T=1., nsamples=15, nwarmup=3, seed=3)
    m, O = _dense(small, hs[1], small.N[1])
    e, u = np.linalg.eigh(m)
    p = np.exp(e[0] - e)
    exact = np.trace((u*(p/np.sum(p))) @ u.conj().T @ O)
    assert err < .3 and abs(mean - exact) < 4*err + .01


def test_a_run_that_leaves_its_sector_warns():
    """The rounding in the states with the largest Sz grows by e^45 against a
    singlet, and no cutoff keeps it small"""
    n = 6
    c, h = _spins(3, n)
    start = sum(a[i]*a[i+1] for a in (c.Sx, c.Sy, c.Sz) for i in range(n-1))
    c.set_hamiltonian(start)
    lossy = h - 3j*sum(c.Sz)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        out, info = timedependent.evolve_and_measure(c, operator=c.Sz[2]*c.Sz[3],
                h=lossy, nt=51, dt=.1, info=True)[1:]
    m0, mh, O = _dense(c, start, h, c.Sz[2]*c.Sz[3])
    psi = expm(-5j*mh)@np.linalg.eigh(m0)[1][:, 0]
    off = abs(out[-1] - np.vdot(psi, O@psi))
    assert off < 1e-2 or (w and info["truncation_error"] > off)
