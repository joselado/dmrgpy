"""Imaginary time at every time of the grid and not only at the end, and a start
given by the caller under a loss, against closed forms and dense matrices."""
import warnings

import numpy as np
import pytest
from scipy.linalg import expm

from dmrgpy import bosonchain, mpsinterop, spinchain, timedependent

VERSIONS = [3, "python"]


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("n,a,tau", [(8, .01, 32.), (20, .1, 20.), (40, .3, 20.)])
def test_free_spins_at_every_imaginary_time(version, n, a, tau):
    """n spins in a tilted field, each with an amplitude a on its lower level.
    The start is far above the ground state in units of one step when the
    energy falls. <H> was 0.8 and 1.7 off there for 8 and 40 spins, with a
    right end and no warning"""
    if version == "python" and n > 8: pytest.skip("the same steps as v3")
    c, th = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version), .7
    c.set_hamiltonian(-1*sum(np.cos(th)*c.Sz[i] + np.sin(th)*c.Sx[i]
                             for i in range(n)))
    site = a*np.array([np.cos(th/2), np.sin(th/2)]) \
        + np.sqrt(1 - a*a)*np.array([-np.sin(th/2), np.cos(th/2)])
    wf = mpsinterop.from_arrays(c, [site.reshape(1, 2, 1) + 0j]*n)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        taus, e = c.evolve_imaginary_time_and_measure(c.hamiltonian, wf, tau)
    x = a*a*np.exp(2.*np.array(taus))
    exact = -n/2.*(x - (1 - a*a))/(x + (1 - a*a))
    assert np.max(np.abs(np.real(e) - exact)) < 1e-3*n


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("start", ["ground state", "other", "other, finer"])
def test_a_given_start_under_a_loss(version, start):
    """What the truncation of the start dropped grows by e^18: averages were 0.12
    off with converged=True. The ground state of the chain is computed again, and
    another state is right when it was computed at a small cutoff, or warns"""
    c = bosonchain.Bosonic_Chain(4, itensor_version=version)
    h = sum(np.exp(.4j)*c.Adag[i]*c.A[i+1] for i in range(3))
    x = sum(c.A[i] + c.Adag[i] for i in range(4))
    h = h + h.get_dagger() + .06*x
    h0 = h + sum(1.3*c.N[i]*c.N[i] - 4.*c.N[i] for i in range(4)) + .3*x
    h = h - 2j*sum((1 + .1*i)*c.N[i] for i in range(4))
    c.maxm, nt, dt = 64, 41, .05
    c.set_hamiltonian(h0)
    if "finer" in start: c.nsweeps, c.cutoff = 20, 1e-20
    wf = c.get_gs()
    c.cutoff = 1e-12
    if start != "ground state": c.set_hamiltonian(sum(c.N))
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        out, final, info = timedependent.evolve_and_measure(
            c, operator=c.A[2], h=h, nt=nt, dt=dt, wf=wf, return_wf=True,
            info=True)[1:]
    m0, m, O = [np.asarray(c.toMPO(y, mode="ED").SO.todense())
                for y in (h0, h, c.A[2])]
    psi = expm(-1j*dt*(nt-1)*m) @ np.linalg.eigh(m0)[1][:, 0]
    error = abs(out[-1] - np.vdot(psi, O @ psi)/np.vdot(psi, psi))
    if start == "other":
        assert error < 1e-3 or w and info["truncation_error"] > .5*error
    else:
        assert error < 1e-4 and info["converged"]
    assert abs(final.dot(final)) == pytest.approx(1., abs=1e-6)


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("start,cutoff", [("ground state", 1e-4), ("other", 1e-6),
                                          ("sum", 1e-6), ("other", 1e-8)])
def test_a_start_from_a_solve_at_a_large_cutoff(version, start, cutoff):
    """Averages were up to 0.49 off with converged=True for a cutoff of 1e-6 and
    more. At 1e-8 the start is 1e-6 off, and a right result was warned"""
    g = .7 if cutoff == 1e-8 else 1.
    c = bosonchain.Bosonic_Chain(4, itensor_version=version)
    h = sum(np.exp(.4j)*c.Adag[i]*c.A[i+1] for i in range(3))
    x = sum(c.A[i] + c.Adag[i] for i in range(4))
    h = h + h.get_dagger() + .06*x
    h0 = h + sum(1.3*c.N[i]*c.N[i] - 4.*c.N[i] for i in range(4)) + .3*x
    h = h - 1j*g*sum((1 + .1*i)*c.N[i] for i in range(4))
    c.maxm, c.cutoff = 64, cutoff
    c.set_hamiltonian(h0)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        wf = c.get_gs() # warns at 1e-4
        c.cutoff = 1e-12
        if start == "sum": wf = .5*wf + .5*wf
        if start != "ground state": c.set_hamiltonian(sum(c.N))
        w.clear()
        out, info = timedependent.evolve_and_measure(c, operator=c.A[2], h=h,
                nt=41, dt=.05, wf=wf, info=True)[1:]
    m0, m, O = [np.asarray(c.toMPO(y, mode="ED").SO.todense())
                for y in (h0, h, c.A[2])]
    psi = expm(-2j*m) @ np.linalg.eigh(m0)[1][:, 0]
    error = abs(out[-1] - np.vdot(psi, O @ psi)/np.vdot(psi, psi))
    if cutoff == 1e-6: assert w and info["truncation_error"] > error
    else: assert error < 1e-3 and info["converged"] and not w


def test_a_start_with_full_bonds_under_a_weak_loss():
    """The truncation of the start is 1e-3 there and does not grow, so the
    evolution is right for this start and does not warn"""
    n = 20
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=3)
    h = sum(a[i]*a[i+1] for a in (c.Sx, c.Sy, c.Sz) for i in range(n-1))
    lossy = h + .3*sum(c.Sx) - .3j*sum(c.Sz[i] + .5 for i in range(0, n, 2))
    out = []
    for c.maxm in (16, 64):
        c.set_hamiltonian(h)
        wf = c.get_gs()
        c.set_hamiltonian(sum(c.Sz))
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            out.append(timedependent.evolve_and_measure(c, h=lossy, nt=11, dt=.1,
                    operator=c.Sz[10]*c.Sz[11], wf=wf)[1][-1])
            c.exponential(-1j*lossy, wf)
    assert abs(out[0] - out[1]) < 1e-5


@pytest.mark.parametrize("version", VERSIONS)
def test_a_loss_outside_of_the_sector(version):
    """-3i Sz vanishes in the sector Sz=0. The rounding outside of it grew by e^45
    on "python", and the average was 0.44 off with no warning"""
    n = 6
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    start = sum(a[i]*a[i+1] for a in (c.Sx, c.Sy, c.Sz) for i in range(n-1))
    h = start + sum(.5*(-1)**i*c.Sz[i] for i in range(n))
    O = c.Sz[2]*c.Sz[3]
    m0, m, mO = [np.asarray(c.toMPO(y, mode="ED").SO.todense())
                 for y in (start, h, O)]
    psi = expm(-5j*m) @ np.linalg.eigh(m0)[1][:, 0]
    c.set_conserved_sector(Sz=0)
    c.set_hamiltonian(start)
    out = timedependent.evolve_and_measure(c, operator=O, h=h - 3j*sum(c.Sz),
                                           nt=51, dt=.1)[1]
    assert abs(out[-1] - np.vdot(psi, mO @ psi)) < 1e-6


@pytest.mark.parametrize("submode", ["TD", "TDZ"])
def test_a_spectrum_with_a_loss_outside_of_the_sector(submode):
    """The spectrum in Sz=0 does not see -1.5i Sz. "TDZ" diverged on "python" """
    es, out = np.linspace(-1., 5., 61), []
    for v, g in ((3, 0.), ("python", 1.5)):
        c = spinchain.Spin_Chain(["S=1/2"]*6, itensor_version=v)
        c.set_conserved_sector(Sz=0)
        c.set_hamiltonian(sum(a[i]*a[i+1] for a in (c.Sx, c.Sy, c.Sz)
                              for i in range(5)) - 1j*g*sum(c.Sz))
        out.append(c.get_dynamical_correlator(name=(c.Sz[2], c.Sz[2]), es=es,
                                              delta=.2, submode=submode)[1])
    assert np.max(np.abs(out[0] - out[1])) < 1e-6*np.max(np.abs(out[0]))
