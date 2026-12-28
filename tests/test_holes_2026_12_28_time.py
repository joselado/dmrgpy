"""Real and imaginary time (docs/compatibility_holes_2026_12_28.md). The
references are dense matrices."""

import numpy as np
import pytest
from scipy.linalg import expm

from dmrgpy import bosonchain, spinchain, timedependent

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
