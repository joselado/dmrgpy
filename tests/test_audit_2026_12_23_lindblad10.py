"""The time step of the Krylov spectra (get_krylov_spectrum and
Lindblad_Chain): a first guess from the couplings, a check on the finished
run, one repetition and a warning. References: dense matrices built here,
mode="ED" and a closed form."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain
from dmrgpy.krylovspectrum import StepWarning
from dmrgpy.lindblad import (Lindblad_Chain, STEADY_TOL, SteadyStateWarning,
                             identity_weight, steady_certificate)

VERSIONS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="the v3 extension is not compiled"))]


def _recorded(call):
    """(result, categories of the warnings) of call()"""
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        out = call()
    return out, [x.category for x in w]


def _said(categories, kind):
    return any(issubclass(c, kind) for c in categories)


# ------------------------------------------------- the steady state

def _xx_chain(n, V, dephasing):
    """XX chain with V Sz Sz, pumped up at one end and down at the other,
    every site dephased at the rate `dephasing`"""
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    sc.maxm = 64
    sc.set_hamiltonian(sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                           + V*sc.Sz[i]*sc.Sz[i+1] for i in range(n-1)))
    jumps = [0.6*(sc.Sx[0] + 1j*sc.Sy[0]), 0.6*(sc.Sx[n-1] - 1j*sc.Sy[n-1])]
    jumps += [np.sqrt(dephasing)*sc.Sz[i] for i in range(n)]
    return sc, Lindblad_Chain(sc, jumps)


def _profile_error(sc, lc, obs):
    """the largest error of <Sz_i> in the steady state against the dense
    Lindbladian"""
    mz = np.array([obs(sc.Sz[i], 0) for i in range(sc.ns)])
    _, _, exact = lc.get_spectrum(mode="ED")
    return np.max(np.abs(mz - [exact(sc.Sz[i], 0) for i in range(sc.ns)]))


def test_a_strong_dephasing_does_not_shorten_the_step():
    """A dephasing of 10 slows the relaxation to a rate of 0.04. It does not
    relax the populations, so the default step stays that of the exchange,
    and the steady state is reached, with no warning"""
    sc, lc = _xx_chain(4, 0., 10.)
    (_, _, obs), said = _recorded(lc.get_spectrum)
    assert not _said(said, SteadyStateWarning)
    assert _profile_error(sc, lc, obs) < 1e-4


def test_a_steady_state_that_is_not_reached_is_warned():
    """At V = 10 the gap is 0.006 and nk*dt = 40 does not cover it. L has an
    exact eigenvalue 0, so |lambda_0| over the slowest rate found is of the
    size of the error of <Sz>"""
    sc, lc = _xx_chain(4, 10., 0.16)
    (_, _, obs), said = _recorded(lambda: lc.get_spectrum(dt=2.0))
    ratio = lc.certificate["ratio"]
    err = _profile_error(sc, lc, obs)
    assert err > 1e-2 and _said(said, SteadyStateWarning)
    assert 0.1*err < ratio < 10*err


def test_strong_fields_do_not_shorten_the_step():
    """Spins in unequal fields with an Ising coupling, a decay and a pump:
    the populations do not see H, and <Sz> = (gu-gd)/(2(gu+gd)) on every
    site. The result is right, or it comes with a warning"""
    n, gd, gu = 3, 0.3, 0.1
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    sc.maxm = 64
    fields = [20., 17., 23.]
    H = sum(fields[i]*sc.Sz[i] for i in range(n))
    sc.set_hamiltonian(H + sum(2.*sc.Sz[i]*sc.Sz[i+1] for i in range(n-1)))
    jumps = [np.sqrt(gd)*(sc.Sx[i] - 1j*sc.Sy[i]) for i in range(n)]
    jumps += [np.sqrt(gu)*(sc.Sx[i] + 1j*sc.Sy[i]) for i in range(n)]
    lc = Lindblad_Chain(sc, jumps)
    mz, said = _recorded(lambda: [lc.steady_state_vev(sc.Sz[i])
                                  for i in range(n)])
    err = np.max(np.abs(np.array(mz) - (gu - gd)/(2*(gu + gd))))
    assert _said(said, SteadyStateWarning) or err < 5e-3


def test_near_the_identity_lambda_0_is_second_order_in_the_error():
    """One spin with jumps Sz and Sx: the steady state is the identity and
    X, Z decay at 1/2. In the Krylov space of (1 + e Z) and X the Ritz value
    is -e^2/(1+e^2)/2 while <Sz> = e/2 is of first order, so |lambda_0| over
    the rate alone, 4e-4 at e = 0.02, passes a state that is 1e-2 off"""
    one, X, Z = np.eye(2)/np.sqrt(2), np.array([[0, 1], [1, 0]])/np.sqrt(2), \
        np.diag([1, -1])/np.sqrt(2)

    def L(r):
        return sum(J @ r @ J - (J @ J @ r + r @ J @ J)/2
                   for J in (Z/np.sqrt(2), X/np.sqrt(2)))
    e = 0.02
    K = [(one + e*Z)/np.sqrt(1 + e*e), X]
    G = np.array([[np.trace(a @ L(b)) for b in K] for a in K])
    lam = -np.sort(-np.linalg.eigvalsh(G))
    overlaps = np.array([np.trace(a @ one) for a in K])
    sz = np.trace(Z @ K[0])/np.sqrt(2)/np.trace(K[0])     # Sz = Z/sqrt(2)
    assert steady_certificate(lam, 1.)[0] < STEADY_TOL < sz
    weight = identity_weight(np.eye(2), overlaps, overlaps[0], 1e-12)
    ratio = steady_certificate(lam, 1., weight)[0]
    assert ratio == pytest.approx(2*sz, rel=1e-2)


# ------------------------------------------ the levels of a Hamiltonian

N = 6
_S = (np.array([[0, 1], [1, 0]])/2., np.array([[0, -1j], [1j, 0]])/2.,
      np.diag([0.5, -0.5]))


def _site(m, i):
    return np.kron(np.kron(np.eye(2**i), m), np.eye(2**(N-i-1)))


def _exact(B):
    """the levels of the Heisenberg chain of N spins in a field B"""
    h = sum(_site(m, i)@_site(m, i+1) for i in range(N-1) for m in _S)
    return np.linalg.eigvalsh(h + B*sum(_site(_S[2], i) for i in range(N)))


def _in_a_field(version, B, axis="z"):
    sc = spinchain.Spin_Chain(["S=1/2"]*N, itensor_version=version)
    h = sum(sc.SS(i, i+1) for i in range(N-1))
    sc.set_hamiltonian(h + B*sum(sc.Sz if axis == "z" else sc.Sx))
    return sc


@pytest.mark.parametrize("version", VERSIONS)
def test_magnons_far_above_the_ground_state_are_warned(version):
    """In a field of 10 the magnons lie 8 above the ground state and 0.4
    apart. The step of the exchange loses them after two snapshots, so the
    step follows the levels found, the same along x and along z; the band
    stays out of reach, which the call says. The lowest level is right and
    the next one is closer than at the first step"""
    exact = _exact(10.)
    steps = []
    for axis in ("z", "x"):
        sc = _in_a_field(version, 10., axis)
        (ev, _, _), said = _recorded(sc.get_krylov_spectrum)
        assert _said(said, StepWarning)
        assert abs(-ev[0].real - exact[0]) < 1e-8
        assert abs(-ev[1].real - exact[1]) < 0.1
        steps.append(sc.krylov_certificate["dt"])
    assert steps[1] == pytest.approx(steps[0], rel=0.2)


def test_the_charge_levels_do_not_spoil_the_spin_gap():
    """Half-filled Hubbard dimer at U = 8: the triplet lies
    (sqrt(U^2+16)-U)/2 = 0.47 above the singlet and the charge levels at
    about U/2. A repetition at a step for the charge levels would not tell
    the two spin levels apart"""
    U = 8.
    fc = fermionchain.Spinful_Fermionic_Chain(2, itensor_version="python")
    h = sum(U*fc.Nup[i]*fc.Ndn[i] - 0.5*U*fc.Ntot[i] for i in range(2))
    for C, D in ((fc.Cup, fc.Cdagup), (fc.Cdn, fc.Cdagdn)):
        h = h - (D[0]*C[1] + D[1]*C[0])
    fc.set_hamiltonian(h)
    ev = _recorded(fc.get_krylov_spectrum)[0][0]
    c = fc.krylov_certificate
    J = (np.sqrt(U*U + 16) - U)/2
    assert 19*c["dt"]*J > 2.9
    assert abs(-ev[0].real + U + J) < 1e-6
    assert np.min(np.abs(-ev.real + U)) < 1e-3


def test_a_given_step_is_kept_and_judged():
    """dt=0.5 in a field of 10: the call runs once at that step and says
    that it is too long for the levels found"""
    sc = _in_a_field("python", 10.)
    (ev, _, _), said = _recorded(lambda: sc.get_krylov_spectrum(dt=0.5))
    assert _said(said, StepWarning)
    assert sc.krylov_certificate["dt"] == 0.5
    assert abs(-ev[0].real - _exact(10.)[0]) < 1e-8


@pytest.mark.parametrize("version", VERSIONS)
def test_levels_at_the_scale_of_the_exchange_take_one_run(version):
    """In a field of 2 the levels are a part of the exchange apart: the
    first step suits them, nothing is repeated or warned, and they are
    right"""
    sc = _in_a_field(version, 2.)
    (ev, _, _), said = _recorded(sc.get_krylov_spectrum)
    assert not _said(said, StepWarning)
    assert sc.krylov_certificate["repetitions"] == 0
    assert np.max(np.abs(-ev[:3].real - _exact(2.)[:3])) < 1e-5
    assert abs(-ev[0].real - _exact(2.)[0]) < 1e-8
