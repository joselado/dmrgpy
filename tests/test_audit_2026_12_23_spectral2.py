"""The real-time and complex-time submodes in units where the lines lie
high, and the observables of get_krylov_spectrum.

submode="TD" and "TDZ" take their time step from the energies the pair
reaches, submode="TDZ" also its contour angle, and both warn when a given
value is too large. Every reference is an exact Lehmann sum, a closed form,
or the element by element route.
"""

import warnings

import numpy as np
import pytest

from dmrgpy import cppext, spinchain, timedependent
from dmrgpy.krylovspectrum import (_operator_matrix, krylov_spectrum_dmrg,
                                   operator_handle)

V3 = pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the compiled v3 extension"))


def _heisenberg(n, J=1.0, version="python", field=0.0):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    sc.maxm, sc.nsweeps = 20, 12
    h = 0
    if field: h = field*sum(sc.Sz) + 0.5*field*sc.Sx[0]
    for i in range(n-1):
        h = h + J*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                   + sc.Sz[i]*sc.Sz[i+1])
    sc.set_hamiltonian(h)
    return sc


def _lines(n):
    """(D, M) of <Sz_0 Sz_0> on the open Heisenberg chain of J = 1, from
    dense matrices built here"""
    sx = np.array([[0, .5], [.5, 0]])
    sy = np.array([[0, -.5j], [.5j, 0]])
    sz = np.diag([.5, -.5])
    def at(o, i):
        return np.kron(np.kron(np.eye(2**i), o), np.eye(2**(n-1-i)))
    H = sum(at(s, i) @ at(s, i+1) for s in (sx, sy, sz) for i in range(n-1))
    E, V = np.linalg.eigh(H)
    return E - E[0], np.abs(V.conj().T @ at(sz, 0) @ V[:, 0])**2


def _lehmann(D, M, es, delta):
    return sum(m*delta/np.pi/((es-d)**2 + delta**2) for d, m in zip(D, M))


def _curve(sc, **kw):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        _, y = sc.get_dynamical_correlator(name=(sc.Sz[0], sc.Sz[0]), **kw)
    return np.real(y), [str(m.message) for m in w]


def _off(y, ref):
    return np.max(np.abs(y - ref))/np.max(np.abs(ref))


@pytest.mark.parametrize("mode", ["ED", "DMRG"])
def test_td_at_its_default_step_does_not_depend_on_the_units(mode):
    """couplings of 25: at dt = 0.1 the lines, up to 52, lie beyond pi/dt"""
    J, delta = 25.0, 0.2
    es = np.linspace(0.0, 3.0, 61)
    y, messages = _curve(_heisenberg(4, J), mode=mode, submode="TD",
                         es=J*es, delta=J*delta)
    assert _off(J*y, _lehmann(*_lines(4), es, delta)) < 1e-2
    assert not any("dt=" in m for m in messages)


def test_a_given_step_that_folds_the_lines_is_warned():
    J = 25.0
    _, messages = _curve(_heisenberg(4, J), mode="ED", submode="TD", dt=0.1,
                         es=J*np.linspace(0.0, 3.0, 11), delta=0.2*J)
    assert any("dt=" in m for m in messages)


def test_the_reach_is_the_moment_of_the_lines_and_not_extensive():
    """the reach that sets the step against the exact lines, on DMRG and ED,
    and the same scale on a chain twice as long"""
    D, M = _lines(6)
    k = 2*timedependent.REACH_ORDER
    exact = (np.sum(M*D**k)/np.sum(M))**(1.0/k)
    sc = _heisenberg(6)
    pair = [sc.Sz[0], sc.Sz[0]]
    assert timedependent.excitation_reach(sc, pair) == pytest.approx(
        exact, rel=1e-4)
    assert timedependent.excitation_reach(sc, pair, mode="ED") == \
        pytest.approx(exact, rel=1e-6)
    longer = _heisenberg(12)
    r = timedependent.excitation_reach(longer, [longer.Sz[0], longer.Sz[0]])
    assert r == pytest.approx(exact, rel=0.2)


def test_an_elastic_line_does_not_hide_the_high_ones():
    """spins in a field, B = 1 + 0.01 Sx_0: almost all of the weight is
    in the line at zero, and the reach is still the energy of the flip"""
    sc = spinchain.Spin_Chain(["S=1/2"]*3, itensor_version="python")
    sc.set_hamiltonian(40.0*sum(sc.Sz))
    B = 1.0 + 0.01*sc.Sx[0]
    for mode in ("ED", "DMRG"):
        assert timedependent.excitation_reach(sc, [B, B], mode=mode) == \
            pytest.approx(40.0, rel=1e-3)


def test_tdz_keeps_the_high_lines_at_its_default_angle():
    """lines at 4, 8.2 and 12.4 with delta = 0.2: at alpha0 = 0.1 the
    expansion of order 4 loses the second one, and says so. The reference
    is mode="ED" on the same time window, which has no contour."""
    sc = _heisenberg(4, J=6.0)
    es = np.linspace(0.0, 16.0, 321)
    kw = dict(es=es, delta=0.2, dt=0.1)
    ref, _ = _curve(sc, mode="ED", submode="TD", predict=False, **kw)
    y, messages = _curve(sc, submode="TDZ", **kw)
    off = _off(y, ref)
    assert off < 1e-2
    assert not any("alpha0" in m for m in messages)
    y, messages = _curve(sc, submode="TDZ", alpha0=0.1, **kw)
    assert _off(y, ref) > 3*off
    assert any("alpha0" in m for m in messages)


@pytest.mark.parametrize("factor", [1, 4])
def test_oversampling_keeps_the_line_in_place(factor):
    """one line at D = 6 against the closed Lorentzian: the resampled grid
    has the spacing dt/factor that the transform takes"""
    D, delta, dt = 6.0, 0.3, 0.1
    ts = dt*np.arange(201)
    es = np.linspace(4.0, 8.0, 401)
    _, y = timedependent._fourier_transform_correlator(
        ts, np.exp(1j*D*ts), dt, es=es, delta=delta, factor=factor)
    assert _off(np.real(y), _lehmann([D], [1.0], es, delta)) < 6e-3


@pytest.mark.parametrize("version", ["python", V3])
def test_the_matrix_of_an_observable_is_the_one_of_single_overlaps(version):
    """the route of obs() of get_krylov_spectrum, batched on "python" and
    half of the pairs of a Hermitian operator on v3"""
    from dmrgpy import cliksession
    from dmrgpy.pyitensor import clik
    sc = _heisenberg(5, version=version, field=0.3)
    ks = krylov_spectrum_dmrg(sc, -1*sc.hamiltonian, nk=5)
    for O in (sc.Sz[0]*sc.Sz[2], sc.Sx[1]*sc.Sy[1] + 0.3*sc.Sz[4]):
        A = operator_handle(sc, O)
        got = _operator_matrix(ks, A, O.is_hermitian())
        if version == "python": ref = clik.matrix_elements(ks.states, A)
        else: ref = cliksession.matrix_elements(ks.ops, ks.states, A)
        assert np.max(np.abs(got - ref)) < 1e-11


@pytest.mark.parametrize("version", ["python", V3])
def test_obs_reads_the_levels_of_the_chain(version):
    """<k|O|k> of the two lowest levels against dense ED, with two
    operators asked in turn, so that each is read again from what is kept"""
    sc = _heisenberg(4, version=version, field=0.3)
    ed = sc.get_ED_obj()
    _, V = np.linalg.eigh(np.asarray(ed.get_operator(sc.hamiltonian).todense()))
    _, _, obs = sc.get_krylov_spectrum(nk=20)
    ops = (sc.Sz[0]*sc.Sz[1], sc.Sz[2] + 0.5*sc.Sx[0])
    for k in range(2):
        for O in ops:
            Om = np.asarray(ed.get_operator(O).todense())
            ref = np.vdot(V[:, k], Om @ V[:, k]).real
            assert np.real(obs(O, k)) == pytest.approx(ref, abs=1e-3)


@pytest.mark.parametrize("mode", ["ED", "DMRG"])
def test_td_of_low_lines_under_a_wide_broadening(mode):
    """H, delta and the frequencies times 50, against the Lehmann sum"""
    es, delta, off = np.linspace(-3, 3, 13), 0.3, []
    for s in (1.0, 50.0):
        c = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version="python")
        c.maxm = 20
        c.set_hamiltonian(s*(0.3*sum(a[i]*a[i+1] for a in (c.Sx, c.Sy, c.Sz)
                                     for i in range(3)) + 0.05*c.Sz[0]))
        ed = c.get_ED_obj()
        e, U = np.linalg.eigh(ed.get_operator(c.hamiltonian).toarray())
        A = ed.get_operator(c.Sz[1]).toarray()
        ref = _lehmann((e - e[0])/s, abs(U.conj().T @ A @ U[:, 0])**2, es,
                       delta)
        y = c.get_dynamical_correlator(mode=mode, submode="TD", es=s*es,
                                       name=(c.Sz[1], c.Sz[1]),
                                       delta=s*delta)[1]
        off.append(np.max(abs(s*y - ref))/ref.max())
    assert max(off) < 1e-3
