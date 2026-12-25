"""Regressions of the night of 2026-12-25: distributions, gaps of a charge
and correlators at the edge of what their windows and time steps hold."""
import warnings

import numpy as np
import pytest

from dmrgpy import bosonchain, cppext, fermionchain, gap, spinchain
from dmrgpy import timedependent

BACKENDS = ["python", 3]


def _skip(version):
    if version == 3 and not cppext.available(3):
        pytest.skip("needs the v3 extension")


def _heisenberg(n, version, J=1.0):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    sc.set_hamiltonian(J*sum(sc.SS(i, i+1) for i in range(n-1)))
    return sc


def _caught(f, *args, **kw):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        out = f(*args, **kw)
    return out, " ".join(str(x.message) for x in w)


def _width(x, y):
    """The full width at half maximum of one line on a fine grid"""
    on = x[y > np.max(y)/2]
    return on[-1] - on[0]


@pytest.mark.parametrize("version,mode", [(3, "ED"), (3, "DMRG"),
                                          ("python", "DMRG")])
def test_distribution_in_a_window_given_by_the_caller(version, mode):
    """P(x) of a state polarized along z is one line of weight 1 at the
    value of X, also for an X that is zero or small against delta, and a
    window too small for X is refused"""
    _skip(version)
    sc = spinchain.Spin_Chain(["S=1/2"]*3, itensor_version=version)
    sc.set_hamiltonian(-1.0*sum(sc.Sz))
    delta = 0.1
    for c, scale in ((0.0, None), (0.1, None), (0.0, 0.05), (2.0, 2.0)):
        x, y = sc.get_distribution(X=c*sc.Sz[0], delta=delta, scale=scale,
                                   mode=mode)
        y = y.real
        assert np.trapezoid(y, x) == pytest.approx(1.0, abs=2e-3)
        assert np.trapezoid(x*y, x) == pytest.approx(c/2, abs=5e-3)
        assert _width(x, y) > delta
    for c, scale in ((1.0, 0.5), (4.0, 2.0)): # the line is on the edge
        with pytest.raises(ValueError):
            sc.get_distribution(X=c*sc.Sz[0], delta=0.01, scale=scale,
                                mode=mode)


@pytest.mark.parametrize("mode", ["ED", "DMRG"])
def test_distribution_of_a_non_hermitian_operator_is_refused(mode):
    sc = _heisenberg(3, "python")
    with pytest.raises(ValueError):
        sc.get_distribution(X=sc.Sz[0]+0.05j*sc.Sz[1], mode=mode)


@pytest.mark.parametrize("version,mode", [("python", "ED"), (3, "DMRG")])
def test_sector_gap_of_a_charge_of_any_spacing(version, mode):
    """E0(N+k)-E0(N) of free fermions, with the particle number in units of
    u: the penalty and the tolerance follow the spacing of u N"""
    _skip(version)
    n = 8
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    t = 0.6 + 0.1*np.arange(n-1)
    h = np.diag(3.0 + 0.1*np.arange(n)) - np.diag(t, 1) - np.diag(t, -1)
    h[0, 0] = -1.0
    fc.set_hamiltonian(sum(h[i, j]*fc.Cdag[i]*fc.C[j] for i in range(n)
                           for j in range(n) if h[i, j] != 0))
    e = np.linalg.eigvalsh(h) # one level is occupied
    assert e[0] < 0 < e[1]
    cases = [(1/n, 7), (0.05, 6), (0.4, 3)]
    for u, k in cases if mode == "ED" else cases[:1]:
        out = gap.sector_gap(fc, u*sum(fc.N)+0.3, d=k*u, mode=mode)
        assert out == pytest.approx(np.sum(e[1:k+1]), abs=1e-6)


def test_sector_gap_of_two_charges_of_close_weight():
    """Two wires with a particle number each, A = N_a + 1.05 N_b: the spacing
    is 0.05 and a particle is 20 of them, so one particle less in the second
    wire is not one less in the first. The start of the penalty is per
    particle, and per spacing the solve of v3 does not always converge"""
    _skip(3)
    fc = fermionchain.Fermionic_Chain(6, itensor_version=3)
    h = np.zeros((6, 6))
    for i in (0, 1, 3, 4): h[i, i+1] = h[i+1, i] = 1.0
    h += np.diag([-0.3]*3 + [0.4]*3)
    fc.set_hamiltonian(sum(h[i, j]*fc.Cdag[i]*fc.C[j] for i in range(6)
                           for j in range(6) if h[i, j] != 0))
    A = sum(fc.N[:3]) + 1.05*sum(fc.N[3:])
    a, b = np.linalg.eigvalsh(h[:3, :3]), np.linalg.eigvalsh(h[3:, 3:])
    n = [int(np.sum(e < 0)) for e in (a, b)]
    out, add = -a[n[0]-1], b[n[1]]
    for d, e, mode in ((-1.0, out, "DMRG"), (1.05, add, "DMRG"),
                       (-1.05, -b[n[1]-1], "ED")):
        assert gap.sector_gap(fc, A, d=d, mode=mode) == pytest.approx(
            e, abs=1e-5)


def test_sector_gap_of_a_spin_boson_chain():
    """One spin 1/2 next to two modes that exchange a boson: the gap to one
    boson more, against the lowest level of each number"""
    sb = bosonchain.SpinBoson_Chain(["1/2", "B", "B"], itensor_version="python")
    N = sb.N[1] + sb.N[2]
    sb.set_hamiltonian(0.3*(sb.Adag[1]*sb.A[2] + sb.Adag[2]*sb.A[1])
                       + 0.7*sb.N[1]*sb.N[1] + 0.6*sb.N[2]*sb.N[2] - 0.8*N
                       + 0.4*sb.Sz[0]*sb.N[1] + 0.2*sb.Sx[0])
    ed = sb.get_ED_obj()
    H, n = [np.asarray(ed.get_operator(O).todense())
            for O in (sb.hamiltonian, N)]
    n = np.round(np.diag(n).real)
    low = [np.linalg.eigvalsh(H[np.ix_(n == k, n == k)])[0] for k in range(7)]
    k = int(np.argmin(low))
    out = gap.sector_gap(sb, 0.5*N, d=0.5, mode="ED")
    assert out == pytest.approx(low[k+1]-low[k], abs=1e-8)


@pytest.mark.parametrize("version", BACKENDS)
def test_tdz_names_the_step_when_the_step_is_unstable(version):
    """The energy of the state only falls along the contour of complex time,
    so a rise is the step and not the angle; with a stable step a large
    angle is what does not converge"""
    _skip(version)
    sc = _heisenberg(6, version, J=4.0)
    kw = dict(submode="TDZ", name=(sc.Sz[0], sc.Sz[0]), delta=0.2,
              es=np.linspace(-1, 16, 35))
    sc.tevol_method = "MPO"
    _, w = _caught(sc.get_dynamical_correlator, dt=0.05, **kw)
    assert "unstable" in w and "alpha0" not in w
    sc.tevol_method = "TDVP"
    _, w = _caught(sc.get_dynamical_correlator, alpha0=0.4, **kw)
    assert "alpha0" in w and "unstable" not in w


@pytest.mark.parametrize("version", BACKENDS)
def test_energy_filter_of_a_band_narrower_than_the_line(version):
    """kpm_energy_truncate on a narrow band and on one energy level: the
    line has the width delta, as without the filter, also at a kpm_scale
    below 1/2, which only the filter can take"""
    _skip(version)
    es, delta = np.linspace(-1, 1, 401), 0.05
    for J, kpm_scale in ((0.0, 0.7), (0.01, 0.7), (0.18, 0.35)):
        sc = _heisenberg(4, version, J=J)
        kw = dict(name=(sc.Sz[0], sc.Sz[0]), es=es, delta=delta)
        exact = sc.get_dynamical_correlator(mode="ED", submode="KPM", **kw)[1]
        sc.kpm_energy_truncate, sc.kpm_scale = True, kpm_scale
        (_, y), w = _caught(sc.get_dynamical_correlator, submode="KPM", **kw)
        assert np.max(np.abs(y-exact)) < 0.01*np.max(np.abs(exact))
        assert "without the filter" in w


def test_oversampling_keeps_the_height_of_the_line():
    """factor > 1 samples the same damped line on a finer time grid; the
    cubic spline took 1.7e-3 (w dt = 1) and 5e-2 (w dt = 2) of its peak"""
    dt, delta = 0.1, 0.05
    ts = dt*np.arange(1200)
    for phase, tol in ((1.0, 1e-4), (2.0, 5e-3)):
        D = phase/dt
        es = np.linspace(D-0.2, D+0.2, 41)
        y1, y4 = [timedependent._fourier_transform_correlator(
            ts, np.exp(1j*D*ts), dt, es=es, delta=delta, factor=f)[1].real
            for f in (1, 4)]
        assert np.max(np.abs(y4-y1)) < tol*np.max(y1)


def test_a_time_too_short_for_the_broadening_is_warned():
    """nt given alone on an H in large units, whose default step is shorter:
    the total time shrinks with the step. A short time that linear
    prediction continues well is silent"""
    es = np.linspace(-1, 3, 81)
    for J, nt, short in ((16.0, 40, True), (1.0, 600, False)):
        sc = _heisenberg(8, "python", J=J)
        kw = dict(mode="ED", name=(sc.Sz[0], sc.Sz[0]), es=J*es, delta=0.05)
        exact = sc.get_dynamical_correlator(submode="ED", **kw)[1]
        (_, y), w = _caught(sc.get_dynamical_correlator, submode="TD", nt=nt,
                            **kw)
        off = np.max(np.abs(y-exact))/np.max(np.abs(exact))
        assert off > 0.3 if short else off < 0.01
        assert ("too short" in w) == short
    sc = _heisenberg(4, "python") # the parzen window ends at zero
    _, w = _caught(sc.get_dynamical_correlator, mode="ED", submode="TD",
                   name=(sc.Sz[0], sc.Sz[0]), es=es, delta=0.3, nt=80,
                   damping="parzen", predict=False)
    assert "too short" in w
    sc = _heisenberg(4, "python") # tmax = 3 dt is three steps
    kw = dict(submode="TDZ", name=(sc.Sz[0], sc.Sz[0]), es=es, delta=1.0,
              dt=0.1)
    a, b = [_caught(sc.get_dynamical_correlator, **k, **kw)[0][1]
            for k in (dict(tmax=0.3), dict(nt=3))]
    assert np.max(np.abs(a-b)) < 1e-10


@pytest.mark.parametrize("version,submode,method,J,delta", [
    (3, "TDZ", "TDVP", 1.0, 0.05), ("python", "TDZ", "TDVP", 1.0, 0.1),
    (3, "TD", "TEBD", 5.0, 0.05), ("python", "TD", "TEBD", 5.0, 0.1),
    ("python", "ED", "TDVP", 30.0, 0.03)])
def test_charge_response_of_a_set_charge_density_wave(version, submode,
                                                      method, J, delta):
    """N_0 only multiplies the density wave by a number, and the wave is no
    eigenstate of H, so <N_0(t) N_0> has no elastic line: its whole weight
    lies at the energies the wave melts into"""
    _skip(version)
    n = 6
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    wave = sum((-1.0)**(i+1)*fc.N[i] for i in range(n))
    fc.set_hamiltonian(wave)
    wf, wf_ed = fc.get_gs().copy(), fc.get_gs(mode="ED")
    fc.set_hamiltonian(J*sum(fc.N[i]*fc.N[i+1] - fc.Cdag[i]*fc.C[i+1]
                             - fc.Cdag[i+1]*fc.C[i] for i in range(n-1)))
    kw = dict(name=(fc.N[0], fc.N[0]), es=J*np.linspace(-5, 5, 201),
              delta=delta*J)
    exact = fc.get_dynamical_correlator(mode="ED", submode="ED", wf0=wf_ed,
                                        **kw)[1]
    if submode == "ED":
        kw.update(mode="ED", submode="TD", wf0=wf_ed)
    else:
        fc.set_gs(wf)
        fc.tevol_method = method
        kw.update(submode=submode)
    (_, y), w = _caught(fc.get_dynamical_correlator, **kw)
    assert np.max(np.abs(y-exact)) < 1e-2*np.max(np.abs(exact))
    assert "dt" not in w and "alpha0" not in w


def test_equivalent_sites_of_a_degenerate_sector_have_one_curve():
    """The Heisenberg triangle at Sz=1/2 has two ground states. The exact
    sum averages over them for every pair, so Sx on each site, which leaves
    the sector, gives what Sz gives, by the rotation symmetry"""
    sc = spinchain.Spin_Chain(["S=1/2"]*3)
    sc.set_hamiltonian(sum(sc.SS(i, (i+1) % 3) for i in range(3)))
    sc.set_conserved_sector(Sz=1)
    kw = dict(mode="ED", submode="ED", es=np.linspace(-1, 4, 21), delta=0.3)
    ref = sc.get_dynamical_correlator(name=(sc.Sz[0], sc.Sz[0]), **kw)[1]
    assert np.max(np.abs(ref)) > 0.1
    for X in sc.Sx:
        y = sc.get_dynamical_correlator(name=(X, X), **kw)[1]
        assert np.max(np.abs(y-ref)) < 1e-10


def test_kpm_of_a_tilted_spin_wave_in_a_sector_on_ed():
    """B and e^{ia} B have one spectrum <B^dag B>, and a turn of the spin
    axis about z changes nothing in a state of fixed Sz"""
    n = 4
    sc = _heisenberg(n, "python")
    sc.set_conserved_sector(Sz=0)

    def curve(c, s):
        q = np.exp(2j*np.pi*np.arange(n)/3)
        A, B = [sum(p[j]*(c*sc.Sx[j] + s*sc.Sy[j]) for j in range(n))
                for p in (q.conj(), q)]
        return sc.get_dynamical_correlator(
            mode="ED", submode="KPM", name=(A, B), delta=0.3,
            es=np.linspace(-1, 4, 21))[1]
    ref = curve(1.0, 0.0)
    assert np.max(np.abs(curve(0.6, 0.8)-ref)) < 1e-8*np.max(np.abs(ref))
