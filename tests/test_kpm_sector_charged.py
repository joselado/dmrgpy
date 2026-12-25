"""KPM in a conserved sector for a pair that changes the charge
(kpmsector.py, docs/kpm_cross_sector_plan.md).

B|0> of a state of sector q lies in sector q+dq, and the correlator runs
over the states of that sector, measured from E_0 of sector q. ED is the
reference: its moments are checked against the exact ones of a dense
diagonalization of the full space, and its curve against the shift that a
chemical potential gives. Each MPS backend is then checked against the ED
curve, on a pair of definite charge with i != j off half filling, on Sx,
which splits into an Sz+2 and an Sz-2 channel, on an operator of several
terms, and on the native spinful chain with two quantum numbers.
"""
import numpy as np
import pytest
from numpy.polynomial import chebyshev

from dmrgpy import fermionchain, spinchain, kpmdmrg, kpmsector
from dmrgpy.cppext import available
from dmrgpy.multioperator import MO2matrix
from _helpers import julia_live_param, setup_backend

BACKENDS = [pytest.param(3, id="v3", marks=pytest.mark.skipif(
                not available(3), reason="v3 extension not compiled")),
            pytest.param("python", id="python"),
            julia_live_param()]

ES = np.linspace(-2.0, 8.0, 401)
DELTA = 0.15


def _tv_chain(mu=0.0, n=8):
    """Spinless t-V chain with a weak onsite energy at one edge, which
    breaks the reflection symmetry, and a chemical potential mu"""
    fc = fermionchain.Fermionic_Chain(n)
    h = sum(-(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i])
            for i in range(n-1))
    h = h + sum(0.7*fc.N[i]*fc.N[i+1] for i in range(n-1)) + 0.13*fc.N[0]
    if mu: h = h + sum(mu*fc.N[i] for i in range(n))
    fc.set_hamiltonian(h)
    return fc


def _xxz_chain(n=8):
    """XXZ chain in a uniform field, which conserves Sz only"""
    sc = spinchain.Spin_Chain([2]*n)
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
            + 0.6*sc.Sz[i]*sc.Sz[i+1] for i in range(n-1))
    h = h + sum(0.3*sc.Sz[i] for i in range(n))
    sc.set_hamiltonian(h)
    return sc


def _on(chain, version):
    setup_backend(chain, version)
    chain.maxm, chain.nsweeps = 40, 10
    return chain


def test_ed_moments_are_the_exact_moments():
    """The moments of the ED route against those of a dense
    diagonalization of the full space, at the window the route returns:
    (C_2, Cdag_5) at Nf=3 of 8 sites, so B|0> lies at Nf=4. The zeroth
    moment is <C_2 Cdag_5>, negative here, which also checks the sign of
    the Jordan-Wigner string."""
    n, nf = 8, 3
    fc = _tv_chain()
    fc.set_conserved_sector(Nf=nf)
    names, pairs = kpmsector.channels(fc, (fc.C[2], fc.Cdag[5]))
    assert [p[2] for p in pairs] == [(1,)]
    e0, state = kpmsector._reference_state(fc, "ED")
    A, B, dq = pairs[0]
    mus, emin, emax, scale, nm, _ = kpmsector.charged_moments(
        fc, "ED", names, A, B, dq, e0, state, 0.1, 1)
    ref = _tv_chain()
    ed = ref.get_ED_obj()
    H = MO2matrix(ref.hamiltonian, ed).toarray()
    N = np.real(np.diag(MO2matrix(sum(ref.N[i] for i in range(n)),
                                  ed).toarray()))
    Am = MO2matrix(ref.C[2], ed).toarray()
    Bm = MO2matrix(ref.Cdag[5], ed).toarray()
    s0, s1 = np.abs(N-nf) < 1e-9, np.abs(N-nf-1) < 1e-9
    w0, v0 = np.linalg.eigh(H[np.ix_(s0, s0)])
    w1, v1 = np.linalg.eigh(H[np.ix_(s1, s1)])
    g = np.zeros(len(N), complex)
    g[s0] = v0[:, 0]
    assert e0 == pytest.approx(w0[0], abs=1e-10)
    assert (emin, emax) == pytest.approx((w1[0], w1[-1]), abs=1e-10)
    a = v1.conj().T @ (Bm @ g)[s1]
    b = v1.conj().T @ (Am.conj().T @ g)[s1]
    x = scale*(w1 - 0.5*(emin + emax))
    exact = [np.sum(np.conj(b)*a*chebyshev.chebval(x, [0]*k + [1]))
             for k in range(nm)]
    assert np.max(np.abs(np.asarray(mus) - exact)) < 1e-12
    assert mus[0].real == pytest.approx(np.vdot(g, Am @ Bm @ g).real,
                                        abs=1e-12)
    assert mus[0].real < 0


def test_ed_shift_with_a_chemical_potential():
    """H + mu N at fixed Nf: adding a particle costs mu more, so the
    particle part of the spectral function moves rigidly,
    S_mu(w) = S_0(w - mu), while every window moves with it. mu is a
    multiple of the grid step, so the two curves are compared point by
    point."""
    mu = 1.0
    out = []
    for m in (0.0, mu):
        fc = _tv_chain(mu=m)
        fc.set_conserved_sector(Nf=3)
        _, y = fc.get_dynamical_correlator(mode="ED",
                                           name=(fc.C[3], fc.Cdag[3]),
                                           es=ES, delta=DELTA)
        out.append(np.asarray(y))
    k = int(round(mu/(ES[1] - ES[0])))
    y0, y1 = out
    assert np.max(np.abs(y1[k:] - y0[:-k])) < 1e-10*np.max(np.abs(y0))
    # the sum rule <C_3 Cdag_3> = 1 - <n_3>
    fc = _tv_chain()
    fc.set_conserved_sector(Nf=3)
    n3 = fc.vev(fc.N[3], mode="ED").real
    assert np.trapezoid(y0.real, ES) == pytest.approx(1.0 - n3, abs=2e-3)


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("model", ["tv", "xxz"])
def test_backend_matches_ed(version, model):
    """Every MPS backend against the ED curve: (C_2, Cdag_5) at Nf=3 of
    8 on the t-V chain, one channel at Nf=4, and (Sx_2, Sx_5) at Sz=0 on
    the XXZ chain in a field, two channels at Sz=+2 and Sz=-2, whose
    windows differ since the field splits them. At 8 sites and maxm=40
    the states are exact, so the curves agree to rounding."""
    if model == "tv":
        make, sector = _tv_chain, dict(Nf=3)
        pair = lambda c: (c.C[2], c.Cdag[5])
    else:
        make, sector = _xxz_chain, dict(Sz=0)
        pair = lambda c: (c.Sx[2], c.Sx[5])
    ref = make()
    ref.set_conserved_sector(**sector)
    _, ye = ref.get_dynamical_correlator(mode="ED", name=pair(ref), es=ES,
                                         delta=DELTA)
    c = _on(make(), version)
    c.set_conserved_sector(**sector)
    _, y = c.get_dynamical_correlator(name=pair(c), es=ES, delta=DELTA)
    ye, y = np.asarray(ye), np.asarray(y)
    assert np.max(np.abs(y - ye)) < 1e-6*np.max(np.abs(ye))


@pytest.mark.parametrize("version", BACKENDS)
def test_operator_of_several_terms(version):
    """c^dag_k = sum_j exp(ikj) c^dag_j / sqrt(n) at Nf=3, a sum of terms
    of one charge, against ED: the momentum-resolved particle spectral
    function."""
    n, k = 8, 2*np.pi*2/9
    def pair(c):
        ck = sum(np.exp(-1j*k*j)*c.C[j] for j in range(n))/np.sqrt(n)
        return ck, ck.get_dagger()
    ref = _tv_chain()
    ref.set_conserved_sector(Nf=3)
    _, ye = ref.get_dynamical_correlator(mode="ED", name=pair(ref), es=ES,
                                         delta=DELTA)
    c = _on(_tv_chain(), version)
    c.set_conserved_sector(Nf=3)
    _, y = c.get_dynamical_correlator(name=pair(c), es=ES, delta=DELTA)
    ye, y = np.asarray(ye), np.asarray(y)
    assert np.max(np.abs(y - ye)) < 1e-6*np.max(np.abs(ye))


@pytest.mark.parametrize("version", BACKENDS)
def test_native_spinful_chain_with_two_quantum_numbers(version):
    """Hubbard chain on native spinful sites at Nf=3, 2Sz=1, pair
    (C_up,1, Cdag_up,2): B|0> lies at Nf=4, 2Sz=2, against ED."""
    n = 4
    def make():
        fc = fermionchain.Spinful_Fermionic_Chain_Native(n)
        h = 0
        for i in range(n-1):
            for s in ("up", "dn"):
                C, Cd = getattr(fc, "C"+s), getattr(fc, "Cdag"+s)
                h = h - (Cd[i]*C[i+1] + Cd[i+1]*C[i])
        h = h + sum(2.0*fc.Nup[i]*fc.Ndn[i] for i in range(n))
        h = h + 0.2*fc.Nup[0]
        fc.set_hamiltonian(h)
        return fc
    pair = lambda c: (c.Cup[1], c.Cdagup[2])
    ref = make()
    ref.set_conserved_sector(Nf=3, Sz=1)
    _, ye = ref.get_dynamical_correlator(mode="ED", name=pair(ref), es=ES,
                                         delta=DELTA)
    c = _on(make(), version)
    c.set_conserved_sector(Nf=3, Sz=1)
    _, y = c.get_dynamical_correlator(name=pair(c), es=ES, delta=DELTA)
    ye, y = np.asarray(ye), np.asarray(y)
    assert np.max(np.abs(y - ye)) < 1e-6*np.max(np.abs(ye))


def test_ed_one_chain_follows_its_hamiltonian():
    """The window of a target sector belongs to the Hamiltonian it was
    solved for: one chain that takes H + mu N for two values of mu
    through set_hamiltonian gives the rigid shift by mu, as two chains
    do."""
    mu = 1.0
    fc = _tv_chain()
    fc.set_conserved_sector(Nf=3)
    out = []
    for m in (0.0, mu, 0.0):
        fc.set_hamiltonian(_tv_chain(mu=m).hamiltonian)
        _, y = fc.get_dynamical_correlator(mode="ED",
                                           name=(fc.C[3], fc.Cdag[3]),
                                           es=ES, delta=DELTA)
        out.append(np.asarray(y))
    k = int(round(mu/(ES[1] - ES[0])))
    y0, y1, y2 = out
    assert np.max(np.abs(y1[k:] - y0[:-k])) < 1e-10*np.max(np.abs(y0))
    assert np.max(np.abs(y2 - y0)) < 1e-10*np.max(np.abs(y0))


def test_ed_state_set_by_the_caller_is_measured_from_its_energy():
    """A state set with set_gs (the first excited state of the sector) is
    measured from <psi|H|psi>: the mean frequency of the curve is
    <psi|A H B|psi>/<psi|A B|psi> - <psi|H|psi>, from dense matrices of
    the full space."""
    n, nf = 8, 3
    fc = _tv_chain()
    fc.set_conserved_sector(Nf=nf)
    ed = fc._ed_reader()
    h = ed.get_hamiltonian()
    w, v = np.linalg.eigh(h.toarray() if hasattr(h, "toarray") else h)
    psi = ed.get_gs()
    psi.v = v[:, 1]
    fc.set_gs(psi)
    es = np.linspace(-4.0, 10.0, 1401)
    _, y = fc.get_dynamical_correlator(mode="ED", name=(fc.C[3], fc.Cdag[3]),
                                       es=es, delta=0.1)
    y = np.asarray(y).real
    mean = np.trapezoid(es*y, es)/np.trapezoid(y, es)
    ref = _tv_chain()
    full = ref.get_ED_obj()
    H = MO2matrix(ref.hamiltonian, full).toarray()
    N = np.real(np.diag(MO2matrix(sum(ref.N[i] for i in range(n)),
                                  full).toarray()))
    s0 = np.abs(N - nf) < 1e-9
    w0, v0 = np.linalg.eigh(H[np.ix_(s0, s0)])
    g = np.zeros(len(N), complex)
    g[s0] = v0[:, 1]
    Am = MO2matrix(ref.C[3], full).toarray()
    Bm = MO2matrix(ref.Cdag[3], full).toarray()
    exact = (np.vdot(g, Am @ H @ Bm @ g)/np.vdot(g, Am @ Bm @ g)).real \
        - w0[1]
    assert mean == pytest.approx(exact, abs=2e-2)


@pytest.mark.parametrize("version", ["ED", "python"])
def test_target_sector_of_one_state(version):
    """(C_1, Cdag_1) at Nf = n-1: adding a particle fills the chain, a
    sector of one state, so the spectrum is one line at E(Nf=n) - E_0
    with the weight 1 - <n_1>."""
    n = 6
    fc = _tv_chain(n=n)
    if version != "ED":
        _on(fc, version)
    fc.set_conserved_sector(Nf=n-1)
    mode = "ED" if version == "ED" else "DMRG"
    es = np.linspace(-2.0, 8.0, 2001)
    _, y = fc.get_dynamical_correlator(mode=mode, name=(fc.C[1], fc.Cdag[1]),
                                       es=es, delta=0.1)
    y = np.asarray(y).real
    ref = _tv_chain(n=n)
    ref.set_conserved_sector(Nf=n-1)
    e0 = ref.gs_energy(mode="ED")
    n1 = ref.vev(ref.N[1], mode="ED").real
    full = _tv_chain(n=n)
    full.set_conserved_sector(Nf=n)
    line = full.gs_energy(mode="ED") - e0
    assert np.trapezoid(y, es) == pytest.approx(1.0 - n1, abs=1e-3)
    assert es[np.argmax(y)] == pytest.approx(line, abs=2e-2)


def test_backends_agree_where_the_vectors_are_truncated():
    """At 20 sites, Nf=7 and maxm=48 the Chebyshev vectors are truncated
    (each backend is about 1e-3 of the peak off maxm=96), so the
    projection of "python", the truncated sum of flux terms of v3 and the
    SVD sum of julia_live all act. (C_5, Cdag_12): the three backends
    agree to the truncation level, and on each the chemical potential
    shifts the curve rigidly. Full suite only."""
    import importlib.util
    n, nf, mu = 20, 7, 2.0
    es = np.linspace(-3.0, 8.0, 441)
    def make(version, m):
        fc = fermionchain.Fermionic_Chain(n)
        h = sum(-(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i])
                for i in range(n-1))
        h = h + sum(0.7*fc.N[i]*fc.N[i+1] for i in range(n-1))
        h = h + 0.13*fc.N[0] + sum(m*fc.N[i] for i in range(n))
        fc.set_hamiltonian(h)
        setup_backend(fc, version)
        fc.maxm, fc.nsweeps = 48, 10
        fc.set_conserved_sector(Nf=nf)
        _, y = fc.get_dynamical_correlator(name=(fc.C[5], fc.Cdag[12]),
                                           es=es, delta=0.15)
        return np.asarray(y)
    versions = [v for v in (3, "python", "julia_live")
                if (v != 3 or available(3))
                and (v != "julia_live"
                     or importlib.util.find_spec("juliacall") is not None)]
    k = int(round(mu/(es[1] - es[0])))
    curves = {}
    for v in versions:
        y0, y1 = make(v, 0.0), make(v, mu)
        peak = np.max(np.abs(y0))
        assert np.max(np.abs(y1[k:] - y0[:-k])) < 1e-6*peak
        curves[v] = y0
    ref = curves[versions[0]]
    for v in versions[1:]:
        assert np.max(np.abs(curves[v] - ref)) < 1e-3*np.max(np.abs(ref))


def _exact_on_the_windows(make, pair, q, c, delta):
    """The sum over the channels of the exact curve on the window of each,
    what an exact energy filter gives: the poles inside the window, from a
    dense diagonalization of every sector, with the kernel and the number
    of moments of the route."""
    names, pairs = kpmsector.channels(c, pair(c))
    e0, state = kpmsector._reference_state(c, "DMRG")
    ref = make()
    ed = ref.get_ED_obj()
    H = MO2matrix(ref.hamiltonian, ed).toarray()
    charge = sum(ref.N) if names == ("Nf",) else 2.0*sum(ref.Sz)
    Q = np.real(np.diag(MO2matrix(charge, ed).toarray()))
    s0 = np.abs(Q - q) < 1e-9
    w0, v0 = np.linalg.eigh(H[np.ix_(s0, s0)])
    g = np.zeros(len(Q), complex)
    g[s0] = v0[:, 0]
    total = 0.0
    for A, B, dq in pairs:
        _, emin, emax, scale, n, d = kpmsector.charged_moments(
            c, "DMRG", names, A, B, dq, e0, state, delta, 1)
        s1 = np.abs(Q - q - dq[0]) < 1e-9
        w1, v1 = np.linalg.eigh(H[np.ix_(s1, s1)])
        b = v1.conj().T @ (MO2matrix(B, ed) @ g)[s1]
        a = v1.conj().T @ (MO2matrix(A, ed).conj().T @ g)[s1]
        x = scale*(w1 - 0.5*(emin + emax))
        keep = np.abs(x) < 1.0
        assert not keep.all()  # the window is smaller than the band
        t = np.arccos(x[keep])
        mus = [np.sum((np.conj(a)*b)[keep]*np.cos(k*t)) for k in range(n)]
        total = total + kpmdmrg.dynamical_correlator_from_moments(
            np.array(mus), emin, emax, scale, n, ES, delta=d,
            origin=w0[0])[1]
    return np.real(total)


@pytest.mark.parametrize("version", BACKENDS[:2])
@pytest.mark.parametrize("model", ["tv", "xxz"])
def test_energy_filter_of_a_charged_pair(version, model):
    """kpm_energy_truncate for (C_3, Cdag_3) at Nf=3 and (Sx_4, Sx_4) at
    Sz=0, against the exact curve on the windows of the channels and the
    sum rule. The lowest level of the target sector has weight, and with
    that level at the edge of the window the integral was 7% short."""
    if model == "tv":
        make, sector = _tv_chain, dict(Nf=3)
        pair = lambda c: (c.C[3], c.Cdag[3])
    else:
        make, sector = _xxz_chain, dict(Sz=0)
        pair = lambda c: (c.Sx[4], c.Sx[4])
    c = _on(make(), version)
    c.set_conserved_sector(**sector)
    c.kpm_energy_truncate = True
    c.kpm_scale = 0.8
    _, y = c.get_dynamical_correlator(name=pair(c), es=ES, delta=DELTA)
    y = np.real(y)
    assert not c.kpm_window_certificate["warned"]
    weight = 0.25 if model == "xxz" else 1.0 - c.vev(c.N[3]).real
    assert np.trapezoid(y, ES) == pytest.approx(weight, rel=1e-2)
    ref = _exact_on_the_windows(make, pair, *sector.values(), c, DELTA)
    assert np.max(np.abs(y - ref)) < 5e-3*np.max(ref)
