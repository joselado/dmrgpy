"""Calls that ED refused and DMRG answered, or the reverse, against dense
matrices and against the other solver."""
import numpy as np
import pytest

from dmrgpy import cppext
from dmrgpy.algebra import kpm
from test_thermal_spectrum import _electrons, _fermions, _spins

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]
ES = np.linspace(-4., 4., 41)
T, DELTA = 0.6, 0.3
# (model, whether its conserved sector is set)
CASES = [(_spins, False), (_fermions, False), (_fermions, True),
         (_electrons, True)]


def _chain(model, in_sector, version="python"):
    c, h, pair, sector = model(version)
    c.maxm = c.kpmmaxm = c.cvm_maxm = 80
    c.set_hamiltonian(h)
    if in_sector:
        c.set_conserved_sector(**sector)
    return c, h, pair, sector if in_sector else None


def _dense(model, h, pair, sector):
    """H, A, B and the thermal density matrix (of the sector, when there is
    one) on the full space"""
    c = model("python")[0]
    H, A, B = (np.asarray(c.toMPO(x, mode="ED").SO.todense())
               for x in (h,) + tuple(pair))
    e, U = np.linalg.eigh(H)
    rho = (U*np.exp(-(e - e[0])/T))@U.conj().T
    if sector:
        up, dn = (c.Nup, c.Ndn) if hasattr(c, "Nup") else (c.N, None)
        charges = {"Nf": sum(up) + (0 if dn is None else sum(dn))}
        if "Sz" in sector:
            charges["Sz"] = sum(up) - sum(dn)
        for k, q in sector.items():
            d = np.diag(np.asarray(c.toMPO(charges[k], mode="ED").SO.todense()))
            rho = rho*(np.abs(d - q) < 1e-8)
    return H, A, B, rho/np.trace(rho)


def _dense_lehmann(H, A, B, rho):
    e, U = np.linalg.eigh(H)
    M = (U.conj().T@B@rho@U)*(U.conj().T@A@U).T
    D = e[:, None] - e[None, :]
    return np.array([np.sum(M*DELTA/np.pi/((w - D)**2 + DELTA**2)) for w in ES])


def _dense_moments(H, A, B, rho):
    """Tr[A T_k(L/half) B rho] with L = [H, .], and half"""
    e = np.linalg.eigvalsh(H)
    half = 0.7*max(2*(e[-1] - e[0]), 10*DELTA)
    n = kpm.polynomials_for_broadening(half, DELTA)
    x0 = B@rho
    x1 = (H@x0 - x0@H)/half
    mus = [np.trace(A@x0), np.trace(A@x1)]
    while len(mus) < n:
        x0, x1 = x1, 2*(H@x1 - x1@H)/half - x0
        mus.append(np.trace(A@x1))
    return np.array(mus), half


def _dense_kpm(mus, half):
    n = len(mus)
    k = np.arange(n)
    g = ((n - k + 1)*np.cos(np.pi*k/(n + 1))
         + np.sin(np.pi*k/(n + 1))/np.tan(np.pi/(n + 1)))/(n + 1)
    g[1:] *= 2
    t = np.arccos(ES/half)
    return (np.cos(np.outer(t, k))@(g*mus))/(np.pi*half*np.sin(t))


@pytest.mark.parametrize("model,in_sector", CASES)
def test_ed_submodes_at_finite_temperature(model, in_sector):
    c, h, pair, sector = _chain(model, in_sector)
    dense = _dense(model, h, pair, sector)
    exact = _dense_lehmann(*dense)
    def run(submode, **kw):
        return c.get_dynamical_correlator(mode="ED", submode=submode, T=T,
                    name=pair, delta=DELTA, es=ES, **kw)[1]
    peak = np.max(np.abs(exact))
    for submode, tol in (("INV", 1e-10), ("CVM", 1e-10), ("ROOTN", 1e-10),
                         ("TD", 3e-3)):
        assert np.max(np.abs(run(submode) - exact)) < tol*peak, submode
    assert np.max(np.abs(run("ROOTN", nkry=60) - exact)) < 1e-3*peak
    got = run("KPM")
    assert np.max(np.abs(got - _dense_kpm(*_dense_moments(*dense)))) < 3e-3*peak
    # and the Jackson kernel is not the Lorentzian one
    assert np.max(np.abs(got - exact)) > 0.1*peak


def test_lowest_states_at_low_temperature():
    """submode="EX" with the lowest states, and a warning when T needs more"""
    c, h, pair, _ = _chain(_spins, False)
    kw = dict(mode="ED", name=pair, delta=DELTA, es=ES)
    exact = c.get_dynamical_correlator(submode="ED", T=T, **kw)[1]
    got = c.get_dynamical_correlator(submode="EX", nex=24, T=T, **kw)[1]
    assert got == pytest.approx(exact, abs=1e-9)
    with pytest.warns(RuntimeWarning):
        c.get_dynamical_correlator(submode="EX", nex=4, T=T, **kw)


def test_explicit_resolvent_on_ed():
    c, h, pair, _ = _chain(_electrons, True)
    kw = dict(mode="ED", name=pair, delta=DELTA, es=ES)
    y = [c.get_dynamical_correlator(submode=s, **kw)[1]
         for s in ("INV", "CVM_explicit")]
    assert y[1] == pytest.approx(y[0], abs=1e-7)


def test_maximum_entropy_spectrum_of_both_solvers():
    c, h, _, _ = _chain(_spins, False)
    kw = dict(submode="maxent", name=(c.Sz[1], c.Sz[1]), es=np.linspace(0, 3, 30))
    ed = c.get_dynamical_correlator(mode="ED", **kw)[1]
    mps = c.get_dynamical_correlator(**kw)[1]
    assert np.max(np.abs(ed - mps)) < 1e-2*np.max(np.abs(ed))


def test_thermal_td_of_both_solvers():
    """The same kernel on the two solvers"""
    c, h, pair, _ = _chain(_fermions, True)
    kw = dict(name=pair, delta=1., es=ES, T=T)
    ed = c.get_dynamical_correlator(mode="ED", submode="TD", **kw)[1]
    mps = c.get_dynamical_correlator(submode="TD", **kw)[1]
    assert np.max(np.abs(ed - mps)) < 1e-2*np.max(np.abs(ed))


@pytest.mark.parametrize("version", BACKENDS)
def test_lowest_mps_states_at_low_temperature(version):
    c, h, pair, _ = _chain(_spins, False, version)
    kw = dict(name=pair, delta=DELTA, es=ES, T=0.1, submode="EX", nex=10)
    ed = c.get_dynamical_correlator(mode="ED", **kw)[1]
    mps = c.get_dynamical_correlator(**kw)[1]
    assert np.max(np.abs(ed - mps)) < 1e-3*np.max(np.abs(ed))


@pytest.mark.parametrize("model,in_sector", CASES)
def test_kpm_moments_of_ed(model, in_sector):
    """The moments at T>0 against the recursion of dense matrices, and the
    curve they give, with its origin, at T=0 and T>0"""
    from dmrgpy import kpmdmrg
    c, h, pair, sector = _chain(model, in_sector)
    mus, half = _dense_moments(*_dense(model, h, pair, sector))
    kw = dict(name=pair, delta=DELTA, mode="ED")
    got = c.get_dynamical_correlator_moments(T=T, **kw)
    assert got[0] == pytest.approx(mus, abs=1e-10)
    assert 1./got[3] == pytest.approx(half, abs=1e-9)
    for t in (0., T):
        out = c.get_dynamical_correlator_moments(T=t, **kw)
        curve = c.get_dynamical_correlator(submode="KPM", T=t, es=ES, **kw)[1]
        y = kpmdmrg.dynamical_correlator_from_moments(*out[:5], ES,
                                                      delta=out[5])[1]
        assert np.max(np.abs(y - curve)) < 5e-3*np.max(np.abs(curve))


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("model", [_spins, _fermions])
def test_kpm_moments_of_both_solvers(model, version):
    """A pair that keeps the charge, and one that leaves the sector"""
    c, h, pair, _ = _chain(model, model is _fermions, version)
    for t in (0., T):
        if t > 0. and (model is _spins or version == 3):
            continue # the dense test above and the python backend cover it
        kw = dict(name=pair, delta=DELTA, T=t)
        ed = c.get_dynamical_correlator_moments(mode="ED", **kw)
        mps = c.get_dynamical_correlator_moments(**kw)
        n = min(len(ed[0]), len(mps[0]), 20)
        # the window on DMRG is that of an estimate of the band
        assert mps[1].origin == pytest.approx(ed[1].origin, abs=1e-5)
        assert mps[0][0] == pytest.approx(ed[0][0], abs=1e-5)
        if abs(ed[3] - mps[3]) < 1e-6*ed[3]:
            assert np.max(np.abs(ed[0][:n] - mps[0][:n])) < 1e-4


@pytest.mark.parametrize("version", BACKENDS)
def test_distribution_of_both_solvers(version):
    """<n|B^dagger delta(x-X) A|n> on one window, with a kernel, at T=0 and
    in the thermal state"""
    c, h, (A, B), _ = _chain(_spins, False, version)
    X = c.Sz[0] + 0.7*c.Sz[1] + 0.4*c.Sx[2]
    ed = c.toMPO(X, mode="ED").SO.todense()
    x, U = np.linalg.eigh(ed)
    a, b = (np.asarray(c.toMPO(o, mode="ED").SO.todense()) for o in (A, B))
    H, _, _, rho = _dense(_spins, h, (A, B), None)
    v = np.linalg.eigh(H)[1][:, :1]
    kw = dict(X=X, scale=4., delta=0.1, kernel="plain", A=A, B=B)
    for t, r in ((0., v@v.conj().T), (T, rho)):
        w = np.diag(U.conj().T@a@r@b.conj().T@U)
        for mode in ("ED", "DMRG"):
            mus, shift, scale = c.get_distribution_moments(T=t, mode=mode,
                X=X, scale=4., delta=0.1, A=A, B=B)
            k = np.arange(40)
            th = np.arccos(x/scale - shift)
            assert mus[:40] == pytest.approx(np.cos(np.outer(k, th))@w, abs=1e-4)
        c.get_distribution(T=t, mode="ED", **kw)
    y = [c.get_distribution(X=X, scale=4., delta=0.1, kernel="hodc", T=T,
                hodc_eta=0.3, xs=ES/2, mode=m)[1] for m in ("ED", "DMRG")]
    assert np.max(np.abs(y[0] - y[1])) < 1e-2*np.max(np.abs(y[0]))


@pytest.mark.parametrize("version", BACKENDS)
def test_average_over_the_levels_below_dex(version):
    """Two levels split by a weak field, against the sum of submode="ED" """
    from dmrgpy import spinchain
    c = spinchain.Spin_Chain(["S=1/2"]*5, itensor_version=version)
    h = sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1] + c.Sz[i]*c.Sz[i+1]
            + 0.3*(c.Sx[i]*c.Sy[i+1] - c.Sy[i]*c.Sx[i+1]) for i in range(4))
    c.set_hamiltonian(h + 0.02*sum(c.Sz))
    c.maxm = c.kpmmaxm = 40
    kw = dict(name=(c.Sx[0] + 1j*c.Sy[0], c.Sx[1] - 1j*c.Sy[1]), delta=DELTA,
              es=ES, dex=0.1)
    exact = c.get_dynamical_correlator(mode="ED", submode="ED", **kw)[1]
    peak = np.max(np.abs(exact))
    for submode, tol in (("INV", 1e-8), ("TD", 1e-2)):
        y = c.get_dynamical_correlator(mode="ED", submode=submode, **kw)[1]
        assert np.max(np.abs(y - exact)) < tol*peak
    ed = c.get_dynamical_correlator(mode="ED", submode="KPM", **kw)[1]
    mps = c.get_dynamical_correlator(submode="KPM", **kw)[1]
    assert np.max(np.abs(ed - mps)) < 1e-2*np.max(np.abs(ed))


@pytest.mark.parametrize("version", BACKENDS)
def test_operators_of_tompo_on_ed(version):
    """An MPO is read on ED from its recipe, in H and in the operators"""
    c, h, pair, _ = _chain(_fermions, False, version)
    H = np.asarray(c.toMPO(h, mode="ED").SO.todense())
    M = c.toMPO(h + 9.)
    inv = np.linalg.inv(H + 9.*np.eye(len(H)))
    wf = c.get_gs(mode="ED")
    assert c.applyinverse(M, wf).v == pytest.approx(inv@wf.v, abs=1e-9)
    assert c.inverse_trace(M) == pytest.approx(np.trace(inv)/len(H), abs=1e-9)
    assert c.inverse_trace(M, mode="DMRG", n=len(H), delta=1e-6) \
        == pytest.approx(np.trace(inv)/len(H), abs=1e-4)
    # in a sector, for a pair that changes the charge
    free, _, _, sector = _fermions(version)
    c.set_conserved_sector(**sector)
    mpos = [free.toMPO(x) for x in pair]
    c2 = _fermions(version)[0]
    c2.set_hamiltonian(free.toMPO(h))
    c2.set_conserved_sector(**sector)
    kw = dict(T=T, delta=DELTA, es=ES)
    # KPM on v3 takes the upper band edge from a short DMRG run with a random
    # start: 98 polynomials for 99, one time in 70, is 9e-3 of the peak
    for mode, submode, tol in (("ED", "ED", 1e-3), ("ED", "KPM", 1e-3),
                               ("DMRG", "KPM", 2e-2)):
        kw.update(mode=mode, submode=submode)
        ref = c.get_dynamical_correlator(name=pair, **kw)[1]
        got = c2.get_dynamical_correlator(name=mpos, **kw)[1]
        assert np.max(np.abs(got - ref)) < tol*np.max(np.abs(ref))


@pytest.mark.parametrize("factor", [1., 40.])
def test_default_window_of_a_distribution(factor):
    """Without scale= both solvers expand on the band of X, so the curves
    agree, and those of X and of 40 X are the same curve. X has its band
    away from zero."""
    from dmrgpy import spinchain
    c = spinchain.Spin_Chain(["S=1/2"]*6, itensor_version="python")
    c.set_hamiltonian(sum(c.SS(i, i+1) for i in range(5)))
    X = factor*(sum(c.Sz[i] for i in range(3)) + 0.3*c.Sx[4] + 2.)
    kw = dict(X=X, delta=0.1*factor, xs=factor*np.linspace(0., 4., 81))
    ed = c.get_distribution(mode="ED", **kw)[1]
    mps = c.get_distribution(**kw)[1]
    assert np.max(np.abs(ed - mps)) < 1e-2*np.max(np.abs(ed))
    assert np.trapezoid(ed.real, kw["xs"]) == pytest.approx(1., abs=1e-2)


def test_kernel_of_a_pair_with_a_neutral_part():
    """Sx + Sz at fixed Sz: three channels, each with the kernel asked for"""
    from dmrgpy import spinchain
    c = spinchain.Spin_Chain(["S=1/2"]*6, itensor_version="python")
    c.set_hamiltonian(sum(c.SS(i, i+1) for i in range(5)))
    c.set_conserved_sector(Sz=0)
    A = c.Sx[1] + c.Sz[1]
    kw = dict(name=(A, A), delta=0.2, es=ES, kernel="lorentz")
    ed = c.get_dynamical_correlator(mode="ED", submode="KPM", **kw)[1]
    mps = c.get_dynamical_correlator(submode="KPM", **kw)[1]
    assert np.max(np.abs(ed - mps)) < 1e-2*np.max(np.abs(ed))


@pytest.mark.parametrize("sector,sign", [(None, 0), (2, -1)])
def test_maxent_of_a_state_above_the_ground_state(sector, sign):
    """The first two moments of the maximum-entropy density, of an excited
    state and of a sector above the lowest one: <B^dag B> and <B^dag [H,B]>,
    with energies counted from the state"""
    from dmrgpy import spinchain
    c = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version="python")
    h = sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1] + 0.6*c.Sz[i]*c.Sz[i+1]
            + 0.4*(c.Sx[i]*c.Sy[i+1] - c.Sy[i]*c.Sx[i+1]) for i in range(3))
    h = h + 0.3*c.Sz[0]
    c.set_hamiltonian(h)
    B = c.Sx[1] + (sign*1j*c.Sy[1] if sign else 0.3*c.Sz[2])
    H, b, m = (np.asarray(c.toMPO(x, mode="ED").SO.todense())
               for x in (h, B, 2*sum(c.Sz)))
    e, U = np.linalg.eigh(H)
    if sector is None:
        v = c.get_excited_states(n=3, mode="ED")[1][2]
        c.set_gs(v)
        v = v.v
    else:
        c.set_conserved_sector(Sz=sector)
        q = np.real(np.sum(np.conj(U)*(m@U), axis=0))
        v = U[:, np.flatnonzero(np.abs(q - sector) < 1e-8)[0]]
    e0, w = np.vdot(v, H@v).real, b@v
    ref = np.array([np.vdot(w, w).real, np.vdot(w, H@w - e0*w).real])
    es = np.linspace(-4, 6, 4001)
    y = c.get_dynamical_correlator(mode="ED", submode="maxent", es=es,
                                   name=(B.get_dagger(), B))[1]
    got = np.array([np.trapezoid(y, es), np.trapezoid(y*es, es)])
    assert got == pytest.approx(ref, abs=0.02)


def test_levels_below_dex_of_spinons():
    """The spinons give the average of the spins that they represent"""
    from dmrgpy import fermionchain, spinchain
    out = []
    for c in (spinchain.Spin_Chain(["S=1/2"]*3, itensor_version="python"),
              fermionchain.Spinon_Chain(3, itensor_version="python")):
        c.set_hamiltonian(sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1]
                    + c.Sz[i]*c.Sz[i+1] for i in range(2)) + 0.05*sum(c.Sz))
        pair = (c.Sx[0] + 1j*c.Sy[0], c.Sx[1] - 1j*c.Sy[1])
        out.append(c.get_dynamical_correlator(mode="ED", submode="INV",
                        name=pair, delta=DELTA, es=ES, dex=0.1)[1])
    assert out[1] == pytest.approx(out[0], abs=1e-9)


def test_lowest_states_of_the_target_sector_on_ed():
    """submode="EX" for a pair that adds a particle, against the exact sum"""
    c, h, pair, _ = _chain(_fermions, True)
    kw = dict(mode="ED", name=pair, delta=DELTA, es=ES)
    exact = c.get_dynamical_correlator(submode="ED", **kw)[1]
    assert c.get_dynamical_correlator(submode="EX", **kw)[1] \
        == pytest.approx(exact, abs=1e-8)


@pytest.mark.parametrize("submode,t", [("TD", T), ("INV", 0.)])
def test_a_keyword_that_is_not_read_is_refused(submode, t):
    """A width of the ground level has no meaning at T>0 and "nex" none for a
    resolvent"""
    c, h, pair, _ = _chain(_spins, False)
    key = {"dex": 0.1} if t > 0. else {"nex": 5}
    with pytest.raises(TypeError):
        c.get_dynamical_correlator(mode="ED", submode=submode, T=t, name=pair,
                                   delta=DELTA, es=ES, **key)
