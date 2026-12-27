"""Real-time evolution and the correlators of the ground state (2026-12-27):
a Hamiltonian that depends on time, and what an integrator does out of its
reach. The references are dense matrices written here, or ED."""
import warnings

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from dmrgpy import cppext, fermionchain, spinchain, timedependent

VERSIONS = [3, "python"]


def _kron(ops, n):
    """The product of the 2x2 matrices of ops = {site: matrix} on n sites"""
    out = np.eye(1, dtype=complex)
    for i in range(n):
        out = np.kron(out, ops.get(i, np.eye(2)))
    return out


def _fermions(n):
    """The annihilation operators of n sites, with their strings"""
    a, z = np.array([[0., 1.], [0., 0.]]), np.diag([1., -1.])
    return [_kron({**{j: z for j in range(i)}, i: a}, n) for i in range(n)]


def _solve(h, psi, ops, ts):
    """<O>(t) of i d/dt psi = h(t) psi by a Runge-Kutta solver"""
    y = solve_ivp(lambda t, x: -1j*(h(t)@x), (0., ts[-1]),
                  np.asarray(psi, dtype=complex), t_eval=ts, method="DOP853",
                  rtol=1e-10, atol=1e-12).y.T
    return np.array([[np.vdot(x, O@x) for O in ops] for x in y])


def _driven_fermions(version, n=5):
    """A ring segment with complex hoppings, next-nearest ones too, whose
    phase turns with the time, from its ground state"""
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    c = _fermions(n)

    def build(C, D):
        hop = sum((1. - .5*(d-1))*np.exp(.4j*i)*D[i]*C[i+d]
                  for d in (1, 2) for i in range(n-d))
        pot = sum(.3*i*D[i]*C[i] for i in range(n))
        pot = pot + sum(.7*D[i]*C[i]*D[i+1]*C[i+1] for i in range(n-1))
        return hop, pot
    hop, pot = build(fc.C, fc.Cdag)

    class M:  # so that * is the matrix product
        def __init__(self, m): self.m = m
        def __mul__(self, o): return M(self.m@o.m)
        def __rmul__(self, x): return M(x*self.m)
        def __add__(self, o): return M(self.m+(o.m if o else 0.))
        __radd__ = __add__
    mhop, mpot = (x.m for x in build([M(x) for x in c],
                                     [M(x.conj().T) for x in c]))

    def h(t):
        a = np.exp(1j*np.sin(1.3*t))*hop
        return a + a.get_dagger() + pot

    def m(t):
        a = np.exp(1j*np.sin(1.3*t))*mhop
        return a + a.conj().T + mpot
    fc.set_hamiltonian(h(0.) - .5*sum(fc.N))
    psi = np.linalg.eigh(m(0.) - .5*sum(x.conj().T@x for x in c))[1][:, 0]
    ops = [fc.N[0], fc.Cdag[1]*fc.C[3]]
    mops = [c[0].conj().T@c[0], c[1].conj().T@c[3]]
    return fc, h, ops, m, psi, mops


@pytest.mark.parametrize("version,method", [
    ("ED", "TDVP"), (3, "TDVP"), ("python", "TDVP"), (3, "TDVP_GSE"),
    ("python", "TDVP_CBE"), (3, "MPO")])
def test_a_drive_of_fermions(version, method):
    ed = version == "ED"
    fc, h, ops, m, psi, mops = _driven_fermions(3 if ed else version)
    fc.tevol_method = method
    ts, y = timedependent.evolve_and_measure(
        fc, operator=ops, h=h, nt=31, dt=.05, mode="ED" if ed else "DMRG")
    ref = _solve(m, psi, mops, np.real(ts))
    assert np.max(np.ptp(np.real(ref), axis=0)) > .1
    assert np.max(np.abs(y - ref)) < (1e-7 if ed else 2e-3)
    if version == "python" and method == "TDVP":  # second order in dt
        y2 = timedependent.evolve_and_measure(fc, operator=ops, h=h, nt=61,
                                              dt=.025)[1][::2]
        assert np.max(np.abs(y2 - ref)) < .3*np.max(np.abs(y - ref))


@pytest.mark.parametrize("version,method", [("python", "AUTO"), (3, "TEBD")])
def test_a_ramp_of_a_spin_chain(version, method):
    """From the paramagnet into the ordered phase of the Ising chain, with
    the coupling off at the start, and one operator in place of a list"""
    n = 6
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    sc.tevol_method = method
    zz = sum(sc.Sz[i]*sc.Sz[i+1] for i in range(n-1))
    x, tau = sum(sc.Sx) + .1*sum(sc.Sy), 4.
    sc.set_hamiltonian(-1.*x)

    def h(t): return -1.*(1.-t/tau)*x - 6.*max(t-.5, 0.)/tau*zz
    out = [timedependent.evolve_and_measure(sc, operator=sc.Sz[2]*sc.Sz[3],
                                            h=h, nt=81, dt=.05, mode=mode)[1]
           for mode in ("DMRG", "ED")]
    assert np.ptp(np.real(out[1])) > .1
    assert np.max(np.abs(out[0]-out[1])) < 5e-3


@pytest.mark.parametrize("version", VERSIONS)
def test_a_drive_of_a_thermal_state_and_of_a_sector(version):
    fc, h, ops, m, psi, mops = _driven_fermions(version, 4)
    H = m(0.) - .5*sum(x.conj().T@x for x in _fermions(4))
    e, v = np.linalg.eigh(H)
    p = np.exp(-(e-e[0])/.6)
    ts, y = timedependent.evolve_and_measure(fc, operator=ops, h=h, T=.6,
                                             nt=16, dt=.05)
    ref = sum(w*_solve(m, x, mops, np.real(ts))
              for w, x in zip(p/p.sum(), v.T))
    assert np.max(np.abs(y-ref)) < 2e-3
    ed = timedependent.evolve_and_measure(fc, operator=ops, h=h, T=.6, nt=16,
                                          dt=.05, mode="ED")[1]
    assert np.max(np.abs(ed-ref)) < 1e-7
    # one more electron on the ground state of two
    fc.set_conserved_sector(Nf=2)
    y = [timedependent.evolution_ABA(fc, A=fc.Cdag[3], B=ops, h=h, nt=16,
                                     dt=.05, mode=mode)[1]
         for mode in ("DMRG", "ED")]
    assert np.max(np.abs(y[0]-y[1])) < 2e-3
    with pytest.raises(ValueError):
        timedependent.evolution_ABA(fc, A=fc.Cdag[3], B=ops, nt=2, dt=.05,
                                    h=lambda t: h(t) + fc.C[0] + fc.Cdag[0])


@pytest.mark.parametrize("version", VERSIONS)
def test_tebd_beyond_first_neighbors_takes_tdvp(version):
    n = 6
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h = sum(S[i]*S[i+d]*(1. if d == 1 else .4) for d in (1, 2)
            for i in range(n-d) for S in (sc.Sx, sc.Sy, sc.Sz))
    sc.set_hamiltonian(sum((-1)**i*sc.Sz[i] for i in range(n)))
    sc.tevol_method = "TEBD"
    with pytest.warns(RuntimeWarning):
        y = timedependent.evolve_and_measure(sc, operator=sc.Sz[0], h=h,
                                             nt=20, dt=.1)[1]
    ed = timedependent.evolve_and_measure(sc, operator=sc.Sz[0], h=h, nt=20,
                                          dt=.1, mode="ED")[1]
    assert np.max(np.abs(y-ed)) < 1e-3
    sc.set_hamiltonian(h)
    es = np.linspace(0., 4., 30)
    with pytest.warns(RuntimeWarning):
        y = sc.get_dynamical_correlator(name=(sc.Sz[0], sc.Sz[0]), es=es,
                                        delta=.5, submode="TD")[1]
    ed = sc.get_dynamical_correlator(name=(sc.Sz[0], sc.Sz[0]), es=es,
                                     delta=.5, mode="ED", submode="ED")[1]
    assert np.max(np.abs(y-ed)) < 1e-2*np.max(np.abs(ed))


@pytest.mark.parametrize("version", VERSIONS)
def test_expanded_bonds_in_a_sector(version):
    """tevol_method="TDVP_CBE" at a fixed number of electrons, against ED"""
    fc, h, ops, _, _, _ = _driven_fermions(version, 5)
    fc.set_conserved_sector(Nf=2)
    fc.tevol_method = "TDVP_CBE"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        y, ed = [timedependent.evolve_and_measure(
            fc, operator=ops, h=h(.3), nt=20, dt=.1, mode=mode)[1]
            for mode in ("DMRG", "ED")]
        assert np.ptp(np.real(ed), axis=0).max() > .05
        assert np.max(np.abs(y-ed)) < 1e-3
        kw = dict(name=(fc.N[1], fc.N[1]), es=np.linspace(0, 4, 20), delta=1.)
        y = fc.get_dynamical_correlator(
            submode="TD" if version == 3 else "TDZ", **kw)[1]
        ed = fc.get_dynamical_correlator(mode="ED", submode="ED", **kw)[1]
        assert np.max(np.abs(y-ed)) < 1e-2*np.max(np.abs(ed))


def _dm_chain(version, n=4):
    """A spin chain with a Dzyaloshinskii-Moriya term, so a complex H, and a
    second-neighbor coupling"""
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h = sum((1.-.1*i)*S[i]*S[i+1] for i in range(n-1)
            for S in (sc.Sx, sc.Sy, sc.Sz))
    h = h + sum(.4*(sc.Sx[i]*sc.Sy[i+1] - sc.Sy[i]*sc.Sx[i+1])
                for i in range(n-1))
    h = h + sum(.3*sc.Sz[i]*sc.Sz[i+2] for i in range(n-2)) + .2*sc.Sz[0]
    sc.set_hamiltonian(h)
    return sc


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("submode", ["TD", "KPM", "CVM"])
def test_a_list_of_pairs_and_one_broadening_per_frequency(version, submode):
    sc = _dm_chain(version)
    pairs = [(sc.Sz[i], sc.Sz[0]) for i in range(3)]
    pairs += [(sc.Sx[1], sc.Sy[0])]
    es = np.linspace(0., 3., 9)
    x, y = sc.get_dynamical_correlator(name=pairs, es=es, delta=1.,
                                       submode=submode)
    one = [sc.get_dynamical_correlator(name=p, es=es, delta=1.,
                                       submode=submode)[1] for p in pairs]
    assert y.shape == (len(es), len(pairs)) and np.allclose(x, es)
    x, y1 = sc.get_dynamical_correlator(name=pairs[0], es=1.5, delta=1.,
                                        submode=submode) # one frequency
    assert abs(y1[0] - y[4, 0]) < 2e-3*np.max(np.abs(y))
    top = np.max(np.abs(one))
    assert np.max(np.abs(np.imag(one))) > 1e-2*top
    assert np.max(np.abs(y - np.array(one).T)) < 2e-3*top
    if submode == "TD":
        ed = sc.get_dynamical_correlator(name=pairs, es=es, delta=1.,
                                         mode="ED", submode="ED")[1]
        assert np.max(np.abs(y - ed)) < 1e-2*top
    delta = np.where(es < 1.5, 1., 1.5)
    y = sc.get_dynamical_correlator(name=pairs[1], es=es, delta=delta,
                                    submode=submode)[1]
    wide = sc.get_dynamical_correlator(name=pairs[1], es=es, delta=1.5,
                                       submode=submode)[1]
    assert np.max(np.abs(y - np.where(es < 1.5, one[1], wide))) < 2e-3*top


@pytest.mark.parametrize("version", VERSIONS)
def test_the_errors_of_the_last_state_are_estimated(version):
    """A quench of the Neel state against ED: the estimates are above the
    error of the magnetizations, each one follows its own cause, and a good
    run has none"""
    n = 8
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    neel = sum((-1)**i*sc.Sz[i] for i in range(n))
    h = 4.*sum(S[i]*S[i+1] for i in range(n-1)
               for S in (sc.Sx, sc.Sy, sc.Sz))
    sc.set_hamiltonian(neel)
    wf = sc.get_gs()

    def run(maxm, dt, nt):
        sc.maxm = maxm
        kw = dict(operator=list(sc.Sz), h=h, nt=nt, dt=dt, info=True)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            _, y, info = timedependent.evolve_and_measure(sc, wf=wf, **kw)
        ed = timedependent.evolve_and_measure(sc, mode="ED", **kw)
        assert ed[2]["converged"]
        return np.max(np.abs(y - ed[1])), info

    error, info = run(40, .02, 60)
    assert info["converged"] and error < 1e-3
    error, coarse = run(40, .5, 12)
    assert coarse["truncation_error"] < 1e-3 < error
    assert info["step_error"] < .1*coarse["step_error"]
    assert error < coarse["step_error"]
    assert error < 1e-2 or not coarse["converged"]
    error, info = run(5, .02, 100)
    assert not info["converged"] and error > 1e-2
    assert info["truncation_error"] > info["step_error"]


@pytest.mark.parametrize("version", VERSIONS)
def test_a_time_correlator_cut_by_the_bond_dimension_warns(version):
    """<Sz(t) Sz> of a Heisenberg chain against ED"""
    n = 8
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    sc.set_hamiltonian(4.*sum(S[i]*S[i+1] for i in range(n-1)
                              for S in (sc.Sx, sc.Sy, sc.Sz)))
    kw = dict(name=(sc.Sz[3], sc.Sz[3]), dt=.05, nt=60)
    for maxm, good in ((40, True), (5, False)):
        sc.maxm = maxm
        sc.set_hamiltonian(sc.hamiltonian)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            y = timedependent.evolution_DC(sc, **kw)[1]
        error = np.max(np.abs(y - timedependent.evolution_DC(
            sc, mode="ED", **kw)[1]))
        assert (error < 1e-4) == good
        assert any("maxm" in str(x.message) for x in w) != good


@pytest.mark.parametrize("version,mode", [(3, "DMRG"), ("python", "DMRG"),
                                          ("python", "ED")])
def test_a_sum_over_few_excited_states_warns(version, mode):
    """EX against the Lehmann sum over all the states: right with all of them
    and below the highest state of a short sum, and warned above it"""
    n = 4
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h = sum(S[i]*S[i+1] for i in range(n-1) for S in (sc.Sx, sc.Sy, sc.Sz))
    sc.set_hamiltonian(h + .4*(sc.Sx[0]*sc.Sy[2] - .7*sc.Sy[1]) + .3*sc.Sz[3])
    for nex, top, good in ((2**n, 4., True), (5, 4., False), (5, .3, True)):
        kw = dict(name=(sc.Sz[0], sc.Sz[0]), delta=.05,
                  es=np.linspace(0, top, 41))
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            y = sc.get_dynamical_correlator(mode=mode, submode="EX", nex=nex,
                                            **kw)[1]
        ed = sc.get_dynamical_correlator(mode="ED", submode="ED", **kw)[1]
        error = np.max(np.abs(y - ed))
        peak = np.max(np.abs(sc.get_dynamical_correlator(
            mode="ED", submode="ED", **dict(kw, es=np.linspace(0, 4, 201)))[1]))
        assert (error < .05*peak) == good
        assert any("spectral weight" in str(x.message) for x in w) != good


def test_a_correlator_cut_by_the_bond_dimension_warns():
    """TD on a Hubbard chain against ED: no curve is more than 5 percent off
    without a warning, and a good one gives none"""
    n, es = 4, np.linspace(0, 6, 61)
    fc = fermionchain.Spinful_Fermionic_Chain(n)
    h = sum(-1.*fc.Cdagup[i]*fc.Cup[i+1] - .8*fc.Cdagdn[i]*fc.Cdn[i+1]
            for i in range(n-1))
    h = h + h.get_dagger() + .1*fc.Sz[0]
    h = h + 3*sum(fc.Nup[i]*fc.Ndn[i] - .5*fc.Ntot[i] for i in range(n))
    kw = dict(name=(fc.Cup[1], fc.Cdagup[1]), es=es, delta=.3)
    for maxm, good in ((30, True), (6, False)):
        fc.maxm = maxm
        fc.set_hamiltonian(h)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            y = fc.get_dynamical_correlator(submode="TD", **kw)[1]
        ed = fc.get_dynamical_correlator(mode="ED", submode="ED", **kw)[1]
        error = np.max(np.abs(y - ed))/np.max(np.abs(ed))
        cut = [x for x in w if "submode='TD'" in str(x.message)]
        assert (error < 1e-2 and not cut) if good else (error > .05 and cut)


@pytest.mark.parametrize("version", VERSIONS)
def test_imaginary_time_of_a_start_in_three_charge_sectors(version):
    """The lowest of three neighboring sectors has the smallest weight in the
    start. The final state is the exact one, or the call says that it is not:
    it ended in the middle sector with no warning."""
    from dmrgpy import mpsinterop
    n, tau = 6, 30.
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    fc.maxm = 20
    h = sum(fc.N) - sum(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]
                        for i in range(n-1))
    fc.set_hamiltonian(h)
    parts = [([1, 1, 1, 0, 1, 0], 1.), ([0, 1, 1, 0, 1, 0], 1e-3),
             ([1, 1, 1, 0, 1, 1], 1e-3)]
    wf = 0
    for occ, a in parts:
        wf = wf + a*mpsinterop.from_arrays(fc, [
            np.array([1.-x, x], dtype=complex).reshape(1, 2, 1) for x in occ])
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        e, c = fc.evolve_imaginary_time_and_measure(
            [h, sum(fc.N)], wf, tau, nsteps=4)[1][-1].real
    # the lowest level of three free fermions, since tau is long
    lev = 1. - 2.*np.cos(np.pi*np.arange(1, n+1)/(n+1))
    exact = np.sum(np.sort(lev)[:3])
    right = abs(e - exact) < 1e-3 and abs(c - 3) < 1e-3
    assert right or any("evolve_imaginary_time" in str(x.message) for x in w)


@pytest.mark.parametrize("version", VERSIONS)
def test_a_correlator_in_time_of_a_hamiltonian_given_as_an_mpo(version):
    sc = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version=version)
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + 0.7*sc.Sz[i]*sc.Sz[i+1]
            for i in range(3)) + 0.3*sc.Sx[0]
    out = []
    for H in (h, sc.toMPO(h)):
        sc.set_hamiltonian(H)
        out.append(timedependent.evolution_DC(
            sc, name=(sc.Sz[1], sc.Sz[1]), nt=8, dt=0.1)[1])
    assert np.max(np.abs(out[0] - out[0][0])) > 1e-3
    assert np.max(np.abs(out[1] - out[0])) < 1e-6


@pytest.mark.skipif(not cppext.available(3), reason="needs v3")
def test_a_chain_is_copied_after_a_quench():
    """The end states of the run stayed on the v3 chain, which could not be
    copied then"""
    c = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version=3)
    c.set_hamiltonian(sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1]
                          + c.Sz[i]*c.Sz[i+1] for i in range(3)))
    e = c.gs_energy()
    timedependent.evolution_dmrg_DC(c, name=(c.Sz[0], c.Sz[0]), nt=3, dt=0.1)
    assert c.copy().gs_energy() == pytest.approx(e, abs=1e-9)


def test_the_lost_norm_of_a_drive_warns():
    """The Taylor steps of "MPO" lose the norm slowly, and each step alone is
    below the bound of the warning"""
    c = spinchain.Spin_Chain(["S=1/2"]*5, itensor_version="python")
    h = sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1] + .5*c.Sz[i]*c.Sz[i+1]
            for i in range(4)) + 2.*c.Sx[0]
    c.set_hamiltonian(h - 3.*c.Sz[2])
    c.tevol_method = "MPO"
    for drive in (h, lambda t: h):
        with pytest.warns(RuntimeWarning, match="conserves"):
            timedependent.evolve_and_measure(c, operator=c.Sz[2], h=drive,
                                             nt=100, dt=.05)
