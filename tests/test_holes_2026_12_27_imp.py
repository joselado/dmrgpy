"""Combinations of the impurity methods filled on 2026-12-27: the stop of
the Krylov spaces of the Kondo spectrum at third order, the tip of an NRG
shell given by hand, the Kondo and ESR spectra of a spin-boson chain, and
the leading logs of the Kondo spectrum on DMRG, and spins above 1/2 with
an anisotropy in the chains on a metal."""

import warnings

import numpy as np
import pytest

import test_shared_bath_nrg as shared
from dmrgpy import bosonchain, cppext, nrgspectral, nrgsu2, spinchain, ysr
from dmrgpy.ysrtk import metalnrg
from test_holes_2026_12_25_imp import ZS, dense_resolvent, resolvent

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

m = 1e-3


def _skip(version):
    if version == 3 and not cppext.available(3):
        pytest.skip("no v3")


def _dot(c, i, j):
    return c.Sx[i]*c.Sx[j] + c.Sy[i]*c.Sy[j] + c.Sz[i]*c.Sz[j]


def _field(c, i, b):
    return b[0]*c.Sx[i] + b[1]*c.Sy[i] + b[2]*c.Sz[i]


def _dm(c, i, j, d):
    return (d[0]*(c.Sy[i]*c.Sz[j] - c.Sz[i]*c.Sy[j])
            + d[1]*(c.Sz[i]*c.Sx[j] - c.Sx[i]*c.Sz[j])
            + d[2]*(c.Sx[i]*c.Sy[j] - c.Sy[i]*c.Sx[j]))


def _spins(version, spins):
    """An open chain with a DM coupling, a uniaxial and a transverse
    anisotropy on site 0 and a tilted field: H is complex"""
    c = spinchain.Spin_Chain(list(spins), itensor_version=version)
    h = 1.5*m*c.Sz[0]*c.Sz[0] + 0.3*m*(c.Sx[0]*c.Sx[0] - c.Sy[0]*c.Sy[0])
    for i in range(len(spins) - 1):
        h = h + (2 + 0.3*i)*m*_dot(c, i, i+1)
        h = h + _dm(c, i, i+1, (0.4*m, 0.2*m, -0.5*m))
    for i in range(len(spins)):
        h = h + _field(c, i, (0.1*m, 0.05*m, 0.2*m))
    c.set_hamiltonian(h)
    return c


def _spin_boson(version):
    """A spin 1 and a spin 1/2 with an exchange, on one boson mode"""
    c = bosonchain.SpinBoson_Chain(["S=1", "B5", "S=1/2"],
                                   itensor_version=version)
    x = c.A[1] + c.Adag[1]
    h = 3*m*c.N[1] + 0.8*m*c.Sx[0]*x + 0.5*m*c.Sz[2]*x + 2*m*_dot(c, 0, 2)
    h = h + _dm(c, 0, 2, (0.3*m, 0.2*m, 0.4*m)) + m*c.Sz[0]*c.Sz[0]
    for i in (0, 2):
        h = h + _field(c, i, (0.1*m, 0.05*m, 0.3*m))
    c.set_hamiltonian(h)
    return c


def test_krylov_stop_holds_the_kondo_logs():
    """tol= of submode="KRYLOV" at order 3 with a window below the lines:
    the stop waited for the final states only, and the intermediate states
    above the window carried an error above tol"""
    n = 9
    c = spinchain.Spin_Chain(["1/2"]*n, itensor_version="python")
    c.set_hamiltonian(sum(2*m*_dot(c, i, i+1) for i in range(n-1))
                      + sum(_field(c, i, (m, 0, 0.5*m)) for i in range(n)))
    for emax in (0.2*m, 2*m):
        eV = np.linspace(-emax, emax, 15)
        kw = dict(order=3, T=0., Jrho_s=-0.1, U=0.3)
        ref = c.get_kondo_spectrum(eV, **kw)[1]
        for tol in (1e-8, 1e-4):
            y = c.get_kondo_spectrum(eV, submode="KRYLOV", nkry=400, tol=tol,
                                     su2=False, **kw)[1]
            assert np.max(np.abs(y - ref)) < tol*np.max(np.abs(ref))


def test_a_tip_given_by_hand_has_both_spins():
    """impurity_didv of the annihilator of a level given through ops=, spin
    up or spin down, is the spectrum of the default tip in a field. It was
    twice the line of the spin given"""
    a = np.array([[0., 1.], [0., 0.]])
    cu, cd = np.kron(a, np.eye(2)), np.kron(np.diag([1., -1.]), a)
    nu, nd = cu.T @ cu, cd.T @ cd
    H = 0.1*(nu - nd) - 0.1*(nu + nd) + 0.3*nu @ nd
    es = np.array([-0.25, -0.1, 0.0, 0.1, 0.25])
    kw = dict(D=1.0, Lambda=4.0, nz=1, b=0.8, keep=300)

    def didv(pick):
        E, F, ops = nrgspectral.dense_cluster_blocks(H, [cu], [cd], v=0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning) # the flip average
            start = nrgspectral.fermion_impurity_shell(E, F, ops=pick(F, ops))
            A = nrgspectral.impurity_didv(es, start, 0.03, 1e-3, **kw)[1]
        (y,), = [list(A.values())]
        return y

    ref = didv(lambda F, ops: ops)
    copies = [{lab: 1.0*M for lab, M in dict(F).items()} for F in
              [nrgspectral.dense_cluster_blocks(H, [cu], [cd], v=0)[1][s]
               for s in (1, -1)]]
    assert didv(lambda F, ops: {"tip": (1, copies[0])}) == (
        pytest.approx(ref, rel=1e-8))
    assert didv(lambda F, ops: {"tip": (-1, copies[1])}) == (
        pytest.approx(ref, rel=1e-8))


@pytest.mark.parametrize("version", ["python", 3])
def test_kondo_spectrum_of_a_spin_boson_chain(version):
    """The third order at both spins of a spin-boson chain by TASK against
    ED, at T=0 and for a warm sample"""
    _skip(version)
    eV = np.linspace(-6*m, 6*m, 25)
    ref, c = _spin_boson("python"), _spin_boson(version)
    c.maxm, c.nsweeps = 60, 20
    for site, T in ((0, 0.), (2, 4.)):
        kw = dict(site=site, T=T, Jrho_s=-0.1, U=0.3)
        a = ref.get_kondo_spectrum(eV, **kw)[1]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning) # a warm sample
            b = c.get_kondo_spectrum(eV, mode="DMRG", **kw)[1]
        assert b == pytest.approx(a, abs=(1e-5 if T == 0. else 5e-3)
                                  * np.max(np.abs(a)))


@pytest.mark.parametrize("version", ["python", 3])
def test_esr_spectrum_of_a_spin_boson_chain(version):
    """The ESR line of the spin 1/2 of a spin-boson chain on DMRG against ED"""
    _skip(version)
    ref, c = _spin_boson("python"), _spin_boson(version)
    c.maxm, c.nsweeps = 60, 20
    e = np.sort(np.real(ref.get_excited(n=4, mode="ED")))
    f0 = (e[1] - e[0])/4.135667696e-6
    f = f0 + np.linspace(-0.5, 0.5, 21)
    kw = dict(tip=(0.3, 0.1, 1.), site=2, T=0.4, f_ref=f0, vrf_over_vdc=0.3)
    a = ref.get_esr_spectrum(f, **kw)[1]
    b = c.get_esr_spectrum(f, mode="DMRG", nstates=8, **kw)[1]
    assert b == pytest.approx(a, abs=1e-3*np.max(np.abs(a)))


@pytest.mark.parametrize("version", ["python", 3])
def test_leading_logs_on_dmrg(version):
    """order="LL" from the lowest DMRG states against the full eigenbasis,
    on a chain with a complex H, and with every state of the space"""
    _skip(version)
    eV = np.linspace(-6*m, 6*m, 25)
    long = ("1", "1/2", "3/2", "1/2")
    for spins, nstates, T, bound in [(long[:3], 24, 0., 1e-6)] + (
            [(long, 8, 0., 3e-2)] if version == "python" else []):
        kw = dict(T=T, Jrho_s=-0.1, U=0.3, order="LL")
        a = _spins("python", spins).get_kondo_spectrum(eV, **kw)[1]
        c = _spins(version, spins)
        c.maxm, c.nsweeps = 60, 20
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            b = c.get_kondo_spectrum(eV, mode="DMRG", nstates=nstates, **kw)[1]
        assert b == pytest.approx(a, abs=bound*np.nanmax(np.abs(a)))


METAL = dict(Lambda=2.5, itensor_version="python")
LARGE = {
    # name: the chain, the contact under the tip, T
    "one metal": (dict(ns=2, n=2, site=1, JK=0.7, S=["1", "1/2"],
                       Dz=[0.2, 0.0], B=0.05), 0, 0.06),
    "two metals": (dict(ns=2, n=1, site=[0, 1], JK=[0.6, 0.9],
                        S=["3/2", "1"], Dz=[0.1, -0.3], B=0.03), 1, 0.0),
    "shared": (dict(ns=2, n=1, site=[0, 1], JK=[0.6, 0.9], shared=0.4, S=1,
                    Dz=0.15), 1, 0.06),
    "gap": (dict(ns=2, n=2, site=[1], JK=0.7, S=["1", "3/2"], Dz=[0.2, 0.1],
                 B=0.05, Delta=0.2), 0, 0.0),
    "two gaps": (dict(ns=2, n=1, site=[0, 1], JK=0.8, S=[1, "1/2"],
                      Dz=[0.2, 0], Delta=[0.2, -0.1]), 1, 0.06),
    "normal and gap": (dict(ns=2, n=1, site=[0, 1], JK=0.8, S=[1, "1/2"],
                            Dz=[0.2, 0], Delta=[0.0, 0.2]), 0, 0.0),
}


@pytest.mark.parametrize("case", LARGE)
def test_large_spins_on_a_metal_against_dense_ed(case):
    """With every state kept the exact NRG of a chain of spins above 1/2
    with their anisotropies is the exact spectrum of the chain"""
    kw, tip, T = LARGE[case]
    fc = ysr.spin_chain_on_metal(Js=0.3, **kw, **METAL)
    model = metalnrg.Metal(fc)
    model.hand = fc.lead_chains
    r = metalnrg.exact_poles(model, 0.0, tip=tip, keep=None, T=T, U=0.2,
                             bins_per_decade=None)
    ref = dense_resolvent(fc, fc.impurities[tip], T, U=0.2)
    assert np.max(np.abs(resolvent(r.omega, r.weight) - ref)) \
        < 1e-10*np.max(np.abs(ref))


@pytest.mark.parametrize("Delta,T", [(0.0, 0.0), (0.2, 0.06)])
def test_a_level_next_to_a_large_spin_against_dense_ed(Delta, T):
    """An Anderson level that holds electrons, coupled to a spin 1 with an
    anisotropy, with the direct tunneling of the tip"""
    fc = ysr.anderson_spin_chain(2, 2, site=1, ed=-0.3, U=0.8, tD=0.35, Js=0.3,
                                 S=[1, "1/2"], Dz=[0.2, 0.0], B=0.05,
                                 Delta=Delta, **METAL)
    model = metalnrg.Metal(fc)
    model.hand = fc.lead_chains
    r = metalnrg.exact_poles(model, 0.0, keep=None, T=T, q=0.3,
                             bins_per_decade=None)
    ref = dense_resolvent(fc, fc.tip_spin, T, q=0.3)
    assert np.max(np.abs(resolvent(r.omega, r.weight) - ref)) \
        < 1e-10*np.max(np.abs(ref))


def test_a_large_spin_on_a_metal_is_the_kondo_chain():
    """One spin 1 with its anisotropy on one site, against the two spin 1/2
    sites of kondo_chain: the NRG with states cut and the ED spectrum, on a
    metal and on a superconductor"""
    es = np.linspace(-1., 1., 41)
    for Delta in (0.0, 0.2):
        kw = dict(Dz=0.2, B=0.05, S=1, z=0.2, Delta=Delta, **METAL)
        one = ysr.kondo_chain(3, J=0.7, **kw)
        two = ysr.spin_chain_on_metal(1, 3, site=[0], JK=0.7, **kw)
        for run in (dict(mode="ED", submode="CVM", delta=0.05),
                    dict(submode="NRG", head="exact", nz=1, keep=250)):
            a, b = (ysr.get_stm_spectrum(fc, es, U=0.1, **run)[1]
                    for fc in (one, two))
            assert b == pytest.approx(a, abs=1e-6*np.max(a))


@pytest.mark.parametrize("version", ["python", 3])
def test_large_spins_on_a_metal_on_dmrg(version):
    """The TASK spectrum of a spin 1 and a spin 1/2, on a metal and on a
    superconductor, against ED"""
    _skip(version)
    es = np.linspace(-1.2, 1.2, 61)
    for Delta in (0.0, 0.2):
        def chain(v):
            fc = ysr.spin_chain_on_metal(
                2, 3, site=[1], JK=0.8, Js=0.3, S=["1", "1/2"], Dz=[0.2, 0.],
                B=0.05, Delta=Delta, Lambda=2.5, itensor_version=v)
            fc.maxm, fc.nsweeps = 80, 20
            return fc
        a = ysr.get_stm_spectrum(chain("python"), es, delta=0.06, U=0.2,
                                 mode="ED", submode="CVM")[1]
        b = ysr.get_stm_spectrum(chain(version), es, delta=0.06, U=0.2,
                                 nkry=200)[1]
        assert b == pytest.approx(a, abs=2e-3*np.max(a))


@pytest.mark.parametrize("B", [0.05, 0.0])
def test_slopes_of_the_poles_with_a_pairing(B):
    """The derivatives of the levels with the mesh, which adaptive broadening
    reads, against finite differences on a chain with a pairing, on labels
    (a field) and on spin multiplets"""
    model = metalnrg.Metal(ysr.spin_chain_on_metal(
        1, 3, site=[0], JK=0.7, B=B, Delta=0.2, **METAL))
    eps, t = np.array([0.1, -0.05, 0.03]), np.array([0.6, 0.35])
    de, dt = np.array([0.02, 0.07, -0.04]), np.array([-0.3, 0.2])

    def shells(x, **kw):
        e, h = eps + x*de, t + x*dt
        start = metalnrg.start_shell(model, [e[0]])
        run = nrgspectral.iterate
        if B == 0.0:
            start, run = nrgsu2.multiplets(start), nrgsu2.iterate
        return run(start, e[1:], h, keep=None, delta=np.full(2, 0.2), **kw)
    d = shells(0.0, dz=(de[1:], dt), seed=[de[0]])[-1].d
    up, dn = shells(1e-5)[-1].e, shells(-1e-5)[-1].e
    ref = {lab: (up[lab] - dn[lab])/2e-5 for lab in up}
    top = max(np.max(np.abs(x)) for x in ref.values())
    for lab in ref:
        assert d[lab] == pytest.approx(ref[lab], abs=1e-5*top)


def test_the_line_of_a_superconductor_next_to_a_normal_metal():
    """A spin on a superconductor next to one on a normal metal, with Js = 0:
    its YSR line keeps its weight in a window around its energy. With the
    width of a level on a metal 0.3 of it was outside at the same b"""
    kw = dict(Lambda=4.0, mesh="zp", itensor_version="python")
    es = np.linspace(0.02, 0.06, 401)
    run = dict(submode="NRG", nz=1)
    one = ysr.spin_chain_on_metal(1, 4, site=[0], JK=0.4, Delta=0.06, **kw)
    (line,) = ysr.get_stm_spectrum(one, es, keep=800, return_poles=True,
                                   **run)[2]["subgap"]
    fc = ysr.spin_chain_on_metal(2, 4, site=[0, 1], JK=[0.2, 0.4], Js=0.0,
                                 Delta=[0.0, 0.06], **kw)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning) # a narrow line moves
        A = ysr.get_stm_spectrum(fc, es, imp=fc.impurities[1], keep=1000,
                                 b=0.2, adaptive=True, **run)[1]
    near = np.abs(es - line["omega"][-1]) < 0.15*line["omega"][-1]
    assert np.trapezoid(A[near], es[near]) == pytest.approx(
        line["weight"][-1], rel=0.12)


def test_two_spins_on_one_metal_that_do_not_talk():
    """Without a correlation between the two contacts (shared=0) each spin
    has the Kondo peak of one spin on its own metal. The cut of the states
    left an exchange between them, which split the whole peak"""
    es = np.concatenate([-np.logspace(-1, -6, 11), np.logspace(-6, -1, 11)])
    kw = dict(JK=0.15, Lambda=4.0, mesh="zp", z=0.2, itensor_version="python")
    run = dict(submode="NRG", head="exact", nz=1, b=0.6)
    one = ysr.spin_chain_on_metal(1, 4, site=[0], **kw)
    two = ysr.spin_chain_on_metal(2, 4, site=[0, 1], Js=0.0, shared=0.0, **kw)
    a = ysr.get_stm_spectrum(one, es, keep=500, **run)[1]
    b = ysr.get_stm_spectrum(two, es, keep=1000, **run)[1]
    assert b == pytest.approx(a, abs=0.25*np.max(a))


def _dense_states(fc):
    """The energies and a function that gives an operator in the eigenbasis,
    on the states of fc with one electron on every frozen spin site"""
    ed = fc.get_ED_obj()
    ix = np.arange(ed.get_hamiltonian().shape[0])
    for p in fc.penalized:
        n = np.real(ed.get_operator(fc.Nup[p] + fc.Ndn[p]).diagonal())
        ix = ix[np.abs(n[ix] - 1.0) < 1e-9]

    def dense(o):
        return ed.get_operator(o).tocsr()[ix][:, ix].toarray()
    E, V = np.linalg.eigh(dense(fc.hamiltonian))
    return E - E[0], lambda o: V.conj().T @ dense(o) @ V


BY_HAND = (np.array([0.1, -0.05, 0.03]), np.array([0.6, 0.35]))


@pytest.mark.parametrize("case", ["spins", "levels"])
def test_spin_spectra_and_thermodynamics_against_dense_ed(case):
    """The static susceptibilities of the spins and charges of a chain on
    two metals, or with an Anderson level, and its entropy, moment and
    specific heat, with every state kept, against the dense Hamiltonian"""
    T, run = 0.11, dict(T=0.11, nz=1, keep=None)
    if case == "spins":
        e, h = BY_HAND[0][:1], BY_HAND[1][:0]
        fc = ysr.spin_chain_on_metal(2, 1, site=[0, 1], JK=[0.6, 0.9], Js=0.3,
                                     S=["1", "1/2"], Dz=[0.2, 0.0], B=0.05,
                                     wilson=(e, h), **METAL)
    else:
        e, h = BY_HAND
        fc = ysr.anderson_spin_chain(2, 3, site=1, ed=-0.3, U=0.8, tD=0.35,
                                     Js=0.3, B=0.05, wilson=(e, h), **METAL)
    E, rotated = _dense_states(fc)
    p = np.exp(-E/T)
    p = p/np.sum(p)
    de = E[:, None] - E[None]
    same = np.abs(de) < 1e-9
    w = np.where(same, p[None]/T, (p[None] - p[:, None])/np.where(same, 1, de))

    def chi(a, b):
        return np.sum(w*a.conj()*b) - np.sum(p*np.diag(a).conj())*np.sum(p*np.diag(b))/T

    def check(ops, **kw):
        info = ysr.get_spin_spectrum(fc, [0.1, 0.4], **run, **kw)[2]
        for i, j in info["static"]:
            for comp in ("zz", "pm"):
                # the poles sit on bins of 200 per decade at T > 0
                assert info["static"][(i, j)][comp] == pytest.approx(
                    chi(ops[i][comp], ops[j][comp]).real, rel=8e-3, abs=1e-3)
        assert len(info["static"]) == len(ops)*(len(ops) + 1)//2
    check({i: dict(zz=rotated(fc.Sz[q]), pm=rotated(fc.Sx[q] + 1j*fc.Sy[q]))
           for i, q in enumerate(fc.spin_sites)})
    if case == "levels":
        q = fc.spin_sites[1]
        check({1: dict(zz=0.5*rotated(fc.Nup[q] + fc.Ndn[q]),
                       pm=rotated(fc.Cdagup[q]*fc.Cdagdn[q]))}, charge=True)
    else: # with a site more on each metal
        e, h = BY_HAND[0][:2], BY_HAND[1][:1]
        fc = ysr.spin_chain_on_metal(2, 2, site=[0, 1], JK=[0.6, 0.9], Js=0.3,
                                     S=["1", "1/2"], Dz=[0.2, 0.0], B=0.05,
                                     wilson=(e, h), **METAL)
        E, rotated = _dense_states(fc)
    # the whole system minus the metal alone, at the last shell
    r = metalnrg.shell_rows(metalnrg.Metal(fc), 0.0, None, None, 1.5)
    T = r["T"][-1]
    p = np.exp(-E/T)
    Z, p = np.sum(p), p/np.sum(p)
    m = rotated(sum(fc.Sz)).real
    m2 = np.sum(p*np.sum(m**2, axis=0)) - np.sum(p*np.diag(m))**2
    S = np.log(Z) + np.sum(p*E)/T
    C = (np.sum(p*E**2) - np.sum(p*E)**2)/T**2
    x = np.linalg.eigvalsh(np.diag(e) + np.diag(h, 1) + np.diag(h, -1))/T
    f, K = 1.0/(np.exp(x) + 1.0), len(fc.contacts) if case == "spins" else 1
    S = S + 2*K*np.sum(f*np.log(f) + (1 - f)*np.log(1 - f))
    C, m2 = C - 2*K*np.sum(x*x*f*(1 - f)), m2 - 0.5*K*np.sum(f*(1 - f))
    assert [r[k][-1] for k in ("S_imp", "Tchi_imp", "C_imp")] == (
        pytest.approx([S, m2, C], abs=1e-9))


def test_specific_heat_of_a_resonant_level():
    """A level with no repulsion on a flat band, against 2000 band levels, at
    Lambda = 2, where the cut of the shells took 0.33 of the specific heat"""
    gamma, M, T = 0.03, 2000, np.array([0.1, 0.03, 0.01])
    fc = ysr.anderson_spin_chain(1, 4, site=0, Js=0.0, ed=0.0, U=0.0,
                                 tD=np.sqrt(2*gamma/np.pi), Lambda=2.0,
                                 mesh="zp", itensor_version="python")
    band = (2*np.arange(M) + 1)/M - 1
    H = np.diag(np.append(band, 0.0))
    H[-1, :-1] = H[:-1, -1] = np.sqrt(2*gamma/(np.pi*M))

    def heat(e, T):
        x = e/(2*T)
        return 2*np.sum((x/np.cosh(np.clip(x, -300, 300)))**2)
    full = np.linalg.eigvalsh(H)
    exact = [heat(full, t) - heat(band, t) for t in T]
    r = ysr.get_impurity_thermodynamics(fc, T, nz=2, keep=800)
    assert r["C_imp"] == pytest.approx(np.array(exact), abs=0.03)


def test_free_spins_keep_their_entropy():
    """Without exchange to the metal a spin 1 and a spin 1/2 are free, also
    on a superconductor: ln 6, and the moment 2/3 + 1/4"""
    for Delta in (0.0, 0.05):
        fc = ysr.spin_chain_on_metal(2, 3, site=[0], JK=0.0, Js=0.0,
                                     S=["1", "1/2"], Delta=Delta, Lambda=4.0,
                                     itensor_version="python")
        r = ysr.get_impurity_thermodynamics(fc, [0.03, 0.01], nz=1, keep=900)
        assert r["S_imp"] == pytest.approx(np.log(6.0)*np.ones(2), abs=5e-3)
        assert r["Tchi_imp"] == pytest.approx((2/3 + 1/4)*np.ones(2),
                                              abs=5e-3)
        assert r["C_imp"] == pytest.approx(np.zeros(2), abs=5e-3)


def test_spin_spectra_of_a_chain_are_those_of_the_shell():
    """get_spin_spectrum of two spins 1/2 on one metal, at T = 0 and T > 0,
    is nrgspectral.spin_correlations"""
    es = np.logspace(-3, -0.5, 12)
    fc = ysr.spin_chain_on_metal(2, 4, site=1, JK=0.4, Js=0.1, Lambda=4.0,
                                 itensor_version="python")
    for T in (0.0, 0.01):
        a = ysr.get_spin_spectrum(fc, es, T=T, nz=1, keep=200, n_tail=24)[1]
        b = nrgspectral.spin_correlations(
            es, ns=2, site=1, JK=0.4, Js=0.1, T=T, nz=1, keep=200, n=24,
            bins_per_decade=200,
            Lambda=4.0, mesh=metalnrg.Metal(fc).mesh)[1]
        for k in b:
            assert a[k]["total"] == pytest.approx(
                b[k]["total"], abs=1e-6*np.max(np.abs(b[k]["total"])))


@pytest.mark.parametrize("Delta", [0.2, [0.2, -0.2]])
def test_spin_spectra_on_superconductors_against_dense_ed(Delta):
    """The static susceptibilities of two spins on superconducting leads in a
    field, with every state kept, against the dense Lehmann sums"""
    one = np.ndim(Delta) == 0
    fc = ysr.spin_chain_on_metal(2, 3 if one else 1,
                                 site=[0] if one else [0, 1], JK=0.8, Js=0.3,
                                 S=["1", "1/2"], Dz=[0.2, 0.0], B=0.05,
                                 Delta=Delta, wilson=tuple(
                                     x[:len(x) - 2*(not one)] for x in BY_HAND),
                                 **METAL)
    info = ysr.get_spin_spectrum(fc, [0.1, 0.4], nz=1, keep=None)[2]
    E, rotated = _dense_states(fc)
    assert E[1] > 1e-3
    ops = [dict(zz=rotated(fc.Sz[q]), pm=rotated(fc.Sx[q] + 1j*fc.Sy[q]))
           for q in fc.spin_sites]
    for i, j in info["static"]:
        for c in ("zz", "pm"):
            a, b = ops[i][c], ops[j][c]
            ref = np.sum((a[1:, 0].conj()*b[1:, 0] + a[0, 1:]*b[0, 1:].conj()
                          )/E[1:]).real
            assert info["static"][(i, j)][c] == pytest.approx(ref, abs=1e-8)


def test_the_spin_spectrum_on_a_superconductor_is_that_of_the_shell():
    """The pairing on every site against the rotated frame, two spins 1/2"""
    es = np.linspace(0.0, 0.5, 26)
    fc = ysr.spin_chain_on_metal(2, 4, site=[1], JK=0.4, Js=0.1, Delta=0.05,
                                 Lambda=4.0, itensor_version="python")
    a = ysr.get_spin_spectrum(fc, es, nz=1, keep=300, delta_sub=0.01)[1]
    b = nrgspectral.spin_correlations(
        es, ns=2, site=1, JK=0.4, Js=0.1, Delta=0.05, nz=1, keep=300,
        delta_sub=0.01, Lambda=4.0, mesh=metalnrg.Metal(fc).mesh)[1]
    for k in b:
        assert a[k]["total"] == pytest.approx(
            b[k]["total"], abs=0.02*np.max(np.abs(b[k]["total"])))


@pytest.mark.parametrize("tip", [0, 1])
def test_the_anomalous_spectrum_against_dense_ed(tip):
    """The two spectra whose difference is the anomalous one, with every
    state kept, between two superconductors of opposite sign in a field"""
    fc = ysr.spin_chain_on_metal(2, 1, site=[0, 1], JK=[0.8, 0.5], Js=0.3,
                                 B=0.05, Delta=[0.2, -0.1], **METAL)
    model = metalnrg.Metal(fc)
    model.hand = fc.lead_chains
    E, rotated = _dense_states(fc)
    up, dn = (rotated(X) for X in ysr.tunneling_operators(
        fc, imp=fc.impurities[tip], U=0.3))
    F = np.zeros(len(ZS), dtype=complex)
    for a, b, sign in ((up, dn, 1), (dn, up, -1)):
        F += sign*resolvent(E, a[:, 0]*b[0])
        F += sign*resolvent(-E, a[0]*b[:, 0])
    out = 0.0
    for sign in (1, -1):
        r = metalnrg.exact_poles(model, 0.0, tip=tip, keep=None, U=0.3,
                                 bins_per_decade=None, pair=sign)
        out = out + 0.25*sign*resolvent(r.omega, r.weight)
    assert np.max(np.abs(F)) > 1e-2
    assert out == pytest.approx(F, abs=1e-10)


def test_the_anomalous_spectrum_of_a_bare_superconductor():
    """Without exchange it is Delta/w of dI/dV in the continuum, times the
    sign of the singlet: a pair through the spin has -3/4 for U^2"""
    es = np.array([-0.2, -0.12, 0.12, 0.2, 0.3])
    fc = ysr.spin_chain_on_metal(1, 4, site=[0], JK=0.0, Delta=0.05, Lambda=4.0,
                                 mesh="zp", itensor_version="python")
    kw = dict(U=1.0, nz=4, keep=300)
    A = ysr.get_stm_spectrum(fc, es, submode="NRG", **kw)[1]
    F = ysr.get_anomalous_spectrum(fc, es, **kw)[1]
    assert np.abs(F) == pytest.approx(
        0.05/np.abs(es)*A*(1 - 0.75)/(1 + 0.75), rel=0.05)
    assert F[0]*F[-1] < 0


def test_the_cut_of_two_baths_is_checked():
    """A free dimer on two metals at a small keep is far from its
    single-particle problem on the same chains, and the default check of the
    cut says so"""
    st = shared.cluster(shared.FREE)
    es = np.geomspace(1e-3, 0.5, 20)
    es = np.concatenate([-es, es])
    G = (shared.GAMMA, shared.GAMMA)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        info = nrgspectral.impurity_didv(
            es, st, G, 0.0, nz=1, b=0.6, n=8, D=shared.D, mesh="zp",
            Lambda=shared.LAMBDA, keep=400)[2]
    r, = info["results"]
    A = info["A_z"]["o0_up"][0]
    poles = shared.single_particle(r, [(1., 0.), (0., 1.)], 0)
    exact = info["spin_factor"]["o0_up"]*nrgspectral.curve(
        es, *poles, omega_N=r.omega_n[-1], b=0.6)
    assert np.max(np.abs(A - exact)) > 0.1*np.max(exact)
    assert info["keep_change"]["o0_up"] > 0.05
    assert any(issubclass(x.category, RuntimeWarning) for x in w)
