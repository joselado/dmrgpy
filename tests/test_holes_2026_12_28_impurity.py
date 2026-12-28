"""Impurities on metals and superconductors: the transverse anisotropy and
the Dzyaloshinskii-Moriya coupling of the builders of ysr, and what the exact
NRG answers with them, against dense matrices."""

import warnings

import numpy as np
import pytest

from dmrgpy import cppext, kondocloud, nrgmps, ysr
from dmrgpy.ysrtk import metalnrg

from test_audit_2026_12_27_nrg import curves, level_chain, resonant_level
from test_holes_2026_12_25_imp import dense_resolvent, resolvent
from test_holes_2026_12_27_imp import BY_HAND, METAL, _dense_states

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")


def _skip(version):
    if version == 3 and not cppext.available(3):
        pytest.skip("no v3 extension")


def _spin(s2):
    m = 0.5*s2 - np.arange(s2 + 1)
    p = np.diag(np.sqrt(0.5*s2*(0.5*s2 + 1) - m[1:]*(m[1:] + 1)), 1)
    return [(p + p.T)/2, (p - p.T)/2j, np.diag(m)]


def spin_levels(s2, Js, Dz, E, DM, B):
    """The levels of a chain of spins s2 = 2S, from Kronecker products"""
    d = [x + 1 for x in s2]
    S = [[np.kron(np.kron(np.eye(int(np.prod(d[:i]))), o),
                  np.eye(int(np.prod(d[i+1:])))) for o in _spin(x)]
         for i, x in enumerate(s2)]
    H = 0
    for (x, y, z), a, b in zip(S, Dz, E):
        H = H + B*z + a*z @ z + b*(x @ x - y @ y)
    for a, b, v in zip(S, S[1:], DM):
        H = H + Js*sum(x @ y for x, y in zip(a, b))
        H = H + sum(v[k]*(a[k-2] @ b[k-1] - a[k-1] @ b[k-2])
                    for k in range(3))
    return np.linalg.eigvalsh(H)


SPINS = {
    "E and three vectors": (["1", "1/2", "3/2"], [0.2, 0.0, 0.1],
                            [0.05, 0.0, -0.04],
                            [[0.1, 0.2, 0.05], [0.0, 0.07, -0.1]]),
    "along z": (["1/2"]*3, [0.0]*3, [0.0]*3, 0.15),
    "one vector": (["1/2"]*3, [0.0]*3, [0.0]*3, [0.1, 0.0, 0.2]),
}


@pytest.mark.parametrize("version", ["python", 3])
@pytest.mark.parametrize("case", SPINS)
def test_the_spins_alone_against_dense_matrices(case, version):
    """Without exchange with the metal the ground energy of the chain is that
    of the spins, on ED and on DMRG"""
    _skip(version)
    S, Dz, E, DM = SPINS[case]
    fc = ysr.spin_chain_on_metal(3, 1, JK=0.0, Js=0.3, S=S, Dz=Dz, E=E, DM=DM,
                                 B=0.07, wilson=([0.4], []),
                                 itensor_version=version)
    v = np.broadcast_to(DM if np.ndim(DM) else [0.0, 0.0, DM], (2, 3))
    ref = spin_levels([ysr.two_spin(x) for x in S], 0.3, Dz, E, v, 0.07)[0]
    assert fc.gs_energy(mode="ED") == pytest.approx(ref, abs=1e-9)
    assert fc.gs_energy(mode="DMRG") == pytest.approx(ref, abs=1e-6)


CHAINS = {
    # name: the chain, the contact under the tip, T
    "E": (dict(ns=2, n=2, site=[1], JK=0.7, S=["1", "3/2"], Dz=[0.2, 0.1],
               E=[0.05, 0.12], B=0.05), 0, 0.06),
    "E and a gap": (dict(ns=2, n=2, site=[1], JK=0.7, S=["1", "3/2"],
                         E=[0.05, 0.12], B=0.03, Delta=0.2), 0, 0.0),
    "DM": (dict(ns=2, n=1, site=[0, 1], JK=[0.6, 0.9], S=["1", "1/2"],
                DM=0.25, Dz=[0.2, 0.0], B=0.05), 1, 0.06),
    "E on one spin and DM": (dict(ns=3, n=1, site=[0, 2], JK=[0.6, 0.9],
                                  S=["1/2", "1", "1/2"], E=[0.0, 0.1, 0.0],
                                  DM=[[0, 0, 0.2], [0, 0, -0.3]],
                                  Delta=[0.2, -0.1]), 1, 0.0),
}


@pytest.mark.parametrize("case", CHAINS)
def test_the_exact_nrg_with_spin_orbit_coupling_against_dense_ed(case):
    """dI/dV with every state kept"""
    kw, tip, T = CHAINS[case]
    fc = ysr.spin_chain_on_metal(Js=0.3, **kw, **METAL)
    model = metalnrg.Metal(fc)
    model.hand = fc.lead_chains
    r = metalnrg.exact_poles(model, 0.0, tip=tip, keep=None, T=T, U=0.2,
                             bins_per_decade=None)
    ref = dense_resolvent(fc, fc.impurities[tip], T, U=0.2)
    assert np.max(np.abs(resolvent(r.omega, r.weight) - ref)) \
        < 1e-10*np.max(np.abs(ref))


@pytest.mark.parametrize("Delta, T", [(0.0, 0.11), ([0.2, 0.2], 0.0),
                                      ([0.2, -0.1], 0.11)])
def test_spin_spectra_with_spin_orbit_coupling_against_dense_ed(Delta, T):
    """The static susceptibilities of two spins with a DM coupling between
    them: those of two different spins are complex"""
    e, h = BY_HAND[0][:1], BY_HAND[1][:0]
    fc = ysr.spin_chain_on_metal(2, 1, site=[0, 1], JK=[0.6, 0.9], Js=0.3,
                                 S=["1", "1/2"], E=[0.15, 0.0], DM=0.25,
                                 B=0.05, Delta=Delta, wilson=(e, h), **METAL)
    E, rotated = _dense_states(fc)
    if T:
        p = np.exp(-E/T)/np.sum(np.exp(-E/T))
    else:
        assert E[1] > 1e-3
        p = np.where(np.arange(len(E)) == 0, 1.0, 0.0)
    de = E[:, None] - E[None]
    same = np.abs(de) < 1e-9
    w = np.where(same, p[None]/T if T else 0.0,
                 (p[None] - p[:, None])/np.where(same, 1, de))
    ops = [dict(zz=rotated(fc.Sz[q]), pm=rotated(fc.Sx[q] + 1j*fc.Sy[q]))
           for q in fc.spin_sites]
    info = ysr.get_spin_spectrum(fc, [0.1, 0.4], T=T, nz=1, keep=None)[2]
    for i, j in info["static"]:
        for c in ("zz", "pm"):
            a, b = ops[i][c], ops[j][c]
            ref = np.sum(w*a.conj()*b)
            if T:
                ref -= (np.sum(p*np.diag(a).conj())*np.sum(p*np.diag(b)))/T
            assert info["static"][(i, j)][c] == pytest.approx(
                ref, rel=8e-3 if T else 1e-7, abs=1e-3 if T else 1e-8)
    assert abs(np.imag(info["static"][0, 1]["pm"])) > 0.05


@pytest.mark.parametrize("kw", [dict(DM=0.25, B=0.05), dict(E=[0.15, 0.0])])
def test_thermodynamics_with_spin_orbit_coupling_against_dense_ed(kw):
    """The whole system minus the metal alone, with every state kept"""
    e, h = BY_HAND[0][:2], BY_HAND[1][:1]
    fc = ysr.spin_chain_on_metal(2, 2, site=[0, 1], JK=[0.6, 0.9], Js=0.3,
                                 S=["1", "1/2"], wilson=(e, h), **kw, **METAL)
    E, rotated = _dense_states(fc)
    r = metalnrg.shell_rows(metalnrg.Metal(fc), 0.0, None, None, 1.5)
    T = r["T"][-1]
    p = np.exp(-E/T)
    Z, p = np.sum(p), p/np.sum(p)
    S = np.log(Z) + np.sum(p*E)/T
    C = (np.sum(p*E**2) - np.sum(p*E)**2)/T**2
    x = np.linalg.eigvalsh(np.diag(e) + np.diag(h, 1) + np.diag(h, -1))/T
    f = 1.0/(np.exp(x) + 1.0)
    S = S + 4*np.sum(f*np.log(f) + (1 - f)*np.log(1 - f))
    C = C - 4*np.sum(x*x*f*(1 - f))
    assert [r[k][-1] for k in ("S_imp", "C_imp")] == (
        pytest.approx([S, C], abs=1e-9))
    if "DM" in kw:
        m = rotated(sum(fc.Sz))
        m2 = np.sum(p*np.sum(np.abs(m)**2, axis=0)) - abs(
            np.sum(p*np.diag(m)))**2 - np.sum(f*(1 - f))
        assert r["Tchi_imp"][-1] == pytest.approx(m2, abs=1e-9)


def test_the_spin_on_a_superconductor_at_low_temperature():
    """With states cut, the static susceptibility of a screened spin below
    the energy of its first excitation is that of T = 0, which is summed
    from other poles"""
    fc = ysr.kondo_chain(4, J=0.8, Delta=0.05, Lambda=4.0, mesh="zp",
                         itensor_version="python")
    a, b = (ysr.get_spin_spectrum(fc, [0.1], nz=1, keep=200, T=T)[2]
            for T in (0.0, 0.002))
    assert min(a["E_sub"]) > 0.02
    assert b["static"][0, 0]["zz"] == pytest.approx(
        a["static"][0, 0]["zz"], rel=0.01)


@pytest.mark.parametrize("B", [0.0, 0.05])
def test_the_charge_of_a_level_on_a_superconductor_against_dense_ed(B):
    """The static susceptibilities of (n - 1)/2 and of c^dag_up c^dag_dn,
    whose mean is the pair amplitude of the level"""
    fc = ysr.anderson_spin_chain(1, 3, site=[0], ed=-0.2, U=0.5, tD=0.35, B=B,
                                 Delta=0.2, wilson=BY_HAND, **METAL)
    info = ysr.get_spin_spectrum(fc, [0.1, 0.4], nz=1, keep=None,
                                 charge=True)[2]
    E, rotated = _dense_states(fc)
    assert E[1] > 1e-3
    q = fc.spin_sites[0]
    ops = dict(zz=rotated(0.5*(fc.Nup[q] + fc.Ndn[q])),
               pm=rotated(fc.Cdagup[q]*fc.Cdagdn[q]))
    for c, a in ops.items():
        ref = np.sum((abs(a[1:, 0])**2 + abs(a[0, 1:])**2)/E[1:])
        assert info["static"][0, 0][c] == pytest.approx(ref, abs=1e-8)
    assert abs(info["means"][0]) == pytest.approx(abs(ops["pm"][0, 0]),
                                                  abs=1e-8)
    assert abs(ops["pm"][0, 0]) > 0.05


def test_the_nrg_does_not_answer_for_another_hamiltonian():
    """A term added by hand is not in the record that the NRG reads"""
    fc = ysr.spin_chain_on_metal(2, 3, JK=0.4, Js=0.05, S=1, Lambda=4.0,
                                 itensor_version="python")
    fc.set_hamiltonian(fc.hamiltonian + 0.2*fc.Sz[0])
    for run in (lambda: ysr.get_spin_spectrum(fc, [0.01], nz=1, keep=100),
                lambda: ysr.get_impurity_thermodynamics(fc, [0.01], nz=1,
                                                        keep=100)):
        with pytest.raises(ValueError):
            run()


def test_the_nrg_of_a_short_chain():
    """The metal of the NRG is continued beyond the sites of fc, so dI/dV of
    a chain too short for a DMRG head is that of a longer one with it"""
    es = np.array([-0.1, 0.01, 0.05])
    kw = dict(J=0.5, Lambda=4.0, mesh="zp", itensor_version="python")
    long = ysr.kondo_chain(8, **kw)
    long.maxm, long.nsweeps = 40, 8
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        a = ysr.get_stm_spectrum(long, es, submode="NRG", keep=150)[1]
        b = ysr.get_stm_spectrum(ysr.kondo_chain(4, **kw), es, submode="NRG",
                                 keep=150)[1]
    assert b == pytest.approx(a, rel=0.05)


@pytest.mark.parametrize("version", ["python", 3])
@pytest.mark.parametrize("Delta", [0.0, 0.2])
def test_spin_orbit_coupling_on_dmrg(version, Delta):
    """dI/dV by TASK against ED, and on a superconductor the lowest state of
    each fermion parity, the sectors that are left"""
    _skip(version)
    es = np.linspace(-1.2, 1.2, 25)

    def chain(v):
        fc = ysr.spin_chain_on_metal(
            2, 3, site=[1], JK=0.8, Js=0.3, S=["1", "1/2"], Dz=[0.2, 0.0],
            E=[0.12, 0.0], DM=[0.15, 0.1, 0.2], B=0.05, Delta=Delta,
            Lambda=2.5, itensor_version=v)
        fc.maxm, fc.nsweeps = 80, 16
        return fc
    a = ysr.get_stm_spectrum(chain("python"), es, delta=0.06, U=0.2,
                             mode="ED", submode="CVM")[1]
    b = ysr.get_stm_spectrum(chain(version), es, delta=0.06, U=0.2,
                             nkry=200)[1]
    assert b == pytest.approx(a, abs=1e-6*np.max(a))
    if Delta:
        ref = ysr.subgap_energies(chain("python"), mode="ED")["sectors"]
        c = chain("python")
        assert min(ref.values()) == pytest.approx(c.gs_energy(mode="ED"),
                                                  abs=1e-9)
        out = ysr.subgap_energies(chain(version))["sectors"]
        assert out == pytest.approx(ref, abs=1e-7)


def test_thermodynamics_up_to_the_bandwidth():
    """A broad resonant level at T of the order of the bandwidth, where a few
    sites hold the whole curve, against free fermions"""
    Ts = np.array([2.0, 1.0, 0.5, 0.37])
    r = ysr.get_impurity_thermodynamics(level_chain(0.3, 0.1), Ts, keep=400)
    err = np.abs(curves(r) - resonant_level(0.3, 0.1, Ts))
    assert np.max(err) < 3e-3


def test_the_ringing_of_finite_chains_is_in_the_error():
    """A broad level at T of 0.1 to 0.3 D on two twists with few states, where
    the longer chains have states cut and do not show the error"""
    Ts = np.geomspace(0.28, 0.1, 8)
    with pytest.warns(RuntimeWarning):
        r = ysr.get_impurity_thermodynamics(level_chain(0.3, 0.1), Ts, nz=2,
                                            keep=500)
    err = np.max(np.abs(curves(r) - resonant_level(0.3, 0.1, Ts)))
    assert err > 0.03 # what the estimate has to see
    assert np.max(r["mesh_error"]["C_imp"]) > err/2.5


@pytest.mark.parametrize("nz, size", [(1, 0.1), (2, 0.01)])
def test_the_oscillation_of_the_mesh_is_in_the_error_at_high_t(nz, size):
    """One or two twists at Lambda = 4 and T of the order of the bandwidth"""
    Ts = np.array([0.6, 0.35, 0.2])
    fc = ysr.anderson_spin_chain(1, 4, site=0, Js=0.0, ed=0.1, U=0.0,
                                 tD=np.sqrt(0.6/np.pi), mesh="zp", Lambda=4.0,
                                 itensor_version="python")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        r = ysr.get_impurity_thermodynamics(fc, Ts, nz=nz, keep=300)
    err = np.max(np.abs(curves(r) - resonant_level(0.3, 0.1, Ts)))
    assert err > size
    assert np.max(r["mesh_error"]["C_imp"]) > err/2


@pytest.mark.parametrize("version, mode", [("python", "ED"),
                                           ("python", "DMRG"), (3, "DMRG")])
def test_the_cloud_at_a_temperature_of_free_fermions(version, mode):
    """The spin correlations of a level at U = 0 in a field, on a lead with
    complex hoppings, by Wick's theorem at a temperature"""
    _skip(version)
    L, T, B, ed, G = 3, 0.3, 0.1, -0.2, 0.5 # no state is cut at maxm = 60
    fc = kondocloud.anderson_lead(L, ed=ed, U=0.0, Gamma=G, B=B,
                                  itensor_version=version)
    fc.maxm, fc.cutoff = 60, 1e-12
    h = np.diag([ed] + [0.0]*(L - 1)).astype(complex)
    H = ed*(fc.Nup[0] + fc.Ndn[0]) + B*fc.Sz[0]
    for i in range(L - 1):
        t = -(np.sqrt(G) if i == 0 else 1.0)*np.exp(0.7j*(-1)**i)
        h[i, i+1], h[i+1, i] = t, np.conj(t)
        H = H + t*(fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagdn[i]*fc.Cdn[i+1])
        H = H + np.conj(t)*(fc.Cdagup[i+1]*fc.Cup[i]
                            + fc.Cdagdn[i+1]*fc.Cdn[i])
    fc.set_hamiltonian(H)
    g = [] # <c^dag_i c_j> of each spin
    for s in (0.5, -0.5):
        e, v = np.linalg.eigh(h + np.diag([s*B] + [0.0]*(L - 1)))
        g.append((v.conj()/(1.0 + np.exp(e/T))) @ v.T)
    pair = lambda a, b: np.real(a[0]*(np.eye(L) - b.T)[0]) # <a^+ b b^+ a>
    m = 0.5*np.real(np.diag(g[0]) - np.diag(g[1]))
    zz = m[0]*m + 0.25*(pair(g[0], g[0]) + pair(g[1], g[1]))
    dot = zz + 0.5*(pair(g[0], g[1]) + pair(g[1], g[0]))
    r = fc.get_kondo_cloud(T=T, mode=mode)
    tol = 1e-10 if mode == "ED" else 2e-5 # the anneal of the thermal state
    assert np.allclose(r["SdSi"], dot[1:], atol=tol)
    assert r["SdSd"] == pytest.approx(dot[0], abs=tol)
    s = fc.get_kondo_screening(T=T, mode=mode)
    assert np.allclose(s["M_n"], 4*zz[1:], atol=4*tol)
    assert s["M_imp"] == pytest.approx(4*zz[0], abs=4*tol)


def test_the_cloud_at_a_temperature_of_a_local_moment():
    """A spin 1 with an easy plane on a Wilson chain, against dense matrices"""
    T = 0.15
    fc = ysr.kondo_chain(2, J=0.6, S="1", Dz=0.1, Lambda=2.5,
                         itensor_version="python")
    fc.maxm, fc.cutoff = 60, 1e-12
    E, rotated = _dense_states(fc)
    p = np.exp(-(E - E[0])/T)
    p /= np.sum(p)
    r = fc.get_kondo_cloud(T=T)
    imps = fc.impurity
    ref = [np.real(p @ np.diag(rotated(kondocloud._dot(fc, imps, i))))
           for i in fc.channels[0] if i not in imps]
    assert np.allclose(r["SdSi"], ref, atol=1e-5) and abs(ref[0]) > 0.05
    assert r["sum_rule"] > 0.05 # the moment is not screened at this T


def test_a_ferromagnetic_bond_without_spin_orbit_coupling():
    """Js < 0 and a DM coupling on one of two bonds: the ground state is close
    to a ferromagnet, so the transverse response of the two spins on the other
    bond is positive. Two of them on one metal are allowed there"""
    fc = ysr.spin_chain_on_metal(3, 1, site=[0, 2], JK=[0.6, 0.9], Js=-0.3,
                                 DM=[[0, 0, 0.2], [0, 0, 0]], B=0.05,
                                 wilson=([0.1], []), **METAL)
    T = 0.11
    E, rotated = _dense_states(fc)
    p = np.exp(-E/T)/np.sum(np.exp(-E/T))
    de = E[:, None] - E[None]
    same = np.abs(de) < 1e-9
    w = np.where(same, p[None]/T, (p[None] - p[:, None])/np.where(same, 1, de))
    a, b = (rotated(fc.Sx[q] + 1j*fc.Sy[q]) for q in fc.spin_sites[1:])
    ref = np.sum(w*a.conj()*b)
    info = ysr.get_spin_spectrum(fc, [0.1], T=T, nz=1, keep=None)[2]
    assert np.real(ref) > 0.5
    assert info["static"][1, 2]["pm"] == pytest.approx(ref, rel=8e-3)
    metalnrg.Metal(ysr.spin_chain_on_metal(
        3, 2, site=[1, 2], shared=0.3, Js=-0.3, DM=[[0, 0, 0.1], [0, 0, 0]],
        **METAL))


def test_a_free_moment_with_a_transverse_anisotropy():
    """Dz = E is the uniaxial anisotropy -2E along y, and the Kramers doublet
    of a spin 3/2 is still free at T = 0. Rounding split it, and no moment
    was left in info["curie"]"""
    out = []
    for kw in (dict(Dz=0.05, E=0.05), dict(Dz=-0.1)):
        fc = ysr.kondo_chain(5, J=0.1, S="3/2", Lambda=4.0, mesh="zp",
                             itensor_version="python", **kw)
        with pytest.warns(RuntimeWarning): # the free moment
            info = ysr.get_spin_spectrum(fc, [0.1], nz=1, keep=250)[2]
        c = info["curie"][0, 0]
        out.append(c["zz"] + c["pm"])
    assert out[0] == pytest.approx(out[1], rel=1e-6)
    assert out[1] > 1.0


def test_a_twin_chain_does_not_lose_a_spin_or_a_gap():
    """twin_chain rebuilt a spin 1 with Dz and E, and a gapped metal, as
    spins 1/2 on a normal metal"""
    for kw in (dict(S=["1", "1/2"], E=[0.1, 0.0]), dict(Delta=0.1)):
        with pytest.raises(ValueError):
            nrgmps.twin_chain(ysr.spin_chain_on_metal(
                2, 3, site=[1], itensor_version="python", **kw), 0.3)


def test_thermodynamics_at_high_temperature_with_a_transverse_anisotropy():
    """Dz = E is the uniaxial anisotropy -2E along y: the same entropy and
    specific heat, also above the shells (T > 0.35 D was refused with E)"""
    out = []
    for kw in (dict(Dz=0.1, E=0.1), dict(Dz=-0.2)):
        fc = ysr.kondo_chain(4, J=0.4, S="1", Lambda=3.0, mesh="zp",
                             itensor_version="python", **kw)
        r = _quiet_thermo(fc, [1.5, 0.45], nz=1, keep=200)
        out.append([r["S_imp"], r["C_imp"]])
    assert np.array(out[0]) == pytest.approx(np.array(out[1]), abs=1e-6)


def test_thermodynamics_at_high_temperature_of_a_large_impurity():
    """Two spins 1 with a metal each: every T is answered, with ln 9 far
    above D and a warned error next to the end of the shells"""
    fc = ysr.spin_chain_on_metal(2, 3, site=[0, 1], JK=0.8, Js=0.3, S=1,
                                 Lambda=3.0, mesh="zp",
                                 itensor_version="python")
    with pytest.warns(RuntimeWarning, match="leave an error"):
        r = ysr.get_impurity_thermodynamics(fc, [30.0, 0.45], nz=1, keep=100)
    assert r["S_imp"][0] == pytest.approx(np.log(9.0), abs=2e-3)
    assert r["mesh_error"]["C_imp"][1] > 0.1


def _quiet_thermo(fc, T, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return ysr.get_impurity_thermodynamics(fc, T, **kwargs)
