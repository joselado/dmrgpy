"""Regressions of the hole hunt of 2026-12-10 over the Kondo machinery.

- ysr.get_stm_spectrum reads the mark of a set_gs() state only from a
  current ED object, so after restart() or set_hamiltonian() its first ED
  call averages the ground level again.
- get_kondo_screening returns zeros, with a warning, when H conserves the
  charge of the impurity orbitals and the state holds a number of
  electrons there other than one; a tiny but genuine single occupancy is
  still normalized.
- get_kondo_cloud sums the spins of an impurity of several sites, and its
  connected form checks the sum rule in an eigenstate of the total Sz.
- the e_cut check of leading_log_dIdV takes the error at second order in
  Jrho_s, which sees a dropped state two spin flips from the occupied
  ones; the returned dI/dV does not change.
"""
import copy
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, kondocloud, kondoscreening, wilsonchain, ysr


def _backend(version):
    marks = ()
    if version in (2, 3):
        marks = pytest.mark.skipif(not cppext.available(version),
            reason="needs the compiled itensor_version=%d extension" % version)
    return pytest.param(version, id=str(version), marks=marks)


# --- ysr.get_stm_spectrum after set_gs and then a new Hamiltonian ---------

ES = np.linspace(-1.2, 1.2, 13)
STM = dict(mode="ED", submode="CVM", delta=0.06)


def _two_spins_on_metal():
    """A doubly degenerate ED ground level whose states give STM
    spectra up to 0.67 of the peak apart."""
    return ysr.spin_chain_on_metal(3, 2, site=[0, 2], Js=0.5, JK=2.0,
                                   Delta=0.3, Upen=6.0)


@pytest.fixture(scope="module")
def stm_reference():
    """The average over the level, and the states of the level whose own
    spectrum lies farthest from it. ED returns the level in any basis,
    and a spectrum is linear in the density matrix of the level, so of the
    six poles of its Bloch sphere one is at least 1/sqrt(3) of the largest
    distance away."""
    fc = _two_spins_on_metal()
    imp = fc.impurities[0]
    m0, m1 = ysr._ed_ground_level(fc)
    def alone(wf):
        c = copy.deepcopy(fc)
        c.set_gs(wf)
        return ysr.get_stm_spectrum(c, ES, imp=imp, ground_level=False, **STM)[1]
    avg = 0.5*(alone(m0) + alone(m1))
    peak = np.max(np.abs(avg))
    poles = [m0, m1, m0 + m1, m0 - m1, m0 + 1j*m1, m0 - 1j*m1]
    off = [np.max(np.abs(alone(wf) - avg)) for wf in poles]
    order = np.argsort(off)[::-1]
    assert off[order[0]] > 0.1*peak
    return fc, imp, [poles[order[0]], poles[order[1]]], avg, peak


@pytest.mark.parametrize("how", ["restart", "set_hamiltonian",
                                 "set_hamiltonian_warm"])
def test_stm_spectrum_averages_the_level_after_a_new_hamiltonian(stm_reference, how):
    fc, imp, members, avg, peak = stm_reference
    for wf in members: # the stale mark of either member
        c = copy.deepcopy(fc)
        c.set_gs(wf)
        if how == "restart":
            c.restart()
        elif how == "set_hamiltonian":
            c.set_hamiltonian(c.hamiltonian)
        else:
            c.set_hamiltonian(c.hamiltonian, restart=False)
        first = ysr.get_stm_spectrum(c, ES, imp=imp, **STM)[1]
        assert np.max(np.abs(first - avg)) < 1e-9*peak


def test_stm_spectrum_still_measures_a_state_set_on_the_current_hamiltonian(stm_reference):
    fc, imp, members, avg, peak = stm_reference
    c = copy.deepcopy(fc)
    c.set_gs(members[0])
    got = ysr.get_stm_spectrum(c, ES, imp=imp, **STM)[1]
    alone = ysr.get_stm_spectrum(c, ES, imp=imp, ground_level=False, **STM)[1]
    assert np.max(np.abs(got - alone)) < 1e-9*peak
    assert np.max(np.abs(got - avg)) > 0.1*peak


# --- get_kondo_screening on a charge-frozen impurity ---------------------

def _frozen(version):
    """Two impurity sites of one electron each (an S=1 Kondo impurity):
    no term of H moves charge on them, so the single occupancy of the
    pair is exactly zero."""
    fc = ysr.kondo_chain(4, J=0.4, Lambda=2.0, S="1",
                         itensor_version=(3 if version == "ED" else version))
    fc.maxm, fc.nsweeps = 64, 12
    return fc


@pytest.mark.parametrize("version", ["ED", _backend("python"), _backend(3)])
def test_screening_of_a_frozen_charge_is_zero_and_warns(version):
    mode = "ED" if version == "ED" else "DMRG"
    for seed in (1, 2):
        np.random.seed(seed)
        fc = _frozen(version)
        assert kondoscreening._impurity_charge_frozen(fc, fc.impurity, mode) == 2
        with pytest.warns(RuntimeWarning, match="no single occupancy"):
            r = fc.get_kondo_screening(mode=mode)
        assert np.all(r["schmidt"] == 0.0) and np.all(r["rho"] == 0.0)
        assert np.allclose(r["M_imp"], 1.0, atol=1e-6) # one electron per site
        if version == "ED":
            break


@pytest.mark.parametrize("tD,warns", [(0.0, True), (1e-9, False), (0.2, False)])
def test_screening_reads_the_charge_from_h_not_from_the_weight(tD, warns):
    """A level held at two electrons: decoupled (tD=0) it has no single
    occupancy at all; at tD=1e-9 its weight is 1.8e-19 and genuine, and
    the block is normalized as at tD=0.2."""
    fc = wilsonchain.anderson_chain(3, ed=-3.0, U=1.0, tD=tD, Lambda=2.0)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        r = fc.get_kondo_screening(mode="ED")
    said = any("no single occupancy" in str(x.message) for x in w)
    assert said == warns
    if warns:
        assert np.all(r["schmidt"] == 0.0)
    else:
        assert np.sum(r["schmidt"]**2) == pytest.approx(1.0, abs=1e-8)


def test_screening_of_a_singly_occupied_frozen_level_is_unchanged():
    """H conserves the charge of the dot and the dot holds one electron:
    the block is read as before, two equal Schmidt values at zero field."""
    fc = wilsonchain.anderson_chain(3, ed=-0.5, U=1.0, tD=0.0, Lambda=2.0, B=0.0)
    assert kondoscreening._impurity_charge_frozen(fc, fc.impurity, "ED") is None
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        r = fc.get_kondo_screening(mode="ED")
    assert np.sum(r["schmidt"]**2) == pytest.approx(1.0, abs=1e-10)


# --- get_kondo_cloud on an impurity of several sites ---------------------

def _ed_cloud_by_hand(fc, imps, lead):
    """The connected zz cloud of the summed impurity spin, from ED vevs"""
    v = lambda op: np.real(fc.vev(op, mode="ED"))
    Sd = fc.Sz[imps[0]]
    for a in imps[1:]:
        Sd = Sd + fc.Sz[a]
    sd = v(Sd)
    mu = v(Sd*Sd) - sd**2
    corr = np.array([v(Sd*fc.Sz[i]) - sd*v(fc.Sz[i]) for i in lead])
    return mu, 1.0 + np.concatenate([[0.0], np.cumsum(corr)])/mu


def test_cloud_of_a_spin_one_impurity_sums_both_sites():
    """kondo_chain(S=1) in a field: the ground state is an eigenstate of
    the total Sz, so the connected Sigma closes at the end of the chain
    for the summed spin (it was 0.119 for site 0 alone)."""
    fc = ysr.kondo_chain(5, J=0.4, Lambda=2.0, S="1", B=0.05)
    assert fc.impurity == [0, 1]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        r = fc.get_kondo_cloud(mode="ED", connected=True)
    mu, sigma = _ed_cloud_by_hand(fc, [0, 1], fc.channels[0])
    assert r["mu"] == pytest.approx(mu, abs=1e-12)
    assert np.max(np.abs(r["Sigma"] - sigma)) < 1e-10
    assert abs(r["sum_rule"]) < 1e-10
    assert r["nd"] == pytest.approx(2.0, abs=1e-10)
    # one site alone misses its correlation with the other, and the
    # connected check now says so
    with pytest.warns(UserWarning, match="do not cover every orbital"):
        one = fc.get_kondo_cloud(mode="ED", connected=True, imp=0)
    assert abs(one["sum_rule"]) > 0.05


@pytest.mark.parametrize("version", [_backend("python"), _backend(3)])
def test_cloud_of_a_spin_one_impurity_dmrg_against_ed(version):
    for seed in (1, 2):
        np.random.seed(seed)
        fc = ysr.kondo_chain(5, J=0.4, Lambda=2.0, S="1", B=0.05,
                             itensor_version=version)
        fc.maxm, fc.nsweeps, fc.cutoff = 64, 16, 1e-12
        ed = fc.get_kondo_cloud(mode="ED", connected=True)
        dm = fc.get_kondo_cloud(connected=True)
        assert np.max(np.abs(dm["Sigma"] - ed["Sigma"])) < 1e-5
        assert abs(dm["sum_rule"]) < 1e-5


def test_cloud_of_a_spin_chain_on_metal_sums_its_spins():
    fc = ysr.spin_chain_on_metal(2, 5, JK=0.4, Js=0.3, Lambda=2.0, B=0.05)
    r = fc.get_kondo_cloud(mode="ED", connected=True)
    mu, sigma = _ed_cloud_by_hand(fc, list(fc.impurity), fc.channels[0])
    assert np.max(np.abs(r["Sigma"] - sigma)) < 1e-10
    assert abs(r["sum_rule"]) < 1e-10


def test_cloud_of_one_site_is_unchanged():
    """A one-site impurity gives the numbers of the single-site code."""
    fc = kondocloud.anderson_lead(6, ed=-0.5, U=1.0, Gamma=0.5, B=0.1)
    r = fc.get_kondo_cloud(mode="ED", connected=True)
    mu, sigma = _ed_cloud_by_hand(fc, [0], list(range(1, 6)))
    assert np.max(np.abs(r["Sigma"] - sigma)) < 1e-12
    assert abs(r["sum_rule"]) < 1e-10


def test_connected_check_skips_a_state_that_mixes_sz():
    """The odd-L doublet at zero field set as a superposition of its two
    members is not an eigenstate of the total Sz: its connected Sigma(L-1)
    is 2 m var(Sz_tot)/mu, not zero, and nothing is checked there."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore") # the warning of the odd L
        fc = kondocloud.anderson_lead(5, ed=-0.5, U=1.0, Gamma=0.5)
    es, ws = fc.get_excited_states(mode="ED", n=2)
    assert abs(es[1] - es[0]) < 1e-10
    # ED returns the doublet in any basis; of the six poles of its Bloch
    # sphere one has var(Sz_tot) >= 1/6
    best = 0.0
    for wf in (ws[0], ws[1], ws[0] + ws[1], ws[0] - ws[1],
               ws[0] + 1j*ws[1], ws[0] - 1j*ws[1]):
        fc.set_gs(wf)
        var = kondocloud._sz_total_variance(fc, "ED")
        if var > best:
            best, pick = var, wf
    assert best > 0.15
    fc.set_gs(pick)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        r = fc.get_kondo_cloud(mode="ED", connected=True)
    assert abs(r["sum_rule"]) > 1e-3


def test_cloud_of_a_two_level_chain_keeps_the_first_level():
    """One channel per level: the default stays the level of channel 0
    against that channel, as before."""
    fc = wilsonchain.anderson_chain(1, ed=[-0.5, -0.4], U=1.0, tD=[0.3, 0.3],
                                    Lambda=2.0, B=0.05)
    assert len(fc.impurity) == 2 and len(fc.channels) == 2
    a = fc.get_kondo_cloud(mode="ED", connected=True)
    b = fc.get_kondo_cloud(mode="ED", connected=True, imp=fc.impurity[0],
                           lead=fc.channels[0])
    assert np.array_equal(a["Sigma"], b["Sigma"]) and a["mu"] == b["mu"]


@pytest.mark.parametrize("version", [_backend("python"), _backend(3)])
def test_connected_check_runs_on_dmrg(version):
    """The check reads var(Sz_tot) by vev.energy_variance on DMRG: it
    warns for one site of the S=1 impurity, and the session answers the
    summed cloud as ED does afterwards."""
    fc = ysr.kondo_chain(5, J=0.4, Lambda=2.0, S="1", B=0.05,
                         itensor_version=version)
    fc.maxm, fc.nsweeps, fc.cutoff = 64, 16, 1e-12
    with pytest.warns(UserWarning, match="do not cover every orbital"):
        one = fc.get_kondo_cloud(connected=True, imp=0)
    assert abs(one["sum_rule"]) > 0.05
    assert fc.maxm == 64
    ed = fc.get_kondo_cloud(mode="ED", connected=True)
    dm = fc.get_kondo_cloud(connected=True)
    assert np.max(np.abs(dm["Sigma"] - ed["Sigma"])) < 1e-5
# --- the e_cut check of the leading-log flow, at second order ------------

def _adatom(E=0.0, T=0.0):
    """An S=2 adatom, D Sz^2 + B Sz (+ E (Sx^2 - Sy^2)), as the
    KondoSpectrum of its tip spin: levels at 0, 0.95, 1.05, 3.9 and 4.1
    meV. At E=0 a cut at 2 meV drops m=+-2, two spin flips from the
    ground state m=0, so no single tip-spin operator reaches them."""
    from types import SimpleNamespace
    from test_kondo_spectrum_tmatrix import _spin
    S = _spin(2)
    H = 1e-3*S[2]@S[2] + 5e-5*S[2] + E*(S[0]@S[0] - S[1]@S[1])
    e, v = np.linalg.eigh(H)
    e = e - e[0]
    Se = [v.conj().T @ s @ v for s in S]
    kB = 8.617333262e-5
    p = (e <= 1e-9*e[-1]).astype(float) if T == 0. else np.exp(-e/(kB*T))
    return SimpleNamespace(e=e, p=p/p.sum(), dim=len(e), T=T, kB=kB,
                           Sx=Se[0], Sy=Se[1], Sz=Se[2])


LL_EVS = np.linspace(-1.5e-3, 1.5e-3, 31) + 1.3e-6


def _ll(ks, J, omega0, e_cut=None):
    from dmrgpy.kondospectrumtk import leadinglog
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        g, info = leadinglog.leading_log_dIdV(ks, LL_EVS, J, omega0=omega0,
                Gamma0=1e-6, sz_blocks=False, return_info=True, e_cut=e_cut)
    info["warned"] = any("raise e_cut" in str(x.message) for x in w)
    return g, info


def test_the_cut_check_sees_states_two_spin_flips_away():
    """The case of the finding: 7.2% of the peak, cut_error was exactly 0
    and nothing warned. The first order is still 0; the second order sees
    it, and the dI/dV is the flow on the kept states built by hand, so the
    returned curve did not change."""
    from types import SimpleNamespace
    from dmrgpy.kondospectrumtk import leadinglog
    ks = _adatom()
    full, _ = _ll(ks, -0.05, 20e-3)
    cut, info = _ll(ks, -0.05, 20e-3, e_cut=2e-3)
    true = np.max(np.abs(cut - full))/np.max(np.abs(full))
    assert info["n_kept"] == 3 and true > 0.05
    assert info["cut_error_first_order"] == 0.0
    assert info["cut_error_second_order"] > leadinglog.CUT_TOL
    assert info["warned"]
    assert 0.5*true < info["cut_error"] < 2.0*true
    keep = np.arange(3)
    hand = SimpleNamespace(e=ks.e[keep], p=ks.p[keep], dim=3, T=0., kB=ks.kB,
                           Sx=ks.Sx[:3, :3], Sy=ks.Sy[:3, :3], Sz=ks.Sz[:3, :3])
    ref, _ = _ll(hand, -0.05, 20e-3)
    assert np.array_equal(cut, ref)


@pytest.mark.parametrize("E,T", [(0.0, 0.0), (1e-4, 0.0), (0.0, 0.05)])
@pytest.mark.parametrize("omega0", [20e-3, 2e-3, 4e-4])
@pytest.mark.parametrize("J", [-0.02, -0.05])
def test_the_cut_check_tracks_the_error_of_the_adatom(E, T, omega0, J):
    """Over omega0 from 0.4 to 20 meV, an E term that lets the first
    order see the dropped states, and T=0.05 K, the estimate is between
    half and twice the error of the flow (measured 0.9 to 1.5), and it
    warns when that error is above CUT_TOL."""
    from dmrgpy.kondospectrumtk import leadinglog
    ks = _adatom(E, T)
    full, _ = _ll(ks, J, omega0)
    cut, info = _ll(ks, J, omega0, e_cut=2e-3)
    true = np.max(np.abs(cut - full))/np.max(np.abs(full))
    assert 0.5*true < info["cut_error"] < 2.0*true
    assert info["cut_error"] >= info["cut_error_first_order"]
    if true > 1.5*leadinglog.CUT_TOL:
        assert info["warned"]
