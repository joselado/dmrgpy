"""Several spins of a chain on a metal, each with its own Wilson chain
(ysr.spin_chain_on_metal with a list of spins), and a chain whose
contacted spin is an Anderson level (ysr.anderson_spin_chain): the site
orders against each other, the decoupled limits, a spectator bath that
must not move the spectrum, the one-level and Schrieffer-Wolff limits,
and TASK against ED."""
import numpy as np
import pytest

from dmrgpy import wilsonchain, ysr

_ES, _DELTA = np.linspace(-1.2, 1.2, 13), 0.06
_ED = dict(mode="ED", submode="CVM", delta=_DELTA)
_EXPAND = dict(expand_bonds=8, expand_rounds=3)


def _free_wilson_energy(n):
    eps, t = wilsonchain.wilson_chain(n)
    e = np.linalg.eigvalsh(np.diag(eps) + np.diag(t, 1) + np.diag(t, -1))
    return 2.0*np.sum(e[e < 0])


def _level_spectrum(fc, site):
    """The spectral function of the orbital on site, summed over spin,
    as a pair of ED correlators (the reference for an Anderson tip)."""
    out = 0
    for cd, c in ((fc.Cdagup[site], fc.Cup[site]),
                  (fc.Cdagdn[site], fc.Cdn[site])):
        _, x = fc.get_dynamical_correlator(name=(c, cd), es=_ES, **_ED)
        _, y = fc.get_dynamical_correlator(name=(cd, c), es=-_ES[::-1], **_ED)
        out = out + np.real(x) + np.real(y)[::-1]
    return out


def test_one_spin_in_a_list_is_the_chain_of_one_spin():
    a = ysr.spin_chain_on_metal(3, 3, site=[1], order="linear", JK=1.0)
    b = ysr.spin_chain_on_metal(3, 3, site=1, JK=1.0)
    assert (a.hamiltonian - b.hamiltonian).is_zero()
    assert a.wilson == b.wilson and a.tip_spin == b.tip_spin


def test_layouts():
    c = ysr.spin_chain_on_metal(3, 2, site=[2, 0], order="comb")
    assert c.spin_sites == [0, 3, 4] and c.contacts == [2, 0]
    assert c.impurities == [4, 0] and c.bath_sites == [[5, 6], [1, 2]]
    assert c.tip_spin == 4 and not hasattr(c, "wilson")
    lin = ysr.spin_chain_on_metal(3, 2, site=[2, 0], order="linear")
    assert lin.spin_sites == [0, 1, 2] and lin.bath_sites == [[3, 4], [5, 6]]
    assert ysr.spin_chain_on_metal(3, 2, site=[0, 2]).order == "sides"
    s = ysr.spin_chain_on_metal(4, 2, site=[0, 1, 3])
    assert s.spin_sites == [4, 5, 6, 7] # spins 0, 1 on the left, 3 on the right
    assert s.bath_sites == [[3, 2], [1, 0], [8, 9]]


def test_comb_with_an_uncoupled_spin_warns():
    """At JK = 0 a comb solve can stop far above the ground state (0.36
    on four chains), since the Heisenberg bond that jumps an uncoupled
    chain is not built, so asking for it warns, with one contact too; an
    uncoupled chain after the last spin is jumped by no bond and does not
    warn, and neither does sides."""
    with pytest.warns(RuntimeWarning, match="zero coupling"):
        ysr.spin_chain_on_metal(3, 2, site=[0, 2], JK=[0.0, 0.5],
                                order="comb")
    with pytest.warns(RuntimeWarning, match="zero coupling"):
        ysr.spin_chain_on_metal(3, 2, site=[1], JK=0.0, order="comb")
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        ysr.spin_chain_on_metal(3, 2, site=[0, 2], JK=[0.5, 0.0],
                                order="comb")
        ysr.spin_chain_on_metal(3, 2, site=[0, 2], JK=[0.0, 0.5])
        ysr.spin_chain_on_metal(3, 2, site=[0, 2], JK=0.5, order="comb")


def _two_spins(order, site=(0, 1), JK=1.0, version="python", n=3,
               maxm=256):
    """Two spins, each on its own metal of n Wilson sites, at maxm (256
    saturates n = 3, 64 saturates n = 2)."""
    fc = ysr.spin_chain_on_metal(2, n, site=list(site), Js=0.5, JK=JK,
                                 order=order, itensor_version=version)
    fc.maxm, fc.nsweeps = maxm, 20
    return fc


@pytest.mark.parametrize("order,site", [("sides", (0, 1))])
def test_plain_task_on_several_baths_raises(order, site):
    """Plain TASK misses most of X^dag|GS> on several Kondo baths unless
    the tip spin is the first of site= in the linear order (Fable's
    decision of 2026-11-18): the tip on spin 0 raises in sides, comb and
    in linear with spin 0 second, before any solve."""
    fc = _two_spins(order, site)
    with pytest.raises(ValueError, match="tip spin is the first of site="):
        ysr.get_stm_spectrum(fc, _ES, delta=_DELTA, imp=fc.spin_sites[0])


# two spins on 2 Wilson sites each at maxm 64 in the default suite, on 3 at
# maxm 256 in the full suite
SIZES = [(2, 64), (3, 256)]


@pytest.mark.parametrize("n,maxm", SIZES)
def test_the_other_routes_run_on_several_baths(n, maxm):
    """With bond expansion, pad_bonds="full" or mode="ED" the call runs in
    any order; the expansion's missing weight is checked against
    ysr.MISSING_RAISE, which 8/3 is far below here."""
    import warnings
    ref = _two_spins("sides", n=n, maxm=maxm)
    e = ysr.get_stm_spectrum(ref, _ES, **_ED)[1]
    fc = _two_spins("sides", n=n, maxm=maxm)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a = ysr.get_stm_spectrum(fc, _ES, delta=_DELTA, **_EXPAND)[1]
        b = ysr.get_stm_spectrum(fc, _ES, delta=_DELTA, pad_bonds="full")[1]
    assert np.max(np.abs(a - e)) < 1e-8 and np.max(np.abs(b - e)) < 1e-8


@pytest.mark.parametrize("n,maxm", SIZES)
def test_linear_with_the_tip_first_runs_and_warns(n, maxm):
    """The tip spin first in the linear order: the vertex is in the
    tangent space, 1.7e-4 of the peak against ED here (the Krylov space
    leaves it, not the start), with a warning until measured further."""
    fc = _two_spins("linear", version=3, n=n, maxm=maxm)
    ref = _two_spins("linear", n=n, maxm=maxm)
    e = ysr.get_stm_spectrum(ref, _ES, **_ED)[1]
    with pytest.warns(RuntimeWarning, match="tip spin first"):
        d = ysr.get_stm_spectrum(fc, _ES, delta=_DELTA)[1]
    assert np.max(np.abs(d - e)) < 1e-3*np.max(e)


def test_the_missing_weight_check_raises(monkeypatch):
    """A TASK space that lost more than ysr.MISSING_RAISE of the sum rule
    raises on several baths (forced here through get_poles)."""
    from dmrgpy import taskdmrg
    real = taskdmrg.get_poles
    def lossy(*a, **k):
        p = real(*a, **k)
        p["missing_weight"] = 10*abs(complex(np.sum(p["weight"])))
        return p
    monkeypatch.setattr(taskdmrg, "get_poles", lossy)
    fc = ysr.spin_chain_on_metal(2, 2, site=[0, 1], itensor_version="python")
    fc.maxm, fc.nsweeps = 32, 8
    with pytest.raises(ValueError, match="misses .* of\s+the sum rule"):
        ysr.get_stm_spectrum(fc, _ES, delta=_DELTA, nkry=10, expand_bonds=2)


def test_q_is_refused_on_a_kondo_spin_by_every_route():
    fc = ysr.spin_chain_on_metal(1, 4, JK=0.4, Lambda=4.0)
    with pytest.raises(ValueError, match="q= is"):
        ysr.get_stm_spectrum(fc, _ES, submode="NRG", head="exact", q=0.3)


def test_the_two_orders_agree_on_ed():
    """Energy and the dI/dV under each spin on the metal, comb against
    linear: 4e-16 and 4e-14 of a peak of 0.44 on three spins; here two
    spins on two Wilson sites each, still a mirror."""
    out = {}
    for order in ysr.METAL_ORDERS:
        fc = ysr.spin_chain_on_metal(2, 2, site=[0, 1], order=order,
                                     Js=0.5, JK=1.0)
        e = fc.gs_energy(mode="ED")
        d = [ysr.get_stm_spectrum(fc, _ES[::2], imp=p, **_ED)[1]
             for p in fc.impurities]
        out[order] = (e, d)
    (ea, da), (eb, db) = out["comb"], out["linear"]
    assert ea == pytest.approx(eb, abs=1e-12)
    for x, y in zip(da, db):
        assert np.max(np.abs(x - y)) < 1e-10
    assert np.max(np.abs(da[0] - da[1])) < 1e-10 # the chain is a mirror


@pytest.mark.parametrize("order", ["sides"])
def test_decoupled_energy_is_heisenberg_plus_two_free_metals(order):
    fc = ysr.spin_chain_on_metal(2, 3, site=[0, 1], order=order, Js=0.5,
                                 JK=0.0)
    exact = -0.75*0.5 + 2*_free_wilson_energy(3)
    assert fc.gs_energy(mode="ED") == pytest.approx(exact, abs=1e-10)


def _spectator_pair(version, order):
    """Two spins with Js = 0 on 2 Wilson sites each, and the reference of
    one spin on 2 Wilson sites."""
    fc = ysr.spin_chain_on_metal(2, 2, site=[0, 1], order=order, Js=0.0,
                                 JK=0.8, itensor_version=version)
    one = ysr.spin_chain_on_metal(1, 2, JK=0.8)
    return fc, ysr.get_stm_spectrum(one, _ES, **_ED)[1]


@pytest.mark.parametrize("order", ["sides"])
def test_a_spectator_bath_does_not_move_the_spectrum_ed(order):
    """Two spins with Js=0, each on its own metal: the dI/dV under one of
    them is that of one spin on one metal, exactly."""
    fc, ref = _spectator_pair(3, order)
    for p in fc.impurities:
        d = ysr.get_stm_spectrum(fc, _ES, imp=p, **_ED)[1]
        assert np.max(np.abs(d - ref)) < 1e-10


@pytest.mark.parametrize("version", ["python"])
def test_a_spectator_bath_does_not_move_the_spectrum_task(version):
    fc, ref = _spectator_pair(version, "comb")
    fc.maxm, fc.nsweeps = 64, 20
    for p in fc.impurities:
        d = ysr.get_stm_spectrum(fc, _ES, imp=p, delta=_DELTA, **_EXPAND)[1]
        assert np.max(np.abs(d - ref)) < 1e-6*np.max(ref)


# 2 Wilson sites per bath at maxm 64 in the default suite, the 3 sites at
# maxm 256 of the docstring in the full suite
@pytest.mark.parametrize("version,order,n,maxm", [
    pytest.param("python", "sides", 2, 64, id="python-sides-2"),
    pytest.param(3, "linear", 2, 64, id="3-linear-2"),
    pytest.param("python", "sides", 3, 256, id="python-sides-3"),
    pytest.param(3, "comb", 3, 256, id="3-comb-3"),
    pytest.param(3, "linear", 3, 256, id="3-linear-3")])
def test_two_baths_task_against_ed(version, order, n, maxm):
    """Two spins, each on its own metal of three Wilson sites: 8 sites,
    saturated at maxm=256. Without bond expansion the one-site tangent
    space misses part of X^dag|GS> even so (each bath keeps its own
    charge, which caps the Schmidt rank at the bonds the vertex needs),
    up to 9.6e-2 of the peak; with expand_bonds=8, expand_rounds=3 sides
    and comb are exact under both tips. Linear keeps 1.7e-4 of the peak
    under the first spin, the same at nkry=400 and with expand_bonds=16
    (pad_bonds="full" is exact, 3e-12): the expansion is not a complete
    cure in every order. The numbers are those of three Wilson sites; with
    two the chain has 6 sites and maxm 64 saturates it."""
    kw = dict(site=[0, 1], Js=0.5, JK=1.0, order=order)
    ref = ysr.spin_chain_on_metal(2, n, **kw)
    fc = ysr.spin_chain_on_metal(2, n, itensor_version=version, **kw)
    fc.maxm, fc.nsweeps = maxm, 20
    for p in fc.impurities:
        d = ysr.get_stm_spectrum(fc, _ES, imp=p, delta=_DELTA, **_EXPAND)[1]
        e = ysr.get_stm_spectrum(ref, _ES, imp=p, **_ED)[1]
        tol = 3e-4*np.max(e) if order == "linear" else 1e-8
        assert np.max(np.abs(d - e)) < tol


def test_tip_with_no_metal_under_it_raises():
    fc = ysr.spin_chain_on_metal(3, 2, site=[0, 2])
    with pytest.raises(ValueError, match="no Wilson chain of its own"):
        ysr.tunneling_operators(fc, imp=fc.spin_sites[1])
    # by hand it is allowed, as on a chain with one metal
    assert len(ysr.tunneling_operators(fc, imp=fc.spin_sites[1],
                                       site=fc.bath_sites[0][0])) == 2


def test_one_anderson_level_is_anderson_chain():
    a = ysr.anderson_spin_chain(1, 3, ed=-0.3, U=1.0, tD=0.3)
    b = wilsonchain.anderson_chain(3, ed=-0.3, U=1.0, tD=0.3)
    assert a.gs_energy(mode="ED") == pytest.approx(b.gs_energy(mode="ED"),
                                                   abs=1e-12)
    d = ysr.get_stm_spectrum(a, _ES, **_ED)[1]
    assert np.max(np.abs(d - _level_spectrum(b, 0))) < 1e-10


def test_anderson_vertex():
    fc = ysr.anderson_spin_chain(2, 2, U=1.0, tD=0.3)
    p, w0 = fc.anderson[0], fc.bath_sites[0][0]
    X = ysr.tunneling_operators(fc)
    assert (X[0] - fc.Cdagup[p]).is_zero() and (X[1] - fc.Cdagdn[p]).is_zero()
    X = ysr.tunneling_operators(fc, q=0.25)
    assert (X[0] - fc.Cdagup[p] - 0.25*fc.Cdagup[w0]).is_zero()
    with pytest.raises(ValueError, match="takes q="):
        ysr.tunneling_operators(fc, U=0.2)
    assert fc.penalized == [0] and fc.J_chain is None
    assert fc.ed[0] == -0.5 # the particle-hole symmetric default


def test_anderson_level_at_large_u_is_the_kondo_spin():
    """Schrieffer-Wolff: at JK = 8 tD^2/U fixed, the low-energy levels of
    the Anderson chain approach those of spin_chain_on_metal and its dI/dV
    approaches 64 (tD/U)^2 times the Kondo one, both as 1/U. Measured
    (2 spins, 3 Wilson sites, |w| < 0.6): the ratio over 64 (tD/U)^2 is
    0.919 and 0.957 at U = 32 and 64, the shape 15% and 7.9% off, the
    levels 8.5e-3 and 4.5e-3 off."""
    JK, es = 0.6, np.linspace(-0.6, 0.6, 121)
    kw = dict(mode="ED", submode="ED", delta=0.02)
    k = ysr.spin_chain_on_metal(2, 3, site=1, Js=0.3, JK=JK)
    Ak = ysr.get_stm_spectrum(k, es, **kw)[1]
    ek = np.linalg.eigvalsh(k.get_ED_obj().get_operator(k.hamiltonian).todense())
    low = ek[ek < ek[0] + 1.0] - ek[0]
    err = []
    for U in (32.0, 64.0):
        tD = np.sqrt(JK*U/8)
        a = ysr.anderson_spin_chain(2, 3, site=1, Js=0.3, U=U, tD=tD)
        Ad = ysr.get_stm_spectrum(a, es, **kw)[1]
        ea = np.linalg.eigvalsh(a.get_ED_obj().get_operator(
            a.hamiltonian).todense())
        r = np.trapezoid(Ad, es)/np.trapezoid(Ak, es)/(64*tD**2/U**2)
        err.append((1 - r, np.max(np.abs(Ad/(64*tD**2/U**2) - Ak))/np.max(Ak),
                    np.max(np.abs(ea[:len(low)] - ea[0] - low))))
    for x, y in zip(err[0], err[1]):
        assert 0 < y < 0.6*x # every error falls about as 1/U
    assert err[1][2] < 5e-3


@pytest.mark.parametrize("version,ns,ed,q", [
    pytest.param("python", 2, -0.15, 0.2, id="2--0.15-0.2-python"),
    pytest.param(3, 1, -0.25, 0.0, id="1--0.25-0.0-3")])
def test_anderson_head_with_a_complete_basis_is_exact(version, ns, ed, q):
    """The NRG route on an Anderson level: with pad_bonds="full" the
    hand-over basis is the whole block, and with keep=None the tail keeps
    every state, so head plus tail is the exact spectrum of the chain,
    away from particle-hole symmetry (where the charge of the ground state
    is found by head_state's Nf="auto") and with the direct path q."""
    from dmrgpy import nrgmps, nrgspectral
    eps, t = wilsonchain.wilson_chain(4, Lambda=4.0, band=(-1.0, 1.0), z=0.25)
    kw = dict(Js=0.3, ed=ed, U=0.6, tD=0.3, wilson=(eps, t), Lambda=4.0)
    fc = ysr.anderson_spin_chain(ns, 4, itensor_version=version, **kw)
    fc.maxm, fc.nsweeps = 64, 20
    c, e0 = nrgmps.head_state(fc)
    assert e0 == pytest.approx(ysr.anderson_spin_chain(ns, 4, **kw)
                               .gs_energy(mode="ED"), abs=1e-9)
    sh, ex = nrgmps.handover_shell(c, 0, pad_bonds="full", Lambda=4.0, q=q)
    r = nrgspectral.spectral_poles(sh, eps[1:], t, keep=None,
                                   bins_per_decade=None)
    d = 0.05
    A = np.array([np.sum(r.weight*d/np.pi/((w - r.omega)**2 + d**2))
                  for w in _ES])
    ref = ysr.anderson_spin_chain(ns, 4, **kw)
    B = ysr.get_stm_spectrum(ref, _ES, q=q, mode="ED", submode="CVM",
                             delta=d)[1]
    assert np.max(np.abs(A - B)) < 1e-9*np.max(B)


@pytest.mark.parametrize("version", ["python"])
def test_anderson_task_against_ed(version):
    """An Anderson level in the middle of three spins, off particle-hole
    symmetry, with the direct path q: TASK against ED, on two starts.

    The ground level is a triplet. A member polarized along an axis (a
    rotated |1,+-1>) has 8 Schmidt states on the middle bond, against 12
    for |1,0> or a generic mixture, and its one-site tangent space misses
    part of the Krylov space: plain TASK is 4.87e-4 of the peak off ED on
    every such member, with no warning, since the loose lines carry less
    than POLE_SHARE of the top. pad_bonds="full" makes the tangent space
    the whole space, and the curve then depends on the state only,
    linearly in its part outside the ground level (up to 2.2e-3 of the peak
    times that amplitude). At 20 sweeps, with the energy converged to
    1e-13 per sweep, this put up to 9e-9 of the peak on the curve, which
    made the old bound of 1e-8 fail one run in three; at 40 sweeps it is
    below 4e-10 of the peak over 420 starts. The bond ramp is off: its
    sweeps at small maxm drift the state to a polarized member (81 of 300
    starts at 40 sweeps). On the ramp some "python" starts also ended
    4.89 above the ground state with a frozen spin empty or doubly
    occupied and no warning; since 2026-12-17 the first sweep of a fresh
    solve prevents that, and groundstate.check_frozen_charge solves such a
    state again (test_frozen_spin_charge.py)."""
    kw = dict(Js=0.4, ed=-0.3, U=1.0, tD=0.35)
    ref = ysr.anderson_spin_chain(3, 3, site=1, **kw)
    e = ysr.get_stm_spectrum(ref, _ES, q=0.2, **_ED)[1]
    for start in range(2):
        fc = ysr.anderson_spin_chain(3, 3, site=1, itensor_version=version,
                                     **kw)
        fc.maxm, fc.nsweeps, fc.bond_ramp = 64, 40, False
        d = ysr.get_stm_spectrum(fc, _ES, q=0.2, delta=_DELTA,
                                 pad_bonds="full")[1]
        assert np.max(np.abs(d - e)) < 1e-8*np.max(e)
        # plain TASK on the same state, within the projection error of a
        # polarized member
        d = ysr.get_stm_spectrum(fc, _ES, q=0.2, delta=_DELTA)[1]
        assert np.max(np.abs(d - e)) < 1e-3*np.max(e)


def test_the_tip_takes_its_own_bath_on_a_surrogate_chain():
    """_default_site resolves the bath of the tip spin on any chain with
    several baths; on a surrogate chain of two spins it took the first
    spin's bath for the second spin before."""
    from dmrgpy.ysrtk import surrogate
    fc = surrogate.surrogate_kondo_chain(N=2, J=0.3, Delta=0.1, L=2)
    a = ysr.tunneling_operators(fc, imp=fc.impurities[1])
    b = ysr.tunneling_operators(fc, imp=fc.impurities[1],
                                site=fc.bath_sites[1][0])
    for x, y in zip(a, b):
        assert (x - y).is_zero()


# Leads that differ, and superconducting leads (Delta, D, Lambda per lead)

def _bcs_lead_energy(n, Delta, D, Lambda):
    """Ground energy of one free BCS Wilson chain with uniform onsite
    pairing: sum over its levels xi of xi - sqrt(xi^2 + Delta^2)."""
    eps, t = wilsonchain.wilson_chain(n, Lambda=Lambda, band=(-D, D))
    xi = np.linalg.eigvalsh(np.diag(eps) + np.diag(t, 1) + np.diag(t, -1))
    return float(np.sum(xi - np.sqrt(xi**2 + Delta**2)))


def _leads(site=(0, 1), Delta=(0.15, 0.3), D=(1.0, 0.7), Lambda=(2.0, 3.0),
           JK=(0.6, 0.4), ns=2, n=2, **kwargs):
    return ysr.spin_chain_on_metal(ns, n, site=list(site), Js=0.5, JK=JK,
                                   Delta=Delta, D=D, Lambda=Lambda, Upen=6.0,
                                   **kwargs)


def _bcs_lead_gap(n, Delta, D, Lambda):
    eps, t = wilsonchain.wilson_chain(n, Lambda=Lambda, band=(-D, D))
    xi = np.linalg.eigvalsh(np.diag(eps) + np.diag(t, 1) + np.diag(t, -1))
    return float(np.min(np.sqrt(xi**2 + Delta**2)))


def test_decoupled_leads_are_heisenberg_plus_two_bcs_chains():
    fc = _leads(JK=0.0, n=3)
    e = -0.75*0.5 + _bcs_lead_energy(3, 0.15, 1.0, 2.0) \
        + _bcs_lead_energy(3, 0.3, 0.7, 3.0)
    assert fc.gs_energy(mode="ED") == pytest.approx(e, abs=1e-10)
    assert fc.dos_factor is None and fc.wilson_chain is None
    gaps = [_bcs_lead_gap(3, 0.15, 1.0, 2.0), _bcs_lead_gap(3, 0.3, 0.7, 3.0)]
    assert np.allclose(fc.lead_qp_gap, gaps, atol=1e-12)
    assert fc.Delta_sc == 0.3 and fc.qp_gap == pytest.approx(min(gaps))
    same_mesh = _leads(Lambda=2.0) # only D differs: one dos factor
    assert same_mesh.dos_factor == ysr.lambda_factor(2.0)
    assert same_mesh.wilson_chain is None


@pytest.mark.parametrize("order", ["sides"])
def test_values_follow_the_spin_not_the_position(order):
    """A reordered site list with its values reordered is the same
    model, in every order of the sites, and swapping only the values is
    another model. Spins 0 and 1 of 3 are not a mirror pair, so a swap
    of the leads cannot hide behind the reflection of the chain."""
    a = _leads(site=(0, 1), ns=3, order=order)
    b = _leads(site=(1, 0), ns=3, order=order, Delta=(0.3, 0.15),
               D=(0.7, 1.0), Lambda=(3.0, 2.0), JK=(0.4, 0.6))
    c = _leads(site=(1, 0), ns=3, order=order) # values not reordered
    ea, eb, ec = (x.gs_energy(mode="ED") for x in (a, b, c))
    assert ea == pytest.approx(eb, abs=1e-10)
    assert abs(ea - ec) > 1e-3


def test_the_sign_of_one_pairing_does_not_matter():
    """Exchange keeps the parity of each lead, so the phase of one pairing
    is a gauge: no Josephson coupling through the spins."""
    a = _leads()
    b = _leads(Delta=(0.15, -0.3))
    ea, eb = (np.sort(np.real(c.get_excited(n=6, mode="ED")))
              for c in (a, b))
    assert np.allclose(ea, eb, atol=1e-10)
    off = _leads(Delta=(0.15, 0.0)) # the pairing does enter
    assert abs(off.gs_energy(mode="ED") - ea[0]) > 1e-2
    with pytest.raises(ValueError, match="must be real"):
        _leads(Delta=(0.15, 0.3j))


@pytest.mark.parametrize("version", [3, "python"])
def test_superconducting_leads_dmrg_against_ed(version):
    fc = _leads(ns=3, site=(0, 2), n=2, itensor_version=version)
    fc.maxm, fc.nsweeps = 64, 16
    assert fc.gs_energy() == pytest.approx(fc.gs_energy(mode="ED"), abs=1e-7)


def test_sector_tools_refuse_a_chain_between_leads():
    from dmrgpy.ysrtk import paritystate
    fc = _leads()
    with pytest.raises(ValueError, match="spin_chain_on_metal"):
        ysr.subgap_energies(fc, mode="ED")
    with pytest.raises(ValueError, match="spin_chain_on_metal"):
        paritystate.parity_ground_state(fc, mode="ED")
    from dmrgpy.ysrtk import surrogate
    with pytest.raises(ValueError, match="spin_chain_on_metal"):
        surrogate.sector_energies(fc, mode="ED")


@pytest.mark.parametrize("version", ["python"])
def test_one_spin_on_one_paired_lead_is_not_refused(version):
    """site=[0] on one spin is kondo_chain term for term, so the sector
    tools and the DMRG STM routes take it, and agree with ED."""
    from dmrgpy.ysrtk import paritystate
    kw = dict(site=[0], JK=0.4, Delta=0.2, Upen=5.0)
    ref = ysr.spin_chain_on_metal(1, 3, **kw)
    fc = ysr.spin_chain_on_metal(1, 3, itensor_version=version, **kw)
    fc.maxm, fc.nsweeps = 64, 16
    assert not ysr.on_metal_leads(fc)
    assert ysr.on_metal_leads(ysr.spin_chain_on_metal(2, 3, site=[1],
                                                      Delta=0.2))
    k = ysr.subgap_energies(ysr.kondo_chain(3, J=0.4, Delta=0.2, Upen=5.0),
                            mode="ED")
    e = ysr.subgap_energies(ref, mode="ED")
    d = ysr.subgap_energies(fc)
    assert e["E_ysr"] == pytest.approx(k["E_ysr"], abs=1e-10)
    assert d["E_ysr"] == pytest.approx(e["E_ysr"], abs=1e-7)
    p = paritystate.parity_ground_state(fc)[1]
    assert min(p["sectors"].values()) == pytest.approx(
        min(e["sectors"].values()), abs=1e-7)
    x = ysr.get_stm_spectrum(ref, _ES, **_ED)[1]
    y = ysr.get_stm_spectrum(fc, _ES, delta=_DELTA)[1]
    assert np.max(np.abs(x - y)) < 1e-4*np.max(x)


def test_stm_on_superconducting_leads_refuses_a_fixed_expansion():
    """TASK with pairing on these chains was up to 7e-3 of the peak off ED
    with 3 rounds, so the DMRG routes raise unless the rounds go on until the
    curve converges (test_holes_2026_12_26_imp.py); ED runs."""
    from dmrgpy.ysrtk import surrogate, zaverage
    fc = _leads()
    with pytest.raises(ValueError, match="not verified"):
        ysr.get_stm_spectrum(fc, _ES, imp=fc.impurities[0], **_EXPAND)
    with pytest.raises(ValueError, match="stm_poles: the DMRG routes"):
        zaverage.stm_poles(fc, imp=fc.impurities[0], nkry=10)
    with pytest.raises(ValueError, match="surrogate.get_stm_spectrum"):
        surrogate.get_stm_spectrum(fc, _ES, spin=0)
    e, d = ysr.get_stm_spectrum(fc, _ES, imp=fc.impurities[0], **_ED)
    assert np.all(np.isfinite(d)) and np.max(d) > 0


def test_stm_poles_takes_the_bath_rules_of_get_stm_spectrum():
    """zaverage.stm_poles reaches TASK without get_stm_spectrum, so it
    makes the same refusal before any solve on several Kondo baths."""
    from dmrgpy.ysrtk import zaverage
    fc = ysr.spin_chain_on_metal(2, 3, site=[0, 1], JK=1.0)
    with pytest.raises(ValueError, match="stm_poles: plain TASK"):
        zaverage.stm_poles(fc, imp=fc.impurities[0], nkry=10)


def test_a_degenerate_ground_level_is_averaged_on_ed():
    """3 spins between two equal superconducting leads at JK = 2 have a
    twofold lowest level that spin rotation does not connect; one member
    gave the tip on the left and on the right spin curves 0.13 of the
    peak apart, and the average is the mirror image of itself."""
    fc = ysr.spin_chain_on_metal(3, 2, site=[0, 2], Js=0.5, JK=2.0,
                                 Delta=0.3, Upen=6.0)
    assert len(ysr._ed_ground_level(fc)) == 2
    a, b = (ysr.get_stm_spectrum(fc, _ES[::6], imp=p, **_ED)[1]
            for p in fc.impurities)
    assert np.max(np.abs(a - b)) < 1e-8*np.max(a)
    normal = ysr.spin_chain_on_metal(2, 3, site=[0, 1], JK=1.0)
    with pytest.raises(ValueError, match="ED only"):
        ysr.get_stm_spectrum(normal, _ES, ground_level=True, **_EXPAND)
