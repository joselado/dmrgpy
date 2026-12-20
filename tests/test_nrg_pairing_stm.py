"""The public entry of the exact NRG with a gap:
ysr.get_stm_spectrum(fc, es, submode="NRG") on a chain with a gap, Route
A on a recorded band (phase 3 of docs/nrg_pairing_plan.md, step 3) and
Route B on a lead given by hand (phase 5); and Route A against DMRG at a
larger size."""

import numpy as np
import pytest

from dmrgpy import nrgpairing, wilsonchain, ysr


@pytest.mark.parametrize("chain", ["kondo", "metal"])
def test_the_public_route_is_route_a_on_the_record_of_the_chain(chain):
    """get_stm_spectrum with a gap is pairing_spectrum on the model the
    builder recorded (spins, couplings, field, gap, band, mesh), in the
    chain's own units (continuum_norm=False, those of the ED and TASK
    routes of get_stm_spectrum, which tests/test_nrg_pairing.py checks
    against ED), with the twists from the z of the chain: the same curve
    to the bit. The NRG takes its own Wilson chain down to stop_gap*Delta,
    not the sites of fc."""
    Delta, z, U = 0.02, 0.3, 0.2
    if chain == "kondo":
        fc = ysr.kondo_chain(4, J=0.3, Delta=Delta, Lambda=4.0, z=z,
                             itensor_version="python")
        model = dict(ns=1, site=0, Js=0.0, JK=0.3)
    else:
        fc = ysr.spin_chain_on_metal(2, 4, site=[1], Js=0.2, JK=0.3,
                                     Delta=Delta, Lambda=4.0, z=z,
                                     itensor_version="python")
        model = dict(ns=2, site=1, Js=0.2, JK=0.3)
    es = np.linspace(-0.06, 0.06, 61)
    kw = dict(U=U, keep=120, nz=2, delta_sub=1e-3)
    es1, A, info = ysr.get_stm_spectrum(fc, es, submode="NRG",
                                        return_poles=True, **kw)
    _, ref, rinfo = nrgpairing.pairing_spectrum(
        es, Delta=Delta, Lambda=4.0, D=1.0, B=0.0, mesh="mean",
        continuum_norm=False, z=z, info=True, **model, **kw)
    assert np.array_equal(A, ref)
    assert info["z"] == pytest.approx([z, z + 0.5])
    assert info["E_sub"] == rinfo["E_sub"]
    assert 0.0 < info["E_sub_mean"] < Delta


@pytest.mark.parametrize("case", ["spin 1", "two leads", "dmrg head",
                                  "complex Delta"])
def test_a_chain_without_the_record_of_route_a_raises(case):
    """A chain with a gap that the NRG cannot take from what its builder
    recorded raises, one case per mechanism: a spin above 1/2, two
    superconducting leads, a DMRG head, which is not built with a gap,
    and a complex Delta, which kondo_chain refuses (it would build a
    pairing term that is not Hermitian). A band given by hand is served
    by Route B (test_a_lead_given_by_hand_is_route_b_and_ed)."""
    kw = dict(Delta=0.02, Lambda=4.0, itensor_version="python")
    head = None
    if case == "complex Delta": # the builder itself refuses it
        with pytest.raises(ValueError):
            ysr.kondo_chain(4, J=0.3, **dict(
                kw, Delta=np.complex128(0.05 + 0.02j)))
        return
    if case == "spin 1":
        fc = ysr.kondo_chain(4, J=0.3, S="1", **kw)
    elif case == "two leads":
        fc = ysr.spin_chain_on_metal(3, 3, site=[0, 2], JK=0.3, **kw)
    else:
        fc = ysr.kondo_chain(4, J=0.3, **kw)
        head = "dmrg"
    with pytest.raises(ValueError):
        ysr.get_stm_spectrum(fc, np.zeros(1), submode="NRG", head=head,
                             nz=1, keep=40)


def test_a_chain_changed_after_its_build_raises():
    """The NRG routes that rebuild the model from the record of the
    builder (Route A, and the exact head at Delta = 0) refuse a chain
    whose Hamiltonian was changed by set_hamiltonian after the build: with
    a potential of 0.2 on the first Wilson site ED moves by 0.5 to 1.4 of
    its peak, and the NRG returned the curve of the recorded model, to the
    bit. The same Hamiltonian set again as a new object passes, since its
    difference with the built one is zero in canonical form."""
    es = np.linspace(-0.2, 0.2, 21)
    for Delta, kw in ((0.05, dict(keep=60, keep_check=False)),
                      (0.0, dict(head="exact", keep=60))):
        fc = ysr.kondo_chain(3, J=0.3, Delta=Delta, Lambda=4.0, z=0.3,
                             itensor_version="python")
        h0 = fc.hamiltonian
        fc.set_hamiltonian(h0.copy())
        ysr.get_stm_spectrum(fc, es, submode="NRG", nz=1, **kw)
        fc.set_hamiltonian(h0 + 0.2*(fc.Nup[1] + fc.Ndn[1] - 1))
        with pytest.raises(ValueError, match="no longer the one"):
            ysr.get_stm_spectrum(fc, es, submode="NRG", nz=1, **kw)


def _ed_poles(fc, U):
    """The poles of the tip vertices of fc (ysr.tunneling_operators) from
    the dense Hamiltonian of its ED object, averaged over the lowest
    level, as get_stm_spectrum(mode="ED") does: the electron part
    |<n|X^dag|g>|^2 at E_n - E_g and the hole part |<n|X|g>|^2 at
    E_g - E_n."""
    ed = fc.get_ED_obj()
    E, V = np.linalg.eigh(ed.get_operator(fc.hamiltonian).toarray())
    g = np.flatnonzero(E < E[0] + 1e-9*max(1.0, abs(E[0])))
    w, W = [], []
    for X in ysr.tunneling_operators(fc, U=U):
        M = V.conj().T @ ed.get_operator(X).toarray() @ V
        for k in g:
            w += list(E - E[k]) + list(E[k] - E)
            W += list(np.abs(M[:, k])**2/len(g))
            W += list(np.abs(M[k, :])**2/len(g))
    return np.array(w), np.array(W)


def _lorentz(es, w, W, d):
    return (d/np.pi/((es[:, None] - w[None, :])**2 + d**2)) @ W


@pytest.mark.parametrize("chain", ["kondo", "metal sides", "metal comb"])
def test_the_public_route_on_a_short_chain_is_ed(chain):
    """With keep=None and a stop between the scales of the last two
    Wilson sites, the public call is the NRG of the untruncated chain of
    fc, which ED of fc diagonalizes in the physical frame: kondo_chain on
    4 Wilson sites (z = 0, where min(|t0|, |t1|) > |t2|), and two spins
    with the lead on the first one, on 3, in the order "sides" with a
    field and in the order "comb" without (the route on multiplets). In
    both orders the Wilson chain is not right after the spins, and in
    "sides" the spin of label 0 sits at position 3, so the model is read
    by label (a position would be refused as a site of 2 spins).
    The subgap lines of the public call (2, 4 and 2 of them) are the
    in-gap poles of ED (measured 1.8e-15 in energy and 8.1e-16 of the sum
    rule in weight at most), the continuum carries the rest of the weight
    of ED (1.6e-15), and inside the gap the default call draws the lines
    of ED as get_stm_spectrum(mode="ED") does, with the same default width
    (2.2e-14 of the peak). ED itself is the Lorentzian sum of these poles
    to 4.7e-14."""
    Delta, U = 0.15, 0.3
    if chain == "kondo":
        z, m = 0.0, 4
        fc = ysr.kondo_chain(m, J=0.4, Delta=Delta, Lambda=4.0, z=z,
                             itensor_version="python")
    else:
        z, m = 0.3, 3
        sides = chain == "metal sides"
        fc = ysr.spin_chain_on_metal(2, m, site=[0], Js=0.2, JK=0.35,
                                     B=0.02 if sides else 0.0, Delta=Delta,
                                     Lambda=4.0, z=z,
                                     order="sides" if sides else "comb",
                                     itensor_version="python")
    _check_against_ed(fc, m, Delta, U, nz=1)


def _check_against_ed(fc, m, Delta, U, **kw):
    """The public call on the m Wilson sites of fc, untruncated, with a
    stop between the scales of its last two sites, against ED of fc: the
    subgap lines, the continuum weight, the sum rule and the curve in the
    gap, as in test_the_public_route_on_a_short_chain_is_ed. Returns the
    info of the call."""
    t = np.abs(fc.wilson_chain[1])
    lo = np.min(t[:m-2])
    assert lo > t[m-2] # a stop between the two ends the run on m sites
    stop_gap = np.sqrt(lo*t[m-2])/Delta
    es = np.linspace(-0.6, 0.6, 241)
    _, A, info = ysr.get_stm_spectrum(fc, es, submode="NRG", U=U,
                                      keep=None, stop_gap=stop_gap,
                                      return_poles=True, **kw)
    assert info["poles"][0]["result"].nshells == m
    w, W = _ed_poles(fc, U)
    d = 0.02*1.2 # the default width of both routes on this es
    _, A_ed = ysr.get_stm_spectrum(fc, es, U=U, mode="ED", submode="ED")
    assert np.max(np.abs(np.real(A_ed) - _lorentz(es, w, W, d))) < \
        1e-12*np.max(np.abs(A_ed))
    rule = info["sum_rule"][0]
    assert rule == pytest.approx(np.sum(W), rel=1e-12)
    inside = np.abs(w) < Delta
    assert info["weights"][0]["continuum"] == pytest.approx(
        np.sum(W[~inside]), abs=1e-12*rule)
    ref = _merged(w[inside], W[inside], 1e-9*Delta, 1e-14*rule)
    sub = info["subgap"][0]
    mine = _merged(sub["omega"], sub["weight"], 1e-9*Delta, 1e-14*rule)
    assert len(mine[0]) == len(ref[0]) > 0
    assert np.max(np.abs(mine[0] - ref[0])) < 1e-12
    assert np.max(np.abs(mine[1] - ref[1])) < 1e-12*rule
    gap = np.abs(es) < 0.9*Delta
    ref_in = _lorentz(es[gap], w[inside], W[inside], d)
    assert np.max(np.abs(A[gap] - ref_in)) < 1e-10*np.max(ref_in)
    return info


@pytest.mark.parametrize("ns,m,B", [(1, 4, 0.0), (2, 3, 0.02)])
def test_a_lead_given_by_hand_is_route_b_and_ed(ns, m, B):
    """A lead given by hand (spin_chain_on_metal(wilson=)) records no
    symmetric band, so the public call takes Route B on its own sites,
    once, with no twist: here a band whose density of states is
    1 + 0.6 e, so eps_n != 0, which Route A cannot take. Untruncated
    (keep=None, the stop between its last two scales) it is ED of fc: one
    spin on 4 Wilson sites at zero field (the route on multiplets), and
    two spins with the lead on the first one on 3 sites in a field (the
    abelian labels). Measured 3.3e-15 in the energy and 4.4e-16 of the
    sum rule in the weight of the subgap lines (2 and 4 of them), 2.1e-15
    on the continuum weight and 3.7e-14 of the peak on the curve in the
    gap."""
    Delta, U = 0.15, 0.3
    eps, t = wilsonchain.wilson_chain(m, Lambda=4.0, band=(-1.0, 1.0),
                                      dos=lambda e: 1.0 + 0.6*e, z=0.0)
    assert abs(eps[0]) > 0.1
    fc = ysr.spin_chain_on_metal(ns, m, site=[0], Js=0.2, JK=0.4, B=B,
                                 Delta=Delta, Lambda=4.0, wilson=(eps, t),
                                 itensor_version="python")
    info = _check_against_ed(fc, m, Delta, U)
    assert info["route"] == "B" and info["z"] == [0.0]
    assert info["poles"][0]["result"].su2 == (B == 0.0)
    with pytest.raises(ValueError):
        ysr.get_stm_spectrum(fc, np.zeros(1), submode="NRG", nz=2, keep=40)


def _merged(w, W, tol, floor):
    """Poles closer than tol summed, and those of weight below floor
    left out, in the order of energy."""
    o = np.argsort(w)
    out_w, out_W = [], []
    for x, y in zip(np.asarray(w)[o], np.asarray(W)[o]):
        if out_w and x - out_w[-1] < tol:
            out_W[-1] += y
        else:
            out_w.append(x)
            out_W.append(y)
    out_w, out_W = np.array(out_w), np.array(out_W)
    keep = out_W > floor
    return out_w[keep], out_W[keep]


def test_an_uncoupled_spin_has_no_subgap_energy_and_no_warning():
    """With JK = 0 by the arguments there is no bound state by
    construction: E_sub is None on every mesh, nothing warns and the run
    is converged, where the check of the edge used to warn that no state
    of the other parity is bound."""
    import warnings
    from dmrgpy import capabilities
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        warnings.simplefilter("ignore", capabilities.ExperimentalWarning)
        _, _, info = nrgpairing.pairing_spectrum(
            np.linspace(-0.3, 0.3, 31), JK=0.0, U=0.3, Delta=0.1, keep=200,
            nz=2, info=True)
    assert info["E_sub"] == [None, None] and info["E_sub_mean"] is None
    assert info["converged"]


def test_the_keep_check_warns_when_the_subgap_energy_moves():
    """The keep check is on by default. One spin at JK = 0.3 with keep 80
    has E_sub_mean 2.6e-4 Delta off keep 2000 and moves by 1.5e-2 Delta
    at keep 40, which warns naming keep; at keep 1000 it moves by 7e-9
    Delta and is 3e-11 off, and the keep check is silent."""
    import warnings
    kw = dict(JK=0.3, Js=0.5, Delta=0.01, info=True)
    es = np.linspace(-0.03, 0.03, 7)
    with pytest.warns(RuntimeWarning, match="raise keep"):
        _, _, small = nrgpairing.pairing_spectrum(es, keep=80, **kw)
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        _, _, big = nrgpairing.pairing_spectrum(es, keep=1000, **kw)
    assert not [r for r in rec if "KEEP_SUB_TOL" in str(r.message)]
    assert abs(small["E_sub_mean"] - big["E_sub_mean"]) > 1e-4*0.01
    assert big["certificate"]["keep_change_sub"] < 1e-6


def test_route_a_refuses_the_keywords_of_adaptive_broadening():
    """adaptive=, dz= and seed= would reach spectral_poles through the
    keywords of pairing_poles, and the slopes of the rotated chain are
    not built: they raise, one mechanism."""
    with pytest.raises(TypeError, match="adaptive"):
        nrgpairing.pairing_poles(n=3, JK=0.3, Delta=0.1, keep=None,
                                 adaptive=True)


@pytest.mark.parametrize("n,maxm,nsweeps,tol", [(10, 64, 12, 1e-3),
                                                (20, 96, 20, 1e-5)])
def test_route_a_against_dmrg_at_a_larger_size(n, maxm, nsweeps, tol):
    """The subgap energy E_odd - E_even of the last shell of Route A, with
    no stop rule on the chain of ysr.kondo_chain(n, Delta), is that of the
    DMRG sector solves of ysr.subgap_energies on "python", within the
    error of the DMRG solves (in units of Delta, measured 1.5e-4 on 10
    sites at maxm 64, 1.9e-5 at maxm 80; 9.3e-7 on 20 sites at maxm 96,
    1.5e-4 at maxm 64), while Route A gives -0.50775 on both lengths at
    keep 1000. The case of 20 sites runs in the full suite."""
    J, Delta, z = 0.4, 0.05, 0.3
    fc = ysr.kondo_chain(n, J=J, Delta=Delta, Lambda=4.0, z=z,
                         itensor_version="python")
    fc.maxm, fc.nsweeps = maxm, nsweeps
    ref = ysr.subgap_energies(fc)["E_ysr"]
    _, _, info = nrgpairing.pairing_poles(n=n, JK=J, Delta=Delta, z=z,
                                          keep=1000, Lambda=4.0,
                                          operators="ldos")
    assert info["E_parity"] == pytest.approx(ref, abs=tol*Delta)
