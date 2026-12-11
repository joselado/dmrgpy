"""Tests of the hand-over basis of a cluster head of spin S >= 1, closed
under SU(2) (su2= of nrgclustermps, the author's pick of 2026-12-11): the
left bases of the other members of the multiplet, (S^+)^k|GS>, join the
union, and their flip images give the members of negative M.

The head is a dimer with a strong ferromagnetic Hund coupling and a weak
hopping, half filled, coupled weakly through orbital 0 to 4 Wilson sites:
its lowest state at Nf = 6 is a triplet, found by the sector solve as
|1, 0>. The references are dense diagonalizations of the head chain in
each sector and the exact-shell route of test_nrgclustermps.py."""

import warnings

import numpy as np
import pytest

from dmrgpy import nrgclustermps, nrgmps, nrgspectral
from test_impurity_cluster_nrg import CLUSTERS
from test_nrgclustermps import (ES, TD, VERSIONS, exact_route,
                                head_sector_energies, hcluster, wilson)

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

# LEAD: measure. Particle-hole symmetric (e = -U/2 at mu = 0), Hund
# splitting 2 JH = 0.6 against a superexchange 4 t^2/U of about 0.01, and
# a coupling tD v_0 = 0.085, so J_K of about 0.06 is below the finite-size
# gap of 4 Wilson sites and the triplet is not screened.
TRIPLET = dict(e=[-0.5, -0.35], hop={(0, 1): 0.05}, U=[1.0, 0.7], Jp=0.0,
               JH=0.3)
V = [0.5, 0.0]
NH = 4
NF = 2 + NH
TIPS = {"o0": 0}
MAXM_TRUNCATED = 12 # LEAD: measure; the largest bond of the exact head is
# 64, and 16 at the bond of the hand-over at k0 = 1


def triplet_chain(version, maxm, nsweeps=20):
    eps, t = wilson(NH)
    return nrgclustermps.cluster_head_chain(hcluster(TRIPLET), V, TD, eps, t,
                                           mu=0.0, itensor_version=version,
                                           maxm=maxm, nsweeps=nsweeps)


def solved(fc, nf, sz=None):
    with warnings.catch_warnings():
        # a head below its exact bond dimension stops where the truncation
        # limits the energy
        warnings.filterwarnings(
            "ignore", message="the DMRG ground state did not converge")
        return nrgclustermps.sector_state(fc, nf, sz)


def multiplet_split(r):
    """The lowest level of (Q, 2) minus the lowest of (Q, 0) of the last
    shell of the tail r, Q the charge of its ground level, in units of the
    scale of that shell. Zero when the ground multiplet is a triplet and
    the spectrum is SU(2) symmetric; (Q, -2) is (Q, 2) by the flip
    average of the tail."""
    e = np.asarray(r.spectrum)
    q = r.labels[int(np.argmin(e))][0]
    low = {s: min(x for x, lab in zip(e, r.labels) if lab == (q, s))
           for s in (0, 2)}
    return (low[2] - low[0])/r.omega_n[-1]


def test_the_head_is_a_triplet_in_the_dense_reference():
    """The model: the lowest level of the head chain at Nf = 6 is in
    2Sz = 0 and 2, not in 4, so it is a triplet, and Nf = 6 is below
    Nf = 5 and 7. LEAD: measure the gaps; the bounds only ask for an
    exact degeneracy and an order."""
    eps, t = wilson(NH)
    ref = head_sector_energies(TRIPLET, V, eps, t, 0.0,
                               [(NF, 0), (NF, 2), (NF, 4), (NF - 1, 1),
                                (NF + 1, 1)])
    assert abs(ref[(NF, 2)] - ref[(NF, 0)]) < 1e-10
    assert ref[(NF, 4)] - ref[(NF, 2)] > 1e-3
    assert ref[(NF, 0)] < min(ref[(NF - 1, 1)], ref[(NF + 1, 1)])


@pytest.mark.parametrize("version", VERSIONS)
def test_exact_head_is_a_triplet_and_its_union_is_closed(version):
    """At maxm 64 the head state is exact. <S^2> = 2 (the norm of S^+|GS>
    squared, since M0 = 0), so S = 1 and one member, |1, 1>, joins the
    basis. On an exact head the union of the members is closed under the
    block spin, so the last shell of the tail has the triplet degenerate
    to rounding. LEAD: measure the split with su2 (bound 1e-8 of
    omega_N) and without it (not asserted)."""
    fc = triplet_chain(version, 64)
    c, e0 = solved(fc, NF, 0)
    eps, t = wilson(NH)
    ref = head_sector_energies(TRIPLET, V, eps, t, 0.0, [(NF, 0)])
    assert e0 == pytest.approx(ref[(NF, 0)], abs=1e-8) # LEAD: measure
    info, members = nrgclustermps.multiplet_members(c)
    assert info["S2"] == pytest.approx(2.0, abs=1e-8) # LEAD: measure
    assert info["S"] == 1.0 and info["M"] == 0.0
    assert info["members"] == 1 and len(members) == 1
    r = nrgclustermps.tail_poles(c, 1, TIPS, keep=None, basis="joined",
                                 su2=True)
    assert r.su2["S"] == 1.0 and r.su2["members"] == 1
    assert r.su2["S2"] == pytest.approx(2.0, abs=1e-8) # LEAD: measure
    assert abs(multiplet_split(r)) < 1e-8 # LEAD: measure


@pytest.mark.parametrize("version", VERSIONS)
def test_truncated_triplet_head_split_and_curve(version):
    """A head below its exact bond dimension (maxm 12, hand-over at k0 =
    1). Without su2 the joined basis of |1, 0> (2Sz = 0, so the plain
    basis) splits the triplet in the last shell of the tail; with su2
    the split is far smaller, and the curve of the tip is closer to the
    exact route (keep None on both). LEAD: measure every number here: the
    split without su2 (bound: above 1e-3 of omega_N, only that it is
    there), with su2 (bounds: 1e-3 of omega_N and a tenth of the split
    without), and the two errors of the curve in units of its peak."""
    np.random.seed(0)
    fc = triplet_chain(version, MAXM_TRUNCATED, nsweeps=10)
    c, _ = solved(fc, NF, 0)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        on = nrgclustermps.tail_poles(c, 1, TIPS, keep=None, basis="joined",
                                      su2=True)
    off = nrgclustermps.tail_poles(c, 1, TIPS, keep=None, basis="joined",
                                   su2=False)
    assert off.su2 is None
    assert on.su2["S"] == 1.0 and on.su2["members"] == 1
    # a member is built here, so it is warned as approximate exactly when
    # the mixing of the head is above SU2_TOL (LEAD: measure the mixing)
    warned = [w for w in caught if "are approximate" in str(w.message)]
    assert bool(warned) == (on.su2["mixing"] > nrgclustermps.SU2_TOL)
    assert off.chi <= MAXM_TRUNCATED < on.chi # LEAD: measure both chi
    s_on, s_off = abs(multiplet_split(on)), abs(multiplet_split(off))
    assert s_off > 1e-3 # LEAD: measure
    assert s_on < 1e-3 and s_on < 0.1*s_off # LEAD: measure
    eps, t = wilson(NH)
    rr = exact_route(TRIPLET, V, TIPS, eps, t, 0.0, 0.0)
    A = nrgspectral.curve(ES, *rr.by_operator["o0_up"], T=0.0, b=0.6)
    peak = np.max(A)

    def err(r):
        A1 = nrgspectral.curve(ES, *r.by_operator["o0_up"], T=0.0, b=0.6)
        d = np.abs(A1 - A)/peak
        return np.max(d[np.abs(ES) < r.omega_k0/2]), np.max(d)

    low_on, whole_on = err(on)
    low_off, whole_off = err(off)
    assert low_on < low_off # LEAD: measure the margin
    assert whole_on <= whole_off + 1e-3 # LEAD: measure


@pytest.mark.parametrize("version", VERSIONS)
def test_su2_false_never_builds_members(version, monkeypatch):
    """su2=False is the old route bit for bit: the multiplet is never
    measured and no member is built, for every basis."""
    np.random.seed(0)
    fc = triplet_chain(version, MAXM_TRUNCATED, nsweeps=10)
    c, _ = solved(fc, NF, 0)
    c5, _ = solved(fc, NF - 1)

    def refuse(*args, **kwargs):
        raise AssertionError("su2=False built a member")

    monkeypatch.setattr(nrgclustermps, "multiplet_members", refuse)
    for kw in (dict(basis="plain"), dict(basis="joined"),
               dict(basis="enriched"), dict(basis="joined", states=[c5])):
        kw.setdefault("states", None)
        r = nrgclustermps.tail_poles(c, 1, TIPS, keep=None, su2=False, **kw)
        assert r.su2 is None
    # "auto" with the plain basis is the plain basis, unmeasured
    r = nrgclustermps.tail_poles(c, 1, TIPS, keep=None, basis="plain",
                                 states=None)
    assert r.su2 is None


@pytest.mark.parametrize("version", VERSIONS)
def test_a_doublet_head_is_unchanged_by_auto(version):
    """A doublet head (the dimer of test_nrgclustermps.py on 3 Wilson
    sites at Nf = 5, maxm 8, below its exact bond dimension 16) has S =
    1/2 at M0 = 1/2, so no member: su2="auto" gives the poles and the last
    shell of su2=False bit for bit, on the joined basis (nrgmps
    ._joined_basis) and on the enriched one (the union), at T = 0.

    The truncated head is not an eigenstate of S^2: <S^2> was measured
    at 0.75660 on "python" and 0.75640 on v3 (Triton, 22228965), a
    mixing of 2.2e-3, above SU2_TOL. It is still a doublet and builds no
    member, since the number of members comes from the rounded S, and
    with no member nothing depends on <S^2>, so there is no warning.

    <S^2> is checked against what the energy of the state allows, not
    against the measured number. The state is in (Nf, 2Sz) = (5, 1), so
    it holds S = 1/2, 3/2 and 5/2 only, and H commutes with S^2. With
    w_S the weight of spin S and E_S the lowest level of that spin,
    E >= E_1/2 + w_3/2 (E_3/2 - E_1/2) + w_5/2 (E_5/2 - E_1/2), and
    <S^2> - 3/4 = 3 w_3/2 + 8 w_5/2. So
    <S^2> - 3/4 <= (E - E_1/2) max(3/(E_3/2 - E_1/2), 8/(E_5/2 - E_1/2))
    for every state of the sector, truncated or not. E_3/2 and E_5/2 are
    the lowest levels of the sectors 2Sz = 3 and 5."""
    np.random.seed(0)
    eps, t = wilson(3)
    fc = nrgclustermps.cluster_head_chain(hcluster(CLUSTERS["dimer"]),
                                          [1.0, 0.0], TD, eps, t, mu=0.12,
                                          itensor_version=version, maxm=8,
                                          nsweeps=10)
    c, _ = solved(fc, 5)
    ref = head_sector_energies(CLUSTERS["dimer"], [1.0, 0.0], eps, t, 0.12,
                               [(5, 1), (5, 3), (5, 5)])
    g3, g5 = ref[(5, 3)] - ref[(5, 1)], ref[(5, 5)] - ref[(5, 1)]
    assert g3 > 1e-6 and g5 > 1e-6 # the lowest level of Nf = 5 is a doublet
    # <H> of the exported state itself, the one <S^2> is measured on
    ex = nrgmps.Export(c)
    last = ex.L - 1
    energy = (ex.block_matrix(nrgmps.block_hamiltonian(c, last), last)[0, 0]
              / ex.overlap(ex, last)[0, 0])
    assert energy > ref[(5, 1)] - 1e-9
    bound = (energy - ref[(5, 1)])*max(3.0/g3, 8.0/g5)
    # LEAD: measure the bound. Below 0.625, half the distance to the
    # boundary of the rounding, the energies alone prove the doublet.
    assert bound < 0.625
    for basis in ("joined", "enriched"):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            a = nrgclustermps.tail_poles(c, 1, TIPS, keep=None, basis=basis,
                                         states=None)
        assert not [w for w in caught if "<S^2>" in str(w.message)]
        b = nrgclustermps.tail_poles(c, 1, TIPS, keep=None, basis=basis,
                                     states=None, su2=False)
        assert a.su2["S"] == 0.5 and a.su2["members"] == 0
        dev = a.su2["S2"] - 0.75
        assert -1e-12 < dev < bound + 1e-8
        assert a.su2["mixing"] == pytest.approx(dev/3.0, abs=1e-12)
        # the measured contamination is above the level at which members
        # would be warned as approximate, so the silence above is the
        # rule for a head with no member and not a clean head
        assert a.su2["mixing"] > nrgclustermps.SU2_TOL
        assert a.chi == b.chi
        for k in b.by_operator:
            for x, y in zip(a.by_operator[k], b.by_operator[k]):
                assert np.array_equal(x, y)
        assert np.array_equal(a.spectrum, b.spectrum)
        assert a.labels == b.labels


@pytest.mark.parametrize("version", VERSIONS)
def test_scan_states_get_their_members_at_finite_temperature(version):
    """At T > 0 the scan states join the basis (states="auto"), and each
    one of S >= 1 gets its own members: the count of members is that of
    the head plus S - M0 of every state, from the multiplet each one
    measures."""
    fc = triplet_chain(version, 64)
    c, _, en = nrgclustermps.charge_scan(fc)
    assert c.head_sector == dict(Nf=NF, Sz=0) # the dense order, LEAD: measure
    r = nrgclustermps.tail_poles(c, 1, TIPS, keep=None, T=0.03)
    assert r.states == [dict(Nf=NF - 1, Sz=1), dict(Nf=NF + 1, Sz=1)]
    assert r.su2["S"] == 1.0
    assert len(r.su2["states"]) == 2
    n = 1
    for inf in r.su2["states"]:
        assert inf["M"] == 0.5
        n += int(round(inf["S"] - inf["M"]))
        assert inf["members"] == int(round(inf["S"] - inf["M"]))
    assert r.su2["members"] == n


@pytest.mark.parametrize("version", VERSIONS)
def test_basis_change_builds_the_members_of_the_half_head(version,
                                                          monkeypatch):
    """head_tail_poles passes su2 to its certificates: basis_change hands
    over from the head solved again at maxm//2, and that head gets its own
    members, as the head of the result and the hand-over at k0 + 1."""
    np.random.seed(0)
    fc = triplet_chain(version, MAXM_TRUNCATED, nsweeps=10)
    c, _ = solved(fc, NF, 0)
    seen = []
    real = nrgclustermps.multiplet_members

    def spy(chain, *args, **kwargs):
        seen.append(chain)
        return real(chain, *args, **kwargs)

    monkeypatch.setattr(nrgclustermps, "multiplet_members", spy)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning) # uncalibrated bounds
        r, info = nrgclustermps.head_tail_poles(c, 1, TIPS, keep=None,
                                                Lambda=2.0, nkry=30,
                                                info=True)
    assert r.su2["members"] == 1
    # LEAD: measure; the half head at maxm 6 must pass graded_basis and
    # real_gauge for this, which the two spy asserts below do not need
    assert np.isfinite(info["basis_change"]["max"])
    assert any(ch is c for ch in seen)
    assert any(ch is not c for ch in seen) # the head at maxm//2


def test_refusals():
    """su2 is checked before any chain is built: a value other than
    "auto", True or False, and su2=True with the plain basis, which is
    left open under the flip R by design."""
    h = hcluster(TRIPLET)
    with pytest.raises(ValueError, match="su2 must be"):
        nrgclustermps.cluster_poles(h, V, 0.1, TIPS, su2="yes")
    with pytest.raises(ValueError, match="su2 must be"):
        nrgclustermps.cluster_poles(h, V, 0.1, TIPS, su2=1)
    with pytest.raises(ValueError, match="plain basis"):
        nrgclustermps.cluster_poles(h, V, 0.1, TIPS, basis="plain", su2=True)
    assert nrgclustermps._POLES_DEFAULTS["su2"] == "auto"
