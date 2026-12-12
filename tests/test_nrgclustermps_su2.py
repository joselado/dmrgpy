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

# Particle-hole symmetric (e = -U/2 at mu = 0), Hund splitting 2 JH = 0.6
# against a superexchange 4 t^2/U of about 0.01, and a coupling tD v_0 =
# 0.085 to Wilson sites with eps = 0 and hoppings 0.290, 0.277 and 0.290.
# The triplet is not screened on 4 Wilson sites. Measured by dense
# diagonalization (Triton, 2026-12-11): the lowest level of Nf = 6 is the
# triplet, the next level of the sector (6, 0) is a singlet 0.3464 above
# it, the next triplets are 0.3554 and 0.3638 above, the sector (6, 4) is
# 0.3725 above, and Nf = 5 and 7 are 0.1733 above.
TRIPLET = dict(e=[-0.5, -0.35], hop={(0, 1): 0.05}, U=[1.0, 0.7], Jp=0.0,
               JH=0.3)
V = [0.5, 0.0]
NH = 4
NF = 2 + NH
TIPS = {"o0": 0}
MAXM_TRUNCATED = 12 # the bonds of the exact head are 4, 16, 32, 16 and 4
# on both backends, 16 at the hand-over at k0 = 1. At maxm 12 and 10
# sweeps the head is 6.8e-4 (v3) to 9.1e-4 ("python", seeds 0 to 2) above
# the exact energy, with a discarded weight of 2.8e-4 to 3.4e-4 in its
# last sweep. v3 does not follow numpy's seed: two solves of this head in
# one process gave hand-over bases of 39 and 33 states with su2.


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
    Nf = 5 and 7. Measured, from dense matrices with no random start:
    E(6, 2) - E(6, 0) = 0 to the last digit printed, E(6, 4) - E(6, 2) =
    0.372481, and E(5, 1) - E(6, 0) = E(7, 1) - E(6, 0) = 0.173271, equal
    by the particle-hole symmetry. The two gaps are pinned to 1e-5, ten
    times their last digit, and the degeneracy to 1e-10, far above the
    rounding of two eigvalsh of matrices of order one."""
    eps, t = wilson(NH)
    ref = head_sector_energies(TRIPLET, V, eps, t, 0.0,
                               [(NF, 0), (NF, 2), (NF, 4), (NF - 1, 1),
                                (NF + 1, 1)])
    assert abs(ref[(NF, 2)] - ref[(NF, 0)]) < 1e-10
    assert ref[(NF, 4)] - ref[(NF, 2)] == pytest.approx(0.372481, abs=1e-5)
    for nf in (NF - 1, NF + 1):
        assert ref[(nf, 1)] - ref[(NF, 0)] == pytest.approx(0.173271,
                                                            abs=1e-5)


@pytest.mark.parametrize("version", VERSIONS)
def test_exact_head_is_a_triplet_and_its_union_is_closed(version):
    """At maxm 64 the head state is exact. <S^2> = 2 (the norm of S^+|GS>
    squared, since M0 = 0), so S = 1 and one member, |1, 1>, joins the
    basis. On an exact head the union of the members is closed under the
    block spin, so the last shell of the tail has the triplet degenerate
    to rounding.

    Measured on both backends (Triton, 2026-12-11): the energy is 2.3e-13
    above the dense one, <S^2> - 2 is 1.3e-15 and 4.4e-16, the basis has
    48 states (16 of |1, 0>, |1, 1> and |1, -1> each) and the split of
    the triplet is 2.6e-13 and 2.7e-13 of omega_N. The three bounds are
    1e-10, 400 times the energy error and the split, since the start of
    the solve is random; <S^2> moves at second order in the error of the
    state, so its bound has more room. Without su2 the basis has the 16
    states of |1, 0> and the split is 1.2488 omega_N: the tail then does
    not hold the members at all. The split is of order one, not a small
    anisotropy, and its bound, 1, is 20% below it."""
    fc = triplet_chain(version, 64)
    c, e0 = solved(fc, NF, 0)
    eps, t = wilson(NH)
    ref = head_sector_energies(TRIPLET, V, eps, t, 0.0, [(NF, 0)])
    assert e0 == pytest.approx(ref[(NF, 0)], abs=1e-10)
    info, members = nrgclustermps.multiplet_members(c)
    assert info["S2"] == pytest.approx(2.0, abs=1e-10)
    assert info["S"] == 1.0 and info["M"] == 0.0
    assert info["members"] == 1 and len(members) == 1
    r = nrgclustermps.tail_poles(c, 1, TIPS, keep=None, basis="joined",
                                 su2=True)
    assert r.su2["S"] == 1.0 and r.su2["members"] == 1
    assert r.su2["S2"] == pytest.approx(2.0, abs=1e-10)
    assert r.chi == 48
    assert abs(multiplet_split(r)) < 1e-10
    off = nrgclustermps.tail_poles(c, 1, TIPS, keep=None, basis="joined",
                                   su2=False)
    assert off.chi == 16
    assert abs(multiplet_split(off)) > 1.0


@pytest.mark.parametrize("version", VERSIONS)
def test_truncated_triplet_head_split_and_curve(version):
    """A head below its exact bond dimension (maxm 12, hand-over at k0 =
    1). The plain basis of |1, 0> splits the triplet in the last shell
    of the tail; with su2
    the split is far smaller, and the curve of the tip is closer to the
    exact route (keep None on both).

    Measured on Triton, 2026-12-11, on "python" at the seeds 0, 1 and 2
    and on three v3 solves (v3 does not follow the seed). The test keeps
    seed 0. One number stands out there: over the whole range the curve
    with su2 is 0.810 off on "python" at seed 0, and 0.938 and 0.940 at
    the seeds 1 and 2. The bounds hold for every run measured, and each
    one says its margin.
    - mixing of the head: 3e-9 to 2.4e-5, never warned. It is far below
      the discarded weight (3e-4), since for S above |M0| a singlet and
      a quintet move <S^2> in opposite directions ("python" seed 1 is
      below 2). Bound 1e-4, 4 times the largest.
    - states of the plain basis: 12 in every run. With su2: 45 to 47 on
      "python", 33 to 39 on v3. Bounds: above 24, 9 below the smallest,
      and at most 60, the head and two members of at most twice its
      bond (the bond of S^+_tot is 2).
    - split without su2: 1.286 to 1.320 omega_N. Bound 1, 22% below.
    - split with su2: 5.8e-4 to 7.0e-4 omega_N, 4.4e-4 to 5.4e-4 of the
      split without. Bounds 2e-3 for both, 2.9 and 3.7 times the
      largest. On the exact head it is 2.6e-13, so what is left is the
      truncation.
    - curve below half the hand-over scale, in units of the peak of the
      exact route: 0.0564 to 0.0665 off with su2, 0.12158 to 0.12169
      without. Bounds 0.09, 35% above the largest, and 0.11, 10% below.
    - curve over the whole range: 0.810 to 0.993 off with su2, 0.99982
      to 0.99989 without. Both are of order one, and that is not an
      error of the closure: the tail alone, on 12 to 47 of the 256
      states of the block, does not hold the weight above the hand-over
      scale, where the peak is. head_tail_poles takes that part from
      TASK. So the whole range only says that the closure does not make
      it worse (the smallest gain is 6.8e-3, on v3; bound 1e-3), and
      that without it the peak is missed (bound 0.99)."""
    np.random.seed(0)
    fc = triplet_chain(version, MAXM_TRUNCATED, nsweeps=10)
    c, _ = solved(fc, NF, 0)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        on = nrgclustermps.tail_poles(c, 1, TIPS, keep=None, basis="joined",
                                      su2=True)
    off = nrgclustermps.tail_poles(c, 1, TIPS, keep=None, basis="plain",
                                   su2=False)
    closed = nrgclustermps.tail_poles(c, 1, TIPS, keep=None,
                                      basis="joined", su2=False)
    assert off.su2 is None and closed.su2 is None
    # closed under R only (14 and 22 states on 2026-12-13, since a 2Sz = 0
    # head takes the joined basis): larger than the plain basis, smaller
    # than the one with the member
    assert MAXM_TRUNCATED <= closed.chi < on.chi
    assert on.su2["S"] == 1.0 and on.su2["members"] == 1
    # a member is built here, so it is warned as approximate exactly when
    # the mixing of the head is above SU2_TOL, which it is not
    warned = [w for w in caught if "are approximate" in str(w.message)]
    assert bool(warned) == (on.su2["mixing"] > nrgclustermps.SU2_TOL)
    assert on.su2["mixing"] < 1e-4 and not warned
    assert off.chi == MAXM_TRUNCATED
    assert 2*MAXM_TRUNCATED < on.chi <= 5*MAXM_TRUNCATED
    s_on, s_off = abs(multiplet_split(on)), abs(multiplet_split(off))
    assert s_off > 1.0
    assert s_on < 2e-3 and s_on < 2e-3*s_off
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
    assert low_on < 0.09 and low_off > 0.11
    assert whole_on < whole_off - 1e-3 and whole_off > 0.99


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

    The truncated head is not an eigenstate of S^2: <S^2> - 3/4 was
    measured at 6.604e-3 to 6.607e-3 on "python" (seeds 0 to 2) and at
    6.401e-3 on v3 (Triton, 2026-12-11), a mixing of 2.1e-3 to 2.2e-3,
    above SU2_TOL. It is still a doublet and builds no member, since the
    number of members comes from the rounded S, and with no member
    nothing depends on <S^2>, so there is no warning. The bounds 5e-3
    and 8e-3 are 22% below the smallest and 21% above the largest, and
    the lower one keeps the mixing above SU2_TOL, so the silence is the
    rule for a head with no member and not that of a clean head.

    <S^2> is checked against what the energy of the state allows, not
    against the measured number. The state is in (Nf, 2Sz) = (5, 1), so
    it holds S = 1/2, 3/2 and 5/2 only, and H commutes with S^2. With
    w_S the weight of spin S and E_S the lowest level of that spin,
    E >= E_1/2 + w_3/2 (E_3/2 - E_1/2) + w_5/2 (E_5/2 - E_1/2), and
    <S^2> - 3/4 = 3 w_3/2 + 8 w_5/2. So
    <S^2> - 3/4 <= (E - E_1/2) max(3/(E_3/2 - E_1/2), 8/(E_5/2 - E_1/2))
    for every state of the sector, truncated or not. E_3/2 and E_5/2 are
    the lowest levels of the sectors 2Sz = 3 and 5. Measured: the gaps
    are 0.2611 and 1.0935, the head is 5.72e-3 to 5.74e-3 above the
    exact energy, so the bound is 0.0657 to 0.0659, and <S^2> - 3/4 is
    0.097 to 0.101 of it."""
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
    # The rule is dev < bound, below, which holds for any state. This line
    # says that the bound is useful on this head: 0.2 is 3 times the
    # measured 0.066, and far under 0.625, half the distance to the
    # boundary of the rounding, so the energies alone prove the doublet.
    assert bound < 0.2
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
        assert 5e-3 < dev < 8e-3
        assert a.su2["mixing"] == pytest.approx(dev/3.0, abs=1e-12)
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
    measures.

    Measured on both backends (Triton, 2026-12-11): the scan finds
    Nf = 6, as the dense levels say (Nf = 5 and 7 are 0.1733 above), with
    every sector within 2.3e-13 of its dense energy (bound 1e-10, 400
    times that). The two scan states are doublets, <S^2> = 3/4 to ten
    digits, so they bring no member and the triplet head brings one: one
    member in all, and 112 states in the default basis."""
    fc = triplet_chain(version, 64)
    c, _, en = nrgclustermps.charge_scan(fc)
    assert c.head_sector == dict(Nf=NF, Sz=0)
    eps, t = wilson(NH)
    ref = head_sector_energies(TRIPLET, V, eps, t, 0.0, sorted(en))
    for key, e in en.items():
        assert e == pytest.approx(ref[key], abs=1e-10)
    r = nrgclustermps.tail_poles(c, 1, TIPS, keep=None, T=0.03,
                                 states=nrgclustermps.scan_states(c))
    assert r.states == [dict(Nf=NF - 1, Sz=1), dict(Nf=NF + 1, Sz=1)]
    assert r.su2["S"] == 1.0
    assert len(r.su2["states"]) == 2
    n = 1
    for inf in r.su2["states"]:
        assert inf["M"] == 0.5 and inf["S"] == 0.5
        assert inf["S2"] == pytest.approx(0.75, abs=1e-8)
        n += int(round(inf["S"] - inf["M"]))
        assert inf["members"] == int(round(inf["S"] - inf["M"]))
    assert r.su2["members"] == n == 1
    assert r.chi == 112


@pytest.mark.parametrize("version", VERSIONS)
def test_basis_change_builds_the_members_of_the_half_head(version,
                                                          monkeypatch):
    """head_tail_poles passes su2 to its certificates: basis_change hands
    over from the head solved again at maxm//2, and that head gets its own
    members, as the head of the result and the hand-over at k0 + 1.

    Measured on Triton, 2026-12-11: the half head at maxm 6 passes the
    real gauge (residual at most 1e-10) and graded_basis on both
    backends, it is a triplet with one member (mixing 3e-6 to 8.3e-4,
    the largest on v3 and just under SU2_TOL), and basis_change is 0.035
    to 0.055 of the peak on "python" (seeds 0 to 2, 0.042 at the seed 0
    of this test) and 0.028 to 0.036 on three v3 solves. The bounds are
    1e-3, 28 times below the smallest, and 0.2, 3.7 times the largest."""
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
    # the half head at maxm 6 must pass graded_basis and the real gauge
    # for this, which the two spy asserts below do not need
    assert 1e-3 < info["basis_change"]["max"] < 0.2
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
