"""Tests of nrgclustermps: a fermionic cluster and the first Wilson sites
as a DMRG head, handed over to the NRG tail of nrgspectral (steps 2 and
3 of docs/new_methods/impurity_cluster_nrg/mps_gpu_plan.md). The
references are the exact-shell route of test_impurity_cluster_nrg.py
(the cluster diagonalized whole, then the Wilson chain by the NRG at
keep None) and dense diagonalizations of the head chain."""

import warnings

import numpy as np
import pytest

from dmrgpy import cppext, nrgclustermps, nrgmps, nrgspectral, wilsonchain
from test_impurity_cluster_nrg import (CLUSTERS, cluster_h, cluster_shell,
                                       resolvent)

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

VERSIONS = ["python"] + ([3] if cppext.available(3) else [])
V3 = [3] if cppext.available(3) else []
SEEDS = (0, 1)
TD = 0.17


def hcluster(model):
    """hcluster(fc, pos) of nrgclustermps for a model of CLUSTERS, the same
    operator as cluster_h of test_impurity_cluster_nrg (mu apart)."""
    def h(fc, pos):
        out = 0
        for i in range(len(model["e"])):
            p = pos[i]
            out = out + model["e"][i]*(fc.Nup[p] + fc.Ndn[p])
            out = out + model["U"][i]*fc.Nup[p]*fc.Ndn[p]
        for (i, j), tt in model["hop"].items():
            out = out + tt*nrgclustermps._hop(fc, pos[i], pos[j])
        a, b = pos[0], pos[1]
        x = fc.Cdagup[a]*fc.Cup[b]*fc.Cdagdn[a]*fc.Cdn[b]
        out = out + model.get("Jp", 0.0)*(x + x.get_dagger())
        sp = lambda i: fc.Cdagup[i]*fc.Cdn[i]
        sz = lambda i: 0.5*(fc.Nup[i] - fc.Ndn[i])
        out = out - 2*model.get("JH", 0.0)*(
            sz(a)*sz(b) + 0.5*(sp(a)*sp(b).get_dagger()
                               + sp(a).get_dagger()*sp(b)))
        return out
    return h


def wilson(n):
    return wilsonchain.wilson_chain(n, Lambda=2.0, band=(-0.5, 0.5), z=0.3,
                                    mesh="zp")


def exact_route(model, v, tips, eps, t, mu, T, **kw):
    """The exact-shell route: the cluster whole, then the chain at keep
    None."""
    st = cluster_shell(model, v, tips, mu=mu)
    st = nrgspectral.StartShell(st.E, st.F, st.ops, st.shift, anti=st.anti,
                                omega=0.5, info=st.info)
    return nrgspectral.spectral_poles(st, eps, np.concatenate([[TD], t]),
                                      keep=None, T=T, **kw)


def whole_block(c, k0):
    """The Export of c with identity isometries on the block of the Wilson
    site k0: the hand-over basis is then the whole space of the block, and
    the head route is the exact route whatever the state."""
    p = len(c.impurity) + k0
    ex = nrgmps.Export(c)
    ex.As = [np.eye(4**(j + 1)).reshape(4**j, 4, 4**(j + 1))
             for j in range(p + 1)] + list(ex.As[p + 1:])
    return ex


def max_deviation(r, rr):
    return max(np.max(np.abs(resolvent(*r.by_operator[k])
                             - resolvent(*rr.by_operator[k])))
               for k in rr.by_operator)


# (cluster, v, order, [(T, k0), ...]): one orbital and a combination, the
# default order (which moves the orbital of largest |v| next to the bath)
# and an explicit one
M1_CASES = [
    ("dimer", [1.0, 0.0], None, [(0.0, 0), (0.0, 1), (0.03, 0), (0.03, 1)]),
    ("dimer", [0.6, 0.8], [1, 0], [(0.0, 1), (0.03, 0)]),
    ("trimer", [0.0, 1.0, 0.0], None, [(0.0, 1)]),
    ("trimer", [0.6, 0.0, 0.8], [2, 0, 1], [(0.03, 0)]),
]


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("name,v,order,points", M1_CASES)
def test_whole_block_handover_is_the_exact_route(version, name, v, order,
                                                 points):
    """M1 of the plan: with the whole block as the hand-over basis
    (identity isometries) the head route is the exact-shell route of the
    same chain, which checks the fermion signs of the head, mu and the
    coupling vector (measured up to 1.7e-11 on the resolvent, sum rule to
    1e-12, in the prototype)."""
    model = CLUSTERS[name]
    no = len(v)
    tips = {"o%d" % u: u for u in range(no)}
    eps, t = wilson(3)
    mu = 0.12
    fc = nrgclustermps.cluster_head_chain(hcluster(model), v, TD, eps, t,
                                          mu=mu, order=order,
                                          itensor_version=version, maxm=64)
    if order is None:
        assert fc.orbital_pos[int(np.argmax(np.abs(v)))] == no - 1
    c, _ = nrgclustermps.sector_state(fc, no + 3)
    for T, k0 in points:
        rr = exact_route(model, v, tips, eps, t, mu, T, bins_per_decade=None)
        r = nrgclustermps.tail_poles(c, k0, tips, keep=None, T=T,
                                     basis="plain", export=whole_block(c, k0),
                                     states=None, bins_per_decade=None)
        assert r.chi == 4**(no + k0 + 1)
        assert max_deviation(r, rr) < 1e-9
        assert r.sum_rule == pytest.approx(no, abs=1e-9)
        assert r.total == pytest.approx(r.sum_rule, abs=1e-9)


@pytest.mark.parametrize("version", ["python"])
def test_whole_block_unions_are_the_exact_route(version):
    """The union of the enriched basis, and the union over two sector
    states, built on the whole block, span the block and give the exact
    route: this checks the Gram step, the grading of a union and the
    matrix elements between the bases of two sessions. It cannot check
    a^dag and a applied to the left tensors, since the span is the whole
    block whatever they give; the sum-rule test below does."""
    model = CLUSTERS["dimer"]
    v = [0.6, 0.8]
    tips = {"o0": 0, "o1": 1}
    eps, t = wilson(3)
    mu = 0.12
    fc = nrgclustermps.cluster_head_chain(hcluster(model), v, TD, eps, t,
                                          mu=mu, itensor_version=version,
                                          maxm=64)
    c, _ = nrgclustermps.sector_state(fc, 5)
    c2, _ = nrgclustermps.sector_state(fc, 4)
    rr = exact_route(model, v, tips, eps, t, mu, 0.03, bins_per_decade=None)
    for kw in (dict(basis="enriched", states=None),
               dict(basis="joined", states=[c2])):
        r = nrgclustermps.tail_poles(c, 0, tips, keep=None, T=0.03,
                                     export=whole_block(c, 0),
                                     bins_per_decade=None, **kw)
        assert r.chi == 64
        assert max_deviation(r, rr) < 1e-9
        assert r.total == pytest.approx(r.sum_rule, abs=1e-9)


def sparse_modes(nm):
    """Jordan-Wigner annihilation operators of nm modes, sparse (the
    operators of modes() of test_impurity_cluster_nrg)."""
    from scipy import sparse
    Z = sparse.diags([1.0, -1.0])
    a = sparse.csr_matrix(np.array([[0.0, 1.0], [0.0, 0.0]]))
    out = []
    for j in range(nm):
        m = sparse.identity(1, format="csr")
        for o in [Z]*j + [a] + [sparse.identity(2)]*(nm - j - 1):
            m = sparse.kron(m, o, format="csr")
        out.append(m)
    return out


def head_sector_energies(model, v, eps, t, mu, sectors):
    """The lowest energy of the head chain in each sector (Nf, 2Sz), by a
    dense diagonalization restricted to the sector."""
    no, nh = len(v), len(eps)
    c = sparse_modes(2*(no + nh))
    cu, cd = c[0:2*no:2], c[1:2*no:2]
    fu, fd = c[2*no::2], c[2*no+1::2]
    H = cluster_h(cu, cd, mu=mu, **model)
    for cc, ff in ((cu, fu), (cd, fd)):
        d = sum(v[i]*cc[i] for i in range(no))
        h = d.T @ ff[0]
        H = H + TD*(h + h.T)
        for k in range(nh):
            H = H + eps[k]*ff[k].T @ ff[k]
        for k in range(nh - 1):
            h = ff[k].T @ ff[k + 1]
            H = H + t[k]*(h + h.T)
    H = H.tocsr()
    nup = sum((m.T @ m).diagonal() for m in c[0::2])
    ndn = sum((m.T @ m).diagonal() for m in c[1::2])
    N, S2 = np.round(nup + ndn).astype(int), np.round(nup - ndn).astype(int)
    out = {}
    for nf, s2 in sectors:
        ix = np.where((N == nf) & (S2 == s2))[0]
        out[(nf, s2)] = float(np.linalg.eigvalsh(
            H[ix][:, ix].toarray())[0])
    return out


@pytest.mark.parametrize("version", V3)
@pytest.mark.parametrize("seed", [1])
def test_charge_scan_and_the_sum_rule_of_the_enriched_basis(version, seed):
    """The charge scan of a dimer on 4 Wilson sites, coupled through a
    combination of its orbitals, finds the doublet Nf = 5 (0.13 below
    Nf = 6), with the energy of every sector against a dense
    diagonalization in that sector (measured 4e-13 at maxm 64, and up to
    1.6e-8 for the scan at maxm 32). At maxm = 64 the head state is
    exact, and at k0 = 1 the right part of the chain holds 16 states, so
    the plain basis has 16 of the 256 states of the block and holds 2.7%
    of the sum rule of the tip on the bath orbital, the joined one 5.7%
    (32 states) and its union with the ground state of Nf = 6 14% (48
    states), while the enriched basis (132 states) holds all of it
    (measured to 2.4e-14), which checks a^dag and a applied to the left
    tensors. Seeds 0 to 3 and 7 gave the same numbers on both backends:
    these heads converge to one state whatever the start.

    The 48 states are the union without the SU(2) closure (su2=False).
    The lowest level of Nf = 6 is a triplet, solved as |1, 0>, and with
    su2="auto", the default since 2026-12-11, the left bases of |1, 1>
    and of its flip image |1, -1> join too, 16 vectors each: 80 states
    (measured on both backends, Triton 22228965). The check of that
    count is the same basis built by hand, su2=False with the ground
    state of the sector (6, 2) joined, whose flip image the joined basis
    adds itself."""
    np.random.seed(seed)
    model = CLUSTERS["dimer"]
    v = [0.6, 0.8]
    eps, t = wilson(4)
    fc = nrgclustermps.cluster_head_chain(hcluster(model), v, TD, eps, t,
                                          mu=0.0, itensor_version=version,
                                          maxm=64)
    c, e0, en = nrgclustermps.charge_scan(fc)
    ref = head_sector_energies(model, v, eps, t, 0.0, sorted(en))
    # Nf = 5 is n0 - 1, the edge of the first span, so the scan goes on to
    # Nf = 4, which is higher (SCAN_EXTEND)
    assert sorted(en) == [(4, 0), (5, 1), (6, 0), (7, 1)]
    assert c.head_scan["span"] == (4, 7) and c.head_scan["extended"] == 1
    assert c.head_sector == dict(Nf=5, Sz=1)
    assert c.head_scan["scan_maxm"] == nrgclustermps.SCAN_MAXM
    assert e0 == pytest.approx(ref[(5, 1)], abs=1e-8)
    for key, e in en.items(): # the scan at maxm 32, variational
        assert ref[key] - 1e-9 < e < ref[key] + 1e-6
    tips = {"o1": 1}
    plain = nrgclustermps.tail_poles(c, 1, tips, keep=None, basis="plain")
    joined = nrgclustermps.tail_poles(c, 1, tips, keep=None, basis="joined")
    enr = nrgclustermps.tail_poles(c, 1, tips, keep=None, basis="enriched")
    c6, _ = nrgclustermps.sector_state(fc, 6)
    union = nrgclustermps.tail_poles(c, 1, tips, keep=None, basis="joined",
                                     states=[c6], su2=False)
    assert plain.chi == 16 and joined.chi == 32 and union.chi == 48
    weight = lambda r: np.sum(r.by_operator["o1_up"][1])
    assert weight(plain) < weight(joined) < weight(union) < 0.5
    # the closure: the Nf = 6 state is a triplet in the dense reference,
    # su2 measures it as one, and its member gives the basis built by hand
    ref6 = head_sector_energies(model, v, eps, t, 0.0,
                                [(6, 0), (6, 2), (6, 4)])
    assert abs(ref6[(6, 2)] - ref6[(6, 0)]) < 1e-10
    assert ref6[(6, 4)] - ref6[(6, 2)] > 1e-6
    closed = nrgclustermps.tail_poles(c, 1, tips, keep=None, basis="joined",
                                      states=[c6])
    assert closed.su2["S"] == 0.5 and closed.su2["members"] == 1
    assert closed.su2["states"][0]["S"] == 1.0
    assert closed.chi == 80
    c62, _ = nrgclustermps.sector_state(fc, 6, 2)
    hand = nrgclustermps.tail_poles(c, 1, tips, keep=None, basis="joined",
                                    states=[c6, c62], su2=False)
    assert hand.chi == closed.chi
    # The two bases come from two solves, the member from S^+ on the
    # state of (6, 0) and the other from the state of (6, 2), each a
    # state to about the square root of its energy error (4e-13 at maxm
    # 64, so about 1e-6), and the weight moves at first order in that.
    # Measured: 0.316011 for both, 1.1e-8 apart at most (v3, seed 0),
    # against 0.144781 without the closure.
    assert weight(closed) == pytest.approx(weight(hand), abs=1e-5)
    # a larger span holds more of the sum rule
    assert weight(union) < weight(closed) + 1e-8
    assert 32 < enr.chi < 256
    assert enr.sum_rule == pytest.approx(1.0, abs=1e-12)
    assert weight(enr) == pytest.approx(1.0, abs=1e-6)
    assert enr.head_energy == pytest.approx(e0, abs=1e-14)
    assert enr.sector == dict(Nf=5, Sz=1)
    assert enr.sector_energies == en


ES = np.concatenate([-0.6*np.logspace(0, -4, 200),
                     0.6*np.logspace(-4, 0, 200)])
_EXACT = {}


def exact_curve():
    """A(w) of the tip on the bath orbital of the dimer on 5 Wilson sites,
    by the exact route (cached: 11 s)."""
    if not _EXACT:
        eps, t = wilson(5)
        rr = exact_route(CLUSTERS["dimer"], [1.0, 0.0], {"o0": 0}, eps, t,
                         0.3, 0.0)
        _EXACT["A"] = nrgspectral.curve(ES, *rr.by_operator["o0_up"], T=0.0,
                                        b=0.6)
    return _EXACT["A"]


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("seed", SEEDS)
def test_truncated_handover_against_the_exact_route(version, seed):
    """A truncated hand-over basis against the exact route at keep None:
    the dimer coupled through orbital 0 on 5 Wilson sites, a doublet
    (Nf = 7), maxm = 24, hand-over at k0 = 1, where the right part holds
    64 states and the block 256. Measured on both backends and seeds 0
    to 3 and 7, which gave the same numbers, in units of the peak of A:
    the plain basis (24 states) 0.99 below w_join/2, the joined one (48
    states) 5.6e-2 there and 0.19 over the whole curve, the enriched one
    (206 states) 1.55e-2 there and 1.7e-2 over the whole curve, with its
    tail weight 1 - 5.4e-6 (the head state is not exact at maxm 24). The
    bounds are about three times these. At k0 = 2 the tail has two sites
    and the joined and enriched bases were 73% and 40% off below
    w_join/2, so the test hands over at k0 = 1."""
    np.random.seed(seed)
    eps, t = wilson(5)
    fc = nrgclustermps.cluster_head_chain(hcluster(CLUSTERS["dimer"]),
                                          [1.0, 0.0], TD, eps, t, mu=0.3,
                                          itensor_version=version, maxm=24,
                                          nsweeps=10)
    with warnings.catch_warnings():
        # 10 sweeps at maxm 24 stop where the truncation limits the energy
        warnings.filterwarnings(
            "ignore", message="the DMRG ground state did not converge")
        c, _ = nrgclustermps.sector_state(fc, 7)
    A = exact_curve()
    peak = np.max(A)
    for basis, chi, below, whole in (("joined", 48, 0.15, None),
                                     ("enriched", None, 0.05, 0.05)):
        r = nrgclustermps.tail_poles(c, 1, {"o0": 0}, keep=None,
                                     basis=basis)
        err = np.abs(nrgspectral.curve(ES, *r.by_operator["o0_up"], T=0.0,
                                       b=0.6) - A)/peak
        assert np.max(err[np.abs(ES) < r.omega_k0/2]) < below, basis
        if whole is not None:
            assert np.max(err) < whole
        if chi is not None:
            assert r.chi == chi
        else:
            assert 48 < r.chi < 256
            assert np.sum(r.by_operator["o0_up"][1]) == pytest.approx(
                1.0, abs=2e-5)


@pytest.mark.parametrize("version", V3)
@pytest.mark.parametrize("v,order", [([0.6, 0.8], [1, 0])])
def test_task_on_an_exact_head_is_the_exact_route(version, v, order):
    """TASK on the head state alone (tip_task_poles), on a head whose
    state is exact (the dimer on 3 Wilson sites, maxm 64 where 16 is
    exact, mu = 0.12), against the exact route of the same finite chain,
    for a tip on site 0 and a tip behind the Jordan-Wigner string of site
    0. With exact bonds the one-site tangent space holds the whole space
    orthogonal to the state, so the poles are those of the chain. This
    pins the string of a^dag inside the head, the electron poles at +w
    and the hole poles at -w of the tail's convention, and the average
    of the two spins (weight 1/2 each). Measured on "python" up to 9e-12
    of the resolvent, the weight 1 to 1e-15, at nkry 60, 150 and 300."""
    model = CLUSTERS["dimer"]
    eps, t = wilson(3)
    tips = {"o0": 0, "o1": 1}
    fc = nrgclustermps.cluster_head_chain(hcluster(model), v, TD, eps, t,
                                          mu=0.12, order=order,
                                          itensor_version=version, maxm=64)
    c, e0 = nrgclustermps.sector_state(fc, 5)
    rr = exact_route(model, v, tips, eps, t, 0.12, 0.0, bins_per_decade=None)
    for name, u in tips.items():
        p = nrgclustermps.tip_task_poles(c, u, nkry=60)
        o, w = rr.by_operator[name + "_up"]
        ref = resolvent(o, w)
        dev = np.max(np.abs(resolvent(p["omega"], p["weight"]) - ref))
        assert dev < 1e-9*np.max(np.abs(ref))
        assert np.sum(p["weight"]) == pytest.approx(1.0, abs=1e-12)
        assert p["sum_rule"] == pytest.approx(1.0, abs=1e-12)
        assert p["e0"] == pytest.approx(e0, abs=1e-10)
    c.head_energy = e0 + 0.01 # as if the session held another state
    with pytest.raises(RuntimeError, match="not the head state"):
        nrgclustermps.tip_task_poles(c, 0, nkry=2)


@pytest.mark.parametrize("version", VERSIONS)
def test_joined_basis_with_task_against_the_exact_route(version):
    """The default route of the cluster head (the author's pick of
    2026-12-11): the joined hand-over basis with TASK on the head above
    w_join, joined by the fade of nrgmps.join_share, on the truncated
    head of test_truncated_handover_against_the_exact_route (maxm 24, k0
    = 1), window Lambda = 2. Measured on both backends, in units of the
    peak of A over the whole curve: the joined tail alone (task=False,
    kept below w_join) 0.36, with TASK 0.074 with the fade and 0.080 with
    the step; the enriched basis with TASK 1.66e-2. TASK misses 1e-15 of
    the sum rule of the tip and moved nothing between nkry 30 and 200
    (at window 1.15, seeds 0 and 1). The bounds are about twice these."""
    np.random.seed(0)
    eps, t = wilson(5)
    fc = nrgclustermps.cluster_head_chain(hcluster(CLUSTERS["dimer"]),
                                          [1.0, 0.0], TD, eps, t, mu=0.3,
                                          itensor_version=version, maxm=24,
                                          nsweeps=10)
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", message="the DMRG ground state did not converge")
        c, _ = nrgclustermps.sector_state(fc, 7)
    A = exact_curve()
    peak = np.max(A)

    def err(**kw):
        r = nrgclustermps.head_tail_poles(c, 1, {"o0": 0}, keep=None,
                                          Lambda=2.0, nkry=30, **kw)
        A1 = nrgspectral.curve(ES, *r.by_operator["o0_up"], T=0.0, b=0.6)
        return np.max(np.abs(A1 - A))/peak, r

    alone, _ = err(task=False)
    fade, r = err()
    cut, _ = err(join="cut")
    enr, _ = err(basis="enriched")
    assert alone > 0.3
    assert fade < 0.15 and cut < 0.16
    assert enr < 0.03
    assert r.basis == "joined" and r.join == "fade" and r.window == 2.0
    p = r.task["o0_up"]
    assert abs(p["missing_weight"]) < 1e-10
    assert np.sum(r.weight) == pytest.approx(1.0, abs=0.05)


@pytest.mark.parametrize("version", ["python"])
def test_the_scan_states_join_the_basis_at_finite_temperature(version):
    """The author's pick of 2026-12-11: at T > 0 the ground states of the
    other sectors of the charge scan join the hand-over basis
    (states="auto", scan_states), at T = 0 none does. On the doublet of
    test_charge_scan_and_the_sum_rule_of_the_enriched_basis, measured on
    both backends: plain, joined and enriched hold 16, 32 and 132 states
    at T = 0 and 48, 80 and 240 at T = 0.03, the sectors (6, 0) and (7, 1)
    solved once at maxm 64 and cached. A head of sector_state has no scan
    and warns at T > 0.

    Those counts are the bases without the SU(2) closure (su2=False).
    The state of (6, 0) is the member |1, 0> of a triplet (the dense
    check is in test_charge_scan_and_the_sum_rule_of_the_enriched_basis),
    so with su2="auto", the default since 2026-12-11, the joined basis at
    T = 0.03 also holds the left bases of |1, 1> and |1, -1>, 16 vectors
    each: 112 states (measured on both backends, Triton 22228965). The
    plain basis is left as it is, and at T = 0 no state joins a doublet
    head, so nothing moves there."""
    model = CLUSTERS["dimer"]
    eps, t = wilson(4)
    fc = nrgclustermps.cluster_head_chain(hcluster(model), [0.6, 0.8], TD,
                                          eps, t, itensor_version=version,
                                          maxm=64)
    c, e0, en = nrgclustermps.charge_scan(fc)
    tips = {"o1": 1}
    # the neighbours Nf = 4 and 6 of the head Nf = 5 (the scan went on to
    # Nf = 4, since Nf = 5 is n0 - 1); before 2026-12-12 they were the two
    # other sectors of the first span, Nf = 6 and 7, and the bases held 48,
    # 80 and 240 states, 48, 112 and 240 with the closure
    scan = [dict(Nf=4, Sz=0), dict(Nf=6, Sz=0)]
    # (T, su2, the three chi, the states joined, the members joined),
    # measured on both backends (2026-12-12)
    for T, su2, chis, states, members in (
            (0.0, False, (16, 32, 132), [], None),
            (0.0, "auto", (16, 32, 132), [], 0),
            (0.03, False, (48, 64, 196), scan, None),
            (0.03, "auto", (48, 96, 204), scan, 1)):
        for basis, chi in zip(("plain", "joined", "enriched"), chis):
            # the scan states alone; states="auto" adds the spin state of
            # 2Sz + 2 (spin_states), tested in
            # test_the_spin_state_of_the_head_charge_joins_the_basis_at_finite_temperature
            st = nrgclustermps.scan_states(c) if T > 0 else "auto"
            r = nrgclustermps.tail_poles(c, 1, tips, keep=None, T=T,
                                         basis=basis, su2=su2, states=st)
            assert r.states == states
            assert r.chi == chi
            if su2 is False or basis == "plain":
                assert r.su2 is None
            else:
                assert r.su2["members"] == members
    st = c.head_scan["states"]
    assert [s.maxm for s in st] == [64, 64]
    assert nrgclustermps.scan_states(c)[0] is st[0]
    # the enriched basis holds the sum rule to 1.1e-5 (both backends; to
    # 1e-5 with Nf = 6 and 7 joined)
    assert np.sum(r.by_operator["o1_up"][1]) == pytest.approx(1.0, abs=3e-5)
    c5, _ = nrgclustermps.sector_state(fc, 5)
    with pytest.warns(RuntimeWarning, match="has none"):
        nrgclustermps.tail_poles(c5, 1, tips, keep=None, T=0.03)
    with pytest.raises(ValueError, match="charge_scan"):
        nrgclustermps.scan_states(c5)


def test_refusals():
    """v2 and julia_live are refused before a chain is built, and so are a
    cluster Hamiltonian with a complex coefficient (no real gauge), a
    complex coupling vector, a term outside the cluster and an order that
    is not a permutation. A Hund term written with Sy is real and passes."""
    model = CLUSTERS["dimer"]
    eps, t = wilson(3)
    for version in (2, "julia_live"):
        with pytest.raises(NotImplementedError, match="\"python\" or 3"):
            nrgclustermps.cluster_head_chain(hcluster(model), [1.0, 0.0],
                                             TD, eps, t,
                                             itensor_version=version)

    def complex_hop(fc, pos):
        h = fc.Cdagup[pos[0]]*fc.Cup[pos[1]] + fc.Cdagdn[pos[0]]*fc.Cdn[pos[1]]
        return 0.3j*h + (0.3j*h).get_dagger()
    with pytest.raises(ValueError, match="The real gauge"):
        nrgclustermps.cluster_head_chain(complex_hop, [1.0, 0.0], TD, eps, t,
                                         itensor_version="python")

    def hund_with_sy(fc, pos):
        a, b = pos
        return 0.1*(fc.Sx[a]*fc.Sx[b] + fc.Sy[a]*fc.Sy[b] + fc.Sz[a]*fc.Sz[b])
    fc = nrgclustermps.cluster_head_chain(hund_with_sy, [1.0, 0.0], TD, eps,
                                          t, itensor_version="python")
    assert fc.orbital_pos == [1, 0]
    with pytest.raises(ValueError, match="must be real"):
        nrgclustermps.cluster_head_chain(hund_with_sy, [1.0, 0.5j], TD, eps,
                                         t, itensor_version="python")
    with pytest.raises(ValueError, match="outside the cluster"):
        nrgclustermps.cluster_head_chain(lambda fc, pos: fc.Nup[2],
                                         [1.0, 0.0], TD, eps, t,
                                         itensor_version="python")
    with pytest.raises(ValueError, match="permutation"):
        nrgclustermps.cluster_head_chain(hund_with_sy, [1.0, 0.0], TD, eps,
                                         t, order=[0, 0],
                                         itensor_version="python")


# The certificates of head_tail_poles(info=True) (step 4 of the plan,
# section 7). The bounds are provisional; the calibration on M2 and M3 is
# docs/new_methods/impurity_cluster_nrg/calibrate_certificates.py.
INFO_KEYS = {"basis_change", "handover_change", "tail_against_task",
             "ecut_next", "ecut_next_min",
             "tail_weight", "task_missing", "task_krylov", "task_precision",
             "converged",
             "cost", "bounds"}


def exact_head(version, nh=3):
    """The dimer coupled through orbital 0 on nh Wilson sites, mu = 0.12,
    solved in Nf = nh + 2 at maxm 64: on 3 Wilson sites the largest bond
    of the exact state is 16, so the head at maxm//2 = 32 is exact too."""
    eps, t = wilson(nh)
    fc = nrgclustermps.cluster_head_chain(hcluster(CLUSTERS["dimer"]),
                                          [1.0, 0.0], TD, eps, t, mu=0.12,
                                          itensor_version=version, maxm=64)
    c, _ = nrgclustermps.sector_state(fc, nh + 2)
    return c


def curves(by_op, keys, T=0.0, b=0.6, **kw):
    return {k: nrgspectral.curve(ES, *by_op[k], T=T, b=b, **kw) for k in keys}


@pytest.mark.parametrize("version", ["python"])
def test_info_contract_and_the_two_changes_on_an_exact_head(version):
    """The contract of info=True, on the exact head of exact_head: the
    default return is the ClusterHeadTailSpectrum alone, info=True returns
    the same spectrum and a dict with exactly the keys of INFO_KEYS, and
    the two changes are what their docstring says, recomputed here from
    the half head that the call caches on c and from two tails at k0 = 0
    and 1 (to 1e-10 of the peak). Since the head at maxm 64 and at 32 are
    both exact, basis_change is zero up to the accuracy of the two solves
    (not measured; the bound passed on 2026-12-11). handover_change is not zero here: the hand-over
    basis is a Schmidt basis, not the whole block (the whole-block test
    below gives zero); only its definition is pinned. A head without its
    source, and export= with info=True, raise naming check_basis=False."""
    c = exact_head(version)
    tips = {"o0": 0, "o1": 1}
    # raw poles: the two heads differ by rounding, which can move a pole
    # across the edge of a bin
    kw = dict(keep=None, Lambda=2.0, nkry=60, bins_per_decade=None)
    r0 = nrgclustermps.head_tail_poles(c, 0, tips, **kw)
    assert isinstance(r0, nrgclustermps.ClusterHeadTailSpectrum)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning) # handover_change
        out = nrgclustermps.head_tail_poles(c, 0, tips, info=True, es=ES,
                                            b=0.6, **kw)
    r, info = out
    assert set(info) == INFO_KEYS
    for k in r0.by_operator:
        for x, y in zip(r.by_operator[k], r0.by_operator[k]):
            assert np.max(np.abs(x - y)) < 1e-10
    keys = sorted(r.by_operator)
    assert set(info["basis_change"]) == set(keys) | {"max"}
    assert set(info["handover_change"]) == set(keys) | {"max"}
    assert isinstance(info["ecut_next"], np.ndarray)
    assert info["ecut_next_min"] is None # keep=None cuts nothing
    assert set(info["tail_weight"]) == set(keys)
    assert set(info["task_missing"]) == set(keys)
    assert max(abs(x) for x in info["task_missing"].values()) < 1e-10
    assert isinstance(info["converged"], bool)
    assert set(info["cost"]) == {"scan", "result", "basis_change",
                                 "handover_change", "task", "total"}
    assert info["cost"]["scan"] is None # filled by cluster_poles
    assert all(info["cost"][k] >= 0.0 for k in info["cost"] if k != "scan")
    assert set(info["task_krylov"]) == set(keys)
    assert all(x["converged"] for x in info["task_krylov"].values())
    assert info["bounds"]["basis_change"] == nrgclustermps.BASIS_CHANGE_TOL
    assert info["bounds"]["tail_weight"] is None # joined basis
    # the certificates are read as spectrum() reads the curves
    wn = float(r.tail.omega_n[-1])
    read = dict(omega_N=wn, floor=min(30.0*wn, 0.1*r.omega_k0))
    A = curves(r.by_operator, keys, **read)
    peak = {k: np.max(np.abs(A[k])) for k in keys}
    # basis_change: the same route on the half head, recomputed
    (ch,) = c.head_half.values()
    assert ch.maxm == 32 and ch.head_sector == c.head_sector
    rh = nrgclustermps.head_tail_poles(ch, 0, tips, w_join=r.w_join,
                                       window=r.window, **kw)
    Ah = curves(rh.by_operator, keys, **read)
    for k in keys:
        d = np.max(np.abs(A[k] - Ah[k]))/peak[k]
        assert info["basis_change"][k] == pytest.approx(d, abs=1e-10)
    assert info["basis_change"]["max"] < 1e-8
    # handover_change: the tails alone at k0 = 0 and 1, below w_join/2
    t0 = nrgclustermps.tail_poles(c, 0, tips, keep=None,
                                  bins_per_decade=None)
    t1 = nrgclustermps.tail_poles(c, 1, tips, keep=None,
                                  bins_per_decade=None)
    A0 = curves(t0.by_operator, keys, **read)
    A1 = curves(t1.by_operator, keys, **read)
    low = np.abs(ES) < 0.5*min(t0.omega_k0, t1.omega_k0)
    for k in keys:
        d = np.max(np.abs(A0[k] - A1[k])[low])/peak[k]
        assert info["handover_change"][k] == pytest.approx(d, abs=1e-10)
    with pytest.raises(ValueError, match="check_basis=False"):
        nrgclustermps.head_tail_poles(c, 0, tips, info=True,
                                      export=nrgmps.Export(c), **kw)
    c.__dict__.pop("head_source")
    with pytest.raises(ValueError, match="check_basis=False"):
        nrgclustermps.head_tail_poles(c, 0, tips, info=True, **kw)


@pytest.mark.parametrize("version", ["python"])
def test_handover_change_is_zero_on_whole_blocks(version):
    """With the whole block as the hand-over basis at k0 = 0 and at k0 + 1
    = 1 (identity isometries up to the Wilson site 1, which hold the block
    of site 0 too), both tails are the exact route of the same finite
    chain at keep None (M1: 1.7e-11 on the resolvent), so handover_change
    is zero to rounding: the check compares what it says it compares, at
    the right sites. check_basis=False leaves basis_change out with no
    solve and no warning, and without TASK nothing else can fail, so the
    result is converged."""
    c = exact_head(version)
    tips = {"o0": 0, "o1": 1}
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        r, info = nrgclustermps.head_tail_poles(
            c, 0, tips, keep=None, basis="plain", export=whole_block(c, 1),
            states=None, task=False, Lambda=2.0, info=True,
            check_basis=False, bins_per_decade=None)
    assert not [w for w in wl if "head_tail_poles" in str(w.message)]
    assert r.chi == 4**3
    assert info["basis_change"] is None and info["cost"]["basis_change"] is None
    assert info["handover_change"]["max"] < 1e-8
    assert info["task_missing"] is None
    assert info["converged"] is True
    assert "head_half" not in c.__dict__


@pytest.mark.parametrize("version", ["python"])
def test_every_join_factor_gives_the_exact_route_on_an_exact_head(version):
    """The join moved down (join_factor, w_join = join_factor omega_k0)
    on a head where both routes are exact: the exact head of exact_head,
    whose one-site tangent space holds the whole space orthogonal to the
    state (TASK is the exact route, test_task_on_an_exact_head_is_the_
    exact_route), and the whole block as the hand-over basis (the tail is
    the exact route, M1). Then the joined poles are the exact ones at
    every factor, since the shares of the two routes sum to 1, and
    tail_against_task, the tail against TASK each without its share, is
    zero to rounding. TASK builds all nkry blocks (task_tol=None): with
    the stop it ends before the Krylov space is exhausted, and the
    resolvent was 1.6e-4 off. Measured on 2026-12-17 ("python"): the
    resolvent within 8e-12 of its largest value and tail_against_task
    below 3.4e-12, at the default and at the factors 1, 0.5 and 0.35.
    The default (no factor) joins at omega_k0 itself."""
    c = exact_head(version)
    eps, t = wilson(3)
    tips = {"o0": 0, "o1": 1}
    rr = exact_route(CLUSTERS["dimer"], [1.0, 0.0], tips, eps, t, 0.12, 0.0,
                     bins_per_decade=None)
    kw = dict(keep=None, basis="plain", export=whole_block(c, 1),
              states=None, Lambda=2.0, nkry=60, task_tol=None, info=True,
              check_basis=False, es=ES, b=0.6, bins_per_decade=None)
    for f in (None, 1.0, 0.5, 0.35):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning) # handover
            r, info = nrgclustermps.head_tail_poles(c, 1, tips,
                                                    join_factor=f, **kw)
        if f is None:
            assert r.w_join == r.omega_k0
        else:
            assert r.w_join == pytest.approx(f*r.omega_k0, rel=1e-14)
        for k, (o, w) in rr.by_operator.items():
            ref = resolvent(o, w)
            dev = np.max(np.abs(resolvent(*r.by_operator[k]) - ref))
            assert dev < 1e-9*np.max(np.abs(ref)), (f, k)
        assert info["tail_against_task"]["max"] < 1e-9, f


@pytest.mark.parametrize("version", ["python"])
def test_basis_change_of_a_truncated_head_warns_naming_maxm(version):
    """The truncated head of test_truncated_handover_against_the_exact_route
    (maxm 24 where the exact state needs 64, k0 = 1) against the same head
    at maxm 12: the joined route with TASK is 0.074 of the peak off the
    exact curve at maxm 24, and the basis at 12 holds half the states, so
    the change is expected well above the provisional bound 0.05
    (not measured; the bound passed on 2026-12-11). It warns once, naming basis_change and maxm,
    and the result is not converged. The half head is solved once and
    cached on the head state."""
    np.random.seed(0)
    eps, t = wilson(5)
    fc = nrgclustermps.cluster_head_chain(hcluster(CLUSTERS["dimer"]),
                                          [1.0, 0.0], TD, eps, t, mu=0.3,
                                          itensor_version=version, maxm=24,
                                          nsweeps=10)
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", message="the DMRG ground state did not converge")
        c, _ = nrgclustermps.sector_state(fc, 7)
    kw = dict(keep=None, Lambda=2.0, nkry=30)
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        r, info = nrgclustermps.head_tail_poles(c, 1, {"o0": 0}, info=True,
                                                **kw)
    found = [str(w.message) for w in wl if "basis_change" in str(w.message)]
    assert len(found) == 1 and "raise maxm" in found[0]
    # the bound is the provisional BASIS_CHANGE_TOL, not calibrated
    assert info["basis_change"]["max"] > nrgclustermps.BASIS_CHANGE_TOL
    assert info["converged"] is False
    (ch,) = c.head_half.values()
    assert ch.maxm == 12
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        nrgclustermps.head_tail_poles(c, 1, {"o0": 0}, info=True, **kw)
    assert len(c.head_half) == 1 and next(iter(c.head_half.values())) is ch
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        r, info = nrgclustermps.head_tail_poles(c, 1, {"o0": 0}, info=True,
                                                check_basis=False, **kw)
    assert info["basis_change"] is None
    assert not [w for w in wl if "basis_change" in str(w.message)]


@pytest.mark.parametrize("version", ["python"])
def test_a_small_keep_warns_naming_keep(version):
    """ecut_next of the tail, as impurity_poles reads it: the highest kept
    energy of each shell over the hopping of the next site. On the exact
    head of exact_head with the hand-over at k0 = 0 the tail has two
    sites; keep = 4 cuts shell 1 from 4 chi states to about 4, a few
    levels within the scale |t_0| of the shell, which is far below 3
    times the next hopping (not measured; the bound passed on 2026-12-11), so it warns naming
    ecut_next_min and keep, also with info=False. The start shell (kept
    whole by keep0=None) and the last shell are not cuts; keep=None cuts
    nothing and does not warn."""
    c = exact_head(version)
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        r = nrgclustermps.head_tail_poles(c, 0, {"o0": 0}, keep=4,
                                          task=False, Lambda=2.0)
    tl = r.tail
    assert list(tl.cut) == [False, True, False]
    assert tl.ecut_next[1] == pytest.approx(tl.emax_kept[1]/abs(tl.t[1]),
                                            rel=1e-12)
    assert np.isnan(tl.ecut_next[-1])
    assert tl.ecut_next_min == pytest.approx(tl.ecut_next[1], rel=1e-12)
    # expected of order 1 at keep 4, not measured
    assert tl.ecut_next_min < nrgclustermps.ECUT_NEXT_MIN
    found = [str(w.message) for w in wl if "ecut_next_min" in str(w.message)]
    assert len(found) == 1 and "raise keep" in found[0]
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        r = nrgclustermps.head_tail_poles(c, 0, {"o0": 0}, keep=None,
                                          task=False, Lambda=2.0)
    assert not [w for w in wl if "head_tail_poles" in str(w.message)]
    assert r.tail.ecut_next_min is None and not np.any(r.tail.cut)


@pytest.mark.parametrize("version", ["python"])
def test_basis_change_at_finite_temperature_solves_the_scan_states_again(
        version):
    """At T > 0 the hand-over basis joins the other sectors of the charge
    scan (states="auto"), and basis_change solves each of them again at
    half its maxm too, so that the check sees the whole basis at maxm//2:
    on the doublet of test_the_scan_states_join_the_basis_at_finite_
    temperature the head and the sectors (6, 0) and (7, 1), all at maxm
    64, get a copy at 32, cached on each state. The curves at T > 0 are
    those of thermal_didv. The enriched basis holds the sum rule of the
    tip in the tail to the bound TAIL_WEIGHT_TOL (1 - 1e-5 measured at
    T = 0.03 on this head), so its check does not warn."""
    eps, t = wilson(4)
    fc = nrgclustermps.cluster_head_chain(hcluster(CLUSTERS["dimer"]),
                                          [0.6, 0.8], TD, eps, t,
                                          itensor_version=version, maxm=64)
    c, e0, en = nrgclustermps.charge_scan(fc)
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        r, info = nrgclustermps.head_tail_poles(
            c, 1, {"o1": 1}, keep=None, T=0.03, basis="enriched",
            states=nrgclustermps.scan_states(c),
            task=False, Lambda=2.0, info=True)
    assert not [w for w in wl if "tail_weight" in str(w.message)]
    assert abs(info["tail_weight"]["o1_up"] - 1.0) < 1e-3
    assert info["bounds"]["tail_weight"] == nrgclustermps.TAIL_WEIGHT_TOL
    assert r.states == [dict(Nf=4, Sz=0), dict(Nf=6, Sz=0)]
    for s in [c] + c.head_scan["states"]:
        (h,) = s.head_half.values()
        assert h.maxm == 32 and h.head_sector == s.head_sector
    assert np.isfinite(info["basis_change"]["max"])
    assert np.isfinite(info["handover_change"]["max"])


@pytest.mark.parametrize("version", ["python"])
def test_the_spin_state_of_the_head_charge_joins_the_basis_at_finite_temperature(
        version):
    """At T > 0 the lowest state of the head's charge at 2Sz + 2 joins the
    hand-over basis (spin_states, part of states="auto"). The dimer of two
    singly occupied orbitals with a small hopping (J = 4 t^2/U = 0.01) on
    4 Wilson sites has a singlet head and its triplet 9.6e-3 above (both
    backends). Without the triplet the joined curve of the bath orbital is
    0.104, 0.108 and 0.146 of the peak off the exact route at T = 0.0025,
    0.01 and 0.04, with it 0.038, 0.026 and 0.043 (both backends, maxm
    64). The bound at T = 0.01 is 0.04 and a third of the error without."""
    model = dict(e=[-0.5, -0.5], hop={(0, 1): 0.05}, U=[1.0, 1.0], Jp=0.0,
                 JH=0.0)
    v, tips, T = [1.0, 0.0], {"o0": 0}, 0.01
    eps, t = wilson(4)
    fc = nrgclustermps.cluster_head_chain(hcluster(model), v, TD, eps, t,
                                          itensor_version=version, maxm=64)
    np.random.seed(0)
    c, e0, _ = nrgclustermps.charge_scan(fc)
    assert c.head_sector == dict(Nf=6, Sz=0)
    sp = nrgclustermps.spin_states(c)
    assert [s.head_sector for s in sp] == [dict(Nf=6, Sz=2)]
    assert sp[0].head_energy - e0 == pytest.approx(9.626e-3, abs=1e-5)
    assert nrgclustermps.spin_states(c)[0] is sp[0]
    rr = exact_route(model, v, tips, eps, t, 0.0, T)
    A = nrgspectral.curve(ES, *rr.by_operator["o0_up"], T=T, b=0.6)

    def err(states):
        r = nrgclustermps.tail_poles(c, 1, tips, keep=None, T=T,
                                     basis="joined", states=states)
        B = nrgspectral.curve(ES, *r.by_operator["o0_up"], T=T, b=0.6)
        return r, float(np.max(np.abs(A - B))/np.max(np.abs(A)))

    r0, e_scan = err(nrgclustermps.scan_states(c))
    r1, e_auto = err("auto")
    assert dict(Nf=6, Sz=2) in r1.states and dict(Nf=6, Sz=2) not in r0.states
    assert e_auto < 0.04 and e_auto < e_scan/3
