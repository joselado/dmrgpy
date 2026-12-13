"""The MPO build of "python" and the native spinful Jordan-Wigner string,
two speedups from the sixth hunt of docs/audit_2026_12_13_hole_hunt.md
that must not move a bit.

`mpobuilder._resolve_terms` builds each distinct site matrix once per call
where `HTerm.resolve` built one per site and term, `HTerm.from_factors`
sorts a term once where `HTerm.add` inserted factor by factor, and
`jordanwigner_spinful.one_fermion` writes its term at once where it took
one product per F. The old code is kept here verbatim (from c6808ec6) as
the reference, and every machine tensor, every term and every coefficient
is compared bit for bit."""
import struct

import numpy as np
import pytest

from dmrgpy import multioperator as mo
from dmrgpy.multioperatortk import jordanwigner_spinful as jws
from dmrgpy.pyitensor import mpobuilder as mb
from dmrgpy.pyitensor.autompo import AutoMPO, HTerm
from dmrgpy.pyitensor.index import Index
from dmrgpy.pyitensor.mpscontainer import MPO
from dmrgpy.pyitensor.sites import SiteX
from dmrgpy.pyitensor.sites.base import is_fermionic
from dmrgpy.pyitensor.tensor import ITensor


# ---------------------------------------------------------------------------
# The old construction, verbatim (HTerm.add, HTerm.resolve, AutoMPO.from_terms,
# mpobuilder._is_identity, _term_spans, _automaton_mpo, and
# jordanwigner_spinful.one_fermion, product2jw), with only the names changed.
# ---------------------------------------------------------------------------

def _old_add(self, opname, site, x=1.0):
    idx = 0
    while idx < len(self.ops) and self.ops[idx][1] <= site:
        idx += 1
    if idx < len(self.ops) and is_fermionic(opname):
        right_ops = self.ops[idx:]
        if sum(1 for name, _ in right_ops if is_fermionic(name)) % 2 == 1:
            self.coef *= -1
    self.coef *= x
    self.ops.insert(idx, (opname, site))
    return self


def _old_resolve(self, sites):
    n = sites.length()
    by_site = {}
    for name, site in self.ops:
        if not (1 <= site <= n):
            raise IndexError(
                "operator %r placed on site %d, outside the chain's "
                "sites 1..%d"%(name,site,n))
        by_site.setdefault(site, []).append(name)

    out = [None] * n
    carry = False  # fermion parity carried in from sites < current
    for site in range(1, n + 1):
        site_type = sites.site_type(site)
        names = by_site.get(site)
        if names is None:
            out[site - 1] = site_type.matrix("F").T if carry else site_type.matrix("Id").T
            continue
        is_site_fermionic = sum(1 for nm in names if is_fermionic(nm)) % 2 == 1
        need_F = (carry != is_site_fermionic)
        mats = [site_type.matrix(nm).T for nm in names]
        if need_F:
            mats.append(site_type.matrix("F").T)
        combined = mats[0]
        for m in mats[1:]:
            combined = combined @ m
        out[site - 1] = combined
        carry = (carry != is_site_fermionic)
    return out


def _old_from_terms(sites, terms):
    ampo = AutoMPO(sites)
    for coef, factors in terms:
        term = HTerm(coef)
        for name, site in factors:
            _old_add(term, name, site)
        ampo.terms.append(term)
    return ampo


def _old_is_identity(mat):
    return np.array_equal(mat, np.eye(mat.shape[0]))


def _old_term_spans(resolved):
    spans = []
    for mats in resolved:
        nz = [i for i, m in enumerate(mats) if not _old_is_identity(m)]
        spans.append((nz[0] + 1, nz[-1] + 1) if nz else (1, 1))
    return spans


def _old_automaton_mpo(ampo):
    sites = ampo.sites
    n = sites.length()
    terms = ampo.terms
    resolved = [_old_resolve(term, sites) for term in terms]
    spans = _old_term_spans(resolved)

    if n == 1:
        s = sites.si(1)
        arr = np.zeros((s.dim, s.dim), dtype=complex)
        for term, mats in zip(terms, resolved):
            arr += term.coef * mats[0].T
        mpo = MPO((ITensor((s, s.prime(1)), arr),))
        mpo.center = 1
        return mpo

    state = [0] * len(terms)
    row_dim = 1
    tensors = []
    prev_link = None
    for k in range(1, n + 1):
        s = sites.si(k)
        d = s.dim
        eye = np.eye(d)
        last_site = (k == n)
        col_F = 0 if last_site else 1
        partial_cols = {}
        writes = []
        if not last_site:
            writes.append((0, 0, eye, False))
        if k >= 2:
            writes.append((1, col_F, eye, False))
        for t, term in enumerate(terms):
            first, last = spans[t]
            if k < first or k > last:
                continue
            row = 0 if k == first else state[t]
            mat = resolved[t][k - 1]
            if k == last:
                writes.append((row, col_F, term.coef * mat, True))
            else:
                key = (row, np.ascontiguousarray(mat, dtype=complex).tobytes())
                col = partial_cols.get(key)
                if col is None:
                    col = 2 + len(partial_cols)
                    partial_cols[key] = col
                writes.append((row, col, mat, False))
                state[t] = col
        col_dim = 1 if last_site else 2 + len(partial_cols)

        W = np.zeros((row_dim, d, d, col_dim), dtype=complex)
        for row, col, mat, accumulate in writes:
            if accumulate:
                W[row, :, :, col] += mat.T
            else:
                W[row, :, :, col] = mat.T

        left_link = prev_link
        right_link = None if last_site else Index(col_dim, tags="Link,l={}".format(k))
        inds = ([left_link] if left_link is not None else []) + [s, s.prime(1)] \
            + ([right_link] if right_link is not None else [])
        shape = ([row_dim] if left_link is not None else []) + [d, d] \
            + ([col_dim] if right_link is not None else [])
        tensors.append(ITensor(tuple(inds), W.reshape(tuple(shape))))
        prev_link = right_link
        row_dim = col_dim

    mpo = MPO(tensors)
    mpo.center = 1
    return mpo


def _old_one_fermion(name,site):
    spin = jws._SPIN[name]
    m = 1.0
    for k in range(site):
        m = jws.obj2MO(["F",k])*m
    if spin==1: m = jws.obj2MO(["Fup",site])*m
    return m*jws.obj2MO([jws._BARE[name],site])


def _old_product2jw(names,sites):
    out = 1
    for (name,site) in zip(names,sites):
        if name in jws._BARE: out = out*_old_one_fermion(name,site)
        else: out = out*jws.obj2MO([name,site])
    return out


# ---------------------------------------------------------------------------
# Bitwise comparisons
# ---------------------------------------------------------------------------

def _bits(c):
    """A complex number as its two doubles, so that -0.0 and 0.0 differ."""
    c = complex(c)
    return struct.pack("dd", c.real, c.imag)


def _same_array(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return (a.shape == b.shape and a.dtype == b.dtype
            and np.ascontiguousarray(a).tobytes()
            == np.ascontiguousarray(b).tobytes())


def _same_hterms(old, new):
    assert len(old) == len(new)
    for a, b in zip(old, new):
        assert a.ops == b.ops
        assert [type(s) for _, s in a.ops] == [type(s) for _, s in b.ops]
        assert type(a.coef) is type(b.coef)
        assert _bits(a.coef) == _bits(b.coef)


def _same_mo(a, b):
    """Two MultiOperators with the same terms, factor by factor, and the
    coefficients of the same type and the same bits."""
    assert a.name == b.name and a.i == b.i
    assert len(a.op) == len(b.op)
    for ta, tb in zip(a.op, b.op):
        assert type(ta[0]) is type(tb[0])
        assert _bits(ta[0]) == _bits(tb[0])
        assert len(ta) == len(tb)
        for fa, fb in zip(ta[1:], tb[1:]):
            assert type(fa) is type(fb)
            assert list(fa) == list(fb)
            assert [type(x) for x in fa] == [type(x) for x in fb]


# ---------------------------------------------------------------------------
# The models
# ---------------------------------------------------------------------------

SPIN_HALF, FERMION, ELECTRON, BOSON4, Z3 = 2, 0, 1, 104, -2


def long_range_heisenberg(L):
    return [(1.0/(j - i)**2, [(s, i), (s, j)])
            for i in range(1, L + 1) for j in range(i + 1, L + 1)
            for s in ("Sx", "Sy", "Sz")]


def spinless_hoppings_mo(L):
    """Long-range hoppings, a density term and one parity-odd C, as a
    MultiOperator with 0-based sites."""
    op = []
    for i in range(L):
        for j in range(L):
            if i != j:
                op.append([0.3/abs(j - i), ["Cdag", i], ["C", j]])
        op.append([0.7, ["N", i]])
    op.append([0.25, ["C", 2]])
    H = mo.MultiOperator(term=False)
    H.op = op
    H.i = len(op) - 1
    return H


def spinless_raw(L):
    """The same hoppings with raw C names: AutoMPO threads the string."""
    out = [(0.3/abs(j - i), [("Cdag", i), ("C", j)])
           for i in range(1, L + 1) for j in range(1, L + 1) if i != j]
    out.append((0.25, [("C", 3)]))
    out.append((0.4, [("C", L), ("Cdag", 1)]))  # out of order: a sign
    return out


def native_cluster_mo(no=4, L=6, seed=1):
    """A cluster of `no` spinful orbitals with Hubbard, hopping, Hund
    (spin flip and density) and pair hopping terms, then a chain to L
    sites, as cand1 of the hunt builds it (0-based sites)."""
    rng = np.random.default_rng(seed)
    op = []
    for i in range(no):
        op.append([4.0, ["Nup", i], ["Ndn", i]])
    for i in range(no):
        for j in range(i + 1, no):
            t, J = float(rng.normal()), 0.3*float(rng.random())
            for a, b in (("Cdagup", "Cup"), ("Cdagdn", "Cdn")):
                op.append([t, [a, i], [b, j]])
                op.append([t, [a, j], [b, i]])
            for a, b in (("Nup", "Nup"), ("Ndn", "Ndn"), ("Nup", "Ndn"),
                         ("Ndn", "Nup")):
                op.append([J, [a, i], [b, j]])
            op.append([J, ["Cdagup", i], ["Cdn", i], ["Cdagdn", j], ["Cup", j]])
            op.append([J, ["Cdagdn", i], ["Cup", i], ["Cdagup", j], ["Cdn", j]])
            op.append([J, ["Cdagup", i], ["Cdagdn", i], ["Cdn", j], ["Cup", j]])
            op.append([J, ["Cdagup", j], ["Cdagdn", j], ["Cdn", i], ["Cup", i]])
    for s in range(L - 1):
        for a, b in (("Cdagup", "Cup"), ("Cdagdn", "Cdn")):
            op.append([-0.5, [a, s], [b, s + 1]])
            op.append([-0.5, [a, s + 1], [b, s]])
    H = mo.MultiOperator(term=False)
    H.op = op
    H.i = len(op) - 1
    return H


def native_raw(L=6):
    """Raw spinful names on Electron sites, so that the string is carried
    by the AutoMPO, and one parity-odd Cdn."""
    out = []
    for i in range(1, L + 1):
        out.append((4.0, [("Nup", i), ("Ndn", i)]))
        for j in range(i + 1, L + 1):
            out.append((0.5/(j - i), [("Cdagup", i), ("Cup", j)]))
            out.append((0.5/(j - i), [("Cdagdn", j), ("Cdn", i)]))
            out.append((0.2, [("Cdagup", i), ("Cdn", i), ("Cdagdn", j), ("Cup", j)]))
    out.append((0.3, [("Cdn", 2)]))
    return out


def boson_terms(L):
    out = []
    for i in range(1, L + 1):
        out.append((0.5, [("N", i), ("N", i)]))
        out.append((0.2, [("X", i)]))
        out.append((0.1, [("N0", i)]))
        for j in range(i + 1, L + 1):
            out.append((1.0/(j - i), [("Adag", i), ("A", j)]))
            out.append((1.0/(j - i), [("Adag", j), ("A", i)]))
            out.append((0.3, [("N", i), ("P", j)]))
    return out


def z3_terms(L):
    out = []
    for i in range(1, L + 1):
        out.append((0.4, [("Tau", i)]))
        out.append((0.4, [("TauDag", i)]))
        out.append((0.1, [("N", i)]))
        for j in range(i + 1, L + 1):
            out.append((1.0/(j - i), [("Sig", i), ("SigDag", j)]))
            out.append((1.0/(j - i), [("SigDag", i), ("Sig", j)]))
    return out


# Fermion sites at 2, 3 and 5 between spin sites: the string runs through
# sites whose F is the identity, so the span of a string run is read off a
# list of non-identity F with gaps in it.
MIXED_CODES = [SPIN_HALF, FERMION, FERMION, SPIN_HALF, FERMION, SPIN_HALF]


def mixed_terms():
    return [
        (1.0, [("Cdag", 2), ("C", 5)]),
        (1.0, [("Cdag", 5), ("C", 2)]),
        (0.6, [("C", 5), ("Cdag", 3)]),       # out of order: a sign
        (0.5, [("C", 2)]),                    # string to the end, last F at 5
        (0.5, [("Cdag", 5)]),                 # string over a spin site only
        (0.8, [("Cdag", 2), ("Id", 4), ("C", 5)]),  # Id inside a string
        (0.9, [("Cdag", 3), ("C", 3)]),       # even parity on one site
        (0.7, [("Sz", 1), ("Sz", 6)]),
        (0.2, [("Sx", 4), ("N", 3)]),
        (1.5, [("Id", 1)]),                   # bare coefficient
        (-0.25j, [("Sz", 1), ("C", 3), ("Sz", 4), ("Cdag", 5)]),
    ]


def _models():
    L = 30
    sp = spinless_hoppings_mo(8)
    cl = native_cluster_mo()
    return [
        ("long range heisenberg L=30", [SPIN_HALF]*L, long_range_heisenberg(L)),
        ("spinless hoppings, explicit strings", [FERMION]*8, sp.to_terms()),
        ("spinless hoppings, native strings", [FERMION]*8,
         sp.to_terms(native_strings=True)),
        ("spinless hoppings, raw names", [FERMION]*8, spinless_raw(8)),
        ("spinful cluster 4 orbitals on 6 sites", [ELECTRON]*6, cl.to_terms()),
        ("spinful raw names", [ELECTRON]*5, native_raw(5)),
        ("boson chain", [BOSON4]*6, boson_terms(6)),
        ("z3 chain", [Z3]*6, z3_terms(6)),
        ("mixed spin and fermion sites", MIXED_CODES, mixed_terms()),
        ("one site chain", [SPIN_HALF], [(1.0, [("Sz", 1)]), (0.5, [("Sx", 1)])]),
        ("one site chain with a bare coefficient", [ELECTRON],
         [(1.0, [("Nup", 1)]), (0.5, [("Id", 1)]), (0.2, [("Cup", 1)])]),
    ]


MODELS = _models()
IDS = [m[0] for m in MODELS]


@pytest.mark.parametrize("label,codes,terms", MODELS, ids=IDS)
def test_from_terms_is_the_same_as_adding_factor_by_factor(label, codes, terms):
    sites = SiteX(codes)
    _same_hterms(_old_from_terms(sites, terms).terms,
                 AutoMPO.from_terms(sites, terms).terms)


@pytest.mark.parametrize("label,codes,terms", MODELS, ids=IDS)
def test_resolved_matrices_and_spans_are_the_same(label, codes, terms):
    sites = SiteX(codes)
    ampo = _old_from_terms(sites, terms)
    old = [_old_resolve(t, sites) for t in ampo.terms]
    new, spans = mb._resolve_terms(ampo.terms, sites)
    assert spans == _old_term_spans(old)
    assert len(new) == len(old)
    for mats_old, mats_new in zip(old, new):
        assert len(mats_old) == len(mats_new) == sites.length()
        for a, b in zip(mats_old, mats_new):
            assert _same_array(a, b)


@pytest.mark.parametrize("label,codes,terms", MODELS, ids=IDS)
def test_every_machine_tensor_is_the_same(label, codes, terms):
    sites = SiteX(codes)
    old = _old_automaton_mpo(_old_from_terms(sites, terms))
    new = mb._automaton_mpo(AutoMPO.from_terms(sites, terms))
    assert new.length() == old.length() == sites.length()
    for i in range(1, sites.length() + 1):
        a, b = old.A(i), new.A(i)
        assert [ind.dim for ind in a.inds] == [ind.dim for ind in b.inds]
        assert np.array_equal(a.array, b.array)
        assert _same_array(a.array, b.array)


def test_an_operator_off_the_chain_still_raises():
    sites = SiteX([SPIN_HALF]*3)
    ampo = AutoMPO.from_terms(sites, [(1.0, [("Sz", 1)]), (2.0, [("Sz", 4)])])
    with pytest.raises(IndexError, match="outside the chain's sites 1..3"):
        mb._automaton_mpo(ampo)


# ---------------------------------------------------------------------------
# HTerm.from_factors: the sign of the fermionic reordering
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("factors,sign,ops", [
    ([("C", 2), ("Cdag", 1)], -1, [("Cdag", 1), ("C", 2)]),
    ([("C", 3), ("C", 2), ("C", 1)], -1, [("C", 1), ("C", 2), ("C", 3)]),
    ([("C", 3), ("N", 2), ("Cdag", 1)], -1, [("Cdag", 1), ("N", 2), ("C", 3)]),
    ([("C", 2), ("Cdag", 2)], 1, [("C", 2), ("Cdag", 2)]),
    ([("Cdag", 4), ("C", 2), ("Cdag", 3), ("C", 1)], -1,
     [("C", 1), ("C", 2), ("Cdag", 3), ("Cdag", 4)]),
    ([("Cdagup", 3), ("Cup", 1), ("Sz", 2), ("Cdn", 1)], 1,
     [("Cup", 1), ("Cdn", 1), ("Sz", 2), ("Cdagup", 3)]),
    ([("Sz", 3), ("Sx", 1), ("Sz", 1)], 1, [("Sx", 1), ("Sz", 1), ("Sz", 3)]),
])
def test_a_fermionic_term_out_of_order_takes_its_sign(factors, sign, ops):
    """The sign, worked out by hand, is the parity of the pairs of
    fermionic factors the sort exchanges; the order is the stable sort by
    site. The old insertion gives the same, to the bit."""
    new = HTerm.from_factors(0.5, factors)
    old = HTerm(0.5)
    for name, site in factors:
        _old_add(old, name, site)
    assert new.ops == ops
    assert new.coef == sign*0.5
    _same_hterms([old], [new])


def test_from_factors_matches_the_insertion_on_random_terms():
    """Random terms of fermionic and bosonic names on repeated sites, with
    coefficients that carry signed zeros, against the old insertion."""
    rng = np.random.default_rng(7)
    names = ["C", "Cdag", "Cup", "Cdagdn", "N", "Sz", "F", "Id"]
    coefs = [1.0, -2.5, 0.5j, complex(1.0, -0.0), complex(-0.0, 1.0),
             complex(-0.0, -0.0), complex(0.0, -0.0), -1j]
    for _ in range(400):
        f = int(rng.integers(1, 9))
        factors = [(names[int(rng.integers(len(names)))],
                    int(rng.integers(1, 6))) for _ in range(f)]
        c = coefs[int(rng.integers(len(coefs)))]
        old = HTerm(c)
        for name, site in factors:
            _old_add(old, name, site)
        _same_hterms([old], [HTerm.from_factors(c, factors)])


# ---------------------------------------------------------------------------
# The native spinful Jordan-Wigner string
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("name", ["Cup", "Cdagup", "Cdn", "Cdagdn"])
@pytest.mark.parametrize("site", [0, 1, 2, 7])
def test_one_fermion_is_the_same_term(name, site):
    _same_mo(_old_one_fermion(name, site), jws.one_fermion(name, site))
    _same_mo(_old_one_fermion(name, np.int64(site)),
             jws.one_fermion(name, np.int64(site)))


def test_product2jw_gives_the_same_terms():
    """Random quartic terms on a 4-orbital cluster and the hoppings of a
    chain of 6 sites, as the hunt measured, plus densities in between."""
    rng = np.random.default_rng(0)
    cases = []
    for _ in range(60):
        i, j, k, l = (int(x) for x in rng.integers(0, 4, 4))
        cases.append((["Cdagup", "Cup", "Cdagdn", "Cdn"], [i, j, k, l]))
        cases.append((["Cdagdn", "Nup", "Cdn"], [k, i, l]))
    for s in range(5):
        for a, b in (("Cdagup", "Cup"), ("Cdagdn", "Cdn")):
            cases.append(([a, b], [s, s + 1]))
            cases.append(([a, b], [s + 1, s]))
    cases.append((["Cdn"], [3]))
    cases.append((["Ntot", "Sz"], [1, 2]))
    for names, sites in cases:
        _same_mo(_old_product2jw(names, sites), jws.product2jw(names, sites))


def test_the_cluster_hamiltonian_has_the_same_terms(monkeypatch):
    """The whole to_terms() of the native cluster, old string against new."""
    H = native_cluster_mo()
    new = H.to_terms()
    monkeypatch.setattr(jws, "one_fermion", _old_one_fermion)
    old = H.to_terms()
    assert len(old) == len(new)
    for (ca, fa), (cb, fb) in zip(old, new):
        assert _bits(ca) == _bits(cb)
        assert fa == fb
