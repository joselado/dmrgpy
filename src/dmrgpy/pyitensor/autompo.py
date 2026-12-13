"""AutoMPO term compiler: HTerm/AutoMPO + Jordan-Wigner threading.

Transcribes the term-building half of
mpscpp3/ITensor/itensor/mps/autompo.cc -- isFermionic() (name-based: any
operator name starting with 'C' is fermionic), HTerm::add()'s
insertion-sort-with-sign (reorders a term's factors into site-ascending
order, picking up the correct fermion anticommutation sign along the way),
and rewriteFermionic()'s F-string insertion (mpscpp3/chain_session.h's own
comment block at the top of that file has more on why v3's inner()/innerC()
split and applyMPO()/nmultMPO() priming conventions look the way they do;
this module only concerns itself with the term-compilation side) -- plus
mo_terms.h's build_ampo(), which turns dmrgpy's own MultiOperator shape
(coef, [(opname,site), ...]) into these HTerms.

What this module deliberately does *not* port: autompo.cc's actual
SVD/state-merging MPO *compression*. Turning these HTerms into an MPO is
mpobuilder.py's job, and it does build a finite-state machine over the
terms' partial products directly -- the same shape ITensor's own
`toMPO(...,{"Exact",true})` produces, reaching the textbook minimal bond
dimension without an SVD -- followed by one truncating sweep for the
caller's cutoff/maxdim. What is not reproduced is v3's further
SVD-based merging of *numerically* similar channels, which dmrgpy never
needs: it only ever observes final results bounded by the Cutoff/MaxDim
the caller already passes, never internal bond dimensions.

(An earlier version built one trivial bond-dimension-1 MPO per HTerm and
compressed the concatenation of all of them. That was correct and is
still the reference implementation the builder is tested against, but its
intermediate bond dimension was the term count, which made MPO
construction O(L^4) and, at L=100, 95% of a ground-state calculation --
see mpobuilder.py's own docstring for the measurements.)

Every single-site matrix handed around in this module is in *standard*
(physicist, output-row/input-column) convention -- i.e. the transpose of
the (in,out) storage convention documented in sites/base.py -- since that's
what ordinary matrix multiplication composes correctly (see resolve()).
"""

import numpy as np

from .sites.base import is_fermionic


class HTerm:
    """One term: a coefficient times a product of named single-site
    operators. `ops` is kept in site-ascending order, stable for factors at
    the same site, exactly mirroring HTerm::add()'s incremental insertion
    (build it by calling add() in the term's original, possibly unsorted,
    factor order -- the sign correction only comes out right that way)."""

    def __init__(self, coef=1.0):
        self.coef = complex(coef)
        self.ops = []  # [(opname, site), ...], 1-based sites

    def add(self, opname, site, x=1.0):
        idx = 0
        while idx < len(self.ops) and self.ops[idx][1] <= site:
            idx += 1
        # A fermionic operator inserted ahead of operators already fixed at
        # larger sites must anticommute past every fermionic one of them,
        # each swap contributing a sign -- equivalent to (and cheaper than)
        # actually performing the swaps one at a time.
        if idx < len(self.ops) and is_fermionic(opname):
            right_ops = self.ops[idx:]
            if sum(1 for name, _ in right_ops if is_fermionic(name)) % 2 == 1:
                self.coef *= -1
        self.coef *= x
        self.ops.insert(idx, (opname, site))
        return self

    @classmethod
    def from_factors(cls, coef, factors):
        """HTerm(coef) followed by add(name, site) for every factor in its
        given order, the same ops and the same coefficient, without the
        O(f) scan and insert of add() per factor (a term with a
        Jordan-Wigner string has one factor per site it crosses).

        The order add() builds is the stable sort by site. The sign is the
        parity of the pairs of fermionic factors that the sort exchanges, a
        factor ahead of another in the input at a strictly larger site:
        add() flips the coefficient when it inserts a fermionic factor ahead
        of an odd number of fermionic factors already placed at larger
        sites, and those are the factors before it in the input. The
        coefficient takes the same multiplications in the same order as
        under add(), so it is the same complex number to the bit, signed
        zeros included."""
        term = cls(coef)
        ops = [(name, site) for name, site in factors]
        fermionic_sites = []  # sites of the fermionic factors seen so far
        c = term.coef
        for name, site in ops:
            if is_fermionic(name):
                ahead = sum(1 for s in fermionic_sites if s > site)
                if ahead % 2 == 1:
                    c *= -1
                fermionic_sites.append(site)
            c *= 1.0
        term.coef = c
        term.ops = sorted(ops, key=lambda op: op[1])
        return term

    def resolve(self, sites):
        """The full per-site list of standard-convention (dim_i,dim_i)
        matrices (one per site, 1..sites.length()) that reconstructs this
        term's action once Kronecker-multiplied (dense, for testing) or
        assembled into a bond-dimension-1 MPO (mpo.py, production path) --
        mirrors autompo.cc's rewriteFermionic(): sites this term doesn't
        touch get plain Id, except while an odd number of fermionic
        operators have been "seen" scanning left to right, when they get F
        instead, to thread the Jordan-Wigner string. A touched site
        composes its own factors (in their original relative order) and,
        exactly like rewriteFermionic, may pick up an *extra* trailing F of
        its own depending on the fermion parity carried in from its left
        versus its own -- see this module's docstring; trust this
        transcription over any "obviously it should be X" intuition, and
        check examples/pyitensor/selftest_autompo.py's cross-checks against
        dmrgpy's independent ED backend if this ever looks suspect.
        """
        n = sites.length()
        by_site = {}
        for name, site in self.ops:
            # An out-of-range site used to fall straight through the
            # per-site loop below, which walks sites 1..n and simply never
            # visits it -- so the operator silently became the identity:
            # vev(Sz[10]) on a 6-site chain returned 1.0, and putting
            # 5.0*Sz[10] in the Hamiltonian shifted the energy by exactly
            # +5. itensor_version=2/3 and mode="ED" all raise IndexError
            # on the same input; this backend now does too.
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


class AutoMPO:
    """Accumulates HTerms, mirroring the `ampo += coef,"Name",site,...`
    builder used throughout mpscpp3/chain_session.h. Python has no comma
    operator, so `add()` (or `+=` with an explicit tuple) takes the same
    factors as separate arguments instead."""

    def __init__(self, sites):
        self.sites = sites
        self.terms = []

    def add(self, coef, *factors):
        if len(factors) % 2 != 0:
            raise ValueError("AutoMPO.add: factors must be (name,site) pairs")
        term = HTerm(coef)
        it = iter(factors)
        for name, site in zip(it, it):
            term.add(name, site)
        self.terms.append(term)
        return self

    def __iadd__(self, value):
        self.add(*value)
        return self

    @classmethod
    def from_terms(cls, sites, terms):
        """terms: [(coef, [(opname,site), ...]), ...] -- exactly
        MultiOperator.to_terms()'s shape (and bindings.cc's
        terms_from_python's target type), matching mo_terms.h's
        build_ampo()."""
        ampo = cls(sites)
        for coef, factors in terms:
            ampo.terms.append(HTerm.from_factors(coef, factors))
        return ampo

    def dense_matrix(self):
        """The full dense matrix by Kronecker product over resolve()'d
        per-site factors, in ascending site order (site 1 leftmost/most
        significant -- the same convention as edtk/one2many.py's own
        np.kron loop, so this is directly comparable to dmrgpy's ED
        backend). Exponential in system size: exists purely as a
        small-system correctness reference for
        examples/pyitensor/selftest_autompo.py, not a production path --
        mpo.py's to_mpo() is what actually builds an MPO for DMRG/TDVP."""
        n = self.sites.length()
        total = 1
        for i in range(1, n + 1):
            total *= self.sites.dim(i)
        out = np.zeros((total, total), dtype=complex)
        for term in self.terms:
            mats = term.resolve(self.sites)
            full = mats[0]
            for m in mats[1:]:
                full = np.kron(full, m)
            out += term.coef * full
        return out
