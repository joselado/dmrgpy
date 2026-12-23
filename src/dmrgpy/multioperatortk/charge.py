"""What quantum-number charge a MultiOperator carries, computed in Python
and independently of which backend the chain runs on.

The C++ backend already knows how to do this -- `Chain::op_charge` in
mpscpp3/chain_session.h infers a single-site operator's charge from its
own dense matrix elements -- but it knows it *inside* a live session, one
operator name at a time, and only for `itensor_version=3`. The
sector-resolved dynamical correlator (sectordc.py) has to decide, before
any session is touched and for `itensor_version="python"` too, which
sector `B|gs>` lands in. That decision is pure site-type bookkeeping: the
charge tables of the local Hilbert spaces plus the operator's own matrix
elements, neither of which needs an MPS.

pyitensor's site machinery has exactly those tables and is pure Python, so
it is used here as a *library* rather than as a backend -- an ungraded
`SiteX` built from the chain's site-type codes serves any chain, whichever
backend actually runs the DMRG. `pyitensor/sector.py`'s own `op_charge`,
`expand_xy_terms` and `combine_terms` are reused verbatim, so a term list
is judged by the same rules that decide whether a sector will accept it.
The one exception is a term with more Sx and Sy than `expand_xy_terms`
takes: its charge is found here (`reduce_spin_terms`), while a session in a
sector still refuses the term.

The Sx/Sy expansion matters more than it looks: the textbook Heisenberg
Hamiltonian Sx.Sx+Sy.Sy+Sz.Sz has terms whose individual charge is not
even defined (`Sx` both raises and lowers), and only the *sum* conserves
Sz. Running expand+combine first is what lets `conserved_qn_names()`
answer "yes, this Hamiltonian conserves Sz" for it instead of "I cannot
tell".
"""

import numpy as np


def chain_sites(chain):
    """An ungraded pyitensor `SiteX` for this chain's site-type codes.

    Nothing here is graded by a quantum number: the charge *tables* are a
    property of the site types (`state_charge`), not of the grading, so
    this works for every backend and costs nothing to build. Cached on the
    chain, keyed by the site codes, since a correlator sweep asks for it
    once per operator.

    A sector on ED can name a quantity that the site types do not carry
    (`_ed_only_quantum_numbers`: Sz on the interleaved spinful chain,
    whose sites are spinless modes). Its charges are then those of the
    chain's own charge operator (`_OperatorCharges`).
    """
    codes = tuple(chain.sites)
    sector = getattr(chain, "conserved_sector", None) or {}
    extra = (tuple(sorted(set(sector) & set(chain._ed_only_quantum_numbers())))
             if sector else ())
    key = (codes, extra)
    cached = getattr(chain, "_charge_sites_cache", None)
    if cached is not None and cached[0] == key:
        return cached[1]
    from ..pyitensor.sites import SiteX
    sites = SiteX(list(codes))
    if extra:
        ops = chain.get_sector_charge_operators()
        sites = _OperatorCharges(sites, {k: ops[k] for k in extra})
    chain._charge_sites_cache = (key, sites)
    return sites


class _OperatorCharges:
    """The site set `sites` with the charges of some quantities read off
    the operators that measure them, {name: MultiOperator}, each a sum of
    diagonal one-site terms, instead of the tables of the site types."""

    def __init__(self, sites, operators):
        self._sites = sites
        self._tables = {}
        for name, op in operators.items():
            table = [np.zeros(sites.dim(i))
                     for i in range(1, sites.length() + 1)]
            for term in op.op:
                factors = [f for f in term[1:] if f[0] != "Id"]
                if term[0] == 0:
                    continue
                if len(factors) != 1:
                    raise ValueError("the charge operator of %s is not a sum "
                                     "of one-site operators" % name)
                opname, i = factors[0]
                mat = np.asarray(sites.site_type(i + 1).matrix(opname))
                table[i] = table[i] + np.real(term[0]*np.diag(mat))
            self._tables[name] = [np.rint(t).astype(int) for t in table]

    def __getattr__(self, attr):  # only for what is not defined here
        if attr == "_sites" or attr.startswith("__"):
            raise AttributeError(attr)
        return getattr(self._sites, attr)

    def state_charge(self, i, st, names):
        q = self._sites.state_charge(i, st, names)
        return tuple(int(self._tables[n][i - 1][st - 1])
                     if n in self._tables else x for n, x in zip(names, q))


# Largest number of strings that one term may expand into: a product of Sx
# on 12 sites passes.
MAX_STRINGS = 2**17


def _too_many_strings(n):
    return ValueError(
        "a term with Sx or Sy on many sites expands into more than %d strings "
        "of definite charge (%d); write it with S+ and S-, or clear the "
        "conserved sector" % (MAX_STRINGS, n))


def _is_xy(sites, name, site):
    from ..pyitensor.sector import _site_has_ladder_ops
    return name in ("Sx", "Sy") and _site_has_ladder_ops(sites, site)


def _crowded(sites, factors):
    """True for a term with more Sx and Sy factors than expand_xy_terms
    takes, sites 1-based"""
    from ..pyitensor.sector import MAX_XY_FACTORS
    return len(factors) > MAX_XY_FACTORS and sum(
        1 for name, site in factors if _is_xy(sites, name, site)) \
        > MAX_XY_FACTORS


def _is_spin_site(sites, site):
    return tuple(sites.site_type(site).qn_names()) == ("Sz",)


def _spin_strings(t, names):
    """The product of the operators names on one spin site of type t, as a
    list of (coefficient, m, k), each the string S+^m Sz^k, or S-^|m| Sz^k
    for m < 0. The part of a d x d matrix that raises by m is its m-th
    diagonal, S+^m p(Sz) with one polynomial p of degree below d - |m|. The
    strings are linearly independent, so the terms of a sum that cancel do so
    string by string."""
    # the site tables are stored as (in, out)
    op = lambda name: np.asarray(t.matrix(name), dtype=complex).T
    M, size = np.eye(t.dim, dtype=complex), 1.
    for name in names:
        A = op(name)
        M, size = M @ A, size*max(np.linalg.norm(A, 2), 1e-300)
    sz = np.real(np.diag(op("Sz")))
    out = []
    for m in range(-t.dim+1, t.dim):
        L = np.linalg.matrix_power(op("S+" if m > 0 else "S-"), abs(m))
        rows, cols = np.nonzero(np.abs(L) > 1e-12) # one entry per column
        p = M[rows, cols]/L[rows, cols] # p(Sz) on the states cols
        # below the rounding of the product there is no such part
        if np.max(np.abs(M[rows, cols])) <= 1e-14*size:
            continue
        V = np.vander(sz[cols], len(cols), increasing=True)
        x = np.linalg.solve(V, p)
        big = np.max(np.abs(x)*np.max(np.abs(V), axis=0))
        out += [(complex(c), m, k) for k, c in enumerate(x)
                if abs(c)*np.max(np.abs(V[:, k])) > 1e-13*big]
    return out


def reduce_spin_terms(sites, terms):
    """The term list with the factors of every spin site multiplied into one
    matrix and written in the strings S+^m Sz^k and S-^m Sz^k
    (_spin_strings), for terms with any number of Sx and Sy on a site. The
    factors come out sorted by site."""
    from ..pyitensor.autompo import HTerm
    made, out = {}, []
    for coef, factors in terms:
        term = HTerm.from_factors(coef, factors)
        by_site = {}
        for name, site in term.ops:
            if name == "Id":
                continue
            by_site.setdefault(site, []).append(name)
        partial = [(term.coef, [])]
        for site, names in by_site.items():
            if _is_spin_site(sites, site):
                t = sites.site_type(site)
                key = (t, tuple(names))
                if key not in made:
                    made[key] = _spin_strings(t, names)
                options = [(c, ["S+" if m > 0 else "S-"]*abs(m) + ["Sz"]*k)
                           for c, m, k in made[key]]
            else:
                options = [(1., names)]
            if len(partial)*len(options) > MAX_STRINGS:
                raise _too_many_strings(len(partial)*len(options))
            partial = [(c*x, fs + [(name, site) for name in string])
                       for c, fs in partial for x, string in options]
        out += [(c, fs or [("Id", 1)]) for c, fs in partial]
    return out


def normal_terms(sites, terms):
    """The term list with Sx and Sy written in S+ and S-, and the equal
    strings summed, the ones that cancel dropped. When a term has more Sx
    and Sy than expand_xy_terms takes, every term goes through
    reduce_spin_terms, so that equal operators are spelled the same."""
    from ..pyitensor.sector import combine_terms, expand_xy_terms
    terms = list(terms)
    if any(_crowded(sites, factors) for _, factors in terms):
        terms = reduce_spin_terms(sites, terms)
    return combine_terms(expand_xy_terms(sites, terms))


def offered_qn_names(chain):
    """Every conserved quantity some site of this chain can carry, in a
    stable order. Empty for a chain with no sector support at all (the
    parafermion sites)."""
    from ..pyitensor.sites import site_qn_names
    out = []
    for code in chain.sites:
        for name in site_qn_names(code):
            if name not in out:
                out.append(name)
    return tuple(out)


def terms_charge(sites, terms, names):
    """The charge a term list carries, as one integer per name in `names`,
    or None if it carries no definite charge.

    `terms` is the `(coefficient, [(opname, 1-based site), ...])` form
    `MultiOperator.to_terms()` produces -- i.e. already Jordan-Wigner
    transformed, which is deliberate: the JW strings are exactly what the
    backend builds, and the string operator `F` is diagonal, so it adds
    nothing to the charge and the answer is the same either way.

    Terms are expanded (Sx/Sy -> S+/S-) and combined, with the factors of
    each one sorted by site, before being judged, so an operator that
    conserves a quantity only as a sum of terms is recognized as conserving
    it, whatever the order its products are written in.
    """
    from ..pyitensor.sector import op_charge
    names = tuple(names)
    zero = tuple(0 for _ in names)
    found = None
    for _, factors in normal_terms(sites, terms):
        total = zero
        for opname, site in factors:
            if opname == "Id":  # of no site
                continue
            q = op_charge(sites, opname, site, names)
            if q is None:  # e.g. a surviving Sx: raises and lowers at once
                return None
            total = tuple(a + b for a, b in zip(total, q))
        if found is None:
            found = total
        elif total != found:
            return None  # different terms move different amounts of charge
    return zero if found is None else found


def multioperator_charge(chain, MO, names):
    """The charge of a MultiOperator, one integer per name in `names`, or
    None if it has no definite charge (`Sx`, `C+Cdag`, ...)."""
    from ..multioperator import obj2MO
    MO = obj2MO(MO)
    return terms_charge(chain_sites(chain), MO.to_terms(), names)


def conserved_qn_names(chain, operator, candidates=None):
    """Which of `candidates` (default: everything the sites offer) the
    given operator -- in practice the Hamiltonian -- actually conserves.

    This is the right default for a sector-resolved calculation: taking
    every quantity the site types offer instead is correct but fails late,
    deep inside the Hamiltonian send, on a model that breaks one of them
    (a Hubbard chain with spin-orbit coupling conserves Nf but not Sz).
    """
    if candidates is None:
        candidates = offered_qn_names(chain)
    sites = chain_sites(chain)
    from ..multioperator import obj2MO
    from .staticoperator import symbolic
    terms = obj2MO(symbolic(operator)).to_terms()
    out = []
    for name in candidates:
        q = terms_charge(sites, terms, (name,))
        if q is not None and q[0] == 0:
            out.append(name)
    return tuple(out)


def sector_dimension(chain, sector):
    """How many product basis states carry exactly the charges in
    `sector` (a dict or a list of (name,target) pairs) -- i.e. the
    dimension of that sector's Hilbert space.

    Counted by the same dynamic program over reachable partial charges
    that `pyitensor/sector.py::sector_state_plan` uses to *find* one such
    state, carrying a count per charge tuple instead of a representative.
    The number of distinct reachable charge tuples is small (it grows
    polynomially with the chain length, not exponentially), so this is
    cheap even for long chains.

    A dynamical correlator needs it to cap `nex`: asking for more states
    than the target sector holds sends the overlap-penalty search hunting
    for states that do not exist, which is slow, noisy and produces
    nothing.
    """
    items = sorted(sector.items()) if isinstance(sector, dict) else sorted(sector)
    names = tuple(k for k, _ in items)
    target = tuple(int(v) for _, v in items)
    if not names:
        return None  # no sector: the full Hilbert space, not counted here
    sites = chain_sites(chain)
    counts = {tuple(0 for _ in names): 1}
    for i in range(1, sites.length() + 1):
        new = {}
        for partial, c in counts.items():
            for st in range(1, sites.dim(i) + 1):
                q = sites.state_charge(i, st, names)
                key = tuple(a + b for a, b in zip(partial, q))
                new[key] = new.get(key, 0) + c
        counts = new
    return counts.get(target, 0)


def charge_operator(chain, name):
    """The total-charge operator of a conserved quantity as a
    MultiOperator, or None when this chain does not expose one.

    Only used to *infer* the reference sector when the caller did not say
    which one they meant (sectordc.py measures it on an unconstrained
    ground state and rounds). Note the units: `Sz` is in ITensor's integer
    2*Sz convention throughout the sector API, so the operator returned
    here is 2*sum(Sz), not sum(Sz).
    """
    if name in ("Nf", "Nb"):
        for attr in ("Ntot", "N"):
            ops = getattr(chain, attr, None)
            if ops is not None and len(ops) > 0:
                return sum(ops)
        return None
    if name == "Sz":
        ops = getattr(chain, "Sz", None)
        if ops is not None and len(ops) > 0:
            return 2 * sum(ops)
        return None
    return None


# -- decomposition into charge-homogeneous parts -------------------------
#
# The charge components of the two operators whose charge is not definite
# in the first place. `Sx` is the standing case and the one that matters:
# it is how essentially every spin correlator in dmrgpy's own examples is
# written, and on an Sz-graded chain it both raises and lowers, so a
# sector-resolved correlator cannot use it directly. But
#
#     Sx = (S+ + S-)/2,    S+ = Sx + i Sy,    S- = Sx - i Sy
#
# so Sx splits exactly into two pieces of definite charge, each of which
# is still expressible in the operator names the backends actually have
# (dmrgpy has no native S+/S-: operatornames.name2MO builds them from
# Sx/Sy too). Splitting both operators and pairing up the components whose
# charges cancel turns one impossible correlator into a sum of two
# perfectly ordinary ones, over the Sz+2 and Sz-2 sectors.

_XY_PIECES = {
    # name -> {charge sign: [(coefficient, native name), ...]}, from
    # Sx = (S+ + S-)/2 and Sy = -i(S+ - S-)/2.
    "Sx": {+1: [(0.5, "Sx"), (0.5j, "Sy")],
           -1: [(0.5, "Sx"), (-0.5j, "Sy")]},
    "Sy": {+1: [(-0.5j, "Sx"), (0.5, "Sy")],
           -1: [(0.5j, "Sx"), (0.5, "Sy")]},
}


def _spin_pieces(sites, site, ops, names):
    """[(coefficient, charge, native names)] of the product of the operators
    ops on one spin site, with S+ = Sx + i Sy and S- = Sx - i Sy written out,
    since the ED of a spin chain knows no S+ and S-"""
    from itertools import product
    from ..pyitensor.sector import op_charge
    out = []
    for c, m, k in _spin_strings(sites.site_type(site), ops):
        q = op_charge(sites, "S+" if m > 0 else "S-", site, names)
        q = tuple(abs(m)*x for x in q)
        phase = 1j if m > 0 else -1j
        for word in product(("Sx", "Sy"), repeat=abs(m)):
            out.append((c*phase**word.count("Sy"), q, word + ("Sz",)*k))
    return out


def _crowded_components(sites, term, names):
    """charge_components of one term with many Sx and Sy factors, as
    {(charge, factors): coefficient}, or None. The factors of a spin site
    are first one matrix; they commute with those of every other site."""
    from ..pyitensor.sector import op_charge
    spin, rest, total = {}, (), tuple(0 for _ in names)
    for (name, i) in term[1:]:
        if name == "Id":
            continue
        if _is_spin_site(sites, i + 1):
            spin.setdefault(i, []).append(name)
            continue
        q = op_charge(sites, name, i + 1, names)
        if q is None:
            return None
        rest += ((name, i),)
        total = tuple(a + b for a, b in zip(total, q))
    partial = {(total, rest): complex(term[0])}
    for i in sorted(spin):
        pieces = _spin_pieces(sites, i + 1, spin[i], names)
        if len(partial)*len(pieces) > MAX_STRINGS:
            raise _too_many_strings(len(partial)*len(pieces))
        grown = {}
        for (charge, factors), coef in partial.items():
            for c, q, word in pieces:
                key = (tuple(a + b for a, b in zip(charge, q)),
                       factors + tuple((name, i) for name in word))
                grown[key] = grown.get(key, 0.) + coef*c
        partial = grown
    return {(q, factors or (("Id", 0),)): c
            for (q, factors), c in partial.items()}


def charge_components(chain, MO, names):
    """Split a MultiOperator into parts of definite charge:
    `{charge_tuple: MultiOperator}`, summing exactly back to the original.

    Returns None when some factor cannot be split this way -- an operator
    with no definite charge on a site that has no S+/S- to expand it into,
    which no caller can do anything with either.

    Note the pieces are labelled during construction rather than measured
    afterwards, and each is a *sum* of native-operator terms (the +1 piece
    of Sx is (Sx + i Sy)/2, two terms) whose individual factors are still
    charge-indefinite. That is fine and is exactly how sector mode's own
    Hamiltonian check works: `terms_charge` expands and combines before
    judging, so it sees S+/2 and answers +2, not "cannot tell".
    """
    from ..multioperator import obj2MO
    from ..pyitensor.sector import _site_has_ladder_ops, op_charge
    MO = obj2MO(MO)
    sites = chain_sites(chain)
    names = tuple(names)
    zero = tuple(0 for _ in names)
    groups = {}
    for term in MO.op:
        if _crowded(sites, [(name, i + 1) for (name, i) in term[1:]]):
            parts = _crowded_components(sites, term, names)
            if parts is None:
                return None
            for (charge, factors), coef in parts.items():
                if coef != 0:
                    groups.setdefault(charge, []).append([coef]
                                                         + list(factors))
            continue
        # (coefficient, factors so far, charge so far); one entry per way
        # of choosing a charge piece for each factor seen so far
        partial = [(complex(term[0]), [], zero)]
        for (opname, i) in term[1:]:
            site = i + 1
            if opname == "Id":  # of no site
                options = [(zero, [(1.0, opname)])]
            elif opname in _XY_PIECES and _site_has_ladder_ops(sites, site):
                ladder = {+1: "S+", -1: "S-"}
                options = []
                for sign, pieces in _XY_PIECES[opname].items():
                    q = op_charge(sites, ladder[sign], site, names)
                    if q is None:
                        return None
                    options.append((q, pieces))
            else:
                q = op_charge(sites, opname, site, names)
                if q is None:
                    return None  # not an Sx/Sy we know how to split
                options = [(q, [(1.0, opname)])]
            grown = []
            for coef, factors, charge in partial:
                for q, pieces in options:
                    for c, native in pieces:
                        grown.append((coef * c, factors + [(native, i)],
                                      tuple(a + b for a, b in zip(charge, q))))
            partial = grown
        for coef, factors, charge in partial:
            if coef == 0:
                continue
            groups.setdefault(charge, []).append([coef] + factors)
    out = {}
    for charge, terms in groups.items():
        piece = MO.copy()
        piece.op = terms
        out[charge] = piece
    return out


def _charge_str(names, charge):
    parts = ["%s=%+d" % (n, c) for n, c in zip(names, charge) if c != 0]
    return ", ".join(parts) or "(no charge)"


def _indefinite_charge_error(which, names, caller):
    return ValueError(
        "get_dynamical_correlator(%s): the %s operator "
        "carries no definite %s charge, and cannot be split into parts "
        "that do, so B|gs> is not confined to any set of sectors and this "
        "method does not apply. Write the correlator in operators of "
        "definite charge (ladder operators for spin, Cdag/C for "
        "fermions), or run submode=\"KPM\"/\"TD\" on a chain without "
        "a conserved sector, where no such split is needed."
        % (caller, which, "/".join(names)))


def homogeneous_pairs(self, A, B, names, caller):
    """The correlator <A ... B> as a sum of contributions with definite charge:
    `[(A_part, B_part, charge_of_B_part), ...]`.

    One pair when both operators already carry a definite charge, which is
    the common case and behaves exactly as if this function did not exist.
    Otherwise each operator is split into its charge components
    (`charge_components`) and the components are paired up: only
    charge(A_part) = -charge(B_part) survives, since every other product
    has <0|A_part|n><n|B_part|0> = 0 term by term. That is what makes
    name=(Sx,Sx) work -- Sx = (S+ + S-)/2, so it becomes the sum of an
    Sz+2 and an Sz-2 contribution, which is also the physically right
    decomposition.
    """
    dqA = multioperator_charge(self, A, names)
    dqB = multioperator_charge(self, B, names)
    if dqA is not None and dqB is not None:
        if any(a + b != 0 for a, b in zip(dqA, dqB)):
            raise ValueError(
                "get_dynamical_correlator(%s): the two "
                "operators change the conserved quantum numbers by %s and "
                "%s, which do not cancel -- <0|A|n><n|B|0> is then zero "
                "for every state and the correlator vanishes identically "
                "by symmetry. Check the operator order (the first operator "
                "is applied to the bra, the second to the ket)."
                % (caller, _charge_str(names, dqA), _charge_str(names, dqB)))
        return [(A, B, dqB)]
    parts_A = charge_components(self, A, names)
    parts_B = charge_components(self, B, names)
    if parts_A is None:
        raise _indefinite_charge_error("first", names, caller)
    if parts_B is None:
        raise _indefinite_charge_error("second", names, caller)
    pairs = []
    for q in sorted(parts_B):
        opposite = tuple(-x for x in q)
        if opposite in parts_A:
            pairs.append((parts_A[opposite], parts_B[q], q))
    if not pairs:
        raise ValueError(
            "get_dynamical_correlator(%s): no charge "
            "component of the first operator (%s) cancels one of the "
            "second (%s), so <0|A|n><n|B|0> vanishes for every state and "
            "the correlator is identically zero by symmetry."
            % (caller, ", ".join(_charge_str(names, q) for q in sorted(parts_A)),
               ", ".join(_charge_str(names, q) for q in sorted(parts_B))))
    return pairs


def charged_terms(sites, names, terms, dq):
    """A term list of one definite charge, for the operators that move a
    state from one conserved sector to another (KPM in a sector,
    kpmsector.py): `terms` ([(coef, [(name, 1-based site), ...]), ...],
    the to_terms() or MO2list shape) normalized as the sector check
    normalizes it (Sx/Sy written as S+/S-, equal strings combined, the
    ones that cancel dropped), then every surviving term must carry the
    charge `dq` on the quantum numbers `names`. Raises ValueError naming
    the first term that does not, or a factor with no definite charge."""
    from ..pyitensor.sector import op_charge
    dq = tuple(int(x) for x in dq)
    out = normal_terms(sites, terms)
    for coef, factors in out:
        total = tuple(0 for _ in names)
        for name, site in factors:
            if name == "Id":
                continue
            q = op_charge(sites, name, site, names)
            if q is None:
                raise ValueError(
                    "operator \"%s\" at site %d carries no definite %s "
                    "charge" % (name, site, "/".join(names)))
            total = tuple(a + b for a, b in zip(total, q))
        if total != dq:
            raise ValueError(
                "the term %s changes %s by %s, and the operator it belongs "
                "to was expected to change it by %s"
                % (" ".join("%s(%d)" % f for f in factors), "/".join(names),
                   _charge_str(names, total), _charge_str(names, dq)))
    return out
