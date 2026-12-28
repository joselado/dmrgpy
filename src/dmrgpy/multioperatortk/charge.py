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
A term with many Sx and Sy is reduced first (`reduce_spin_terms`), here and
in a session with a sector.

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

    The modes of a chain that stores spinful electrons on spinless modes
    carry Sz too, by their spin labels (`Many_Body_Chain._site_spins`).
    """
    codes = tuple(chain.sites)
    key = (codes, chain._site_spins())
    cached = getattr(chain, "_charge_sites_cache", None)
    if cached is not None and cached[0] == key:
        return cached[1]
    from ..pyitensor.sites import SiteX
    sites = SiteX(list(codes), spins=key[1])
    chain._charge_sites_cache = (key, sites)
    return sites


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


def moduli(chain, names):
    """One entry per name: n for a charge defined modulo n (the parity Pf,
    the clock charge T), 0 for one that adds up as an integer"""
    return chain_sites(chain).moduli(tuple(names))


def modular_names(chain, sector):
    """The quantities of a sector (a dict, or None) that are fixed modulo n
    only"""
    names = tuple(sorted(sector or {}))
    return tuple(k for k, n in zip(names, moduli(chain, names)) if n)


def _fixed_value(sites, others, name):
    """Whether the charges others (a dict) fix the charge name on every
    state, as (True, its value), the value None when no state has these
    others, or (False, None).

    The states of the chain differ by sums of the differences of the charges
    of two states of one site. So name is fixed when the lattice of these
    differences has no vector that changes name and none of the others, up to
    their moduli."""
    from ..vevtk.mettsvev import _Lattice
    names = tuple(sorted(others))
    mods = sites.moduli(names + (name,))
    last = len(names)
    L = _Lattice(last + 1)
    start = np.zeros(last + 1, dtype=int)
    for i in range(1, sites.length() + 1):
        q = np.array([sites.state_charge(i, st, names + (name,))
                      for st in range(1, sites.dim(i) + 1)])
        start += q[0]
        for d in {tuple(int(y) for y in x) for x in q - q[0]}:
            L.add(dict(enumerate(d)))
    for k, m in enumerate(mods):
        if m:
            L.add({k: m})
    step = L.rows.get(last, {}).get(last, 0)  # changes of name alone
    if step != mods[-1]:
        return False, None
    left = [int(others[k]) for k in names] + [0]
    left = [x - int(y) for x, y in zip(left, start)]
    for p in range(last):
        if left[p] == 0:
            continue
        row = L.rows.get(p)
        if row is None or left[p] % row[p]:
            return True, None
        c = left[p]//row[p]
        for k, x in row.items():
            left[k] -= c*x
    return True, -left[last]


def without_fixed(chain, sector):
    """The sector (a dict) without the charges by name that its other charges
    fix, as Nf fixes the parity Pf, or ValueError when they disagree"""
    sites = chain_sites(chain)
    known = set(offered_qn_names(chain)) | set(sites.modular)
    out = dict(sector)
    if set(out) - known:
        return out  # the solver says which name it does not have
    # the parities first, then the number that adds up
    for name in sorted((k for k in out if k in sites.modular),
                       key=lambda k: (not sites.modular[k], k)):
        others = {k: v for k, v in out.items() if k != name}
        fixed, value = _fixed_value(sites, others, name)
        if not fixed or value is None:
            continue
        n = sites.modular[name]
        if (value - out[name]) % n if n else value != out[name]:
            raise ValueError(
                "set_conserved_sector: no state of this chain has %s and "
                "%s=%d" % (", ".join("%s=%d" % x for x in
                                     sorted(others.items())),
                           name, out[name]))
        out = others
    return out


# terms of the product of the parities of all sites that are written out
_PARITY_TERMS = 4096


def _excitation_parities(chain, name="Pb"):
    """The parity of the excitations of every site: 1 minus twice the
    projectors on the odd numbers for a boson, the polynomial in Sz with the
    values 1, -1, 1, ... from the lowest state up for a spin, and 1-2Nup for
    electrons. Ps leaves the bosons out. Their product has the product of
    the numbers of terms."""
    out, total = [], 1
    spins = chain._site_spins() or [0]*len(chain.sites)
    for i, code in enumerate(chain.sites):
        if code > 100:
            if name == "Ps":
                continue
            odd = list(range(1, code - 100, 2))
            op = chain.Id - 2*sum(chain.get_operator("N%d" % k, i)
                                  for k in odd) if odd \
                else chain.Id
            total *= 1 + len(odd)
        elif code == 0:
            if spins[i] <= 0:
                continue
            op = chain.get_operator("F", i)
        elif code == 1:
            op = chain.Id - 2*chain.get_operator("Nup", i)
            total *= 2
        else:
            Sz = chain.get_operator("Sz", i)
            z = np.arange(code) - 0.5*(code - 1)
            c = np.linalg.solve(np.vander(z, increasing=True),
                                (-1.0)**np.arange(code))
            op, power, terms = 0, chain.Id, 0
            for x in np.round(c, 12):
                if x != 0:
                    op, terms = op + x*power, terms + 1
                power = power*Sz
            total *= terms
        out.append(op)
    if total > _PARITY_TERMS:
        raise NotImplementedError(
            "the parity %s of this chain as an operator has %d terms; give "
            "the sector with set_conserved_sector(%s=...)" % (name, total, name))
    return out


def modular_string(chain, name, j=1):
    """exp(2 pi i j Q/n) of a charge Q defined modulo n, as a MultiOperator:
    the product of the parities F of the fermions for Pf, of Tau^j for the
    clock charge T, and of the parity of every boson, spin and up electron
    for Pb and Ps"""
    from ..multioperator import obj2MO
    out = obj2MO([["Id", 0]])
    if name == "Pf":
        from ..fermionicparity import parity_strings
        ops = parity_strings(chain) if j % 2 else []
    elif name in ("Pb", "Ps"):
        ops = _excitation_parities(chain, name) if j % 2 else []
    elif name == "T":
        ops = [op for op in chain.Tau for _ in range(j % chain.Z)]
    else:
        raise ValueError("no string operator for the charge %r" % (name,))
    for op in ops:
        out = out*op
    return out


def modular_projector(chain, name, q):
    """(1/n) sum_j exp(2 pi i j (Q-q)/n), the projector on the charge q of a
    quantity Q defined modulo n, as a MultiOperator"""
    n = moduli(chain, (name,))[0]
    out = 0
    for j in range(n):
        c = complex(np.round(np.exp(-2j*np.pi*j*q/n), 15))/n # real for n=2
        out = out + c*modular_string(chain, name, j)
    return out


def shifted(chain, sector, names, dq, sign=1):
    """The sector (a dict) that an operator of charge dq on names reaches
    from a sector, a charge modulo n in 0..n-1"""
    from ..pyitensor.sites.siteset import wrap
    names = tuple(names)
    q = wrap(tuple(sector[k] + sign*x for k, x in zip(names, dq)),
             moduli(chain, names))
    return dict(zip(names, (int(x) for x in q)))


def offered_qn_names(chain):
    """Every conserved quantity some site of this chain can carry, in a
    stable order, without the ones defined modulo n. Empty for the
    parafermion sites."""
    from ..pyitensor.sites import offered_qn_names as site_names
    out = []
    for own in site_names(list(chain.sites), chain._site_spins()):
        for name in own:
            if name not in out:
                out.append(name)
    return tuple(out)


def names_by_name(chain):
    """The charges a sector of this chain takes by name only, next to
    offered_qn_names: the number of excitations Nexc, and the charges
    modulo n"""
    try:
        additive = chain.get_sector_charge_operators()
    except NotImplementedError:
        additive = {}
    from ..pyitensor.sites.siteset import LABELLED
    return tuple(sorted(set(additive) & set(LABELLED))) + tuple(
        sorted(chain.get_modular_charge_operators()))


def independent_names(chain, names):
    """The names without the charges by name that the others fix on every
    state: Pf next to Nf, Nexc next to Nb and Sz"""
    sites = chain_sites(chain)
    names = tuple(names)
    for name in sorted((k for k in names if k in sites.modular),
                       key=lambda k: (not sites.modular[k], k)):
        others = tuple(k for k in names if k != name)
        if others and _fixed_value(sites, dict.fromkeys(others, 0), name)[0]:
            names = others
    return names


def modular_weights(chain, wf, name):
    """The weight of a state in every value 0..n-1 of a charge defined modulo
    n: the Fourier sum of <exp(2 pi i j Q/n)>, a product of one-site phases,
    contracted with the site arrays of the state"""
    from .. import mpsinterop
    sites = chain_sites(chain)
    n = sites.moduli((name,))[0]
    if hasattr(wf, "v"):  # a state of ED
        from ..densitymatrix import _ed_arrays
        arrays = _ed_arrays(chain, wf)
    else:
        arrays = mpsinterop.export_arrays(wf)
    q = [np.array([sites.state_charge(i, st, (name,))[0]
                   for st in range(1, sites.dim(i) + 1)])
         for i in range(1, sites.length() + 1)]
    mean = []
    for j in range(n):
        L = np.ones((1, 1), dtype=complex)
        for A, p in zip(arrays, q):
            B = A*np.exp(2j*np.pi*j*p/n)[None, :, None]
            L = np.einsum("asb,asc->bc", A.conj(),
                          np.tensordot(L, B, axes=(1, 0)), optimize=True)
        mean.append(np.trace(L))
    return [float(np.real(sum(x*np.exp(-2j*np.pi*j*k/n)
                              for j, x in enumerate(mean))/(n*mean[0])))
            for k in range(n)]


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
    from ..pyitensor.sites.siteset import wrap
    names = tuple(names)
    zero = tuple(0 for _ in names)
    mod = sites.moduli(names)
    found = None
    for _, factors in normal_terms(sites, terms):
        total = zero
        for opname, site in factors:
            if opname == "Id":  # of no site
                continue
            q = op_charge(sites, opname, site, names)
            if q is None:  # e.g. a surviving Sx: raises and lowers at once
                return None
            total = wrap(tuple(a + b for a, b in zip(total, q)), mod)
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
    from ..pyitensor.sites.siteset import wrap
    sites = chain_sites(chain)
    mod = sites.moduli(names)
    target = wrap(target, mod)
    counts = {tuple(0 for _ in names): 1}
    for i in range(1, sites.length() + 1):
        new = {}
        for partial, c in counts.items():
            for st in range(1, sites.dim(i) + 1):
                q = sites.state_charge(i, st, names)
                key = wrap(tuple(a + b for a, b in zip(partial, q)), mod)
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
    if name in ("Nb", "Nexc"):
        # not the first of Ntot and N: Ntot is the electron density on a chain
        # with electrons and bosons
        return chain.get_sector_charge_operators().get(name)
    if name == "Nf":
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
    if name in chain.get_modular_charge_operators():
        n = moduli(chain, (name,))[0]
        return sum(q*modular_projector(chain, name, q) for q in range(1, n))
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
    from ..pyitensor.sites.siteset import wrap
    out = []
    for c, m, k in _spin_strings(sites.site_type(site), ops):
        q = op_charge(sites, "S+" if m > 0 else "S-", site, names)
        q = wrap(tuple(abs(m)*x for x in q), sites.moduli(names))
        phase = 1j if m > 0 else -1j
        for word in product(("Sx", "Sy"), repeat=abs(m)):
            out.append((c*phase**word.count("Sy"), q, word + ("Sz",)*k))
    return out


def _crowded_components(sites, term, names):
    """charge_components of one term with many Sx and Sy factors, as
    {(charge, factors): coefficient}, or None. The factors of a spin site
    are first one matrix; they commute with those of every other site."""
    from ..pyitensor.sector import op_charge
    from ..pyitensor.sites.siteset import wrap
    spin, rest, total = {}, (), tuple(0 for _ in names)
    mod = sites.moduli(names)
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
        total = wrap(tuple(a + b for a, b in zip(total, q)), mod)
    partial = {(total, rest): complex(term[0])}
    for i in sorted(spin):
        pieces = _spin_pieces(sites, i + 1, spin[i], names)
        if len(partial)*len(pieces) > MAX_STRINGS:
            raise _too_many_strings(len(partial)*len(pieces))
        grown = {}
        for (charge, factors), coef in partial.items():
            for c, q, word in pieces:
                key = (wrap(tuple(a + b for a, b in zip(charge, q)), mod),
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
    from ..pyitensor.sites.siteset import wrap
    MO = obj2MO(MO)
    sites = chain_sites(chain)
    names = tuple(names)
    mod = sites.moduli(names)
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
                                      wrap(tuple(a + b for a, b in
                                                 zip(charge, q)), mod)))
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


def conserving_part(chain, MO, wf=None):
    """The part of MO that conserves the sector of the chain, None when
    there is none. In a state of the sector every other part has the
    expectation value zero, exactly (<Cdag_up C_dn> at fixed Sz), while a
    session in a sector refuses to build it. MO itself comes back when the
    chain is in no sector, and when it cannot be split or is a matrix of
    ED, so that the caller decides. wf is the state: an ED state carries the
    sector of the object it was made on, and one made outside the sector of
    the chain is read with all of MO. An MPS needs no check, since the
    session converts it into the sector or refuses it."""
    from ..multioperator import MultiOperator
    sector = getattr(chain, "conserved_sector", None)
    if not sector or not isinstance(MO, MultiOperator):
        return MO
    own = getattr(wf, "MBO", None)
    if hasattr(own, "_sector_cols") and \
            (getattr(own, "conserved_sector", None) or {}) != sector:
        return MO
    names = tuple(sorted(sector))
    parts = charge_components(chain, MO, names)
    if parts is None:
        return MO
    return parts.get(tuple(0 for _ in names))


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


class ForbiddenPair(ValueError):
    """The charges of the two operators do not cancel, so their correlator
    vanishes by symmetry"""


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
    from ..pyitensor.sites.siteset import wrap
    mod = moduli(self, names)
    dqA = multioperator_charge(self, A, names)
    dqB = multioperator_charge(self, B, names)
    if dqA is not None and dqB is not None:
        if any(wrap(tuple(a + b for a, b in zip(dqA, dqB)), mod)):
            raise ForbiddenPair(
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
        opposite = wrap(tuple(-x for x in q), mod)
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
    from ..pyitensor.sites.siteset import wrap
    mod = sites.moduli(names)
    dq = wrap(tuple(int(x) for x in dq), mod)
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
            total = wrap(tuple(a + b for a, b in zip(total, q)), mod)
        if total != dq:
            raise ValueError(
                "the term %s changes %s by %s, and the operator it belongs "
                "to was expected to change it by %s"
                % (" ".join("%s(%d)" % f for f in factors), "/".join(names),
                   _charge_str(names, total), _charge_str(names, dq)))
    return out
