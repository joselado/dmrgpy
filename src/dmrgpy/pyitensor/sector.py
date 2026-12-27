"""Conserved-sector (quantum-number) mode: confining every calculation on
a chain to one total-charge sector, and leaving it again afterwards.

This is the pyitensor counterpart of mpscpp3/chain_session.h's
`set_conserved_sector`/`promote_to_dense` (and of mo_terms.h's
`expand_xy_terms`/`combine_terms`), reached from Python by exactly the
same `Many_Body_Chain.set_conserved_sector(Nf=6)` / `(Sz=0)` call. What a
sector means to a caller is identical on both backends -- "the ground
state at exactly six particles", with every operator built while it is set
checked for conserving the requested quantities, and `promote_to_dense()`
to leave the sector while keeping the state computed inside it.

How it is *implemented* differs, and the difference is worth stating
plainly rather than discovering later.

ITensor v3 confines the calculation structurally: a QN-carrying Index
sorts its basis states into per-charge blocks, every tensor built on it is
block-sparse, and an amplitude outside the sector has nowhere to be
stored. That is also where v3's speedup comes from (measured 2.0x at
n=40, 4.2x at n=60, see get_sites.h) -- and where its sharp edges come
from, since building a flux-violating operator aborts the process.

In pyitensor only the ground state of a sector is built this way:
Chain.gs_energy runs the block-sparse sweep of qndmrg.py, which stores
every tensor by charge blocks as v3 does, needs no penalty and is as
fast as v3, and hands back a dense graded state. Everything else keeps storage dense (see index.py:
an index only labels its states by charge), so there is no speedup, and
confinement has to be arranged rather than inherited. Two things arrange
it, and they cover different failure modes:

  * The Hamiltonian is normalized and charge-checked before it is built
    (`sector_terms`), exactly as v3 does -- so the operator actually being
    diagonalized commutes with every conserved charge, and DMRG started in
    a sector has no matrix element out of it. This is what makes the
    answer the sector's answer.

  * A charge penalty lambda*sum_k (Q_k - q_k)^2 is added to the operator
    the *variational* solves minimize (`charge_penalty_mpo`, used by
    gs_energy/excited_states only). This is the part v3 doesn't need. The
    reason it is needed here: contraction preserves exact zeros, but a
    dense LAPACK SVD does not -- Householder bidiagonalization mixes rows
    across charge blocks, so every truncation injects ~1e-16 of amplitude
    into neighboring sectors. Harmless when the target sector happens to
    contain the global ground state (a Heisenberg chain at Sz=0), and not
    harmless at all when it doesn't (a fermion chain away from the filling
    that minimizes the energy, the case this feature exists for): a
    variational sweep amplifies that dust geometrically toward the lower
    sector. The penalty is exactly zero on the target sector -- it changes
    no reported number, and `Chain.gs_energy` reports <H> under the
    unpenalized H regardless -- while turning any leaked amplitude into an
    energy cost that self-damps. It also makes the solve well-posed from
    any start state, in-sector or not.

A charge defined modulo n only, as the fermion parity Pf of a chain with
pairing or the clock charge T of a parafermion chain, adds modulo n
everywhere (siteset.wrap, Grading.key_mod), and its penalty is
lambda*(1-P) with P the projector on the charge q, an MPO of bond n
(_modular_penalty_mpo).

The penalty holds the state, not the bases of its bonds: the dense SVD
rotates every group of equal singular values across charge blocks, and the
truncation cuts through the group. So every variational solve ends with
grading.py's pass (Chain._grade), which brings the solved state to a form
with charge eigenstates as bond bases, labelled Link indices and no weight
outside the sector.

Nothing outside the variational solves needs the penalty: time evolution,
KPM and correlators are linear maps of an in-sector state under
charge-conserving operators, with no minimization to amplify dust. The
KPM recursion is the exception that needs a projection instead: with a
chemical potential or a field the other sectors lie outside its
Chebyshev window, where the dust of every truncation grows as T_k does
outside [-1,1], so every Chebyshev vector of a sector is projected on it
by its grading (chain.py's _kpm_project, grading.py's Grading.project).
The same projection ends Chain.apply_charged_terms, the apply of an
operator of charge dq that maps a state of sector q to q+dq, the one
place where an operator that changes the charge is built in a sector.

The non-Hermitian sweep (nhdmrg.py) is an eigen-solve that amplifies the
dust as much as a variational one, and it holds the sector by the grading
instead of the penalty: the pair starts graded, both local solves act on
the entries allowed by the charges only, and the shared isometry is
diagonalized block by block, so the states stay in the sector exactly, as
with the QN indices of v3. A penalty there stretched the spectrum of the
local problems, and on a sector level that is a conjugate pair the sweep
did not converge (2026-12-06 hole hunt, finding nh-1).
"""

import numpy as np

from . import backend as bk
from .autompo import HTerm
from .grading import Grading, block_svd
from .index import Index
from .mpscontainer import MPO, MPS
from .sites.siteset import wrap
from .tensor import ITensor

# Relative tolerance for "this coefficient cancelled exactly", mirroring
# mo_terms.h's combine_terms(): an exact cancellation leaves rounding dust,
# a genuinely small term does not.
_COMBINE_TOL = 1e-12
_ELEMENT_TOL = 1e-12  # "this matrix element is nonzero", as in op_charge()
# 2^4 = 16 expanded strings; a term with more takes reduce_spin_terms, which
# leaves the factors of electrons as they are (as in mo_terms.h)
MAX_XY_FACTORS = 4
MAX_XY_ELECTRONS = 16
# A Schmidt value of the start state below this, relative to the largest of
# its bond, is a zero of the factorization (sector_mps).
_START_ZERO = 1e-14
# _lowest_field_state gives up above this many partial charges in all.
FIELD_STATE_MAX = 40000
# swaps tried per step of the descent of lowest_product_state()
DESCENT_SWAPS = 512
# terms evaluated at most, over its steps
DESCENT_TERMS = 20000
# largest integer of a reduced block label; above it the blocks are not read
BLOCK_ENTRY_MAX = 1 << 40


# -- term-list normalization (mo_terms.h's expand_xy_terms/combine_terms) --

def _site_has_ladder_ops(sites, site):
    try:
        sites.site_type(site).matrix("S+")
        sites.site_type(site).matrix("S-")
    except Exception:
        return False
    return True


def _expansion_of(name):
    """Sx = (S+ + S-)/2, Sy = (S+ - S-)/(2i) = -i/2 S+ + i/2 S-."""
    if name == "Sx":
        return ((0.5 + 0j, "S+"), (0.5 + 0j, "S-"))
    return ((-0.5j, "S+"), (0.5j, "S-"))


def expand_xy_terms(sites, terms):
    """Expand every Sx/Sy factor into its two S+/S- pieces, term by term.

    Exact for any spin S, and a pure representation change. Sector mode
    needs it because the textbook Heisenberg Hamiltonian Sx.Sx+Sy.Sy+Sz.Sz
    conserves Sz only as a *sum*: term by term it does not, and the
    offending S+S+/S-S- strings only disappear once the Sx and Sy
    expansions are added together (see combine_terms). Factors are
    replaced in place, so the surviving factor order -- which matters for
    non-commuting same-site products -- is untouched; terms with no Sx/Sy
    factor, and factors on sites that define no S+/S- at all (the Z3/Z4
    clock operators, where "Sy" is not a spin ladder operator in the first
    place), pass through verbatim.
    """
    from ..multioperatortk.charge import _crowded, reduce_spin_terms
    terms = list(terms)
    if any(_crowded(sites, factors) for _, factors in terms):
        # every spin site as one matrix, so that equal operators of any
        # length are spelled the same
        terms = reduce_spin_terms(sites, terms)
    out = []
    for coef, factors in terms:
        factors = list(factors)
        xy_pos = [k for k, (name, site) in enumerate(factors)
                  if name in ("Sx", "Sy") and _site_has_ladder_ops(sites, site)]
        if not xy_pos:
            out.append((complex(coef), list(factors)))
            continue
        if len(xy_pos) > MAX_XY_ELECTRONS:
            raise ValueError(
                "conserved-sector mode: a term carries %d Sx/Sy factors of "
                "electrons, more than the %d this expansion supports -- write "
                "it with S+/S- instead" % (len(xy_pos), MAX_XY_ELECTRONS))
        for mask in range(1 << len(xy_pos)):
            c = complex(coef)
            new = list(factors)
            for b, k in enumerate(xy_pos):
                pc, pname = _expansion_of(factors[k][0])[(mask >> b) & 1]
                c *= pc
                new[k] = (pname, factors[k][1])
            if c == 0:
                continue
            out.append((c, new))
    return out


def combine_terms(terms):
    """Sum the coefficients of identical operator strings and drop the ones
    that cancel, keeping first-appearance order otherwise. The factors of
    each term are sorted by site first, the order on one site kept and the
    coefficient signed for every two fermionic factors exchanged
    (HTerm.from_factors), so that Sx(i)Sy(j) and Sy(j)Sx(i) line up.
    Mirrors mo_terms.h's combine_terms()."""
    maxabs = max([abs(complex(c)) for c, _ in terms], default=0.0)
    tol = _COMBINE_TOL * maxabs
    seen, out = {}, []
    for coef, factors in terms:
        term = HTerm.from_factors(coef, factors)
        key = tuple(term.ops)
        if key in seen:
            i = seen[key]
            out[i] = (out[i][0] + term.coef, out[i][1])
        else:
            seen[key] = len(out)
            out.append((term.coef, list(term.ops)))
    return [(c, f) for c, f in out if abs(c) > tol]


# -- charges -------------------------------------------------------------

def op_charge(sites, name, site, names):
    """The charge a named single-site operator carries, as one integer per
    quantity in `names`, or None if it has no definite charge at all.

    Inferred from the operator's own matrix elements plus the charge
    labels the site set gives each local basis state: element (a,b) maps
    basis state a to basis state b (see sites/base.py's axis convention),
    so it shifts the charge by q(b)-q(a), and the operator has a definite
    charge only if every nonzero element shifts it the same way. `Sx` on
    Sz-graded spin sites is the standing counterexample -- its nonzero
    elements raise *and* lower. A charge modulo n (the parity Pf) is
    compared and returned modulo n, in 0..n-1. An identically-zero operator carries no
    charge at all, exactly as in chain_session.h's op_charge().
    """
    mat = sites.site_type(site).matrix(name)
    mod = sites.moduli(names)
    found = None
    d = sites.dim(site)
    for a in range(1, d + 1):
        for b in range(1, d + 1):
            if abs(mat[a - 1, b - 1]) < _ELEMENT_TOL:
                continue
            delta = wrap(tuple(x - y for x, y in zip(
                sites.state_charge(site, b, names),
                sites.state_charge(site, a, names))), mod)
            if found is None:
                found = delta
            elif delta != found:
                return None
    return found if found is not None else tuple(0 for _ in names)


def _sector_string(sector):
    return ", ".join("%s=%d" % (k, v) for k, v in sector) or "(no sector)"


def _term_string(factors):
    return "*".join("%s(%d)" % (name, site) for name, site in factors) \
        or "(empty term)"


def _charge_string(names, charge):
    parts = ["%s=%d" % (n, c) for n, c in zip(names, charge) if c != 0]
    return ", ".join(parts) or "(no charge)"


def _vanishes(sites, factors):
    """Whether the factors of one site multiply to zero, as the S+ S+ of the
    expansion of Sx Sx on a spin 1/2"""
    per_site = {}
    for name, site in factors:
        per_site.setdefault(site, []).append(name)
    for site, ops in per_site.items():
        if len(ops) > 1:
            m = np.asarray(sites.site_type(site).matrix(ops[0]))
            for name in ops[1:]:
                # the matrices are indexed [ket, bra], so the product A B is
                # that of B and A: N Cdag is Cdag, and Cdag N is zero
                m = np.asarray(sites.site_type(site).matrix(name)) @ m
            if np.max(np.abs(m)) < _ELEMENT_TOL:
                return True
    return False


def sector_terms(sites, sector, terms):
    """Normalize a term list for sector mode and reject what still doesn't
    conserve the sector, naming it.

    Normalization is expand_xy_terms + combine_terms (see those): it is
    what lets the textbook Sx.Sx+Sy.Sy+Sz.Sz Heisenberg Hamiltonian
    through, since the strings that break Sz individually cancel exactly
    once expanded. Whatever survives that and still carries a net charge is
    an operator the caller cannot have while a sector is set -- a bare `C`
    on an Nf-conserving chain, a transverse field on an Sz-conserving one
    -- and raises ValueError rather than quietly returning an answer from
    the wrong Hilbert space.

    `sector` is a sorted list of (name, target) pairs.
    """
    names = tuple(k for k, _ in sector)
    mod = sites.moduli(names)
    out = [t for t in combine_terms(expand_xy_terms(sites, terms))
           if not _vanishes(sites, t[1])]
    for coef, factors in out:
        total = tuple(0 for _ in names)
        for name, site in factors:
            q = op_charge(sites, name, site, names)
            if q is None:
                raise ValueError(
                    "conserved-sector mode (%s): operator \"%s\" at site %d "
                    "carries no definite charge, so no operator containing it "
                    "can be built while a sector is set. Write the model with "
                    "S+/S- (or Cdag/C) instead, or clear the sector."
                    % (_sector_string(sector), name, site))
            total = wrap(tuple(a + b for a, b in zip(total, q)), mod)
        if any(total):
            raise ValueError(
                "conserved-sector mode (%s): the term %s changes the conserved "
                "quantum numbers by %s -- every operator built on a chain with "
                "a sector set must conserve them. (Terms are named after the "
                "exact Sx/Sy -> S+/S- expansion and the cancellation of strings "
                "that only conserve the sector as a sum, so this may not be "
                "spelled the way it was written.)"
                % (_sector_string(sector), _term_string(factors),
                   _charge_string(names, total)))
    return out


# -- in-sector starting states -------------------------------------------

def sector_state_plan(sites, sector):
    """One per-site basis-state assignment (1-based) whose charges add up
    to exactly the requested sector.

    Both the reachability check set_conserved_sector() runs -- so an
    impossible target errors at request time rather than mid-sweep -- and
    the arrangement the starting state is built from. A small dynamic
    program over reachable partial charges rather than a greedy fill,
    because with more than one conserved quantity (a Hubbard chain at
    fixed Nf *and* Sz) greedy choices dead-end; each layer keeps one
    representative per distinct partial charge, so its size is bounded by
    the number of reachable charge tuples, not by the number of
    assignments. Transcribed from chain_session.h's sector_state_plan().
    """
    names = tuple(k for k, _ in sector)
    mod = sites.moduli(names)
    target = wrap(tuple(v for _, v in sector), mod)
    n, nq = sites.length(), len(names)

    # per-suffix reachable charge range, to prune partial sums that can no
    # longer close the gap; a charge modulo n has none, and is compared with
    # its target on the last site
    smin = [[0] * nq for _ in range(n + 2)]
    smax = [[0] * nq for _ in range(n + 2)]
    for i in range(n, 0, -1):
        charges = [sites.state_charge(i, st, names)
                   for st in range(1, sites.dim(i) + 1)]
        for k in range(nq):
            col = [c[k] for c in charges]
            smin[i][k] = min(col) + smin[i + 1][k]
            smax[i][k] = max(col) + smax[i + 1][k]

    layers = [[(tuple([0] * nq), -1, 0)]]  # (partial charge, prev index, state)
    for i in range(1, n + 1):
        seen, layer = set(), []
        for pi, (charge, _, _) in enumerate(layers[i - 1]):
            for st in range(1, sites.dim(i) + 1):
                c = sites.state_charge(i, st, names)
                partial = wrap(tuple(a + b for a, b in zip(charge, c)), mod)
                if any((i == n and partial[k] != target[k]) if mod[k]
                        else partial[k] + smin[i + 1][k] > target[k]
                        or partial[k] + smax[i + 1][k] < target[k]
                        for k in range(nq)):
                    continue
                if partial in seen:
                    continue  # one representative is enough
                seen.add(partial)
                layer.append((partial, pi, st))
        if not layer:
            raise ValueError(
                "conserved sector: no state of this chain has %s -- the "
                "requested sector is empty" % _sector_string(sector))
        layers.append(layer)

    plan = [1] * n
    at = 0
    for i in range(n, 0, -1):
        _, prev, st = layers[i][at]
        plan[i - 1] = st
        at = prev
    return plan


def _completion_weights(sites, names, target):
    """weights[i] = {partial charge of sites 1..i-1: number of states of
    sites i..n that complete it to target}, for i = 1..n+1, each layer
    divided by its largest value (only ratios inside a layer are used), and
    restricted to the partial charges that sites 1..i-1 can reach."""
    n = sites.length()
    mod = sites.moduli(names)
    charges = [None] + [[sites.state_charge(i, st, names)
                         for st in range(1, sites.dim(i) + 1)]
                        for i in range(1, n + 1)]
    left = [None, {tuple([0]*len(target))}]
    for i in range(1, n + 1):
        left.append({wrap(tuple(a + b for a, b in zip(p, c)), mod)
                     for p in left[i] for c in charges[i]})
    weights = [None]*(n + 2)
    weights[n + 1] = {wrap(tuple(target), mod): 1.0}
    for i in range(n, 0, -1):
        layer = {}
        nxt = weights[i + 1]
        for p in left[i]:
            w = 0.0
            for c in charges[i]:
                w += nxt.get(wrap(tuple(a + b for a, b in zip(p, c)), mod),
                             0.0)
            if w > 0:
                layer[p] = w
        top = max(layer.values()) if layer else 1.0
        weights[i] = {p: w/top for p, w in layer.items()}
    return charges, weights


def _permuted_arrangements(sites, sector, k, seed=0):
    """`k` in-sector product states: the same multiset of local basis
    states as sector_state_plan()'s, shuffled among the sites that can host
    them. Permuting within one site-type code keeps every state legal on
    the site it lands on. The sites of a group also have the same charges
    (the up and the down modes of an interleaved spinful chain do not), so
    any permutation is charge-neutral and all of these live in the
    requested sector."""
    base = sector_state_plan(sites, sector)
    names = tuple(k for k, _ in sector)
    codes = sites.site_codes()
    positions = {}
    for i, code in enumerate(codes):
        charges = tuple(sites.state_charge(i + 1, st, names)
                        for st in range(1, sites.dim(i + 1) + 1))
        positions.setdefault((code, charges), []).append(i)
    rng = np.random.RandomState(1234 + int(seed))
    out = [list(base)]  # the deterministic plan is always one of them
    for _ in range(1, k):
        plan = list(base)
        for pos in positions.values():
            vals = [base[i] for i in pos]
            rng.shuffle(vals)
            for j, i in enumerate(pos):
                plan[i] = vals[j]
        # each site then takes a random state among those with the same
        # conserved charges: the sector is unchanged, and a quantity the
        # sector does not fix (the S^z of a Hubbard chain at fixed Nf) is
        # no longer pinned to the value of the plan, which a permutation
        # alone keeps, so a solve whose H conserves it could not leave it
        # (chain_session.h's sector_state_arrangements has the measurement)
        for i in range(len(plan)):
            q = sites.state_charge(i + 1, plan[i], names)
            same = [st for st in range(1, sites.dim(i + 1) + 1)
                    if sites.state_charge(i + 1, st, names) == q]
            if len(same) > 1:
                plan[i] = same[rng.randint(len(same))]
        out.append(plan)
    return out


def _uniform_arrangements(sites, sector, k, seed=0):
    """`k` in-sector product states: sector_state_plan()'s plan, and k-1
    product states drawn uniformly from all product states of the sector.
    Each draw walks the sites from the left and takes the state of a site
    with probability proportional to the number of ways the remaining sites
    can complete the sector (_completion_weights), which is exactly the
    uniform distribution over the product states of the sector."""
    names = tuple(q for q, _ in sector)
    target = [v for _, v in sector]
    base = sector_state_plan(sites, sector)
    out = [list(base)]  # the deterministic plan is always one of them
    if k <= 1:
        return out
    mod = sites.moduli(names)
    charges, weights = _completion_weights(sites, names, target)
    rng = np.random.RandomState(1234 + int(seed))
    n = sites.length()
    for _ in range(1, k):
        p = tuple([0]*len(target))
        plan = []
        for i in range(1, n + 1):
            nxt = weights[i + 1]
            options = [wrap(tuple(a + b for a, b in zip(p, c)), mod)
                       for c in charges[i]]
            w = np.array([nxt.get(o, 0.0) for o in options])
            st = int(rng.choice(len(w), p=w/w.sum()))
            plan.append(st + 1)
            p = options[st]
        out.append(plan)
    return out


def sector_state_arrangements(sites, sector, k, seed=0):
    """`k` in-sector product states: half of them permutations of the one
    plan of sector_state_plan() (_permuted_arrangements, the plan first),
    and half drawn uniformly from all product states of the sector
    (_uniform_arrangements).

    The uniform half reaches every charge that H may conserve and the
    sector does not fix: at even Nf on native spinful sites the plan has
    only empty and doubly occupied sites, so no permutation had a singly
    occupied site, and get_excited of ysr.kondo_chain(3) at Nf=4, Sz=0
    stayed with an empty or doubly occupied impurity, 3.39 above ED. The
    permuted half keeps the start that is balanced between the parts of a
    chain: with the uniform draws alone the surrogate dimer of
    test_ysr_parity.py (two spins on two baths with no coupling, whose
    S^z splits are conserved) stopped in a wrong split in 4 of 10 starts."""
    h = max(1, k // 2)
    out = _permuted_arrangements(sites, sector, h, seed=seed)
    if k > h:
        out = out + _uniform_arrangements(sites, sector, k - h + 1,
                                          seed=seed)[1:]
    return out


def _lowest_field_state(sites, sector, field):
    """The product state of the sector (0-based site states) of least
    sum_i field[i][state of site i], exactly, layer by layer over the
    partial charges as sector_state_plan(). None when the layers hold more
    than FIELD_STATE_MAX partial charges in all (long chains with several
    conserved quantities)."""
    names = tuple(k for k, _ in sector)
    mod = sites.moduli(names)
    target = wrap(tuple(v for _, v in sector), mod)
    n, nq = sites.length(), len(names)
    q = [[sites.state_charge(i, st, names)
          for st in range(1, sites.dim(i) + 1)] for i in range(1, n + 1)]
    lo, hi = [[0]*nq], [[0]*nq]  # the range of the charge right of a site
    for c in reversed(q):
        lo.append([lo[-1][k] + min(x[k] for x in c) for k in range(nq)])
        hi.append([hi[-1][k] + max(x[k] for x in c) for k in range(nq)])
    lo, hi = lo[::-1], hi[::-1]
    layers, held = [{tuple([0]*nq): (0.0, None, None)}], 0
    for i in range(n):
        layer = {}
        for part, (e, _, _) in layers[-1].items():
            for st, c in enumerate(q[i]):
                new = wrap(tuple(a + b for a, b in zip(part, c)), mod)
                if any(not mod[k] and (new[k] + lo[i + 1][k] > target[k]
                                       or new[k] + hi[i + 1][k] < target[k])
                       for k in range(nq)):
                    continue
                en = e + float(field[i][st])
                if new not in layer or en < layer[new][0]:
                    layer[new] = (en, part, st)
        held += len(layer)
        if held > FIELD_STATE_MAX:
            return None
        layers.append(layer)
    at, plan = target, []
    for layer in reversed(layers[1:]):
        if at not in layer:
            return None
        _, at, st = layer[at]
        plan.append(st)
    return plan[::-1]


# _lowest_diagonal_state(): the partial states it keeps per site (above that
# it prunes and is not exact), the difference between energies it takes as
# equal, in units of the largest coefficient of H, and the size of
# the site block an offdiagonal term of the tie break may span
SWEEP_STATES = 4096
SWEEP_TIE = 1e-12
SWEEP_TIE_BLOCK = 64
# partial states of low_product_states(), and its number of products of terms
# and states over which it keeps fewer
LOW_STATES = 4096
LOW_STATES_WORK = 10**8


def _lowest_diagonal_state(sites, sector, terms, resolved, spans):
    """(plan, exact): the product state of the sector (0-based site states)
    of least <p|H|p>, by one sweep over the sites. Of all the partial states
    with the same charge and the same states on the sites that a later term
    still reads, only the lowest one is kept, which loses nothing. So the
    answer is exact as long as at most SWEEP_STATES of them are held; above
    that the lowest ones of each charge are kept and exact is False (long
    range terms, many charges). plan is None when the sector is empty.

    Equal energies are common (one electron per orbital with any spins), and
    the state is the start of a solve. There the state that H moves most is
    taken, by sum |c|^2 |t|p>|^2 over the offdiagonal terms t, which is a sum
    of products of site functions as well: the Neel state and not a domain."""
    n = sites.length()
    names = tuple(k for k, _ in sector)
    mod = sites.moduli(names)
    target = np.array(wrap(tuple(v for _, v in sector), mod), dtype=np.int64)
    q = [np.array([sites.state_charge(i, st, names)
                   for st in range(1, sites.dim(i) + 1)],
                  dtype=np.int64).reshape(sites.dim(i), len(names))
         for i in range(1, n + 1)]
    lo = np.zeros((n + 1, len(names)), dtype=np.int64)
    hi = lo.copy()
    for i in range(n - 1, -1, -1):
        lo[i], hi[i] = lo[i + 1] + q[i].min(axis=0), hi[i + 1] + q[i].max(axis=0)
    # every term as weight * prod_j f_j(state of site j), without constants
    ends, ties = [[] for _ in range(n)], [[] for _ in range(n)]
    scale = 0.0 # the largest coefficient that is not a constant

    def add(to, c, factors, first):
        nonlocal scale
        fs = []
        for j, x in enumerate(factors):
            if np.ptp(x.real) == 0 and np.ptp(x.imag) == 0:
                c = c*x[0]
            else:
                fs.append((first - 1 + j, x))
        if fs and c != 0:
            to[fs[-1][0]].append((c, fs))
            if to is ends:
                scale = max(scale, abs(c))
    for t, mats, (first, last) in zip(terms, resolved, spans):
        ms = [np.asarray(m) for m in mats[first - 1:last]]
        d = [np.diag(m).astype(complex) for m in ms]
        if all(np.any(x) for x in d):
            add(ends, t.coef, d, first)
        elif np.prod([m.shape[0] for m in ms[1:]], dtype=float) <= SWEEP_TIE_BLOCK:
            add(ties, -abs(t.coef)**2,
                [np.sum(np.abs(m)**2, axis=0).astype(complex) for m in ms],
                first)
    run = lambda tie: _sweep_diagonal(sites, q, target, lo, hi, ends, tie,
                                      SWEEP_TIE*scale, mod)
    plan, exact, e = run(ties)
    if not exact and any(ties): # the moves keep more sites open
        bare, exact, low = run([[] for _ in range(n)])
        # the pruned sweep keeps its choice where it is as low
        if plan is None or (bare is not None and e > low + SWEEP_TIE*scale*n):
            plan = bare
    return plan, exact


def _sweep_diagonal(sites, q, target, lo, hi, ends, ties, step, mod):
    """The sweep of _lowest_diagonal_state(): q[i] the charges of the states
    of site i, target those of the sector, lo and hi the range that the
    sites from i on can add, ends[i] and ties[i] the terms (c, [(j, f_j)])
    that end at site i, of the energy and of the choice between energies
    equal to step, mod the moduli of the charges. Returns the plan, whether it is exact, and its energy."""
    n, names = len(q), range(q[0].shape[1])
    cyclic = [k for k in names if mod[k]]
    fixed = [k for k in names if not mod[k]] # the ones with a range
    until = np.arange(n) # the last site that reads the state of a site
    for i in range(n):
        for _, fs in ends[i] + ties[i]:
            for j, _ in fs:
                until[j] = max(until[j], i)
    rng = np.random.RandomState(99)
    code = [rng.randint(1, 2**62, size=len(x), dtype=np.int64).astype(np.uint64)
            for x in q]
    qcode = rng.randint(1, 2**62, size=len(names), dtype=np.int64).astype(np.uint64)
    plans = np.zeros((1, 0), dtype=np.int16)
    charge, exact = np.zeros((1, len(names)), dtype=np.int64), True
    e, tie = np.zeros(1), np.zeros(1)

    def level(e): # equal energies differ by rounding
        return np.floor(e/step + .377) if step > 0 else e
    for i in range(n):
        d = len(q[i])
        new = np.tile(np.arange(d), len(plans))
        plans = np.concatenate([np.repeat(plans, d, axis=0),
                                new[:, None].astype(np.int16)], axis=1)
        charge = np.repeat(charge, d, axis=0) + q[i][new]
        for k in cyclic:
            charge[:, k] %= mod[k]
        e, tie = np.repeat(e, d), np.repeat(tie, d)
        ok = np.all(((charge + lo[i + 1] <= target)
                     & (charge + hi[i + 1] >= target))[:, fixed], axis=1)
        if i == n - 1:
            ok &= np.all((charge == target)[:, cyclic], axis=1)
        plans, charge, e, tie = plans[ok], charge[ok], e[ok], tie[ok]
        if len(plans) == 0:
            return None, exact, np.inf

        def added(ts):
            out = np.zeros(len(plans))
            for c, fs in ts:
                w = np.full(len(plans), c, dtype=complex)
                for j, x in fs:
                    w *= x[plans[:, j]]
                out += w.real
            return out
        e, tie = e + added(ends[i]), tie + added(ties[i])
        with np.errstate(over="ignore"):
            qkey = (charge.astype(np.uint64)*qcode).sum(axis=1, dtype=np.uint64)
            key = qkey.copy()
            for j in range(i + 1):
                if until[j] > i:
                    key += code[j][plans[:, j]]
        order = np.lexsort((tie, level(e), key))
        keep = order[np.concatenate(
            [[True], key[order][1:] != key[order][:-1]])]
        if len(keep) > SWEEP_STATES:
            exact = False
            keep = keep[np.lexsort((tie[keep], level(e[keep]), qkey[keep]))]
            starts = np.flatnonzero(np.concatenate(
                [[True], qkey[keep][1:] != qkey[keep][:-1]]))
            rank = np.arange(len(keep)) - np.repeat(
                starts, np.diff(np.append(starts, len(keep))))
            keep = keep[np.lexsort((e[keep], rank))[:SWEEP_STATES]]
        plans, charge, e, tie = plans[keep], charge[keep], e[keep], tie[keep]
    best = np.lexsort((tie, level(e)))[0]
    return [int(x) for x in plans[best]], exact, e[best]


def bound_tolerance(terms, rtol):
    """How far a solve has to be above a product state to be wrong: rtol
    times the sum of |c| of the terms that are not constant, with the
    rounding of the constants as a floor."""
    s, c = 0.0, 0.0
    for x, fs in terms:
        if any(f[0] != "Id" for f in fs):
            s += abs(complex(x))
        else:
            c += abs(complex(x))
    return rtol*s + 1e-14*(s + c)


def lowest_product_state(sites, sector, ampo, k, seed=0):
    """(E, plan): the lowest <p|H|p> found over product states p of the
    sector, H the operator of ampo, and the state (0-based site states). E
    is a variational bound on the lowest energy of the sector. It is the
    lowest one of all, from _lowest_diagonal_state(), unless H has diagonal
    terms of so long a range, or so many charges, that this sweep prunes.
    Then k draws of sector_state_arrangements() and the lowest state of the
    one-site part of H (_lowest_field_state) are searched too, and the lowest
    of them all goes down by swaps of two sites. The draws alone missed the
    pattern of domains of an easy-axis ferromagnet of 20 spins in random
    fields in most cases, and hold a state with one electron per orbital
    with probability 2^n/binom(2n, n) each."""
    from .mpobuilder import _resolve_terms
    n = sites.length()
    terms = [t for t in ampo.terms if t.coef != 0]
    resolved, spans = _resolve_terms(terms, sites)
    swept, exact = _lowest_diagonal_state(sites, sector, terms, resolved,
                                          spans)
    diags = [[np.diag(np.asarray(m)) for m in mats[first - 1:last]]
             for mats, (first, last) in zip(resolved, spans)]
    field = [np.zeros(sites.dim(i)) for i in range(1, n + 1)]
    for t, d, (first, last) in zip(terms, diags, spans):
        if first == last:
            field[first - 1] = field[first - 1] + np.real(t.coef*d[0])
    if exact and swept is not None:
        plans = [swept]
    else:
        plans = [[s - 1 for s in plan] for plan in
                 sector_state_arrangements(sites, sector, k, seed=seed)]
        for low in (swept, _lowest_field_state(sites, sector, field)):
            if low is not None:
                plans.append(low)
    plans = np.unique(np.array(plans, dtype=int), axis=0)
    # only the terms with a diagonal part count
    kept = [(t.coef, d, first) for t, d, (first, _) in
            zip(terms, diags, spans) if all(np.any(x) for x in d)]

    def energies(ps):
        out = np.zeros(len(ps), dtype=complex)
        for c, d, first in kept:
            w = np.full(len(ps), c, dtype=complex)
            for j, x in enumerate(d):
                w = w*x[ps[:, first - 1 + j]]
            out += w
        return out
    e = energies(plans)
    best = int(np.argmin(e.real))
    if swept is not None: # of equal ones, that of the sweep
        s = int(np.flatnonzero(np.all(plans == np.array(swept), axis=1))[0])
        if e.real[s] <= e.real[best] + 1e-12*sum(abs(c) for c, *_ in kept):
            best = s
    if exact and swept is not None:
        return float(e.real[best]), [int(x) for x in plans[best]]
    # descent from the lowest one: swap the states of two sites with the same
    # charges, which keeps the sector, while the energy goes down
    p, low_e, still = plans[best].copy(), float(e.real[best]), 0
    names = tuple(name for name, _ in sector)
    kinds = [tuple(sites.state_charge(i, st, names)
                   for st in range(1, sites.dim(i) + 1))
             for i in range(1, n + 1)]
    pairs = np.array([(i, j) for i in range(n) for j in range(i)
                      if kinds[i] == kinds[j]], dtype=int).reshape(-1, 2)
    rng = np.random.RandomState(4321 + int(seed))
    for _ in range(min(2*n, DESCENT_TERMS//(len(kept) + 1))):
        use = pairs[p[pairs[:, 0]] != p[pairs[:, 1]]]
        if len(use) > DESCENT_SWAPS:
            use = use[rng.choice(len(use), DESCENT_SWAPS, replace=False)]
        if len(use) == 0 or still > 2:
            break
        trial, row = np.repeat(p[None], len(use), axis=0), np.arange(len(use))
        trial[row, use[:, 0]] = p[use[:, 1]]
        trial[row, use[:, 1]] = p[use[:, 0]]
        en = energies(trial).real
        b = int(np.argmin(en))
        if en[b] < low_e:
            p, low_e, still = trial[b], float(en[b]), 0
        else:
            still += 1
    return low_e, [int(x) for x in p]


def product_state_blocks(sites, ampo, plans):
    """The block of each product state of plans (0-based site states) under
    the operator of ampo: two states have the same label exactly when their
    difference is in the lattice of the moves of H (qndmrg.extra_charge),
    so that no charge of the form prod_k u_k(n_k) tells them apart. Two
    states with different labels are in different invariant subspaces of H.
    Two states with the same label can still be disconnected (a constraint
    that is not a charge of this form). Returns a list of bytes, or None
    when the moves cannot be read."""
    from ..vevtk.mettsvev import _Lattice
    from .mpobuilder import _resolve_terms
    from . import qndmrg
    n = sites.length()
    dims = [sites.dim(k) for k in range(1, n + 1)]
    index, dim = [], 0
    for d in dims:
        index.append([-1] + list(range(dim, dim + d - 1)))
        dim += d - 1
    plans = np.asarray(plans, dtype=int).reshape(-1, n)
    if dim == 0:
        return [b""]*len(plans)
    terms = [t for t in ampo.terms if t.coef != 0]
    resolved, spans = _resolve_terms(terms, sites)
    moves = {}
    for t, mats, (first, last) in zip(terms, resolved, spans):
        if not qndmrg._term_moves(mats, first, last, t.coef, moves):
            return None
        if len(moves) > qndmrg.MAX_MOVES:
            return None
    L = _Lattice(dim)
    for key, parts in moves.items():
        if not qndmrg._is_move(parts, dims):
            continue
        v = {}
        for k, a, b in key:
            if index[k][a] >= 0:
                v[index[k][a]] = v.get(index[k][a], 0) + 1
            if index[k][b] >= 0:
                v[index[k][b]] = v.get(index[k][b], 0) - 1
        L.add(v)
    # the coordinates of the states, reduced by the rows of the Hermite
    # form from the lowest pivot up, which is one vector per coset
    V = np.zeros((len(plans), dim), dtype=np.int64)
    rows = np.arange(len(plans))
    for k in range(n):
        col = np.array(index[k], dtype=int)[plans[:, k]]
        on = col >= 0
        V[rows[on], col[on]] = 1
    for p in sorted(L.rows):
        r = L.rows[p]
        if max(abs(c) for c in r.values()) > BLOCK_ENTRY_MAX:
            return None
        q = V[:, p] // int(r[p])
        if not np.any(q):
            continue
        for j, c in r.items():
            V[:, j] -= q*int(c)
        if np.abs(V).max() > BLOCK_ENTRY_MAX:
            return None
    return [row.tobytes() for row in V]


# The one-site changes of lowest_product_states_by_block: the states each step
# goes on from, and those it keeps, per site
ONE_SITE_FRONT = 4
ONE_SITE_KEPT = 2


def lowest_product_states_by_block(sites, sector, ampo, k, nblocks, seed=0,
                                   low=None):
    """[(E, plan)]: the lowest <p|H|p> found in each of the nblocks blocks
    of lowest such energy (product_state_blocks), lowest first, with the
    state (0-based site states). The states searched are those of
    lowest_product_state(), its result (low, when the caller has it), the
    swaps of two sites of that result, and chains of changes of one site
    that keep the charges of the sector, each going on from the lowest
    states of the step before it: a swap keeps the total Sz of electrons at
    fixed Nf, so it alone never left the polarized block. None when the
    blocks cannot be read. A block that none of these states is in is not in
    the list."""
    from .mpobuilder import _resolve_terms
    n = sites.length()
    if low is None:
        low = lowest_product_state(sites, sector, ampo, k, seed=seed)
    p0 = low[1]
    terms = [t for t in ampo.terms if t.coef != 0]
    resolved, spans = _resolve_terms(terms, sites)
    diags = [[np.diag(np.asarray(m)) for m in mats[first - 1:last]]
             for mats, (first, last) in zip(resolved, spans)]
    kept = [(t.coef, d, first) for t, d, (first, _) in
            zip(terms, diags, spans) if all(np.any(x) for x in d)]

    def energies(plans):
        e = np.zeros(len(plans), dtype=complex)
        for c, d, first in kept:
            w = np.full(len(plans), c, dtype=complex)
            for j, x in enumerate(d):
                w = w*x[plans[:, first - 1 + j]]
            e += w
        return e.real

    plans = [[s - 1 for s in plan] for plan in
             sector_state_arrangements(sites, sector, k, seed=seed)]
    plans.append(list(p0))
    names = tuple(name for name, _ in sector)
    kinds = [tuple(sites.state_charge(i, st, names)
                   for st in range(1, sites.dim(i) + 1))
             for i in range(1, n + 1)]
    swaps = 0
    for i in range(n):
        for j in range(i):
            if (kinds[i] == kinds[j] and p0[i] != p0[j]
                    and swaps < DESCENT_SWAPS):
                q = list(p0)
                q[i], q[j] = p0[j], p0[i]
                plans.append(q)
                swaps += 1
    front, seen = [list(p0)], {tuple(p0)}
    for _ in range(nblocks):
        new = set()
        for p in front:
            for i in range(n):
                for st, q in enumerate(kinds[i]):
                    if st != p[i] and q == kinds[i][p[i]]:
                        new.add(tuple(p[:i]) + (st,) + tuple(p[i + 1:]))
        new = sorted(new - seen)
        if not new:
            break
        seen |= set(new)
        new = np.array(new, dtype=int)
        new = new[np.argsort(energies(new), kind="stable")[:ONE_SITE_KEPT*n]]
        plans.extend(new.tolist())
        front = new[:ONE_SITE_FRONT].tolist()
    plans = np.unique(np.array(plans, dtype=int), axis=0)
    e = energies(plans)
    labels = product_state_blocks(sites, ampo, plans)
    if labels is None:
        return None
    best = {}
    for i in np.argsort(e, kind="stable"):
        if labels[i] not in best:
            best[labels[i]] = (float(e[i]), [int(x) for x in plans[i]])
            if len(best) >= nblocks:
                break
    return list(best.values())


def low_product_states(sites, sector, ampo, k, window):
    """(plans, H): the up to k product states of the sector (0-based site
    states, one per row) of lowest <p|H|p>, lowest first and at most window
    above the first, and the matrix of the operator of ampo between them,
    without its constants. Under a charge penalty they are the states that
    pay nothing, also those that H joins only through states that pay.

    One sweep over the sites. Of the partial states that every later term
    reads in the same way (the same sums of coefficient times factors on the
    sites so far, the partial charge for a penalty) the k lowest are kept,
    which loses nothing. Above LOW_STATES partial states in all, the lowest
    of each kind are kept, and a low state can be absent."""
    from .mpobuilder import _resolve_terms
    n = sites.length()
    names = tuple(name for name, _ in sector)
    mod = sites.moduli(names)
    target = wrap(tuple(v for _, v in sector), mod)
    terms = [t for t in ampo.terms if t.coef != 0]
    resolved, spans = _resolve_terms(terms, sites)
    # cross[i]: what the terms that go on after site i read up to it, as one
    # sum with a random number for each kind of rest
    ends, cross = [[] for _ in range(n)], [{} for _ in range(n)]
    moving, scale, kinds, rng = [], 0.0, {}, np.random.RandomState(99)
    for t, mats, (first, last) in zip(terms, resolved, spans):
        ms = [(first - 1 + j, np.asarray(m))
              for j, m in enumerate(mats[first - 1:last])]
        if any(np.any(m - np.diag(np.diag(m))) for _, m in ms):
            moving.append((t.coef, ms))
        c, fs = t.coef, []
        for j, m in ms:
            x = np.diag(m).astype(complex)
            if np.all(x == x[0]):
                c = c*x[0]
            else:
                fs.append((j, x))
        if c == 0 or not fs:
            continue
        scale = max(scale, abs(c))
        ends[fs[-1][0]].append((c, fs))
        names_of = [(j, x.tobytes()) for j, x in fs]
        for i in range(fs[0][0], fs[-1][0]):
            m = sum(j <= i for j, _ in fs)
            rest = tuple(names_of[m:])
            if rest not in kinds:
                kinds[rest] = complex(*rng.uniform(1, 2, size=2))
            was = cross[i].get(tuple(names_of[:m]), (0, None))[0]
            cross[i][tuple(names_of[:m])] = (was + c*kinds[rest], fs[:m])

    def product(c, fs, ps):
        w = np.full(len(ps), c, dtype=complex)
        for j, x in fs:
            w *= x[ps[:, j]]
        return w
    cap = max(k, min(LOW_STATES, LOW_STATES_WORK//(1 + sum(map(len, cross)))))
    plans, e = np.zeros((1, 0), dtype=np.int64), np.zeros(1)
    charge = np.zeros((1, len(names)), dtype=np.int64)
    qs = [np.array([sites.state_charge(i, st, names)
                    for st in range(1, sites.dim(i) + 1)], dtype=np.int64
                   ).reshape(sites.dim(i), len(names)) for i in range(1, n + 1)]
    fixed = np.array([not m for m in mod], dtype=bool)
    for i in range(n):
        q, d = qs[i], len(qs[i])
        new = np.tile(np.arange(d), len(plans))
        plans = np.concatenate([np.repeat(plans, d, axis=0), new[:, None]],
                               axis=1)
        charge = np.repeat(charge, d, axis=0) + q[new]
        for a, m in enumerate(mod):
            if m:
                charge[:, a] %= m
        e = np.repeat(e, d)
        left = np.array(target, dtype=np.int64) - charge
        ok = np.all((left >= sum((x.min(axis=0) for x in qs[i + 1:]), 0*q[0]))
                    & (left <= sum((x.max(axis=0) for x in qs[i + 1:]), 0*q[0])),
                    axis=1, where=fixed)
        plans, charge, e = plans[ok], charge[ok], e[ok]
        if len(plans) == 0:
            return plans, np.zeros((0, 0))
        for c, fs in ends[i]:
            e = e + product(c, fs, plans).real
        if i == n - 1:
            break
        # what the later sites see of a partial state, as one number
        seen = charge@rng.uniform(1, 2, size=len(names))
        for c, past in cross[i].values():
            seen = seen + product(c, past, plans).real/scale
        seen = np.floor(seen*1e8 + .377)
        order = np.lexsort((e, seen))
        starts = np.flatnonzero(np.append(True, np.diff(seen[order]) != 0))
        rank = np.arange(len(order)) - np.repeat(
            starts, np.diff(np.append(starts, len(order))))
        keep, rank = order[rank < k], rank[rank < k]
        if len(keep) > cap:
            keep = keep[np.lexsort((e[keep], rank))[:cap]]
        plans, charge, e = plans[keep], charge[keep], e[keep]
    keep = np.flatnonzero(np.all(charge == np.array(target, dtype=np.int64),
                                 axis=1))
    keep = keep[np.argsort(e[keep], kind="stable")[:k]]
    if len(keep) == 0:
        return plans[:0], np.zeros((0, 0))
    keep = keep[e[keep] <= e[keep[0]] + window]
    plans, e = plans[keep], e[keep]
    # the terms that move something, from every state to those they reach
    H, ns = np.diag(e).astype(complex), len(plans)
    code = [rng.randint(1, 2**62, size=sites.dim(i + 1), dtype=np.int64)
            for i in range(n)]
    with np.errstate(over="ignore"):
        key = sum(code[i][plans[:, i]] for i in range(n))
        order = np.argsort(key)
        for c, ms in moving:
            col, w, to = np.arange(ns), np.full(ns, c, dtype=complex), key
            for j, m in ms:
                s = plans[col, j]
                if not np.any(m - np.diag(np.diag(m))):
                    w = w*np.diag(m)[s]
                    continue
                d = len(m)
                w = (w[:, None]*m[:, s].T).reshape(-1)
                to = (to[:, None] - code[j][s][:, None]
                      + code[j][None, :]).reshape(-1)
                col, on = np.repeat(col, d), w != 0
                col, w, to = col[on], w[on], to[on]
            at = np.minimum(np.searchsorted(key[order], to), ns - 1)
            row = order[at]
            hit = (key[row] == to) & (row != col) # the diagonal is in e
            np.add.at(H, (row[hit], col[hit]), w[hit])
    return plans, (H + H.conj().T)/2


def sector_product_mps(sites, states):
    """A bond-dimension-1 product MPS from a per-site basis-state
    assignment (1-based states). Boundary sites carry no trivial edge link,
    matching this package's own MPS convention (mpscontainer.py)."""
    n = sites.length()
    links = [Index(1, tags="Link,l={}".format(i + 1)) for i in range(n - 1)]
    tensors = []
    for i in range(1, n + 1):
        s = sites.si(i)
        inds = ([links[i - 2]] if i > 1 else []) + [s] \
            + ([links[i - 1]] if i < n else [])
        # real entries: ITensor makes them complex outside
        # backend.real_arithmetic()
        arr = np.zeros(tuple(ind.dim for ind in inds))
        idx = tuple(states[i - 1] - 1 if ind.hastags("Site") else 0
                     for ind in inds)
        arr[idx] = 1.0
        tensors.append(ITensor(tuple(inds), arr))
    psi = MPS(tensors)
    psi.center = 1
    return psi


def sector_mps(sites, sector, m, seed=0, cutoff=0.0, real=False, first=()):
    """The starting state for a sector-mode solve: a normalized random
    superposition of up to `m` in-sector product states.

    A *single* product state would be a poor start for the same reason
    chain_session.h's default_mps() doesn't use one -- this package's DMRG
    has no noise term at all (see dmrg.py), so a start that is an exact
    eigenstate of the Hamiltonian has nothing to move it. Summing many of
    them keeps every amplitude inside the sector (a sum of in-sector states
    is in-sector) while giving the sweep a state with real bond dimension
    to work with. Half of the product states are drawn uniformly from the
    sector (sector_state_arrangements), so that the start reaches every
    charge H conserves and the sector does not fix.

    The coefficients are random rather than all equal, which is not
    cosmetic: an *equal-weight* symmetric sum is itself an exact
    eigenstate of a symmetric Hamiltonian often enough to matter, and a
    noise-free DMRG started on one never leaves it. Measured directly --
    a 2-site hopping chain at Nf=1 has exactly two in-sector product
    states, and (|10>+|01>)/sqrt(2) is the +1 eigenvector, so the
    equal-weight start returned the *highest* state of the sector instead
    of the lowest. Random coefficients break that symmetry while staying
    exactly in the sector, since every term of the sum is.

    first is a list of plans (1-based site states) that hold 90 percent of
    the weight of the sum, next to the drawn ones: Chain.nhdmrg takes the
    lowest product state of a block of a charge that the sector does not fix.

    real=True draws real coefficients, for the float64 solves of a real
    Hamiltonian (Chain.gs_energy, the block route of qndmrg.py,
    Chain.excited_states); the default draws complex ones.

    The sum is compressed to `m` states per bond in one sweep from the
    left, by charge blocks. The product states are different basis
    states, so the different right parts of them beyond a bond are
    orthonormal as they stand: with |psi> = sum_{a,x} C[a,x] |a>|x>, |a>
    the kept left states and |x> the right parts, the singular values of C
    are the Schmidt values of psi, and C is zero outside its charge
    blocks. No direct sum of the product states is formed. The state is
    graded (grading.py), every link labelled by its charges, with its
    centre on the last site. The sweep runs on the host on every backend.
    """
    m = max(1, int(m))
    # Draw from *more* arrangements than the bond dimension asked for and
    # let the truncating sum mix them, rather than summing exactly m of
    # them. Summing exactly m leaves a bond basis whose vectors are single
    # basis paths -- a sparse, highly structured state; oversampling and
    # truncating down to m gives a generic one of the same bond dimension,
    # which both converges faster and leaks less charge on the way. Measured
    # on a 40-site Heisenberg chain at Sz=0 (maxdim 100, the ramp starting
    # the state at 10), oversampled vs not: <(Q-q)^2> after one sweep
    # 3.5e-6 vs 5.1e-5, and the two-sweep energy -17.5182 vs -17.4115
    # against a converged -17.5414733.
    plans = sector_state_arrangements(sites, sector, 4 * m + 8, seed=seed)
    # distinct plans only: the sweep below takes them as orthonormal states
    unique, seen = [], set()
    for plan in [*first, *plans]:
        key = tuple(plan)
        if key not in seen:
            seen.add(key)
            unique.append(plan)
    rng = np.random.RandomState(9876 + int(seed))
    coefs = np.array([rng.randn() if real else complex(rng.randn(), rng.randn())
                      for _ in unique])
    if len(first):
        nf = sum(tuple(p) in {tuple(q) for q in first} for p in unique)
        coefs[:nf] = 3*np.sqrt((np.sum(np.abs(coefs[nf:])**2) + 1e-300)/nf)
    return superposition_mps(sites, sector, np.array(unique) - 1, coefs, m,
                             cutoff, real)


def superposition_mps(sites, sector, states, coefs, m, cutoff=0.0, real=False):
    """The normalized sum_k coefs[k] |states[k]> with at most m states per
    bond, graded in a sector (see sector_mps). states holds different product
    states, one per row, counted from 0."""
    arrays, labels, g = _compress_product_states(
        sites, sector, states, coefs, m, cutoff, real)
    # under backend.set_pad_bonds every bond is padded with zeros, as by svd()
    n, pad = sites.length(), bk.pad_bonds() or 0
    links = []
    for j, q in enumerate(labels):
        tags = "Link,l={}".format(j + 1)
        links.append(Index(max(pad, len(q)), tags=tags)
                     if len(q) < pad or not sector
                     else g._link(q, tags))
    tensors = []
    for i, A in enumerate(arrays):
        left = [links[i - 1]] if i > 0 else []
        right = [links[i]] if i < n - 1 else []
        shape = (left[0].dim if left else 1, A.shape[1],
                 right[0].dim if right else 1)
        A = np.pad(A, [(0, new - old) for old, new in zip(A.shape, shape)])
        inds = left + [sites.si(i + 1)] + right
        tensors.append(ITensor(tuple(inds),
                               A.reshape(tuple(ind.dim for ind in inds))))
    psi = MPS(tensors)
    psi.center = n
    return psi


def _compress_product_states(sites, sector, states, coefs, m, cutoff, real):
    """The normalized sum_k coefs[k] |states[k]> as site arrays (left link,
    site, right link), left-orthogonal up to the last one, with at most m
    states per bond (see sector_mps). states is a (plans, sites) array of
    different basis states of the sector, counted from 0. Returns (arrays,
    the charge labels of every link, the Grading they belong to)."""
    n = sites.length()
    g = Grading(sites, sector)
    # The different right parts of the plans beyond each bond, numbered from
    # the last site: parts[j] gives, for a part that starts at site j+1, the
    # state of that site and the number of the part right of it, and
    # charge[j] its charge.
    parts, charge = [None]*n, [None]*n + [np.zeros_like(g.target)]
    number = np.zeros(len(states), dtype=np.int64)
    for j in range(n - 1, -1, -1):
        d = sites.dim(j + 1)
        code, number = np.unique(number*d + states[:, j], return_inverse=True)
        number = number.reshape(-1)
        parts[j] = (code % d, code // d)
        charge[j] = g.reduced(g.site_q[j][code % d] + charge[j + 1][code // d])
    C = np.zeros((1, len(states)), dtype=coefs.dtype)
    C[0, number] = coefs
    arrays, labels, ql = [], [], np.zeros_like(g.target)
    with bk.host(), bk.real_arithmetic(real):
        for j in range(n):
            state, rest = parts[j]
            a, d, r = len(ql), sites.dim(j + 1), len(charge[j + 1])
            T = np.zeros((a, d, r), dtype=C.dtype)
            T[:, state, rest] = C
            if j == n - 1:
                arrays.append(T/np.linalg.norm(T))
                break
            rows = g.reduced(ql[:, None, :] + g.site_q[j][None, :, :]
                             ).reshape(a*d, -1)
            U, Vh, s, keep, _, rep = block_svd(
                T.reshape(a*d, r), g._key(rows),
                g._key(g.target - charge[j + 1]), cutoff=cutoff, maxdim=m,
                floor=_START_ZERO)
            arrays.append(U.reshape(a, d, keep))
            ql = rows[rep]
            labels.append(ql)
            C = s[:keep, None]*Vh
    return arrays, labels, g


# -- the charge penalty --------------------------------------------------

def charge_penalty_mpo(sites, sector, lam):
    """lambda * sum_k (Q_k - q_k)^2 as an MPO, where Q_k is the total charge
    operator of conserved quantity k and q_k its requested target. A quantity
    defined modulo n enters as lambda*(1-P_q), P_q the projector on its
    target (_modular_penalty_mpo).

    Exactly zero on the target sector, so it changes nothing about the
    answer there; positive everywhere else, so it costs any amplitude that
    leaks out of the sector (see this module's docstring for why dense
    storage needs that and ITensor v3 doesn't). Built directly as one
    bond-dimension-3 MPO per conserved quantity -- the standard
    (sum_i B_i)^2 automaton, with the constant folded into site 1's B --
    rather than by handing the O(N^2) two-site product terms to
    mpobuilder.py, which would build and compress N^2 one-term MPOs for an
    operator whose exact form is known in closed form.
    """
    from .mpsalgebra import sum_many
    names = tuple(k for k, _ in sector)
    parts = []
    for k, (name, target) in enumerate(sector):
        m = sites.moduli((name,))[0]
        parts.append(_modular_penalty_mpo(sites, name, m, target, lam) if m
                     else _single_charge_penalty_mpo(sites, names, k, target,
                                                     lam))
    if len(parts) == 1:
        return parts[0]
    return sum_many(parts, cutoff=0.0)


def _single_charge_penalty_mpo(sites, names, k, target, lam):
    n = sites.length()
    # B_i: the diagonal charge operator of quantity k at site i, with the
    # target subtracted at site 1 so that sum_i B_i = Q_k - q_k exactly.
    def B(i):
        d = sites.dim(i)
        diag = np.array([sites.state_charge(i, st, names)[k]
                          for st in range(1, d + 1)], dtype=complex)
        if i == 1:
            diag = diag - target
        return np.diag(diag)

    links = [Index(3, tags="Link,l={}".format(i + 1)) for i in range(n - 1)]
    tensors = []
    for i in range(1, n + 1):
        s = sites.si(i)
        d = s.dim
        eye = np.eye(d, dtype=complex)
        b = B(i)
        # W = [[Id, B, B^2], [0, Id, 2B], [0, 0, Id]] -- a path from the
        # left state 0 to the right state 2 places either one B^2 or two
        # Bs, which is exactly (sum_i B_i)^2 summed over all placements.
        W = np.zeros((3, d, d, 3), dtype=complex)
        W[0, :, :, 0] = eye
        W[0, :, :, 1] = b
        W[0, :, :, 2] = lam * (b @ b)
        W[1, :, :, 1] = eye
        W[1, :, :, 2] = 2.0 * lam * b
        W[2, :, :, 2] = eye
        if i == 1:
            arr, inds = W[0], (s, s.prime(1), links[0])
        elif i == n:
            arr, inds = W[:, :, :, 2], (links[n - 2], s, s.prime(1))
        else:
            arr, inds = W, (links[i - 2], s, s.prime(1), links[i - 1])
        tensors.append(ITensor(inds, arr))
    mpo = MPO(tensors)
    mpo.center = 1
    return mpo


def _modular_penalty_mpo(sites, name, m, target, lam):
    """lambda*(1 - P_q) as an MPO, P_q the projector on the charge q of a
    quantity Q defined modulo m,

        P_q = (1/m) sum_{j=0}^{m-1} exp(2 pi i j (Q-q)/m),

    so a state of any other charge costs lambda. A quadratic penalty
    (Q-q)^2 is not periodic: it would lift the states of charge q+m too. Each
    term of the sum is a product of one diagonal matrix per site (the parity
    string for m=2), which gives a bond of dimension m. For m=2 the MPO is
    real, so a real H stays real."""
    n = sites.length()
    w = np.exp(2j*np.pi*np.arange(m)/m)
    w = np.array([complex(round(x.real, 15), round(x.imag, 15)) for x in w])
    links = [Index(m, tags="Link,l={}".format(i + 1)) for i in range(n - 1)]
    tensors = []
    for i in range(1, n + 1):
        s = sites.si(i)
        q = np.array([sites.state_charge(i, st, (name,))[0]
                      for st in range(1, s.dim + 1)])
        W = np.zeros((m, s.dim, s.dim, m), dtype=complex)
        for j in range(m):
            W[j, :, :, j] = np.diag(w[(j*q) % m])
        if i == 1: # the coefficients, on the first site
            for j in range(m):
                W[j] *= -lam/m*w[(-j*target) % m]
            W[0, :, :, 0] += lam*np.eye(s.dim)
            W = np.sum(W, axis=0, keepdims=True)
        if i == n:
            W = np.sum(W, axis=3, keepdims=True)
        inds = ([links[i - 2]] if i > 1 else []) + [s, s.prime(1)] \
            + ([links[i - 1]] if i < n else [])
        tensors.append(ITensor(tuple(inds),
                               W.reshape(tuple(ind.dim for ind in inds))))
    mpo = MPO(tensors)
    mpo.center = 1
    return mpo


def terms_scale(terms, sites):
    """A charge-penalty strength of the same order as the Hamiltonian's own
    energy scale: the sum over its terms of |coefficient| times the norms of
    the site operators, no term counted below its coefficient and constants
    left out, which bounds its spectral range. The coefficients alone do so
    for spins 1/2 and fermions, not for bosons or large spins: N^2 is 25 at
    five bosons, and a sector leaked into the one an attraction favours. The
    penalty has to outweigh that range for
    the target sector's ground state to be the *global* minimum of
    H + penalty (a wrong sector one unit away costs lambda); much larger
    than that only inflates the effective Hamiltonian's spectral range and
    slows Lanczos down."""
    norms, tot = {}, 0.0
    for c, factors in terms:
        factors = [(name, site) for name, site in factors if name != "Id"]
        if not factors:
            continue
        size = 1.0
        for name, site in factors:
            st = sites.site_type(site)
            if (st, name) not in norms:
                norms[st, name] = float(np.linalg.norm(
                    np.asarray(st.matrix(name)), 2))
            size *= norms[st, name]
        tot += abs(complex(c)) * max(1.0, size)
    return max(1.0, float(tot))


# -- leaving the sector --------------------------------------------------

def promote_tensor(T, mapping):
    """One ITensor with its graded site indices replaced by their ungraded
    counterparts (`mapping`: index id -> replacement Index), prime levels
    preserved. The array is untouched: the two indices enumerate the same
    local basis states in the same order (both come from the same site
    type -- only the grading differs), so this is an exact relabeling."""
    inds = tuple(mapping[ind.id].setprime(ind.plev) if ind.id in mapping else ind
                  for ind in T.inds)
    return ITensor(inds, T.array)


def promote_chain(chain, sites_to):
    """An MPS/MPO rebased onto `sites_to`'s site indices -- the pyitensor
    counterpart of chain_session.h's to_dense_mps() (removeQNs +
    replaceSiteInds). Exact and free: with dense storage the two states
    have identical arrays, and only the index identities (and their charge
    labels) differ.

    Each tensor's own Site-tagged index is replaced by the target set's
    index for that position, rather than by looking the old one up in the
    site set it came from -- so this still works on a state handed back
    long after the sector that produced it was cleared, which is exactly
    what Many_Body_Chain.promote_mps() is for."""
    out = chain.copy()
    for i in range(1, out.length() + 1):
        T = out.A(i)
        ids = set(ind.id for ind in T.inds if ind.hastags("Site"))
        mapping = {j: sites_to.si(i) for j in ids}
        out.set_A(i, promote_tensor(T, mapping))
    return out


def chain_site_index(psi):
    """The Site-tagged index of an MPS/MPO's first tensor -- used to tell
    whether a wavefunction belongs to the site set a Chain currently
    has."""
    for ind in psi.A(1).inds:
        if ind.hastags("Site") and ind.plev == 0:
            return ind
    return None
