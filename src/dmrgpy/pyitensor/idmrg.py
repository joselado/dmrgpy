"""Infinite DMRG (iDMRG): the standard 2-site growing/infinite-size
algorithm (White, PRL 69, 2863 (1992)), with the Hamiltonian expressed as a
periodic n_uc-site-unit-cell MPO automaton so that a repeating unit cell
larger than one site can be treated.

== Gauge consistency: the prediction and the extraction ==

The growth loop is White's, but two ingredients from McCulloch's "Infinite
size DMRG, revisited" (arXiv:0804.2509) and its reference implementation
(github.com/ITensor/iDMRG, vendored here at
`mpscpp2/ITensor/itensor/mps/idmrg.h`) are what make its *state*, not just
its energy, usable. Both were missing from this module until they were
added together; the history is kept because the failure was silent.

1. **The wavefunction prediction** (`_wavefunction_prediction`). Each
   micro-step's Lanczos starts from the previous step's converged state
   translated into the new bond bases,
   `theta = lambda_k . B_k . lambda_{k-1}^{-1} . A_k . lambda_k`, which is
   `idmrg.h`'s `lastV = PseudoInvert(dag(D))` combined with its
   `swapUnitCells`. What stood here before was a raw flat NumPy vector
   reused whenever its `.size` matched -- a heuristic carrying no basis
   information. With the prediction in place `state_overlap` reaches
   1-1e-13 instead of plateauing around 0.5-0.65, and the wraparound bond
   dimension stops being inconsistent (`_dominant_right_fixed_point`'s
   RuntimeError went from firing in 10 of 20 gapped-TFIM configurations to
   none).
2. **A gauge-consistent extraction** (`_theta_cell`). The prediction alone
   does not fix the *output*: chaining one left-canonical factor per
   micro-step, as `U_list` does, still compares bond bases minted by
   different micro-steps. The converged unit cell is therefore taken from a
   single micro-step's own theta, whose two outer legs are the same bond by
   construction. This is what `onsite_expectation`/`two_point_correlator`
   and everything downstream of them tile (see `_correlator_cell`);
   `U_list` is retained only for `idmrg_window.py`, which pairs it with the
   matching `env_HL`/`env_HR` snapshot and so needs those exact factors.
   KNOWN FOLLOW-UP: because `idmrg_window.build_window` tiles `U_list`
   `n_window` times, it re-identifies those two ends and so still carries
   the residual gauge error the static path no longer does -- measured at
   ~6e-7 on `S(x,t=0)` versus `two_point_correlator`
   (tests/test_idmrg_window.py's own
   test_dynamical_correlator_td_matches_exact_static_correlator_at_t0
   documents this). Fixing it means growing environments that match the
   gauge-consistent cell rather than `U_list`, which is a change to the
   window construction, not to this module.

With both in place the energy is exact to ~1e-14 against free-fermion TFIM
and the `<H_uc> = n_uc*e0` identity -- which the extracted state has to
satisfy and previously missed by up to 1.2e-1 -- closes to 1e-11..1e-9.

This module is self-contained within the pyitensor engine: it reuses
tensor.py/svd.py/kernels.py directly and imports only `_lanczos_ground_state`
from dmrg.py (a generic, chain-position-agnostic Lanczos solver), but never
imports `multioperator.py` or anything from the top-level dmrgpy package --
exactly mirroring how chain.py itself only ever consumes an already-
`MultiOperator.to_terms()`-shaped term list, never a MultiOperator object.
`infinitechain.py` (the Many_Body_Chain-level API) is responsible for
validating/canonicalizing the user's Hamiltonian into the plain
`MultiOperator.op`-shaped term lists (`h_intra_op`, `h_inter_op` below,
0-based site indices, no Jordan-Wigner threading needed -- this module
threads Jordan-Wigner strings itself, term by term, exactly like
autompo.HTerm.resolve() does, see `_term_site_matrices`) that this module's
functions take directly.

== Why the periodic MPO tensor is built directly, not extracted ==

An earlier version of this module built a small (m=3 unit cells) finite
reference system via the existing AutoMPO/mpobuilder.to_mpo machinery, and
tried to extract one repeating MPO tensor per sublattice position from its
middle repeat, relabeling bond Indices so the same tensor could be reused
indefinitely. Two independent bugs were found this way, both confirmed by
direct numerical checks (not just suspected):

1. `to_mpo`'s SVD-based compression picks an independent, arbitrary U/V
   basis at *every* bond, even at cutoff=0. Two positions of the compressed
   MPO that represent the exact same repeating physical bond can therefore
   come out expressed in different, non-interchangeable bases despite
   having the same dimension -- reusing one Index object across them (the
   whole point of the extraction) silently produced a measurably
   non-Hermitian effective 2-site Hamiltonian (~16% relative asymmetry)
   instead of raising. Building the reference MPO as an *exact,
   uncompressed* sum of per-term MPOs instead (no SVD at all) fixed this
   specific symptom -- but:
2. Even with that fixed, the reported energy density still converged to 0
   instead of the correct value. The root cause: a tensor extracted from
   any *fixed, finite* reference system has a bond dimension tied to that
   reference's own (finite) term count, with no channel that has an
   unconditional identity self-loop -- i.e. no genuine "accumulator" that
   can keep summing contributions across an *unbounded* number of repeats.
   Reusing such a tensor forever caps how much Hamiltonian content a fixed
   bond dimension can hold, which is exactly why the reported energy
   stopped growing extensively and instead decayed toward 0.

The fix implemented below is to build each sublattice's periodic MPO tensor
*directly*, as a genuine finite-state automaton (see `_build_automaton`):
one "F" (accumulator) channel with an Id self-loop, plus one "pending"
channel per still-open multi-site term -- the same structure any standard
finite-range-Hamiltonian MPO textbook derivation uses (e.g. the familiar
bond-dimension-5 NN Heisenberg MPO), generalized here to the "at most two
adjacent unit cells" term range `infinitechain.py` validates. Because this
tensor is built directly rather than extracted from an independently
gauge-fixed system, its own left and right bond Indices are, by
construction, indexed by the identical, explicitly-enumerated channel list
-- no relabeling, no gauge ambiguity, and (unlike the finite reference) an
unconditional identity self-loop on the accumulator channel, so the growth
loop can sum an unbounded number of repeats at fixed bond dimension.

== The growing algorithm, concretely ==

1. Build the periodic per-sublattice automaton tensors W[0..n_uc-1] (see
   `_build_automaton`, channel space "S" + "F" (accumulator) + pending),
   plus two dedicated *boundary* tensors, both via `_project_channel`:
   project W[0]'s left leg onto "S" for the very first site ever absorbed
   into HL, and W[n_uc-1]'s right leg onto "F" for the very first site
   ever absorbed into HR.
2. Grow two environments HL/HR, cold-started at `HL=HR=None` (the same
   sentinel dmrg.py's own `_all_left_environments`/`_all_right_environments`
   use for an open chain's true boundary). Each *macro-iteration* performs
   `n_uc` *micro-steps* (one full unit cell added to each side); at
   micro-step `m` (0..n_uc-1) the two newly-inserted sites have sublattice
   `p_L=m` (extending HL) and `p_R=n_uc-1-m` (extending HR). This indexing
   keeps each side's *own* absorption order correctly continuous (HL always
   absorbs 0,1,...,n_uc-1 in order; HR's own internal order, after
   prepending, works out the same way -- verified by hand for n_uc=2), but
   the two *active* sites phys_L/phys_R of one micro-step are only
   genuinely adjacent to each other (a real requirement for the 2-site
   solve below to be physically meaningful) when n_uc<=2 -- for n_uc>=3 an
   intermediate micro-step's phys_L and phys_R are several sites apart with
   real, not-yet-inserted sites in between, and `_build_automaton`'s own
   per-sublattice pending-channel content (see its docstring) differs
   between the two, so there is no way to even wire them together
   correctly without a genuine redesign of this pairing scheme. `n_uc>=3`
   is therefore rejected explicitly (`infinitechain.py`'s constructor),
   rather than left to fail confusingly deep inside a Lanczos call.
3. Each micro-step's 2-site local ground state is found by the same
   matvec-and-Lanczos machinery dmrg.py's own two_site_heff/
   _local_ground_state use (`kernels.make_matvec` + `dmrg._lanczos_ground_state`,
   imported directly, not duplicated), SVD-split (`svd.svd`) into a new
   left-canonical tensor (absorbed into HL) and right-canonical tensor
   (absorbed into HR). `idmrg_ground_state` re-mints a fresh mpo-axis
   Index for HL's and HR's own environment tensor at the end of *every*
   micro-step (see its own inline comment) rather than reusing whatever
   Index `_build_automaton` happened to label that channel space with --
   required because `_build_automaton`'s `boundary_idx` pool has only
   `n_uc` distinct Index objects total, reused verbatim every time a given
   sublattice position comes up again (every macro-iteration past the
   first); left un-broken, HL's and HR's own mpo axes can end up being the
   *same* Index object (guaranteed for n_uc=1, where a single sublattice's
   left and right automaton legs are literally identical) once both
   environments are non-trivial and used together in the same
   `_local_two_site_solve` call, corrupting the effective Hamiltonian from
   the second macro-iteration onward -- confirmed by extracting the dense
   Heff at macro-iteration 2 of a uniform n_uc=1 chain and finding its full
   eigenvalue spectrum did not match exact 6-site ED at all (not a
   truncation effect: macro-iteration 1's spectrum matched ED to machine
   precision).
4. Convergence: once per macro-iteration, the finite-difference of the
   local ground-state eigenvalue between consecutive macro-iterations,
   divided by 2*n_uc (exactly the number of new physical sites per
   macro-iteration), is compared against `etol` -- the standard infinite-
   algorithm energy-density diagnostic. This is an *energy* criterion only:
   see `_local_two_site_solve`'s and `IDMRGResult.state_overlap`'s own
   docstrings for why energy-density convergence alone does not guarantee
   `U_list` itself has settled into a self-consistent, translationally-
   invariant unit cell (a real, previously-unfixed bug for gapless/
   SU(2)-symmetric models -- fixed by warm-starting each macro-iteration's
   local solve from the previous one's own local ground vector, see point
   3's own solve step and `state_overlap` for the diagnostic that confirms
   it).

== Static correlators ==

After convergence, the last macro-iteration's own per-micro-step
left-canonical tensors (one per sublattice position) are taken as the
converged unit cell's canonical MPS tensors, and one-/two-point static
expectation values are computed via the standard infinite-MPS
transfer-matrix formalism (dominant left/right fixed points of the
per-unit-cell transfer operator) -- see `onsite_expectation`/
`two_point_correlator`.
"""

import numpy as np

from . import backend as bk
from . import kernels
from .dmrg import _lanczos_ground_state
from .index import Index
from .sites import SiteX
from .sites.base import is_fermionic
from .svd import _truncate, eigh_truncate, svd
from .tensor import ITensor, contract_many, dag
from .tensor import noPrime as _t_noPrime
from .tensor import prime as _t_prime


def _unprimed_site_index(W):
    """The unprimed ("ket"-side) Site-tagged Index of an MPO tensor W --
    always its own physical leg, regardless of whether W is a bulk tensor
    or one of the two projected boundary tensors (see `_project_channel`),
    which is why this is read off W itself rather than looked up
    separately."""
    return next(ind for ind in W.inds if ind.hastags("Site") and ind.plev == 0)


def _fresh_physical_copy(W):
    """W with a freshly-minted (unprimed,primed) physical Index pair,
    every other (Link/mpo-bond) leg untouched -- needed whenever the exact
    same per-sublattice MPO tensor object is used for *both* active sites
    of one micro-step (p_L==p_R, which happens at exactly one micro-step
    per macro-iteration whenever n_uc is odd, including every micro-step
    of a uniform n_uc=1 chain). Without this, the "two different" physical
    legs of the local 2-site problem would collide onto the very same
    Index object (since they'd both be read off the identical W tensor),
    silently corrupting the local eigenproblem instead of raising -- caught
    directly via a ValueError from kernels.py's index-matching machinery
    on an n_uc=1 test case before this fix was added."""
    old = _unprimed_site_index(W)
    new = old.sim()
    new_inds = tuple(new.setprime(ind.plev) if ind.id == old.id else ind
                      for ind in W.inds)
    return ITensor(new_inds, W.array)


def _term_site_matrices(op_term, sites_uc, n_uc):
    """op_term: (coef, [(name,rel_site), ...]) in MultiOperator.op format,
    rel_site 0-based, on any number of distinct sites. Returns
    (rel_sites_sorted, coef, mats, ferm): rel_sites_sorted is the sorted
    list of distinct touched sites; mats[k] is the composed (dim,dim) matrix at
    rel_sites_sorted[k] (multiple operator factors at the same site are
    combined via matrix product, reversed and un-transposed relative to
    the term's own given order -- the same net composition
    autompo.HTerm.resolve() computes for its "stored", (in,out)-convention
    per-site matrix, worked out by tracing through its own std-convention
    `.T`/composition steps); ferm[k] is whether an odd number of fermionic
    factors occur at that site -- used by `_classify_terms` to decide
    whether the "still open" channel between two touched sites of a
    term must propagate a Jordan-Wigner "F" string or a plain identity
    (mirrors HTerm.resolve()'s own `is_site_fermionic`-triggered carry
    flag).

    A touched site whose own parity differs from the parity carried in from
    its left picks up an *extra* F factor of its own, exactly like
    HTerm.resolve()'s `need_F` (autompo.py) -- `combined_stored = F @ M_k @
    ... @ M_1`, the transpose of resolve()'s own std-convention
    `M_1^T ... M_k^T F^T`. This is NOT the same thing as the string carried
    on the *intervening* sites (that one is in `_classify_terms`' `mats_mid`);
    it lives on the endpoints themselves. An earlier version of this
    function omitted it, which was invisible for a Cdag-leading term
    (`Cdag @ F == Cdag` identically, since F only flips the sign of the
    occupied state Cdag annihilates) but flipped the *sign* of the first
    site's matrix for a C-leading one (`F @ C == -C`) -- so an ordinary
    Hermitian hopping written the usual way, `Cdag[i]*C[j] + C[i]*Cdag[j]`,
    silently got one of its two directions with the wrong sign, i.e. a
    non-Hermitian Hamiltonian with no error raised. Confirmed directly
    against HTerm.resolve() for both orderings; see
    tests/test_infinite_chain.py's
    test_term_site_matrices_matches_autompo_resolve."""
    coef = op_term[0]
    factors = [(name, site) for name, site in op_term[1:]]
    # Reordering the factors into site order is a *fermionic* reordering:
    # every pair of fermionic operators swapped past each other contributes
    # a sign. `autompo.HTerm.add()` applies exactly this while
    # insertion-sorting, which is why `HTerm.resolve()` (working on
    # already-sorted factors) never has to; this function sorts by site
    # itself, so it has to supply the sign itself too.
    #
    # Omitting it made `Cdag_1 C_0` and `C_0 Cdag_1` come out identical,
    # when they differ by exactly -1 -- checked against HTerm.add's own
    # coefficient. Not reachable through today's public API (the only
    # infinite chain class is Infinite_Spin_Chain, and spin operators are
    # not fermionic), but it is the same latent class as the endpoint-F
    # omission fixed alongside it, and the two halves are easy to fix apart
    # and leave broken together.
    for x in range(len(factors)):
        for y in range(x + 1, len(factors)):
            if (factors[x][1] > factors[y][1]
                    and is_fermionic(factors[x][0])
                    and is_fermionic(factors[y][0])):
                coef = -coef
    by_site = {}
    for name, site in factors:
        by_site.setdefault(site, []).append(name)
    rel_sites = sorted(by_site)
    mats, ferm = [], []
    carry = False  # fermion parity carried in from the touched sites to the left
    for site in rel_sites:
        names = by_site[site]
        st = sites_uc.site_type((site % n_uc) + 1)
        combined = st.matrix(names[-1])
        for nm in reversed(names[:-1]):
            combined = combined @ st.matrix(nm)
        is_site_fermionic = sum(1 for nm in names if is_fermionic(nm)) % 2 == 1
        if carry != is_site_fermionic:
            combined = st.matrix("F") @ combined
        carry = carry != is_site_fermionic
        mats.append(combined)
        ferm.append(is_site_fermionic)
    if carry:
        # Odd total fermion parity: the Jordan-Wigner string opened by this
        # term is never closed, so it would have to run to infinity in both
        # tiling directions -- unrepresentable by this module's finite
        # per-term pending channels (`_build_periodic_mpo` terminates every
        # string at the term's own last touched site). Such a term is not
        # parity-conserving and so cannot appear in a physical Hamiltonian
        # anyway; reject it explicitly rather than silently building an MPO
        # with a truncated string.
        raise ValueError(
            "idmrg: term {} has odd total fermion parity -- its Jordan-Wigner "
            "string cannot be closed within the unit cell".format(op_term))
    return rel_sites, complex(coef), mats, ferm


def _classify_terms(h_intra_op, h_inter_op, sites_uc, n_uc):
    """h_intra_op/h_inter_op -> (onsite, bonds): onsite is a list of
    (rel_site, coef, mat) 1-site terms; bonds is a list of dicts
    {rel_a, mat_a, rel_b, mat_b, mats_mid, coef} for each term on two or
    more sites, rel_a and rel_b being its first and last one (rel_a always
    < n_uc -- guaranteed by infinitechain.py's canonicalization, which
    shifts any "pure R" term, touching only site indices >= n_uc, back down
    into h_intra). mats_mid[k] is the matrix on site rel_a+1+k: the term's
    own operator there, else the Jordan-Wigner "F" while the string of the
    fermionic factors on the left is open, else the identity."""
    onsite, bonds = [], []
    for op_term in list(h_intra_op) + list(h_inter_op):
        rel_sites, coef, mats, ferm = _term_site_matrices(op_term, sites_uc, n_uc)
        if len(rel_sites) == 1:
            onsite.append((rel_sites[0], coef, mats[0]))
            continue
        a, b = rel_sites[0], rel_sites[-1]
        if a >= n_uc:
            raise ValueError(
                "idmrg: internal error -- inter-cell term does not "
                "touch the central cell ({})".format(op_term))
        # A purely imaginary factor gives its phase to the coefficient
        # (Sy Sy = -(-i Sy)(-i Sy)), so a real H has real W entries.
        for k, m in enumerate(mats):
            if np.any(m) and not np.any(np.real(m)):
                mats[k], coef = -1j * m, 1j * coef
        touched, open_string, mats_mid = dict(zip(rel_sites, mats)), ferm[0], []
        for site in range(a + 1, b):
            if site in touched:
                mats_mid.append(touched[site])
                open_string = open_string != ferm[rel_sites.index(site)]
            else:
                st = sites_uc.site_type((site % n_uc) + 1)
                mats_mid.append(st.matrix("F") if open_string else
                                np.eye(sites_uc.dim((site % n_uc) + 1),
                                       dtype=complex))
        bonds.append(dict(rel_a=a, mat_a=mats[0], rel_b=b, mat_b=mats[-1],
                          mats_mid=mats_mid, coef=coef))
    return onsite, bonds


def _active_channels_at(bonds, n_uc, p):
    """[(bond_index, r), ...] -- every multi-site term with a "pending"
    instance active just before absorbing sublattice p (i.e. this is the
    channel list valid *entering* sublattice p's own tensor, having
    already absorbed everything up to but not including it), where r
    counts down the number of *more* sites needed (including the one
    about to be absorbed) until that specific instance completes: r=reach
    means "just absorbed its own rel_a, about to absorb rel_a+1" (the
    first position where it's actually pending -- rel_a's own site itself
    is *not* pending yet when entering it, only starting in its output);
    r=1 means "completes upon absorbing this very site". A term instance
    with window [rel_a, rel_b] is pending entering absolute position P
    (P mod n_uc = p) iff rel_a < P <= rel_b (mod the unit-cell tiling),
    with r = rel_b - P + 1 -- solving for which p a given r corresponds
    to gives p = (rel_b - r + 1) % n_uc, the formula used below (an
    earlier version omitted the "+1", silently checking a mismatched
    sublattice for every n_uc > 1 -- invisible for n_uc=1, where
    (p+1)%1 == p makes the two formulas coincide, but fatal for n_uc=2:
    it produced a completely decoupled, exactly-zero effective
    Hamiltonian instead of raising). A bond can appear more than once
    here (distinct r values) if its reach exceeds n_uc, meaning two
    different unit cells' copies of the same term have genuinely
    overlapping pending windows."""
    out = []
    for bi, b in enumerate(bonds):
        reach = b["rel_b"] - b["rel_a"]
        for r in range(1, reach + 1):
            if (b["rel_b"] - r + 1) % n_uc == p:
                out.append((bi, r))
    return out


def _onsite_matrix(onsite_by_p, p, d):
    """Σ coef*mat over every onsite term attributed to sublattice p, or
    None if there is none (kept separate from np.zeros so callers can
    tell "no onsite term here" from "an onsite term that happens to be
    the zero matrix", and so the "F->F" self-loop's mandatory Id doesn't
    need a redundant +0).

    `onsite_by_p[p]` holds (coef, mat) pairs -- `rel_site` (`_classify_terms`'
    own 3rd list entry) is already consumed as this dict's own key by
    `_build_periodic_mpo`, not carried into each stored tuple. A previous
    version of this loop unpacked 3 values here (`for _rel, coef, m in ...`)
    -- a leftover from `_classify_terms`' own (rel_site, coef, mat) shape
    that was never updated to match -- which raised `ValueError: not enough
    values to unpack` for *any* Hamiltonian containing an onsite term (bond-
    only Hamiltonians never populate onsite_by_p, so every existing test
    happened to avoid this path); confirmed directly and fixed here."""
    mat = None
    for coef, m in onsite_by_p.get(p, []):
        mat = coef * m if mat is None else mat + coef * m
    return mat


def _build_automaton(h_intra_op, h_inter_op, site_types, n_uc):
    """sites_uc = SiteX(site_types), then _build_periodic_mpo(...) against
    it -- split out so apply_mpo's own callers can build a *different*
    (bounded, non-Hamiltonian) automaton sharing an *existing* IDMRGResult's
    own sites_uc (required for the physical Indices to match by identity,
    see _build_periodic_mpo's own docstring), rather than always minting a
    fresh SiteX the way a Hamiltonian build always wants to."""
    sites_uc = SiteX(list(site_types))
    return sites_uc, _build_periodic_mpo(h_intra_op, h_inter_op, sites_uc, n_uc)


def _build_periodic_mpo(h_intra_op, h_inter_op, sites_uc, n_uc):
    """Build the periodic per-sublattice MPO tensors W_bulk[0..n_uc-1]
    directly, as a genuine finite-state automaton -- see this module's
    docstring for why this, not an extraction from any fixed finite
    reference system, is required.

    Two *distinct* trivial channels, both persistent (part of every
    W_bulk[p]'s own reused channel space, not a one-off boundary
    construct), plus one "pending" channel per still-open multi-site term:

    - "S" (index 0): self-loops via Id, and is the *only* channel a new
      multi-site term may start from. Nothing ever transitions into S from
      anywhere else, so it always carries pure, unweighted Id content --
      never contaminated by whatever has already been accumulated. Also
      the *only* channel a site's own onsite term may start from, via a
      direct S->F transition (see the "S,F" case below) -- an onsite term
      is, in automaton terms, a "bond" that starts and completes on the
      very same site.
    - "F" (index 1, the accumulator): self-loops via plain Id (nothing
      added -- see below for why), and receives completed pending
      channels *and* direct onsite completions from S. Deliberately
      *cannot* start a new term itself.

    A site's own onsite term must live on the direct "S,F" transition, NOT
    added onto "F,F"'s own self-loop (an earlier, wrong version of this
    function did exactly that -- `mat = Id; if onsite_mat is not None: mat
    += onsite_mat` on the F,F entry). Two independent things go wrong with
    putting it there instead of on S,F:

    1. No branch below ever actually sets the "S,F" entry (every existing
       branch requires `rch`/`lch` to be a pending-channel tuple, never
       bare "S" or "F"), so with F,F holding the onsite content, W stays
       *block-diagonal* between {S} and {F,pending...} for any Hamiltonian
       with no bond terms at all (confirmed directly: S,F and F,S both
       stay exactly 0 in that case) -- and a matrix power/product of a
       block-diagonal matrix stays block-diagonal forever, so <S|W^N|F>
       (exactly what the growing algorithm's boundary projections extract,
       see `_project_channel`) is identically 0 for every N, silently
       dropping every onsite term entirely. Confirmed directly: a bare
       field Hamiltonian (`-B*SzC[0]`, n_uc=1, no bond term) converged to
       energy density 0 and <Sz>~0 regardless of B, instead of the exact
       B/2 (fully polarized, since a field-only Hamiltonian is exactly
       solvable).
    2. Once at least one bond term *does* eventually activate F (a
       completed pending channel), every *further* site absorbed while F
       is already hot picks up "Id+onsite_mat" again on top of whatever HL
       already represents -- but HL's own recursive `_extend_HL` already
       carries the *entire* accumulated-so-far MPO-chain product as a live
       tensor leg (not a collapsed scalar), so this re-adds that site's
       onsite content into an already-summed F channel instead of summing
       it in exactly once via its own site's S->F transition -- an
       exponential (multiplicative-in-effect) blow-up, not a linear
       (additive) one. Confirmed directly: an n_uc=2 XXZ chain with a
       small field (`-0.1*(SzC[0]+SzC[1])` added to an otherwise-normal
       bond Hamiltonian) reported energy densities of -1.3e7, then -1.4e23
       at B=0.3, -3.6e37 at B=0.5, -1.3e69 at B=1.0 -- diverging, not
       converging, with `.converged` staying False throughout -- instead
       of a finite, B-dependent shift of the B=0 energy density. The fix
       (S,F direct transition carrying onsite_mat, plain Id with no
       addition on F,F) is exactly the standard textbook automaton-MPO
       construction for summing an onsite term into a running total (the
       same upper-triangular-in-channel-index structure any finite-range
       Hamiltonian MPO derivation uses, e.g. the familiar bond-dimension-5
       NN Heisenberg-plus-field MPO's own field entry) -- verified by hand
       for the matrix-product identity this construction relies on
       (an upper-triangular [[Id,h],[0,Id]]-per-site chain product's own
       top-right entry sums exactly sum_i h_i, by induction on chain
       length) and confirmed numerically: the same field test above now
       reproduces the field=0 energy density plus the expected
       field-induced shift, converging cleanly for every B tried.

    Two earlier, both wrong, designs were tried and are worth recording
    here since the failure modes were not obvious in advance:

    1. A single merged S/F channel (this module's very first version):
       the "nothing has ever happened, anywhere" path then trivially
       reaches the same index used to terminate the chain, contributing a
       spurious, wavefunction-coupled identity-operator term -- confirmed
       directly as a uniform +1 shift of the exact 2-site spectrum for a
       simple test case.
    2. Separate S and F, but S consumed entirely by a one-off boundary
       tensor (not part of W_bulk's own reused structure), *and* F itself
       allowed to also start new pending channels (mirroring S's own
       "start" edge, reasoning that F should be able to start a *second*
       independent bond once a first one has already completed). This is
       wrong for a different reason: starting a new term from F multiplies
       the new term by *whatever F already holds* (a product), not an
       independent, additive contribution -- the correct way to add a new,
       independent term to a running sum is for it to start from something
       carrying pure Id weight, i.e. S specifically, not F. Confirmed
       directly: this version could not represent a growth step's *newest*
       bond at all whenever F was still zero (e.g. every micro-step of the
       very first macro-iteration, where nothing has completed yet), and
       once S was instead made persistent (to fix that), letting *both* S
       and F start new terms let every later bond be double-counted
       through two structurally distinct paths that never resolve against
       each other, since the growth loop has no final right boundary to
       exclude the "still S" branch -- reported energy diverged to
       -infinity across iterations instead of converging.

    The fix implemented below: S persists (self-loop, can start new
    terms), F persists (self-loop with onsite pickup, receives
    completions) -- but *only* S may start a new pending channel.

    `sites_uc` (an already-built SiteX -- see `_build_automaton`, the
    Hamiltonian-facing wrapper that mints a fresh one; apply_mpo's own
    bounded-operator callers instead pass an *existing* IDMRGResult's own
    sites_uc, required so the physical Indices below match, by identity,
    the converged U_list's own physical legs -- see idmrg.py's
    apply_mpo/grow_by_mpo docstrings) is where physical-leg Indices and
    per-site dimensions are looked up from, and h_intra_op/h_inter_op are
    resolved against its own named-operator matrices.

    Returns W_bulk: W_bulk[p] (rank 4: left-bond, right-bond, phys, phys')
    is sublattice p's tensor, with W_bulk[p]'s right bond and
    W_bulk[(p+1)%n_uc]'s left bond always the *same* canonical Index
    object -- valid by construction here (both are indexed by the
    identical, explicitly-enumerated channel list; there is no independent
    gauge choice anywhere in this construction to make them inconsistent,
    unlike extracting from an SVD-compressed reference)."""
    onsite, bonds = _classify_terms(h_intra_op, h_inter_op, sites_uc, n_uc)
    return _automaton_tensors(onsite, bonds, sites_uc, n_uc)


def _automaton_tensors(onsite, bonds, sites_uc, n_uc):
    """The tensors of `_build_periodic_mpo` from the matrices of the terms,
    `onsite` and `bonds` as `_classify_terms` gives them."""
    onsite_by_p = {}
    for rel, coef, mat in onsite:
        onsite_by_p.setdefault(rel, []).append((coef, mat))

    # chans[p][0] = "S", chans[p][1] = "F", chans[p][k>1] = a
    # (bond_index, r) pending-channel tuple -- the full channel list valid
    # just before absorbing sublattice p, shared as *both* W_bulk[p]'s own
    # left bond and W_bulk[(p-1)%n_uc]'s own right bond.
    S, F = "S", "F"
    chans = [[S, F] + _active_channels_at(bonds, n_uc, p) for p in range(n_uc)]
    boundary_idx = [Index(len(chans[p]), tags="Link") for p in range(n_uc)]
    dims = [sites_uc.dim(p + 1) for p in range(n_uc)]

    W_bulk = []
    for p in range(n_uc):
        left, right = chans[p], chans[(p + 1) % n_uc]
        left_idx, right_idx = boundary_idx[p], boundary_idx[(p + 1) % n_uc]
        d = dims[p]
        s = sites_uc.si(p + 1)
        onsite_mat = _onsite_matrix(onsite_by_p, p, d)

        arr = np.zeros((len(left), len(right), d, d), dtype=complex)
        for li, lch in enumerate(left):
            for ri, rch in enumerate(right):
                mat = None
                if lch == S and rch == S:
                    mat = np.eye(d, dtype=complex)
                elif lch == F and rch == F:
                    mat = np.eye(d, dtype=complex)
                elif lch == S and rch == F:
                    # this site's own onsite term: starts and completes in
                    # one step, direct from S into the accumulator (see
                    # this function's own docstring for why this, not
                    # adding onsite_mat onto the F,F self-loop, is correct).
                    if onsite_mat is not None:
                        mat = onsite_mat
                elif lch == S and rch not in (S, F):
                    # a new pending channel starts here -- from S only
                    # (never from F, see this function's own docstring)
                    # -- iff this is exactly its own rel_a.
                    bi, r = rch
                    b = bonds[bi]
                    if r == b["rel_b"] - b["rel_a"] and b["rel_a"] == p:
                        mat = b["coef"] * b["mat_a"]
                elif rch == F and lch not in (S, F):
                    # a pending channel completes into the accumulator.
                    bi, r = lch
                    if r == 1:
                        mat = bonds[bi]["mat_b"]
                elif lch not in (S, F) and rch not in (S, F):
                    # a pending channel absorbs one more site, rel_b-r_l+1:
                    # the term's own factor there, or Id or "F" in between
                    # (`_classify_terms`' mats_mid).
                    bi_l, r_l = lch
                    bi_r, r_r = rch
                    if bi_l == bi_r and r_r == r_l - 1:
                        b = bonds[bi_l]
                        mat = b["mats_mid"][b["rel_b"] - r_l - b["rel_a"]]
                if mat is not None:
                    arr[li, ri] = mat
        T = ITensor((left_idx, s, s.prime(1), right_idx),
                     np.transpose(arr, (0, 2, 3, 1)))
        W_bulk.append(T)
    return W_bulk


def _project_channel(T, side, idx):
    """T with its 'side' ('left' or 'right') bond leg contracted against
    the unit vector e_idx -- gives the true open-chain boundary tensor
    (rank 3) needed to cold-start the growth loop's very first micro-step:
    idx=0 ("S") for the left boundary (the chain has nothing accumulated
    yet), idx=1 ("F") for the right boundary (the chain reports only its
    genuinely-accumulated total, excluding the -- structurally impossible
    to reach from S alone, see `_build_automaton`'s docstring -- "S was
    still never resolved" case), exactly mirroring how a genuine finite
    chain's own leftmost/rightmost MPO tensor has no dangling boundary leg
    at all.

    Implemented via direct positional array indexing (np.take), not a
    generic Index-identity-matched ITensor contraction (`T * e`): for
    n_uc=1 (and more generally whenever a bulk tensor's left and right
    bond legs happen to be the very same canonical Index object, which
    `_build_automaton` deliberately arranges whenever a channel type
    recurs with period n_uc -- see its docstring), `T`'s left and right
    legs are indistinguishable *by identity* to the generic `mul_plan`
    matcher, which greedily matches whichever occurrence it scans first
    (always the left leg, since it's T.inds[0]) regardless of which side
    was actually requested -- confirmed directly: projecting side="right"
    for n_uc=1 silently sliced the *left* axis instead, giving a tensor
    representing "start a new term here" on both boundaries at once
    instead of one "start" and one "end", which produced an identically
    zero effective Hamiltonian for the very first growth step. Selecting
    the axis by its *position* in T.inds (side="left" -> axis 0,
    side="right" -> axis -1) rather than by Index identity sidesteps this
    ambiguity entirely."""
    axis = 0 if side == "left" else -1
    new_inds = T.inds[1:] if side == "left" else T.inds[:-1]
    # The backend's own take, not np.take: on a device array NumPy forwards
    # the call to jnp.take with NumPy's default mode="raise", which JAX
    # does not implement, so iDMRG failed before its first growth step on
    # any device. idx is always in range here, so the modes agree.
    new_array = bk.xp().take(T.array, idx, axis=axis)
    return ITensor(new_inds, new_array)


def _relabel_pos(T, pos, new_ind):
    """T with the Index at axis position `pos` replaced by `new_ind`,
    every other axis (including the array data) untouched. Selected by
    *position*, not by matching the old Index's identity (the same
    reasoning as `_project_channel`'s own docstring): whenever the axis
    being replaced shares its Index object with another axis of the same
    tensor -- always true of W_bulk[p]'s own left/right legs for n_uc=1,
    and possible for other small n_uc -- an identity-based relabel would
    silently rewrite *both* occurrences instead of just the one at `pos`.
    Used by `idmrg_ground_state` to give HL's and HR's own mpo axes an
    identity independent of `_build_automaton`'s small, reused
    boundary_idx pool -- see its own comment for why that reuse is
    otherwise unsafe."""
    inds = list(T.inds)
    inds[pos] = new_ind
    return ITensor(tuple(inds), T.array)


def _extend_HL(HL, HL_bra, W_p, U, left_ket_old, right_ket_new):
    """Absorb the newly-solved left-canonical site tensor U into HL, using
    MPO tensor W_p for the sublattice just absorbed. `left_ket_old` is U's
    own link toward the *existing* HL (None only for the very first-ever
    absorption); `right_ket_new` is U's own freshly-minted link away from
    HL (always present -- this becomes the new HL's own ket-side leg).
    Mirrors dmrg.py's `_extend_left`/`_relabel_bra_local`, but expressed
    directly in terms of already-known link Indices (this module has no
    `_Chain` container to search via `_link_at`, since the growing
    environment isn't attached to any fixed-length chain object) -- same
    contract_many()-routed, bra/ket-link-relabeled construction either way.
    Returns (new_HL, new_HL_bra) where new_HL_bra is right_ket_new's own
    bra-side counterpart, to be threaded into the *next* call."""
    right_bra_new = right_ket_new.sim()
    new_inds = []
    for ind in U.inds:
        if left_ket_old is not None and ind == left_ket_old:
            new_inds.append(HL_bra)
        elif ind == right_ket_new:
            new_inds.append(right_bra_new)
        else:
            new_inds.append(ind)
    bra_piece = dag(_t_prime(ITensor(tuple(new_inds), U.array), "Site"))
    pieces = [p for p in (HL, bra_piece, W_p, U) if p is not None]
    new_HL = contract_many(pieces)
    return new_HL, right_bra_new


def _extend_HR(HR, HR_bra, W_p, V, right_ket_old, left_ket_new):
    """Mirror of `_extend_HL`: V (the newly-solved right-canonical site
    tensor) is absorbed into HR by prepending it on HR's left. Returns
    (new_HR, new_HR_bra)."""
    left_bra_new = left_ket_new.sim()
    new_inds = []
    for ind in V.inds:
        if right_ket_old is not None and ind == right_ket_old:
            new_inds.append(HR_bra)
        elif ind == left_ket_new:
            new_inds.append(left_bra_new)
        else:
            new_inds.append(ind)
    bra_piece = dag(_t_prime(ITensor(tuple(new_inds), V.array), "Site"))
    pieces = [p for p in (HR, bra_piece, W_p, V) if p is not None]
    new_HR = contract_many(pieces)
    return new_HR, left_bra_new


def _svd_singular_values(S):
    """The singular values of `svd()`'s own middle factor, as a real 1-D
    array. `S` is the (bond_u, bond_v) diagonal ITensor svd() returns."""
    return np.diag(S.array).real.astype(float)


def _u_array_lpr(U, has_left):
    """`svd()`'s U factor as (chi_left, d, chi_right). U's own Index order is
    `left_inds + (bond,)` = `[HL_ket,] phys_L, bond`, so this is a reshape
    that only has to insert a length-1 left axis when the growth loop had no
    left environment yet (the very first micro-steps)."""
    return U.array if has_left else U.array.reshape((1,) + U.array.shape)


def _v_array_lpr(V, has_right):
    """`svd()`'s V factor as (chi_left, d, chi_right). V's own Index order is
    `(bond,) + right_inds` = `bond, phys_R[, HR_ket]`, so the length-1 axis
    goes on the right here, mirroring `_u_array_lpr`."""
    return V.array if has_right else V.array.reshape(V.array.shape + (1,))


# Relative floor below which a previous step's singular value is treated as
# zero (its inverse set to 0) when building the wavefunction prediction --
# the direct analogue of ITensor's own iDMRG `InverseCut` argument
# (`detail::PseudoInvert`, default 1e-8, applied to the pseudo-inverted
# center matrix in mpscpp2/ITensor/itensor/mps/idmrg.h). Taken relative to
# the largest singular value rather than absolute, since svd() here returns
# raw (un-normalized) singular values.
_PREDICTION_INVERSE_CUT = 1e-8


def _wavefunction_prediction(s_last, V_last, s_prev, U_last, shape):
    """McCulloch's iDMRG wavefunction prediction: the trial two-site tensor
    for the *next* micro-step, built from the previous micro-step's own SVD
    factors, in that step's own bond bases.

    This is the ingredient that makes the growing algorithm's successive
    iterations gauge-compatible, and the thing this module used to be
    missing entirely (see the module docstring's own history). The formula
    is the two-site wavefunction written in Vidal's Gamma/lambda form,

        theta = lambda_k . B_k^{s_L} . lambda_{k-1}^{-1} . A_k^{s_R} . lambda_k

    with `A_k = U`, `B_k = V` and `lambda_k = S` from micro-step k's own SVD.
    Substituting the canonical forms `A = lambda.Gamma`, `B = Gamma.lambda`
    collapses it to `lambda.Gamma^{s_L}.lambda.Gamma^{s_R}.lambda`, which is
    exactly the exact two-site center tensor of a uniform iMPS -- i.e. this
    is not a heuristic warm start, it is the *correct* translation of the
    converged state into the new step's enlarged bases. `lambda_{k-1}^{-1}`
    is what undoes the previous bond's weighting so the two halves are
    stitched together in a common gauge; the pseudo-inverse floor
    `_PREDICTION_INVERSE_CUT` keeps a numerically-zero Schmidt value from
    blowing up.

    Note the *swap*: the previous step's right-canonical V supplies the new
    LEFT physical slot and its left-canonical U the new RIGHT one. That is
    the direct analogue of the reference implementation's own
    `swapUnitCells` (idmrg.h), and it is what makes the sublattice labels
    line up: at micro-step t the slots need sublattices (p_L, p_R), and step
    t-1's V/U carry exactly (p_R^{t-1}, p_L^{t-1}) -- which equals
    (p_L^t, p_R^t) for n_uc=1 (everything is sublattice 0) and for n_uc=2
    (consecutive micro-steps alternate (0,1) and (1,0)). It would NOT line
    up for n_uc>=3, one more reason that case is rejected outright.

    Since `S` is diagonal, both `lambda_k` factors reduce to scaling the two
    bond axes, and `lambda_{k-1}^{-1}` to scaling the contracted index.
    Returns a flat array positionally aligned with `order_in`
    (HL_ket, phys_L, phys_R, HR_ket), or None if the previous step's shapes
    don't line up with the current local problem (which happens while the
    bond dimension is still growing, and at the very first micro-steps)."""
    if V_last.shape[2] != s_prev.size or U_last.shape[0] != s_prev.size:
        return None
    if V_last.shape[0] != s_last.size or U_last.shape[2] != s_last.size:
        return None
    predicted = (s_last.size, V_last.shape[1], U_last.shape[1], s_last.size)
    if predicted != tuple(shape):
        return None
    floor = _PREDICTION_INVERSE_CUT * (s_prev.max() if s_prev.size else 0.0)
    s_inv = np.where(s_prev > floor, 1.0 / np.where(s_prev > floor, s_prev, 1.0), 0.0)
    theta = np.einsum('i,isb,b,brj,j->isrj',
                      s_last, V_last, s_inv, U_last, s_last, optimize=True)
    norm = np.linalg.norm(theta)
    if not np.isfinite(norm) or norm == 0.0:
        return None
    return (theta / norm).ravel()


def _theta_cell(sites_uc, n_uc, U, S_vals, V, lam_outer):
    """The gauge-consistent two-site unit cell, extracted from ONE
    micro-step's own solved theta.

    This is what `U_list` cannot be. `U_list` chains one left-canonical
    factor per micro-step, so its two ends live in bond bases minted by
    *different* micro-steps (`U_list[0]`'s left bond is the previous
    macro-iteration's, `U_list[n_uc-1]`'s right bond is this one's). Tiling
    it therefore silently identifies two bases that agree in dimension but
    differ by a unitary -- and tiling `A` when the truth is `A` sandwiched
    between two different bases inserts that unitary at *every* bond,
    which is a genuinely different physical state. McCulloch's prediction
    (`_wavefunction_prediction`) makes the growth loop converge, but it
    cannot repair an extraction that compares two bases in the first place.

    A single theta has no such problem: both of its outer legs are the same
    bond (the environment bond it was solved against), so splitting it
    yields a cell whose left and right ends are, by construction, in one
    basis. Writing theta in Vidal form,

        theta = lambda_o . Gamma_L . lambda_c . Gamma_R . lambda_o

    its SVD gives `U = lambda_o.Gamma_L` and `S.V = lambda_c.Gamma_R.lambda_o`,
    so the two left-canonical (`lambda.Gamma`) site tensors are

        A_1 = U                    A_2 = S . V . lambda_o^{-1}

    with `lambda_o` (`lam_outer`) the Schmidt values on theta's own outer
    bond -- i.e. the *previous* micro-step's center matrix, the same one
    `_wavefunction_prediction` inverts. `A_2`'s right bond is then back in
    `A_1`'s left basis, so the cell tiles exactly.

    The cell is always 2 sites: for n_uc=1 that is two repeats of the
    one-site cell, for n_uc=2 exactly one unit cell (theta's own two sites
    are sublattices p_L=0 and p_R=1 at micro-step 0). Either way cell
    position k carries sublattice k % n_uc, which is what
    `_correlator_cell` hands to the correlator machinery.

    Measured against the tiled `U_list` on gapped TFIM across 16
    (n_uc, maxm, maxiter) combinations: `<H_uc> - n_uc*e0` came out at
    1e-11..2e-10 for this cell versus 1e-5..5e-2 for `U_list`, with the
    energy itself correct to 1e-14 throughout -- i.e. this closes the whole
    residual, and it closes it uniformly rather than on average."""
    floor = _PREDICTION_INVERSE_CUT * (lam_outer.max() if lam_outer.size else 0.0)
    lam_inv = np.where(lam_outer > floor,
                        1.0 / np.where(lam_outer > floor, lam_outer, 1.0), 0.0)
    a1 = _u_array_lpr(U, len(U.inds) == 3)
    sv = _v_array_lpr(V, len(V.inds) == 3) * S_vals[:, None, None]
    if sv.shape[2] != lam_inv.size or sv.shape[2] != a1.shape[0]:
        return None
    a2 = sv * lam_inv[None, None, :]
    link = [Index(a1.shape[0], tags="Link"), Index(a1.shape[2], tags="Link")]
    cell = []
    for k, arr in enumerate((a1, a2)):
        s = sites_uc.si((k % n_uc) + 1)
        cell.append(ITensor((link[k], s, link[(k + 1) % 2]), arr))
    return cell


def _cell_guess(s):
    """The fixed points (left, right) of a left-canonical cell with the
    Schmidt values `s` on its outer bond."""
    return np.eye(len(s), dtype=complex), np.diag(np.asarray(s)**2 + 0j)


def _canonical_theta_cell(raw_cell, lam_outer):
    """`_theta_cell`'s output re-gauged into left-canonical form and
    normalized -- what the transfer-matrix machinery needs, and what
    `IDMRGResult.cell_list` holds. `idmrg_window.py` wants the *raw* cell
    instead (`IDMRGResult.cell_raw`), because only there are the two outer
    bonds still literally in the `env_HL_ket`/`env_HR_ket` bases its
    environment caps are expressed in; re-gauging is exactly what breaks
    that correspondence. `lam_outer` are the Schmidt values of the outer
    bond. Returns the cell and those of its own."""
    cell = list(raw_cell)
    # Re-gauge into exact left-canonical form. `A_1` is already an exact
    # isometry (it is svd()'s own U), but `A_2 = S.V.lambda_o^{-1}` is only
    # approximately one: it inherits however far the growth loop's own outer
    # environment bond still is from being a true Schmidt basis of the
    # converged state, plus whatever the pseudo-inverse floor discards
    # (measured at ~5e-3 in practice). Left un-fixed that shows up as a
    # transfer eigenvalue of 1.00001 rather than 1 -- harmless for
    # expectation values, which `_expectation` normalizes anyway, but it
    # makes `eta`/`imps_overlap` report a norm that is visibly not 1. This
    # is exactly the raw-periodic-list-to-canonical-form job
    # `_canonicalize_periodic` already does for apply_mpo/imps_sum, so reuse
    # it rather than hand-rolling a second gauge fix.
    try:
        cell, eta, s = _canonicalize_cell(cell, 2, cutoff=0.0, maxdim=None,
                                          guess=_cell_guess(lam_outer))
    except RuntimeError:
        # A degenerate transfer spectrum (see
        # `_check_dominant_eigenvalue_nondegenerate`) leaves the cell
        # un-regauged rather than failing the whole ground-state run --
        # expectation values still come out right via `_expectation`, only
        # the norm diagnostic is then slightly off.
        return cell, lam_outer
    # ...and normalize to a per-cell transfer eigenvalue of exactly 1.
    # Re-gauging alone does not get there: `_canonicalize_periodic` accepts
    # left-canonicality to atol=1e-4 and does not rescale, so the residual
    # `A_2` error above survives as eta = 1.00001 -- which every `eta`-based
    # norm diagnostic downstream (apply_mpo's own return value,
    # imps_overlap's raw self-overlap, imps_sum) then reports as a state
    # whose norm is visibly not 1. Scaling each of the n_cell tensors by
    # eta^(-1/(2*n_cell)) makes the transfer eigenvalue exactly 1 (each
    # tensor enters its own transfer factor twice, once per bra/ket side).
    # This is a pure normalization: it cannot change an expectation value,
    # since `_expectation` divides by the same fixed-point contraction.
    scale = float(np.real(eta)) ** (-1.0 / (2 * len(cell))) if abs(eta) > 0 else 1.0
    return [ITensor(T.inds, T.array * scale) for T in cell], s


def _subtract_energy_baseline(env, mpo_idx, dst_chan, src_chan, shift):
    """`env[dst_chan] -= shift * env[src_chan]` along `env`'s own mpo axis --
    this module's equivalent of the reference implementation's
    `HL += -energy*IL` (mpscpp2/ITensor/itensor/mps/idmrg.h).

    No separate identity environment has to be accumulated for it. The
    automaton's channel space already carries one: `chans[p]` is
    `[S, F] + pending`, and a growing environment's S/F components *are* the
    identity and energy accumulations respectively. For the left environment,
    entering on S means nothing has been started, so `HL[S]` is the plain
    norm and `HL[F]` the energy accumulated so far -- hence
    `HL[F] -= e*HL[S]`. The right environment's roles are mirrored (entering
    on S means the right block still has to account for everything, entering
    on F means it is already done), hence `HR[S] -= e*HR[F]`.

    Subtracting a per-site baseline keeps the superblock eigenvalue bounded
    instead of growing like `2*n_uc*k*e0`. That matters because
    `_lanczos_ground_state` stops on a *relative* criterion, so the absolute
    error in the eigenvalue -- and so in the finite-difference energy density
    -- otherwise grows linearly with the iteration count: measured at
    |E| = 603 after 400 macro-iterations, with the density jittering over
    ~9e-11 long after it had physically converged, against a default
    `etol` of 1e-10."""
    axis = next(k for k, ind in enumerate(env.inds) if ind == mpo_idx)
    arr = env.array.copy()
    dst = [slice(None)] * arr.ndim
    src = [slice(None)] * arr.ndim
    dst[axis], src[axis] = dst_chan, src_chan
    # backend.setblock rather than `-=`: JAX arrays are immutable, so an
    # in-place update raised on a device (NumPy: identical, in place).
    arr = bk.setblock(arr, tuple(dst), arr[tuple(dst)] - shift * arr[tuple(src)])
    return ITensor(env.inds, arr)


def _replace_ind(T, old, new):
    """T with Index `old` swapped for `new` (same dimension) -- the data is
    untouched, only the label. pyitensor has no `replaceInds`, and the
    growing environments genuinely need one: HL's bra leg is minted with
    its own identity rather than as prime() of its ket leg (see
    `idmrg_ground_state`), so unpriming alone never reconciles the two."""
    return ITensor(tuple(new if ind == old else ind for ind in T.inds), T.array)


def _noise_perturbed_split(theta, left_inds, right_inds, cutoff, maxdim,
                            noise, HL, HL_bra, HL_ket, W_pL,
                            HR, HR_bra, HR_ket, W_pR):
    """White's density-matrix perturbation applied to this micro-step's own
    two-site wavefunction: the drop-in replacement for `svd(theta, ...)`
    whenever `noise > 0`.

    WHY THIS EXISTS. Every particle-number-conserving Hamiltonian has the
    vacuum (and the filled state) as an EXACT eigenstate, and an exact
    eigenstate is an absorbing fixed point of this growth loop: the local
    solve warm-started there returns it immediately (Lanczos hits happy
    breakdown on an exact eigenvector), its Schmidt rank is 1, so every
    subsequent SVD has a single nonzero singular value and nothing can grow
    the bond dimension back. The loop then "converges" -- the energy-density
    finite difference between consecutive macro-iterations is identically 0,
    so `etol` trips at the first opportunity -- and reports a product state
    with `converged=True`, in a fraction of a second. Confirmed on a
    dimerized spinless-fermion chain at a uniform mu = +1.25 (`t1=1.0`,
    `t2=0.4`), where the exact band integral gives `e/site = -0.01648450` at
    `n/site = 0.166092` and BOTH backends instead returned exactly zero, 6
    runs out of 6, in 0.0 s. Reported from a Kondo-chain calculation as a
    silently wrong ground state at large |mu|; see
    docs/known_issue_idmrg_product_state_collapse.md.

    THE MECHANISM OF THE CURE. Note the trap survives more Lanczos
    iterations, a tighter `etol`, and more macro-iterations, because the
    state is an exact eigenvector rather than an unconverged one -- nothing
    that refines the *solve* can help. What breaks it has to enlarge the
    BASIS. White's noise term does exactly that, and crucially it does so
    even at an exact eigenvector: it is built from the individual MPO
    channel components `W^a|theta>`, not from `H|theta>`. `H|theta>` is
    parallel to `|theta>` here and would open no new direction at all, but
    the separate channels are not -- a channel that creates a particle takes
    the vacuum to a one-particle state, a genuinely new basis direction. The
    density matrix then has weight outside the old support, the bond
    dimension grows, and the next micro-step is no longer sitting on an
    exact eigenvector.

    CONSTRUCTION. Mirrors ITensor's own `LocalOp::deltaRho`
    (mpscpp3/ITensor/itensor/mps/localop.h), including its Hermitization and
    trace normalization, but for BOTH directions rather than the one a
    finite sweep needs: this loop extends `HL` and `HR` in the same
    micro-step, so `U` and `V` come from two independently perturbed density
    matrices,

        rho_L = tr_R|theta><theta| + noise * (HL.theta.W_pL)(...)^dag
        rho_R = tr_L|theta><theta| + noise * (HR.theta.W_pR)(...)^dag

    with the MPO's own crossing index left OPEN in each noise term, so
    contracting it is precisely White's sum over channels. `U` and `V` are
    therefore no longer an SVD pair of `theta` -- but nothing here needs
    them to be: `_extend_HL`/`_extend_HR` each transform through one factor
    alone (see `_local_two_site_solve`'s own comment on why S is discarded),
    and the two bonds have always been independent.

    Returns `(U, S, V, purity)` -- the first three with the same shapes
    `svd()` returns, `S` carrying
    sqrt of the retained (trace-normalized) eigenvalues of `rho_L` -- these
    are the exact Schmidt values in the `noise -> 0` limit, and are
    deliberately NONZERO on the newly opened directions so that a later
    wavefunction prediction cannot re-pin the state to the old subspace."""
    ldim = int(np.prod([ind.dim for ind in left_inds], dtype=int))
    rdim = int(np.prod([ind.dim for ind in right_inds], dtype=int))
    mat = theta.transpose_to(list(left_inds) + list(right_inds)).reshape(ldim, rdim)

    def _perturbation(env, env_bra, env_ket, W, group_inds, gdim):
        """The trace-normalized noise density matrix for one side, or None
        if that side has no environment yet (the very first micro-steps)."""
        if W is None:
            return None
        t = theta
        if env is not None:
            t = t * env
            t = _replace_ind(t, env_bra, env_ket)
        t = _t_noPrime(t * W)
        gset = set(group_inds)
        rest = [ind for ind in t.inds if ind not in gset]
        arr = t.transpose_to(list(group_inds) + rest).reshape(gdim, -1)
        drho = arr @ arr.conj().T
        drho = (drho + drho.conj().T) / 2.0        # Hermitize, as deltaRho does
        tr = float(np.real(np.trace(drho)))
        return drho / tr if tr > 1e-16 else None

    def _side(group_inds, gdim, base, env, env_bra, env_ket, W, conj=False):
        rho = base / max(float(np.real(np.trace(base))), 1e-300)
        drho = _perturbation(env, env_bra, env_ket, W, group_inds, gdim)
        if drho is not None:
            rho = rho + noise * (drho.conj() if conj else drho)
        return eigh_truncate(rho, cutoff, maxdim)

    rho_free = mat @ mat.conj().T
    rho_free = rho_free / max(float(np.real(np.trace(rho_free))), 1e-300)
    # Purity of the NOISE-FREE reduced state: 1 exactly for a product state,
    # strictly less for any entangled one. This, not the enriched basis, is
    # what the schedule keys on -- see `idmrg_ground_state`.
    purity = float(np.real(np.trace(rho_free @ rho_free)))
    Uk, keep_l = _side(left_inds, ldim, mat @ mat.conj().T,
                        HL, HL_bra, HL_ket, W_pL)
    # mat^dag mat is the conjugate of tr_L|theta><theta| in the (ket, bra)
    # order _perturbation uses, so its noise term is conjugated too.
    Vk, keep_r = _side(right_inds, rdim, mat.conj().T @ mat,
                        HR, HR_bra, HR_ket, W_pR, conj=True)

    bond_u = Index(keep_l, tags="Link")
    bond_v = Index(keep_r, tags="Link")
    U = ITensor(tuple(left_inds) + (bond_u,),
                 Uk.reshape(tuple(ind.dim for ind in left_inds) + (keep_l,)))
    V = ITensor((bond_v,) + tuple(right_inds),
                 Vk.conj().T.reshape((keep_r,) + tuple(ind.dim for ind in right_inds)))
    # The spectrum reported alongside: sqrt of rho_L's own retained
    # eigenvalues (see this function's docstring). Recomputed rather than
    # returned by eigh_truncate so the two stay independent.
    rho_l = mat @ mat.conj().T
    rho_l = rho_l / max(float(np.real(np.trace(rho_l))), 1e-300)
    svals = np.sqrt(np.clip(np.real(np.diag(Uk.conj().T @ rho_l @ Uk)), 0.0, None))
    n_s = min(keep_l, keep_r)
    S = ITensor((bond_u, bond_v), np.diag(svals[:n_s].astype(complex))
                if keep_l == keep_r else
                np.pad(np.diag(svals[:n_s].astype(complex)),
                       ((0, keep_l - n_s), (0, keep_r - n_s))))
    return U, S, V, purity


def _local_two_site_solve(HL, HL_bra, HL_ket, W_pL, phys_L,
                           W_pR, phys_R, HR, HR_bra, HR_ket,
                           cutoff, maxdim, niter, x0_warm=None, noise=0.0):
    """One micro-step's local ground-state solve: the effective 2-site
    Hamiltonian sandwiched by (HL, W_pL, W_pR, HR), diagonalized via the
    same matvec+Lanczos machinery as dmrg.py's own two_site_heff/
    _local_ground_state (see this module's docstring). Unlike finite DMRG's
    ket-tensor warm start (`two_site_heff`'s own `x0`), there is no
    persistent ket object here to read a warm start off directly -- every
    micro-step inserts brand-new *physical sites*, so there is no "this
    exact tensor, one sweep ago" to reuse. But the *shape* of the local
    eigenproblem at a given unit-cell position is identical macro-iteration
    to macro-iteration once bond dimension saturates at `maxdim`, so the
    caller (`idmrg_ground_state`) instead threads through the previous
    macro-iteration's own flattened ground vector at this same position as
    `x0_warm`, reused here as the Lanczos start whenever its size matches
    the current local dimension (falling back to a fresh random vector
    otherwise, e.g. before bond dimension has saturated). This is not
    cosmetic: an earlier, always-fresh-random version of this function let
    Lanczos land on an arbitrary member of a (near-)degenerate local ground
    manifold every macro-iteration (routine for gapless/SU(2)-symmetric
    models) -- the reported *energy* still converged fine (a degenerate
    manifold shares one eigenvalue) but `U_list` kept jumping between
    different members of that manifold instead of settling into one
    self-consistent, translationally-invariant state, corrupting every
    downstream static correlator (confirmed directly: the <H_uc>
    self-consistency identity, which any genuinely converged unit cell must
    satisfy exactly, was off by 0.4-0.6 -- not shrinking with `maxiter`, and
    not fixed by best-of-6 independent random-seed reruns, ruling out
    ordinary seed noise as the explanation). Warm-starting instead biases
    each macro-iteration's solve toward continuity with the previous one,
    letting the sequence of local ground states converge to a fixed member
    of the manifold.

    That near-degeneracy story is real, but the plain same-position reuse it
    describes is no longer what `x0_warm` normally carries: the caller now
    passes McCulloch's wavefunction prediction (`_wavefunction_prediction`)
    -- the previous micro-step's converged state expressed in *this* step's
    bases -- and falls back to the same-position vector only for the early
    micro-steps where the prediction's shapes don't line up yet. The
    prediction subsumes the continuity argument above and is additionally a
    genuine basis change rather than a positional reuse. It does not, on its
    own, fix the extracted state; that took `_theta_cell` as well, since a
    correct trajectory can still be read out in an inconsistent gauge.

    Returns (energy, U, S, V, evec0) -- the SVD split of
    the local ground state (truncated to (cutoff, maxdim)) plus the raw,
    un-truncated flattened ground vector for the *next* macro-iteration's
    own warm start."""
    order_in = ([HL_ket] if HL_ket is not None else []) + [phys_L, phys_R] + \
               ([HR_ket] if HR_ket is not None else [])
    shape = tuple(ind.dim for ind in order_in)
    s_L_out, s_R_out = phys_L.prime(1), phys_R.prime(1)
    order_out = ([HL_bra] if HL_bra is not None else []) + [s_L_out, s_R_out] + \
                ([HR_bra] if HR_bra is not None else [])
    pieces = [p for p in (HL, W_pL, W_pR, HR) if p is not None]
    matvec = kernels.make_matvec(pieces, order_in, shape, order_out)

    dim = int(np.prod(shape))
    if dim <= 3:
        # too small a space for Lanczos to be meaningful; diagonalize directly
        # (mirrors dmrg.py's own _local_ground_state small-dim fallback).
        basis = np.eye(dim, dtype=complex)
        Hmat = np.column_stack([matvec(basis[:, k]) for k in range(dim)])
        w, v = np.linalg.eigh((Hmat + Hmat.conj().T) / 2)
        eval0, evec0 = w[0], v[:, 0]
    else:
        # x0_warm is a flat array positionally aligned with `order_in`
        # (see idmrg_ground_state's own comment) -- its size, not the
        # identity of the Index objects behind `shape`, is what matters
        # here (the same positional-reuse convention this module's
        # _project_channel/_relabel_pos already rely on for other reasons).
        if x0_warm is not None and x0_warm.size == dim:
            norm = np.linalg.norm(x0_warm)
            v0 = x0_warm / norm if norm > 0 else None
        else:
            v0 = None
        if v0 is None:
            rng = np.random.default_rng()
            v0 = rng.standard_normal(dim) + 1j * rng.standard_normal(dim)
        elif noise > 0.0:
            # Perturbing the START VECTOR is the other half of the noise,
            # and on this failure mode it is the half that actually does the
            # work. Enlarging the basis (the density-matrix term in
            # _noise_perturbed_split) is necessary but NOT sufficient: a
            # product state like the vacuum is an exact eigenstate of the
            # full Hamiltonian, so it stays an exact eigenvector of the
            # local effective Hamiltonian in ANY basis, however enriched --
            # and Lanczos started exactly on an eigenvector hits happy
            # breakdown on its first step and hands the same vector back.
            # Measured directly: with only the density-matrix term, chi does
            # grow away from 1, and the state still never moves (energy
            # identically 0 for all 30 macro-iterations on the trapped
            # model). A small random admixture breaks the pinning, and the
            # solve is then free to find the lower state the enriched basis
            # has just made reachable. Scaled by sqrt(noise) so the
            # perturbation's WEIGHT is O(noise), matching the density-matrix
            # term's own convention.
            rng = np.random.default_rng()
            kick = rng.standard_normal(dim) + 1j * rng.standard_normal(dim)
            kick /= np.linalg.norm(kick)
            v0 = v0 + np.sqrt(noise) * kick
            v0 /= np.linalg.norm(v0)
        # Same niter floor as dmrg.py's _local_ground_state -- flagged there
        # as load-bearing (dropping it caused real, measured convergence
        # regressions); still applied here even with a warm start, since a
        # warm start only biases *which* near-degenerate solution Lanczos
        # converges to, not how many iterations that convergence itself
        # needs.
        eval0, evec0 = _lanczos_ground_state(matvec, v0, niter=max(niter, 200))

    theta = ITensor(tuple(order_in), evec0.reshape(shape))
    left_inds = ([HL_ket] if HL_ket is not None else []) + [phys_L]
    if noise > 0.0:
        # White's density-matrix perturbation instead of a plain SVD -- the
        # only thing that can enlarge the basis when theta is an exact
        # eigenvector of the local effective Hamiltonian. See
        # _noise_perturbed_split's own docstring for the failure it exists
        # to break (a product state the growth loop cannot leave) and why
        # refining the *solve* cannot break it. noise == 0.0 keeps the
        # original svd() path untouched, bit for bit.
        right_inds = [ind for ind in order_in if ind not in set(left_inds)]
        U, S, V, purity = _noise_perturbed_split(
            theta, left_inds, right_inds, cutoff, maxdim, noise,
            HL, HL_bra, HL_ket, W_pL, HR, HR_bra, HR_ket, W_pR)
    else:
        U, S, V, spec = svd(theta, left_inds, cutoff=cutoff, maxdim=maxdim)
        # Same purity the noisy branch reports, read off the Schmidt weights
        # the SVD already produced (`Spectrum.eigs()`, normalized against the
        # pre-truncation total): 1 exactly for a product state.
        w = np.asarray(spec.eigs(), dtype=float)
        tot = float(w.sum())
        purity = float((w ** 2).sum() / tot ** 2) if tot > 0 else 1.0
    # U and V are used *without* S: HL/HR are block operators built by a
    # similarity transform through U (or V) alone -- <dag(U)|W_p|U>, in
    # _extend_HL/_extend_HR -- exactly mirroring White's original
    # infinite-algorithm block update (and dmrg.py's own _extend_left/
    # _extend_right, which likewise only ever see one SVD factor per
    # extension, via ket.A(i) after _apply_local_update has already
    # absorbed S into the *other* site). A version of this function that
    # instead absorbed sqrt(S) into both U and V (reasoning that this
    # growth loop extends HL and HR simultaneously, so neither should
    # asymmetrically "own" S) was tried and is wrong: multiplying a new
    # bond's own starting weight by whatever a neighboring environment's
    # bond matrix already contains, instead of the environment being a
    # clean similarity-transformed operator, corrupted every step past
    # the very first one -- confirmed directly, it broke the variational
    # monotonicity property (macro-iteration energies must only ever
    # decrease as more sites are absorbed) by the *second* macro-iteration
    # of a simple test case, and using plain U/V (this function's current
    # form) restores both exact agreement with independent ED at small
    # sizes and strict monotonicity at every iteration checked.
    return float(eval0.real), U, S, V, evec0, purity


class IDMRGResult:
    """Converged iDMRG state: the reference SiteX (for named-operator matrix
    lookups) and the last macro-iteration's own per-sublattice
    left-canonical site tensors (U_list[p], p=0..n_uc-1).

    `cell_list` is the state to use: the gauge-consistent 2-site unit cell
    (`_theta_cell`), which is what `_correlator_cell` hands to every static
    observable. `U_list` is the raw per-micro-step chain and is NOT a valid
    periodic MPS on its own -- its two ends live in bond bases minted by
    different micro-steps, so tiling it inserts a spurious unitary at every
    unit-cell boundary. It is kept because `idmrg_window.py` needs exactly
    those factors, paired with the `env_HL`/`env_HR` snapshot below whose
    bonds match them; nothing else should tile it.

    That distinction is not academic. Before `cell_list` existed, tiling
    `U_list` gave (energy correct to 1e-12 or to truncation error in every
    case): `<H_uc> - n_uc*e0` up to 1.2e-1 on a *gapped, non-degenerate*
    TFIM, where that identity is exact for any translationally invariant
    state; `<Sz(0)Sz(1)> = +0.028` against an exact `-0.101` on the XX chain
    -- the wrong sign -- with `<Sz>` at -0.13 against an exact 0; and error
    that was not monotone in maxm/maxiter (4.3e-5 at maxiter=60 vs 1.2e-1 at
    maxiter=240), the signature of an unfixed gauge rather than an
    unconverged one. With `cell_list` the same identity lands at
    1e-11..1e-9 and `<Sz>` at 1e-13.

    `state_overlap` is a diagnostic, not used by `.converged` (which
    remains a pure energy-density criterion, unchanged): the smallest
    (worst) per-sublattice normalized overlap
    `abs(<evec0_prev|evec0_new>)` between the final macro-iteration's own
    warm-started local ground vector (see `_local_two_site_solve`) and the
    one it was warm-started from, across all n_uc unit-cell positions.
    Close to 1 means the local ground states have actually stopped
    changing (a genuinely self-consistent, translationally-invariant unit
    cell -- the condition static correlators need), not just that the
    energy density has. `None` if unavailable (e.g. `niter_done` too
    small for every position to have been warm-started at least once).

    `local_superblock` is the raw ingredients of the very last micro-step's
    2-site local eigenproblem actually solved (HL/HR environments, the two
    MPO tensors, the two physical Indices, and the converged local ground
    vector+energy) -- kept around so `local_excitation_gap` can re-diagonalize
    that *same* effective Hamiltonian for its second-lowest eigenpair without
    having to rerun the growing algorithm. Not meant to be used directly by
    callers outside this module.

    `W_bulk`/`window_boundary` expose the converged *environment Hamiltonian*
    blocks -- the growth loop's own HL/HR as they stood entering the last
    executed macro-iteration (see idmrg_ground_state's own
    `env_window_boundary` comment for why exactly this snapshot, not the
    final post-loop HL/HR, is the one consistent with U_list's own edge
    bonds), plus the per-sublattice automaton MPO tensors themselves.
    Together these are literally the paper's "Hamiltonian terms outside the
    window, projected onto the reduced D-dimensional Hilbert space of the
    left/right block" (arXiv:1804.09163, Sec. V.1) -- an ordinary iDMRG
    growth environment already *is* that projection, nothing new needs to
    be solved for it. `window_boundary` is the 8-tuple
    `(HL, HL_bra, HL_ket, HL_mpo, HR, HR_bra, HR_ket, HR_mpo)`; `None`
    entries throughout mean no macro-iteration ever completed (e.g.
    maxiter's minimum of 2 was barely met). Consumed by
    `idmrg_window.py`'s heterogeneous-window builder, not meant to be used
    directly by ordinary callers."""

    def __init__(self, sites_uc, n_uc, U_list, e0, converged, niter_done,
                 state_overlap=None, local_superblock=None,
                 W_bulk=None, window_boundary=None, cell_list=None,
                 cell_raw=None):
        self.sites_uc = sites_uc
        self.n_uc = n_uc
        self.U_list = U_list
        self.e0 = e0
        self.converged = converged
        self.niter_done = niter_done
        self.state_overlap = state_overlap
        self.local_superblock = local_superblock
        self.W_bulk = W_bulk
        self.cell_list = cell_list
        self.cell_raw = cell_raw
        (self.env_HL, self.env_HL_bra, self.env_HL_ket, self.env_HL_mpo,
         self.env_HR, self.env_HR_bra, self.env_HR_ket, self.env_HR_mpo) = (
            window_boundary if window_boundary is not None else (None,) * 8)


# White noise: how strong, and for how many macro-iterations. See
# `_noise_perturbed_split`'s docstring for the failure this exists to break
# and why nothing that refines the local *solve* can break it instead.
#
# The schedule matters as much as the noise. Noise must be OFF well before
# the run ends, for two independent reasons: the returned unit cell and its
# Schmidt values are re-seeded every macro-iteration, so a clean tail is
# what keeps `<H_uc> = n_uc*e0` and the vev/correlator gauge exact; and a
# perturbed state must never be what `etol` declares converged. Hence the
# convergence test is suppressed entirely while noise is active -- which
# also removes the "converged=True in 0 s" pathology by construction, since
# no run can now finish in fewer than `_NOISE_ITERS + 2` macro-iterations.
#
# 1e-4 is the usual DMRG starting magnitude and is far above anything the
# `cutoff` would discard, while being small enough that the perturbed
# energies stay in the right basin; 8 iterations is enough for the bond
# dimension to escape 1 and start growing on its own (measured: chi reaches
# the maxdim cap within 3-4 iterations of noise on the trapped model), and
# short enough to be a small fraction of a normal run's `maxiter`.
_NOISE_DEFAULT = 1e-4
_NOISE_ITERS = 40
_NOISE_TAIL = 6


def idmrg_ground_state(site_types, h_intra_op, h_inter_op, n_uc, maxm=30,
                        cutoff=1e-12, maxiter=200, etol=1e-10, niter=30,
                        verbose=False, noise=_NOISE_DEFAULT,
                        noise_iters=_NOISE_ITERS):
    """Run the growing/infinite-size DMRG algorithm to convergence (or
    `maxiter` macro-iterations) for a unit cell of `n_uc` sites (type codes
    `site_types`) and Hamiltonian given by `h_intra_op`/`h_inter_op` (plain
    MultiOperator.op-format term lists, 0-based site indices -- h_intra_op
    touching only sites 0..n_uc-1, h_inter_op touching at least one site
    n_uc..2*n_uc-1 -- see infinitechain.py's `_canonicalize_hamiltonian`
    for how a user-facing L/C/R-suffixed Hamiltonian is turned into this
    shape). Returns an IDMRGResult; `.e0` is the converged ground-state
    energy *per site* (not a total -- see this module's docstring)."""
    if n_uc > 2:
        # infinitechain.py's constructor already rejects n_uc>2 before
        # this function is ever reached through the public API -- this is
        # defense in depth for a direct caller of this module (bypassing
        # the wrapper): without it, n_uc=3 fails several micro-steps in
        # with an opaque "ValueError: axes don't match array" three stack
        # frames deep inside kernels.py's matvec, confirmed directly --
        # exactly the confusing-failure-mode this check exists to avoid.
        # See this module's own docstring / infinitechain.py's
        # __init__ for why n_uc>2 isn't supported yet.
        raise NotImplementedError(
            "idmrg_ground_state: n_uc>2 (got {}) is not supported yet -- "
            "see this module's docstring".format(n_uc))
    if maxiter < 2:
        # The energy *density* is a finite difference between two
        # consecutive macro-iterations' local ground-state eigenvalues
        # (see the loop below), so it is structurally undefined before a
        # second macro-iteration has run -- confirmed directly: maxiter=0
        # left IDMRGResult.e0=None with niter_done=1 (misreporting that an
        # iteration ran), and maxiter=1 likewise returned e0=None with no
        # error, only surfacing later as a confusing AttributeError deep
        # inside a subsequent vev()/correlator() call.
        raise ValueError(
            "idmrg_ground_state: maxiter must be >= 2 (energy density is "
            "a finite difference between two macro-iterations), got {}".format(maxiter))
    sites_uc, W_bulk = _build_automaton(h_intra_op, h_inter_op, site_types, n_uc)
    W_start0 = _project_channel(W_bulk[0], "left", 0)          # 0 = "S"
    W_endlast = _project_channel(W_bulk[n_uc - 1], "right", 1)  # 1 = "F"

    HL = HR = None
    HL_bra = HL_ket = None
    HR_bra = HR_ket = None
    # The Index currently serving as HL's/HR's own mpo axis -- tracked
    # explicitly rather than re-read off W_bulk[p] each time it's reused
    # (see the comment further below on why that reuse needs de-colliding).
    HL_mpo = HR_mpo = None
    energy = None
    prev_energy = None
    # Per-site energy baseline subtracted from both growing environments (see
    # `_subtract_energy_baseline`); latched once, below, from the first
    # density estimate available.
    eshift = 0.0
    prev_density = None
    # The last density computed, which is what the result reports. The
    # latch of the baseline drops prev_density, and a run that ends within
    # one iteration of the latch would have nothing to return otherwise.
    report_density = None
    U_list = [None] * n_uc
    converged = False
    macro_iter = 0
    # prev_local[mstep]: the flattened local ground vector produced at this
    # unit-cell position by the *previous* macro-iteration, threaded back in
    # as the next macro-iteration's own Lanczos warm start -- see
    # _local_two_site_solve's own docstring for why. state_overlap tracks
    # how much the warm-started solve actually changed relative to what it
    # started from, refreshed every macro-iteration so the value returned
    # at the end always reflects the last macro-iteration actually run.
    prev_local = [None] * n_uc
    # The previous micro-step's own SVD factors, the raw material for
    # McCulloch's wavefunction prediction (see `_wavefunction_prediction`).
    # Unlike `prev_local` (indexed per unit-cell position, one macro-iteration
    # back) these are strictly the *immediately preceding* micro-step's --
    # that is the step whose bond bases the current local problem actually
    # lives in, so nothing here is indexed by `mstep`.
    last_U = last_V = last_S = prev_S = None
    # (U, S, V, lambda_outer) of the last executed macro-iteration's own
    # first micro-step -- turned into the gauge-consistent 2-site unit cell
    # (`_theta_cell`) once, after the loop.
    cell_seed = None
    state_overlap = None
    # The very last micro-step's own local-solve ingredients (HL/HR
    # environments, MPO tensors, physical Indices, converged local ground
    # vector+energy) -- overwritten every micro-step, so it always holds the
    # *final* one actually run once the loop below exits (whether by
    # convergence or by exhausting maxiter). Kept so local_excitation_gap can
    # re-diagonalize this exact effective Hamiltonian for a second eigenpair
    # without rerunning the growing algorithm -- see IDMRGResult's own
    # docstring.
    last_superblock = None
    # Snapshot of (HL, HL_bra, HL_ket, HL_mpo, HR, HR_bra, HR_ket, HR_mpo) as
    # they stand *before* each macro-iteration's own mstep loop mutates them
    # -- overwritten every macro-iteration, so whatever it holds once the
    # loop exits (break on convergence, or maxiter exhaustion) is exactly
    # the environment entering the *last executed* macro-iteration. This is
    # deliberately not "the very latest HL/HR" (those are one mstep-loop
    # *ahead* -- they already absorbed the final macro-iteration's own
    # sites) -- it is instead consistent, by construction, with the
    # *returned* U_list's own edge bonds: U_list[0]'s own left bond is
    # exactly this snapshot's HL_ket (svd()'s left_inds always starts with
    # HL_ket, see _local_two_site_solve), and U_list[n_uc-1]'s own right
    # bond is exactly this snapshot's HR_ket, for the same reason on the
    # right. Used to cap a finite window with infinite boundary conditions
    # for real-time dynamical correlators (arXiv:1804.09163) -- see
    # IDMRGResult's own docstring.
    env_window_boundary = (None,) * 8

    # The last two macro-iterations are always clean, and a run converges
    # only on the second clean one in a row. The unit cell sits between the
    # bonds of the iteration before it, and the two factors of a noisy split
    # are cut independently, so those bonds can differ in dimension and there
    # is then no cell (`_theta_cell`).
    noise_left, noise_spent, noise_now = 0, 0, 0.0
    for macro_iter in range(maxiter):
        noise_before = noise_now
        noise_now = (noise if (noise_left > 0 and noise_spent < noise_iters
                               and macro_iter < maxiter - 2)
                     else 0.0)
        if noise_now > 0.0:
            noise_spent += 1
        env_window_boundary = (HL, HL_bra, HL_ket, HL_mpo, HR, HR_bra, HR_ket, HR_mpo)
        product_this_iter = True
        overlaps_this_iter = []
        for mstep in range(n_uc):
            p_L = mstep
            p_R = n_uc - 1 - mstep
            first_step = (macro_iter == 0 and mstep == 0)
            if first_step:
                W_pL, W_pR = W_start0, W_endlast
            else:
                # W_bulk[p] is the *same* tensor object every time
                # sublattice p comes up again (every macro-iteration past
                # the first), still carrying _build_automaton's own
                # boundary_idx identity on its left/right legs -- but
                # HL's/HR's *own* mpo axis was already re-minted fresh at
                # the end of the previous step (see below), so it must be
                # forced onto W_bulk[p]'s matching leg here by position,
                # not assumed to already agree. (Using the raw, un-forced
                # W_bulk[p] here instead measurably breaks the algorithm:
                # for n_uc=1, _build_automaton's single channel list makes
                # W_bulk[0]'s own left and right legs literally the same
                # Index object, which -- left un-broken -- makes HL's and
                # HR's own mpo axes collide onto that same object too,
                # corrupting every _local_two_site_solve from the second
                # macro-iteration on: confirmed directly by extracting the
                # dense effective Hamiltonian at macro-iteration 2 of a
                # uniform n_uc=1 Heisenberg chain and comparing its full
                # eigenvalue spectrum against exact 6-site ED -- completely
                # different spectra (not just truncation error), while
                # macro-iteration 1's spectrum matched ED to machine
                # precision, isolating the corruption to exactly this
                # reuse. The same collision risk exists for other small
                # n_uc, not just n_uc=1, since _build_automaton's
                # boundary_idx pool has only n_uc distinct objects total.)
                W_pL = _relabel_pos(W_bulk[p_L], 0, HL_mpo)
                W_pR = _relabel_pos(W_bulk[p_R], -1, HR_mpo)
            if p_L == p_R:
                W_pR = _fresh_physical_copy(W_pR)
            phys_L = _unprimed_site_index(W_pL)
            phys_R = _unprimed_site_index(W_pR)

            # McCulloch's wavefunction prediction: the previous micro-step's
            # converged state, translated into *this* step's enlarged bond
            # bases (see `_wavefunction_prediction`). Falls back to
            # `prev_local[mstep]` -- the plain same-position reuse this
            # module used before the prediction existed -- and then to a
            # random vector, for the early micro-steps where the previous
            # step's shapes don't line up yet.
            local_shape = tuple(
                ind.dim for ind in
                (([HL_ket] if HL_ket is not None else []) + [phys_L, phys_R]
                 + ([HR_ket] if HR_ket is not None else [])))
            x0 = None
            if last_U is not None and prev_S is not None:
                x0 = _wavefunction_prediction(last_S, last_V, prev_S, last_U,
                                               local_shape)
            if x0 is None:
                x0 = prev_local[mstep]

            energy, U, S, V, evec0, purity = _local_two_site_solve(
                HL, HL_bra, HL_ket, W_pL, phys_L,
                W_pR, phys_R, HR, HR_bra, HR_ket,
                cutoff=cutoff, maxdim=maxm, niter=niter,
                x0_warm=x0, noise=noise_now)
            last_superblock = dict(
                HL=HL, HL_bra=HL_bra, HL_ket=HL_ket,
                W_pL=W_pL, phys_L=phys_L,
                W_pR=W_pR, phys_R=phys_R,
                HR=HR, HR_bra=HR_bra, HR_ket=HR_ket,
                evec0=evec0, energy=energy)
            # state_overlap compares the solve's own result against the
            # vector it started from. With the prediction in place that
            # starting vector is the previous step's converged state
            # *expressed in this step's bases*, so this is now the direct
            # analogue of the reference implementation's own "Overlap of
            # initial and final psi" diagnostic (idmrg.h's `show_overlap`):
            # ~1 means the growing state has genuinely stopped changing, not
            # merely that its energy has.
            if x0 is not None and x0.size == evec0.size:
                denom = np.linalg.norm(x0) * np.linalg.norm(evec0)
                if denom > 0:
                    overlaps_this_iter.append(abs(np.vdot(x0, evec0)) / denom)
            prev_local[mstep] = evec0
            # A product state at ANY micro-step is enough to keep the noise
            # on: that is the trap (see _noise_perturbed_split).
            product_this_iter = product_this_iter and purity > 1.0 - 1e-10

            left_ket_old, right_ket_old = HL_ket, HR_ket
            new_bond_u, new_bond_v = U.inds[-1], V.inds[0]
            # Carry this step's SVD factors forward for the next step's
            # prediction; `prev_S` lags one further behind, since it is the
            # bond matrix the prediction has to *invert*.
            if mstep == 0 and last_S is not None:
                # Raw ingredients for the gauge-consistent unit cell, taken
                # from this macro-iteration's own first micro-step. Only
                # *stashed* here -- `_theta_cell` itself runs once, after the
                # loop, because its re-gauging step is an eigendecomposition
                # of a chi^2 x chi^2 transfer matrix and paying that every
                # macro-iteration dominated the whole solve (confirmed
                # directly: the test suite went from ~5 to >20 minutes).
                # Overwritten every macro-iteration, so what survives the loop
                # belongs to the last one executed -- the same convention
                # `env_window_boundary` above already uses. `last_S` is still
                # the *previous* micro-step's center matrix at this point,
                # which is exactly the `lambda_o` on this theta's outer bond.
                cell_seed = (U, _svd_singular_values(S), V, last_S)
            prev_S = last_S
            last_S = _svd_singular_values(S)
            last_U = _u_array_lpr(U, HL_ket is not None)
            last_V = _v_array_lpr(V, HR_ket is not None)

            # Fresh, independently-minted mpo-axis identities for the
            # *extend* step only (not used in the solve above, so this
            # doesn't disturb the W_pL/W_pR crossing bond the solve just
            # relied on) -- guarantees the new HL's and HR's own mpo axes
            # can never collide with each other, or with a future reuse of
            # W_bulk[p], regardless of how small n_uc is.
            new_HL_mpo = Index(W_pL.inds[-1].dim, tags="Link")
            W_pL_ext = _relabel_pos(W_pL, -1, new_HL_mpo)
            new_HR_mpo = Index(W_pR.inds[0].dim, tags="Link")
            W_pR_ext = _relabel_pos(W_pR, 0, new_HR_mpo)

            HL, HL_bra = _extend_HL(HL, HL_bra, W_pL_ext, U, left_ket_old, new_bond_u)
            HL_ket = new_bond_u
            HR, HR_bra = _extend_HR(HR, HR_bra, W_pR_ext, V, right_ket_old, new_bond_v)
            HR_ket = new_bond_v
            HL_mpo, HR_mpo = new_HL_mpo, new_HR_mpo
            if eshift:
                # channel 0 is "S", channel 1 is "F" in every chans[p] (see
                # _build_periodic_mpo) -- so these indices are the same for
                # both environments, only their roles swap.
                HL = _subtract_energy_baseline(HL, HL_mpo, 1, 0, eshift)
                HR = _subtract_energy_baseline(HR, HR_mpo, 0, 1, eshift)

            U_list[p_L] = U

        state_overlap = min(overlaps_this_iter) if overlaps_this_iter else None
        # Each micro-step subtracted `eshift` from both environments, i.e.
        # `2*n_uc*eshift` per macro-iteration, so add it back to recover the
        # true density. Exact as long as `eshift` was constant across the two
        # macro-iterations being differenced, which is why it is set once and
        # never revised (see below).
        density = ((energy - prev_energy) / (2 * n_uc) + eshift
                   if prev_energy is not None else None)
        if density is not None:
            report_density = density
        if verbose:
            print("idmrg macro-iter {}: E={} density={} state_overlap={}".format(
                macro_iter, energy, density, state_overlap))
        # Demand-driven schedule: arm the noise whenever the state is still
        # a product state, and let it run for `_NOISE_TAIL` further
        # macro-iterations after that clears, so it does not switch off the
        # instant the basis opens and let the state fall straight back.
        if product_this_iter:
            noise_left = _NOISE_TAIL
        elif noise_left > 0:
            noise_left -= 1

        if (density is not None and prev_density is not None
                and noise_now == 0.0 and noise_before == 0.0
                and abs(density - prev_density) < etol):
            prev_energy, prev_density = energy, density
            converged = True
            break
        prev_energy, prev_density = energy, density
        if eshift == 0.0 and density is not None:
            # Latch the baseline once, as soon as there is an estimate to use.
            # `prev_energy` is dropped in the same breath: it was measured
            # against un-shifted environments, so differencing the next
            # iteration's energy against it would report the transient rather
            # than a density. One macro-iteration is given up doing so.
            eshift = density
            prev_energy, prev_density = None, None

    cell_raw = (_theta_cell(sites_uc, n_uc, *cell_seed)
                if cell_seed is not None else None)
    cell_list = guess = window_guess = None
    if cell_raw is not None:
        cell_list, s_cell = _canonical_theta_cell(cell_raw, cell_seed[3])
        guess, window_guess = _cell_guess(s_cell), _cell_guess(cell_seed[3])

    if not converged and verbose:
        print("idmrg_ground_state: reached maxiter={} without converging "
              "to etol={} (last density change available)".format(maxiter, etol))

    result = IDMRGResult(sites_uc, n_uc, U_list, report_density, converged,
                         macro_iter + 1, state_overlap=state_overlap,
                         local_superblock=last_superblock,
                         W_bulk=W_bulk, window_boundary=env_window_boundary,
                         cell_list=cell_list, cell_raw=cell_raw)
    if guess is not None:   # of cell_list and of cell_raw
        result.fixed_point_guess = guess
        result.window_fixed_point_guess = window_guess
    return result


def _lowest_two_eigenvalues(matvec, psi0_stored, dim, niter):
    """The two lowest eigenvalues of one Hermitian operator, given as a
    matvec plus a candidate ground vector -- the whole of what
    `local_excitation_gap` needs, factored out so it can be unit-tested
    against a dense matrix of known spectrum (see
    `tests/test_idmrg_local_gap_deflation.py`).

    BOTH eigenvalues are solved for here, at the same solver strength.
    The ground one is deliberately NOT taken from the caller's stored value
    even when there is one: the growing algorithm warm-starts every
    micro-step from McCulloch's prediction and stops on a *relative*
    Ritz-value criterion, which bounds the distance to *some* eigenvalue
    rather than to the lowest one, so mixing its number with a strong
    random-started solve here is not a difference of two eigenvalues of one
    operator. (That is a separate matter from the deflation shift below,
    which is what actually caused the reported negative gaps.) The warm
    start is still tried (nearly free -- a Krylov space grown from a
    near-exact eigenvector converges immediately) and kept only if it
    wins.

    The excited one is the lowest eigenvalue of the operator restricted to
    the ground state's orthogonal complement. The obvious way to write that
    -- the bare projector `P = I - |psi0><psi0|` and the operator `P H P`
    -- is WRONG, and was the actual cause of the large negative gaps this
    module used to return. `P H P` is Hermitian and does agree with `H` on
    the complement, but it also carries `psi0` itself as an eigenvector
    with eigenvalue exactly ZERO. That extra eigenvalue is harmless only
    while the rest of the spectrum lies below it; the moment the operator's
    own ground eigenvalue is POSITIVE, 0 becomes the smallest eigenvalue of
    `P H P` and is exactly what a smallest-eigenvalue solver is asked to
    find. Deflation keeps `psi0` out of the Krylov space in exact
    arithmetic only -- rounding regrows the component every iteration, and
    the solver then locks onto it, returning `0` with `|<psi0|v>|**2 = 1`.
    The reported "gap" is then `0 - e0`, i.e. exactly minus the stored
    superblock energy: confirmed on the ITensor v3 C++ port of this same
    function, where a spinful Kondo chain at `maxm=16` returned
    -358.003 meV against a stored energy of +0.358002587681, digit for
    digit. Whether that energy is positive is nobody's choice --
    `_subtract_energy_baseline` leaves it as a small residual boundary term
    of either sign, which is why this struck one model at `maxm=16` and not
    the same model at `maxm=8` (energy -1.05, negative, correct answer).

    The fix is to SHIFT rather than merely project: send `psi0`'s own
    eigenvalue to `sigma`, far above the bottom of the spectrum, so it can
    never be the answer, while leaving the complement untouched.
    `A = P H P + sigma |psi0><psi0|` is still Hermitian, still agrees with
    `H` on the complement, and its smallest eigenvalue now IS the first
    excited state.

    An operator in small units is solved in units of its own spectral
    spread, the length of the part of `H r` orthogonal to a random unit
    vector r: `sigma` and the stops of the Lanczos hold absolute numbers of
    order one, and at couplings of 1e-7 the gap was up to 31 percent off
    (a factor of two for the windowed one).

    Returns `(e0, e1)`, both real."""
    rng = np.random.default_rng()
    r = rng.standard_normal(dim) + 1j * rng.standard_normal(dim)
    r = r / np.linalg.norm(r)
    hr = matvec(r)
    unit = float(np.linalg.norm(hr - r * np.vdot(r, hr)))
    if 0.0 < unit < 0.1:
        # the offset out first: divided by unit it would set the scale
        mid = float(np.vdot(r, hr).real)
        e0, e1 = _lowest_two_eigenvalues(
            lambda v: (matvec(v) - mid * v) / unit, psi0_stored, dim, niter)
        return mid + e0 * unit, mid + e1 * unit
    psi0 = psi0_stored / np.linalg.norm(psi0_stored)
    e0_c, v_warm = _lanczos_ground_state(matvec, psi0, niter=niter)
    e0 = float(np.real(e0_c))
    e0_r, v_rand = _lanczos_ground_state(
        matvec, rng.standard_normal(dim) + 1j * rng.standard_normal(dim),
        niter=niter)
    if float(np.real(e0_r)) < e0:
        e0, v_warm = float(np.real(e0_r)), v_rand
    psi0 = v_warm / np.linalg.norm(v_warm)
    sigma = e0 + 10.0 * (1.0 + abs(e0))

    def deflate(v):
        return v - psi0 * np.vdot(psi0, v)

    def deflated_matvec(v):
        c = np.vdot(psi0, v)
        return deflate(matvec(v - psi0 * c)) + (sigma * c) * psi0

    # Two safety nets on top of the shift, both no-ops in the ordinary
    # case. (1) If the solve still comes back sitting on psi0, sigma was
    # not far enough above the spectrum -- push it up and retry. (2) If it
    # comes back BELOW the ground eigenvalue accepted above, then that
    # ground solve, not this one, was the one that missed: promote the
    # lower state and re-deflate against it. Each promotion strictly lowers
    # e0, so this terminates; the spurious psi0 mode can no longer be
    # promoted, since the shift put its eigenvalue at sigma.
    e1 = e0
    for _round in range(4):
        v0 = deflate(rng.standard_normal(dim) + 1j * rng.standard_normal(dim))
        e1_c, v1 = _lanczos_ground_state(deflated_matvec, v0, niter=niter)
        e1 = float(np.real(e1_c))
        nv = np.linalg.norm(v1)
        # A zero-norm eigenvector means the solver gave up without producing
        # one; there is nothing to promote or test against, so keep the
        # value it did return rather than deflating against a zero vector.
        if nv <= 0.0:
            break
        v1 = v1 / nv
        if abs(np.vdot(psi0, v1)) ** 2 > 0.5:
            sigma = e0 + 100.0 * (sigma - e0)
            continue
        if e1 >= e0 - 1e-10 * (1.0 + abs(e0)):
            break
        e0 = e1
        psi0 = v1
        sigma = e0 + 10.0 * (1.0 + abs(e0))
    return e0, e1


def local_excitation_gap(result, niter=200, detail=False):
    """A cheap, cruder alternative to idmrg_excitations.excitation_energies/
    excitation_gap: the "local superblock gap" -- re-diagonalize the *same*
    2-site effective Hamiltonian the growing algorithm already solved for
    its ground state at the very last micro-step (result.local_superblock),
    but for its second-lowest eigenvalue instead, and return the difference.

    This is the direct infinite-chain analogue of a well-known finite-DMRG
    trick: at the last sweep, instead of only ever asking Lanczos for the
    lowest Ritz pair, ask the same local effective Hamiltonian for its two
    lowest and report their gap. Finite DMRG's own dedicated excited-state
    method (dmrg.py's overlap-penalty dmrg_excited/Chain.excited_states) is
    usually phrased as a Lagrange-multiplier/penalty problem -- minimize
    <psi|H|psi> subject to <psi|psi>=1 and <psi|psi_0>=0 -- because it
    re-sweeps the *whole chain* with psi_0 held fixed as an external MPS,
    and enforcing "orthogonal to a whole separate MPS at every local step"
    genuinely needs a penalty term threaded through the sweep. Here there is
    no separate sweep: the "psi_0" to stay orthogonal to is just the local
    ground vector already found, in the very same local Hilbert space, by
    the very same 2-site solve -- so the constraint can be enforced
    *exactly*, as a hard projector (deflation: P = I - |psi0><psi0|, the
    same orthogonal-complement idea idmrg_excitations.py's null-space gauge
    fixing V_L already uses, just against a single vector here instead of a
    whole tangent-space direction), rather than approximately via a finite
    penalty weight -- a Hermitian eigenproblem's constrained stationary
    points are exactly its *other* eigenvectors, so this is what a
    Lagrange-multiplier penalty converges to anyway as its weight -> inf,
    just obtained directly with nothing to tune.

    IMPORTANT CAVEAT -- this is a fundamentally cruder notion of "gap" than
    idmrg_excitations.excitation_energies/excitation_gap (the tangent-space
    quasiparticle ansatz): it has no momentum label at all (no e^{ikn}
    superposition over unit cells), so it reports a single number, not a
    dispersion, and it reuses HL/HR exactly as they converged for the
    *ground* state -- they are never allowed to relax/reoptimize for
    whatever the second eigenstate actually is. It is best understood as
    "the lowest-energy state the current, ground-state-optimized local
    ansatz has left over once the ground state itself is projected out",
    not a variationally-optimal excited state of the infinite chain. Use
    idmrg_excitations for a physically principled dispersion/gap when D=1
    applies; use this as a cheap, order-of-magnitude cross-check, or for
    the D>1 cases the tangent-space ansatz does not support yet.

    Returns a single float: the second-lowest local eigenvalue minus the
    ground-state eigenvalue (both real by Hermiticity of the local
    effective Hamiltonian). With `detail=True`, returns the triple
    `(gap, e0_fresh, e0_stored)` instead -- `e0_fresh` is the ground
    eigenvalue re-solved here and `e0_stored` the one the growing
    algorithm's own final micro-step reported; infinitechain.py compares
    them and warns when they disagree (see
    `_warn_if_growth_missed_local_ground_state` there, and the comment on
    the re-solve below)."""
    sb = result.local_superblock
    if sb is None:
        raise RuntimeError(
            "local_excitation_gap: this IDMRGResult has no stored local "
            "superblock (idmrg_ground_state must run at least one "
            "micro-step)")
    HL, HL_bra, HL_ket = sb["HL"], sb["HL_bra"], sb["HL_ket"]
    W_pL, phys_L = sb["W_pL"], sb["phys_L"]
    W_pR, phys_R = sb["W_pR"], sb["phys_R"]
    HR, HR_bra, HR_ket = sb["HR"], sb["HR_bra"], sb["HR_ket"]
    evec0, e0_stored = sb["evec0"], sb["energy"]
    e0 = e0_stored

    order_in = ([HL_ket] if HL_ket is not None else []) + [phys_L, phys_R] + \
               ([HR_ket] if HR_ket is not None else [])
    shape = tuple(ind.dim for ind in order_in)
    s_L_out, s_R_out = phys_L.prime(1), phys_R.prime(1)
    order_out = ([HL_bra] if HL_bra is not None else []) + [s_L_out, s_R_out] + \
                ([HR_bra] if HR_bra is not None else [])
    pieces = [p for p in (HL, W_pL, W_pR, HR) if p is not None]
    matvec = kernels.make_matvec(pieces, order_in, shape, order_out)

    dim = int(np.prod(shape))
    if dim < 2:
        raise RuntimeError(
            "local_excitation_gap: local Hilbert space has dimension {} -- "
            "too small to hold a state orthogonal to the ground "
            "state".format(dim))
    psi0 = evec0 / np.linalg.norm(evec0)

    if dim <= 3:
        # Same small-dim fallback as _local_two_site_solve: too small a
        # space for Lanczos to be meaningful, diagonalize directly. Both
        # eigenvalues are read off this one dense spectrum -- subtracting
        # the stored `e0` here instead would mix two different solves of
        # the same operator, the same asymmetry the dim>3 branch below
        # goes out of its way to avoid.
        basis = np.eye(dim, dtype=complex)
        Hmat = np.column_stack([matvec(basis[:, k]) for k in range(dim)])
        w, _ = np.linalg.eigh((Hmat + Hmat.conj().T) / 2)
        if detail:
            return float(w[1] - w[0]), float(w[0]), float(e0)
        return float(w[1] - w[0])

    e0, e1 = _lowest_two_eigenvalues(matvec, psi0, dim, max(niter, 200))

    # e1 and e0 are eigenvalues of the same Hermitian operator, the second
    # one restricted to the first's orthogonal complement, so the difference
    # is non-negative by construction -- but only up to the solver's own
    # precision when the two are the same eigenvalue of a degenerate level.
    # Flatten a rounding-level negative to exactly zero (same tolerance the
    # promote-and-retry loop above uses to decide two values are the same
    # eigenvalue); anything genuinely negative is left visible.
    gap = e1 - e0
    if -1e-10 * (1.0 + abs(e0)) < gap < 0.0:
        gap = 0.0
    if detail:
        return float(gap), float(e0), float(e0_stored)
    return float(gap)


def superblock_from_arrays(HL, W_L, W_R, HR):
    """The `local_superblock` dict of `IDMRGResult` from plain arrays:
    HL(mpo,bra,ket), W_L and W_R (l,in,out,r), HR(mpo,bra,ket), the layout
    of the compiled session's `idmrg_get_superblock`."""
    mL, mC, mR = (Index(n, tags="Link") for n in
                  (W_L.shape[0], W_L.shape[3], W_R.shape[3]))
    pL, pR = Index(W_L.shape[1], tags="Site"), Index(W_R.shape[1], tags="Site")
    out = dict(phys_L=pL, phys_R=pR,
               W_pL=ITensor((mL, pL, pL.prime(1), mC), W_L),
               W_pR=ITensor((mC, pR, pR.prime(1), mR), W_R))
    for key, H, m in (("HL", HL, mL), ("HR", HR, mR)):
        bra, ket = (Index(n, tags="Link") for n in H.shape[1:])
        out.update({key: ITensor((m, bra, ket), H),
                    key + "_bra": bra, key + "_ket": ket})
    return out


def local_excitation_gap_windowed(superblock, n_uc, window=1, niter=300):
    """`local_excitation_gap` with `window` more free sites on each side of
    the two of the last superblock, between them and the environments HL and
    HR. `superblock` is `IDMRGResult.local_superblock`, or the one of a
    compiled session through `superblock_from_arrays`.

    HL and HR stay those of the ground state. The excitation has 2*window+2
    sites to spread over before it meets them, so the gap goes to the true
    one as `window` grows, and both levels are solved in the larger block.

    The inserted sites are copies of the superblock's own two MPO tensors,
    in their order, so their channels are those of HL and HR on every
    backend. For n_uc=2 the superblock is [HL][1][0][HR], HL ends on
    sublattice 0 and HR starts on sublattice 1. Only a whole cell keeps that
    order, so an odd `window` is rounded up, with a warning."""
    if n_uc > 2:
        raise NotImplementedError(
            "local_excitation_gap_windowed: only n_uc<=2 is supported "
            "(got n_uc={})".format(n_uc))
    if window % n_uc:
        import warnings
        warnings.warn("local_excitation_gap: a cell of two sites is inserted "
                      "whole, window={} is solved instead of window={}"
                      .format(window + 1, window), stacklevel=3)
        window += 1
    sb = superblock
    if sb is None or sb["HL"] is None or sb["HR"] is None:
        raise RuntimeError(
            "local_excitation_gap_windowed: no superblock with an environment "
            "on both sides (run more iDMRG iterations first)")
    HL, HL_bra, HL_ket = sb["HL"], sb["HL_bra"], sb["HL_ket"]
    HR, HR_bra, HR_ket = sb["HR"], sb["HR_bra"], sb["HR_ket"]

    def mpo_leg(H, bra, ket):
        leg, = [ind for ind in H.inds if ind != bra and ind != ket]
        return leg

    # The chain of 2*window+2 sites: the two tensors of the superblock in
    # turn (for n_uc=1 they are the same tensor).
    chain = [_fresh_physical_copy(sb["W_pR" if i % 2 else "W_pL"])
             for i in range(2 * window + 2)]
    bond = mpo_leg(HL, HL_bra, HL_ket)
    last = mpo_leg(HR, HR_bra, HR_ket)
    for i, w in enumerate(chain):
        right = (last if i == len(chain) - 1
                 else Index(w.inds[-1].dim, tags="Link"))
        chain[i] = _relabel_pos(_relabel_pos(w, 0, bond), -1, right)
        bond = right
    phys = [_unprimed_site_index(w) for w in chain]

    return _gap_of_block([HL] + chain + [HR], [HL_ket] + phys + [HR_ket],
                         [HL_bra] + [ind.prime(1) for ind in phys] + [HR_bra],
                         niter)


def _gap_of_block(pieces, order_in, order_out, niter):
    """The difference of the two lowest levels of the Hermitian operator that
    the network `pieces` is, from the legs `order_in` to `order_out`."""
    shape = tuple(ind.dim for ind in order_in)
    matvec = kernels.make_matvec(pieces, order_in, shape, order_out)
    dim = int(np.prod(shape))

    # Both levels from the shifted deflation of `_lowest_two_eigenvalues`.
    # The bare P H P keeps the ground vector at eigenvalue 0, which is the
    # lowest one whenever the block energy is positive, and each inserted
    # site adds its whole energy to the block.
    rng = np.random.default_rng()
    v0 = rng.standard_normal(dim) + 1j * rng.standard_normal(dim)
    e0, e1 = _lowest_two_eigenvalues(matvec, v0, dim, max(niter, 200))
    gap = e1 - e0
    if -1e-10 * (1.0 + abs(e0)) < gap < 0.0:
        gap = 0.0
    return float(gap)


# -- static correlators, via the standard infinite-MPS transfer-matrix
# formalism, operating on IDMRGResult.U_list (all plain NumPy from here on
# -- bond dimension/position is all that matters, not Index identity, so
# there is no need to carry ITensor Index bookkeeping into this part). ----

def _to_array_lpr(U):
    """U's array as (chi_left, d, chi_right) -- matches svd()'s own Index
    order (left_inds..., bond) exactly, so this is just U.array reshaped
    when U has no left bond at all (only possible for a genuinely
    first-ever site, which a *converged* unit cell's U_list never is)."""
    if len(U.inds) == 3:
        return U.array
    return U.array.reshape((1,) + U.array.shape)


def _as_lpr(A):
    """The (chi_l, d, chi_r) array of a cell tensor given either as an
    ITensor (the shape `U_list`/`cell_list` carry) or as a plain array
    already (the shape vumps.py's own AL/AR carry).

    Tested on `inds` rather than on `isinstance(A, np.ndarray)` so a
    device array (see `backend.py`) is passed through as the array it is
    instead of being mistaken for an ITensor."""
    if hasattr(A, "inds"):
        return _to_array_lpr(A)
    return A


def _transfer_matrices(U_list, n_uc, bra_list=None):
    """[E_p] for p=0..n_uc-1, each a (chi_l,chi_l,chi_r,chi_r) array (or
    (chi_l_ket,chi_l_bra,chi_r_ket,chi_r_bra) when `bra_list` differs from
    `U_list` -- see below): the doubled ket-times-conj(bra) transfer tensor
    for the tensor at sublattice p. Takes a plain tensor list rather than an
    IDMRGResult so apply_mpo's own canonicalization can reuse it on its own
    intermediate (not-yet-converged IDMRGResult) tensors too.

    Materializes every position at once, so it costs one chi^4 array per
    cell site: 268 MB per site at chi=64. Prefer `_transfer_chain`, whose
    `_TransferChain` carries the same chain as the site tensors it is
    built from and is accepted by every fixed-point entry point here; this
    function is kept for callers that genuinely want the tensors
    themselves, and for the tests that compare the two routes against each
    other.

    `bra_list=None` (the default) means the ordinary *self*-overlap
    transfer tensor, ket-times-conj(same tensor), which is what every
    static observable on a single state needs. Passing a
    *different* periodic tensor list computes the *mixed* transfer tensor
    between two distinct states instead -- what `imps_overlap` needs to
    compute <bra|ket> between two independently converged iMPS, which may
    not even share a bond dimension (hence the four-way (l_ket,l_bra,r_ket,
    r_bra) shape above, only square in the self-overlap case)."""
    if bra_list is None:
        bra_list = U_list
    Es = []
    for p in range(n_uc):
        A = _as_lpr(U_list[p])
        Bc = _as_lpr(bra_list[p])
        Es.append(np.einsum('lpr,LpR->lLrR', A, np.conj(Bc)))
    return Es


def _compose(E_a, E_b):
    """Transfer tensor for two sites in a row: E_a's own (r,R) legs
    contracted against E_b's (l,L) legs."""
    return np.einsum('lLrR,rRsS->lLsS', E_a, E_b)


def _apply_transfer(E4, rho):
    # einsum('lLrR,rR->lL', E4, rho) as a matrix-vector product (see
    # idmrg_excitations.py's own note above _op_transfer_matrix for why
    # every contraction on this path avoids np.einsum).
    D = rho.shape[0]
    return (E4.reshape(E4.shape[0] * E4.shape[1], D * D)
            @ rho.reshape(-1)).reshape(E4.shape[0], E4.shape[1])


# Relative-gap threshold below which two of the transfer matrix's leading
# eigenvalue magnitudes are treated as a genuine tie (see
# _dominant_right_fixed_point's own degeneracy check). The genuine tie
# this check exists to catch (two independently-converged, equally-
# normalized branches summed via imps_sum) lands at a ~1e-15 relative gap
# (exact to machine precision, confirmed directly on an up/down-polarized
# pair of product states -- idmrg.imps_sum's own docstring has the
# physical argument for why *any* two ordinary IDMRGResults tie here,
# always), so this threshold is set far tighter (1e-9) than that -- a
# huge margin, deliberately, rather than the loosest value that still
# passed known-legitimate cases: a *gapless/critical* single (non-summed)
# state's own top-two eigenvalue gap shrinks with growing maxm (finite-
# entanglement scaling -- confirmed directly on the uniform n_uc=1
# Heisenberg chain: gap 0.376 at maxm=40, 0.116 at maxm=60, a clear
# maxm-dependent trend, not noise), so a threshold merely "loose enough
# for the maxm values this repo's own tests happen to use today" would
# risk a *future* false positive on an ordinary, non-degenerate
# correlator call at a larger maxm a user might reasonably choose for
# better accuracy near criticality. 1e-9 keeps ~9 orders of magnitude of
# headroom below every legitimate gap measured so far while still
# rejecting the real tie (~1e-15) by 6 more orders of magnitude than
# needed -- a gapped (dimerized) n_uc=2 chain's top two eigenvalue
# magnitudes were (1.0, 0.093) and the gapless case above never dropped
# below a 0.116 gap up to maxm=60, both leaving comfortable margin above
# this threshold.
_DEGENERACY_RTOL = 1e-9

# How close in MAGNITUDE two peripheral eigenvalues must be before the
# Perron tie-break (pick the largest real part) is applied instead of
# numpy's arbitrary argsort order. Deliberately WIDER than
# _DEGENERACY_RTOL, because it answers a different question: the
# degeneracy test asks "is this state ill-posed", while this asks "are
# these two close enough that argsort's choice between them is rounding
# noise rather than a decision". Reusing _DEGENERACY_RTOL would leave the
# selection resolved by rounding in exactly the observed case -- the
# half-filled free-fermion chain's period-2 pair sits at
# |lambda_2|/|lambda_1| = 1 - 1e-9, on that constant's own boundary.
_PERRON_TIE_RTOL = 1e-6


def _check_dominant_eigenvalue_nondegenerate(w, caller, perron=False):
    """Raise RuntimeError if `w`'s two leading entries are degenerate,
    otherwise return the order the caller should pick from -- shared by
    every "pick a single dominant eigenvalue/eigenvector" consumer in this
    module.

    `perron` selects which of two genuinely different questions is being
    asked, and they need different tests:

    * `perron=False` (the default, used by `_dominant_eigenvalue_mixed`):
      degenerate means the top two MAGNITUDES are within
      `_DEGENERACY_RTOL`. That is the right test there because the quantity
      being extracted is a per-unit-cell factor `|eta|^N`, which oscillates
      rather than converging when two eigenvalues share a magnitude.
    * `perron=True` (used by `_dominant_fixed_point`): degenerate means the
      top two EIGENVALUES are within `_DEGENERACY_RTOL` *as complex
      numbers*, and magnitude ties among the peripheral spectrum are broken
      in favour of the largest real part. A transfer matrix's peripheral
      spectrum is `rho * e^(2 pi i k / p)` for a period-p state; those are
      distinct eigenvalues with distinct eigenvectors, and only `k=0`
      carries the positive eigenvector that is the density matrix. So a
      magnitude tie there is well-posed, not ambiguous -- it just has to be
      resolved rather than argsorted arbitrarily.

    Getting that distinction wrong is not academic. A half-filled
    free-fermion chain is critical with `2k_F = pi`, so it carries a
    transfer eigenvalue at phase pi whose magnitude approaches 1 as the
    correlation length diverges. Under the old magnitude-only test, every
    observed firing on that model at D=16 had the signature
    `|lambda| = (1, 0.999999999)`, `arg = (0, +-pi)` -- the guard was
    aborting on the physics, taking out ~42% of individual VUMPS attempts
    and ~16% of whole ground-state solves.

    The case it exists for is unaffected, because there the tie is between
    two copies of the SAME eigenvalue: a single dominant fixed point is not
    well-defined when the leading eigenvalue is genuinely degenerate --
    `np.argmax` would otherwise silently pick *one* arbitrary member of
    the tied eigenspace (confirmed directly: summing two independently
    converged, oppositely Sz-polarized `n_uc=1` product states via
    `idmrg.imps_sum` -- both individually normalized to eta=1, hence
    exactly tied here -- reliably reproduced only ONE of the two
    branches, with which one came out being sensitive to floating-point
    tie-breaking noise in `np.linalg.eig`, not a reproducible or even
    well-defined choice). This is not a rare edge case for
    `idmrg.imps_sum`'s own main use: any two separately-converged
    IDMRGResults are *always* individually normalized to eta=1 by SVD
    construction, so summing two genuinely different ground states hits
    exactly this tie essentially every time -- see `imps_sum`'s own
    docstring for the physical reason (a "cat state" superposition of two
    macroscopically distinct branches is not representable as a single
    injective/canonical periodic MPS) and why this is a documented,
    deliberate scope limit rather than a bug to route around here. `caller`
    is folded into the error message purely so it's attributable to
    whichever of this function's several callers actually raised, since
    `imps_sum` is only one of them (`apply_mpo`/`_canonicalize_periodic`,
    `onsite_expectation`, `two_point_correlator`, and `imps_overlap`'s own
    self-overlap terms all reach `_dominant_right_fixed_point` too, and a
    degenerate spectrum there need not have anything to do with
    `imps_sum` at all)."""
    order = np.argsort(-np.abs(w))
    if perron and len(order) > 1:
        # Among everything tied in MAGNITUDE with the leader, the fixed
        # point is the Perron root -- the one with the largest real part.
        # A transfer matrix is a non-negative-type operator, so its
        # peripheral spectrum is {rho * e^(2 pi i k / p)} for a period-p
        # state; only the k=0 member has the positive(-semidefinite)
        # eigenvector that is the density matrix every caller wants. Which
        # member np.argsort returns among magnitude-tied entries is
        # arbitrary, so without this a period-2 state can hand back the
        # eigenvector of -rho as a "density matrix" (not positive, and its
        # trace -- which the caller divides by -- near zero).
        top = np.abs(w[order[0]])
        tied = [i for i in order
                if np.abs(w[i]) >= (1 - _PERRON_TIE_RTOL) * top]
        if len(tied) > 1:
            tied.sort(key=lambda i: -np.real(w[i]))
            tied_set = set(tied)
            order = np.array(tied + [i for i in order if i not in tied_set])
    if len(order) > 1:
        a, b = w[order[0]], w[order[1]]
        if perron:
            # Degenerate means the same EIGENVALUE twice, not merely the
            # same magnitude. +rho and -rho are distinct eigenvalues with
            # distinct eigenvectors, and the Perron selection above picks
            # between them unambiguously -- a magnitude-only test rejects
            # that perfectly well-posed case. It is not hypothetical: a
            # half-filled free-fermion chain is critical with 2k_F = pi, so
            # its transfer matrix carries an eigenvalue at phase pi whose
            # magnitude -> 1 as the correlation length diverges. Measured on
            # exactly that model at D=16, every single firing of the old
            # magnitude test had the signature |lambda| = (1, 0.999999999)
            # with arg = (0, +-pi) -- i.e. it was aborting on the physics,
            # not on an ill-posed state, killing ~42% of all VUMPS attempts
            # and ~16% of whole solves.
            degenerate = abs(b - a) <= _DEGENERACY_RTOL * abs(a)
        else:
            degenerate = abs(b) > (1 - _DEGENERACY_RTOL) * abs(a)
        if degenerate:
            raise RuntimeError(
                "idmrg ({}): the transfer matrix's dominant eigenvalue is "
                "(near-)degenerate (top two eigenvalues {} and {}) -- a "
                "single dominant eigenvector is not well-defined here. This "
                "is most often seen when a state is, or derives from (e.g. "
                "via idmrg.imps_sum), a superposition of two macroscopically "
                "distinct branches with matched per-site norm -- see "
                "idmrg.imps_sum's own docstring for why that case is out of "
                "scope for this module's correlator machinery".format(
                    caller, a, b))
    return order


def _correlator_cell(result):
    """(tensors, n_cell) the static-correlator machinery should tile for
    `result`, plus the sublattice each cell position carries.

    A converged `IDMRGResult` carries `cell_list` -- the gauge-consistent
    2-site cell extracted from a single theta (see `_theta_cell`) -- and that
    is what must be tiled; its raw `U_list` chains factors from different
    micro-steps and is not a valid periodic MPS (see `IDMRGResult`'s own
    docstring). Everything else that reaches these functions (`PeriodicMPS`
    from `apply_mpo`/`imps_sum`, whose tensors come out of
    `_canonicalize_periodic` already gauge-fixed as one object) has no
    `cell_list` and is tiled from `U_list` as before.

    Cell position k always carries sublattice `k % result.n_uc`: for the
    2-site cell that is [0,0] at n_uc=1 and [0,1] at n_uc=2, and for a
    plain n_uc-length `U_list` it is the identity."""
    cell = getattr(result, "cell_list", None)
    if cell is not None:
        return cell, len(cell)
    return result.U_list, result.n_uc


def _expectation(Es, running, running_id, rho_after_j, k_start, n_cell):
    """<...> for an operator string already composed into `running`, closed
    against the left fixed point *at the string's own starting position*
    rather than an implicit identity.

    The previous version of this machinery assumed the left fixed point was
    exactly the identity (it just took `np.trace` of the final contraction),
    which holds only when every tiled tensor is *exactly* left-canonical.
    That is true of `U_list` by SVD construction, but only approximately of
    `_theta_cell`'s second tensor: `A_2 = S.V.lambda_o^{-1}` inherits
    however far the growth loop's own environment bond still is from a true
    Schmidt basis, plus whatever the pseudo-inverse floor discards.

    Two details are load-bearing. The left fixed point must be the one for
    "everything strictly before `k_start`" (`_all_left_fixed_points`), not
    the cell's own position-0 fixed point -- using the latter left
    `<Sz(0)Sz(0)>` at 0.2499994784 instead of the exactly-0.25 it must be
    for spin-1/2, since the numerator and denominator then no longer share a
    boundary. And the denominator has to be the *same* contraction with the
    operators dropped (`running_id`), so any residual normalization error
    cancels between the two rather than only mostly cancelling.

    Kept for the raw-`Es` API `tests/test_infinite_chain.py` exercises
    directly; `_canonicalize_periodic`, which used to be the shape of
    caller this was kept for, holds a lazy `_TransferChain` now and never
    called this anyway. The static observables themselves go through
    `_correlator_env` (which caches `_all_left_fixed_points`, by far the
    expensive part here) and close with `_close_expectation` directly."""
    l_before, _eta, _scales = _all_left_fixed_points(Es, n_cell)
    return _close_expectation(l_before[k_start % n_cell],
                              _apply_transfer(running, rho_after_j),
                              _apply_transfer(running_id, rho_after_j))


def _close_expectation(l, x_num, x_den):
    """`_expectation`'s own final closure, given the left fixed point at the
    string's starting position and the two already-propagated boundary
    matrices -- split out so callers that propagate site by site (see
    `_apply_site_transfer`) never have to build a composed transfer matrix
    just to hand it to `_apply_transfer` once."""
    num = np.einsum('lL,lL->', l, x_num)
    den = np.einsum('lL,lL->', l, x_den)
    return complex(num / den)


def _apply_site_transfer(A, M, rho, bra=None):
    """One site's transfer tensor applied to a boundary matrix, *without*
    ever forming the (chi,chi,chi,chi) tensor itself:

        out[l,L] = sum_{p,r,R} (M^T A)[l,p,r] rho[r,R] conj(bra)[L,p,R]

    `A` is the cell tensor as (chi_l, d, chi_r); `M` its operator matrix in
    the (in,out) convention (`None` = the plain transfer tensor); `bra`
    the bra-side tensor, defaulting to `A` itself (the ordinary
    self-overlap). An explicit `bra` is what lets the *mixed* transfer
    `_transfer_matrices(..., bra_list=...)` builds -- `imps_overlap`'s
    <bra|ket> between two independently converged iMPS -- be applied
    matrix-free too.

    This is the same quantity `_apply_transfer(_op_transfer_mat(...), rho)`
    computes, re-associated: building the transfer tensor costs O(chi^4 d)
    and applying it another O(chi^4), whereas contracting rho in first makes
    both halves O(chi^3 d). Exact, not approximate -- only the contraction
    order changes."""
    B = A if bra is None else bra
    Aop = A if M is None else M.T @ A            # 'io,lir->lor'
    # Matrix products, not np.tensordot: at chi = 20 to 40 the bookkeeping
    # of tensordot costs more than the arithmetic.
    tmp = Aop.reshape(-1, Aop.shape[2]) @ rho                    # (l p, R)
    return (tmp.reshape(Aop.shape[0], -1)
            @ np.conj(B).reshape(B.shape[0], -1).T)              # (l, L)


def _apply_site_transfer_from_left(A, M, rho, bra=None):
    """Mirror of `_apply_site_transfer`, propagating a LEFT boundary matrix
    forward through one site instead of a right one backward:

        out[r,R] = sum_{l,L,p} rho[l,L] (M^T A)[l,p,r] conj(bra)[L,p,R]

    Same quantity as `_apply_transfer_from_left(_op_transfer_mat(...),
    rho)`, same O(chi^3 d) re-association, and the piece that was missing
    before the transfer-matrix fixed-point solves could be made
    matrix-free on BOTH sides (only the right-action helper existed)."""
    B = A if bra is None else bra
    Aop = A if M is None else M.T @ A            # 'io,lir->lor'
    tmp = rho.T @ Aop.reshape(Aop.shape[0], -1)                  # (L, p r)
    return (tmp.reshape(-1, Aop.shape[2]).T
            @ np.conj(B).reshape(-1, B.shape[2]))                # (r, R)


class _TransferChain:
    """The same per-position transfer tensors `_transfer_matrices` returns,
    kept as the (chi_l,d,chi_r) site tensors they are built from rather
    than materialized as (chi_l,chi_l,chi_r,chi_r) arrays.

    The whole point is the memory. A materialized transfer tensor is
    chi^4 complex numbers, meaning that one of them is 268 MB at chi=64 and
    1.36 GB at chi=96, and the two places that used to build a full list of
    them -- `_CorrelatorEnv` for the static observables and
    `_canonicalize_periodic` inside the growth loop -- each held one per
    cell site at once. Measured on a 2-site Heisenberg cell at maxm=64,
    tracemalloc peak was 517.8 MB for the first `vev` and 519.0 MB for the
    growth loop, against 5.8 MB and 10.4 MB with this class. Nothing about
    any returned number changes, since every consumer either walks the site
    tensors in O(chi^3 d) (`apply_right`/`apply_left`, the exact
    re-association `_apply_site_transfer` documents) or asks for one
    position's tensor at a time (`tensor`).

    Deliberately NOT list-like: no `__getitem__`, no `__iter__`. A leftover
    `Es[p]`/`list(Es)`/`Es[1:]` written against the old plain-list API is
    then a loud TypeError rather than a silent chi^4 allocation, which is
    exactly the property the memory regression test pins.

    `bra_list=None` means the ordinary self-overlap chain; a different
    `bra_list` is the mixed ket-times-conj(bra) chain `imps_overlap` needs,
    the same distinction `_transfer_matrices` itself draws."""

    def __init__(self, U_list, n_uc, bra_list=None):
        self.ket = [_as_lpr(U_list[p]) for p in range(n_uc)]
        self.bra = (self.ket if bra_list is None
                    else [_as_lpr(bra_list[p]) for p in range(n_uc)])
        self.n_uc = n_uc

    def __len__(self):
        return self.n_uc

    def shape(self, p):
        """The (l_ket,l_bra,r_ket,r_bra) shape position p's transfer tensor
        WOULD have, read off the site tensors without building it."""
        k, b = self.ket[p], self.bra[p]
        return (k.shape[0], b.shape[0], k.shape[2], b.shape[2])

    def tensor(self, p):
        """Position p's materialized (l,L,r,R) transfer tensor -- the one
        route that costs chi^4, kept for the dense eigensolve below
        `_DENSE_EIG_MAX` and for `_compose_chain`'s fallbacks, where the
        whole point is a matrix that has to exist."""
        return np.einsum('lpr,LpR->lLrR', self.ket[p], np.conj(self.bra[p]))

    def apply_right(self, p, rho):
        """`_apply_transfer(E_p, rho)`, matrix-free."""
        return _apply_site_transfer(self.ket[p], None, rho, bra=self.bra[p])

    def apply_left(self, p, rho):
        """`_apply_transfer_from_left(E_p, rho)`, matrix-free."""
        return _apply_site_transfer_from_left(self.ket[p], None, rho,
                                              bra=self.bra[p])


def _transfer_chain(U_list, n_uc, bra_list=None):
    """`_transfer_matrices`' lazy counterpart: the same transfer chain, as
    a `_TransferChain` that never materializes a chi^4 tensor unless a
    route genuinely needs one. Every fixed-point entry point below accepts
    either this or the plain list `_transfer_matrices` returns."""
    return _TransferChain(U_list, n_uc, bra_list=bra_list)


def _transfer_shapes(Es):
    """The (l,L,r,R) shape of every position's transfer tensor, for either
    representation and without materializing anything."""
    if isinstance(Es, _TransferChain):
        return [Es.shape(p) for p in range(len(Es))]
    return [E.shape for E in Es]


def _compose_chain(Es):
    """The whole chain composed into one rank-4 transfer tensor, for the
    routes that genuinely need the matrix itself: the dense eigensolve
    below `_DENSE_EIG_MAX`, the non-convergence fallback, and
    `_dominant_eigenvalue_mixed`. A `_TransferChain` is walked one position
    at a time, so the peak is at most three chi^4 tensors (the running
    product, the position being composed in, and their product) rather
    than one per cell site plus the product."""
    if isinstance(Es, _TransferChain):
        T4 = Es.tensor(0)
        for p in range(1, len(Es)):
            T4 = _compose(T4, Es.tensor(p))
        return T4
    T4 = Es[0]
    for E in Es[1:]:
        T4 = _compose(T4, E)
    return T4


def _apply_position(Es, p, rho, side):
    """One position's transfer tensor applied to a boundary matrix, taking
    the matrix-free route when `Es` is a `_TransferChain` and the
    materialized one when it is the plain list `_transfer_matrices`
    returns. Exactly the same number either way."""
    if isinstance(Es, _TransferChain):
        return (Es.apply_right(p, rho) if side == "right"
                else Es.apply_left(p, rho))
    return (_apply_transfer(Es[p], rho) if side == "right"
            else _apply_transfer_from_left(Es[p], rho))


class _CorrelatorEnv:
    """Everything a static observable on a converged unit cell needs that
    does NOT depend on which operator is being measured: the tiled cell, its
    per-position transfer chain, and both families of transfer-matrix
    fixed points.

    Cached on the result object (`_correlator_env`) because it is both
    reusable and by far the dominant cost of a measurement -- the fixed
    points are chi^2 x chi^2 eigenproblems (dense `eig` or ARPACK, see
    `_DENSE_EIG_MAX`), and nothing about them changes between one
    `onsite_expectation`/`two_point_correlator` call and the next. Rebuilding
    them per call, which this module used to do (twice per call, in fact --
    `_expectation` solved the left family again on its own), made a
    seven-point correlator sweep cost seven-plus full eigensolves instead of
    one."""

    def __init__(self, result):
        self.cell, self.n_cell = _correlator_cell(result)
        # A LAZY transfer chain, not a list of materialized chi^4 tensors:
        # both fixed-point solves then walk the cell's own site tensors in
        # O(chi^3 d) per Krylov step instead of applying a chi^2 x chi^2
        # gemv, and nothing on this path ever allocates a chi^4 array at
        # all. Same numbers, see _dominant_fixed_point's own docstring.
        # This is by far the dominant cost of a first observable call, in
        # both time (94% of it was inside _apply_transfer/
        # _apply_transfer_from_left) and memory (a tracemalloc peak of
        # 517.8 MB for a 2-site cell at maxm=64, one E4 being 268 MB,
        # against 5.8 MB now).
        self.Es = _transfer_chain(self.cell, self.n_cell)
        left, right = getattr(result, "fixed_points", (None, None))
        near_l, near_r = getattr(result, "fixed_point_guess", (None, None))
        self.rho_after, self.eta = _all_right_fixed_points(
            self.Es, self.n_cell, known=right, guess=near_r)
        self.l_before, _eta_l, _scales = _all_left_fixed_points(
            self.Es, self.n_cell, known=left, guess=near_l)


def _correlator_env(result):
    """`_CorrelatorEnv` for `result`, built once and memoized on it.

    Invalidated by identity of the tiled cell rather than blindly trusted:
    every ordinary producer of a result (`idmrg_ground_state`, `apply_mpo`,
    `imps_sum`) builds a *fresh* object whose tensors are then never
    mutated, so this only ever guards against a caller swapping a cell in
    by hand."""
    cell, _n_cell = _correlator_cell(result)
    env = getattr(result, "_corr_env", None)
    if env is None or env.cell is not cell:
        env = _CorrelatorEnv(result)
        result._corr_env = env
    return env


# Transfer-matrix eigenproblems (chi^2 x chi^2) at or below this size are
# solved densely -- the unit-cell transfer matrix is composed with _compose
# and handed to np.linalg.eig, which returns the whole spectrum. Above it,
# only the two dominant eigenpairs are computed, iteratively (ARPACK on a
# matvec that applies each site's own transfer tensor in turn), because
# both halves of the dense route cost O(chi^6): profiling a VUMPS run at
# chi=12 spent 14.7s of ~20s inside np.linalg.eig alone, and at chi=30 a
# single such eig is ~250x more work again. The iterative matvec walks the
# cell's own site tensors, O(n_uc*chi^3*d) per Krylov step and no chi^4
# array anywhere (it used to apply materialized chi^4 transfer tensors,
# O(n_uc*chi^4) and 268 MB per site at chi=64), and only the dominant pair
# is ever used (plus the runner-up, for
# _check_dominant_eigenvalue_nondegenerate's tie check).
# Deliberately low rather than "large enough to never trigger" -- a test
# monkeypatches it to 0 to check the two paths agree.
_DENSE_EIG_MAX = 64

# ARPACK's Krylov subspace size for those iterative solves (see
# `_dominant_fixed_point`, where the measurements behind this number are).
# Matches the krylovdim mpscpp3/chain_session.h's own ic_arnoldi_dominant
# uses for the same eigenproblem, so the two backends converge alike.
_ARPACK_NCV = 40


def _transfer_chain_dim(Es, message):
    """The common bond dimension chi of a list of per-site transfer
    tensors that compose into a *periodic* unit cell, or RuntimeError
    (with `message`) if the chain does not close on itself.

    A truly periodic MPS has U_list[0]'s left bond and U_list[-1]'s right
    bond as one and the same wraparound bond, but each is independently
    truncated by its own micro-step's SVD, so the growing algorithm's raw
    U_list offers no guarantee they come out equal -- this is the same
    condition the dense route detected as a non-(chi,chi,chi,chi) composed
    tensor, checked here without composing anything.

    Reads the shapes through `_transfer_shapes`, so a `_TransferChain`
    passes the check without a single chi^4 tensor being built."""
    shapes = _transfer_shapes(Es)
    chi = shapes[0][0]
    ok = all(sh == (sh[0], sh[0], sh[2], sh[2]) for sh in shapes)
    ok = ok and all(shapes[i][2] == shapes[i + 1][0]
                    for i in range(len(shapes) - 1))
    ok = ok and shapes[-1][2] == chi and shapes[0][1] == chi
    if not ok:
        raise RuntimeError(message.format(shapes))
    return chi


def _dominant_fixed_point(Es, side, caller, message, sites=None):
    """(rho, eta): the dominant right (side="right") or left (side="left")
    eigenvector of the unit-cell transfer matrix T=E_0...E_{n_uc-1}, as a
    (chi,chi) array normalized to trace 1, and its eigenvalue.

    "right" solves T.rho = eta*rho (rho propagates backward through the
    chain, applied E_{n-1} first); "left" solves rho.T = eta*rho (forward,
    E_0 first). Both go through _check_dominant_eigenvalue_nondegenerate,
    since a single dominant fixed point is not well defined when the
    leading eigenvalue is (near-)degenerate -- see that function.

    `Es` is either the plain list of materialized (chi,chi,chi,chi)
    tensors `_transfer_matrices` returns, or the `_TransferChain`
    `_transfer_chain` returns, which carries the same chain as the site
    tensors it is built from and never materializes anything. Either way
    the eigenproblem is the identical one: `v0`, `k=2`, `ncv` and `tol` do
    not depend on the representation.

    `sites`, when given, is `(ket_arrays, bra_arrays)`: the SAME transfer
    chain `Es` encodes, as the per-position (chi_l,d,chi_r) tensors it was
    built from, which is how a caller holding a plain list asks for the
    matrix-free matvec anyway (a `_TransferChain` carries them itself, so
    it needs no `sites`). It changes nothing about the answer -- only how
    the ARPACK matvec is contracted. Applying a materialised `E` is a
    chi^2 x chi^2 gemv, O(chi^4) work and chi^4 bytes streamed, per site
    per Krylov iteration; walking the site tensors instead
    (`_apply_site_transfer`, whose own docstring spells out the identical
    re-association) is O(chi^3 d). Measured on a critical Heisenberg
    chain, same ARPACK settings and the same v0, the dominant fixed point
    alone went 1.42s -> 0.084s at chi=48 and 5.57s -> 0.28s at chi=64,
    with eta agreeing to all 12 printed digits; per application the two
    agree to ~1e-16. A materialized chain is still built by the dense
    route below `_DENSE_EIG_MAX` and by the fallback when ARPACK does not
    converge, and `_compose_chain` serves both from either
    representation."""
    chi = _transfer_chain_dim(Es, message)
    n = chi * chi
    if sites is None and isinstance(Es, _TransferChain):
        sites = (Es.ket, Es.bra)

    if sites is None:
        step = (_apply_transfer if side == "right"
                else _apply_transfer_from_left)
        order = list(reversed(Es)) if side == "right" else list(Es)

        def matvec(x):
            X = x.reshape(chi, chi)
            for E in order:
                X = step(E, X)
            return X.reshape(-1)
    else:
        ket_arrays, bra_arrays = sites
        if side == "right":
            walk = list(zip(reversed(ket_arrays), reversed(bra_arrays)))
            site_step = _apply_site_transfer
        else:
            walk = list(zip(ket_arrays, bra_arrays))
            site_step = _apply_site_transfer_from_left

        def matvec(x):
            X = x.reshape(chi, chi)
            for A, B in walk:
                X = site_step(A, None, X, bra=B)
            return X.reshape(-1)

    w = v = None
    if n > _DENSE_EIG_MAX:
        from scipy.sparse.linalg import ArpackError, LinearOperator, eigs
        op = LinearOperator((n, n), dtype=complex, matvec=matvec)
        try:
            # k=2: the dominant pair, plus the runner-up the degeneracy
            # check below needs. tol=0 asks ARPACK for machine precision --
            # eta feeds normalization diagnostics compared at ~1e-10.
            # v0 fixed (not ARPACK's own random default): the dense route
            # this replaces was deterministic, and a random start would
            # make every downstream energy/normalization diagnostic vary
            # run to run. The identity is also close to the fixed point of
            # an (approximately) canonical cell, so it starts nearer the
            # answer than a random vector would.
            #
            # ncv (the Krylov subspace ARPACK restarts from) is set
            # explicitly rather than left at its default of
            # max(2*k+1, 20) = 20. A transfer matrix's spectrum is exactly
            # the clustered/near-degenerate case a 20-vector subspace
            # handles worst -- the leading eigenvalue sits at ~1 with the
            # rest crowding below it, and on a *critical* chain that
            # crowding gets arbitrarily tight as the correlation length
            # diverges. Measured on the critical Heisenberg chain, first
            # observable call (both fixed-point families): 43.3s at the
            # default versus 0.366s at ncv=40 for maxm=32, and 0.434s
            # versus 0.068s for maxm=24, with every returned value
            # unchanged to ~1e-16. Larger still (64, 96) buys nothing.
            # This is a convergence-rate knob only: ARPACK returns the same
            # eigenpairs to the same `tol` either way.
            v0 = np.eye(chi, dtype=complex).reshape(-1) / np.sqrt(chi)
            ncv = min(n, max(2 * 2 + 2, _ARPACK_NCV))
            w, v = eigs(op, k=2, which="LM", tol=0, maxiter=10000, v0=v0,
                        ncv=ncv)
            # A state of period p has p eigenvalues of the same modulus, and
            # only the positive one belongs to the density matrix. The two
            # that came can both be others.
            k = 4
            while (np.max(np.real(w)) < (1 - _PERRON_TIE_RTOL)
                   * np.max(np.abs(w)) and k <= 16 and 2 * k + 2 <= n):
                w, v = eigs(op, k=k, which="LM", tol=0, maxiter=10000, v0=v0,
                            ncv=min(n, max(2 * k + 2, _ARPACK_NCV)))
                k *= 2
        except (ArpackError, ValueError):
            # Non-convergence/too-small-for-k: fall through to the dense
            # route rather than failing the caller's whole calculation.
            w = v = None
    if w is None:
        Tmat = _compose_chain(Es).reshape(n, n)
        w, v = np.linalg.eig(Tmat if side == "right" else Tmat.T)
    # perron=True: this is a genuine fixed point, so the peripheral
    # spectrum of a period-p state is resolvable rather than ambiguous
    # (see the guard's own docstring). _dominant_eigenvalue_mixed, the
    # other caller, deliberately keeps the magnitude-only test: there
    # the per-cell factor really is |eta|^N, so two eigenvalues of
    # equal magnitude make that limit oscillate rather than converge.
    idx = _check_dominant_eigenvalue_nondegenerate(w, caller,
                                                   perron=True)[0]
    rho = v[:, idx].reshape(chi, chi)
    return rho / np.trace(rho), w[idx]


def _dominant_right_fixed_point(Es, sites=None):
    """The dominant right eigenvector of the full unit-cell transfer
    matrix T=E_0...E_{n_uc-1} (as a chi x chi density-matrix-like array,
    normalized to trace 1) and its eigenvalue -- should be close to 1 for
    a properly converged, correctly normalized (each U_list[p] isometric
    by SVD construction) infinite chain."""
    # The wraparound-bond consistency the message below reports: U_list[0]'s
    # own left bond and U_list[n_uc-1]'s own right bond are, in a truly
    # periodic MPS, the *same* bond -- but each is independently truncated
    # by its own micro-step's SVD (up to maxm, based on that cut's own
    # entanglement spectrum), so the growing algorithm's raw
    # IDMRGResult.U_list offers no guarantee they come out numerically
    # equal, even at good convergence. Confirmed directly: happens
    # intermittently for some (maxm, maxiter) combinations, not universally
    # -- raise clearly instead of letting a generic reshape error surface
    # deep inside.
    return _dominant_fixed_point(
        Es, "right", "_dominant_right_fixed_point",
        "idmrg static correlators: the converged unit cell's wraparound "
        "bond dimension is inconsistent (U_list[0]'s left bond and "
        "U_list[-1]'s right bond differ, transfer tensor shapes {}) -- "
        "try a different maxm/maxiter/etol combination for gs_energy()",
        sites=sites)


def _known_fixed_point(Es, known, side):
    """(known, eigenvalue) with trace one when the matrix `known` reproduces
    itself under the transfer of the whole cell, or None. A state in mixed
    gauge names its fixed points. With two leading eigenvalues that are equal
    to rounding (a chain that orders at T = 0, just above it) an eigensolver
    returns any mixture of two states instead."""
    if known is None:
        return None
    x = known / np.trace(known)
    y, n = x, len(Es)
    for p in (range(n - 1, -1, -1) if side == "right" else range(n)):
        y = _apply_position(Es, p, y, side)
    eta = np.trace(y)
    if np.linalg.norm(y - eta * x) > 1e-6 * abs(eta) * np.linalg.norm(x):
        return None
    return x, eta


def _guided_fixed_point(Es, guess, side, solve):
    """The fixed point that the eigensolver `solve()` gives, or the one that
    the products of the transfer with `guess` reach where the leading
    eigenvalue is degenerate, or nearly so.

    The state of the growing algorithm in an ordered phase is a superposition
    of the ordered states. Its transfer matrix has one fixed point for each of
    them, with eigenvalues equal to 1e-9 or better, and an eigensolver returns
    any combination of these, or refuses. The products keep the weights that
    the state has, which `guess` carries: the identity on the left, and the
    squared Schmidt values on the right."""
    n = len(Es)
    walk = range(n - 1, -1, -1) if side == "right" else range(n)

    def act(x):
        for p in walk:
            x = _apply_position(Es, p, x, side)
        return x

    def products(x, count, tol):
        for _ in range(count):
            y = act(x)
            eta = np.trace(y)
            y = y / eta
            step = np.linalg.norm(y - x) / np.linalg.norm(y)
            x = y
            if step <= tol:
                break
        return x, eta, step
    x, eta, step = products(guess / np.trace(guess), 100, 1e-14)
    if step <= 1e-14:
        return x, eta
    try:
        v, eta_v = solve()
    except RuntimeError:
        x, eta, step = products(x, 5000, 1e-9)
        if step > 1e-9:
            raise
        return x, eta
    d = v - x
    size = np.linalg.norm(d)
    if (size > 1e-8 * np.linalg.norm(x) and
            np.linalg.norm(act(d) - eta_v * d) < 1e-6 * abs(eta_v) * size):
        return products(x, 5000, 1e-9)[:2]
    return v, eta_v


def _all_right_fixed_points(Es, n_uc, sites=None, known=None, guess=None):
    """rho_after[p] = the fixed-point "everything strictly after site p,
    wrapping back around" density matrix, for every sublattice position --
    obtained from one dominant-eigenvector computation (the p=n_uc-1 case)
    plus n_uc-1 cheap transfer-tensor applications, rather than a fresh
    eigenproblem per position.

    `Es` is either the plain list or a `_TransferChain`; the propagation
    step goes through `_apply_position`, so a chain never materializes the
    tensor it propagates through either. `known` is the fixed point itself
    where the state names it (`_known_fixed_point`), `guess` an approximate
    one (`_guided_fixed_point`)."""
    def solve():
        return _dominant_right_fixed_point(Es, sites=sites)
    rho_full, eta = (_known_fixed_point(Es, known, "right")
                     or (solve() if guess is None else
                         _guided_fixed_point(Es, guess, "right", solve)))
    rho_after = [None] * n_uc
    rho_after[n_uc - 1] = rho_full
    cur = rho_full
    for p in range(n_uc - 1, 0, -1):
        cur = _apply_position(Es, p, cur, "right")
        cur = cur / np.trace(cur)
        rho_after[p - 1] = cur
    return rho_after, eta


def _op_transfer(sites_uc, cell, k, opname, n_uc):
    """Transfer tensor for cell position k with operator `opname` inserted
    (applied to the ket side only, as <bra|opname|ket> per site). The site
    type is looked up by k's own *sublattice*, `k % n_uc` -- these differ
    once the tiled cell is longer than the unit cell, which is exactly the
    n_uc=1 case of `_theta_cell`'s 2-site output."""
    M = sites_uc.site_type((k % n_uc) + 1).matrix(opname)
    return _op_transfer_mat(cell, k, M)


def _op_transfer_mat(cell, k, M):
    """`_op_transfer` with the per-site operator matrix supplied directly
    rather than looked up by name -- needed by `two_point_correlator`,
    whose endpoint matrices carry an extra Jordan-Wigner F factor that no
    single site-operator name corresponds to (an F-threaded endpoint, or
    the bare F of an intervening string site)."""
    A = _to_array_lpr(cell[k])
    Aop = A if M is None else M.T @ A          # 'io,lir->lor'
    return np.tensordot(Aop, np.conj(A), axes=([1], [1])).transpose(0, 2, 1, 3)


def onsite_expectation(result, opname, p):
    """<opname> at position p (0..n_cell-1) of the tiled cell of the
    converged infinite chain. The cell has two sites at n_uc=1, and a state
    of period 2 has a different value on each."""
    env = _correlator_env(result)
    M = result.sites_uc.site_type((p % result.n_uc) + 1).matrix(opname)
    A = _to_array_lpr(env.cell[p])
    return _close_expectation(
        env.l_before[p % env.n_cell],
        _apply_site_transfer(A, M, env.rho_after[p]),
        _apply_site_transfer(A, None, env.rho_after[p]))


def cell_bond_weights(result):
    """Schmidt weights at every bond of the tiled cell, bond k sitting
    between cell positions k and k+1 (the last one wraps), each sorted in
    decreasing order and normalized to sum 1.

    The weights are the eigenvalues of `conj(l) r`, with `l` the left fixed
    point before position k+1 and `r` the right one after position k, the
    same pair `_close_expectation` contracts, so they are gauge invariant:
    the canonicalization of the cell does not enter. What this is for: on
    n_uc=1 the cell has two sites, and a translation-invariant state gives
    the same spectrum on both of its bonds. iDMRG on a gapless chain at
    finite maxm can converge to a state where they differ (the S=1/2
    Heisenberg chain dimerizes, 2026-10-15 audit), and then a one-site
    observable reads only one of the two inequivalent bonds.
    `Chain::idmrg_cell_bond_weights` is the itensor_version=3 port."""
    env = _correlator_env(result)
    out = []
    for k in range(env.n_cell):
        l = env.l_before[(k + 1) % env.n_cell]
        r = env.rho_after[k]
        w = np.sort(np.real(np.linalg.eigvals(np.conj(l) @ r)))[::-1]
        out.append(w / w.sum())
    return out


def two_point_correlator(result, opname_i, p_i, opname_j, r):
    """<opname_i(site p_i) opname_j(site p_i + r)> of the converged
    infinite chain, r measured in physical sites (r=0: both operators at
    the same site, composed as opname_i then opname_j, i.e. matrix product
    M_j @ M_i in the (in,out) convention of sites/base.py -- matching how
    `_term_site_matrices`/`_classify_terms` (and, through them,
    `HTerm.resolve()`/`MultiOperator.multiply_MO()`) compose an onsite term
    built as `SxC[i]*SzC[i]`-style same-site products elsewhere in dmrgpy:
    the *last*-written factor ends up as the *left* matrix factor, since
    matrix-vector multiplication applies the rightmost/first-written factor
    to the ket first. An earlier version of this branch computed the
    opposite order (M_i @ M_j) -- silently correct only when opname_i and
    opname_j commute (every existing test only ever passed the same name
    twice, e.g. "Sz","Sz", which can't distinguish the two orders);
    confirmed wrong by direct comparison against `_term_site_matrices`'
    output for the equivalent onsite term ("Sx","Sz") on a spin-1/2 site.
    r must be >= 0; use r and swap the operator order for the mirror
    separation if r<0 is needed.

    **Fermionic operators.** When either operator is fermionic, the object
    computed is the physical fermionic correlator, i.e. the Jordan-Wigner
    string is threaded across every site strictly between the two: an
    ordinary <Cdag_i C_j> here means <Cdag_i (prod_{i<k<j} F_k) C_j>, not
    the stringless product of two bare matrices. Both the endpoint matrices
    and the decision of whether a string is open at all come from
    `_term_site_matrices` -- the very same helper `_classify_terms` uses to
    build the Hamiltonian's own multi-site terms -- so a correlator and a
    Hamiltonian term written with the same operator names cannot disagree
    about the convention (endpoint F, ordering sign, and which of the two
    sites carries the extra factor). For parity-even operators ("N", "Sz",
    "Nup", ...) that helper returns no string and no endpoint factor, and
    this reduces exactly to the plain transfer-matrix product it was before.

    A pair with odd *total* fermion parity (e.g. two Cdag's, or a single
    fermionic operator against an even one) raises from
    `_term_site_matrices`: its string can never close, so the correlator is
    not a well-defined object on an infinite chain."""
    if r < 0:
        raise ValueError("two_point_correlator: r must be >= 0")
    n_uc = result.n_uc
    env = _correlator_env(result)
    cell, n_cell = env.cell, env.n_cell

    # Endpoint matrices (F-threaded where needed), the ordering sign, and
    # whether a string is open between them -- exactly as a Hamiltonian
    # term with these two factors would be built.
    term = [1.0, [opname_i, p_i], [opname_j, p_i + r]]
    _rel, coef, mats, ferm = _term_site_matrices(term, result.sites_uc, n_uc)

    if r == 0:
        A = _to_array_lpr(cell[p_i])
        return coef * _close_expectation(
            env.l_before[p_i % n_cell],
            _apply_site_transfer(A, mats[0], env.rho_after[p_i]),
            _apply_site_transfer(A, None, env.rho_after[p_i]))

    # Positions advance through the *tiled cell* (length n_cell), while the
    # site type at each position is set by its sublattice (position % n_uc)
    # -- the two coincide unless the cell is longer than the unit cell,
    # which is exactly `_theta_cell`'s n_uc=1 case.
    #
    # The operator string is applied to the right fixed point one site at a
    # time, walking right to left, rather than composed into a single
    # transfer matrix first. Composing costs O(chi^6) per intervening site
    # (a chi^2-by-chi^2 matrix product) and then one application; this is
    # O(chi^3 d) per site (see `_apply_site_transfer`). Pure re-association
    # of the same matrix chain -- the returned number is unchanged -- but it
    # is what stops a correlator sweep from being dominated by
    # matrix-matrix products: measured on a critical Heisenberg chain at
    # maxm=24, an r=1..7 sweep went from ~68s to well under a second.
    k_j = (p_i + r) % n_cell
    x_num = env.rho_after[k_j]
    x_den = env.rho_after[k_j]
    for step in range(r, -1, -1):
        k = (p_i + step) % n_cell
        if step == r:
            M = mats[1]
        elif step == 0:
            M = mats[0]
        else:
            # An open Jordan-Wigner string puts F on this intervening site;
            # the denominator (x_den) stays the plain transfer either way --
            # it is the norm, and carries no operator content at all.
            M = (result.sites_uc.site_type((k % n_uc) + 1).matrix("F")
                 if ferm[0] else None)
        A = _to_array_lpr(cell[k])
        x_num = _apply_site_transfer(A, M, x_num)
        x_den = _apply_site_transfer(A, None, x_den)
    return coef * _close_expectation(env.l_before[p_i % n_cell], x_num, x_den)


def _dominant_eigenvalue_mixed(Es):
    """Dominant eigenvalue of the full unit-cell *mixed* transfer matrix
    T=E_0...E_{n_uc-1}, generalizing `_dominant_right_fixed_point`'s own
    eigen-solve to the case where the ket and bra tensor lists don't share
    a single common bond dimension -- exactly the case `imps_overlap` needs
    (the two states being overlapped may have been converged/truncated to
    different maxm). Unlike `_dominant_right_fixed_point`, this does not
    require T4's four legs to all share one size, only that the *ket*'s own
    wraparound bond (legs 0 and 2) and the *bra*'s own wraparound bond (legs
    1 and 3) are each individually self-consistent -- the two need not
    match each other. Returns only the eigenvalue: `imps_overlap` has no
    use for the fixed-point vector itself, unlike the correlator machinery
    that consumes `_dominant_right_fixed_point`'s own rho. Also runs the
    same degeneracy check as `_dominant_right_fixed_point`/
    `_dominant_left_fixed_point` (see
    `_check_dominant_eigenvalue_nondegenerate`'s own docstring) -- a tied
    top eigenvalue here means "which branch dominates" is not well-defined
    for the cross term either, the same underlying issue, just on the
    mixed rather than self-overlap transfer matrix. Confirmed this does
    not spuriously trip on realistic `imps_overlap` inputs: two
    independently-converged ordinary ground states' own mixed transfer
    spectra (both a genuinely orthogonal case, where the mixed matrix
    reduces to a single trivial eigenvalue with nothing to tie against,
    and a genuinely overlapping case) leave a wide margin, and
    `imps_overlap(result, apply_mpo(result, W_identity))`'s own
    gauge-comparison case (a non-trivial bond dimension, unlike the
    orthogonal case above) does too.

    Unlike the two self-overlap fixed-point solves, this one stays on the
    dense route deliberately: it asks numpy for the WHOLE spectrum of the
    composed transfer matrix, so that matrix has to exist, and a
    (chi_ket*chi_bra)^2 dense eig already dominates whatever the compose
    costs. Passing a `_TransferChain` still helps a little, since
    `_compose_chain` then walks it one position at a time instead of
    holding one materialized tensor per cell site at once."""
    T4 = _compose_chain(Es)
    chi_ket, chi_bra = T4.shape[0], T4.shape[1]
    if T4.shape != (chi_ket, chi_bra, chi_ket, chi_bra):
        raise RuntimeError(
            "idmrg imps_overlap: a state's own wraparound bond dimension "
            "is inconsistent (mixed transfer tensor shape {}) -- same "
            "failure mode _dominant_right_fixed_point already guards "
            "against for a single state, see its own comment".format(T4.shape))
    Tmat = T4.reshape(chi_ket * chi_bra, chi_ket * chi_bra)
    w = np.linalg.eigvals(Tmat)
    order = _check_dominant_eigenvalue_nondegenerate(w, "_dominant_eigenvalue_mixed")
    return w[order[0]]


def imps_overlap(result_a, result_b, normalize=True):
    """Per-unit-cell overlap <result_b|result_a> between two converged
    infinite MPS (`result_a`/`result_b`: IDMRGResult and/or PeriodicMPS, any
    combination -- both are accepted anywhere that only reads
    .sites_uc/.n_uc/.U_list, matching onsite_expectation/
    two_point_correlator's own duck typing).

    A literal <psi_b|psi_a> over an infinite chain is not, in general, a
    finite number: it factorizes into one power of the dominant *mixed*
    transfer-matrix eigenvalue eta_ab (see `_dominant_eigenvalue_mixed`)
    per unit cell, so <psi_b|psi_a> ~ eta_ab^N is 0 or infinite as N (the
    number of unit cells) -> infinity, unless |eta_ab|==1 exactly. The
    physically meaningful, always-finite quantity is instead the *per-site
    fidelity*

        eta_ab / sqrt(eta_aa * eta_bb)

    where eta_aa/eta_bb are `result_a`/`result_b`'s own self-overlap
    eigenvalues (exactly 1 for a properly left-canonical U_list -- which is
    what both idmrg_ground_state and apply_mpo always return -- but
    computed here rather than assumed, so this also works on a hand-built
    or un-normalized PeriodicMPS). This per-site fidelity has magnitude 1
    iff `result_a` and `result_b` represent the same physical state (any
    gauge, any normalization convention on the raw tensors), and magnitude
    < 1 otherwise -- a transfer-matrix Cauchy-Schwarz bound that holds
    because every U_list tensor produced by this module is isometric/
    left-canonical. This is the standard iMPS notion of state overlap
    (e.g. used for fidelity susceptibility across a phase transition, or to
    check that `apply_mpo` with an identity-equivalent operator reproduced
    the original state up to gauge -- see test_imps_overlap_* in
    tests/test_infinite_chain.py). Pass normalize=False for the raw,
    un-normalized eta_ab instead -- mainly a diagnostic, analogous to
    apply_mpo's own returned `eta` (which is exactly this function's
    would-be eta_aa, applied to apply_mpo's output against itself).

    Requires both states to share the same n_uc and, at every sublattice
    position, the same local physical dimension (same Hilbert space) --
    raises ValueError otherwise. Bond dimensions need not match between the
    two states (this is exactly why the mixed-transfer eigen-solve below
    uses `_dominant_eigenvalue_mixed`, not `_dominant_right_fixed_point`,
    which assumes a single self-consistent chi)."""
    n_uc = result_a.n_uc
    if result_b.n_uc != n_uc:
        raise ValueError(
            "imps_overlap: unit-cell size mismatch (result_a.n_uc={}, "
            "result_b.n_uc={})".format(n_uc, result_b.n_uc))
    cell_a, n_cell_a = _correlator_cell(result_a)
    cell_b, n_cell_b = _correlator_cell(result_b)
    if n_cell_a != n_cell_b:
        raise ValueError(
            "imps_overlap: the two states tile cells of different lengths "
            "({} vs {})".format(n_cell_a, n_cell_b))
    n_cell = n_cell_a
    dims_a = [_to_array_lpr(cell_a[k]).shape[1] for k in range(n_cell)]
    dims_b = [_to_array_lpr(cell_b[k]).shape[1] for k in range(n_cell)]
    if dims_a != dims_b:
        raise ValueError(
            "imps_overlap: physical dimension mismatch per sublattice "
            "(result_a={}, result_b={})".format(dims_a, dims_b))

    Es_ab = _transfer_chain(cell_a, n_cell, bra_list=cell_b)
    eta_ab = _dominant_eigenvalue_mixed(Es_ab)
    if not normalize:
        return complex(eta_ab)

    # The two self-overlap eigenvalues go through the lazy chain (no chi^4
    # tensor at all); the MIXED one above cannot, since
    # _dominant_eigenvalue_mixed composes the chain into one matrix and
    # asks numpy for its whole spectrum -- see that function's docstring.
    _, eta_aa = _dominant_right_fixed_point(_transfer_chain(cell_a, n_cell))
    _, eta_bb = _dominant_right_fixed_point(_transfer_chain(cell_b, n_cell))
    return complex(eta_ab) / np.sqrt(complex(eta_aa) * complex(eta_bb))


# == Applying a (bounded) MPO to the converged iMPS ================
#
# apply_mpo(result, W_bulk) is the infinite-chain analogue of
# mpsalgebra.applyMPO(): contract a periodic MPO onto the converged unit
# cell (grow_by_mpo), then re-canonicalize/truncate the grown bond
# dimension back down (_canonicalize_periodic) via the standard two-sided
# fixed-point procedure (Orus & Vidal, "Infinite time-evolving block
# decimation algorithm beyond unitary evolution", PRB 78, 155117 (2008)) --
# the same construction iTEBD uses after every non-unitary gate
# application, generalized here from a single-site unit cell to n_uc sites.
#
# SCOPE: W_bulk must represent a *bounded* (non-extensive) periodic
# operator -- the same tensor reused at every unit cell, with no
# unconditional "keep accumulating forever" self-loop. `_build_periodic_mpo`
# (the Hamiltonian's own automaton builder, used by idmrg_ground_state
# above) is deliberately the *other* kind: its "F" channel has an
# unconditional identity self-loop specifically so a *finite,
# boundary-terminated* growing chain can sum an unbounded number of
# repeats (see _build_periodic_mpo's own docstring). Feeding that
# Hamiltonian automaton directly into apply_mpo below -- a boundary-less
# periodic contraction -- does NOT compute "H|psi>": traced around a ring
# with no boundary projection, the accumulator channel *multiplies* itself
# every unit cell instead of *summing* (worked through by hand on a
# trivial onsite-only automaton with no bond terms: going around N times
# literally computes (Id+onsite)^N, not sum_i onsite_i). apply_mpo is
# therefore scoped to genuinely bounded/local periodic operators --
# single-site products, gates tiled once per unit cell, symmetry
# operators, and the like -- built directly (see the docstrings below) or
# via `_build_periodic_mpo` fed a Hamiltonian-shaped term list that is
# genuinely finite-range *and* has no term wrapping past one adjacent
# cell's own automaton reach; using the Hamiltonian's own full automaton
# is out of scope for this function.


def _primed_site_index(W):
    """The primed ("out") Site-tagged Index of an MPO tensor W -- mirrors
    idmrg_ground_state's own `_unprimed_site_index`, used by grow_by_mpo to
    label the still-primed physical leg of a freshly MPO-grown tensor
    before apply_mpo noPrime()s it back to a plain ket leg."""
    return next(ind for ind in W.inds if ind.hastags("Site") and ind.plev == 1)


def _local_grow(W_p, A_p):
    """W_p applied to A_p at one unit-cell site: contract the shared
    physical leg and Kronecker-merge (left(W),left(A)) and
    (right(W),right(A)) into the two output bond axes -- done via plain
    positional NumPy array manipulation (W_p's own axis order is always
    (left,phys-in,phys-out,right), A_p's is always (left,phys,right), by
    construction, see _build_periodic_mpo/_to_array_lpr) rather than
    ITensor.__mul__'s Index-identity-based matching.

    Index-identity matching would silently misbehave here whenever W_p's
    own left and right legs happen to be the *same* Index object --
    guaranteed for n_uc=1 (see _build_periodic_mpo's own docstring on its
    boundary_idx pool having only n_uc distinct Index objects, reused
    verbatim for a repeating channel type) -- exactly the same collision
    idmrg_ground_state's own `_project_channel`/`_relabel_pos` already
    have to sidestep positionally for identical reasons.

    Returns a plain (chi_W_left*chi_A_left, d, chi_W_right*chi_A_right)
    NumPy array -- the physical leg is W_p's own "out" (still primed)
    convention, grow_by_mpo noPrime()s it once the full periodic chain is
    assembled."""
    w_arr = W_p.array
    a_arr = _to_array_lpr(A_p)
    Lw, d, _d2, Rw = w_arr.shape
    La, _d3, Ra = a_arr.shape
    prod = np.einsum('lsor,msn->lmorn', w_arr, a_arr)
    return prod.reshape((Lw * La, d, Rw * Ra))


def grow_by_mpo(W_bulk, U_list, n_uc):
    """Contract MPO tensor W_bulk[p] against ket tensor U_list[p] at every
    unit-cell site (via `_local_grow`), Kronecker-merging each of the
    n_uc *cuts* (including the wraparound one, between site n_uc-1 and
    site 0) into one freshly-minted combined Link Index -- the same
    per-site "zip together, don't compress yet" construction
    mpsalgebra.py's `_apply_chain` uses for a finite chain
    (mpsalgebra.py:206-251), just over a periodic index range instead of a
    chain with two open ends.

    W_bulk[p]'s physical (unprimed) Index must be the *same* object as
    U_list[p]'s own physical Index, so `_local_grow`'s contraction lands on
    exactly that leg -- true whenever W_bulk was built by
    `_build_periodic_mpo` against the *same* sites_uc U_list's own physical
    legs came from (see apply_mpo's own docstring).

    Returns B[0..n_uc-1]: rank-3 ITensors (left Link, phys -- still primed,
    W's own "out" convention, see apply_mpo which noPrime()s it -- right
    Link), *not yet* canonicalized/truncated (see `_canonicalize_periodic`)."""
    if len(W_bulk) != n_uc or len(U_list) != n_uc:
        raise ValueError(
            "grow_by_mpo: expected {} unit-cell sites, got W_bulk={}, "
            "U_list={}".format(n_uc, len(W_bulk), len(U_list)))
    raw = [_local_grow(W_bulk[p], U_list[p]) for p in range(n_uc)]
    combined_links = [Index(raw[p].shape[0], tags="Link") for p in range(n_uc)]
    for p in range(n_uc):
        right_dim = raw[p].shape[-1]
        expected = combined_links[(p + 1) % n_uc].dim
        if right_dim != expected:
            raise RuntimeError(
                "grow_by_mpo: cut dimension mismatch at site {} (right "
                "dim {}, next site's left dim {}) -- W_bulk and U_list "
                "must both be periodic with period n_uc={}".format(
                    p, right_dim, expected, n_uc))
    B = []
    for p in range(n_uc):
        phys_out = _primed_site_index(W_bulk[p])
        left, right = combined_links[p], combined_links[(p + 1) % n_uc]
        B.append(ITensor((left, phys_out, right), raw[p]))
    return B


def _apply_transfer_from_left(E4, rho):
    """Mirror of `_apply_transfer`: contracts rho against E4's *left*
    (l,L) legs instead of its right (r,R) ones -- used to propagate a
    dominant *left* fixed point forward through a site, the mirror image
    of how `_apply_transfer` propagates a right fixed point backward."""
    # einsum('lL,lLrR->rR', rho, E4) as a vector-matrix product.
    return (rho.reshape(-1)
            @ E4.reshape(rho.shape[0] * rho.shape[1], -1)).reshape(
                E4.shape[2], E4.shape[3])


def _dominant_left_fixed_point(Es, sites=None):
    """The dominant LEFT eigenvector of the full unit-cell transfer matrix
    T=E_0...E_{n_uc-1} -- i.e. a vector rho_L with rho_L . T = eta * rho_L
    (equivalently, the right eigenvector of T's own transpose) -- at the
    *same* cut `_dominant_right_fixed_point` itself resolves (the
    wraparound bond, "before site 0"/"after site n_uc-1"). Mirrors
    `_dominant_right_fixed_point`'s own construction and
    shape-consistency check exactly, with one added transpose.

    The degeneracy check inside `_dominant_fixed_point` applies here too
    (not just relying on `_canonicalize_periodic` always calling
    `_dominant_right_fixed_point` first, see
    `_check_dominant_eigenvalue_nondegenerate`'s own docstring) -- the
    left and right problems share a spectrum, so this is the same tie
    condition, independently guarded in case a future caller reaches this
    function without going through the right-fixed-point check first."""
    return _dominant_fixed_point(
        Es, "left", "_dominant_left_fixed_point",
        "idmrg apply_mpo: the periodic unit cell's wraparound bond "
        "dimension is inconsistent (transfer tensor shapes {}) -- same "
        "failure mode _dominant_right_fixed_point already guards "
        "against, see its own comment",
        sites=sites)


def _all_left_fixed_points(Es, n_uc, sites=None, known=None, guess=None):
    """rho_before[p] = the fixed-point "everything strictly before site p,
    wrapping back around" density matrix, for every sublattice position --
    mirrors `_all_right_fixed_points`, propagating *forward* (rho_before[0]
    is the dominant left fixed point itself; rho_before[p] for p>0 comes
    from pushing it through sites 0..p-1) instead of backward.

    Also returns `scales`: `_all_right_fixed_points`' own per-step
    `cur = cur / np.trace(cur)` renormalization (needed there, and copied
    here, purely to avoid numerical blow-up/decay across many propagation
    steps) is harmless for `_all_right_fixed_points`' own callers -- the
    correlator code only ever uses one rho_after[p] at a time, and
    `_canonicalize_periodic`'s G_right[p] construction is provably
    invariant to rho_R_before[p]'s own overall scale (the S_p factor it
    divides by scales the same way, see `_canonicalize_periodic`'s own
    comment). G_left[p], by contrast, is *linear* in rho_L_before[p]'s own
    scale (no compensating S factor) -- so silently renormalizing away the
    *relative* scale between different cuts' rho_before here would corrupt
    `_canonicalize_periodic`'s left-canonicality by exactly that dropped
    per-cut ratio. Confirmed directly: for n_uc=2, this was the actual bug
    behind a 0.875/(1/0.875) Gram-matrix deviation at the two sites (their
    product is exactly 1, i.e. a real, non-unitary rescale, not numerical
    noise) that survived an unrelated (and, it turned out, inert -- see
    that function's own comment) rho_R normalization fix; n_uc=1 has no
    propagation step at all (scales=[1]) which is why it was never
    affected. `scales[p]` is the accumulated product of exactly the trace
    factors divided out through step p -- multiplying `rho_before[p]` by
    `scales[p]` undoes the renormalization exactly (by linearity of the
    transfer map, verified algebraically: if cur_normalized[p] =
    cur_natural[p]/scales[p], propagating one more (linear) step and
    renormalizing again preserves that relationship with
    scales[p+1]=scales[p]*this step's own divided-out trace)."""
    def solve():
        return _dominant_left_fixed_point(Es, sites=sites)
    rho_full, eta = (_known_fixed_point(Es, known, "left")
                     or (solve() if guess is None else
                         _guided_fixed_point(Es, guess, "left", solve)))
    rho_before = [None] * n_uc
    rho_before[0] = rho_full
    scales = [1.0] * n_uc
    cur = rho_full
    scale = 1.0
    for p in range(0, n_uc - 1):
        cur = _apply_position(Es, p, cur, "left")
        step_trace = np.trace(cur)
        cur = cur / step_trace
        scale = scale * step_trace
        scales[p + 1] = scale
        rho_before[p + 1] = cur
    return rho_before, eta, scales


def _psd_sqrt_factor(rho, rel_floor=1e-12):
    """X (k x N, k <= N) such that rho ~= X^H X (Hermitized square root
    via eigh, dropping eigenvalues at or below `rel_floor` times the
    largest one -- this covers both clipping small-negative numerical
    noise, since 0 <= rel_floor*max, and dropping small-but-positive ones)
    -- factors the dominant left/right transfer-matrix fixed points ahead
    of `_canonicalize_periodic`'s SVD-based truncation/regauging step. Not
    `svd.py`'s `eigh_truncate`: that also truncates to a caller-chosen
    cutoff/maxdim (the *final* truncation `_canonicalize_periodic` must
    only apply once, jointly, from the SVD of X @ Y, not here) and only
    returns eigenvectors, not a full sqrt factor.

    Dropping near-zero eigenvalues here (not just clipping negative ones)
    is required, not cosmetic: a raw environment fixed point can be
    enormously ill-conditioned (confirmed directly on a genuinely
    bond-growing apply_mpo case -- eigenvalues spanning ~1e-11 to ~1,
    condition number ~1e10) whenever the *raw* grown bond dimension (an
    artifact of grow_by_mpo's Kronecker product, before any truncation)
    vastly exceeds the state's actual entanglement at that cut. Keeping
    those near-singular directions in a *square*, full-rank X/Y produces
    an M_p = X_p @ Y_p whose own SVD is numerically garbage in exactly
    those directions -- confirmed directly: without this floor, a genuine
    (non-uniform-bond-dimension) grow-then-truncate case left one site's
    Gram matrix off from Identity by O(100), not a small residual, while
    the same run's *other* site (whose own environment was well-
    conditioned) was fine -- narrowing the cause to exactly this."""
    herm = (rho + rho.conj().T) / 2
    evals, evecs = np.linalg.eigh(herm)
    floor = rel_floor * evals[-1] if evals.size and evals[-1] > 0 else 0.0
    keep = evals > max(floor, 0.0)
    return np.sqrt(evals[keep])[:, None] * evecs[:, keep].conj().T


def _canonicalize_periodic(B_list, n_uc, cutoff, maxdim, weighted=False):
    """`_canonicalize_cell` without the Schmidt values."""
    return _canonicalize_cell(B_list, n_uc, cutoff, maxdim, weighted)[:2]


def _canonicalize_cell(B_list, n_uc, cutoff, maxdim, weighted=False,
                       guess=(None, None)):
    """The standard two-sided fixed-point infinite-MPS canonicalization/
    compression procedure (see this module's "Applying a (bounded) MPO"
    section docstring above for the reference). B_list: raw (generally
    non-canonical) periodic tensors, already noPrime()d, one per
    unit-cell site, n_uc cuts total (including the wraparound).

    At each cut p, factor the dominant left/right fixed points
    rho_L_before[p] = X_p^H X_p, rho_R_before[p] = Y_p Y_p^H
    (`_psd_sqrt_factor`), SVD M_p = X_p @ Y_p = U_p S_p V_p^H, truncate
    (`svd.py`'s `_truncate`), and build the *asymmetric* gauge
    G_left[p] = U_p^H X_p (no S factor at all), G_right[p] =
    Y_p V_p^H S_p^-1 (the *full* inverse, not a square root) -- inserting
    G_right[p] @ G_left[p] at cut p still resolves (up to the truncation
    just performed) the identity there (S cancels: U^H X Y V^H S^-1 =
    U^H (U S V^H) V^H S^-1 = S S^-1 = Identity_keep on the kept subspace,
    same argument as a symmetric S^-1/2 split, just redistributed), but
    -- unlike a symmetric S^-1/2 split, which produces Vidal Gamma tensors
    still needing a separate bond-weight Lambda=S layer threaded between
    them -- putting the *entire* S^-1 on one side directly produces the
    plain left-canonical form this module's IDMRGResult.U_list already
    uses (each tensor alone isometric, no separate bond-weight layer),
    with no further Lambda-absorption step needed. (Confirmed numerically
    on the identity-MPO round-trip case before committing to this
    formula: the symmetric-S^-1/2-plus-separate-Lambda-absorption
    construction a first derivation produced looked plausible by analogy
    to Vidal's canonical form but was measurably wrong -- gram matrix
    deviation from Identity ~1, not a small residual; this asymmetric
    form reproduces Identity to ~1e-14.)

    Returns (U_list_new, eta): U_list_new is left-canonical (verified
    internally, raising if it isn't within tolerance -- a real bug would
    otherwise silently corrupt every downstream correlator computation on
    the result); eta is the new state's own self-overlap transfer
    eigenvalue (a norm diagnostic -- apply_mpo does not renormalize, so
    this is not necessarily close to 1). `_canonicalize_cell` also returns
    the Schmidt values of cut 0, whose squares are the right fixed point of
    the new cell, and takes a guess (left, right) of the fixed points of the
    old one (`_guided_fixed_point`)."""
    # Lazy, for the same reason _CorrelatorEnv's own chain is: this runs
    # inside the growth loop (via _canonical_theta_cell), and materializing
    # one chi^4 tensor per cell site here was the growth loop's own
    # tracemalloc peak, measured at 519.0 MB on a 2-site cell at maxm=64
    # against 10.4 MB now, with the growth loop itself 23.9 s -> 5.2 s.
    Es = _transfer_chain(B_list, n_uc)
    rho_after, eta_R = _all_right_fixed_points(Es, n_uc, guess=guess[1])
    rho_R_before = [rho_after[(p - 1) % n_uc] for p in range(n_uc)]
    rho_L_before, eta_L, scales = _all_left_fixed_points(Es, n_uc,
                                                         guess=guess[0])

    if abs(eta_L - eta_R) > 1e-6 * max(1.0, abs(eta_R)):
        raise RuntimeError(
            "idmrg apply_mpo: dominant left/right transfer eigenvalues "
            "disagree (eta_L={}, eta_R={}) -- same transfer matrix, only "
            "the eigenvector side differs, so a mismatch signals a "
            "genuine inconsistency (e.g. a near-degenerate transfer "
            "spectrum) rather than benign numerical noise".format(eta_L, eta_R))

    # Undo _all_left_fixed_points' own per-cut renormalization -- see that
    # function's own comment for why G_left[p] (unlike G_right[p]) is not
    # invariant to it, and why this is the fix (not, as an earlier,
    # confirmed-inert attempt assumed, a mismatch between rho_L and rho_R).
    #
    # Also transpose: _apply_transfer_from_left(E4, rho)[r,R] pairs its
    # *first* input index with E4's 'l' leg (the *unconjugated*/ket copy)
    # and its second with 'L' (the conjugated/bra copy) -- see
    # _transfer_matrices' own E4 = einsum('lpr,LpR->lLrR', A, conj(A)).
    # That makes _all_left_fixed_points' own rho_before a (ket,bra)-ordered
    # matrix, the *transpose* of the usual (bra,ket) density-matrix
    # convention the isometry identity below needs (the same convention
    # rho_R_before/rho_after already use, consumed correctly as-is).
    # Confirmed directly, the hard way: an isometry-target identity derived
    # by hand (G_right[p]^H @ rho_L_before[p] @ G_right[p] == Identity_keep,
    # with rho_L_before[p] appearing via
    # sum_{b,b'} rho_L_before[0][b,b'] conj(B[b,..]) B[b',..] == rho_L_before[1])
    # checked out in the identity/algebra but the *numeric* Gram matrix of
    # the resulting tensor was still off by O(10-1000) (not the earlier
    # bugs' signatures, and unaffected by cutoff/maxdim/psd-factor-rank
    # choices) until this transpose was added -- isolated by computing
    # that same bracketed sum directly and finding it equal to
    # conj(rho_L_before[1]) (== rho_L_before[1].T for a Hermitian matrix),
    # not rho_L_before[1] itself.
    rho_L_before = [(rho_L_before[p] * scales[p]).T for p in range(n_uc)]
    if not any(np.iscomplexobj(B.array) for B in B_list):
        # a real map has a real fixed point: without the rounding of the
        # eigensolver the new tensors stay real
        rho_L_before = [np.real(rho) for rho in rho_L_before]
        rho_R_before = [np.real(rho) for rho in rho_R_before]

    G_left, G_right, weight = [None] * n_uc, [None] * n_uc, [None] * n_uc
    for p in range(n_uc):
        X_p = _psd_sqrt_factor(rho_L_before[p])
        Y_p = _psd_sqrt_factor(rho_R_before[p]).conj().T
        M_p = X_p @ Y_p
        U_p, S_p, Vh_p = np.linalg.svd(M_p, full_matrices=False)
        keep, _discarded = _truncate(S_p, cutoff, maxdim, mindim=1)
        U_p, S_p, Vh_p = U_p[:, :keep], S_p[:keep], Vh_p[:keep, :]
        G_left[p] = U_p.conj().T @ X_p
        G_right[p] = (Y_p @ Vh_p.conj().T) * (1.0 / S_p)[None, :]
        weight[p] = S_p / np.linalg.norm(S_p)

    U_list_new = []
    for p in range(n_uc):
        arr = np.einsum('ab,bpc,cd->apd', G_left[p], B_list[p].array,
                         G_right[(p + 1) % n_uc])
        left = Index(arr.shape[0], tags="Link")
        right = Index(arr.shape[2], tags="Link")
        phys = next(ind for ind in B_list[p].inds if ind.hastags("Site"))
        U_list_new.append(ITensor((left, phys, right), arr))

    for p in range(n_uc):
        arr = U_list_new[p].array
        gram = np.einsum('apc,apd->cd', arr.conj(), arr)
        ident = np.eye(gram.shape[0])
        # 1e-4, not machine precision: X_p/Y_p's own conditioning degrades
        # with how far the *raw* grown bond dimension (chi_A*chi_W, before
        # any truncation) exceeds the state's real entanglement at that
        # cut -- confirmed directly on a deliberately extreme stress case
        # (an already near-maxdim-saturated 16-dim bond grown by a
        # bond-4 gate with maxdim=None, so almost nothing is discarded):
        # a genuine, essentially unavoidable ~1e-10 condition number left
        # a ~1e-5 to 1e-3 residual depending on cutoff/maxdim, even though
        # the exact same construction reproduces Identity to ~1e-13 on
        # every less pathological case tried (n_uc in (1,2), identity and
        # unitary chi_W=1 MPOs, and this same gate at a smaller starting
        # bond dimension). 1e-4 is loose enough to absorb that, while
        # still being orders of magnitude below every *actual* bug this
        # check caught during development (deviations of 1, 50-1000s, or
        # more -- see this function's own docstring history).
        if not np.allclose(gram, ident, atol=1e-4):
            # A Schmidt value next to the floor of _psd_sqrt_factor leaves a
            # large relative deviation in directions that carry no weight.
            # The nearest isometry is then the same state to that weight.
            # Only the iMPS algebra asks for it (weighted=True): the cell
            # extraction has its raw cell to keep, which is more accurate.
            w = weight[(p + 1) % n_uc]
            w = w / w[0]
            if (weighted and np.max(np.abs(gram - ident)
                                    * np.outer(w, w)) < 1e-8):
                u, _s, vh = np.linalg.svd(arr.reshape(-1, arr.shape[2]),
                                          full_matrices=False)
                if u.shape[1] == arr.shape[2]:
                    U_list_new[p] = ITensor(U_list_new[p].inds,
                                            (u @ vh).reshape(arr.shape))
                    continue
            raise RuntimeError(
                "idmrg apply_mpo: canonicalization produced a non-left-"
                "canonical tensor at sublattice {} (max deviation from "
                "Identity: {}) -- either an input state that is not a "
                "converged fixed point (an iDMRG state stopped early on a "
                "gapless chain does this, raise maxiter) or a bug in the "
                "gauge-fixing construction".format(
                    p, np.max(np.abs(gram - ident))))

    return U_list_new, eta_R, weight[0]


class PeriodicMPS:
    """A periodic iMPS with no ground-state-specific bookkeeping -- same
    shape as IDMRGResult (sites_uc, n_uc, U_list) minus e0/converged/
    niter_done, which have no meaning for apply_mpo's output.
    `U_list` here may be longer than `n_uc`: everything downstream of a
    converged IDMRGResult tiles that result's own gauge-consistent 2-site
    cell (`_theta_cell`), which is two unit cells' worth when n_uc=1. It is
    exposed as `cell_list` as well, so `_correlator_cell` picks it up
    directly -- a PeriodicMPS's tensors always come out of
    `_canonicalize_periodic` as one self-consistent object, so unlike an
    IDMRGResult's raw `U_list` they need no separate treatment. `eta` is
    apply_mpo's own diagnostic (see `_canonicalize_periodic`'s docstring).
    `schmidt` are the Schmidt values of the outer bond, where they are known."""

    def __init__(self, sites_uc, n_uc, U_list, eta, schmidt=None):
        self.sites_uc = sites_uc
        self.n_uc = n_uc
        self.U_list = U_list
        self.cell_list = U_list
        self.eta = eta
        self.schmidt = schmidt
        if schmidt is not None:
            self.fixed_point_guess = _cell_guess(schmidt)


def apply_mpo(result, W_bulk, cutoff=1e-12, maxdim=None):
    """Apply a periodic MPO to the converged iMPS `result` (an IDMRGResult
    or PeriodicMPS), returning a new PeriodicMPS representing W|psi> up to
    (cutoff, maxdim) truncation -- the infinite-chain analogue of
    `mpsalgebra.applyMPO`. See this module's "Applying a (bounded) MPO to
    the converged iMPS" section docstring above for the *scope*
    restriction on W_bulk (bounded/local periodic operators only -- not
    the Hamiltonian's own unbounded automaton) and the algorithm
    (`grow_by_mpo` + `_canonicalize_periodic`)."""
    cell, n_cell = _correlator_cell(result)
    if len(W_bulk) != result.n_uc:
        raise ValueError(
            "apply_mpo: W_bulk must have one tensor per unit-cell site "
            "(n_uc={}), got {}".format(result.n_uc, len(W_bulk)))
    # W_bulk has period n_uc; the state's cell is a whole number of unit
    # cells long (2 when n_uc=1, see `_theta_cell`), so tile the operator to
    # match rather than making the caller know the cell length.
    W_tiled = [W_bulk[k % result.n_uc] for k in range(n_cell)]
    B = grow_by_mpo(W_tiled, cell, n_cell)
    B = [_t_noPrime(b, "Site") for b in B]
    U_list_new, eta, s = _canonicalize_cell(B, n_cell, cutoff, maxdim,
                                            weighted=True)
    return PeriodicMPS(result.sites_uc, result.n_uc, U_list_new, eta, s)


# == Summing two converged iMPS ====================================
#
# imps_sum(result_a, result_b) is the periodic-chain analogue of
# mpsalgebra.sum(): the standard, exact MPS-addition construction
# (block-diagonal in the bond space, `_periodic_direct_sum`), followed by
# the same `_canonicalize_periodic` re-gauging/truncation `apply_mpo`
# already uses. Unlike mpsalgebra.sum's finite chain -- whose two open
# ends are dimension-1, so the block-diagonal bulk construction plus a
# plain concatenation at the boundaries reproduces a literal Hilbert-space
# vector sum exactly -- a periodic chain has no open end: every cut is a
# "bulk" cut, so the direct sum is block-diagonal *everywhere*, including
# the wraparound bond.
#
# PHYSICAL SCOPE -- read before treating this as a drop-in infinite
# analogue of mpsalgebra.sum: tiled to the thermodynamic limit, a
# block-diagonal unit cell does not represent |psi_a>+|psi_b> the way the
# finite construction represents a literal vector sum. Tracing it around N
# unit cells gives eta_a^N + eta_b^N (eta_a/eta_b: result_a/result_b's own
# self-overlap transfer eigenvalues, always ~1 exactly for any
# IDMRGResult, by left-canonical SVD construction -- see
# `_local_two_site_solve`'s own comment), so:
#
# - Two branches with a genuine norm mismatch (|eta_a| != |eta_b|, only
#   possible for a hand-built or already-rescaled PeriodicMPS -- not two
#   ordinary IDMRGResults, which are always both ~1) have a well-posed,
#   non-degenerate combined transfer matrix: the smaller-norm branch is
#   exponentially suppressed as N -> infinity, so `_canonicalize_periodic`
#   correctly (not a bug -- the true infinite-volume answer) returns a
#   state numerically indistinguishable from the larger-norm branch alone.
# - Two branches with matched |eta| -- which is the *common* case, since
#   summing two separately-converged ground states (e.g. two
#   symmetry-related solutions of the same translationally-invariant
#   Hamiltonian, the most natural reason to want this operation at all)
#   always ties exactly -- produce a genuinely degenerate dominant
#   eigenspace. Representing that "cat state" (a superposition of two
#   macroscopically distinct branches) as a single injective/canonical
#   periodic MPS is not possible with the fixed-point machinery this
#   module's correlator functions rely on everywhere else, so
#   `_dominant_right_fixed_point`'s own degeneracy check (see its
#   docstring, calibrated directly against real single-state spectra)
#   reliably raises RuntimeError in this case instead of silently
#   returning an arbitrary, wrong single branch -- confirmed directly:
#   before that check existed, summing two independently-converged,
#   oppositely Sz-polarized product states (both eta=1, orthogonal)
#   silently collapsed to just one of the two branches, chosen by
#   floating-point tie-breaking noise inside np.linalg.eig, not even
#   reproducibly. Correctly representing this common, physically
#   meaningful case (e.g. via the standard thermodynamic-limit local-
#   observable identity <O> -> (<O>_a+<O>_b)/2 for two exactly orthogonal,
#   equally-weighted branches) needs correlator machinery this module
#   does not have yet -- a documented, deliberate scope limit, in the
#   same spirit as apply_mpo's own "bounded operators only" restriction
#   above, not something silently gotten wrong.


def _periodic_direct_sum(U_list_a, U_list_b, n_uc):
    """Raw (uncanonicalized) block-diagonal direct sum of two periodic
    tensor lists, one cut per unit-cell site (n_uc cuts total, including
    the wraparound) -- the periodic-chain analogue of mpsalgebra.sum's own
    per-site block-diagonal placement (mpsalgebra.py:143-203), applied at
    *every* cut instead of leaving the two end cuts as a plain
    concatenation (there is no open end here to concatenate along instead
    -- see this module's "Summing two converged iMPS" section docstring
    above for the physical meaning of this once tiled to the
    thermodynamic limit).

    U_list_a[p]/U_list_b[p] must share the same physical dimension at
    every sublattice position p (checked explicitly below, redundantly
    with `imps_sum`'s own pre-check, since this function is also called
    directly in tests/other internal code -- a mismatched physical
    dimension would otherwise silently broadcast the smaller physical
    leg across the larger one instead of raising, confirmed directly by
    hand-checking the equivalent NumPy assignment pattern). The returned
    tensor's own physical Index at position p is U_list_a[p]'s own --
    U_list_b[p]'s physical Index need not be the same object, only the
    same dimension, since this function only ever matches legs by
    position (`_to_array_lpr`), never by Index identity.

    Also requires U_list_a and U_list_b to each independently be
    consistent periodic chains (site p's own right bond dimension must
    equal site (p+1)%n_uc's own left bond dimension, within each list
    separately) -- mirrors `grow_by_mpo`'s own analogous cut-dimension
    check (this function's closest sibling in this module) rather than
    letting a mismatch surface as an opaque NumPy broadcast error deep in
    the array-assignment loop below."""
    arrs_a = [_to_array_lpr(U_list_a[p]) for p in range(n_uc)]
    arrs_b = [_to_array_lpr(U_list_b[p]) for p in range(n_uc)]
    for p in range(n_uc):
        if arrs_a[p].shape[1] != arrs_b[p].shape[1]:
            raise ValueError(
                "_periodic_direct_sum: physical dimension mismatch at "
                "sublattice {} (U_list_a={}, U_list_b={})".format(
                    p, arrs_a[p].shape[1], arrs_b[p].shape[1]))
        next_p = (p + 1) % n_uc
        if arrs_a[p].shape[2] != arrs_a[next_p].shape[0]:
            raise RuntimeError(
                "_periodic_direct_sum: U_list_a's own bond dimension is "
                "inconsistent at cut {} (site {}'s right dim {}, site "
                "{}'s left dim {}) -- U_list_a must itself be a "
                "consistent periodic chain".format(
                    p, p, arrs_a[p].shape[2], next_p, arrs_a[next_p].shape[0]))
        if arrs_b[p].shape[2] != arrs_b[next_p].shape[0]:
            raise RuntimeError(
                "_periodic_direct_sum: U_list_b's own bond dimension is "
                "inconsistent at cut {} (site {}'s right dim {}, site "
                "{}'s left dim {}) -- U_list_b must itself be a "
                "consistent periodic chain".format(
                    p, p, arrs_b[p].shape[2], next_p, arrs_b[next_p].shape[0]))
    combined_links = [Index(arrs_a[p].shape[0] + arrs_b[p].shape[0], tags="Link")
                       for p in range(n_uc)]
    out = []
    for p in range(n_uc):
        Aa, Ab = arrs_a[p], arrs_b[p]
        La, d, Ra = Aa.shape
        left, right = combined_links[p], combined_links[(p + 1) % n_uc]
        arr = np.zeros((left.dim, d, right.dim), dtype=complex)
        arr[:La, :, :Ra] = Aa
        arr[La:, :, Ra:] = Ab
        phys = next(ind for ind in U_list_a[p].inds if ind.hastags("Site"))
        out.append(ITensor((left, phys, right), arr))
    return out


def imps_sum(result_a, result_b, cutoff=1e-12, maxdim=None):
    """Direct sum of two converged infinite MPS (`result_a`/`result_b`:
    IDMRGResult and/or PeriodicMPS, any combination -- same duck typing as
    `imps_overlap`/`apply_mpo`), returning a new PeriodicMPS:
    `_periodic_direct_sum`'s raw block-diagonal construction,
    re-canonicalized/truncated via the same `_canonicalize_periodic`
    two-sided fixed-point procedure `apply_mpo` already uses. See this
    module's "Summing two converged iMPS" section docstring above for what
    this "+" actually means once tiled to the thermodynamic limit -- in
    particular, why summing two *ordinary* IDMRGResults (always
    individually normalized to eta=1) reliably raises RuntimeError rather
    than silently returning one arbitrary branch.

    Requires both states to share the same n_uc and, at every sublattice
    position, the same local physical dimension (mirrors imps_overlap's
    own check) -- raises ValueError otherwise. Bond dimensions need not
    match."""
    n_uc = result_a.n_uc
    if result_b.n_uc != n_uc:
        raise ValueError(
            "imps_sum: unit-cell size mismatch (result_a.n_uc={}, "
            "result_b.n_uc={})".format(n_uc, result_b.n_uc))
    cell_a, n_cell_a = _correlator_cell(result_a)
    cell_b, n_cell_b = _correlator_cell(result_b)
    if n_cell_a != n_cell_b:
        raise ValueError(
            "imps_sum: the two states tile cells of different lengths "
            "({} vs {})".format(n_cell_a, n_cell_b))
    n_cell = n_cell_a
    dims_a = [_to_array_lpr(cell_a[k]).shape[1] for k in range(n_cell)]
    dims_b = [_to_array_lpr(cell_b[k]).shape[1] for k in range(n_cell)]
    if dims_a != dims_b:
        raise ValueError(
            "imps_sum: physical dimension mismatch per sublattice "
            "(result_a={}, result_b={})".format(dims_a, dims_b))
    raw = _periodic_direct_sum(cell_a, cell_b, n_cell)
    U_list_new, eta, s = _canonicalize_cell(raw, n_cell, cutoff, maxdim,
                                            weighted=True)
    return PeriodicMPS(result_a.sites_uc, n_uc, U_list_new, eta, s)
