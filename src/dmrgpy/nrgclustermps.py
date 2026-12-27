"""A fermionic many-body cluster as the impurity of the NRG, with an MPS
head in place of the exact first shell (steps 2 and 3 of
docs/new_methods/impurity_cluster_nrg/mps_gpu_plan.md).

The exact route of nrgspectral (fermion_impurity_shell, impurity_poles)
takes every eigenstate of the cluster as its first shell, and cuts the
next shell, four times larger, to keep states by energy. Here the cluster
and the first nh Wilson sites are one fermionic MPS instead, solved by
DMRG in (Nf, 2Sz) sectors, and the left basis of its ground state at the
Wilson site k0 becomes the start shell of the NRG tail, as nrgmps.py does
for spin heads. So nothing of the cluster is cut by energy: the basis of
the hand-over is chosen by the entanglement of the ground state.

The chain (cluster_head_chain). A Spinful_Fermionic_Chain_Native of
no + nh sites: the no cluster orbitals first, the Wilson sites after,
with

    H = H_cluster - mu N_cluster
        + tD sum_i v_i sum_s (a^dag_{i s} f_{0 s} + h.c.)
        + sum_n eps_n n_n + sum_n t_n sum_s (f^dag_{n s} f_{n+1 s} + h.c.),

v a real coupling vector, one weight per orbital (one orbital or a real
combination is the same code), tD the hopping of
nrgspectral.bath_hopping and (eps, t) the first nh sites of the Wilson
chain. The orbital of largest |v_i| sits next to the Wilson chain unless
order= is given. The cluster comes as a function hcluster(fc, pos) that
returns H_cluster as a MultiOperator with orbital i on site pos[i]. The
fermion order is the order of the sites, cluster first.

The sectors (charge_scan). The head solves Nf = n0 - 1, n0, n0 + 1,
n0 = (cluster electrons) + nh, with 2Sz = Nf mod 2 (B = 0), at a small
bond dimension scan_maxm, and then every one of them again at maxm, from
a new random start (starts=2), and the lowest energy at maxm decides. A
sector solve at the scan bond dimension can stop in an excited state: on
the cluster M2 of mps_gpu_plan.md, 3 of 8 starts of the sector Nf = 17
at maxm 32 on v3, and 1 of 8 on "python", stopped 7e-3 above its lowest
state, where the two other sectors are 3.4e-3 and 4.1e-3 above it. That
state has mixed spin (<S^2> = 1.71 in a sector whose lowest state is a
doublet) and lies one particle-hole pair of the free levels of the
Wilson sites of the head (7.4e-3) above the lowest one. The truncation
holds it: at maxm 64 none of 8 starts stopped there on either backend,
and a sweep at maxm 64 from such a state comes down to the lowest one.
So the scan at maxm 32 cannot decide alone, and the solves at maxm do.
The state is promoted to dense indices, so that its left bases are
graded.

The hand-over (handover_shell). At bond p = no + k0 the block is the
cluster plus the Wilson sites 0..k0. Every operator of the start shell is
a block matrix of the backend's own MPO in the hand-over basis
(nrgmps.Export.block_matrix), so the fermion signs are those of the
backend and are not rebuilt here: the block Hamiltonian, f_{p s} of the
last block site, and the tip operators a^dag_{u up} of any cluster
orbital u, with its Jordan-Wigner string inside the block. The labels
are (Q, 2Sz), Q the charge of the whole block, whose parity is the
Jordan-Wigner sign of the next site. The anticommutator of a tip is the
identity, so the sum rule of each tip is 1 and the part of a^dag_u|GS>
outside the hand-over basis is missing from the poles: sum_rule - total.
Three bases (basis=):

- "plain": the graded left basis of the ground state, chi <= maxm.
- "joined": that and the left basis of the flipped partner R|GS>,
  R = exp(-i pi S^y_tot) (nrgmps._joined_basis), for every 2Sz. A
  truncated head with 2Sz = 0 is not an eigenstate of R, so two starts
  of one sector can give |GS> and R|GS>, whose plain bases hand over the
  up and the down spectrum: on the dimer of the tests at maxm 32 the
  plain basis gave two curves 4.3e-2 of the peak apart, 0.26 and 0.33 of
  the peak off the exact route, and the joined one 0.156 on v3 and 0.163
  to 0.164 on "python" (audit_2026_12_13). It adds the flipped
  directions that lie at least JOIN_TOL outside the span, so their number
  can follow the truncation: at maxm 64 v3 joins none and "python" 3 to
  17.
- "enriched": the union of the left bases of the state and its partner
  with a^dag_{u s}|l> and a_{u s}|l> for every tip orbital u and both
  spins, orthonormalized through their Gram matrix and cut at tol^2 of
  its largest eigenvalue. It holds a^dag_u|GS> and a_u|GS> exactly, so
  the sum rule of each tip is complete in the tail at T = 0 as far as
  the ground state of the tail is the head state: to 2e-14 on an exact
  head, and 1 - 5.4e-6 on a head at maxm 24 of a chain whose exact state
  needs 64 (tests/test_nrgclustermps.py).

states= adds the ground states of further sectors to the union (with
their partners for "joined" and "enriched"), for a second sector within
a few T of the lowest one. In tail_poles and head_tail_poles the default
states="auto" takes, at T > 0, the ground states of the other sectors of
the charge scan, solved at the full maxm (scan_states, the author's pick
of 2026-12-11), and none at T = 0, where the head is a ground state and
the basis a T = 0 choice. The union is checked only on small heads
(tests/test_nrgclustermps.py), not on the cluster of the plan where two
sectors compete (its measurement M3).

The multiplet of a head (su2=, the author's pick of 2026-12-11). The
head is solved at 2Sz = Nf mod 2, so a triplet is found as |1, 0> and a
quartet as |3/2, 1/2>. Under truncation the left basis of that one
member does not hold the left bases of the others, so the tail
represents them worse and splits the multiplet, which acts on the
moment like an anisotropy. With su2="auto" (default) or True the union
also holds the left bases of (S^+)^k|GS>, k = 1 .. S - M0, normalized
(multiplet_members); the flip images the union adds give the members of
negative M. S^+|GS> is built exactly, the MPO of S^+_tot applied to the
left tensors of the state, and its bonds are cut to the Schmidt values
above sqrt(MEMBER_CUT) of the largest one by an SVD sweep, so that the
member basis is the support of the state and has definite charges.
<S^2> = ||S^+|GS>||^2 + M0(M0 + 1) and S is the allowed value nearest to
it. A truncated head mixes in other multiplets with a weight of the
order of its discarded weight, which moves <S^2> by that weight times
the distance to the admixed value, 2S + 2 for the nearest one. The
measure is therefore mixing = |<S^2> - S(S+1)|/(2S + 2) (over 2S when
<S^2> is below S(S+1) and S - 1 is allowed), the weight of the
neighbouring multiplet that gives this <S^2>. For S = |M0| every other
multiplet the state can hold has a larger spin, and mixing is an upper
bound of the weight outside the multiplet. The number of members is
S - M0 of the rounded S and is never read off a norm, so the
contamination of a doublet builds no member, whatever ||S^+|GS>|| is.
Inside a member of a head of S >= 1 the contamination is kept, since
its weight is far above MEMBER_CUT: it adds vectors of the charges of
the member to the union, and takes none away. There are two warnings.
When members are built they are approximate above mixing = SU2_TOL =
1e-3, the per mille level, and the warning names maxm. When none is
built the basis is the one of su2=False bit for bit, and the truncation
of the head is reported by its own checks; the only thing this step can
get wrong is S, so it warns when <S^2> is more than half way from
S(S+1) to the boundary of the rounding (S + 3/4 above it, a mixing of
about 0.2), and is silent below. A head of S <= 1/2 at M0 = 0 or 1/2
has no member: "auto" and True give the same basis, and True only says
that it was asked for.
At T > 0 every state of states of S >= 1 gets its own members. The
plain basis is the one left open under R = exp(-i pi S^y_tot), itself a
rotation of SU(2), and members without their flip images would favour
one sign of M, the split this closure removes: so su2=True raises with
the plain basis, and "auto" leaves it as it is. On a truncated head the
union is closed under R exactly, but under SU(2) only to the extent the
head is an eigenstate of S^2 and to the cut of the Gram matrix; on an
exact head it is closed, since the sum over M of the reduced density
matrices of the members commutes with the block spin.

The head poles (head_tail_poles). With the joined basis the tail holds
only part of the sum rule of a tip, and the curve above the hand-over
scale comes from TASK on the head state (tip_task_poles: a^dag_{u s}
and a_{u s} of both spins, averaged as the tail averages its partner
sectors), joined with the tail by nrgmps.join_share, join="fade" by
default: the route of nrgmps.head_tail_poles for spin heads, and the
author's pick of 2026-12-11 for the cluster.

nrgspectral is real (it transposes, it never conjugates), so the cluster
Hamiltonian must be real: a cluster with complex coefficients is refused
and has to be brought to its real gauge first (section "The real gauge"
of docs/new_methods/impurity_cluster_nrg/README.md). A real H gives a
real state on "python", and nrgmps.real_gauge makes the v3 state real.

The spin flip of the cluster. The route assumes B = 0: the charge scan
holds 2Sz = Nf mod 2 >= 0 only, a negative 2Sz is refused, the head
chain records B_imp = 0 and the tail averages (Q, 2Sz) with (Q, -2Sz).
A Zeeman field on the cluster breaks all of this without a warning (a
higher member of the head, flip averaged). So cluster_head_chain refuses
a cluster Hamiltonian H that does not keep R = exp(-i pi S^y_tot)
(c_up -> c_dn, c_dn -> -c_up): R H R^dag is built term by term, and the
two are compared symbolically, which proves the ordinary clusters
(hoppings, U, pair hopping, Hund coupling). That proof is one-sided, so
when it does not close, the root mean square of the eigenvalues of
H - R H R^dag is computed from the MPO of the session's builder, and
above FLIP_TOL of the largest coefficient of H the cluster is refused.
A cluster that keeps the flip and breaks SU(2) (an XXZ or Ising
coupling) is not refused.
"""

import copy
import numbers
import warnings

import numpy as np

from . import nrgmps, nrgspectral
from .multioperator import MultiOperator

VERSIONS = ("python", 3, "julia_live") # the backends with conserved sectors; the
# head of julia_live is solved on "python" (_resolve_version)
BASES = ("plain", "joined", "enriched")
DEFAULT_BASIS = "joined" # the author's pick of 2026-12-11 (mps_gpu_plan.md
# section 11, pick 2), with TASK on the head above w_join (head_tail_poles)
ENRICH_TOL = 1e-3 # the Gram matrix of a union is cut at ENRICH_TOL^2 of its
# largest eigenvalue, as in the prototype of the plan
UNION_GRADE_TOL = 1e-6 # the labels of a union are integers to this
SCAN_MAXM = 32 # the bond dimension of the charge scan
SCAN_EXTEND = 3 # the most sectors a charge scan adds beyond its first span
SCAN_STARTS = 2 # the solves of every sector of the charge scan, each from a
# new random start: the first at the scan bond dimension, the others at the
# maxm of the head. Measured on the cluster M2 (module docstring): 4 of 16
# starts of its lowest sector stopped high at maxm 32 and none of 16 at maxm
# 64, so one solve at the maxm of the head is what decides, and 2 is enough
# there. <S^2> of a scan state is not read as a sign of a miss: the scan
# states of the two even sectors of M2 have <S^2> = 0.98 at maxm 32 with
# the right energy (0.002 at maxm 64), so it would flag two sectors of
# three there, and it costs a vev of L^2 terms inside the sector per solve
SCAN_RETRIES = 2 # more solves of a sector at the maxm of the head when
# every one of them stopped above the energy of its scan
START_TOL = 1e-7 # two solves of a sector differ when their energies are
# further apart than this, relative to max(1, |E|)
FLIP_TOL = 1e-6 # the exact check of the spin flip refuses a cluster whose
# H - R H R^dag has eigenvalues of root mean square above this, relative to
# the largest coefficient: the MPO builder of v3 rounds an exactly
# symmetric difference to 4.9e-9 there, and a field below this is far
# below the gaps of the head sectors that the route resolves
REAL_TOL = 1e-12 # a coefficient of H_cluster is real to this, relative
SECTOR_TIE = 1e-12 # a sector is lower when below the best by this, relative
E0_TOL = 1e-7 # TASK reads the state of the head: its energy equals the
# head energy to this, relative to max(|E0|, |tD|), or the session re-solved


def _hop(fc, a, b):
    return (fc.Cdagup[a]*fc.Cup[b] + fc.Cdagdn[a]*fc.Cdn[b]
            + fc.Cdagup[b]*fc.Cup[a] + fc.Cdagdn[b]*fc.Cdn[a])


def _check_version(itensor_version):
    """A backend without this route (v2) raises
    NotImplementedError, the refusal of a "no" cell of the capability
    table (capabilities.REFUSAL)."""
    if itensor_version not in VERSIONS:
        raise NotImplementedError("nrgclustermps needs conserved sectors: "
                         "itensor_version=\"python\", 3 or "
                         "\"julia_live\", got %r"
                         % (itensor_version,))


def _resolve_version(itensor_version):
    """The backend of a head chain: None is cppext.default_backend(), and
    3 without its compiled extension and "julia_live" fall back to
    "python" with a warning (the hand-over needs a session)."""
    from . import cppext
    if itensor_version is None:
        itensor_version = cppext.default_backend()
    _check_version(itensor_version)
    if itensor_version == "julia_live":
        warnings.warn("nrgclustermps: the head of itensor_version="
                      "\"julia_live\" runs on itensor_version=\"python\"",
                      UserWarning, stacklevel=3)
        itensor_version = "python"
    if itensor_version == 3 and not cppext.available(3):
        warnings.warn("nrgclustermps: the itensor_version=3 extension is not "
                      "compiled, so the head runs on itensor_version="
                      "\"python\"", RuntimeWarning, stacklevel=3)
        itensor_version = "python"
    return itensor_version


def _check_cluster(h, no, fc=None):
    """Raise unless h acts on the cluster sites 0..no-1 only and has real
    coefficients in its canonical form, and, with the head chain fc, unless
    h keeps the spin flip R = exp(-i pi S^y_tot) (_check_flip): the route
    assumes B = 0 (module docstring, "The spin flip of the cluster")."""
    if isinstance(h, numbers.Number):
        if h != 0:
            raise ValueError("hcluster must return a MultiOperator, got the "
                             "number %r" % (h,))
        return None
    hs = h.simplify()
    # the scale of the checks leaves out the constant of H, its own flip
    # image (a core energy or U/4 would otherwise loosen both bounds)
    cmax = max([abs(term[0]) for term in hs.op
                if not all(f[0] == "Id" for f in term[1:])], default=0.0)
    for term in hs.op:
        if abs(np.imag(term[0])) > REAL_TOL*max(cmax, 1e-300):
            raise ValueError("the cluster Hamiltonian has a complex "
                             "coefficient (%r): nrgspectral is real, so bring "
                             "the cluster to its real gauge first, see the "
                             "section \"The real gauge\" of "
                             "docs/new_methods/impurity_cluster_nrg/README.md"
                             % (term[0],))
        for f in term[1:]:
            if not 0 <= f[1] < no:
                raise ValueError("the cluster Hamiltonian acts on site %d, "
                                 "outside the cluster sites 0..%d"
                                 % (f[1], no - 1))
    if fc is not None and hs.op:
        _check_flip(hs, cmax, fc)
    return h


# R = exp(-i pi S^y) on a native spinful site, factor by factor: R c_up R^dag
# = c_dn, R c_dn R^dag = -c_up, the daggers alike, N_up <-> N_dn, and the
# spin rotated by pi about y (S^x, S^z -> -S^x, -S^z)
_FLIP = {"Cup": ("Cdn", 1.0), "Cdn": ("Cup", -1.0),
         "Cdagup": ("Cdagdn", 1.0), "Cdagdn": ("Cdagup", -1.0),
         "Nup": ("Ndn", 1.0), "Ndn": ("Nup", 1.0), "Id": ("Id", 1.0),
         "Ntot": ("Ntot", 1.0), "Sx": ("Sx", -1.0), "Sy": ("Sy", 1.0),
         "Sz": ("Sz", -1.0)}
_UP = frozenset(("Cup", "Cdagup", "Nup")) # the factors of one spin
_DN = frozenset(("Cdn", "Cdagdn", "Ndn"))
_ODD = frozenset(("Cup", "Cdagup", "Cdn", "Cdagdn"))


def _flipped(hs):
    """R hs R^dag for an operator hs on native spinful sites, term by term
    with _FLIP (new term lists, hs is not changed), or None when a factor
    has a name _FLIP does not know."""
    out = MultiOperator.__new__(MultiOperator)
    out.name = hs.name
    out.op = []
    for term in hs.op:
        c, new = term[0], []
        for f in term[1:]:
            if f[0] not in _FLIP:
                return None
            name, sign = _FLIP[f[0]]
            c = c*sign
            new.append([name, f[1]])
        out.op.append([c] + new)
    out.i = len(out.op) - 1
    return out


def _spin_ordered(hs):
    """{signature: coefficient} of an operator in canonical form (factors
    sorted by site), with the factors of each site put up before down: two
    neighbouring factors of one site and of opposite spins are exchanged,
    with a sign when both are fermionic (c_{i up} and c_{i dn}
    anticommute; N_{i up} commutes with both c_{i dn} and N_{i dn}).
    Factors of one spin keep their order, and a factor of no spin (Sx,
    Id) is not moved past. It collects two spellings of one term that the
    canonical form leaves apart, such as the flip image of the pair
    hopping, whose factors of one site come in the other order."""
    out = {}
    for term in hs.op:
        c, fs = term[0], [list(f) for f in term[1:]]
        moved = True
        while moved:
            moved = False
            for j in range(len(fs) - 1):
                a, b = fs[j], fs[j + 1]
                if a[1] == b[1] and a[0] in _DN and b[0] in _UP:
                    fs[j], fs[j + 1] = b, a
                    if a[0] in _ODD and b[0] in _ODD:
                        c = -c
                    moved = True
        key = tuple((f[0], f[1]) for f in fs)
        out[key] = out.get(key, 0.0) + c
    return out


def _hs_rms(fc, op):
    """sqrt(Tr(op^dag op)/dim) of the operator op on the chain fc, from the
    MPO arrays of the session's own builder (no state needed, as
    nrgmps.lost_wilson_bonds reads them): the root mean square of its
    eigenvalues for a Hermitian op, exactly zero for the zero operator up
    to the rounding of the build."""
    from .pyitensor import task
    s = fc._session
    terms = op.to_terms()
    if fc.itensor_version == "python":
        W = task.mpo_arrays(s._mpo(terms))
    elif fc.itensor_version == 3:
        W = s.mpo_site_arrays(s.build_operator(terms))
    else:
        raise NotImplementedError("the spin flip check needs itensor_version="
                                  "\"python\" or 3, got %r"
                                  % (fc.itensor_version,))
    env = np.ones((1, 1))
    for w in W:
        w = np.asarray(w)
        x = np.tensordot(env, np.conj(w), axes=(0, 0)) # a', s, t, b
        env = np.tensordot(x, w, axes=([0, 1, 2], [0, 1, 2]))/w.shape[1]
    return float(np.sqrt(max(float(np.real(env[0, 0])), 0.0)))


def _check_flip(hs, cmax, fc):
    """Raise ValueError unless the cluster Hamiltonian hs (canonical form,
    largest coefficient cmax) keeps the spin flip R = exp(-i pi S^y_tot)
    of the head chain fc. The proof is symbolic first: R hs R^dag term by
    term (_flipped), and both put in one spelling (_spin_ordered); equal
    coefficients to REAL_TOL cmax prove it. That proof is one-sided, as
    the canonical form is, so when it does not close the difference is
    decided exactly: the root mean square of the eigenvalues of
    hs - R hs R^dag (_hs_rms, from the MPO of the session's builder), and
    above FLIP_TOL cmax the cluster is refused (that builder rounds). A name _FLIP does not know,
    or an exact check that fails to run, leaves the question open: the
    cluster is accepted with a RuntimeWarning, never refused."""
    import warnings
    rs = _flipped(hs)
    if rs is None:
        names = sorted({f[0] for term in hs.op for f in term[1:]
                        if f[0] not in _FLIP})
        warnings.warn("cluster_head_chain: the spin flip of the cluster "
                      "Hamiltonian is not checked, since it names %s, which "
                      "the check does not know; this route assumes the "
                      "cluster has no magnetic field" % ", ".join(names),
                      RuntimeWarning, stacklevel=4)
        return
    a, b = _spin_ordered(hs), _spin_ordered(rs.simplify())
    tol = REAL_TOL*max(cmax, 1e-300)
    if all(abs(a.get(k, 0.0) - b.get(k, 0.0)) <= tol for k in set(a) | set(b)):
        return # proven
    d = (hs - rs).simplify() # a constant is its own image and cancels
    try:
        dmax = max([abs(term[0]) for term in d.op], default=0.0)
        rms = dmax*_hs_rms(fc, d*(1.0/dmax)) if dmax > 0.0 else 0.0
    except Exception as err: # not decided: accepted, and said so
        warnings.warn("cluster_head_chain: the spin flip of the cluster "
                      "Hamiltonian could not be checked (%s: %s); this route "
                      "assumes the cluster has no magnetic field"
                      % (type(err).__name__, err), RuntimeWarning,
                      stacklevel=4)
        return
    if rms > FLIP_TOL*max(cmax, 1e-300):
        raise ValueError("the cluster Hamiltonian does not keep the spin flip "
                         "R = exp(-i pi S^y_tot) (c_up -> c_dn, c_dn -> "
                         "-c_up): H - R H R^dag has eigenvalues of root mean "
                         "square %.3g, %.3g of its largest coefficient. A "
                         "magnetic field on the cluster (a Zeeman term "
                         "h (n_up - n_dn)) does this, and the route assumes "
                         "B = 0: the charge scan holds 2Sz >= 0 only and the "
                         "tail averages (Q, 2Sz) with (Q, -2Sz), so it would "
                         "return another member, flip averaged, without a "
                         "warning. Take the field out of the cluster"
                         % (rms, rms/max(cmax, 1e-300)))


def cluster_from_operator(h):
    """hcluster(fc, pos) of a cluster Hamiltonian given as an operator:
    h is a Spinful_Fermionic_Chain_Native of the no cluster orbitals with
    its Hamiltonian set, or a MultiOperator built on such a chain (orbital
    i on site i). The returned function moves every factor of every term
    from site i to site pos[i] of the head chain, which has the same site
    type, so the operator names carry over unchanged. A chain of another
    class (Spinful_Fermionic_Chain has two sites per orbital) is refused;
    a MultiOperator from one is caught by cluster_head_chain, since its
    sites run past the cluster."""
    from . import fermionchain
    from .multioperator import MultiOperator
    if isinstance(h, fermionchain.Spinful_Fermionic_Chain_Native):
        if h.hamiltonian is None:
            raise ValueError("the cluster chain has no Hamiltonian; call "
                             "set_hamiltonian first")
        h = h.hamiltonian
    elif isinstance(h, fermionchain.Many_Body_Chain):
        raise ValueError("the cluster must be a Spinful_Fermionic_Chain_"
                         "Native (one site per spinful orbital), got %s"
                         % type(h).__name__)
    if not isinstance(h, MultiOperator):
        raise TypeError("hcluster must be a function hcluster(fc, pos), a "
                        "Spinful_Fermionic_Chain_Native or a MultiOperator, "
                        "got %s" % type(h).__name__)
    terms = [list(term) for term in h.op]

    def hcluster(fc, pos):
        out = MultiOperator.__new__(MultiOperator)
        out.name = h.name
        out.op = []
        for term in terms:
            new = [term[0]]
            for f in term[1:]:
                if not 0 <= f[1] < len(pos):
                    # left as it is, for _check_cluster to refuse
                    new.append([f[0], f[1]])
                else:
                    new.append([f[0], pos[f[1]]])
            out.op.append(new)
        out.i = len(out.op) - 1
        return out
    return hcluster


def _as_hcluster(hcluster):
    """The function form of every accepted cluster input."""
    if callable(hcluster) and not hasattr(hcluster, "op"):
        return hcluster
    return cluster_from_operator(hcluster)


def graph_order(h, v):
    """The order of the orbitals on the sites of the head (order[j] is the
    orbital on site j) for the cluster Hamiltonian h, a MultiOperator with
    orbital i on site i, and the coupling vector v. The orbitals keep a
    linear order, the order of their index or its reverse, with the
    orbital of largest |v_i| moved to site no - 1, next to the Wilson
    chain; of the two, the one whose bath orbital has the orbitals it
    shares a term with on the nearer sites (the smaller sum of their
    distances to site no - 1; the order of the index on a tie). A term of
    zero coefficient shares nothing, and cluster_head_chain passes the
    canonical form (MultiOperator.simplify), where terms that cancel are
    gone too, so a Jp or JH of 0 written into the cluster does not set
    the order. A chain
    coupled at its end is then in order up to the bath orbital, where the
    index order made the hoppings of that orbital cross up to no - 2
    bonds. Measured over three starts each at maxm 128 (2026-12-12): with
    the bath on the end orbital, the head of 10 orbitals has a truncation
    error 20 times smaller (3e-6 against 5e-5) and the head of 20
    orbitals is 5.7e-3 lower in energy than the lowest start of the index
    order, and lower than the index order at maxm 256; with the bath on
    an interior orbital the two orders agree within the spread of the
    starts (5e-3 at 20 orbitals). A fold of the chain around its bath orbital (every hopping
    within two bonds) was measured and is not used: on 20 orbitals with
    the bath in the middle its head was 5e-2 higher in energy at maxm
    128, since every cut of the fold holds the entanglement of both arms
    (2026-12-12)."""
    v = np.asarray(v, dtype=float).ravel()
    no = len(v)
    u = int(np.argmax(np.abs(v)))
    nb = set()
    for term in h.op:
        if term[0] == 0:
            continue # a term of zero coefficient joins nothing
        # an identity factor (a constant times "Id" on some site, as the
        # normal ordering of an interaction leaves it) joins nothing
        sites = {f[1] for f in term[1:] if 0 <= f[1] < no and f[0] != "Id"}
        if u in sites:
            nb |= sites - {u}

    def cost(order):
        pos = {o: k for k, o in enumerate(order)}
        return sum(no - 1 - pos[i] for i in nb)

    fwd = [i for i in range(no) if i != u] + [u]
    rev = [i for i in range(no - 1, -1, -1) if i != u] + [u]
    return rev if cost(rev) < cost(fwd) else fwd


def cluster_head_chain(hcluster, v, tD, eps, t, mu=0.0, order=None,
                       itensor_version=None, maxm=128, nsweeps=20,
                       cutoff=1e-12):
    """The head chain of a cluster of no = len(v) spinful orbitals
    coupled to the first nh = len(eps) sites of a Wilson chain (module
    docstring): a Spinful_Fermionic_Chain_Native of no + nh sites, the
    cluster on sites 0..no-1, the Wilson site k on site no + k.

    hcluster(fc, pos) returns the cluster Hamiltonian as a MultiOperator
    on fc with orbital i on site pos[i]; it must be real (module
    docstring), act on the cluster sites only and keep the spin flip
    R = exp(-i pi S^y_tot) (module docstring, "The spin flip of the
    cluster"): a Zeeman field is refused with a ValueError before any
    solve, an anisotropic cluster that keeps the flip is not. hcluster
    can also be a
    Spinful_Fermionic_Chain_Native of the no orbitals with its
    Hamiltonian set, or a MultiOperator built on one
    (cluster_from_operator). v: the real coupling
    vector, one weight per orbital. tD: the hopping of d = sum_i v_i a_i
    to the Wilson site 0. eps: the nh onsite energies, t: the nh - 1
    hoppings between the Wilson sites of the head. mu is subtracted as
    -mu N_cluster. order: the orbitals in the order of the sites (order[j]
    is the orbital on site j, a list, a tuple or a NumPy array); by
    default (None, or "graph") the orbital
    of largest |v_i| is on site no - 1, next to the Wilson chain, and the
    others keep the order of their index or its reverse, whichever puts
    the orbitals the bath orbital shares a term with nearer to it
    (graph_order). order="index" is the order of the index alone, the
    default before 2026-12-12. maxm, nsweeps and cutoff are the DMRG settings of the chain.

    The chain stores what the hand-over reads: impurity (the cluster
    sites), wilson (the Wilson sites), wilson_chain = (eps, t), tD, v,
    mu, orbital_pos (the site of each orbital), n_orbitals and B_imp = 0."""
    itensor_version = _resolve_version(itensor_version)
    from . import fermionchain
    v = np.asarray(v)
    if np.iscomplexobj(v):
        if np.any(np.imag(v) != 0.0):
            raise ValueError("the coupling vector v must be real (the real "
                             "gauge of the cluster), got %r" % (v,))
        v = np.real(v)
    v = np.asarray(v, dtype=float).ravel()
    no = len(v)
    if no < 1:
        raise ValueError("v needs one weight per cluster orbital")
    if not np.any(v != 0.0) or tD == 0.0:
        raise ValueError("the cluster is not coupled to the bath: the "
                         "coupling vector v is zero or tD = 0")
    eps = np.asarray(eps, dtype=float).ravel()
    t = np.asarray(t, dtype=float).ravel()
    nh = len(eps)
    if nh < 2 or len(t) != nh - 1:
        raise ValueError("the head needs at least 2 Wilson sites, with nh "
                         "energies and nh - 1 hoppings; got %d and %d"
                         % (nh, len(t)))
    if isinstance(order, str) and order not in ("graph", "index"):
        raise ValueError("order must be None, \"graph\", \"index\" or a "
                         "permutation of the orbitals, got %r" % (order,))
    # a string is compared with a string only, so that a NumPy permutation
    # is taken as a list is
    if isinstance(order, str) and order == "index":
        u = int(np.argmax(np.abs(v)))
        order = [i for i in range(no) if i != u] + [u]
    elif order is None or (isinstance(order, str) and order == "graph"):
        fc0 = fermionchain.Spinful_Fermionic_Chain_Native(
            no + nh, itensor_version=itensor_version)
        h0 = _check_cluster(_as_hcluster(hcluster)(fc0, list(range(no))), no)
        # the order is read off the canonical form, where a term of zero
        # coefficient (a Jp or JH of 0 written into the cluster) is gone;
        # the H of the chain below is the operator as given
        h0 = MultiOperator() if h0 is None else h0.simplify()
        order = graph_order(h0, v)
    order = [int(i) for i in order]
    if sorted(order) != list(range(no)):
        raise ValueError("order must be a permutation of the %d orbitals, "
                         "got %r" % (no, order))
    pos = [0]*no
    for site, i in enumerate(order):
        pos[i] = site
    fc = fermionchain.Spinful_Fermionic_Chain_Native(
        no + nh, itensor_version=itensor_version)
    # the spin flip is checked here, on the chain of the head, before any
    # solve (a Zeeman field is refused)
    hc = _check_cluster(_as_hcluster(hcluster)(fc, list(pos)), no, fc)
    h = 0 if hc is None else hc
    if mu != 0.0:
        for i in range(no):
            h = h - mu*(fc.Nup[i] + fc.Ndn[i])
    for i in range(no):
        if v[i] != 0.0:
            h = h + tD*v[i]*_hop(fc, pos[i], no)
    for m in range(nh):
        if eps[m] != 0.0:
            h = h + eps[m]*(fc.Nup[no + m] + fc.Ndn[no + m])
        if m < nh - 1:
            h = h + t[m]*_hop(fc, no + m, no + m + 1)
    fc.set_hamiltonian(h)
    fc.impurity = list(range(no))
    fc.wilson = list(range(no, no + nh))
    fc.wilson_chain = (eps.copy(), t.copy())
    fc.tD, fc.v, fc.mu = float(tD), v.copy(), float(mu)
    fc.orbital_pos = list(pos)
    fc.n_orbitals = no
    fc.B_imp = 0.0
    fc.maxm, fc.nsweeps, fc.cutoff = maxm, nsweeps, cutoff
    return fc


def sector_state(fc, Nf, Sz=None, maxm=None, nsweeps=None):
    """A copy of the head chain fc solved by DMRG in the sector (Nf
    electrons, 2S^z = Sz, default Nf mod 2) at maxm and nsweeps (default
    those of fc), promoted to dense indices so that its left bases are
    graded. Returns (chain, E0); the chain records head_sector,
    head_energy, head_sweeps (the sweep record of the solve, one dict per
    sweep with energy, emin, emax, truncerr and maxdim, read from the
    session before the promotion; None when the session keeps none),
    head_source, a copy of fc before the solve, and head_sector_wf, the
    solved state as it was in the sector, before the promotion (an MPS on
    the charge-carrying site indices of the session of the solve). From
    the last two the certificate basis_change of head_tail_poles solves
    the same sector again at maxm//2, warm from this state
    (_half_state)."""
    from .mpsjulialive.twin import session_chain
    fc = session_chain(fc, "The DMRG head of the NRG")
    _check_version(fc.itensor_version)
    if Sz is None:
        Sz = Nf % 2
    if (Nf - Sz) % 2:
        raise ValueError("Nf and 2Sz must have the same parity, got %r and %r"
                         % (Nf, Sz))
    return _solve_sector(_source_copy(fc), Nf, Sz, maxm=maxm, nsweeps=nsweeps)


def _solve_sector(src, Nf, Sz, maxm=None, nsweeps=None, start=None):
    """The solve of sector_state on a copy of the source chain src (a
    chain without head states, _source_copy), which the result keeps as
    head_source. start: None for a solve from a random start, or a head
    state of the same sector and source (a chain of sector_state) whose
    head_sector_wf is the start, put on the sector sites of the new
    session and cut to the new maxm by an SVD sweep (the session's
    rebase_sector_mps), then swept nsweeps times from there
    (set_initial_wf_guess). Returns (chain, E0) as sector_state."""
    c = copy.deepcopy(src)
    c.head_source = src
    if maxm is not None:
        c.maxm = maxm
    if nsweeps is not None:
        c.nsweeps = nsweeps
    c.set_conserved_sector(Nf=int(Nf), Sz=int(Sz))
    if start is not None:
        from . import mps
        kept = start.head_sector_wf
        handle = c._session.rebase_sector_mps(kept.cpp_handle, int(c.maxm))
        c.set_initial_wf_guess(mps.MPS(c, cpp_handle=handle))
    e0 = float(np.real(c.gs_energy()))
    # the truncation of the solve, for the real gauge of the hand-over:
    # the promotion and the first read after it drop gs_certificate
    nrgmps.keep_sweep_record(c, e0)
    c.head_sweeps = _session_sweeps(c)
    c.head_sector_wf = c.wf0.copy() # still on the charge-carrying sites
    c.promote_to_dense()
    c.head_sector = dict(Nf=int(Nf), Sz=int(Sz))
    c.head_energy = e0
    return c, e0


_SWEEP_KEYS = ("energy", "emin", "emax", "truncerr", "maxdim")


def _session_sweeps(c):
    """The sweep record of the last solve of the session of c, one dict
    per sweep (energy, emin, emax, truncerr, maxdim), as
    groundstate.sweep_certificate reads it: "python" gives dicts, v3
    tuples in that order. None when the session keeps no record. It is
    read before promote_to_dense, after which the session holds a set
    state and its record is empty."""
    s = getattr(c, "_session", None)
    if s is None or not hasattr(s, "gs_sweep_record"):
        return None
    out = []
    for r in s.gs_sweep_record():
        d = dict(r) if isinstance(r, dict) else dict(zip(_SWEEP_KEYS, r))
        out.append({k: (float(v) if isinstance(v, (numbers.Number,
                                                   np.number)) else v)
                    for k, v in d.items()})
    return out or None


def _start_spread(solves):
    """The spread of the solves of one sector over their random starts,
    from the list of dict(maxm, energy): the largest amount by which one
    solve ended above another one of the same or of a smaller bond
    dimension. A larger bond dimension can only lower the energy, so
    such a difference is never the truncation; a solve that ends below
    one of a smaller bond dimension is not counted, since there the
    truncation and the start cannot be told apart.

    None when no two solves share a bond dimension: the spread is then
    unknown, not 0. With scan_maxm below maxm the default starts=2 gives
    one solve at scan_maxm and one at maxm per sector, and a solve at
    maxm that stopped in an excited state by less than the truncation
    gain from the scan ends below the scan, so the formula above gave
    exactly 0 there for a single draw (on a head of 34 sites at maxm 128
    two starts of one sector land in orthogonal local minima up to 1e-2
    apart). A solve at maxm above its scan by more than START_TOL makes
    charge_scan solve the sector again at maxm, so such a pair never
    stays alone."""
    counts = {}
    for a in solves:
        counts[a["maxm"]] = counts.get(a["maxm"], 0) + 1
    if not any(n > 1 for n in counts.values()):
        return None
    out = 0.0
    for a in solves:
        for b in solves:
            if a["maxm"] >= b["maxm"]:
                out = max(out, a["energy"] - b["energy"])
    return out


def _check_sector(sector, nsites):
    """The sector= of charge_scan and cluster_poles as a pair of ints
    (Nf, 2Sz), or None. sector is an int Nf (2Sz = Nf mod 2) or a pair
    (Nf, 2Sz) of a head chain of nsites sites (cluster plus its Wilson
    sites). Raises ValueError for anything else: a type that is not an
    int or a pair of ints (bools refused), Nf outside 0..2 nsites, 2Sz of
    the other parity than Nf, a negative 2Sz (the spin flip of -2Sz,
    with no field on this route, and spin_states steps 2Sz up), and 2Sz
    above min(Nf, 2 nsites - Nf)."""
    if sector is None:
        return None

    def is_int(x):
        return isinstance(x, (int, np.integer)) and not isinstance(
            x, (bool, np.bool_))
    if is_int(sector):
        nf, s2 = int(sector), int(sector) % 2
    elif (isinstance(sector, (tuple, list)) and len(sector) == 2
          and all(is_int(x) for x in sector)):
        nf, s2 = int(sector[0]), int(sector[1])
    else:
        raise ValueError("sector must be an integer Nf or a pair (Nf, 2Sz) "
                         "of integers, got %r" % (sector,))
    if not 0 <= nf <= 2*nsites:
        raise ValueError("sector: Nf must be 0..%d on a head of %d sites, "
                         "got %d" % (2*nsites, nsites, nf))
    if (nf - s2) % 2:
        raise ValueError("sector: Nf and 2Sz must have the same parity, got "
                         "%d and %d" % (nf, s2))
    if s2 < 0:
        raise ValueError("sector: 2Sz must be >= 0, its spin flip -2Sz is "
                         "the same state with no field, got 2Sz = %d" % s2)
    if s2 > min(nf, 2*nsites - nf):
        raise ValueError("sector: 2Sz is at most min(Nf, %d - Nf) = %d for "
                         "Nf = %d on a head of %d sites, got 2Sz = %d"
                         % (2*nsites, min(nf, 2*nsites - nf), nf, nsites, s2))
    return (nf, s2)


def charge_scan(fc, ne=None, span=1, scan_maxm=SCAN_MAXM, scan_nsweeps=None,
                starts=None, sector=None):
    """The ground state of the head chain fc over the sectors
    Nf = n0 - span .. n0 + span, n0 = ne + nh (ne the electrons of the
    cluster, default one per orbital), 2Sz = Nf mod 2.

    Every sector is solved starts times (default SCAN_STARTS = 2), each
    time on a new chain, so from a new random start: once at
    min(scan_maxm, fc.maxm) and scan_nsweeps (default fc.nsweeps), the
    scan, and starts - 1 times at fc.maxm. The state of a sector is its
    lowest solve at fc.maxm, and the sector of lowest energy is the head.
    A tie within SECTOR_TIE goes to the smaller Nf. Several starts are
    needed because a sector solve of such a head can stop in an excited
    state of the sector (module docstring):
    the lowest of the starts is kept, and their spread is reported.
    starts=1 is the scan alone: the lowest sector of the scan is solved
    once more at fc.maxm when scan_maxm is below it, and the others are
    known at the scan bond dimension only.

    A solve at fc.maxm that ends above the scan of its sector by more than
    START_TOL has stopped in an excited state, since a larger bond
    dimension can only lower the energy. When this holds for every solve
    of a sector at fc.maxm, that sector is solved up to SCAN_RETRIES more
    times, before the sectors are compared; if it still holds, the state
    of the sector is that of its scan, at the scan bond dimension, and
    when this sector is the lowest a RuntimeWarning says so and names
    starts.

    That test is blind when the truncation gain of a sector, its scan
    energy minus its energy at fc.maxm, is larger than the offset of a
    solve stopped in an excited state: such a solve still ends below its
    scan, and the order of the sectors then rests on one unchecked solve
    each (on a head of 34 sites the gain from maxm 32 to 256 is larger
    than the 5e-3 by which starts of one sector differ at maxm 128). So
    with starts > 1, after the solves at fc.maxm, the gap between the two
    lowest sectors there is compared with the largest gain of a sector:
    when the gap is below it, both sectors are solved once more at
    fc.maxm from a new random start, the lower solve of each is kept,
    and the order is decided again (recheck). The spread of two solves at
    equal maxm is counted by _start_spread, so an order that is still
    within twice that spread gives the warning on the spread below, which
    names starts. When the gap is above every gain the order is checked,
    since a solve stopped high by less than its gain cannot cross a gap
    larger than that gain, but the state of the head itself is then still
    one draw at fc.maxm. Each sector is solved again at most once per
    scan. When
    scan_maxm is not below fc.maxm the scan is itself a solve at fc.maxm,
    and the gain is then the spread of two starts at equal bond dimension,
    not a truncation gain; the check is the same.

    A lowest sector at the edge of the scan (Nf = n0 - span or n0 + span)
    makes the scan go on: the next charge beyond that edge is scanned
    (with its starts), and the sectors are compared again, up to
    SCAN_EXTEND more sectors; a doped or strongly coupled cluster can put
    the lowest sector of the head more than one charge away from n0.
    Two more RuntimeWarnings: the lowest sector still at the edge after
    that (it names span, ne and sector=), and the next sector within twice the error of the
    order. That error is the largest spread of the solves of one sector
    over their starts (_start_spread, over the sectors of the scan whose
    spread is known); with starts=1 it is also the energy the lowest
    sector gained from the scan to fc.maxm, since the other sectors were
    not solved there. A spread is known only for a sector with two solves
    at one bond dimension, and an unknown spread is None, never 0: when
    no sector has one, the error of the order is unknown and this warning
    is not read (in a free scan with starts > 1 the order is then the one
    the recheck has checked by the gains).

    The state of the head is certified against the starts only when its
    sector has at least two solves at fc.maxm. When it rests on a single
    solve there (and is not the scan state of a sector whose solves all
    stopped above the scan, which warns on its own), a RuntimeWarning says
    so and names starts: starts counts the scan, so with scan_maxm below
    fc.maxm the default starts=2 is one solve at fc.maxm per sector and
    starts=3 gives two, and with scan_maxm at or above fc.maxm starts=2
    gives two. The reason, in measured terms: on a head of 34 sites at
    maxm 128 two starts of one sector land in orthogonal local minima up
    to 1e-2 apart in energy, one start in four finding the lowest
    (docs/new_methods/impurity_cluster_nrg/spin_control_design.md, Step
    0), and a solve stopped there by less
    than its truncation gain ends below its scan, where no check sees it.
    This warning fires with starts=1 too, and with sector= the same.

    sector fixes the head: an int Nf, or a pair (Nf, 2Sz), of the head
    chain (the cluster and its Wilson sites; 2Sz defaults to Nf mod 2).
    Then nothing decides the sector: no comparison of the sectors, no
    scan past the edge and no recheck, and ne and span are refused. The
    sectors scanned are the head's own and its two charge neighbours
    (Nf - 1, (Nf - 1) mod 2) and (Nf + 1, (Nf + 1) mod 2), where they
    exist, and (Nf, 2Sz - 2) when 2Sz is above Nf mod 2, which only the
    warning below reads, each with every protection above (the scan,
    the starts, the retries of a sector whose solves all stopped above its scan, the
    lowest solve kept), so that scan_states and spin_states read them as
    in a free scan. This is what keeps the twists of one average in one
    sector when the sectors of a large head are closer than the noise of
    a solve from start to start. The warning on a head sector whose solves
    all stopped above its scan stays; the warnings on the edge and on the
    order do not apply. Instead a RuntimeWarning says when a neighbour is
    below the fixed sector by more than twice the error of the order
    above (at least START_TOL relative to max(1, |E0|)); the head is
    still solved in the sector asked for. When that error is unknown (no
    sector has two solves at one bond dimension) the bound is START_TOL
    alone, and the warning says that the spread was not measured, so that
    a neighbour below the head may also be a head solve stopped high.
    With starts=1 a neighbour is
    known at the scan bond dimension only, which can only put it higher,
    so the truncation cannot make that warning fire there, but it can
    keep it silent.
    Refused with a ValueError before any solve: a sector that is not an
    int or a pair of ints, Nf outside 0..2(no + nh), 2Sz of the other
    parity, a negative 2Sz, 2Sz above min(Nf, 2(no + nh) - Nf), and a
    sector given with ne or with a span other than 1.

    Returns (chain, E0, energies): the solved and promoted chain of the
    lowest sector (of sector= when given), its energy, and
    {(Nf, 2Sz): energy} of the scan, the
    first solve of every sector, at the scan bond dimension. The chain
    records head_scan, a dict with: energies, scan_maxm, maxm and source
    (a copy of fc); starts; solves ({(Nf, 2Sz): [dict(maxm, energy) of
    every solve, in order, with sweeps, the sweep record of the solve
    (sector_state's head_sweeps), when the session keeps one]}); gains
    ({(Nf, 2Sz): the energy gained from the scan to the state kept},
    None with starts=1); gap (the gap between the two lowest sectors at
    fc.maxm that the last recheck read, None when there was none); recheck
    (the sectors solved once more, in order, [] when the gap was above
    every gain); lowest ({(Nf, 2Sz): the energy of the state
    kept for the sector}); spread ({(Nf, 2Sz): _start_spread of its
    solves, None when no two of them share a bond dimension}); solved
    ({(Nf, 2Sz): the chain kept for every other
    sector}, empty with starts=1, which scan_states reads, so that a
    hand-over at T > 0 does not solve them again); span ((lowest,
    highest) Nf scanned) and extended (the sectors added beyond the first
    span); fixed (the pair (Nf, 2Sz) of sector=, None when the scan
    decided); and states (the cache of scan_states, None until it is
    called). With sector= given, extended is 0, recheck [] and gap
    None."""
    no = len(fc.impurity)
    nh = len(fc.wilson)
    fixed = _check_sector(sector, no + nh)
    if fixed is not None and (ne is not None or span != 1):
        raise ValueError("charge_scan: sector= fixes the head, so ne and "
                         "span are not read; give sector or ne/span, got "
                         "ne=%r, span=%r" % (ne, span))
    m_scan = fc.maxm if scan_maxm is None else min(int(scan_maxm), fc.maxm)
    if starts is None:
        starts = SCAN_STARTS
    if (isinstance(starts, bool) or not isinstance(starts, (int, np.integer))
            or starts < 1):
        raise ValueError("charge_scan: starts must be an integer >= 1, got %r"
                         % (starts,))
    starts = int(starts)
    if fixed is None:
        n0 = (no if ne is None else int(ne)) + nh
        keys = [(nf, nf % 2) for nf in range(n0 - span, n0 + span + 1)
                if 0 <= nf <= 2*(no + nh)]
    else: # the head, its two charge neighbours and its next lower spin
        keys = sorted([fixed] + [(nf, nf % 2) for nf in (fixed[0] - 1,
                                                         fixed[0] + 1)
                                 if 0 <= nf <= 2*(no + nh)]
                      + ([(fixed[0], fixed[1] - 2)]
                         if fixed[1] > fixed[0] % 2 else []))
    if not keys:
        raise ValueError("charge_scan: no sector of n0 = %d within %d is "
                         "possible on %d sites" % (n0, span, no + nh))
    solves = {}
    low = {} # (sector, maxm): (chain, energy) of its lowest solve there

    def solve(key, maxm, nsweeps=None):
        c, e = sector_state(fc, key[0], key[1], maxm=maxm, nsweeps=nsweeps)
        entry = dict(maxm=int(maxm), energy=float(e))
        if getattr(c, "head_sweeps", None) is not None:
            entry["sweeps"] = [dict(x) for x in c.head_sweeps]
        solves[key].append(entry)
        if (key, maxm) not in low or e < low[(key, maxm)][1]:
            low[(key, maxm)] = (c, e)

    def state(key):
        """(chain, energy, missed) of a sector: its lowest solve at
        fc.maxm, or the scan when there is none there. missed: every
        solve at fc.maxm stopped above the scan, and the scan is kept."""
        c, e = low[(key, m_scan)]
        if (key, fc.maxm) not in low:
            return c, e, False
        cf, ef = low[(key, fc.maxm)]
        if m_scan < fc.maxm and ef > e + START_TOL*max(1.0, abs(e)):
            return c, e, True
        return cf, ef, False

    def lowest(en):
        win = None
        for key in keys: # in increasing Nf, so a tie goes to the smaller
            if win is None or en[key] < en[win] - SECTOR_TIE*max(
                    1.0, abs(en[key])):
                win = key
        return win

    def again(key):
        """Up to SCAN_RETRIES more solves of a sector at fc.maxm, while
        every one of them is above its scan."""
        n = 0
        while state(key)[2] and n < SCAN_RETRIES:
            solve(key, fc.maxm)
            n += 1

    energies = {}
    rechecked = [] # the sectors solved once more by recheck, in order
    checked = dict(gap=None) # the gap that recheck read last

    def gains():
        """The energy each sector gained from its scan to the state kept
        for it, the truncation gain when both solves found its lowest
        state (0 for a sector whose state is its scan)."""
        return {key: max(energies[key] - state(key)[1], 0.0) for key in keys}

    def recheck():
        """With starts > 1: when the gap between the two lowest sectors at
        fc.maxm is below the largest gain of a sector from its scan to
        fc.maxm, the scan cannot have checked their order, since a solve
        at fc.maxm stopped in an excited state by less than that gain
        still ends below its scan. The two sectors are then solved once
        more at fc.maxm, each at most once per scan, so that their order
        rests on two solves at equal bond dimension, whose spread
        _start_spread counts. When scan_maxm is not below fc.maxm the
        scan is a solve at fc.maxm itself, and the gain is then the
        spread of two starts at equal bond dimension rather than a
        truncation gain; the check is the same, and more starts are what
        an order within that spread needs. A fixed sector has no order
        to check."""
        if fixed is not None or starts < 2 or len(keys) < 2:
            return
        en = {key: state(key)[1] for key in keys}
        two = sorted(keys, key=lambda key: en[key])[:2]
        checked["gap"] = en[two[1]] - en[two[0]]
        if checked["gap"] >= max(gains().values()):
            return
        for key in two:
            if key not in rechecked:
                rechecked.append(key)
                solve(key, fc.maxm)

    def add(new):
        """Scan the sectors new, and with starts > 1 solve them at
        fc.maxm too, before any comparison."""
        for key in new:
            solves[key] = []
            solve(key, m_scan, scan_nsweeps)
            energies[key] = solves[key][0]["energy"]
        if starts > 1:
            for key in new:
                for _ in range(starts - 1):
                    solve(key, fc.maxm)
            for key in new:
                again(key)
            recheck()

    def decide():
        if fixed is not None: # sector= decides
            return fixed
        if starts == 1: # the scan decides
            return lowest(energies)
        return lowest({key: state(key)[1] for key in keys})

    add(keys)
    win = decide()
    lo, hi = keys[0][0], keys[-1][0]
    extended = 0
    # a lowest sector at the edge of the scan: the next charge beyond it
    # is scanned too, up to SCAN_EXTEND times
    while fixed is None and extended < SCAN_EXTEND and len(keys) > 1:
        if win[0] == lo and lo > 0:
            lo -= 1
            new = [(lo, lo % 2)]
        elif win[0] == hi and hi < 2*(no + nh):
            hi += 1
            new = [(hi, hi % 2)]
        else:
            break
        keys = sorted(keys + new)
        add(new)
        win = decide()
        extended += 1
    if starts == 1 and m_scan < fc.maxm: # only the lowest sector goes on
        solve(win, fc.maxm)
        again(win)
    c, e0, missed = state(win)
    nf = win[0]
    final = {key: state(key)[1] for key in keys}
    spread = {key: _start_spread(solves[key]) for key in keys}
    nfull = sum(1 for x in solves[win] if x["maxm"] == fc.maxm)
    if missed:
        what = ("lowest sector Nf = %d" % nf if fixed is None else
                "sector (Nf, 2Sz) = (%d, %d) of sector=" % fixed)
        warnings.warn("charge_scan: the %d solves of the %s at maxm = %d all "
                      "stopped above the energy of its scan at maxm = %d, "
                      "the lowest of them by %.3g, so a random start of this "
                      "sector can stop in an excited state; the head "
                      "returned is the state of the scan, at maxm = %d; "
                      "raise starts (starts=%d)"
                      % (nfull, what, fc.maxm, m_scan,
                         low[(win, fc.maxm)][1] - e0, m_scan, starts),
                      RuntimeWarning, stacklevel=2)
    if not missed and nfull == 1:
        # the head is one draw at fc.maxm: its spread is unknown, and a
        # solve stopped high by less than its gain from the scan is not seen
        what = ("lowest sector Nf = %d" % nf if fixed is None else
                "sector (Nf, 2Sz) = (%d, %d) of sector=" % fixed)
        need = 3 if m_scan < fc.maxm else 2
        warnings.warn("charge_scan: the state of the %s rests on a single "
                      "solve at maxm = %d, so its spread over random starts "
                      "is unknown (None in head_scan['spread']), and on a "
                      "head of 34 sites at maxm 128 one start in four found "
                      "the lowest state of a sector, the others up to 1e-2 "
                      "above it; raise starts "
                      "(starts=%d; starts counts the scan solve at maxm = "
                      "%d, so starts=%d gives two solves at maxm = %d)"
                      % (what, fc.maxm, starts, m_scan, need, fc.maxm),
                      RuntimeWarning, stacklevel=2)
    if (fixed is None and nf in (lo, hi) and 0 < nf < 2*(no + nh)
            and len(energies) > 1):
        warnings.warn("charge_scan: the lowest sector Nf = %d is at the edge "
                      "of the scan %d..%d, also after %d more sectors were "
                      "scanned beyond it, so a sector outside it may be "
                      "lower; raise span (span=%d) or give ne, or give "
                      "sector= to fix the head"
                      % (nf, lo, hi, extended, span), RuntimeWarning,
                      stacklevel=2)
    others = [key for key in keys if key != win]
    # the error of the order: the largest spread among the sectors whose
    # spread is known (two solves at one bond dimension); None when no
    # sector has one, which is unknown and never read as 0
    known = [key for key in keys if spread[key] is not None]
    worst, err_start = None, None
    if others and known:
        worst = max(known, key=lambda key: spread[key])
        err_start = spread[worst]
        if err_start <= START_TOL*max(1.0, abs(e0)):
            err_start = 0.0 # the solves of every sector agree
    if others and fixed is not None:
        # nothing was decided, so the order is not in doubt; a neighbour
        # below the head by more than twice that error says that the sector
        # asked for is not the lowest, and solver noise never does
        floor = START_TOL*max(1.0, abs(e0))
        err = floor if err_start is None else max(err_start, floor)
        below = min(others, key=lambda key: final[key])
        if e0 - final[below] > 2.0*err:
            if err_start is None:
                bound = ("more than twice START_TOL (%.3g); the spread of the "
                         "solves of one sector over their random starts was "
                         "not measured, since no sector has two solves at "
                         "one bond dimension, so the head solve may also "
                         "have stopped high (raise starts)" % err)
            else:
                bound = ("more than twice the error of the order, the spread "
                         "of the solves of one sector over their random "
                         "starts, at least START_TOL (%.3g)" % err)
            warnings.warn("charge_scan: the sector (Nf, 2Sz) = (%d, %d) of "
                          "sector= is not the lowest of the sectors scanned: "
                          "(%d, %d) is %.3g below it, %s; the head is solved "
                          "in (%d, %d), as asked"
                          % (fixed + below + (e0 - final[below], bound)
                             + fixed), RuntimeWarning, stacklevel=2)
    elif others:
        if starts == 1:
            # the other sectors are known at the scan bond dimension only
            gap = min(energies[key] for key in others) - energies[win]
            err_scan = max(energies[win] - e0, 0.0)
            if gap < 2.0*err_scan:
                warnings.warn("charge_scan: the next sector is %.3g above Nf "
                              "= %d at the scan bond dimension, within twice "
                              "the error of the scan on that sector (%.3g), "
                              "so the order of the two is not resolved; "
                              "raise scan_maxm (scan_maxm=%d), or give "
                              "starts of 2 or more (starts=1), which solves "
                              "every sector at maxm = %d"
                              % (gap, nf, err_scan, m_scan, fc.maxm),
                              RuntimeWarning, stacklevel=2)
        else:
            gap = min(final[key] for key in others) - e0
        # an unknown error of the order is not read: with starts > 1 the
        # order was then checked by the gains (recheck), and the head, one
        # draw at fc.maxm, has the warning above
        if err_start is not None and err_start > 0.0 and gap < 2.0*err_start:
            warnings.warn("charge_scan: the next sector is %.3g above Nf = "
                          "%d, within twice the spread of the solves of one "
                          "sector over their random starts (%.3g, the %d "
                          "solves of Nf = %d), so a sector whose solves all "
                          "stopped that far above its lowest state can "
                          "change the order; raise starts (starts=%d)"
                          % (gap, nf, err_start, len(solves[worst]),
                             worst[0], starts), RuntimeWarning, stacklevel=2)
    solved = ({key: state(key)[0] for key in others} if starts > 1 else {})
    c.head_scan = dict(energies=dict(energies), scan_maxm=m_scan,
                       maxm=fc.maxm, source=_source_copy(fc), states=None,
                       starts=starts,
                       solves={key: list(x) for key, x in solves.items()},
                       lowest=dict(final), spread=dict(spread),
                       solved=solved, span=(lo, hi), extended=extended,
                       gains=(gains() if starts > 1 else None),
                       gap=checked["gap"], recheck=list(rechecked),
                       fixed=fixed)
    return c, e0, energies


def scan_states(c):
    """The ground states of the sectors of the charge scan of c next to
    its own, Nf - 1 and Nf + 1 of the head, as a list of chains, cached in
    c.head_scan["states"]. These are the states that join the hand-over
    basis at T > 0 (the author's pick of 2026-12-11, mps_gpu_plan.md
    section 11, pick 3: the three sectors of the scan, which are the head
    and these two when the head is at n0; a head at the edge of the first
    span makes the scan go on, and then the neighbours are still the two
    charges next to the head, not the two others of the first span). A sector that
    charge_scan solved at the maxm of the head (every sector with starts
    of 2 or more) gives the state kept there, head_scan["solved"], so
    nothing is solved again; any other one is solved here at the maxm of
    the scanned chain (sector_state), one solve from one start. Raises
    for a chain without a charge scan."""
    scan = getattr(c, "head_scan", None)
    if not scan or scan.get("source") is None:
        raise ValueError("scan_states needs a chain of charge_scan")
    if scan["states"] is None:
        own = (c.head_sector["Nf"], c.head_sector["Sz"])
        solved = scan.get("solved") or {}
        scan["states"] = [solved[(nf, s2)] if (nf, s2) in solved
                          else sector_state(scan["source"], nf, s2)[0]
                          for (nf, s2) in sorted(scan["energies"])
                          if abs(nf - own[0]) == 1]
    return list(scan["states"])


def spin_states(c):
    """The lowest state of the charge of the head c at 2S^z = 2S + 2, S
    the spin of the head, as a list of one chain (none when the sector is
    empty), cached in c.head_scan["spin_states"]. It joins the hand-over
    basis at T > 0 with the states of scan_states: the sectors of the
    charge scan are (Nf, Nf mod 2) only, so without it the basis holds no
    excited multiplet of the same charge and a larger spin, such as the
    triplet of two weakly coupled end spins of a long cluster, whose
    thermal weight the tail then misses. The step is from the measured
    spin S of the head (_head_multiplet, the measurement the SU(2)
    closure of handover_shell reads, made once per head), not from its
    2S^z: a head of S >= 1 solved at 2S^z = Nf mod 2 holds its own member
    at 2S^z + 2 (the |1, 1> of a triplet |1, 0>), which the closure
    builds already, and a solve there gives back the head's own multiplet
    (2.9e-13 from the head energy, measured). The lowest state at 2S + 2
    is the first sector the multiplet of the head has no member in. When
    S cannot be read (the measurement raises) the step is 2S^z + 2, with
    a RuntimeWarning that quotes the error. This holds for a fixed sector
    of charge_scan (sector=) with 2S^z above Nf mod 2 as well. It is
    solved at the maxm of the head (sector_state), and the SU(2) closure
    of handover_shell adds its lower members (multiplet_members) and
    their flip images. Raises for a chain without a charge scan."""
    scan = getattr(c, "head_scan", None)
    if not scan or scan.get("source") is None:
        raise ValueError("spin_states needs a chain of charge_scan")
    if scan.get("spin_states") is None:
        nf, sz = c.head_sector["Nf"], c.head_sector["Sz"]
        try:
            s2 = int(round(2.0*_head_multiplet(c)["info"]["S"])) + 2
        except Exception as err: # the spin of the head cannot be read
            import warnings
            s2 = sz + 2
            warnings.warn("spin_states: the spin S of the head could not be "
                          "read (%s: %s), so the spin state is solved at "
                          "2Sz + 2 = %d of the head, which is a member of "
                          "the head's own multiplet when its S is above "
                          "|Sz|" % (type(err).__name__, err, s2),
                          RuntimeWarning, stacklevel=2)
        n = len(scan["source"].impurity) + len(scan["source"].wilson)
        out = []
        if s2 <= min(nf, 2*n - nf):
            out = [sector_state(scan["source"], nf, s2, maxm=c.maxm)[0]]
        scan["spin_states"] = out
    return list(scan["spin_states"])


def _with_cached_mpo(ex):
    """ex with its mpo() kept per operator, shared by every copy of it
    (flipped, applied): a union builds the MPO of each operator once
    instead of once per pair of bases."""
    cache, mpo = {}, ex.mpo
    def cached(op):
        key = id(op)
        if key not in cache:
            cache[key] = (op, mpo(op)) # op is held, so its id stays unique
        return cache[key][1]
    out = copy.copy(ex)
    out.mpo = cached
    return out


def applied(ex, op, p):
    """The Export ex with the operator op (an MPO of bond dimension 1 on
    sites <= p, a^dag or a of one orbital with its string) applied to its
    left tensors: the vectors op|l_i> of the block, not orthonormal."""
    W = ex.mpo(op)
    if any(w.shape[0] != 1 or w.shape[-1] != 1 for w in W):
        raise RuntimeError("applied: the MPO is not of bond dimension 1")
    r = 1.0
    for j in range(ex.L - 1, p, -1):
        w = W[j][0, :, :, 0]
        cj = np.trace(w)/w.shape[0]
        if np.max(np.abs(w - cj*np.eye(w.shape[0]))) > nrgmps.IDENTITY_TOL:
            raise RuntimeError("applied: the operator acts right of the "
                               "block 0..%d" % p)
        r = r*cj
    out = copy.copy(ex)
    As = [np.einsum("st,atb->asb", W[j][0, :, :, 0], ex.As[j])
          for j in range(p + 1)]
    As[p] = As[p]*r
    if any(np.iscomplexobj(A) for A in As):
        if max(float(np.max(np.abs(np.imag(A)))) for A in As) > 1e-10:
            raise RuntimeError("applied: complex tensors")
        As = [np.real(A) for A in As]
    out.As = As + list(ex.As[p + 1:])
    return out


SU2_MODES = ("auto", True, False)
SU2_TOL = 1e-3 # the members of a head are warned as approximate when its
# <S^2> is off S(S+1) by more than this, relative to the distance to the
# next multiplet, 2S + 2 (module docstring, "The multiplet of a head")
MEMBER_CUT = 1e-12 # a member state keeps the Schmidt values whose square is
# above this times the square of the largest one of the bond
SZ_TOL = 1e-6 # 2<S^z> of an exported state is an integer to this


def _check_su2(su2, basis):
    """Raise for an su2 that is not "auto", True or False, and for
    su2=True with the plain basis (module docstring)."""
    if not (su2 is True or su2 is False
            or (isinstance(su2, str) and su2 == "auto")):
        raise ValueError("su2 must be \"auto\", True or False, got %r"
                         % (su2,))
    if su2 is True and basis == "plain":
        raise ValueError("su2=True closes the hand-over basis under SU(2), "
                         "which holds the flip R = exp(-i pi S^y_tot), but "
                         "the plain basis is the one left open under R; use "
                         "basis=\"joined\" or \"enriched\", or su2=\"auto\"")


def _ladder(c, sign):
    """S^+_tot = sum_i c^dag_{i up} c_{i dn} (sign > 0) or S^-_tot = sum_i
    c^dag_{i dn} c_{i up} of the chain c, as a MultiOperator. Each term is
    one site and parity even: Jordan-Wigner gives F_0..F_{i-1} A^dag_{i up}
    times F_0..F_{i-1} F^up_i A_{i dn}, whose strings square to the
    identity site by site, so the MPO builder makes it local."""
    op = 0
    for i in range(len(c.Cdagup)):
        if sign > 0:
            op = op + c.Cdagup[i]*c.Cdn[i]
        else:
            op = op + c.Cdagdn[i]*c.Cup[i]
    return op


def _apply_mpo(As, W):
    """The site tensors of W|psi>, W the MPO arrays (w_left, d_out, d_in,
    w_right) and psi the MPS arrays As (chi_left, d, chi_right), exactly:
    bond chi times the bond of W."""
    out = []
    for A, w in zip(As, W):
        a, d, b = A.shape
        wl, so, si, wr = w.shape
        X = np.tensordot(w, A, axes=(2, 1)) # wl, so, wr, a, b
        out.append(np.ascontiguousarray(
            X.transpose(3, 0, 1, 4, 2).reshape(a*wl, so, b*wr)))
    if any(np.iscomplexobj(M) for M in out):
        big = max(float(np.max(np.abs(M))) for M in out)
        if max(float(np.max(np.abs(np.imag(M)))) for M in out) <= 1e-12*big:
            out = [np.ascontiguousarray(np.real(M)) for M in out]
    return out


def _schmidt_left(Ms, cut=MEMBER_CUT):
    """Left isometries of the state of the MPS arrays Ms, with every bond
    cut to its Schmidt values s with s^2 > cut s_max^2: a sweep of QR from
    the right, then one of SVD from the left. task.mixed_gauge keeps a
    rank-deficient bond and completes it arbitrarily, which in a union
    would give vectors outside the support of the state, of no definite
    charge; the SVD keeps the support only. Returns (As, Cs, norm), Cs the
    site-centre tensors that real_gauge weighs by and norm that of the
    state before the cut, or (None, None, 0.0) for a zero state."""
    Ms = [np.asarray(M) for M in Ms]
    L = len(Ms)
    for j in range(L - 1, 0, -1):
        a, d, b = Ms[j].shape
        Q, R = np.linalg.qr(Ms[j].reshape(a, d*b).T)
        Ms[j] = Q.T.reshape(Q.shape[1], d, b)
        Ms[j - 1] = np.tensordot(Ms[j - 1], R.T, axes=(2, 0))
    norm = float(np.linalg.norm(Ms[0]))
    if norm == 0.0:
        return None, None, 0.0
    X = Ms[0]/norm
    As, Cs = [], []
    for j in range(L):
        Cs.append(X)
        if j == L - 1:
            As.append(X/np.linalg.norm(X))
            break
        a, d, b = X.shape
        U, s, Vh = np.linalg.svd(X.reshape(a*d, b), full_matrices=False)
        k = max(1, int(np.sum(s**2 > cut*s[0]**2)))
        As.append(np.ascontiguousarray(U[:, :k].reshape(a, d, k)))
        X = np.tensordot(s[:k, None]*Vh[:k], Ms[j + 1], axes=(1, 0))
    return As, Cs, norm


def multiplet_members(c, ex=None, M0=None, where="multiplet_members"):
    """The spin S of the head state of the Export ex (default
    nrgmps.Export(c)) and the other members of its multiplet on the half
    of S^z that holds it, as Exports (copies of ex with the left
    isometries of the member), for the hand-over basis (module docstring,
    "The multiplet of a head").

    M0 is S^z of the state; None (default) reads it off the state as
    <S^z_tot>, which must be a half integer to SZ_TOL, and handover_shell
    passes head_sector["Sz"]/2 of a sector state. <S^2> = ||S^+|GS>||^2 +
    M0(M0 + 1), from S^+|GS> built exactly (_apply_mpo) and before any
    cut, and S is the allowed value (S - |M0| a non-negative integer)
    nearest to it. mixing = |<S^2> - S(S+1)| over the distance to the
    next multiplet (2S + 2 above, 2S below when S - 1 is allowed) is the
    weight of that multiplet that gives this <S^2>, and for S = |M0| an
    upper bound of the weight outside the multiplet. For M0 >= 0 the
    members are (S^+)^k|GS>, M = M0 + 1 .. S, and (S^-)^k|GS> down to
    M = 0 or 1/2, each normalized and cut by _schmidt_left; for M0 < 0
    the mirror. The flip images that the union adds give the other half.
    Their number follows from the rounded S alone: a state of S = |M0|
    with other multiplets mixed in builds none.

    A RuntimeWarning when members are built and mixing is above SU2_TOL
    (they are approximate), or when a later ladder norm is off S(S+1) -
    M(M +- 1) by more than SU2_TOL (2S + 2). With no member the basis
    does not depend on <S^2>, and the warning comes only when S is in
    doubt: <S^2> more than half way from S(S+1) to the boundary of the
    rounding.

    Returns (info, members): info = dict(S, S2, M, mixing, members), S2
    the measured <S^2> and members their number."""
    import warnings
    if ex is None:
        ex = nrgmps.Export(c)
    if M0 is None:
        Szop = nrgmps.block_charges(c, ex.L - 1)[1]
        m2 = 2.0*float(ex.block_matrix(Szop, ex.L - 1)[0, 0])
        if abs(m2 - round(m2)) > SZ_TOL:
            raise RuntimeError("%s: the state is not an eigenstate of S^z_tot "
                               "(2<S^z> = %.8g); solve it in a sector"
                               % (where, m2))
        M0 = round(m2)/2.0
    M0 = float(M0)
    ups, dns = _ladder(c, 1), _ladder(c, -1)
    W = {1: ex.mpo(ups), -1: ex.mpo(dns)}
    As, Cs, nrm = _schmidt_left(_apply_mpo(ex.As, W[1]))
    S2 = nrm**2 + M0*(M0 + 1.0)
    a = abs(M0)
    x = 0.5*(np.sqrt(1.0 + 4.0*max(S2, 0.0)) - 1.0)
    S = a + max(0, int(round(x - a)))
    dev = S2 - S*(S + 1.0)
    # gap: the distance of S(S+1) to the next allowed value on the side of
    # <S^2>; edge: its distance to the boundary of the rounding there
    if dev >= 0.0 or S == a:
        gap, edge = 2.0*S + 2.0, S + 0.75
    else:
        gap, edge = 2.0*S, S + 0.25
    mixing = abs(dev)/gap
    if M0 >= 0:
        n_up, n_dn = int(round(S - M0)), int(round(M0 - (M0 % 1.0)))
    else:
        n_up, n_dn = int(round(-(a % 1.0) - M0)), int(round(M0 + S))
    if n_up + n_dn > 0:
        if mixing > SU2_TOL:
            warnings.warn("%s: <S^2> = %.6g of the head state is off S(S+1) "
                          "for the nearest S = %g by %.1e of the distance to "
                          "the next multiplet (above %g), so the state mixes "
                          "multiplets and the members built from it are "
                          "approximate; raise maxm"
                          % (where, S2, S, mixing, SU2_TOL),
                          RuntimeWarning, stacklevel=3)
    elif abs(dev) > 0.5*edge:
        warnings.warn("%s: <S^2> = %.6g of the head state is closer to the "
                      "boundary of the rounding than to S(S+1) for S = %g, "
                      "so its spin is in doubt; no member is built and the "
                      "hand-over basis is the one of su2=False; raise maxm"
                      % (where, S2, S), RuntimeWarning, stacklevel=3)
    members = []

    def member(As, Cs):
        As, _ = nrgmps.real_gauge(As, Cs)
        out = copy.copy(ex)
        out.As = [np.ascontiguousarray(A) for A in As]
        return out

    for sign, n in ((1, n_up), (-1, n_dn)):
        cur, M = ex, M0
        for k in range(n):
            if sign > 0 and k == 0:
                A, C, r = As, Cs, nrm
            else:
                A, C, r = _schmidt_left(_apply_mpo(cur.As, W[sign]))
            if A is None:
                break
            if k > 0 or sign < 0:
                want = S*(S + 1.0) - M*(M + sign)
                if abs(r**2 - want) > SU2_TOL*(2.0*S + 2.0):
                    warnings.warn("%s: |S^%s|S, M = %g>|^2 = %.6g, not "
                                  "S(S+1) - M(M %s 1) = %.6g for S = %g, so "
                                  "the members are approximate; raise maxm"
                                  % (where, "+" if sign > 0 else "-", M,
                                     r**2, "+" if sign > 0 else "-", want, S),
                                  RuntimeWarning, stacklevel=3)
            cur = member(A, C)
            members.append(cur)
            M = M + sign
    return dict(S=float(S), S2=float(S2), M=M0, mixing=float(mixing),
                members=len(members)), members


def _head_multiplet(c, src=None):
    """multiplet_members of the head state c at M0 = head_sector["Sz"]/2,
    measured once per head and kept on c (c._head_multiplet, keyed by its
    sector, head energy and maxm), with the RuntimeWarnings the
    measurement gave: dict(info, members, warnings). spin_states reads S
    off it before the hand-over, and _su2_exports reads the members and
    shows the warnings again, so that S^+|GS> is built once per head and
    the warnings come where they came before, from handover_shell. src:
    the Export of c to measure on (default nrgmps.Export(c)). The members
    depend on the state only, not on the bond of the hand-over."""
    import warnings
    key = (c.head_sector["Nf"], c.head_sector["Sz"],
           getattr(c, "head_energy", None), c.maxm)
    hit = c.__dict__.get("_head_multiplet")
    if hit is None or hit["key"] != key:
        if src is None:
            src = _with_cached_mpo(nrgmps.Export(c))
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            info, members = multiplet_members(c, src,
                                              c.head_sector["Sz"]/2.0,
                                              "handover_shell")
        hit = dict(key=key, info=info, members=members,
                   warnings=[(w.message, w.category) for w in wl])
        c.__dict__["_head_multiplet"] = hit
    return hit


UNION_FLIP_SHORTCUT = True # _union_basis takes the blocks between two flip
# images from blocks it computes anyway, <R g|O|R h> = <g|R^T O R|h>, for
# the operators whose image R^T O R it is told (finding 12 of
# docs/audit_2026_12_13_hole_hunt.md: 27% of the union contractions on a
# trimer at T > 0, every relation measured to 1.5e-15); False contracts
# every block, for tests
UNION_FLIP_TOL = 1e-7 # two blocks between flip images are also contracted
# in full, and the shortcut is dropped for that operator, with a warning,
# when they differ from it by more than this times the largest block: a
# wrong image differs at order one, while the MPO builder of v3 leaves an
# exactly symmetric H asymmetric by up to about 5e-9 (FLIP_TOL)


def _union_basis(c, exports, p, tips, flip, enrich, tol, flips=()):
    """The union of the left bases of bond p of exports (and of their
    flipped partners with flip, and of a^dag_{u s}, a_{u s} applied to all
    of them with enrich, u over the tip orbitals), orthonormalized through
    the Gram matrix, cut at tol^2 of its largest eigenvalue and graded.
    Returns (bm, labels, nunion): bm(op) the matrix of a block operator in
    the graded basis, nunion the number of vectors before the cut;
    bm.blocks(op, symmetric) is the matrix in the generators, before the
    Gram matrix, and bm.charges the (N, S^z) of the block used inside.

    With flip, half of the generators are flip images of the others:
    R|g>, and a R|g> = R (R^T a R)|g> for the enriched ones, R^T a_up R =
    -a_dn and R^T a_dn R = a_up (spin_flip_matrix: R a_up R^T = a_dn,
    R a_dn R^T = -a_up), the daggers alike. The block of O between two
    images is then <g|R^T O R|h>, signs apart, a block between generators
    computed anyway when R^T O R is O or another operator of the union,
    up to a sign (UNION_FLIP_SHORTCUT). That image is known for the Gram
    matrix (R orthogonal) and for N and S^z (N, -S^z), and is given for
    the others by flips, pairs (op, rule): rule +1 or -1 for R^T op R =
    rule op (the block H with B = 0 is +1), or (op2, sign) for R^T op R =
    sign op2 (f_up: (f_dn, -1); f_dn: (f_up, +1)). Any other operator, and
    every operator when the flip matrices of the exports differ, is
    contracted block by block. Two blocks between images per operator are
    contracted in full as a check (UNION_FLIP_TOL)."""
    base, flips_u = [], []
    for ex in exports:
        base.append(ex)
        if flip:
            uf = nrgmps.spin_flip_matrix(c, ex)
            flips_u.append(uf)
            base.append(ex.flipped(uf))
    gens = list(base)
    nb = len(base)
    shortcut = bool(UNION_FLIP_SHORTCUT and flip and flips_u and
                    all(np.array_equal(uf, flips_u[0]) for uf in flips_u))
    # src[i] = (k, sign): gens[i] = sign R gens[k], gens[k] not an image
    src = [(b - 1, 1.0) if shortcut and b % 2 else None for b in range(nb)]
    if enrich:
        # the partner of a^dag_up, a^dag_dn, a_up, a_dn in this order
        partner = ((1, -1.0), (0, 1.0), (3, -1.0), (2, 1.0))
        for ui, u in enumerate(sorted(set(tips.values()))):
            s = c.orbital_pos[u]
            first = nb*(1 + 4*ui)
            for oi, op in enumerate((c.Cdagup[s], c.Cdagdn[s], c.Cup[s],
                                     c.Cdn[s])):
                gens += [applied(b, op, p) for b in base]
                po, sg = partner[oi]
                src += [(first + po*nb + b - 1, sg) if shortcut and b % 2
                        else None for b in range(nb)]
    Nop, Szop = nrgmps.block_charges(c, p)

    def key(op):
        return "G" if op is None else id(op)
    held = {"G": None} # the operators of the rules, so that their id stays
    rules = {} # key: (key of R^T op R up to its sign, the sign)
    for op, rule in [(None, 1.0), (Nop, 1.0), (Szop, -1.0)] + list(flips):
        held[key(op)] = op
        if isinstance(rule, tuple):
            op2, sign = rule
            held[key(op2)] = op2
            rules[key(op)] = (key(op2), float(sign))
        else:
            rules[key(op)] = (key(op), float(rule))
    # the blocks between generators that are not images, kept for the
    # operators that are the image of another one (f_up and f_dn)
    kept = {k for k, (k2, _) in rules.items() if k2 != k} if shortcut \
        else set()
    kept |= {rules[k][0] for k in kept}
    pp = {}

    def block(op, i, j):
        k = key(op)
        if (k, i, j) in pp:
            return pp[(k, i, j)]
        if op is None:
            out = gens[i].overlap(gens[j], p)
        else:
            out = gens[i].block_matrix(op, p, gens[j])
        if k in kept and src[i] is None and src[j] is None:
            pp[(k, i, j)] = out
        return out

    def M(op, symmetric=False):
        n = len(gens)
        blk = [[None]*n for _ in range(n)]
        rule = rules.get(key(op)) if shortcut else None
        for i in range(n):
            for j in range(n):
                if symmetric and j < i:
                    continue
                if rule is not None and src[i] is not None \
                        and src[j] is not None:
                    continue # between two images: below
                blk[i][j] = block(op, i, j)
        if rule is not None:
            k2, sign = rule
            same = k2 == key(op)
            def pair(a, b):
                if not same:
                    return block(held[k2], a, b)
                if blk[a][b] is None: # symmetric and a > b
                    return blk[b][a].T
                return blk[a][b]
            images = [i for i in range(n) if src[i] is not None]
            derived = {}
            for i in images:
                for j in images:
                    if symmetric and j < i:
                        continue
                    (a, si), (b, sj) = src[i], src[j]
                    derived[(i, j)] = (si*sj*sign)*pair(a, b)
            scale = max(float(np.max(np.abs(x))) if x.size else 0.0
                        for row in blk for x in row if x is not None)
            dev, spot = 0.0, {(images[0], images[0]),
                              (images[0], images[-1])}
            for i, j in spot:
                x = block(op, i, j)
                if x.size:
                    dev = max(dev, float(np.max(np.abs(x - derived[(i, j)]))))
                derived[(i, j)] = x
            if dev > UNION_FLIP_TOL*scale:
                warnings.warn("_union_basis: the blocks between flip images "
                              "differ by %.2e from <g|R^T O R|h> (largest "
                              "block %.2e), so the operator does not have "
                              "the image it was given under the spin flip "
                              "R = exp(-i pi S^y_tot) (a magnetic field?); "
                              "its blocks are contracted in full"
                              % (dev, scale), RuntimeWarning, stacklevel=3)
                for i, j in derived:
                    if (i, j) not in spot:
                        derived[(i, j)] = block(op, i, j)
            for (i, j), x in derived.items():
                blk[i][j] = x
        if symmetric:
            for i in range(n):
                for j in range(i):
                    blk[i][j] = blk[j][i].T
        return np.block(blk)

    G = M(None, True)
    G = 0.5*(G + G.T)
    w, V = np.linalg.eigh(G)
    keep = w > tol**2*np.max(w)
    C = V[:, keep]/np.sqrt(w[keep])
    V2, labels = nrgmps.graded_basis(C.T @ M(Nop, True) @ C,
                                     C.T @ M(Szop, True) @ C,
                                     tol=UNION_GRADE_TOL)
    R = C @ V2
    def bm(op, symmetric=False):
        return R.T @ M(op, symmetric) @ R
    bm.blocks, bm.charges = M, (Nop, Szop)
    return bm, labels, G.shape[0]


def _su2_exports(c, ex, export, states, where):
    """The exports of the union of handover_shell with su2 (module
    docstring, "The multiplet of a head"): the head (ex) and its members,
    then every state of states and its members. The members come from the
    state itself, never from a caller's export=, whose left tensors need
    not be the state (an identity on the block, for tests); an Export
    among the states is taken as the state it exports. Returns (exports,
    su2 info): info = dict(S, S2, M and mixing of the head, members
    (their number over the head and the states), states (the dict of
    multiplet_members of each state))."""
    import warnings
    cex = _with_cached_mpo(ex)
    src = cex if export is None else _with_cached_mpo(nrgmps.Export(c))
    # measured once per head (_head_multiplet), its warnings shown here
    hit = _head_multiplet(c, src)
    for message, category in hit["warnings"]:
        warnings.warn(message, category, stacklevel=4)
    head, mem = hit["info"], list(hit["members"])
    exports = [cex] + mem
    nmem = len(mem)
    per_state = []
    for s in states:
        if isinstance(s, nrgmps.Export):
            sx = _with_cached_mpo(s)
            inf, mem = multiplet_members(c, sx, None, where)
        else:
            sx = _with_cached_mpo(nrgmps.Export(s))
            inf, mem = multiplet_members(c, sx, s.head_sector["Sz"]/2.0,
                                         where)
        exports += [sx] + mem
        nmem += len(mem)
        per_state.append(inf)
    info = dict(S=head["S"], S2=head["S2"], M=head["M"],
                mixing=head["mixing"], members=nmem, states=per_state)
    return exports, info


def handover_shell(c, k0, tips, basis=DEFAULT_BASIS, states=None,
                   tol=ENRICH_TOL, omega=None, export=None, su2="auto",
                   dH=None):
    """The StartShell of nrgspectral at the Wilson site k0 of the head
    state c (charge_scan or sector_state): the block Hamiltonian of the
    cluster and the Wilson sites 0..k0, the labels (Q, 2Sz), f_{p s} of
    the last block site and the tip operators a^dag_{u up} in the
    hand-over basis (module docstring), graded and diagonalized.

    tips: {name: orbital}; the operator of each is name + "_up" and its
    anticommutator is the identity. basis: "plain", "joined" or
    "enriched" (module docstring; default DEFAULT_BASIS). states: further
    solved sector states (chains of sector_state) whose bases join the
    union. tol: the cut of the Gram matrix of a union. omega: the scale
    of the shell, by default that of the exact route at the same site,
    |tD| at k0 = 0 and |t[k0-1]| after. export: the nrgmps.Export of c
    (default built here), whose left tensors give the basis; a test can
    pass identity isometries for the whole block. su2: "auto" (default)
    or True joins the other members of the multiplet of the head and of
    each state of S >= 1 (module docstring, "The multiplet of a head"),
    False is the basis without them; True with the plain basis raises,
    "auto" leaves the plain basis as it is.

    Returns (StartShell, Export). Its info holds k0, p, chi (the size of
    the hand-over basis), basis, nunion (the vectors of a union before
    its cut, None otherwise), su2 (None with su2=False or the plain
    basis, else the dict of _su2_exports: S, S2 (the measured <S^2>), M
    and mixing (multiplet_members) of the head, members (the member
    states joined) and states (S, S2, M, mixing and members of each
    state)) and B = 0, which turns on the average of (Q, 2Sz) and
    (Q, -2Sz) in spectral_poles.

    dH (None by default), dH/dx of the block (nrgmps.chain_derivative of
    the Wilson sites 0..k0), is contracted and rotated as the block
    Hamiltonian is and becomes the seed of the slopes of the tail
    (StartShell.D, adaptive broadening); it is invariant under the flip
    and real symmetric."""
    if basis not in BASES:
        raise ValueError("basis must be one of %s, got %r" % (BASES, basis))
    no, nh = len(c.impurity), len(c.wilson)
    if (isinstance(k0, bool) or not isinstance(k0, (int, np.integer))
            or not 0 <= k0 < nh - 1):
        raise ValueError("k0 must be a Wilson site of the head before its "
                         "last one, 0..%d, got %r" % (nh - 2, k0))
    for name, u in tips.items():
        if not (isinstance(u, (int, np.integer)) and not isinstance(u, bool)
                and 0 <= u < no):
            raise ValueError("tip %r: the orbital must be an index 0..%d, "
                             "got %r" % (name, no - 1, u))
    if not tips:
        raise ValueError("handover_shell needs at least one tip")
    p = no + k0
    eps, t = c.wilson_chain
    hops = np.concatenate([[c.tD], t])
    if omega is None:
        omega = abs(hops[k0])
    _check_su2(su2, basis)
    ex = export if export is not None else nrgmps.Export(c)
    states = list(states or [])
    nunion = None
    exports, su2_info = None, None
    hb, fu, fd = nrgmps.block_hamiltonian(c, p), c.Cup[p], c.Cdn[p]
    # R^T O R of the operators read below (spin_flip_matrix: R f_up R^T =
    # f_dn, R f_dn R^T = -f_up), H itself at B = 0; the tips (a^dag_up ->
    # -a^dag_dn) are contracted in full
    flips = [(fu, (fd, -1.0)), (fd, (fu, 1.0))]
    if getattr(c, "B_imp", 0.0) == 0.0:
        flips.append((hb, 1.0))
    if dH is not None: # a sum of charges and hoppings: R^T dH R = dH
        flips.append((dH, 1.0))
    if su2 is not False and basis != "plain":
        exports, su2_info = _su2_exports(c, ex, export, states,
                                         "handover_shell")
    if basis == "enriched" or states or (su2_info and su2_info["members"]):
        if exports is None: # su2=False or the plain basis: as before
            exports = [_with_cached_mpo(ex)]
            for s in states:
                exports.append(_with_cached_mpo(
                    s if isinstance(s, nrgmps.Export) else nrgmps.Export(s)))
        bm, labels, nunion = _union_basis(c, exports, p, tips,
                                          flip=(basis != "plain"),
                                          enrich=(basis == "enriched"),
                                          tol=tol, flips=flips)
    else:
        Nop, Szop = nrgmps.block_charges(c, p)
        if basis == "joined":
            bj, labels = nrgmps._joined_basis(c, ex, p, Nop, Szop,
                                              flips=flips)
            bm = bj
        else:
            V, labels = nrgmps.graded_basis(ex.block_matrix(Nop, p),
                                            ex.block_matrix(Szop, p))
            bm = lambda op, symmetric=False: V.T @ ex.block_matrix(op, p) @ V
    # H is real symmetric, so a union builds the blocks j >= i only; the
    # other bases have one block and ignore the keyword
    H = bm(hb, symmetric=True)
    H = 0.5*(H + H.T)
    cf = {1: bm(fu), -1: bm(fd)}
    ops, anti, shift = {}, {}, {}
    for name, u in tips.items():
        ops[name + "_up"] = bm(c.Cdagup[c.orbital_pos[u]])
        anti[name + "_up"] = np.eye(len(labels))
        shift[name + "_up"] = (1, 1)
    seed = None
    if dH is not None:
        seed = bm(dH, symmetric=True)
        seed = 0.5*(seed + seed.T)
    sh = nrgspectral._shell_from_dense(
        H, labels, cf, ops, shift, omega, anti=anti,
        block_tol=nrgmps.BLOCK_TOL, dH=seed,
        info=dict(k0=k0, p=p, chi=len(labels), basis=basis, nunion=nunion,
                  B=0.0, su2=su2_info))
    return sh, ex


def _auto_states(c, T, states, where):
    """The states that join the hand-over basis: states="auto" is none at
    T = 0 and, at T > 0, the other sectors of the charge scan
    (scan_states) and the lowest state of the head's charge at 2S^z =
    2S + 2, S the measured spin of the head (spin_states, which measures
    S also with su2=False or the plain basis),
    with a warning when c has no charge scan; anything else is taken as
    it is (None or [] for none)."""
    if not (isinstance(states, str) and states == "auto"):
        if isinstance(states, str):
            raise ValueError("states must be \"auto\", None or a list of "
                             "sector states, got %r" % (states,))
        return list(states or [])
    if T <= 0.0:
        return []
    if getattr(c, "head_scan", None) and c.head_scan.get("source") is not None:
        return scan_states(c) + spin_states(c)
    import warnings
    warnings.warn("%s: at T > 0 the hand-over basis joins the ground states "
                  "of the sectors of the charge scan, but this head state has "
                  "none (a chain of sector_state, not of charge_scan); the "
                  "basis holds its own sector only. Use charge_scan, or pass "
                  "states= (states=None to silence this)" % where,
                  RuntimeWarning, stacklevel=3)
    return []


def tail_poles(c, k0, tips, wilson=None, keep=2000, T=0.0,
               basis=DEFAULT_BASIS, states="auto", tol=ENRICH_TOL,
               export=None, su2="auto", adaptive=False, wilson_dz=None,
               **kwargs):
    """Poles of the spectra of a^dag_{u up} of the tip orbitals (tips:
    {name: orbital}) from the head state c with its hand-over at the
    Wilson site k0 (handover_shell with basis, states, tol, export and
    su2;
    states="auto", the default, joins the other sectors of the charge
    scan of c at T > 0 and none at T = 0, see scan_states) and the NRG
    tail on the Wilson sites after k0
    (nrgspectral.spectral_poles, keep states per shell, at T).

    wilson=(eps, t): the whole Wilson chain of the twist, n energies and
    n - 1 hoppings between its sites, which must start with the chain of
    the head (nrgmps._check_prefix); the tail runs on eps[k0+1:] and
    t[k0:]. The default is the head's own chain, so the tail ends at the
    last site of the head. Extra keywords go to spectral_poles; keep0
    defaults to None, the hand-over basis kept whole (it was chosen by
    the entanglement of the state, not by energy), and at T > 0 the chain
    stops at the first shell below T/100 unless stop_omega is given.

    Returns the NRGSpectrum with, besides its own fields: head_energy
    (the DMRG energy of c), sector (its (Nf, 2Sz) dict), sector_energies
    (the charge scan, {} for a state of sector_state), k0, chi and basis
    of the hand-over, su2 (the multiplet of the head and of the states
    and the members joined, the info["su2"] of handover_shell, None with
    su2=False or the plain basis), omega_k0 (the scale of the hand-over
    shell), tD,
    eps and t (the tail chain), and per shell of the tail, as
    nrgspectral.impurity_poles gives them: ecut_next (the highest kept
    energy over the hopping of the next site, NaN where there is none),
    ecut_omega (that over omega_n), cut (whether the shell was truncated:
    shell 0 when keep0 dropped states of the hand-over basis, shell n
    when it kept fewer than 4 times the kept states of shell n-1; never
    the last shell, whose states all enter the Lehmann sum) and
    ecut_next_min (the smallest ecut_next over the cut shells, None when
    nothing was cut). The certificates that read them are those of
    head_tail_poles.

    adaptive=True also gives every pole of the tail its sensitivity r to
    the twist (spectral_poles, sens and sens_by_operator): wilson_dz =
    (deps, dt) are the derivatives of the chain wilson (of the head chain
    when wilson is None) with respect to x = z ln(Lambda)
    (wilsonchain.wilson_chain_dz of that chain), from which the block of
    the hand-over (its seed, handover_shell dH) and the tail are sliced.
    Without wilson_dz every pole takes r = 1, with the warning of
    spectral_poles. dz and seed are built here and refused as keywords."""
    _refuse_slopes(kwargs, "tail_poles")
    eps_h, t_h = c.wilson_chain
    if wilson is None:
        eps, t = eps_h, t_h
    else:
        eps, t = (np.asarray(x, dtype=float).ravel() for x in wilson)
        if len(t) != len(eps) - 1:
            raise ValueError("wilson=(eps, t) needs n energies and n - 1 "
                             "hoppings, got %d and %d" % (len(eps), len(t)))
        nrgmps._check_prefix(eps, t, eps_h, t_h)
    dz = _check_wilson_dz(wilson_dz, eps, t, adaptive)
    _check_su2(su2, basis) # before the scan states are solved
    states = _auto_states(c, T, states, "tail_poles")
    dblock = None
    if dz is not None:
        dblock = nrgmps.chain_derivative(c, c.wilson[:k0 + 1],
                                         dz[0][:k0 + 1], dz[1][:k0])
        kwargs["dz"] = (dz[0][k0 + 1:], dz[1][k0:])
    if adaptive:
        kwargs["adaptive"] = True
    sh, ex = handover_shell(c, k0, tips, basis=basis, states=states,
                            tol=tol, export=export, su2=su2, dH=dblock)
    kwargs.setdefault("keep0", None)
    if T > 0.0:
        kwargs.setdefault("stop_omega", T/100.0)
    r = nrgspectral.spectral_poles(sh, eps[k0 + 1:], t[k0:], keep=keep, T=T,
                                   **kwargs)
    scan = getattr(c, "head_scan", None)
    r.head_energy = c.head_energy
    r.sector = dict(c.head_sector)
    r.sector_energies = dict(scan["energies"]) if scan else {}
    r.k0, r.chi, r.basis = k0, sh.info["chi"], basis
    r.su2 = sh.info["su2"]
    r.states = [dict(s.head_sector) for s in states
                if not isinstance(s, nrgmps.Export)]
    r.omega_k0 = sh.omega
    r.tD, r.eps, r.t = c.tD, eps[k0 + 1:], t[k0:]
    # the separation of scales of every cut, as impurity_poles reads it
    emax = np.asarray(r.emax_kept, dtype=float)
    nxt = np.full(len(emax), np.nan) # the last site has no next one
    m = min(len(r.t), len(emax))
    nxt[:m] = np.abs(r.t[:m])
    with np.errstate(divide="ignore", invalid="ignore"):
        r.ecut_next = emax/nxt
        r.ecut_omega = emax/np.asarray(r.omega_n, dtype=float)
    nk = np.asarray(r.nkept)
    whole = np.concatenate([[sum(len(e) for e in sh.E.values())],
                            len(nrgspectral._NLOC)*nk[:-1]])
    r.cut = nk < whole
    r.cut[-1] = False
    sel = r.cut & np.isfinite(r.ecut_next)
    r.ecut_next_min = float(np.min(r.ecut_next[sel])) if np.any(sel) else None
    return r


def _check_wilson_dz(wilson_dz, eps, t, adaptive):
    """The derivatives (deps, dt) of the chain (eps, t) of adaptive
    broadening as arrays, None without them; refused without adaptive
    and in a shape other than that of the chain."""
    if wilson_dz is None:
        return None
    if not adaptive:
        raise ValueError("wilson_dz are the derivatives of the chain for "
                         "adaptive=True; pass adaptive=True")
    try:
        dz = tuple(np.asarray(x, dtype=float).ravel() for x in wilson_dz)
    except (TypeError, ValueError):
        dz = None
    if dz is None or len(dz) != 2 or dz[0].shape != np.shape(eps) or \
            dz[1].shape != np.shape(t):
        raise ValueError("wilson_dz=(deps, dt) needs one deps per site and "
                         "one dt per bond of the chain, %d and %d"
                         % (len(eps), len(t)))
    return dz


# The certificates of head_tail_poles (mps_gpu_plan.md section 7). Their
# bounds are provisional: they are not calibrated yet, and
# docs/new_methods/impurity_cluster_nrg/calibrate_certificates.py is the
# run that calibrates them on the clusters M2 and M3 of section 5.
BASIS_CHANGE_TOL = 0.05 # the curve of a tip moves by at most this, in units
# of its peak, between the head at maxm//2 and the head at maxm
HALF_SWEEPS_MIN = 8 # the half head of basis_change is swept warm from the
HALF_SWEEPS_DIV = 3 # full state min(nsweeps, max(HALF_SWEEPS_MIN, nsweeps
# // HALF_SWEEPS_DIV)) times (_half_sweeps; provisional)
HANDOVER_CHANGE_TOL = 0.05 # the tail curve of a tip moves by at most this,
# in units of the peak of the curve, below w_join/2 between k0 and k0 + 1
ECUT_NEXT_MIN = 3.0 # every cut of the tail keeps states up to at least this
# times the hopping of the next site (M3: 11% off at 2.1, 1.7% at 3.0)
TAIL_WEIGHT_TOL = 1e-3 # with basis="enriched" the tail weight of a tip is its
# sum rule, 1, to this
TASK_MISSING_TOL = 0.05 # TASK on the head misses at most this of the sum
# rule of a tip, 1 (not measured on a cluster head: mps_gpu_plan.md section 12)
# not calibrated; 0.05 is the size of the other two
JOINED_WEIGHT_TOL = 0.05 # the joined poles of a tip (the tail and TASK, each
# with its share of the join) add up to its sum rule, 1, to this: the same
# size as TASK_MISSING_TOL, not calibrated. The two routes read different
# states at T > 0: the tail holds every charge within T of the head, TASK the
# lowest state only, and what the other states put above w_join is missing
TASK_TOL = 3e-3 # the Krylov stop of TASK (tip_task_poles): the curve TASK
# feeds changes by less than this, in units of its peak, at two consecutive
# checks. It follows the error bars of the route, not rounding: the plots
# carry basis_change, bounded at 0.05 of the peak and measured at 0.07 at
# maxm 256 on 20 orbitals, and this is an order of magnitude below them. A
# change between two checks underestimates the distance to the converged
# curve, so the bound is not 1e-2, and two checks are asked for
TASK_RESIDUAL = 1.0 # and every pole of the window that carries weight has a
# Ritz residual r below this times b|w|, the width of the log-Gaussian at its
# frequency: at most (r/x)^2 of the weight of a Ritz vector lies further than
# x from its Ritz value, so at most a quarter of it beyond two widths. A
# residual small against the broadening, not against rounding: on the test
# heads (a dimer on 6 and 8 Wilson sites) the largest ratio stays between
# 0.2 and 0.7 from 35 to 115 blocks while the curve changes by 1e-7 to
# 1e-9, since the interior Ritz values of a discretized band do not converge
# one by one, and a bound of 0.3 sent one of them to the cap
TASK_POLE_SHARE = 1e-3 # a pole carries weight when it holds more than this
# share of the weight TASK gives the window
TASK_EVERY = 5 # the stop is checked every this many Krylov blocks
TASK_GRID_REACH = 3.0 # the grid of the stop starts this many b below the
# lower edge of the TASK share in ln|w|, where the log-Gaussian of a pole
# at that edge is below 1e-4 of its peak
CHECK_B = 0.5 # the broadening b of nrgspectral.curve on which the changes are
# read, that of the measurements of section 5
CHECK_FLOOR_SHARE = 0.1 # largest floor of their T = 0 curves, over omega_k0
CHECK_LOW = 1e-3 # the grid of the curves starts at this times the scale of
# the last shell of the tail
CHECK_POINTS = 200 # and has this many points per sign, evenly in log|w|
TAIL_TASK_BAND = (0.5, 1.0) # the band of |w|, in units of w_join, where
# info["tail_against_task"] compares the tail and TASK, each without its
# share of the join: below w_join the tail is kept, and with Lambda = 2 the
# fade gives TASK a share from w_join/2 on. Chosen after the measurement of
# 2026-12-17 on the 10-orbital head (README, "What basis_change misses on
# the 10-orbital head"); no bound reads it, it is not calibrated
_NOT_SOURCE = ("head_source", "head_scan", "head_half", "head_sector_wf",
               "_head_multiplet") # what a source drops


def _source_copy(fc):
    """A deep copy of the chain fc without the head states it may hold
    (head_source, head_scan, head_half, head_sector_wf, and the multiplet
    measured by _head_multiplet): the chain a check solves again."""
    held = {k: fc.__dict__.pop(k) for k in _NOT_SOURCE if k in fc.__dict__}
    try:
        return copy.deepcopy(fc)
    finally:
        fc.__dict__.update(held)


def _source_of(s):
    """The unsolved chain the head state s was solved from (sector_state
    keeps it as head_source, charge_scan as head_scan["source"]), or
    None for an Export or a chain without one."""
    if isinstance(s, nrgmps.Export):
        return None
    src = getattr(s, "head_source", None)
    if src is None:
        scan = getattr(s, "head_scan", None)
        src = scan.get("source") if scan else None
    return src


def _check_sources(states):
    """Raise unless every head state of the list can be solved again at
    half its maxm (basis_change), before anything is solved: it needs the
    chain it was solved from and its state in the sector (sector_state
    keeps both)."""
    for s in states:
        if (_source_of(s) is None
                or getattr(s, "head_sector_wf", None) is None):
            raise ValueError(
                "head_tail_poles(info=True): basis_change solves every head "
                "state again at maxm//2, warm from the state, but %s has no "
                "chain to solve it from or no state in its sector (use the "
                "states of sector_state or charge_scan, not an Export), or "
                "pass check_basis=False to go without this certificate"
                % ("an Export" if isinstance(s, nrgmps.Export)
                   else "a state"))
        if s.maxm < 2:
            raise ValueError("head_tail_poles(info=True): basis_change needs "
                             "maxm >= 2, got %r; pass check_basis=False"
                             % (s.maxm,))


def _half_sweeps(nsweeps):
    """The sweeps of the warm solve of a half head (_half_state) for a
    head solved with nsweeps: min(nsweeps, max(HALF_SWEEPS_MIN, nsweeps
    // HALF_SWEEPS_DIV))."""
    return int(min(nsweeps, max(HALF_SWEEPS_MIN, nsweeps//HALF_SWEEPS_DIV)))


def _half_state(s):
    """The head state s at half its bond dimension, the half head of
    basis_change (the author's pick of 2026-12-17): its own state in the
    sector (head_sector_wf), cut to s.maxm//2 by an SVD sweep and swept
    _half_sweeps(s.nsweeps) times at s.maxm//2 in its sector, on a new copy
    of its source (_source_of, _solve_sector). The full state is not
    touched. Since the start is the full state, the half state carries no
    start noise of its own, so basis_change does not read the start of a
    second solve; the spread of the starts is that of the charge scan
    (_start_spread). It is not always the lowest state at maxm//2 (a
    trimer head on v3 has one 1.04e-4 lower, which a cold start finds
    in 2 of 10 solves). The half head keeps its own sweep record, energy and
    maxm, as every state of sector_state does. Cached on s in head_half.
    Its warnings are not shown: that the state at half the bond dimension
    is worse is what basis_change measures."""
    import warnings
    m = s.maxm//2
    cache = s.__dict__.setdefault("head_half", {})
    sweeps = _half_sweeps(s.nsweeps)
    key = (m, sweeps)
    if key not in cache:
        sec = s.head_sector
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            cache[key] = _solve_sector(_source_of(s), sec["Nf"], sec["Sz"],
                                       maxm=m, nsweeps=sweeps, start=s)[0]
    return cache[key]


def _head_derivative(c, dz):
    """dH/dx of the Wilson sites of the head chain c, from the derivatives
    dz = (deps, dt) of the whole chain it starts (None without them)."""
    if dz is None:
        return None
    nh = len(c.wilson)
    return nrgmps.chain_derivative(c, c.wilson, dz[0][:nh], dz[1][:nh - 1])


def _task_stage(head, tips, nkry, w_join, window, join, T=0.0, b=CHECK_B,
                task_tol=None, dz=None, b_min=None, omega0=None):
    """TASK of every tip of head_tail_poles on one head, {name + "_up":
    the dict of tip_task_poles}, with the Krylov stop at task_tol on the
    curve it feeds at T and b. head is the solved chain (the inline
    route: tip_task_poles, with its cache on the chain) or the saved
    inputs of _head_task_inputs (finish_task: _tip_task_run on them,
    whose keys finish_task checks first, _check_task_key). Both routes
    end in _tip_task_run, so the stop, the e0 guard and the certificate
    are one code. dz, the derivatives of the chain of adaptive
    broadening, gives the inline route the slopes of the poles (the saved
    inputs carry their own arrays), and b_min and omega0 are what the
    adaptive stop reads beside b (_TaskStop)."""
    tk, done = {}, {}
    for name, u in tips.items():
        if isinstance(head, dict):
            if int(u) not in done:
                done[int(u)] = _tip_task_run(head, u, nkry, task_tol, w_join,
                                             window, join, T, b, b_min=b_min,
                                             omega0=omega0)
                p = done[int(u)]
            else: # as the cache of the inline route: a copy
                p = copy.deepcopy(done[int(u)])
        else:
            p = tip_task_poles(head, u, nkry=nkry, tol=task_tol,
                               w_join=w_join, window=window, join=join, T=T,
                               b=b, derivative=_head_derivative(head, dz),
                               b_min=b_min, omega0=omega0)
        tk[name + "_up"] = p
    return tk


def _join_poles(by_operator, tips, tk, w_join, window, join, sens=None):
    """The poles of each tip of head_tail_poles: those of the tail
    (by_operator of tail_poles) below w_join and those of TASK (tk, of
    _task_stage, None for none) above it, joined by nrgmps.join_share.
    Returns (by_operator, tail weight per tip). With sens, the
    sens_by_operator of an adaptive tail, every pole keeps its own r
    under its share: the third return is {tip: (r, residual)} aligned
    with by_operator, the residual 0 for a tail pole and the Ritz
    residual for a TASK pole, whose r comes from its slope
    (_task_sens)."""
    by_op, tail_weight, rr = {}, {}, {}
    for name in tips:
        key = name + "_up"
        o, w = by_operator[key]
        tail_weight[key] = float(np.sum(w))
        f = nrgmps.join_share(o, w_join, window,
                              join if tk is not None else "cut")
        sel = f > 0.0
        om, wt = [o[sel]], [w[sel]*f[sel]]
        if sens is not None:
            sn = [np.asarray(sens[key], dtype=float)[sel]]
            rs = [np.zeros(int(np.sum(sel)))]
        if tk is not None:
            p = tk[key]
            g = 1.0 - nrgmps.join_share(p["omega"], w_join, window, join)
            selp = g > 0.0
            om.append(p["omega"][selp])
            wt.append(p["weight"][selp]*g[selp])
            if sens is not None:
                sn.append(_task_sens(p)[selp])
                rs.append(np.nan_to_num(np.asarray(p["residual"], float),
                                        nan=np.inf)[selp])
        by_op[key] = (np.concatenate(om), np.concatenate(wt))
        if sens is not None:
            rr[key] = (np.concatenate(sn), np.concatenate(rs))
    if sens is not None:
        return by_op, tail_weight, rr
    return by_op, tail_weight


def _task_sens(p):
    """r of every pole of a TASK result of _task_stage: from its slope
    (ysrtk.zaverage.pole_sensitivity), 1 where the run gave none."""
    from .ysrtk import zaverage
    if p.get("slope") is None:
        return np.ones(len(p["omega"]))
    return zaverage.pole_sensitivity(p["omega"], p["slope"])[0]


def _gated(by_op, rr, T, b, omega0=None, omega_N=None, b_min=None,
           edge=None):
    """The poles of by_op with the r each is broadened with at b,
    {tip: (omega, weight, r)}: rr ({tip: (r, residual)} of _join_poles)
    through the gate of ysrtk.zaverage.task_sensitivity at b and b_min
    (None: nrgspectral.B_MIN), the b_min the curve is broadened with, and
    the omega0 of nrgspectral.curve at T, and with edge (the task_edge of
    the result) r = 1 at and above it. Without rr, by_op as it is."""
    if rr is None:
        return by_op
    from .ysrtk import zaverage
    out = {}
    for k, (om, wt) in by_op.items():
        w0 = nrgspectral._curve_omega0(np.asarray(om, dtype=float), T,
                                       omega_N, omega0, True)
        out[k] = (om, wt, zaverage.task_sensitivity(om, rr[k][0], rr[k][1],
                                                    b, w0, b_min=b_min,
                                                    edge=edge))
    return out


def _check_grid(c, tail):
    """The default grid es of the certificates of head_tail_poles: CHECK_POINTS
    energies per sign, evenly in log|w|, from CHECK_LOW times the scale of
    the last shell of the tail (an NRGSpectrum of tail_poles) to the band
    edge, read off the Wilson chain as twice its largest hopping (on the
    zp mesh at Lambda = 2 the first hopping is 0.545 D). _reach_poles
    carries it on to the poles above that edge."""
    t = np.abs(np.concatenate([np.ravel(c.wilson_chain[1]),
                               np.ravel(tail.t)]))
    hi = 2.0*float(np.max(t)) # the chain holds no D, so this stands in
    lo = min(CHECK_LOW*float(tail.omega_n[-1]), CHECK_LOW*hi)
    x = np.logspace(np.log10(lo), np.log10(hi), CHECK_POINTS)
    return np.concatenate([-x[::-1], x])


def _reach_poles(es, by_op, b):
    """The grid es of _check_grid carried on, at its own spacing in log|w|,
    to TASK_GRID_REACH b above the largest pole of by_op that holds more
    than TASK_POLE_SHARE of the |weight| of its tip, as _TaskStop does: a
    cluster of large U or a deep level has its lines above the band, and a
    peak and a change read below them certify nothing. The points of es
    stay, so a grid that reaches already is returned as it is."""
    top = 0.0
    for p in by_op.values():
        om, wt = np.abs(np.asarray(p[0], float)), np.abs(np.asarray(p[1]))
        sel = wt > TASK_POLE_SHARE*float(np.sum(wt))
        if np.any(sel):
            top = max(top, float(np.max(om[sel])))
    x = es[len(es)//2:]
    if not (np.isfinite(top) and top > 0.0):
        return es
    step = np.log(x[-1]/x[0])/(len(x) - 1)
    n = int(np.ceil(np.log(top/x[-1])/step + TASK_GRID_REACH*b/step))
    if top <= x[-1] or n < 1: # the lines are inside the grid
        return es
    y = x[-1]*np.exp(step*np.arange(1, n + 1))
    return np.concatenate([-y[::-1], es, y])


def _read_scales(tail):
    """(omega_N, floor) that the certificates read a T = 0 curve with: the
    scale of the last shell of the tail as the crossover of the kernel and
    FLOOR times it as the lowest |w|, as cluster_didv reads the result. A
    pole far below the last shell is a line of the finite chain, and
    broadened at its own energy it stood many times above the spectrum and
    took the place of its peak. On a short chain the floor stays at
    CHECK_FLOOR_SHARE omega_k0, below the energies the certificates
    compare. (None, None) for a tail that records no shells; at T > 0
    neither is read."""
    omega_n = getattr(tail, "omega_n", None)
    if omega_n is None:
        return None, None
    omega_N = float(omega_n[-1])
    return omega_N, min(nrgspectral.FLOOR*omega_N,
                        CHECK_FLOOR_SHARE*float(tail.omega_k0))


def _curves(by_op, es, T, b, b_min=None, omega_N=None, floor=None):
    """nrgspectral.curve of every tip at T and b (and b_min for poles
    with an r, None: nrgspectral.B_MIN), at T = 0 with omega_N and floor
    (_read_scales); the tips that broaden with one omega0 share one kernel
    (nrgspectral.curves)."""
    return nrgspectral.curves(es, by_op, T=T, b=b, omega_N=omega_N,
                              floor=floor,
                              b_min=nrgspectral.B_MIN if b_min is None
                              else b_min)


def _change(A, B, peak, sel=None):
    """max |A - B| of each tip over the energies sel (default all), in units
    of peak[tip], with "max" over the tips."""
    out = {}
    for k in A:
        d = np.abs(A[k] - B[k])
        if sel is not None:
            d = d[sel]
        dmax = float(np.max(d)) if len(d) else 0.0
        out[k] = dmax/peak[k] if peak[k] > 0.0 else (0.0 if dmax == 0.0
                                                      else np.inf)
    out["max"] = out[_worst(out)] if out else 0.0
    return out


def _magnitude(x):
    """x for the order of _worst, with NaN above every number."""
    return np.inf if np.isnan(x) else x


def _worst(values):
    """The key of the largest value of the dict values ("max" left out),
    NaN counted as the largest, so that a certificate that is not a number
    is the one a warning names."""
    return max((k for k in values if k != "max"),
               key=lambda k: _magnitude(values[k]))


def _over(x, bound):
    """A certificate x fails its bound: above it, or not a number (NaN
    fails too, where x > bound would be False)."""
    return not x <= bound


def _join_window(c, k0, wilson, window, Lambda, needed):
    """The window of the fade join: window, else Lambda, else Lambda read
    off the slope of log|t| of the nonzero Wilson hoppings from k0 on,
    t_n ~ Lambda^(-n/2). Checked before any solve, and only when the join
    uses it (needed); otherwise window or Lambda as given, or None. A
    decoupled site (a zero hopping) is left out of the slope, which an
    infinite window would otherwise turn into a spectrum with no poles."""
    if window is None and Lambda is not None:
        window = float(Lambda)
    if window is None and needed:
        t = c.wilson_chain[1] if wilson is None else wilson[1]
        tw = np.abs(np.asarray(t, dtype=float).ravel())[k0:]
        idx = np.nonzero(tw)[0]
        if len(idx) < 3:
            raise ValueError("head_tail_poles: the window of the fade join "
                             "needs three nonzero Wilson hoppings from k0 on; "
                             "pass Lambda= or window=")
        i0, i1 = int(idx[0]), int(idx[-1])
        window = float((tw[i0]/tw[i1])**(2.0/(i1 - i0)))
    if window is not None and not (np.isfinite(window) and window > 1.0):
        raise ValueError("head_tail_poles: the window of the fade join must "
                         "be finite and above 1, got %r" % (window,))
    return window


def _real_above(x, low):
    """x is a real number (not a bool), finite and above low."""
    if isinstance(x, (bool, np.bool_)) or not isinstance(
            x, (numbers.Real, np.floating, np.integer)):
        return False
    return bool(np.isfinite(x) and x > low)


def _is_int(x):
    return isinstance(x, (int, np.integer)) and not isinstance(
        x, (bool, np.bool_))


def _check_tail_args(b=CHECK_B, es=None, join="fade", window=None, task=True,
                     states="auto", keep=None, nkry=90, task_tol=TASK_TOL,
                     w_join=None, join_factor=None, where="head_tail_poles"):
    """The keywords of head_tail_poles that only a late step reads (the
    certificates, the join, TASK), checked before anything is solved:
    by head_tail_poles before any tail, sector state or TASK, and by
    _check_public, so that cluster_poles and cluster_didv refuse before
    the head chain is built. A ValueError for: b (the broadening of the
    certificates) not finite and > 0; es given and not a non-empty 1d
    array of finite energies; join not one of nrgmps.JOINS; window given
    and not finite and above 1; task not True, False or "defer" (None, 1
    or "later" are refused, not read as true or false); states not
    "auto", None or a list (or tuple) of states; keep not None nor an
    integer >= 1; nkry not an integer >= 1; task_tol given and not finite
    and > 0; join_factor given and not finite and > 0, or given together
    with w_join."""
    if not _real_above(b, 0.0):
        raise ValueError("%s: b, the broadening of the certificates, must be "
                         "finite and > 0, got %r" % (where, b))
    if es is not None:
        try:
            x = np.asarray(es, dtype=float)
        except (TypeError, ValueError):
            x = None
        if x is None or x.ndim != 1 or len(x) == 0 or not np.all(
                np.isfinite(x)):
            raise ValueError("%s: es, the energies of the certificates, must "
                             "be a non-empty 1d array of finite numbers, got "
                             "%r" % (where, es))
    if not (isinstance(join, str) and join in nrgmps.JOINS):
        raise ValueError("join must be one of %s, got %r"
                         % (nrgmps.JOINS, join))
    if window is not None and not _real_above(window, 1.0):
        raise ValueError("%s: the window of the fade join must be finite and "
                         "above 1, got %r" % (where, window))
    if not (isinstance(task, (bool, np.bool_))
            or (isinstance(task, str) and task == "defer")):
        raise ValueError("task must be True, False or \"defer\", got %r"
                         % (task,))
    if not (states is None or isinstance(states, (list, tuple))
            or (isinstance(states, str) and states == "auto")):
        raise ValueError("states must be \"auto\", None or a list of sector "
                         "states, got %r" % (states,))
    if keep is not None and not (_is_int(keep) and keep >= 1):
        raise ValueError("%s: keep must be None or an integer >= 1, got %r"
                         % (where, keep))
    if not (_is_int(nkry) and nkry >= 1):
        raise ValueError("%s: nkry must be an integer >= 1, got %r"
                         % (where, nkry))
    if task_tol is not None and not _real_above(task_tol, 0.0):
        raise ValueError("%s: task_tol must be None or finite and > 0, got %r"
                         % (where, task_tol))
    if join_factor is not None:
        if not _real_above(join_factor, 0.0):
            raise ValueError("%s: join_factor must be None or finite and > 0, "
                             "got %r" % (where, join_factor))
        if w_join is not None:
            raise ValueError("%s: w_join= fixes the join, so join_factor is "
                             "not read; give w_join or join_factor, got "
                             "join_factor=%r" % (where, join_factor))


class ClusterHeadTailSpectrum(object):
    """Result of head_tail_poles: by_operator (per tip operator name +
    "_up", the joined poles (omega, weight): the tail below w_join, TASK
    above, both in the window with join="fade", each weight times its
    share of nrgmps.join_share), omega and weight (all tips together),
    tail (the NRGSpectrum of tail_poles), task (per tip operator the dict
    of the TASK poles, with "missing_weight" = 1 minus their weight, or
    None with task=False), w_join, window, join, omega_k0, k0, chi,
    basis, head_energy, sector, sector_energies, states (the sectors
    joined into the hand-over basis), sum_rule (1 per tip),
    tail_weight (per tip, the weight of its tail poles at every energy),
    joined_weight (per tip, the weight of its joined poles, 1 when the tail
    and TASK read the same state),
    T and su2 (that of the tail: the measured multiplet of the head and
    of the states and the members joined, None without them). An adaptive
    call adds sens_by_operator, residual_by_operator, window_sens and
    task_edge (zaverage.EDGE_HOPPINGS times the largest hopping of the
    Wilson chain of the head, at and above which no pole is narrowed:
    _gated, didv_from_twists)."""

    def __init__(self, **kw):
        self.__dict__.update(kw)


def _task_lower_edge(w_join, window, join):
    """The lower edge of the energies where TASK enters the joined
    spectrum: w_join/window with join="fade", w_join with "cut", None
    without a join (TASK alone)."""
    if w_join is None:
        return None
    return w_join/window if join == "fade" else w_join


def _wilson_hmax(c):
    """The largest |hopping| of the Wilson chain of the head c (0 for a
    chain with none): all that _TaskStop reads of the chain, its band edge
    being twice that, as in _check_grid."""
    t = np.abs(np.ravel(c.wilson_chain[1]))
    return float(np.max(t)) if len(t) else 0.0


class _TaskStop(object):
    """The stop of one TASK run (one spin of tip_task_poles), called by
    nrgmps.task_poles every TASK_EVERY blocks with the poles it would
    return at that size (p: omega, weight, residual, blocks).

    The curve is the one TASK feeds: its poles weighted by the share
    1 - nrgmps.join_share that the join gives them (1 without a join),
    broadened by nrgspectral.curve at T and b as the certificates of
    head_tail_poles broaden them, on a grid of CHECK_POINTS energies per
    sign evenly in log|w|. The grid runs from TASK_GRID_REACH b below the
    lower edge of the share in ln|w| (CHECK_LOW times its top without a
    join) to the band edge of _check_grid, or to the largest pole of the
    first check times exp(TASK_GRID_REACH b) when that is higher (the
    bands of a cluster can lie above the band of the metal); it is fixed
    at the first check, so that every check compares curves on one grid.
    The crossover omega0 of the kernel is the default of curve with no
    omega_N: the smallest pole at T = 0, T/4 at T > 0.

    A check reads the change of the curve since the previous check, max
    |A - A_prev| over the peak of A, and the largest residual ratio r/(b
    max(|w|, edge)) of the poles that reach the window and carry weight: a
    Ritz value w with residual r has an eigenvalue in [|w| - r, |w| + r],
    so a pole reaches the window when |w| + r is at least its lower edge
    (the rule of kondospectrumtk.krylovkondo.block_krylov, whose window
    has an upper edge instead), and it carries weight when its weight is
    above TASK_POLE_SHARE of the weight TASK gives the window. The run
    stops when the change is below tol at two consecutive checks and the
    ratio is below TASK_RESIDUAL at the last one. hmax is the largest
    |hopping| of the Wilson chain of the head (_wilson_hmax), the one
    number the stop reads of the chain, so that it runs on saved inputs
    as well.

    adaptive=True (an adaptive call, whose TASK carries the derivative
    arrays) reads the change of the adaptive curve instead: the poles at
    the r of their slopes through the gate of
    ysrtk.zaverage.task_sensitivity at b and b_min (None:
    nrgspectral.B_MIN), broadened with their own widths, as the curve of
    the call is. The fixed curve at b has lines of width b where the
    adaptive one has b r, so it moved by 1.3e-4 between checks where the
    adaptive curve moved by 2e-3 to 1.8e-2 (the head of three spins of
    "Phase 4, measured"). The slopes cost one application of dH/dx per
    Ritz vector, so they are formed from the first check at which the
    fixed curve passes tol on, and at every check after it (the caller
    hands __call__ a function that forms them, slopes); the run stops
    when the adaptive change is below tol at two consecutive checks with
    slopes and the residual ratio passes. A check without slopes records
    the change of the fixed curve and does not count. slopes_from (an
    observer that never stops the run, nrgmps._task_certificate) forms
    the slopes only at the checks of at least that many blocks, so that
    the last two checks and the poles returned carry them, whatever the
    fixed curve does.

    The adaptive curve is that of the result: omega0 (required with
    adaptive) is the omega0 the result is broadened with, never read from
    the poles (tip_task_poles: tail.omega_n[-1] at T = 0 with a join, T/4
    at T > 0, the last hopping with no join), and no pole at or above
    zaverage.EDGE_HOPPINGS times hmax is narrowed (task_sensitivity,
    edge). The smallest TASK pole with a share, which the stop took
    before, was about 0.15 on the test dimer where the result reads 2.8e-3
    to 4.7e-3, and omega0 floors every width, so the stop saw 0.30 at
    |w| = 0.5 where the result has 0.015 to 0.1."""

    def __init__(self, hmax, tol, w_join, window, join, T, b,
                 adaptive=False, b_min=None, slopes_from=None, omega0=None):
        self.hmax, self.tol = float(hmax), float(tol)
        self.T, self.b = float(T), float(b)
        self.w_join, self.window, self.join = w_join, window, join
        self.edge = _task_lower_edge(w_join, window, join)
        self.es = self.lo = self.prev = None
        self.below = 0
        self.checks = [] # dict(blocks, change, residual) of every check
        self.adaptive = bool(adaptive)
        self.b_min = nrgspectral.B_MIN if b_min is None else float(b_min)
        self.started = False # the checks carry slopes from here on
        self.prev_a = None # the adaptive curve of the last check
        self.slopes_from = slopes_from
        if self.adaptive and omega0 is None:
            raise ValueError("_TaskStop(adaptive=True) needs the omega0 of "
                             "the curve of the result, never one read from "
                             "the poles")
        self.omega0 = None if omega0 is None else float(omega0)

    def share(self, om):
        if self.w_join is None:
            return np.ones(len(om))
        return 1.0 - nrgmps.join_share(om, self.w_join, self.window,
                                       self.join)

    def _grid(self, top):
        hi = max(2.0*self.hmax, top*np.exp(TASK_GRID_REACH*self.b))
        if hi <= 0.0:
            hi = 1.0
        if self.edge is not None and self.edge > 0.0:
            lo = self.edge*np.exp(-TASK_GRID_REACH*self.b)
        else:
            lo = CHECK_LOW*hi
        lo = min(lo, 0.5*hi)
        x = np.logspace(np.log10(lo), np.log10(hi), CHECK_POINTS)
        return np.concatenate([-x[::-1], x]), lo

    def measure(self, p):
        """(change, residual ratio) of the poles p against the last
        check; the curve of p becomes the last check."""
        om = np.asarray(p["omega"], dtype=float)
        wt = np.asarray(p["weight"], dtype=float)
        r = p.get("residual")
        r = (np.zeros(len(om)) if r is None
             else np.abs(np.asarray(r, dtype=float)))
        g = self.share(om)
        sel = g > 0.0
        if self.es is None:
            top = float(np.max(np.abs(om[sel]))) if np.any(sel) else 0.0
            self.es, self.lo = self._grid(top)
        A = (nrgspectral.curve(self.es, om[sel], wt[sel]*g[sel], T=self.T,
                               b=self.b)
             if np.any(sel) else np.zeros(len(self.es)))
        peak = float(np.max(np.abs(A)))
        if self.prev is None:
            change = np.inf
        else:
            d = float(np.max(np.abs(A - self.prev)))
            change = d/peak if peak > 0.0 else (0.0 if d == 0.0 else np.inf)
        self.prev = A
        edge = self.edge if self.edge is not None else 0.0
        win = float(np.sum(wt[sel]*g[sel]))
        reach = np.abs(om) + r >= edge
        heavy = wt > TASK_POLE_SHARE*win if win > 0.0 else wt > 0.0
        test = reach & heavy
        scale = self.b*np.maximum(np.abs(om), max(edge, self.lo))
        ratio = float(np.max(r[test]/scale[test])) if np.any(test) else 0.0
        return change, ratio

    def adaptive_change(self, p, slope):
        """The change of the adaptive curve of the poles p with their
        slopes against the last check that had them (inf at the first);
        the curve of p becomes the last one."""
        from .ysrtk import zaverage
        om = np.asarray(p["omega"], dtype=float)
        wt = np.asarray(p["weight"], dtype=float)
        r = p.get("residual")
        r = (np.zeros(len(om)) if r is None
             else np.abs(np.asarray(r, dtype=float)))
        g = self.share(om)
        sel = g > 0.0
        if not np.any(sel):
            A = np.zeros(len(self.es))
        else:
            sens = zaverage.task_sensitivity(
                om[sel], zaverage.pole_sensitivity(om, slope)[0][sel],
                r[sel], self.b, self.omega0, b_min=self.b_min,
                edge=zaverage.EDGE_HOPPINGS*self.hmax)
            A = nrgspectral.curve(self.es, om[sel], wt[sel]*g[sel],
                                  T=self.T, b=self.b, sens=sens,
                                  b_min=self.b_min, omega0=self.omega0)
        peak = float(np.max(np.abs(A)))
        if self.prev_a is None:
            change = np.inf
        else:
            d = float(np.max(np.abs(A - self.prev_a)))
            change = d/peak if peak > 0.0 else (0.0 if d == 0.0 else np.inf)
        self.prev_a = A
        return change

    def __call__(self, p, slopes=None):
        """One check of the poles p; slopes (adaptive only) forms their
        slopes when the check needs them, or p carries them already (the
        poles returned by the run)."""
        change, ratio = self.measure(p)
        fixed = change
        if self.adaptive:
            if self.slopes_from is not None:
                self.started = int(p.get("blocks", -1)) >= self.slopes_from
            elif not self.started and change <= self.tol:
                self.started = True
            slope = None
            if self.started:
                slope = p.get("slope")
                if slope is None and slopes is not None:
                    slope = slopes()
            if slope is not None:
                change = self.adaptive_change(p, slope)
                self.below = self.below + 1 if change <= self.tol else 0
            else: # no slopes at this check: it does not count
                self.below = 0
        else:
            self.below = self.below + 1 if change <= self.tol else 0
        held = ("change" if self.below < 2 else
                ("residual" if not ratio <= TASK_RESIDUAL else None))
        self.checks.append(dict(blocks=int(p.get("blocks", -1)),
                                change=float(change), residual=ratio,
                                held=held, change_fixed=float(fixed)))
        return held is None


def _task_run(inputs, hmax, nkry, tol, w_join, window, join, T, b,
              b_min=None, omega0=None):
    """One TASK run of tip_task_poles (one spin, inputs the dict of
    nrgmps.task_inputs, hmax that of _wilson_hmax) with the Krylov stop of
    _TaskStop at tol (None: nkry blocks, no stop). Returns (p, krylov),
    p the dict of nrgmps.task_poles and krylov the certificate of the
    poles returned: blocks (built), stopped (the stop ended it before
    nkry), exhausted (the Krylov space was exhausted before nkry, so the
    poles are exact on the tangent space), change (from the curve of the
    last check inside the run to the curve of the poles returned) and
    residual (the largest residual ratio of the poles returned that enter
    the gate), both None with tol=None; held (what keeps the poles
    returned from the stop: "change", "residual", or None), checks (the
    number of checks, the one of the poles returned included) and
    converged (None with tol=None).

    The certificate describes the poles returned, which are not those of
    the last check: a stopped run returns one block more than the poles
    it accepted, and a run at the cap returns nkry blocks. So the poles
    returned are measured once more. A stopped run is converged when they
    pass the residual gate (Ritz residuals are not monotone pole by pole,
    so the larger space can fail it; it is kept, as the larger space,
    and not converged); a run at the cap is converged when that measure
    passes the whole stop, the change at two checks in a row included,
    and an exhausted space always is. With the derivative arrays in
    inputs the stop reads the adaptive curve at b, b_min and omega0
    (_TaskStop, adaptive)."""
    if tol is None:
        p = nrgmps.task_poles_from_inputs(inputs, nkry=nkry)
        res = p.get("residual")
        exhausted = res is not None and not np.any(np.asarray(res) != 0.0)
        return p, dict(blocks=int(p.get("blocks", nkry)), stopped=False,
                       exhausted=bool(exhausted), change=None,
                       residual=None, held=None, checks=0, converged=None)
    st = _TaskStop(hmax, tol, w_join, window, join, T, b,
                   adaptive=inputs.get("Wd") is not None, b_min=b_min,
                   omega0=omega0)
    p = nrgmps.task_poles_from_inputs(inputs, nkry=nkry, stop=st,
                                      every=TASK_EVERY)
    stopped = bool(p.get("stopped", False))
    res = p.get("residual")
    exhausted = (not stopped and res is not None
                 and not np.any(np.asarray(res) != 0.0))
    blocks = int(p.get("blocks", nkry))
    if not st.checks or st.checks[-1]["blocks"] != blocks:
        st(p) # the poles returned, against the last check
    last = st.checks[-1]
    if exhausted:
        held = None
    elif stopped:
        held = "residual" if not last["residual"] <= TASK_RESIDUAL else None
    else:
        held = last["held"]
    return p, dict(blocks=blocks, stopped=stopped, exhausted=bool(exhausted),
                   change=last["change"], residual=last["residual"],
                   held=held, checks=len(st.checks),
                   converged=held is None)


def _change_text(change):
    """The change of the curve of a Krylov certificate, in words: inf is
    an adaptive curve read at one check only, since its slopes start at
    the check where the fixed curve passes (_TaskStop)."""
    if change is not None and not np.isfinite(change):
        return ("was read at one check only (the adaptive curve, whose "
                "slopes start where the fixed curve passes)")
    return "changed by %.3g of its peak at the last check" % (change,)


def _merge_krylov(runs, tol, nkry):
    """The certificate of tip_task_poles from those of its two runs."""
    def worst(k):
        x = [r[k] for r in runs if r[k] is not None]
        return float(max(x)) if x else None
    conv = [r["converged"] for r in runs]
    return dict(tol=tol, nkry=int(nkry),
                blocks=[r["blocks"] for r in runs],
                stopped=[r["stopped"] for r in runs],
                exhausted=[r["exhausted"] for r in runs],
                held=[r["held"] for r in runs],
                checks=[r["checks"] for r in runs],
                change=worst("change"), residual=worst("residual"),
                converged=(None if tol is None else all(conv)))


def tip_task_poles(c, u, nkry=90, tol=None, w_join=None, window=None,
                   join="fade", T=0.0, b=CHECK_B, derivative=None,
                   b_min=None, omega0=None):
    """TASK poles of the spectrum of a^dag_{u up} of the orbital u on the
    head state c, averaged with that of a^dag_{u dn}, as the tail averages
    (Q, 2Sz) with (Q, -2Sz) at B = 0: one block Krylov space of at most
    nkry blocks per spin (nrgmps.task_poles, with the MPO of H compressed,
    compress_h=True), started from P a^dag_{u s}|GS> and P a_{u s}|GS>,
    each weight times 1/2. The electron poles are at +w, the hole poles at
    -w, as in the tail. Returns a dict with omega, weight, residual (the
    Ritz residual of each pole, NaN when task_poles gave none), sum_rule
    (1),
    missing_weight (1 minus the weights: the part of a^dag_{u s}|GS> and
    a_{u s}|GS> outside the one-site tangent space, which the size of the
    Krylov space does not change, since the starts are in it), dimension
    (per spin), e0 and krylov, the certificate of the Krylov space.

    The Krylov stop (tol, None for nkry blocks with no stop, the default
    of a direct call; head_tail_poles passes TASK_TOL). Each spin is a
    separate run with its own stop (_TaskStop), which reads the curve that
    TASK feeds: the poles weighted by 1 - nrgmps.join_share(w_join,
    window, join), broadened at T and b. The run stops when that curve
    changes by less than tol of its peak at two consecutive checks
    (TASK_EVERY blocks apart) and every pole of the window that carries
    weight has a Ritz residual below TASK_RESIDUAL times b|w|. The bound
    follows the error bars of the route (TASK_TOL). nkry is the cap: a
    run that reaches it without the stop is returned as it is, and
    head_tail_poles warns naming nkry. krylov = dict(tol, nkry, blocks,
    stopped, exhausted, held and checks (per spin; held says what keeps
    the poles returned from the stop, "change" or "residual", None
    otherwise; checks counts the measures, the poles returned included),
    change and residual (the largest over the spins of the change from
    the last check inside the run to the poles returned and of the
    residual ratio of the poles returned), converged (the poles returned
    of both runs pass the stop, _task_run; None with tol=None)).

    The head energy is checked first: TASK builds its tangent space on
    the state of the session, and if the session no longer held the
    sector state (a re-solve without the sector) every pole would belong
    to another state, so a mismatch above E0_TOL raises.

    The lowest Ritz energy of P(H - E0)P over both spins is kept as
    lowest_ritz. It is a Rayleigh quotient of a state of charge Nf -+ 1,
    so a negative one proves a state below the head: the head is not the
    lowest state over the charges, or its truncation error exceeds its
    gap to that charge (hole hunt of 2026-12-18, finding 10). Below
    -E0_TOL of the head energy it warns, unless the head carries the
    record of charge_scan, whose own warning judges the sector of a
    sector= head (head_scan, saved with the inputs as scanned).

    The result is kept on c under u, nkry, tol, the join (w_join, window,
    join), T, b, the head energy and maxm, and the backend and precision
    of the run (_run_setting), since TASK does not depend on the tail: a scan over keep of one head reads it once (the size ladder
    of mps_gpu_plan.md ran TASK again at every keep, most of its time).
    A change of k0 or of the join moves the window, and so the stop, and
    runs TASK again. Copies are returned.

    The call is the export of the head (_head_task_inputs, host arrays)
    and the run on it (_tip_task_run), the two halves that the deferred
    route of head_tail_poles runs in two processes.

    derivative (None by default), dH/dx of the head chain
    (nrgmps.chain_derivative), adds "slope", dw/dx of every pole
    (nrgmps.task_poles_from_inputs), for adaptive broadening, and the
    Krylov stop then reads the adaptive curve at b and b_min (None:
    nrgspectral.B_MIN, _TaskStop). The key of the cache then carries the
    flag of _tip_task_key with b_min and a digest of the terms of the
    derivative (_operator_digest), so another derivative on the same
    head runs TASK again; with the flag alone a second derivative got the
    slopes of the first. A derivative whose terms have no plain spelling
    is not cached. omega0 is the omega0 of the curve the result is read
    with, which the adaptive stop reads too: head_tail_poles passes
    tail.omega_n[-1] at T = 0 and T/4 at T > 0, and None takes T/4 at
    T > 0 and the last hopping of the Wilson chain of c at T = 0
    (zaverage._default_omega0); it joins the key. With the derivative,
    krylov also holds edge (zaverage.EDGE_HOPPINGS times the largest
    hopping, above which no pole is narrowed) and edge_share (the weight
    share of the poles at or above it with r < 1, which keep b)."""
    # the setting of the run is in the key of this cache only: the saved
    # inputs of the deferred route are finished on any backend
    digest = None if derivative is None else _operator_digest(derivative)
    if derivative is not None and omega0 is None:
        omega0 = _stop_omega0(T, _last_hopping(c))
    key = _tip_task_key(u, nkry, tol, w_join, window, join, T, b,
                        getattr(c, "head_energy", None), c.maxm,
                        slopes=derivative is not None, b_min=b_min,
                        digest=digest, omega0=omega0) + _run_setting()
    cache = c.__dict__.setdefault("_tip_task_cache", {})
    keep = derivative is None or digest is not None
    if keep and key in cache:
        return copy.deepcopy(cache[key])
    # the derivative only when given, so that a call without adaptive is
    # the call of before
    extra = {} if derivative is None else {"derivative": derivative}
    run = {} if derivative is None else {"b_min": b_min, "omega0": omega0}
    out = _tip_task_run(_head_task_inputs(c, [u], **extra), u,
                        nkry, tol, w_join, window, join, T, b, **run)
    if keep:
        cache[key] = copy.deepcopy(out)
    return out


def _operator_digest(op):
    """A digest of the terms of the MultiOperator op (its coefficients,
    names and sites, as op.op spells them), None when a term holds an
    object without a plain spelling."""
    import hashlib
    text = repr(getattr(op, "op", None))
    if " at 0x" in text:
        return None
    return hashlib.sha1(text.encode()).hexdigest()


def _run_setting():
    """The backend and the precision a TASK run takes now, (name,
    precision), with "double" on NumPy, which reads no other: the part of
    the key of the inline cache of tip_task_poles that _tip_task_key
    leaves out. Without it a call in double after one in single on the
    same head got the single poles, with no warning (hole hunt of
    2026-12-18)."""
    from .pyitensor import backend
    return (backend.backend_name(),
            backend.task_precision() if backend.is_device() else "double")


def _tip_task_key(u, nkry, tol, w_join, window, join, T, b, head_energy,
                  maxm, slopes=False, b_min=None, digest=None, omega0=None):
    """The key of the TASK result of tip_task_poles, kept on the head and
    carried by the saved inputs of the deferred route. slopes: the inputs
    carry the derivative arrays (Wd) and the result the slopes of its
    poles, a property of the saved inputs (unlike the backend and the
    precision of a run, _run_setting); ("slopes", b_min, omega0) is
    appended only then, b_min and omega0 being what the adaptive stop
    reads beside b, so that a key without slopes is that of before.
    digest (the inline cache only) is the digest of the derivative, which
    the saved inputs hold as arrays."""
    key = (int(u), int(nkry), None if tol is None else float(tol),
           None if w_join is None else float(w_join),
           None if window is None else float(window), join, float(T),
           float(b), head_energy, maxm)
    if not slopes:
        return key
    bm = nrgspectral.B_MIN if b_min is None else float(b_min)
    w0 = None if omega0 is None else float(omega0)
    return key + (("slopes", bm, w0) if digest is None
                  else ("slopes", bm, w0, digest))


def _last_hopping(c):
    """|t| of the last hopping of the Wilson chain of the head c, its
    energy resolution, the omega0 of zaverage._default_omega0 at gap 0."""
    t = np.ravel(c.wilson_chain[1])
    if not len(t):
        raise ValueError("tip_task_poles: a head with no Wilson hopping "
                         "has no omega0 of its own; pass omega0")
    return abs(float(t[-1]))


def _stop_omega0(T, t_last):
    """The omega0 of the adaptive Krylov stop with no join: T/4 at T > 0,
    as nrgspectral.curve reads it there, and the last hopping t_last at
    T = 0."""
    return T/4.0 if T > 0.0 else float(t_last)


def _head_task_inputs(c, orbitals, derivative=None):
    """What TASK reads of the head c for the tip orbitals, as host arrays
    and plain values (no session): Ms and Ws of nrgmps.task_inputs (the
    state and H compressed, once per head), per orbital u in spins[u] the
    starts and sum rule of a^dag_{u up} and of a^dag_{u dn} (Wo, sums, nx),
    and the values the run reads of the chain: head_energy and tD (the e0
    guard), maxm (the key), hmax (the stop) and scanned (the head carries
    the record of charge_scan, whose warning judges its sector, so the
    sector guard of _tip_task_run stays silent). derivative, dH/dx of the
    head chain, adds Wd, its MPO arrays (nrgmps.task_inputs), once per
    head, and t_last (_last_hopping, the omega0 of an adaptive stop with
    no join)."""
    out = dict(head_energy=getattr(c, "head_energy", None),
               tD=getattr(c, "tD", 0.0), maxm=c.maxm, hmax=_wilson_hmax(c),
               scanned=getattr(c, "head_scan", None) is not None,
               Ms=None, Ws=None, spins={}, keys={})
    if derivative is not None: # only then, so that the inputs of a call
        t = np.ravel(c.wilson_chain[1]) # without adaptive are as before
        out["t_last"] = abs(float(t[-1])) if len(t) else None
    for u in orbitals:
        if int(u) in out["spins"]:
            continue
        s = c.orbital_pos[u]
        x = nrgmps.task_inputs(c, [c.Cdagup[s], c.Cdagdn[s]],
                               compress_h=True, derivative=derivative)
        if out["Ms"] is None:
            out["Ms"], out["Ws"] = x["Ms"], x["Ws"]
            if derivative is not None:
                out["Wd"] = x["Wd"]
        out["spins"][int(u)] = [dict(Wo=[x["Wo"][i], x["Wo"][i + 2]],
                                     sums=[x["sums"][i]], nx=1)
                                for i in (0, 1)]
    return out


def _check_task_key(inputs, u, nkry, tol, w_join, window, join, T, b,
                    head, b_min=None, omega0=None):
    """Raise ValueError unless the saved TASK inputs of the orbital u were
    exported for this TASK (_tip_task_key: the cap, the tolerance, the
    join, T, b, and the head energy and maxm of the head it belongs to,
    head, recorded in phase A): poles stopped for another join, or of
    another head, would be joined without a word."""
    want = _tip_task_key(u, nkry, tol, w_join, window, join, T, b, *head,
                         slopes=inputs.get("Wd") is not None, b_min=b_min,
                         omega0=omega0)
    have = inputs["keys"].get(int(u))
    if have != want:
        raise ValueError("finish_task: the TASK inputs of orbital %d were "
                         "saved for %r, and the finish asks for %r "
                         "(u, nkry, task_tol, w_join, window, join, T, b, "
                         "head energy, maxm)" % (int(u), have, want))


def _tip_task_run(inputs, u, nkry=90, tol=None, w_join=None, window=None,
                  join="fade", T=0.0, b=CHECK_B, b_min=None, omega0=None):
    """The run part of tip_task_poles on the saved inputs of
    _head_task_inputs: one _task_run per spin, the e0 guard, and the
    output dict. It reads no chain, and runs on the pyitensor backend
    that is set. With the derivative arrays and omega0 None, the omega0
    of the adaptive stop is that of _stop_omega0 (the saved t_last)."""
    if inputs.get("Wd") is not None and omega0 is None:
        if inputs.get("t_last") is None and T == 0.0:
            raise ValueError("tip_task_poles: a head with no Wilson hopping "
                             "has no omega0 of its own; pass omega0")
        omega0 = _stop_omega0(T, inputs.get("t_last"))
    om, wt, res, dims, sums, runs, checks = [], [], [], [], 0.0, [], []
    lows = [] # the lowest Ritz energy of each run, its electron poles
    slopes, seconds = [], 0.0
    e0 = None
    for spin in inputs["spins"][int(u)]:
        x = dict(spin, Ms=inputs["Ms"], Ws=inputs["Ws"])
        if inputs.get("Wd") is not None:
            x["Wd"] = inputs["Wd"]
        p, kr = _task_run(x, inputs["hmax"], nkry, tol, w_join, window, join,
                          T, b, b_min=b_min, omega0=omega0)
        runs.append(kr)
        checks.append(p.get("precision"))
        if e0 is None:
            e0 = p["e0"]
            ref = inputs["head_energy"]
            if ref is not None:
                scale = max(abs(ref), abs(inputs["tD"]), 1e-300)
                if abs(e0 - ref) > E0_TOL*scale:
                    raise RuntimeError(
                        "tip_task_poles: the session holds a state of energy "
                        "%.12g, not the head state (%.12g): TASK would read "
                        "another state" % (e0, ref))
        om.append(p["omega"])
        if p["dimension"] > 0:
            lows.append(float(np.min(p["omega"][:p["dimension"]])))
        wt.append(0.5*p["weight"])
        res.append(np.full(len(p["omega"]), np.nan) if p.get("residual")
                   is None else np.asarray(p["residual"], dtype=float))
        dims.append(p["dimension"])
        sums += 0.5*p["sum_rule"][0]
        if "slope" in p:
            slopes.append(p["slope"])
            seconds += p["slope_seconds"]
    om, wt = np.concatenate(om), np.concatenate(wt)
    # the lowest Ritz energy of P(H - E0)P over the runs: a Rayleigh
    # quotient of a state of charge Nf -+ 1, so a negative one proves a
    # state below the head (hole hunt of 2026-12-18, finding 10)
    ritz = min(lows) if lows else np.inf
    ref = inputs["head_energy"]
    scale = max(abs(e0 if ref is None else ref), abs(inputs["tD"]), 1e-300)
    if not inputs.get("scanned", False) and ritz < -E0_TOL*scale:
        warnings.warn(
            "tip_task_poles: TASK finds a state of charge Nf -+ 1 %.3g below "
            "the head state (the lowest Ritz energy of P(H - E0)P): the head "
            "is not in the lowest sector of the head chain, or its "
            "truncation error exceeds its gap to that charge; take the "
            "sector from charge_scan, or raise maxm (maxm=%d)"
            % (-ritz, inputs["maxm"]), RuntimeWarning, stacklevel=2)
    out = dict(omega=om, weight=wt, residual=np.concatenate(res),
               sum_rule=sums, missing_weight=sums - float(np.sum(wt)),
               dimension=dims, e0=e0, krylov=_merge_krylov(runs, tol, nkry),
               precision=_worst_check(checks), lowest_ritz=ritz)
    if slopes:
        out.update(slope=np.concatenate(slopes), slope_seconds=seconds)
        edge, share = _edge_share(om, wt, out["slope"], inputs["hmax"])
        out["krylov"].update(edge=edge, edge_share=share)
    return out


def _edge_share(omega, weight, slope, hmax):
    """(edge, share) of the TASK poles of an adaptive call: the edge
    zaverage.EDGE_HOPPINGS hmax, above which no pole is narrowed, and the
    share of the |weight| of the poles at or above it whose r is below 1,
    which keep b there. Information, no warning."""
    from .ysrtk import zaverage
    edge = zaverage.EDGE_HOPPINGS*float(hmax)
    om = np.abs(np.asarray(omega, dtype=float))
    wt = np.abs(np.asarray(weight, dtype=float))
    r = zaverage.pole_sensitivity(omega, slope)[0]
    total = float(np.sum(wt))
    kept = float(np.sum(wt[(om >= edge) & (r < 1.0)]))
    return edge, (kept/total if total > 0.0 else 0.0)



def _worst_check(checks):
    """The check of nrgmps._single_precision_check of largest error among
    the runs of one tip (None for a run in double), None when every run
    was in double."""
    have = [x for x in checks if x is not None]
    if not have:
        return None
    return max(have, key=lambda x: -1.0 if x["error"] is None
               else x["error"])


def head_tail_poles(c, k0, tips, wilson=None, keep=2000, T=0.0,
                    basis=DEFAULT_BASIS, states="auto", tol=ENRICH_TOL,
                    export=None, task=True, nkry=90, w_join=None,
                    window=None, join="fade", Lambda=None, info=False,
                    check_basis=True, es=None, b=CHECK_B, su2="auto",
                    task_tol=TASK_TOL, join_factor=None, adaptive=False,
                    wilson_dz=None, b_min=None, **kwargs):
    """Poles of the spectra of a^dag_{u up} of the tip orbitals (tips:
    {name: orbital}) from the head state c: the NRG tail of tail_poles
    below w_join, and the TASK poles of the head (tip_task_poles, at most
    nkry blocks, with the Krylov stop at task_tol) above it, joined per tip by nrgmps.join_share, the route of
    nrgmps.head_tail_poles for spin heads and the author's pick of
    2026-12-11 (mps_gpu_plan.md section 11, pick 2). w_join defaults to
    omega_k0, the scale of the hand-over shell, and join_factor (None by
    default, an opt-in of 2026-12-17 for the calibration of the join)
    moves it to join_factor times omega_k0, so that TASK takes the
    energies from that scale on (README of
    docs/new_methods/impurity_cluster_nrg, "What basis_change misses on
    the 10-orbital head"); it is refused with w_join=. join="fade"
    (default) is a cosine in log|w| from w_join/window to w_join*window,
    "cut" a step at w_join. window defaults to Lambda, the discretization
    of the Wilson chain; without Lambda= it is estimated from the slope
    of log|t| of the Wilson hoppings from k0 on, t_n ~ Lambda^(-n/2),
    which is only rough on a short chain (1.15 for Lambda = 2 on 5
    sites), so pass Lambda= there. task=False keeps the tail below w_join only.
    task="defer" does everything but the TASK runs and returns a
    PendingTask, host data that pickles, with the TASK inputs of the head
    (and of the half head of basis_change with info=True);
    finish_task(pending), in this or another process and on any pyitensor
    backend, runs TASK and returns what this call returns inline. With
    info=True the solves of the certificates (the head at maxm//2 and the
    tail at k0 + 1) run before TASK, on both routes, so an error of TASK
    on the head (its e0 guard) raises after them.

    The Krylov space of TASK stops on the curve it feeds
    (tip_task_poles): its poles weighted by the share the join gives them
    and broadened at T and CHECK_B, as the certificates below read them by
    default (a b= or es= given for the certificates does not move the
    result). A run
    stops when that curve changes by less than task_tol (default TASK_TOL
    = 3e-3) of its peak at two consecutive checks, TASK_EVERY blocks
    apart, and every pole with weight in the window has a Ritz residual
    below TASK_RESIDUAL times b|w|. The bound follows the error bars of
    the route, not rounding: basis_change is bounded at 0.05 of the peak,
    and this is an order of magnitude below it. nkry is the cap; a run
    whose poles do not pass the stop is returned as it is, with a
    RuntimeWarning that names nkry and the change found. The first check
    has no curve before it and two changes in a row are asked for, so a
    run passes at the earliest with its third measure, at about 11 blocks
    (checks after 4 and 9 blocks and the poles returned): nkry below that
    always warns, unless the Krylov space is exhausted. task_tol=None
    builds nkry blocks with no stop.

    wilson, keep, T, basis, states (default "auto": the other sectors of
    the charge scan join the basis at T > 0), tol, export, su2 (default
    "auto": the members of the multiplet of a head or a state of S >= 1
    join the basis) and the extra keywords go to tail_poles. TASK is a T = 0 method on the lowest
    sector, so T has to be far below the lowest energy where it enters:
    a RuntimeWarning above a tenth of w_join/window ("fade") or of w_join
    ("cut"). It also has to be far below the energy of the next charge or
    spin state of the head: near a Coulomb step the states within T give
    their own lines above w_join, which TASK does not hold, and the weight
    of the joined poles below shows it. The head must be the lowest state of the head chain over
    the charges: a head of sector_state in a charge chosen by hand is
    checked by TASK only (tip_task_poles warns when it finds a state of
    charge Nf -+ 1 below the head), and a head of charge_scan by the
    scan. Returns a ClusterHeadTailSpectrum, and with info=True the
    pair (ClusterHeadTailSpectrum, info).

    Refused with a ValueError before any tail, sector state or TASK is
    solved (_check_tail_args): b not finite and > 0, es not a non-empty
    1d array of finite energies, join not "fade" or "cut", window not
    finite and above 1, task other than True, False or "defer" (None is
    refused, not read as False), states other than "auto", None or a
    list, keep other than None or an integer >= 1, nkry other than an
    integer >= 1, task_tol other than None or finite and > 0, join_factor
    other than None or finite and > 0, or given with w_join; an su2 that
    is not "auto", True or False, or True with the plain basis; and with
    info=True and check_basis, export= or a head without a source. The
    window of the fade join is found before states="auto" solves the
    sector states of T > 0, so a chain that cannot give it is refused
    before them too.

    The certificates (mps_gpu_plan.md section 7). Their bounds are
    provisional, not calibrated yet (the module constants below
    tail_poles). Each one above its bound gives one RuntimeWarning that
    names the keyword to raise and the value found; the result is
    returned all the same. These are cheap and always checked:
    ecut_next_min of the tail (tail_poles) below ECUT_NEXT_MIN warns
    naming keep; with basis="enriched" a tail weight off its sum rule 1
    by more than TAIL_WEIGHT_TOL warns naming maxm (the tail ground state
    is not the head state); a TASK missing weight above TASK_MISSING_TOL
    warns naming maxm: it is the part of a^dag|GS> and a|GS> outside the
    one-site tangent space, which nkry does not change; joined poles
    (joined_weight of the result) off the sum rule 1 of a tip by more than
    JOINED_WEIGHT_TOL warn naming the sectors of the scan within 10 T of
    the head, or maxm when there is none; a TASK run that
    reaches nkry without its stop warns naming nkry. Two need more solves
    and are computed with info=True only:

    - basis_change: the largest change of the curve of each tip, the
      curve the caller gets (tail and TASK joined as above, TASK done
      again), between this result and the same route on the head at
      maxm//2 (_half_state: the state of the head in its sector, cut to
      maxm//2 by an SVD sweep and swept at maxm//2 in its sector, on a
      copy of the chain c was solved from; sector_state and charge_scan
      keep both, and the half head is cached on c). Since the half head
      starts from the full one, the change does not read the start of a
      second solve. The states joined into the
      basis are taken to half their maxm the same way, and with su2 the
      members of the half head and of the half states are built from
      them. Above BASIS_CHANGE_TOL it warns naming maxm.
      check_basis=False leaves it out (None, no solve); otherwise a head
      without a source or its state in the sector, an Export among the
      states, or export= raise before anything is solved.
    - handover_change: the largest change of the tail curve of each tip
      (the poles of the tail alone, no TASK, no share) between the
      hand-over at k0 and at k0 + 1, read below half the lower of their
      two omega_k0: one more tail on the same head and states, with the
      same export (so an export given for tests has to span the blocks of
      both). Above HANDOVER_CHANGE_TOL it warns naming maxm, since a later
      hand-over needs a larger basis, and nh: on a short head the cut at
      k0 + 1 sits close to the end, where the sites after it cap the
      Schmidt rank (on the dimer of the tests on 7 Wilson sites at maxm
      256, an exact head, 202 states at k0 + 1 = 2 against 1024 in the
      block, 0.185 of the peak off the tail at k0 = 1, itself 0.008 off
      the exact-shell route). None, with a warning, when k0 + 1 is
      not a Wilson site of the head before its last one.

    A check that raises (the head at maxm//2 can fail a tolerance of the
    hand-over, such as real_gauge or graded_basis) does not lose the
    result: its change is inf for every tip, converged is False, and one
    RuntimeWarning quotes the error and names maxm. A change that is
    computed and is not a finite number (inf from a tip whose curve has a
    peak of zero on es, or NaN) fails its bound as a change above it
    does: converged is False, with one RuntimeWarning that names es and
    b. The same holds for every bound of the cheap certificates: a value
    that is NaN fails it.

    Both changes are in units of the peak of the curve of the tip that
    this call returns, and every curve is nrgspectral.curve(es, omega,
    weight, T=T, b=b, omega_N=omega_N, floor=floor) with the scales of
    _read_scales: at T = 0 a |w| below FLOOR omega_N, omega_N the scale of
    the last shell, is read there, as cluster_didv reads the result, or
    below 0.1 omega_k0 on a chain too short for that. b defaults to
    CHECK_B = 0.5, the broadening of the measurements of the plan, and es to a grid of CHECK_POINTS energies
    per sign evenly in log|w| from CHECK_LOW = 1e-3 times the scale of
    the last shell of the tail to the band edge, read as twice the largest
    Wilson hopping (_check_grid), and on to the lines of the cluster above
    it when there are some (_reach_poles).

    info is a dict with exactly these keys: basis_change and
    handover_change ({tip operator: change, "max": over the tips}, or
    None as above); tail_against_task (the same form: the largest
    distance between the curve of the tail and the curve of TASK, each
    without its share of the join, over the energies of es with
    TAIL_TASK_BAND[0] w_join <= |w| <= TAIL_TASK_BAND[1] w_join, in
    units of the peak of the curve of the tip; None with task=False or
    when no energy of es is in that band. No bound reads it and it does
    not warn: it is not calibrated); ecut_next (the array of the tail,
    per shell) and ecut_next_min (over the cut shells, None without a
    cut); tail_weight (per tip operator); task_missing (per tip
    operator, None with task=False); task_krylov (per tip operator the
    certificate of the Krylov space of TASK, the krylov dict of
    tip_task_poles: tol, nkry, blocks, stopped, exhausted and held per
    spin, change and residual of the poles returned, and converged; None
    with task=False); task_precision (per tip operator the check of a
    TASK run with single-precision products on a device,
    nrgmps._single_precision_check, the worst of the two spins; None for
    a run in double and with task=False); converged
    (True when every certificate computed is under its bound; a
    certificate left out by check_basis=False does not count, a
    handover_change that cannot be computed makes it False, and so does
    a TASK run whose poles do not pass its stop or whose single-precision
    check is above its bound); cost (wall seconds: scan, the charge scan, which
    cluster_poles fills and is None here, result, basis_change,
    handover_change, None for what was not computed, task, the TASK
    runs of both heads, which result and basis_change include, and
    total; on the deferred route see finish_task) and
    bounds (the bounds used, tail_weight None unless basis="enriched",
    task_krylov the change and residual bounds of the stop, None with
    task_tol=None).

    adaptive=True (adaptive broadening, docs/adaptive_broadening_plan.md,
    "The TASK side") gives every pole its sensitivity r to the twist:
    wilson_dz = (deps, dt), the derivatives of the chain wilson (of the
    head chain when wilson is None) with respect to x = z ln(Lambda),
    are sliced for the head (TASK, the slope of every Ritz energy), the
    block of the hand-over (the seed of the tail) and the tail
    (tail_poles); without them every pole takes r = 1, with a warning.
    The result then holds sens_by_operator and residual_by_operator,
    {tip: array} aligned with by_operator: r of every joined pole, raw,
    and the Ritz residual of a TASK pole (0 for a tail pole), which the
    gate of ysrtk.zaverage.task_sensitivity reads where the poles are
    broadened (didv_from_twists, and the certificates here at b), and
    window_sens, per tip the |W|-weighted geometric mean of r of the tail
    and of the TASK poles in the window of the join
    (nrgmps.window_sensitivity), a certificate without a reference. With
    adaptive=True, b is also the width at which the Krylov stop of TASK
    reads its curve, in place of CHECK_B, since the result is meant to be
    read at b (cluster_didv passes its own), and the stop reads the change
    of the adaptive curve, gated and broadened at b and b_min (None:
    nrgspectral.B_MIN), as are the certificates (_TaskStop); the route
    without adaptive is that of before to the bit."""
    _refuse_slopes(kwargs, "head_tail_poles") # before the head is read
    import time
    t_start = time.perf_counter()
    defer = isinstance(task, str) and task == "defer"
    P = _phase_a(c, k0, tips, wilson=wilson, keep=keep, T=T, basis=basis,
                 states=states, tol=tol, export=export, task=task,
                 nkry=nkry, w_join=w_join, window=window, join=join,
                 Lambda=Lambda, info=info, check_basis=check_basis, es=es,
                 b=b, su2=su2, task_tol=task_tol, join_factor=join_factor,
                 kwargs=kwargs, t_start=t_start, adaptive=adaptive,
                 wilson_dz=wilson_dz, b_min=b_min)
    if defer:
        return _defer(P, c, t_start)
    _inline_task(P, c)
    return _phase_b(P, 0.0, t_start)


def _phase_a(c, k0, tips, wilson, keep, T, basis, states, tol, export, task,
             nkry, w_join, window, join, Lambda, info, check_basis, es, b,
             su2, task_tol, join_factor, kwargs, t_start, adaptive=False,
             wilson_dz=None, b_min=None):
    """Phase A of head_tail_poles: everything but TASK and what reads it.
    The refusals, the tail r, the default w_join and, with info=True, the
    grid es, the tail of the head at maxm//2 (half) and the tail at k0 + 1
    (handover), each failure recorded as (type name, message) for phase
    B. Returns the dict that phase B reads, with the values it needs of
    c, and the chains that TASK runs on (head and, under half["ch"], the
    half head), which the deferred route drops after the export."""
    import time
    import warnings
    # before any tail, sector state or TASK is solved
    _check_tail_args(b=b, es=es, join=join, window=window, task=task,
                     states=states, keep=keep, nkry=nkry, task_tol=task_tol,
                     w_join=w_join, join_factor=join_factor)
    task = isinstance(task, str) or bool(task) # "defer" runs TASK later
    _check_su2(su2, basis)
    dz = _check_wilson_dz(wilson_dz, *(c.wilson_chain if wilson is None
                                       else wilson), adaptive)
    if adaptive and dz is None:
        warnings.warn("head_tail_poles: adaptive=True without the "
                      "derivatives of the chain (wilson_dz), so every pole "
                      "takes r = 1", RuntimeWarning, stacklevel=3)
    slopes = dict(adaptive=True, wilson_dz=dz) if adaptive else {}
    if info and check_basis:
        # before any solve: the checks that cannot be made raise first
        if export is not None:
            raise ValueError("head_tail_poles(info=True): export= belongs to "
                             "the head state c, and basis_change hands over "
                             "from a head solved again at maxm//2; pass "
                             "check_basis=False with export=")
        _check_sources([c])
    # the window before the states: at T > 0 "auto" solves sector states
    window = _join_window(c, k0, wilson, window, Lambda,
                          task and join == "fade")
    states = _auto_states(c, T, states, "head_tail_poles")
    if info and check_basis:
        _check_sources(states)
    if basis == "plain" and task:
        warnings.warn("head_tail_poles: the plain basis of a head with 2Sz = "
                      "%d is not closed under the flip of all spins (a "
                      "truncated head with 2Sz = 0 is not flip symmetric "
                      "either), so its tail is not the spin average that "
                      "TASK gives above w_join; use basis=\"joined\""
                      % c.head_sector.get("Sz", 0), RuntimeWarning,
                      stacklevel=3)
    import contextlib
    quiet = adaptive and dz is None # warned above, once
    with (warnings.catch_warnings() if quiet else contextlib.nullcontext()):
        if quiet:
            warnings.filterwarnings("ignore", message="spectral_poles: "
                                    "adaptive=True without")
        r = tail_poles(c, k0, tips, wilson=wilson, keep=keep, T=T,
                       basis=basis, states=states, tol=tol, export=export,
                       su2=su2, **slopes, **kwargs)
    if w_join is None:
        w_join = r.omega_k0
        if join_factor is not None: # the default join is not multiplied
            w_join = join_factor*w_join
    # without TASK the tail is cut at w_join and there is no window
    w_task = _task_lower_edge(w_join, window, join) if task else np.inf
    if T > 0.1*w_task:
        warnings.warn("head_tail_poles: T = %.3g is not far below %.3g, where "
                      "the T = 0 TASK spectrum of the head enters (w_join = "
                      "%.3g, join=%r)" % (T, w_task, w_join, join),
                      RuntimeWarning, stacklevel=3)
    P = dict(k0=k0, tips=dict(tips), keep=keep, T=T, basis=basis, task=task,
             nkry=nkry, w_join=w_join, window=window, join=join, info=info,
             check_basis=check_basis, b=b, task_tol=task_tol, maxm=c.maxm,
             head=(getattr(c, "head_energy", None), c.maxm),
             nh=len(c.wilson), r=r, es=None, half=None, handover=None,
             tk=None, th=None,
             cost=dict(result=time.perf_counter() - t_start, task=0.0,
                       basis_change=None, handover_change=None))
    if adaptive: # only then, so that a P without it is that of before
        from .ysrtk import zaverage
        P.update(adaptive=True, dz=dz,
                 b_min=nrgspectral.B_MIN if b_min is None else float(b_min),
                 task_edge=zaverage.EDGE_HOPPINGS*_wilson_hmax(c))
    if not info:
        return P
    if es is None: # phase B carries it on to the poles, TASK included
        es = _check_grid(c, r)
        P["es_default"] = True
    P["es"] = np.asarray(es, dtype=float)
    keys = [name + "_up" for name in tips]
    if check_basis:
        t0 = time.perf_counter()
        half = dict(ch=None, by_operator=None, error=None, head=None)
        try:
            ch = _half_state(c)
            sh = [_half_state(s) for s in states]
            with warnings.catch_warnings():
                warnings.simplefilter("ignore") # the cheap checks warn
                rh = tail_poles(ch, k0, tips, wilson=wilson, keep=keep, T=T,
                                basis=basis, states=sh, tol=tol, su2=su2,
                                **slopes, **kwargs)
            half["ch"] = ch
            half["head"] = (getattr(ch, "head_energy", None), ch.maxm)
            half["by_operator"] = {k: rh.by_operator[k] for k in keys}
            if adaptive:
                half["sens"] = {k: rh.sens_by_operator[k] for k in keys}
        except Exception as err: # recorded, warned in phase B
            half["error"] = (type(err).__name__, str(err))
        P["half"] = half
        P["cost"]["basis_change"] = time.perf_counter() - t0
    if k0 + 1 < P["nh"] - 1:
        t0 = time.perf_counter()
        handover = dict(by_operator=None, omega_k0=None, error=None)
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                r1 = tail_poles(c, k0 + 1, tips, wilson=wilson, keep=keep,
                                T=T, basis=basis, states=states, tol=tol,
                                export=export, su2=su2, **slopes, **kwargs)
            handover["by_operator"] = {k: r1.by_operator[k] for k in keys}
            if adaptive:
                handover["sens"] = {k: r1.sens_by_operator[k] for k in keys}
            handover["omega_k0"] = r1.omega_k0
        except Exception as err: # recorded, warned in phase B
            handover["error"] = (type(err).__name__, str(err))
        P["handover"] = handover
        P["cost"]["handover_change"] = time.perf_counter() - t0
    return P


def _task_args(P):
    """The keywords of _task_stage. The Krylov stop reads its curve at
    CHECK_B, and with adaptive the adaptive curve at the b and b_min of
    the call and the omega0 the result is read at, that of
    didv_from_twists: T/4 at T > 0, and the scale of the last shell of the
    tail, solved before TASK, at T = 0 (a P of before holds no
    "adaptive")."""
    out = dict(nkry=P["nkry"], w_join=P["w_join"], window=P["window"],
               join=P["join"], T=P["T"], b=CHECK_B, task_tol=P["task_tol"])
    if P.get("adaptive"):
        out["b"] = P["b"]
        out["b_min"] = P.get("b_min")
        out["omega0"] = (P["T"]/4.0 if P["T"] > 0.0
                         else float(P["r"].omega_n[-1]))
    return out


def _half_task(P, head):
    """TASK on the half head of basis_change (head: its chain or its saved
    inputs) into P["th"], its warnings not shown and a failure recorded in
    P["half"]["error"], as the inline route did inside the try of
    basis_change."""
    import time
    import warnings
    t0 = time.perf_counter()
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            P["th"] = _task_stage(head, P["tips"], dz=P.get("dz"),
                                  **_task_args(P))
    except Exception as err: # recorded, warned in phase B
        P["half"]["error"] = (type(err).__name__, str(err))
    dt = time.perf_counter() - t0
    P["cost"]["task"] += dt
    P["cost"]["basis_change"] += dt


def _half_needs_task(P):
    half = P["half"]
    return P["task"] and half is not None and half["error"] is None


def _inline_task(P, c):
    """TASK of the inline route on the head c and on the half head, into
    P (tk and th), with its time in cost."""
    import time
    if P["task"]:
        # the stop reads the curve at CHECK_B, not at b of the
        # certificates, so that info=, b= and es= do not change the result
        t0 = time.perf_counter()
        P["tk"] = _task_stage(c, P["tips"], dz=P.get("dz"), **_task_args(P))
        dt = time.perf_counter() - t0
        P["cost"]["task"] += dt
        P["cost"]["result"] += dt
    if _half_needs_task(P):
        _half_task(P, P["half"]["ch"])


def _joined_cause(r, T, maxm):
    """What the warning on joined_weight says of its cause: at T > 0 the
    scanned sectors within 10 T of that of the head, whose thermal weight
    the tail r holds and the TASK of the lowest state does not, and
    otherwise the bond dimension. The energies are those of the scan, so
    the sector of the head is read at the scan too: head_energy is that of
    a larger bond dimension."""
    near, own = [], (r.sector["Nf"], r.sector["Sz"])
    if T > 0.0 and own in r.sector_energies:
        e0 = r.sector_energies[own]
        near = ["(%d, %d) at %.3g" % (key + (e - e0,))
                for key, e in r.sector_energies.items()
                if key != own and e - e0 < 10.0*T]
    if near:
        return ("TASK reads the lowest state of the head only, and at T = "
                "%.3g the sectors (Nf, 2Sz) %s from it are occupied too, so "
                "the lines above w_join are those of T = 0; lower T, or take "
                "the exact shell (nrgspectral.impurity_poles) if the cluster "
                "is small enough" % (T, ", ".join(near)))
    return ("the tail and TASK do not read the same state across w_join; "
            "raise maxm (maxm=%r)%s"
            % (maxm, ", or lower T, since TASK reads the lowest state of the "
               "head only" if T > 0.0 else ""))


def _phase_b(P, t_base, t_start):
    """Phase B of head_tail_poles, a function of the data of phase A and
    of the TASK results (P["tk"] and P["th"]) only: the join, the
    ClusterHeadTailSpectrum, the cheap certificates with their warnings,
    and with info=True basis_change, handover_change and the info dict.
    The inline route and finish_task both end here. The total cost is
    t_base plus the time since t_start."""
    import time
    import warnings
    t_b = time.perf_counter()
    tips, r, k0 = P["tips"], P["r"], P["k0"]
    keep, nkry, task_tol, maxm = P["keep"], P["nkry"], P["task_tol"], P["maxm"]
    T, b, basis = P["T"], P["b"], P["basis"]
    w_join, window, join = P["w_join"], P["window"], P["join"]
    tk = P["tk"] if P["task"] else None
    adaptive = bool(P.get("adaptive"))
    rr = None # {tip: (r, residual)} of an adaptive call
    if adaptive:
        by_op, tail_weight, rr = _join_poles(r.by_operator, tips, tk, w_join,
                                             window, join,
                                             sens=r.sens_by_operator)
    else:
        by_op, tail_weight = _join_poles(r.by_operator, tips, tk, w_join,
                                         window, join)
    keys = list(by_op)
    extra = {}
    if adaptive:
        lo, hi = ((w_join/window, w_join*window)
                  if join == "fade" and window is not None
                  else (w_join/2.0, 2.0*w_join))
        extra = dict(
            task_edge=P.get("task_edge"),
            sens_by_operator={k: rr[k][0] for k in keys},
            residual_by_operator={k: rr[k][1] for k in keys},
            window_sens={k: nrgmps.window_sensitivity(
                r.by_operator[k][0], r.by_operator[k][1],
                r.sens_by_operator[k], lo, hi,
                None if tk is None else (tk[k]["omega"], tk[k]["weight"],
                                         _task_sens(tk[k])))
                for k in keys})
    out = ClusterHeadTailSpectrum(
        by_operator=by_op,
        omega=np.concatenate([by_op[k][0] for k in keys]),
        weight=np.concatenate([by_op[k][1] for k in keys]),
        tail=r, task=tk, w_join=w_join, window=window, join=join,
        omega_k0=r.omega_k0, k0=k0, chi=r.chi, basis=basis,
        head_energy=r.head_energy, sector=r.sector,
        sector_energies=r.sector_energies, states=r.states,
        sum_rule={k: 1.0 for k in keys}, tail_weight=tail_weight,
        joined_weight={k: float(np.sum(by_op[k][1])) for k in keys}, T=T,
        su2=r.su2, **extra)
    t_result = P["cost"]["result"] + time.perf_counter() - t_b

    # the cheap certificates, checked with info=False too. Every bound
    # test reads "not below the bound" (_over), so that a certificate that
    # is NaN fails it rather than pass silently
    ok = True
    if r.ecut_next_min is not None and not r.ecut_next_min >= ECUT_NEXT_MIN:
        ok = False
        warnings.warn("head_tail_poles: a cut of the tail keeps states up to "
                      "%.3g times the hopping of the next site only "
                      "(ecut_next_min, provisional bound %g), so the scales "
                      "are not separated there; raise keep (keep=%r)"
                      % (r.ecut_next_min, ECUT_NEXT_MIN, keep),
                      RuntimeWarning, stacklevel=3)
    if basis == "enriched":
        off = {k: abs(w - 1.0) for k, w in tail_weight.items()}
        k = _worst(off)
        if _over(off[k], TAIL_WEIGHT_TOL):
            ok = False
            warnings.warn("head_tail_poles: with basis=\"enriched\" the tail "
                          "weight of %s is %.6g, off its sum rule 1 by more "
                          "than %g (tail_weight, provisional bound), so the "
                          "ground state of the tail is not the head state; "
                          "raise maxm (maxm=%r)"
                          % (k, tail_weight[k], TAIL_WEIGHT_TOL, maxm),
                          RuntimeWarning, stacklevel=3)
    task_missing, task_krylov, task_precision = None, None, None
    if tk is not None:
        task_missing = {k: float(p["missing_weight"]) for k, p in tk.items()}
        task_krylov = {k: copy.deepcopy(p["krylov"]) for k, p in tk.items()}
        k = _worst({x: abs(y) for x, y in task_missing.items()})
        if _over(abs(task_missing[k]), TASK_MISSING_TOL):
            ok = False
            warnings.warn("head_tail_poles: TASK on the head misses %.3g of "
                          "the sum rule of %s (task_missing, provisional "
                          "bound %g): that is the part of a^dag|GS> and "
                          "a|GS> outside the one-site tangent space of the "
                          "head, which a larger Krylov space does not "
                          "change; raise maxm (maxm=%r)"
                          % (task_missing[k], k, TASK_MISSING_TOL, maxm),
                          RuntimeWarning, stacklevel=3)
        else: # else the weight TASK misses is warned above
            joined = out.joined_weight
            k = _worst({x: abs(y - 1.0) for x, y in joined.items()})
            if _over(abs(joined[k] - 1.0), JOINED_WEIGHT_TOL):
                ok = False
                warnings.warn("head_tail_poles: the joined poles of %s add up "
                              "to %.4g, off its sum rule 1 by more than %g "
                              "(joined_weight, provisional bound): %s"
                              % (k, joined[k], JOINED_WEIGHT_TOL,
                                 _joined_cause(r, T, maxm)),
                              RuntimeWarning, stacklevel=3)
        bad = [k for k, x in task_krylov.items() if x["converged"] is False]
        if bad:
            ok = False
            k = max(bad, key=lambda x: task_krylov[x]["change"])
            x = task_krylov[k]
            warnings.warn("head_tail_poles: the Krylov space of TASK for %s "
                          "does not pass its stop at %s blocks (nkry = %d): "
                          "the curve TASK feeds %s (task_tol %g, at two "
                          "checks in a row) and the largest residual of a "
                          "pole with weight in the window is %.3g of its "
                          "broadening (bound %g); raise nkry (nkry=%r)"
                          % (k, "/".join(str(n) for n in x["blocks"]),
                             int(nkry), _change_text(x["change"]), task_tol,
                             x["residual"], TASK_RESIDUAL, nkry),
                          RuntimeWarning, stacklevel=3)
        # the check of single-precision products on a device, which
        # task_poles warns about and which counts like every bound here
        # (hole hunt of 2026-12-18); the half head's stays out, its effect
        # is inside basis_change
        task_precision = {k: copy.deepcopy(p.get("precision"))
                          for k, p in tk.items()}
        bad = [k for k, x in task_precision.items() if x is not None
               and x["error"] is not None and _over(x["error"], x["bound"])]
        if bad:
            ok = False
            k = max(bad, key=lambda x: task_precision[x]["error"])
            x = task_precision[k]
            warnings.warn("head_tail_poles: the single-precision products "
                          "of TASK move the curve of %s by about %.2g of "
                          "its peak (task_precision, bound %.2g); run it in "
                          "double, set_task_precision(\"double\")"
                          % (k, x["error"], x["bound"]),
                          RuntimeWarning, stacklevel=3)
    if not P["info"]:
        return out

    es = P["es"]
    if P.get("es_default"):
        es = _reach_poles(es, by_op, b)
    bm = P.get("b_min") # of an adaptive call: the gate and the widths
    edge = P.get("task_edge") # and no narrowed pole above it
    omega_N, floor = _read_scales(r)
    gate = dict(omega_N=omega_N, b_min=bm, edge=edge)
    read = dict(b_min=bm, omega_N=omega_N, floor=floor)
    A = _curves(_gated(by_op, rr, T, b, **gate), es, T, b, **read)
    peak = {k: float(np.max(np.abs(a))) for k, a in A.items()}
    tail_against_task = None
    band = ((np.abs(es) >= TAIL_TASK_BAND[0]*w_join)
            & (np.abs(es) <= TAIL_TASK_BAND[1]*w_join))

    def tail_alone(by, sens):
        """The poles of a tail with its r (residual 0), gated at b."""
        out = {k: by[k] for k in A}
        if not adaptive:
            return out
        return _gated(out, {k: (sens[k], np.zeros(len(sens[k])))
                            for k in A}, T, b, **gate)
    if tk is not None and np.any(band):
        # the tail and TASK each without its share of the join
        At = _curves(tail_alone(r.by_operator, getattr(
            r, "sens_by_operator", None)), es, T, b, **read)
        task_alone = {k: (tk[k]["omega"], tk[k]["weight"]) for k in A}
        if adaptive:
            task_alone = _gated(task_alone, {
                k: (_task_sens(tk[k]), np.nan_to_num(np.asarray(
                    tk[k]["residual"], float), nan=np.inf)) for k in A},
                T, b, **gate)
        Ak = _curves(task_alone, es, T, b, **read)
        tail_against_task = _change(At, Ak, peak, sel=band)
    unknown = dict.fromkeys(list(A) + ["max"], np.inf) # a check that raised
    basis_change, t_basis = None, None
    if P["check_basis"]:
        t0 = time.perf_counter()
        half = P["half"]
        raised = False # warned below already, so warned once
        try:
            if half["error"] is not None:
                raise _Recorded(*half["error"])
            th = P["th"] if P["task"] else None
            if adaptive:
                bh, _, rh = _join_poles(half["by_operator"], tips, th,
                                        w_join, window, join,
                                        sens=half["sens"])
                bh = _gated(bh, rh, T, b, **gate)
            else:
                bh = _join_poles(half["by_operator"], tips, th, w_join,
                                 window, join)[0]
            basis_change = _change(A, _curves(bh, es, T, b, **read), peak)
        except Exception as err: # the result is returned all the same
            basis_change = dict(unknown)
            raised = True
            ok = False
            warnings.warn("head_tail_poles: basis_change could not be "
                          "computed, the route on the head at maxm=%d "
                          "failed (%s: %s), so the result is not certified "
                          "in maxm; raise maxm (maxm=%r)"
                          % (maxm//2, _error_name(err), err, maxm),
                          RuntimeWarning, stacklevel=3)
        t_basis = P["cost"]["basis_change"] + time.perf_counter() - t0
        if not raised and _over(basis_change["max"], BASIS_CHANGE_TOL):
            ok = False
            k = _worst(basis_change)
            if np.isfinite(basis_change[k]):
                warnings.warn("head_tail_poles: the curve of %s changes by "
                              "%.3g of its peak between the head at maxm=%d "
                              "and at maxm=%d (basis_change, provisional "
                              "bound %g); raise maxm"
                              % (k, basis_change[k], maxm, maxm//2,
                                 BASIS_CHANGE_TOL),
                              RuntimeWarning, stacklevel=3)
            else:
                warnings.warn("head_tail_poles: basis_change of %s is %r, "
                              "not a finite number: the curve of the tip on "
                              "the grid "
                              "es has a peak of %r (zero or not finite), so "
                              "its change between the head at maxm=%d and at "
                              "maxm=%d cannot be measured and the result is "
                              "not certified in maxm; check es and b"
                              % (k, basis_change[k], peak.get(k), maxm,
                                 maxm//2), RuntimeWarning, stacklevel=3)
    handover_change, t_handover = None, None
    nh = P["nh"]
    if k0 + 1 < nh - 1:
        t0 = time.perf_counter()
        ho = P["handover"]
        raised = False # warned below already, so warned once
        try:
            if ho["error"] is not None:
                raise _Recorded(*ho["error"])
            A0 = _curves(tail_alone(r.by_operator, getattr(
                r, "sens_by_operator", None)), es, T, b, **read)
            A1 = _curves(tail_alone(ho["by_operator"], ho.get("sens")), es,
                         T, b, **read)
            low = np.abs(es) < 0.5*min(r.omega_k0, ho["omega_k0"])
            handover_change = _change(A0, A1, peak, sel=low)
        except Exception as err: # the result is returned all the same
            handover_change = dict(unknown)
            raised = True
            ok = False
            warnings.warn("head_tail_poles: handover_change could not be "
                          "computed, the hand-over at k0=%d failed (%s: %s), "
                          "so the result is not certified against the "
                          "hand-over site; raise maxm (maxm=%r)"
                          % (k0 + 1, _error_name(err), err, maxm),
                          RuntimeWarning, stacklevel=3)
        t_handover = P["cost"]["handover_change"] + time.perf_counter() - t0
        if not raised and _over(handover_change["max"], HANDOVER_CHANGE_TOL):
            ok = False
            k = _worst(handover_change)
            if np.isfinite(handover_change[k]):
                warnings.warn("head_tail_poles: below omega_k0/2 the tail curve "
                              "of %s changes by %.3g of the peak between the "
                              "hand-over at k0=%d and at k0=%d "
                              "(handover_change, provisional bound %g); "
                              "raise maxm (maxm=%r), since a later hand-over "
                              "needs a larger basis, or add Wilson sites to "
                              "the head (nh=%d) when the cut at k0=%d sits "
                              "close to its end, where the few sites after "
                              "it cap the hand-over basis below maxm"
                              % (k, handover_change[k], k0, k0 + 1,
                                 HANDOVER_CHANGE_TOL, maxm, nh, k0 + 1),
                              RuntimeWarning, stacklevel=3)
            else:
                warnings.warn("head_tail_poles: handover_change of %s is %r, "
                              "not a finite number: the curve of the tip on "
                              "the grid "
                              "es has a peak of %r (zero or not finite), so "
                              "the change between the hand-over at k0=%d and "
                              "at k0=%d cannot be measured and the result is "
                              "not certified against the hand-over site; "
                              "check es and b"
                              % (k, handover_change[k], peak.get(k), k0,
                                 k0 + 1), RuntimeWarning, stacklevel=3)
    else:
        ok = False
        warnings.warn("head_tail_poles: handover_change needs a hand-over at "
                      "k0 + 1 = %d, which is not a Wilson site of the head "
                      "before its last one (the head has %d), so the result "
                      "is not certified against the hand-over site; add "
                      "Wilson sites to the head or hand over earlier"
                      % (k0 + 1, nh), RuntimeWarning, stacklevel=3)
    inf = dict(
        basis_change=basis_change, handover_change=handover_change,
        tail_against_task=tail_against_task,
        ecut_next=np.array(r.ecut_next), ecut_next_min=r.ecut_next_min,
        tail_weight=dict(tail_weight), task_missing=task_missing,
        task_krylov=task_krylov, task_precision=task_precision,
        converged=bool(ok),
        cost=dict(scan=None, result=t_result, basis_change=t_basis,
                  handover_change=t_handover, task=P["cost"]["task"],
                  total=t_base + time.perf_counter() - t_start),
        bounds=dict(basis_change=BASIS_CHANGE_TOL,
                    handover_change=HANDOVER_CHANGE_TOL,
                    ecut_next_min=ECUT_NEXT_MIN,
                    tail_weight=(TAIL_WEIGHT_TOL if basis == "enriched"
                                 else None),
                    task_missing=TASK_MISSING_TOL,
                    task_krylov=(None if task_tol is None else
                                 dict(change=float(task_tol),
                                      residual=TASK_RESIDUAL)),
                    task_precision=float(nrgmps.SINGLE_SHARE*(
                        TASK_TOL if task_tol is None else task_tol))))
    return out, inf


class _Recorded(Exception):
    """A failure of phase A, recorded as (type name, message) and raised
    again in phase B, so that its warning quotes the error as the inline
    route did."""

    def __init__(self, name, message):
        Exception.__init__(self, message)
        self.name = name


def _error_name(err):
    return err.name if isinstance(err, _Recorded) else type(err).__name__


# ---------------------------------------------------------------------------
# TASK in two stages (mps_gpu_plan.md section 16): the CPU part of
# head_tail_poles or cluster_poles with task="defer", then finish_task,
# for instance on a GPU node
# ---------------------------------------------------------------------------

PENDING_VERSION = 1 # the layout of a PendingTask; finish_task refuses others


class PendingTask(object):
    """What head_tail_poles(task="defer") and cluster_poles(task="defer")
    return: the whole result but the TASK runs, as host NumPy arrays and
    plain values that pickle (no session, no ITensor, pybind or JAX
    object). version (PENDING_VERSION), level ("head_tail_poles" or
    "cluster_poles"), phase (the data of phase A of head_tail_poles: the
    tail, the join, the keywords the certificates read, and with info=True
    the tails of the half head and at k0 + 1 or their recorded failures),
    inputs (the TASK inputs of the head, "head", and of the half head of
    basis_change, "half", each of _head_task_inputs with the key of every
    orbital, None where there is no run), t_stage1 (the wall seconds of
    this stage), constants (the module constants the finish reads,
    _FINISH_CONSTANTS) and cluster (the fields cluster_poles sets on its
    result, None at the level of head_tail_poles). finish_task turns it into the
    result."""

    def __init__(self, **kw):
        self.version = PENDING_VERSION
        self.__dict__.update(kw)


_HOST_TYPES = (type(None), bool, int, float, complex, str, np.generic)

# the module constants that finish_task reads: saved by the first stage and
# compared by the finish, so that a finish with another dmrgpy refuses
# rather than stop or certify by other rules
_FINISH_CONSTANTS = ("TASK_RESIDUAL", "TASK_POLE_SHARE", "TASK_GRID_REACH",
                     "TASK_EVERY", "E0_TOL", "CHECK_B", "CHECK_POINTS",
                     "CHECK_LOW", "BASIS_CHANGE_TOL", "HANDOVER_CHANGE_TOL",
                     "ECUT_NEXT_MIN", "TAIL_WEIGHT_TOL", "TASK_MISSING_TOL",
                     "JOINED_WEIGHT_TOL",
                     "TAIL_TASK_BAND", "nrgmps.SINGLE_SHARE")
# and those an adaptive finish reads too: the slopes, the gate and the
# widths, saved only by an adaptive first stage, so that the pending
# object of a call without adaptive is that of before
_FINISH_ADAPTIVE = ("nrgmps.SLOPE_WEIGHT", "zaverage.TASK_RULE",
                    "zaverage.GATE_WIDTHS", "zaverage.EDGE_HOPPINGS",
                    "zaverage.POLE_ROUNDING",
                    "zaverage.XI_SENS_TOL", "zaverage.KERNEL_CUT",
                    "nrgspectral.R_MIN", "nrgspectral.R_MAX",
                    "nrgspectral.B_MIN")


def _finish_constants(adaptive=False):
    """{name: value} of _FINISH_CONSTANTS, and of _FINISH_ADAPTIVE for an
    adaptive call; a dotted name is a constant of another module of this
    package, which the finish also reads."""
    from .ysrtk import zaverage
    g, out = dict(globals(), zaverage=zaverage), {}
    for name in _FINISH_CONSTANTS + (_FINISH_ADAPTIVE if adaptive else ()):
        mod, _, attr = name.rpartition(".")
        out[name] = getattr(g[mod], attr) if mod else g[name]
    return out


def _check_host(x, where="pending"):
    """Raise ValueError unless x holds only host data: plain values, NumPy
    arrays of numbers, containers of them, and the result classes of this
    route (NRGSpectrum, ClusterHeadTailSpectrum, PendingTask)."""
    if isinstance(x, _HOST_TYPES):
        return
    if isinstance(x, np.ndarray):
        if x.dtype == object:
            raise ValueError("task=\"defer\": the pending object would hold "
                             "an array of Python objects at %s, which cannot "
                             "be saved as host data" % where)
        return
    if isinstance(x, (list, tuple, set, frozenset)):
        for i, y in enumerate(x):
            _check_host(y, "%s[%d]" % (where, i))
        return
    if isinstance(x, dict):
        for k, y in x.items():
            _check_host(k, "%s key %r" % (where, k))
            _check_host(y, "%s[%r]" % (where, k))
        return
    if type(x) in (nrgspectral.NRGSpectrum, ClusterHeadTailSpectrum,
                   PendingTask):
        for k, y in x.__dict__.items():
            _check_host(y, "%s.%s" % (where, k))
        return
    raise ValueError("task=\"defer\": the pending object would hold a %s at "
                     "%s, which is not host data and cannot be finished in "
                     "another process" % (type(x).__name__, where))


def _saved_inputs(c, P):
    """The TASK inputs of the head c for the tips of P, with the key of
    every orbital (_tip_task_key), for the deferred route."""
    d = _head_derivative(c, P.get("dz"))
    inp = _head_task_inputs(c, P["tips"].values(),
                            **({} if d is None else {"derivative": d}))
    a = _task_args(P)
    inp["keys"] = {u: _tip_task_key(u, a["nkry"], a["task_tol"],
                                    a["w_join"], a["window"], a["join"],
                                    a["T"], a["b"], inp["head_energy"],
                                    inp["maxm"],
                                    slopes=inp.get("Wd") is not None,
                                    b_min=a.get("b_min"),
                                    omega0=a.get("omega0"))
                   for u in inp["spins"]}
    return inp


def _defer(P, c, t_start):
    """The deferred route of head_tail_poles: export the TASK inputs of the
    head and of the half head at the point where the inline route runs
    TASK (an export of the half head that fails is recorded, as its run
    would be), drop the chains, and return the PendingTask."""
    import time
    import warnings
    inputs = dict(head=None, half=None)
    if P["task"]:
        t0 = time.perf_counter()
        inputs["head"] = _saved_inputs(c, P)
        dt = time.perf_counter() - t0
        P["cost"]["task"] += dt
        P["cost"]["result"] += dt
    if _half_needs_task(P):
        t0 = time.perf_counter()
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                inputs["half"] = _saved_inputs(P["half"]["ch"], P)
        except Exception as err: # recorded, warned in phase B
            P["half"]["error"] = (type(err).__name__, str(err))
        dt = time.perf_counter() - t0
        P["cost"]["task"] += dt
        P["cost"]["basis_change"] += dt
    if P["half"] is not None:
        P["half"]["ch"] = None
    pending = PendingTask(level="head_tail_poles", phase=P, inputs=inputs,
                          cluster=None,
                          constants=_finish_constants(P.get("adaptive",
                                                            False)),
                          t_stage1=time.perf_counter() - t_start)
    _check_host(pending)
    return pending


def finish_task(pending):
    """The second stage of the deferred route: the result of the call
    that gave pending (head_tail_poles or cluster_poles with
    task="defer"), as that call returns it inline, the result r, or
    (r, info) when info=True was asked. It runs the TASK runs from the
    saved inputs, with the same Krylov stop and e0 guard as the inline
    route (_tip_task_run), then the join, the cheap certificates with
    their warnings and, with info=True, basis_change and handover_change
    (phase B of head_tail_poles). It reads no chain, and runs on the
    pyitensor backend that is set (pyitensor.backend.set_backend("jax")
    puts the Krylov space on a GPU); pending is not changed, so it can be
    finished again.

    On NumPy the result equals the inline one to the bit, on the same
    solved head. On JAX the Krylov entries differ from NumPy far above
    rounding once Ritz pairs converge, so a run may stop one check earlier
    or later: the curves agree within TASK_TOL/10 of their peak, the
    poles do not.

    Refused with a ValueError before any run: an object that is not a
    PendingTask, a version other than PENDING_VERSION, a module constant
    the finish reads (_FINISH_CONSTANTS: the stop, the e0 guard, the grid
    and the bounds of the certificates; for an adaptive call also
    _FINISH_ADAPTIVE: the slopes, the gate and the widths) other than the
    one saved in the first stage, named in the error, and saved inputs
    whose key (orbital, nkry, task_tol, the join, T, b, head energy and
    maxm, and the flag of the derivative arrays the inputs carry) is not
    that of the TASK the finish runs, since poles stopped for another join
    would be joined without a word.

    An adaptive call whose head inputs carry no derivative arrays (a chain
    without wilson_dz, whose tail took r = 1 as well) finishes with r = 1
    on every TASK pole and says so in a RuntimeWarning.

    The costs of info: each one is the sum of its parts in the first
    stage and in the finish (the export of the TASK inputs counts as
    TASK), task the seconds of the TASK exports and runs of both heads,
    and total the wall time of the first stage plus that of the finish
    (plus the charge scan for cluster_poles)."""
    import time
    t0 = time.perf_counter()
    if not isinstance(pending, PendingTask):
        raise ValueError("finish_task needs the PendingTask of "
                         "cluster_poles(task=\"defer\") or "
                         "head_tail_poles(task=\"defer\"), got %s"
                         % type(pending).__name__)
    version = getattr(pending, "version", None)
    if version != PENDING_VERSION:
        raise ValueError("finish_task: the pending object has version %r, "
                         "and this dmrgpy finishes version %d only; run the "
                         "first stage again with this version"
                         % (version, PENDING_VERSION))
    now = _finish_constants(pending.phase.get("adaptive", False))
    then = pending.constants
    for name in sorted(set(now) | set(then)):
        if now.get(name) != then.get(name):
            raise ValueError("finish_task: %s is %r in the first stage and %r "
                             "here; finish with the dmrgpy of the first stage "
                             "or run it again" % (name, then.get(name),
                                                  now.get(name)))
    P = copy.deepcopy(pending.phase)
    a = _task_args(P)
    for which in ("head", "half"):
        inp = pending.inputs[which]
        if inp is not None:
            head = P["head"] if which == "head" else P["half"]["head"]
            for u in P["tips"].values():
                _check_task_key(inp, u, a["nkry"], a["task_tol"],
                                a["w_join"], a["window"], a["join"], a["T"],
                                a["b"], head, b_min=a.get("b_min"),
                                omega0=a.get("omega0"))
    if P["task"]:
        if pending.inputs["head"] is None:
            raise ValueError("finish_task: the pending object holds no TASK "
                             "inputs of the head")
        if P.get("adaptive") and pending.inputs["head"].get("Wd") is None:
            warnings.warn("finish_task: an adaptive call whose TASK inputs "
                          "were saved without the derivative arrays (no "
                          "wilson_dz), so every TASK pole takes r = 1",
                          RuntimeWarning, stacklevel=2)
        t1 = time.perf_counter()
        P["tk"] = _task_stage(pending.inputs["head"], P["tips"], **a)
        dt = time.perf_counter() - t1
        P["cost"]["task"] += dt
        P["cost"]["result"] += dt
    if _half_needs_task(P):
        _half_task(P, pending.inputs["half"])
    out = _phase_b(P, pending.t_stage1, t0)
    if pending.level == "cluster_poles":
        r, certificates = out if P["info"] else (out, None)
        _apply_cluster(r, certificates, copy.deepcopy(pending.cluster))
    return out


# ---------------------------------------------------------------------------
# The public calls (step 5 of mps_gpu_plan.md), parallel to
# nrgspectral.impurity_poles and impurity_didv
# ---------------------------------------------------------------------------

import inspect as _inspect

from . import capabilities

TWIST_SCATTER_TOL = 0.05 # cluster_didv warns above this scatter of the
# zero-bias value over the twists (standard deviation over the peak of
# the averaged curve); provisional, not calibrated (mps_gpu_plan.md
# section 7)


_SCAN_CHAINS = ("source", "solved", "states", "spin_states") # the chains
# of head_scan, which the result of cluster_poles does not carry


def _integer(x, name):
    if isinstance(x, bool) or not isinstance(x, (int, np.integer)):
        raise ValueError("%s must be an integer, got %r" % (name, x))
    return int(x)


_SET_HERE = ("c", "k0", "tips", "wilson", "start", "eps", "t",
             "wilson_dz") # the arguments of head_tail_poles, tail_poles
# and spectral_poles that cluster_poles sets itself (wilson_dz from the
# chain it builds, with adaptive=True), so that a keyword of that name is
# refused
_NO_SLOPES = ("dz", "seed") # spectral_poles takes them, but the hand-over
# route builds them itself, from wilson_dz (tail_poles): the seed is the
# block of the hand-over shell (adaptive broadening,
# docs/adaptive_broadening_plan.md, phase 4)


def _refuse_slopes(kwargs, where):
    """A TypeError for dz or seed (_NO_SLOPES) given and not None: the
    hand-over route builds both from wilson_dz, and a dz given by hand
    would start from a seed it does not match."""
    given = sorted(k for k in _NO_SLOPES if k in kwargs
                   and kwargs[k] is not None)
    if given:
        raise TypeError("%s: the hand-over route builds the derivatives of "
                        "its tail and the seed of its shell from wilson_dz "
                        "itself, so it does not take %s"
                        % (where, ", ".join("%s=" % k for k in given)))


def _signature_defaults(f):
    return {name: p.default for name, p in
            _inspect.signature(f).parameters.items()
            if p.default is not _inspect.Parameter.empty}


def _keywords(*functions):
    """The names that the functions take by keyword (no *args or
    **kwargs), read off their signatures."""
    out = set()
    for f in functions:
        for name, p in _inspect.signature(f).parameters.items():
            if p.kind in (p.POSITIONAL_OR_KEYWORD, p.KEYWORD_ONLY):
                out.add(name)
    return out


def _check_extra(extra, keep, where, own=()):
    """The extra keywords of cluster_poles (extra, which go to
    head_tail_poles and from there to tail_poles and
    nrgspectral.spectral_poles), before any chain is built: a TypeError
    for a keyword that cluster_poles sets itself (_SET_HERE: wilson, the
    chain of n sites it builds from n, Lambda, D, z and mesh, and the
    positional arguments of those calls) and for one that none of those
    functions takes (a typo would otherwise reach Python's own refusal
    after the charge scan), and _check_tail_args on the keywords of
    head_tail_poles with keep of cluster_poles. own: further names that
    are taken (those of cluster_poles, for cluster_didv)."""
    extra = dict(extra or {})
    taken = (_keywords(head_tail_poles, tail_poles,
                       nrgspectral.spectral_poles) | set(own))
    taken -= set(_SET_HERE)
    set_here = sorted(k for k in extra if k in _SET_HERE)
    if set_here:
        raise TypeError("%s sets %s itself (the Wilson chain of n sites from "
                        "n, Lambda, D, z and mesh, the head and the tips), so "
                        "it does not take %s"
                        % (where, ", ".join(set_here),
                           ", ".join("%s=" % k for k in set_here)))
    _refuse_slopes(extra, where)
    unknown = sorted(k for k in extra if k not in taken)
    if unknown:
        raise TypeError("%s got the keyword%s %s, which no function of its "
                        "route takes (head_tail_poles, tail_poles, "
                        "nrgspectral.spectral_poles)"
                        % (where, "s" if len(unknown) > 1 else "",
                           ", ".join(repr(k) for k in unknown)))
    a = _signature_defaults(head_tail_poles)
    a.update(extra)
    _check_tail_args(b=a["b"], es=a["es"], join=a["join"], window=a["window"],
                     task=a["task"], states=a["states"], keep=keep,
                     nkry=a["nkry"], task_tol=a["task_tol"],
                     w_join=a["w_join"], join_factor=a["join_factor"],
                     where=where)


def _check_public(v, Gamma, tips, nh, k0, n, T, itensor_version, D, Lambda,
                  basis, su2="auto", sector=None, ne=None, span=1, keep=None,
                  extra=None, where="cluster_poles", own=()):
    """The refusals of cluster_poles and cluster_didv, before any chain is
    built or solved: their own keywords, and the extra keywords that go to
    head_tail_poles (_check_extra)."""
    _check_su2(su2, basis if basis in BASES else None)
    if itensor_version is not None: # None: cppext.default_backend()
        _check_version(itensor_version)
    nh = _integer(nh, "nh")
    k0 = _integer(k0, "k0")
    n = _integer(n, "n")
    if nh < 2:
        raise ValueError("the head needs at least 2 Wilson sites, got nh = %d"
                         % nh)
    if not 0 <= k0 <= nh - 2:
        raise ValueError("k0 must be a Wilson site of the head before its "
                         "last one, 0..%d for nh = %d, got %d" % (nh - 2, nh,
                                                                  k0))
    if n <= nh:
        raise ValueError("the Wilson chain must be longer than the head, so "
                         "that the NRG tail continues it: n > nh, got n = %d "
                         "and nh = %d" % (n, nh))
    if not Gamma > 0.0:
        raise ValueError("Gamma must be > 0, got %r" % (Gamma,))
    if not T >= 0.0:
        raise ValueError("T must be >= 0, got %r" % (T,))
    if not D > 0.0:
        raise ValueError("D must be > 0, got %r" % (D,))
    if not Lambda > 1.0:
        raise ValueError("Lambda must be > 1, got %r" % (Lambda,))
    if basis not in BASES:
        raise ValueError("basis must be one of %s, got %r" % (BASES, basis))
    no = len(np.ravel(v))
    span = _integer(span, "span")
    if span < 0:
        raise ValueError("span must be >= 0, got %d" % span)
    if _check_sector(sector, no + nh) is not None and ne is not None:
        raise ValueError("sector= fixes the head, so ne is not read; give "
                         "sector or ne, got ne=%r" % (ne,))
    if _check_sector(sector, no + nh) is not None and span != 1:
        raise ValueError("sector= fixes the head, so span is not read; give "
                         "sector or span, got span=%r" % (span,))
    if not isinstance(tips, dict) or not tips:
        raise ValueError("tips must be a non-empty {name: orbital}, got %r"
                         % (tips,))
    for name, u in tips.items():
        if not (isinstance(u, (int, np.integer)) and not isinstance(u, bool)
                and 0 <= u < no):
            raise ValueError("tip %r: the orbital must be an index 0..%d, "
                             "got %r" % (name, no - 1, u))
    _check_extra(extra, keep, where, own)


@capabilities.experimental("stm.nrg_cluster_mps")
def cluster_poles(hcluster, v, Gamma, tips, nh=14, k0=2, n=None, Lambda=2.0,
                  D=0.5, z=0.0, mesh="zp", mu=0.0, ne=None, maxm=128,
                  keep=1200, T=0.0, itensor_version=None, device=None,
                  info=False, order=None, nsweeps=20, scan_maxm=SCAN_MAXM,
                  su2="auto", starts=None, sector=None, span=1, **kwargs):
    """Poles of the spectra of a^dag_{u up} of the tip orbitals (tips:
    {name: orbital}) of a cluster coupled through its orbital
    d = sum_i v_i a_i to a flat band of half width D, with an MPS head in
    place of the exact first shell of nrgspectral.impurity_poles: the
    same model, Gamma and Wilson chain, so the two routes can be compared
    call for call.

    The Wilson chain is wilsonchain.wilson_chain(n, Lambda, (-D, D), z,
    mesh), tD = nrgspectral.bath_hopping(Gamma, D, Lambda, mesh), and
    Gamma is the half width of a free level on d. n=None (the default) is
    the length of nrgspectral.impurity_poles, 40 sites or more when the
    chain needs them to reach its stop at T/100. The head is the cluster
    and the first nh sites of that chain (cluster_head_chain, with
    hcluster, v, mu, order, maxm, nsweeps and itensor_version), solved in
    the lowest of the sectors of charge_scan (ne the electrons of the
    cluster, default one per orbital; span (default 1) the charges scanned
    on each side of n0 = ne + nh before the scan goes on past its edge;
    scan_maxm the bond dimension of the
    scan; starts the solves of every sector, each from a new random
    start, default SCAN_STARTS = 2: one at scan_maxm and one at maxm, and
    at T > 0 the states at maxm are the ones that join the hand-over
    basis, so the second start costs nothing there; starts=1 solves only
    the lowest sector of the scan at maxm, two solves fewer at T = 0, and
    trusts one start per sector). sector (default None) fixes the sector
    of the head instead, an int Nf or a pair (Nf, 2Sz) of the head chain,
    2Sz = Nf mod 2 by default (charge_scan): the head is solved there,
    and only its charge neighbours are scanned besides it, which join the
    basis at T > 0; a warning says when a neighbour is clearly lower.
    The hand-over is at the Wilson site k0 and the NRG tail runs on
    the sites k0 + 1 to n - 1 with keep states per shell, at T
    (head_tail_poles, with Lambda as the window of the fade). The tail
    of a twist starts from the head of the same twist: the head takes
    eps[:nh] and t[:nh-1] of the one chain of n sites.

    device runs the forward pass of the tail on a device
    (nrgspectral.spectral_poles, nrgdevice): None the host, "torch" a
    CUDA card, "torch:cpu" the same route on the CPU. su2 (default "auto")
    joins the members of the multiplet of a head of S >= 1 to the
    hand-over basis (module docstring, "The multiplet of a head"), False
    leaves them out. Extra keywords go to head_tail_poles (basis, states,
    task, nkry, task_tol, join, window, join_factor, ...) and from there
    to spectral_poles.
    task="defer" returns the PendingTask of head_tail_poles with the
    fields below saved in it, and finish_task(pending) returns what this
    call returns inline (the route of a GPU job over many twists,
    mps_gpu_plan.md section 16). adaptive=True (an extra keyword of
    head_tail_poles) takes the derivatives of the chain from
    wilsonchain.wilson_chain_dz of the same n, Lambda, D, z and mesh, and
    the result holds the sensitivities of head_tail_poles.

    Refused with a ValueError before the head chain is built, so before
    any solve: a backend without sectors
    on this route (v2, julia_live), nh < 2, k0 outside 0..nh-2, n <= nh,
    Gamma <= 0, T < 0, D <= 0, Lambda <= 1, an unknown basis, an su2 that
    is not "auto", True or False, su2=True with basis="plain", a tip
    that is not an orbital of the cluster, a span that is not an integer
    >= 0, and a sector that is not an
    int or a pair of ints, or not a sector of the head chain (Nf outside
    0..2(no + nh), 2Sz of the other parity or negative, 2Sz above
    min(Nf, 2(no + nh) - Nf)), or a sector given with ne or with a span
    other than 1; keep other than None or an integer >= 1, and the
    keywords of head_tail_poles that _check_tail_args refuses (b, es,
    join, window, task, states, nkry, task_tol, join_factor). Refused with
    a TypeError
    before the head chain is built: wilson= and the other arguments that
    cluster_poles sets itself, and a keyword that neither head_tail_poles,
    tail_poles nor nrgspectral.spectral_poles takes. A cluster that does
    not keep the spin flip (a Zeeman field) is refused by
    cluster_head_chain, also before any solve.

    Returns the ClusterHeadTailSpectrum of head_tail_poles with, besides
    its own fields, Gamma, D, Lambda, z, mesh, n, nh, mu, tD, wilson
    (the chain (eps, t) of n sites) and head_scan (the record of
    charge_scan without the chains it holds: energies, solves with the
    sweep record of every solve, lowest, spread (None for a sector with
    no two solves at one bond dimension), gains, gap, recheck,
    span, extended, fixed, starts, scan_maxm and maxm). With info=True it
    returns (result, info), info the dict of the certificates of
    head_tail_poles (basis_change, handover_change, ecut_next, ecut_next_min,
    tail_weight, task_missing, task_krylov, task_precision, converged,
    cost and bounds;
    section 7 of docs/new_methods/impurity_cluster_nrg/mps_gpu_plan.md),
    with cost["scan"] the wall seconds of charge_scan, which cost["total"]
    includes here."""
    from . import wilsonchain
    n = nrgspectral._default_sites(n, T, Lambda, D,
                                   stop_omega=kwargs.get("stop_omega"))
    _check_public(v, Gamma, tips, nh, k0, n, T, itensor_version, D, Lambda,
                  kwargs.get("basis", DEFAULT_BASIS), su2, sector, ne,
                  span=span, keep=keep, extra=kwargs)
    nh, k0, n = int(nh), int(k0), int(n)
    eps, t = wilsonchain.wilson_chain(n, Lambda=Lambda, band=(-D, D), z=z,
                                      mesh=mesh)
    tD = nrgspectral.bath_hopping(Gamma, D=D, Lambda=Lambda, mesh=mesh)
    fc = cluster_head_chain(hcluster, v, tD, eps[:nh], t[:nh - 1], mu=mu,
                            order=order, itensor_version=itensor_version,
                            maxm=maxm, nsweeps=nsweeps)
    import time
    t0 = time.perf_counter()
    c, _, _ = charge_scan(fc, ne=ne, span=int(span), scan_maxm=scan_maxm,
                          starts=starts, sector=sector)
    t_scan = time.perf_counter() - t0
    if info: # head_tail_poles takes info= only when it is asked for
        kwargs["info"] = True
    if kwargs.get("adaptive"): # the derivatives of the chain of n sites
        kwargs["wilson_dz"] = wilsonchain.wilson_chain_dz(
            n, Lambda=Lambda, band=(-D, D), z=z, mesh=mesh)
    out = head_tail_poles(c, k0, tips, wilson=(eps, t), keep=keep, T=T,
                          Lambda=Lambda, device=device, su2=su2, **kwargs)
    cluster = dict(t_scan=t_scan, fields=dict(
        Gamma=Gamma, D=D, Lambda=Lambda, z=z, mesh=mesh, n=n, nh=nh, mu=mu,
        tD=tD, wilson=(eps, t),
        head_scan={k: copy.deepcopy(x) for k, x in c.head_scan.items()
                   if k not in _SCAN_CHAINS}))
    if isinstance(out, PendingTask):
        out.level, out.cluster = "cluster_poles", cluster
        _check_host(out)
        return out
    r, certificates = out if info else (out, None)
    _apply_cluster(r, certificates, cluster)
    return (r, certificates) if info else r


def _apply_cluster(r, certificates, cluster):
    """The fields cluster_poles sets on the result r of head_tail_poles,
    and the charge scan in its cost: the inline route and finish_task."""
    if certificates is not None:
        certificates["cost"]["scan"] = cluster["t_scan"]
        certificates["cost"]["total"] += cluster["t_scan"]
    for k, x in cluster["fields"].items():
        setattr(r, k, x)


# the defaults of cluster_poles, which cluster_didv checks before its loop
_POLES_DEFAULTS = {name: p.default for name, p in
                   _inspect.signature(cluster_poles).parameters.items()
                   if p.default is not _inspect.Parameter.empty}


def twist_scatter(values, peaks):
    """{name: [the zero-bias value of each twist]} and {name: the peak of
    the averaged curve} -> {name: the standard deviation over the peak},
    None for one twist or a zero peak. In units of the peak, as every
    other certificate: over the mean it blew up at a zero-bias dip (0.44
    on a singlet dimer whose twists agree)."""
    out = {}
    for name, x in values.items():
        x = np.asarray(x, dtype=float)
        m = abs(float(peaks.get(name, 0.0)))
        out[name] = (float(np.std(x))/m if len(x) > 1 and m > 0.0 else None)
    return out


def _warn_twist_scatter(scatter, sectors, tol=TWIST_SCATTER_TOL):
    """Warn once when a scatter of twist_scatter is above tol, naming the
    keywords that can lower it: Lambda or nz when the lowest sector of
    the head changes between twists, and sector= to solve every twist in
    one sector, keep or maxm when it does not (mps_gpu_plan.md section
    7). Returns True when it warned."""
    # a NaN scatter fails the bound, as a scatter above it
    bad = {k: s for k, s in scatter.items()
           if s is not None and not s <= tol}
    if not bad:
        return False
    import warnings
    worst = max(bad.values())
    if len(set(sectors)) > 1:
        why = ("the lowest sector of the head changes between twists (%s), "
               "so the scatter is a property of the discretized model, "
               "which keep and maxm cannot cure: raise nz or change "
               "Lambda, or give sector= to solve every twist in one sector"
               % ", ".join("(%d, %d)" % s for s in sectors))
    else:
        why = ("the lowest sector of the head is (%d, %d) at every twist, "
               "so the scatter comes from the truncation: raise keep or "
               "maxm" % sectors[0])
    warnings.warn("cluster_didv: the zero-bias value scatters by %.3g of "
                  "the peak over the twists (%s, above %g); %s"
                  % (worst, ", ".join(sorted(bad)), tol, why),
                  RuntimeWarning, stacklevel=4) # the caller of cluster_didv
    return True


@capabilities.experimental("stm.nrg_cluster_mps")
def cluster_didv(es, hcluster, v, Gamma, tips, T, nz=4, b=0.6, omega0=None,
                 spin_factor=2.0, info=False, **kwargs):
    """dI/dV of a tip on each tip orbital (tips: {name: orbital}) at the
    biases es, from the poles of cluster_poles averaged over nz twists
    z = k/nz (ysrtk.zaverage.twists, as nrgspectral.impurity_didv), each
    broadened by the log-Gaussian kernel of width b and, at T > 0,
    convolved with the Fermi function of the tip (nrgspectral.curve,
    thermal_didv, omega0 default T/4; at T = 0 the floor of curve, one
    for all twists). spin_factor multiplies the spin-up spectrum: 2 is
    the sum over spin, which SU(2) allows. Extra keywords go to
    cluster_poles (nh, k0, n, Lambda, D, mesh, mu, maxm, keep,
    itensor_version, device, ...), all but z, which nz sets. The defaults
    nz = 4 and b = 0.6 keep nz b above 1, where the comb of the average
    is small (docs/new_methods/impurity_cluster_nrg/README.md, section
    7a), with fewer twists than impurity_didv, since each twist here is a
    DMRG solve.

    Each twist is solved cold, from its own charge scan. A warm start
    from the head of the previous twist is not done: each twist is a new
    chain and a new session, the head is a promoted sector state of its
    own clone, and the lowest sector may change from twist to twist, which
    is what the certificate below reads. On a large head the lowest
    sectors can be closer than the noise of a solve from start to start,
    and then two twists land in different sectors by chance. sector=
    (an int Nf or a pair (Nf, 2Sz), passed to cluster_poles) solves every
    twist in that one sector, with the charge scan reduced to its two
    neighbours.

    The twists are checked: twist_scatter is, per tip, the standard
    deviation of the zero-bias value over the twists divided by the peak
    of the averaged curve
    (section 7 of docs/new_methods/impurity_cluster_nrg/mps_gpu_plan.md).
    Above TWIST_SCATTER_TOL it warns once, and says whether the lowest
    sector of the head changes between twists (then Lambda or nz is the
    keyword, or sector=) or not (then keep or maxm). At T = 0 the
    zero-bias value of a twist is its curve read at the common floor of curve, where single
    twists differ by their last shells, so the scatter holds that too and
    the bound, which is not calibrated, can fire without a truncation
    problem. At T > 0 a chain that ends above T warns, as in
    nrgspectral.impurity_didv, naming n (info["reached"]).

    Refused before any twist is solved: z (nz sets the twists),
    task="defer" (cluster_poles and finish_task per twist, then
    didv_from_twists), b not finite and > 0, omega0 not None nor finite
    and > 0, spin_factor not finite and > 0, and everything cluster_poles
    refuses before its head chain is built (span included).

    Returns (es, {name + "_up": dI/dV}), the keys of impurity_didv. With
    info=True it returns (es, curves, info) with info["twists"] (the
    info of cluster_poles of each twist), "twist_scatter", "sectors" (the
    sector (Nf, 2Sz) of the head of each twist, the lowest one or that of
    sector=), "reached" (whether the chain reaches T), "converged" (every
    twist converged, no scatter above its bound and the chain reaches T;
    one twist has no
    scatter and does not fail it), "results" (the result of each twist),
    "z" and "A_z" ({name + "_up": curve per twist}).

    adaptive=True (passed to cluster_poles) broadens every pole with its
    own width at b and b_min (didv_from_twists; b_min in the keywords,
    None for nrgspectral.B_MIN), and both also go to head_tail_poles,
    where the Krylov stop of TASK reads the adaptive curve at them,
    unless b is given for cluster_poles as well."""
    from .ysrtk.zaverage import twists
    es = np.asarray(es, dtype=float)
    if "z" in kwargs:
        raise ValueError("cluster_didv averages over the twists that nz "
                         "sets; use cluster_poles for one z")
    task = kwargs.get("task")
    if isinstance(task, str) and task == "defer": # other values: task must be
        raise ValueError("cluster_didv cannot defer TASK (task=%r): call "
                         "cluster_poles(task=\"defer\") for each twist, "
                         "finish_task on each, and didv_from_twists on the "
                         "results" % (kwargs["task"],))
    zs = twists(nz)
    _check_didv_args(b, omega0, spin_factor, "cluster_didv")
    a = dict(_POLES_DEFAULTS)
    a.update(kwargs)
    a["n"] = nrgspectral._default_sites(a["n"], T, a["Lambda"], a["D"],
                                        stop_omega=a.get("stop_omega"))
    own = set(_POLES_DEFAULTS) # the keywords of cluster_poles itself
    _check_public(v, Gamma, tips, a["nh"], a["k0"], a["n"], T,
                  a["itensor_version"], a["D"], a["Lambda"],
                  a.get("basis", DEFAULT_BASIS), a["su2"], a["sector"],
                  a["ne"], span=a["span"], keep=a["keep"],
                  extra={k: x for k, x in kwargs.items() if k not in own},
                  where="cluster_didv")
    res, infos = [], []
    if kwargs.get("adaptive"):
        kwargs = dict(kwargs)
        kwargs.setdefault("b", b)
    for z in zs:
        out = cluster_poles(hcluster, v, Gamma, tips, z=z, T=T, info=info,
                            **kwargs)
        r, inf = out if info else (out, None)
        res.append(r)
        infos.append(inf)
    curves, extra = _didv_from_twists(es, res, T, b=b, omega0=omega0,
                                     spin_factor=spin_factor,
                                     keys=[name + "_up" for name in tips],
                                     b_min=kwargs.get("b_min"))
    if not info:
        return es, curves
    converged = (not extra["warned"]) and all(bool(i.get("converged"))
                                              for i in infos)
    return es, curves, dict(twists=infos, twist_scatter=extra["twist_scatter"],
                            sectors=extra["sectors"], converged=converged,
                            reached=extra["reached"],
                            results=res, z=zs, A_z=extra["A_z"])


def _check_didv_args(b, omega0, spin_factor, where):
    """The keywords of the dI/dV of the twists, before any twist is
    solved or averaged: b finite and > 0, omega0 None or finite and > 0,
    spin_factor finite and > 0."""
    if not _real_above(b, 0.0):
        raise ValueError("%s: b must be finite and > 0, got %r" % (where, b))
    if omega0 is not None and not _real_above(omega0, 0.0):
        raise ValueError("%s: omega0 must be None or finite and > 0, got %r"
                         % (where, omega0))
    if not _real_above(spin_factor, 0.0):
        raise ValueError("%s: spin_factor must be finite and > 0, got %r"
                         % (where, spin_factor))


# the fields of a result of cluster_poles (set by _apply_cluster, and k0
# of head_tail_poles) that every twist of one average shares: the model
# and its discretization. maxm, keep and the others may differ
_TWIST_FIELDS = ("Gamma", "D", "Lambda", "mesh", "n", "nh", "mu", "k0")
TWIST_Z_TOL = 1e-12 # two twists are the same z to this
TWIST_FIELD_TOL = 1e-12 # and the same T and model field to this, relative,
# since one job per twist may run on nodes with other BLAS kernels


def _same_field(x, y):
    """Two values of a field of the twists (_TWIST_FIELDS) are the same:
    numbers to TWIST_FIELD_TOL relative, anything else by equality."""
    try:
        a, b = float(x), float(y)
    except (TypeError, ValueError):
        return x == y
    return abs(a - b) <= TWIST_FIELD_TOL*max(abs(a), abs(b), 1e-300)


def _check_twists(results, T):
    """The T of the average and the refusals of didv_from_twists on the
    results (module docstring of didv_from_twists). Returns T."""
    import warnings
    have = [getattr(r, "T", None) for r in results]
    if T is None:
        Ts = sorted({float(x) for x in have if x is not None})
        if not Ts:
            raise ValueError("didv_from_twists: T is not given and the "
                             "results carry none; pass T=")
        if Ts[-1] - Ts[0] <= TWIST_FIELD_TOL*max(abs(Ts[-1]), 1e-300):
            Ts = [Ts[0]] # one T up to the last bits of another node
        if len(Ts) > 1:
            raise ValueError("didv_from_twists: the results were solved at "
                             "different T (%s); one average has one T"
                             % ", ".join("%g" % x for x in Ts))
        T = Ts[0]
    if isinstance(T, np.ndarray) and T.ndim == 0:
        T = T.item() # as np.load gives a scalar back
    if not (_real_above(T, -1.0) and T >= 0.0):
        raise ValueError("didv_from_twists: T must be finite and >= 0, got %r"
                         % (T,))
    T = float(T)
    for x in have:
        if x is not None and abs(float(x) - T) > 1e-12*max(abs(T), 1e-300):
            raise ValueError("didv_from_twists: a twist was solved at T = %r "
                             "and the average asks for T = %r; the tail of a "
                             "twist holds the Boltzmann weights of its own T, "
                             "so pass T=None to read it off the results"
                             % (x, T))
    for name in _TWIST_FIELDS:
        vals = [getattr(r, name, None) for r in results]
        if all(x is None for x in vals):
            continue
        if any(not _same_field(x, vals[0]) for x in vals):
            raise ValueError("didv_from_twists: the twists differ in %s (%s), "
                             "so they are not the twists of one model and one "
                             "discretization" % (name, ", ".join(
                                 repr(x) for x in vals)))
    zs = [getattr(r, "z", None) for r in results]
    if any(x is None for x in zs):
        return T
    z = np.sort(np.asarray(zs, dtype=float))
    if np.any(np.diff(z) <= TWIST_Z_TOL):
        raise ValueError("didv_from_twists: a twist is there twice (z = %s); "
                         "each z of the average once" % ", ".join(
                             "%g" % x for x in zs))
    from .ysrtk.zaverage import twists
    comb = twists(len(z))
    if np.max(np.abs(z - comb)) > TWIST_Z_TOL:
        warnings.warn("didv_from_twists: the twists z = %s are not the comb "
                      "z = k/%d, k = 0..%d, of an average of %d twists "
                      "(ysrtk.zaverage.twists, as cluster_didv), so the "
                      "average is not the one of cluster_didv(nz=%d); pass "
                      "the results of every twist of the comb"
                      % (", ".join("%g" % x for x in z), len(z), len(z) - 1,
                         len(z), len(z)), RuntimeWarning, stacklevel=4)
    return T


def _didv_from_twists(es, results, T=None, b=0.6, omega0=None,
                      spin_factor=2.0, keys=None, b_min=None):
    """The dI/dV of cluster_didv from the results of cluster_poles at the
    twists of an average (the same model and keywords, one z each): the
    curve of every tip, broadened with the log-Gaussian kernel of width b
    and the Fermi function of the tip at T > 0, with one floor for all
    twists (nrgspectral.FLOOR times the largest omega_N), averaged over
    the twists, and their scatter at zero bias (twist_scatter, which warns
    above TWIST_SCATTER_TOL). This is the second half of cluster_didv,
    for twists solved apart, for instance one per job of an array: pass
    the results in any order, the average does not depend on it. keys:
    the operators to average (default every one of the results, which
    are name + "_up" of the tips).

    T defaults to None, the T the results were solved at (their field T,
    one for all). Refused with a ValueError before anything is averaged:
    no result; a T given that differs from the T of a result, or results
    of different T, since the tail of a twist holds the Boltzmann weights
    of its own T; T not finite and >= 0, b not finite and > 0, omega0 not
    None nor finite and > 0, spin_factor not finite and > 0; a z that is
    there twice (to TWIST_Z_TOL), which would weigh one mesh twice; and
    results that differ in a field of the model or of its discretization
    (_TWIST_FIELDS: Gamma, D, Lambda, mesh, n, nh, mu and k0). A field
    that no result carries is not compared, so results of
    head_tail_poles, which hold no z or model fields, are averaged as
    given. The results may differ in maxm, keep and the other settings.
    Results of an adaptive call (sens_by_operator) are broadened with the
    width of each pole, its r through the gate of
    ysrtk.zaverage.task_sensitivity at b, and b_min
    (nrgspectral.adaptive_widths); a twist without them takes r = 1.
    A set of z that is not the comb z = k/nz of nz twists
    (ysrtk.zaverage.twists) gives a RuntimeWarning: its average is not
    the one of cluster_didv.

    Returns (curves, extra): curves {name + "_up": dI/dV}, extra a dict
    with A_z ({key: curve per twist}), twist_scatter, sectors (the lowest
    sector (Nf, 2Sz) of the head of each twist), reached (whether the
    chain of every twist ends at or below T, nrgspectral._chain_reaches,
    which warns) and warned (whether the scatter or the chain warned)."""
    es = np.asarray(es, dtype=float)
    results = list(results)
    if not results:
        raise ValueError("didv_from_twists needs the result of at least one "
                         "twist")
    _check_didv_args(b, omega0, spin_factor, "didv_from_twists")
    T = _check_twists(results, T)
    if keys is None:
        keys = sorted(results[0].by_operator)
    keys = list(keys)
    for r in results:
        missing = [k for k in keys if k not in r.by_operator]
        if missing:
            raise ValueError("didv_from_twists: a twist has no %s (it holds "
                             "%s)" % (missing, sorted(r.by_operator)))
    floor = nrgspectral.FLOOR*max(r.tail.omega_n[-1] for r in results)
    adaptive = any(getattr(r, "sens_by_operator", None) is not None
                   for r in results)
    if b_min is None:
        b_min = nrgspectral.B_MIN
    curves, Az, zero = {}, {}, {}
    for key in keys:
        Az[key], zero[key] = [], []
        for r in results:
            om, wt = r.by_operator[key]
            kw = dict(T=T, omega_N=r.tail.omega_n[-1], b=b, omega0=omega0,
                      floor=floor)
            if adaptive:
                rr = getattr(r, "sens_by_operator", None)
                kw["b_min"] = b_min
                kw["sens"] = (np.ones(len(om)) if rr is None else _gated(
                    {key: (om, wt)}, {key: (rr[key],
                                            r.residual_by_operator[key])},
                    T, b, omega0=omega0, omega_N=r.tail.omega_n[-1],
                    b_min=b_min, edge=getattr(r, "task_edge", None))[key][2])
            Az[key].append(spin_factor*nrgspectral.curve(es, om, wt, **kw))
            zero[key].append(spin_factor*float(nrgspectral.curve(
                np.array([0.0]), om, wt, **kw)[0]))
        curves[key] = np.mean(Az[key], axis=0)
    sectors = [(int(r.sector["Nf"]), int(r.sector["Sz"])) for r in results]
    scatter = twist_scatter(zero, {k: float(np.max(np.abs(c)))
                                   for k, c in curves.items()})
    warned = _warn_twist_scatter(scatter, sectors)
    reached = nrgspectral._chain_reaches(results, T, "cluster_didv",
                                         stacklevel=4)
    return curves, dict(A_z=Az, twist_scatter=scatter, sectors=sectors,
                        warned=warned or not reached, reached=reached)


# The entry points of the capability stm.nrg_cluster_mps that are defined
# above, marked here so that their definitions stay as they are. Each
# warns once per process while the row is experimental.
cluster_head_chain = capabilities.experimental("stm.nrg_cluster_mps")(
    cluster_head_chain)
charge_scan = capabilities.experimental("stm.nrg_cluster_mps")(charge_scan)
tail_poles = capabilities.experimental("stm.nrg_cluster_mps")(tail_poles)
head_tail_poles = capabilities.experimental("stm.nrg_cluster_mps")(
    head_tail_poles)
# cluster_didv calls the unmarked one, so that it warns once, as itself
didv_from_twists = capabilities.experimental("stm.nrg_cluster_mps")(
    _didv_from_twists)
finish_task = capabilities.experimental("stm.nrg_cluster_mps")(finish_task)
