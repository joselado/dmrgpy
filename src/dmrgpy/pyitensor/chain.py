"""Chain: the session/handle facade, mirroring mpscpp3/chain_session.h's
Chain class method-by-method (and mpscpp3/bindings.cc's pybind11 surface,
minus the pybind11 plumbing itself -- there is no C++ boundary here, so
every method just returns native Python/numpy objects directly).

Args("Cutoff",...,"MaxDim",...) bags become explicit cutoff=/maxdim=
keyword arguments throughout, since Python already has real keyword
arguments and reimplementing a stringly-typed Args class would add
nothing. Every other design choice, quirk, and cross-reference below
points back to the specific chain_session.h comment it mirrors -- this
file is a close transcription, not a redesign, precisely so it inherits
that file's already-debugged behavior rather than re-deriving it.
"""

import itertools
from contextlib import contextmanager
from functools import lru_cache, wraps

import numpy as np

from .autompo import AutoMPO
from .dmrg import dmrg, dmrg_excited, dmrg_generalized, stop_scale_cap
from .mpobuilder import term_moves, to_mpo
from .mpsalgebra import applyMPO, inner, nmultMPO, BatchedBras
from .mpsalgebra import sum as mps_sum
from .mpsalgebra import randomMPS, traceC, mpo_dagger, mpo_is_hermitian
from .mpsalgebra import _fresh_link_copy, _mps_arrays_lpr_device, sum_many
from .mpsalgebra import real_copy, complex_copy_inplace, overlap_matrix
from .metts import local_sweep as _metts_local_sweep
from .metts import metts_thermal_average as _metts_thermal_average
from .metts import imaginary_time_evolve as _metts_imaginary_time_evolve
from .metts import metts_dynamical_correlator as _metts_dynamical_correlator
from . import sector as sectortk
from . import qndmrg as _qndmrg
from .grading import Grading
from .sites import SiteX
from .sites.base import is_fermionic
from .svd import svd
from .sweeps import Sweeps
from .mpscontainer import _link_at, MPS
from .index import Index
from .tdvp import tdvp_step as _tdvp_step_fn
from .implicit import implicit_step as _implicit_step
from .clik import krylov_spectrum as _clik_krylov_spectrum
from .tebd import TEBDEvolver as _TEBDEvolver
from .gse import global_subspace_expand as _global_subspace_expand_fn
from .cbe import dmrg_cbe as _dmrg_cbe, tdvp_cbe_step as _tdvp_cbe_step_fn
from .kpm_energy_truncation import energy_truncate as _kpm_energy_truncate
from .tensor import ITensor, commonIndex, contract_arrays, contract_many, dag, delta, noPrime, prime, swapPrime
from . import backend as _bk

_BUILD_CUTOFF = 1e-14  # mo_terms.h's build_mpo() never exposes a cutoff knob at all
# Starts an excited-state solve in a sector gets before it raises (see
# Chain.excited_states). A retry costs only when a solve stops outside the
# sector. With the start that also draws uniform product states
# (sector.sector_state_arrangements, 2026-12-06) the last state of a full
# 4-state sector (4 Heisenberg sites at Sz=2) stopped outside it in all 3
# tries for 3 of 8 seeds; 10 tries passed 8 of 8.
_EXCITED_SECTOR_TRIES = 10
# Sweeps of few local steps before the schedule of an excited state, where H
# conserves a charge the sector does not fix (dmrg.dmrg_excited, slow).
EXCITED_SLOW_SWEEPS = 4
# The weight of an excited state on the states found before it above which
# its solve was trapped in one of them.
TRAPPED_WEIGHT = 1e-2
# The solves of state-averaged DMRG when a level of the sector is missing, and
# the bond dimension and the sweeps of the short solve that looks for one
# (Chain._missed_level)
SA_TRIES = 4
SA_PROBE_MAXM = 20
SA_PROBE_SWEEPS = 6
# The product states of low energy that give a start of an excited level where
# the diagonal terms of H are far larger than the others
# (Chain._low_superposition).
LOW_PRODUCT_STATES = 256
# Above this weight outside its sector, a solved ground state of a sector is
# in another sector (H drives the charge away, or the penalty is too weak),
# and Chain._settle_in_sector raises instead of projecting it back.
SECTOR_LEAK_RAISE = 0.5

# An energy variance contracted as two layers of H-E is a sum of terms of
# order S^2, S the larger of |E| and the sum of |coefficients| of H, and its
# rounding was at most 5e-15 E^2 (3e-11 at E = -81 on v3, 1.4e-17 S^2 on
# "python" at 24 sites). Below this many S^2 it is read by a route
# without the cancellation (Chain._energy_fluctuation, and
# groundstate.session_energy_variance on v3).
VARIANCE_ROUND_TOL = 1e-13

# A ground-state solve of a real Hamiltonian from a real start runs in
# float64 (backend.real_arithmetic): about twice as fast as complex128, with
# the same energy to rounding. False keeps every solve complex.
REAL_ARITHMETIC = True
# A fresh ground-state solve in a conserved sector runs at the full maxm from
# its first sweep, without the bond-dimension ramp, as on v3 (chain_session.h)
# and as the excited states and gs_energy_generalized always did. A warm
# start and every solve outside a sector keep the ramp. The dense route
# holds the sector by a penalty, and a charge H conserves and the sector
# does not fix (the occupation of a Kondo impurity, the S^z of each half of
# an uncoupled dimer) keeps whatever weight the first sweeps leave it: no
# Krylov local solve enters a block of such a charge its start has no
# weight in. The start (sector.sector_mps) has 7 to 27 percent of its weight
# on a singly occupied impurity, and the low-maxdim sweeps of the ramp cut
# it to zero. Measured on Triton against ED in the sector, ramp against full
# maxm on the same draws (2026-12-11): kondo_chain(5, J=0.6, Delta=0.1) at
# Sz=0, 8 of 400 draws at +3.27 to 0 of 400; the Kondo scan of
# 2026-12-06 (n 2 to 6, J 0.3/0.6/1.2, Delta 0/0.1, 2Sz 0/1/2, maxm 60,
# 15 sweeps, ten draws a point) 11 of 900 to 0 of 900; the surrogate dimer
# of test_ysr_parity.py through the warm route of the surrogate tools
# (paritystate._solve_sector), 16 of 400 to 3 of 400, and 0 of 400 since
# they choose its S^z split before the solve (ysrtk/surrogate.py,
# 2026-12-18). A cold solve of that dimer here still stops in a wrong split
# in 34 of 200 draws, which is open. Every one of those misses
# had converged=True and no warning. It costs 1.7x to 1.9x on a fresh
# Heisenberg or Hubbard solve of 20 to 100 sites at maxm 64 and 15 sweeps,
# where nothing missed, and on a 60-site Hubbard chain at that maxm the
# energy came out 1.6e-6 higher. Solving each invariant group of the
# two-site problem on its own (the idea of qndmrg on the branch
# night/qndmrg-gate) was measured too: under the ramp it left 2 of 900
# Kondo misses and the dimer at 16 of 400, and with this rule it put the
# dimer in a wrong split in 35 of 400 solves (this rule alone: 3 of 400),
# so it was not kept.
SECTOR_FULL_MAXM = True
# A fresh sector solve whose H conserves a charge the sector does not fix
# (qndmrg.extra_charge): the first sweep is Lanczos, as that of a fresh
# plain solve (dmrg.FRESH_SWEEP_LANCZOS). Every fresh sector solve is checked
# against the lowest product state of the sector (sector.lowest_product_state,
# with EXTRA_CHARGE_STATES draws where its sweep is not exact), a variational
# bound (Chain._extra_charge_probe). groundstate.py's check_product_bound does
# it for v3.
EXTRA_CHARGE_LANCZOS = True
EXTRA_CHARGE_PROBE = True
EXTRA_CHARGE_STATES = 512
EXTRA_CHARGE_TOL = 1e-8
# The Chebyshev step of the KPM recursion tells the density-matrix sum that
# its first input, the output of the density-matrix apply, is
# right-orthogonal (_chebyshev_step). False sends it through mps_sum.
KPM_FAST = True
# Under JAX (backend.set_backend or set_kpm_backend) the recursion runs in
# kpmdevice.py, with one density-matrix pass per Chebyshev step. False
# takes the recursion below.
KPM_DEVICE = True
# In a conserved sector, every Chebyshev vector of the KPM recursion is
# projected on its sector by the charge grading (Grading.project, after
# the sum of each step, and the seeds too). The recursion runs on dense
# storage, and each truncation of the density-matrix apply and sum puts
# weight into other sectors; with a chemical potential or a field those
# sectors lie outside the Chebyshev window, and the weight grows there as
# T_k does outside [-1,1]. Measured on a 10-site t-V chain at Nf=5 with
# H + mu*N: at mu=3 <(Q-q)^2> of the vectors went from 6e-15 at step 11
# to 12 at step 31, and at mu=12 the moment bound raised at kpmmaxm 30
# and 6, where v3 and mode="ED" give the mu=0 curve (2026-12-15 review of
# the cross-sector KPM plan). False turns the projection off.
KPM_SECTOR_PROJECT = True
# The weight a sketched sum may have outside its sector before the
# projection. The sketch puts at most 1e-3 there where maxm cuts; more is an
# operator or a state of another charge.
SKETCH_LOSS_MAX = 1e-2
# The weight outside the sector below which a state without labels is in it:
# rounding leaves 1e-15. Ten times the cutoff when that is larger, since the
# truncation of the sum removes such a part anyway.
SECTOR_LOSS = 1e-13
# Rank tolerance of the real gauge of an MPO (_real_mpo): a bond whose real
# span is smaller than its dimension at this tolerance is not taken, and the
# solve stays complex, so no weak channel is ever cut to get a real MPO.
_REAL_MPO_TOL = 1e-13


def _warn_kpm_on_host(what):
    """A KPM recursion with no device kernels runs under NumPy although
    backend.set_kpm_backend("jax") is on: say so"""
    if _bk.kpm_backend() == "jax" and not _bk.is_device():
        import warnings
        warnings.warn("KPM: backend.set_kpm_backend(\"jax\") is on, but %s has "
                      "no kernels there, so this recursion runs under NumPy"
                      % what, stacklevel=3)


def _real_mpo(H):
    """H as an MPO with float64 site arrays, when H is a real operator;
    None otherwise. The "python" AutoMPO writes S_y S_y with imaginary site
    tensors, so the MPO of a real H is complex entry by entry: bond by bond
    from the left, the left block is written in a real orthonormal basis of
    the span of its real and imaginary parts (task.real_mpo), which has the
    bond dimension of the block exactly when the operator is real. Unlike
    task.real_mpo this refuses a bond whose real span is smaller, rather
    than cutting it, so the operator is the same to rounding. Must be
    called inside backend.real_arithmetic()."""
    from .index import Index
    from .mpscontainer import MPO
    n = H.length()
    host = []
    for i in range(1, n + 1):
        W = H.A(i)
        sout = next(ind for ind in W.inds if ind.hastags("Site") and ind.plev == 1)
        sin = next(ind for ind in W.inds if ind.hastags("Site") and ind.plev == 0)
        left = commonIndex(H.A(i - 1), W) if i > 1 else None
        right = commonIndex(W, H.A(i + 1)) if i < n else None
        order = [ind for ind in (left, sout, sin, right) if ind is not None]
        arr = np.asarray(_bk.to_host(W.transpose_to(order)))
        if left is None:
            arr = arr.reshape((1,) + arr.shape)
        if right is None:
            arr = arr.reshape(arr.shape + (1,))
        host.append((arr, sout, sin))
    G = np.ones((1, 1))
    out = []
    for l, (W, sout, sin) in enumerate(host):
        X = np.tensordot(G, W, axes=(1, 0))
        a, d1, d2, b = X.shape
        if l == n - 1:
            scale = float(np.max(np.abs(X)))
            if np.iscomplexobj(X) and float(np.max(np.abs(X.imag))) > \
                    _REAL_MPO_TOL * max(scale, 1e-300):
                return None
            out.append(np.ascontiguousarray(X.real))
            break
        M = X.reshape(a * d1 * d2, b)
        if not np.iscomplexobj(M) or not np.any(M.imag):
            # already real: keep the bond as it is
            out.append(np.ascontiguousarray(np.real(X)))
            G = np.eye(b)
            continue
        U, S, _ = np.linalg.svd(np.concatenate([M.real, M.imag], axis=1),
                                full_matrices=False)
        r = int(np.sum(S > _REAL_MPO_TOL * S[0])) if S[0] > 0 else 0
        if r != b:
            return None
        Q = U[:, :r]
        G = Q.T @ M
        out.append(np.ascontiguousarray(Q.reshape(a, d1, d2, r)))
    links = [Index(out[i].shape[3], tags="Link,l={}".format(i + 1))
             for i in range(n - 1)]
    tensors = []
    for i, (arr, (_, sout, sin)) in enumerate(zip(out, host), start=1):
        inds = []
        if i > 1:
            inds.append(links[i - 2])
        else:
            arr = arr[0]
        inds += [sout, sin]
        if i < n:
            inds.append(links[i - 1])
        else:
            arr = arr[..., 0]
        tensors.append(ITensor(tuple(inds), _bk.xp().asarray(
            np.ascontiguousarray(arr))))
    mpo = MPO(tensors)
    mpo.center = None
    return mpo
# Krylov steps per local solve of the reduced-effort upper band edge
# (_maximum_energy), in place of dmrg()'s floor of 200.
_BOUND_NITER = 20


# Weight below which a direction of the strip sweep is a zero to roundoff,
# s below about 1e-14 of the largest. A cutoff of 0 dropped only exact
# zeros, which an SVD of a padded block no longer returns once svd.py's
# Gram route refactorizes its kept block (ec2e2eb): the padding came back
# as singular values of 1e-17, survived the strip, and a padded entangled
# state evolved with the flag off left the unpadded run by 8.9e-8 (the
# 7.0e-8 of finding 18 before its fix).
_STRIP_CUTOFF = 1e-28


def _strip_sweep(psi):
    """The lossless strip itself: an SVD sweep to the far end and back with
    padding suspended, which drops the singular values that are zero to
    roundoff (weight below _STRIP_CUTOFF) and leaves psi right-canonical
    with its center at site 1. Mutates psi's own tensor list."""
    n = psi.length()
    with _bk.pad_bonds_suspended():
        if psi.center is None:
            # _shift_left's SVD is exact from any gauge, so the far end is
            # as good a starting point as any
            psi.center = n
        psi.position(n, cutoff=_STRIP_CUTOFF)
        psi.position(1, cutoff=_STRIP_CUTOFF)
    return psi


def _bond_dims(psi):
    return [_link_at(psi, i, i + 1).dim for i in range(1, psi.length())]


def _renormalized(psi, norm0):
    """psi scaled in place back to norm norm0, the evolve_and_measure_*
    loops' per-step undoing of truncation's norm loss (see
    Chain.evolve_and_measure_tdvp). A zero state is returned as it is."""
    nrm = np.sqrt(abs(inner(psi, psi)))
    if nrm > 0:
        psi *= norm0 / nrm
    return psi


def _strip_bond_padding(psi):
    """Remove the zero directions `backend.set_pad_bonds` appended to psi's
    bonds, losslessly, and leave psi right-canonical with its center at
    site 1 (what one-site TDVP's first half-sweep wants). Mutates psi's own
    tensor list when it strips, so the caller hands it a chain it owns.

    Keyed on the state, not only on the flag. With padding on, psi is
    swept in place, as it always was. With padding off, psi may still
    carry padding from earlier, a ground state computed under
    set_pad_bonds(K) and evolved after the flag was cleared or inside
    pad_bonds_suspended(), and then it is the flag that is wrong about
    the state: the run used to be finding 16's one-site TDVP on the
    bond-K manifold, 0.4929 off the unpadded trajectory from a Neel start
    (2026-09-24b audit, finding 18). So the same sweep runs on a copy, and
    the copy is adopted only if some bond dimension shrank; otherwise psi
    is returned exactly as it came in, so that an unpadded state follows
    the unpadded trajectory bit for bit (an ungated sweep re-gauges it,
    which moved unpadded runs by 7e-16 to 4e-11). The test is on exactly
    zero singular values, which is a wider set than "was padded": a state
    that has such a direction for another reason is stripped too, as the
    flag-on branch already does.

    Why the one-site route needs this and the two-site one does not: a
    padded bond is exact for the STATE (the appended singular values are
    zero), but one-site TDVP splits every site with `qr_split`, and QR is
    not rank-revealing, so it completes the padded zero directions into
    live orthonormal basis vectors that the next local evolution then
    populates. The run is then one-site TDVP on the bond-dimension-K
    manifold instead of the Krylov expansion it asked for, and at K=maxm
    `gse._gse_bond_step` sees no room left to expand into (2026-09-24
    audit, finding 16). An SVD sweep with padding suspended drops exactly
    those zero singular values (`position()` is lossless at its default
    cutoff=0) and nothing else.

    Called once, at trajectory entry, never per step: tdz.py advances one
    step per `Chain.tdvp_step` call and carries the wavefunction between
    calls, and a per-call strip there would be harmless only until a GSE
    call had added zero-weight directions of its own, which a strip would
    then delete."""
    if psi.length() < 2:
        return psi
    if _bk.pad_bonds():
        return _strip_sweep(psi)
    # _Chain.copy() copies the tensor list, and no operation here mutates
    # an ITensor in place, so the trial sweep cannot touch psi
    trial = _strip_sweep(psi.copy())
    if any(a < b for a, b in zip(_bond_dims(trial), _bond_dims(psi))):
        return trial
    return psi


def _mps_arrays_lpr(psi):
    """Every site tensor of `psi` as a plain (chi_left, d, chi_right) NumPy
    array, with length-1 axes inserted at the two open ends.

    Index order on an MPS tensor is not guaranteed, so each is transposed
    explicitly against its own (left link, Site, right link) rather than
    assumed -- `transpose_to` raises rather than silently mis-ordering if the
    tensor is not what this expects."""
    n = psi.length()
    out = []
    for i in range(1, n + 1):
        T = psi.A(i)
        phys = next(ind for ind in T.inds if ind.hastags("Site"))
        left = commonIndex(psi.A(i - 1), T) if i > 1 else None
        right = commonIndex(T, psi.A(i + 1)) if i < n else None
        order = [ind for ind in (left, phys, right) if ind is not None]
        arr = T.transpose_to(order)
        if left is None:
            arr = arr.reshape((1,) + arr.shape)
        if right is None:
            arr = arr.reshape(arr.shape + (1,))
        out.append(np.ascontiguousarray(arr))
    return out


def _four_pt_site_sort_sign(site_list):
    """(-1)**(number of inversions) of `site_list` -- the fermionic sign
    picked up by reordering a product of operators at those sites into
    site-sorted order.

    `autompo.HTerm.resolve()` does not supply this, because by the time it
    runs the factors are already site-sorted: `HTerm.add()` inserts each
    factor in site order and applies the anticommutation sign incrementally
    as it goes. Callers that bypass `HTerm` -- like the local folds here,
    which resolve per-site matrices directly -- have to supply it
    themselves, and this is that sign.

    It is deliberately the *simple* form of `HTerm.add()`'s rule, valid
    because every factor in a four-point <Cdag C Cdag C> string is
    fermionic: then the correction is just the parity of the sorting
    permutation, counting pairs whose sites differ (same-site pairs keep
    their relative order and contribute nothing). `HTerm.add()` is the
    general version, which also has to check *which* of the operators it
    passes are fermionic. `test_four_pt_sign_agrees_with_hterm` pins the two
    against each other so this cannot drift.

    Verified against the AutoMPO+to_mpo+inner pipeline these folds replace
    on 67 tuples (7 hand-picked plus 60 random) -- without it, tuples such
    as Cdag_1 C_1 Cdag_3 C_2 come out with a flipped sign."""
    inv = 0
    for x in range(len(site_list)):
        for y in range(x + 1, len(site_list)):
            if site_list[x] > site_list[y]:
                inv += 1
    return -1 if inv % 2 else 1


def _four_pt_repeated_tuples(n):
    """Every (i,j,k,l) in [0,n)^4 whose four indices are NOT pairwise
    distinct, enumerated directly rather than by scanning all n^4 and
    discarding the distinct ones.

    Scanning is O(n^4) pure-Python iterations just to *find* an O(n^3) set;
    at n=40 that is 2.5M wasted loop steps. Enumerating instead by (choice
    of the m<=3 distinct sites) x (surjective assignment of the four
    positions onto them) touches exactly the tuples that are yielded:
    n + 14*C(n,2) + 36*C(n,3)."""
    for m in (1, 2, 3):
        for combo in itertools.combinations(range(n), m):
            for assign in itertools.product(range(m), repeat=4):
                if len(set(assign)) != m:
                    continue  # must actually use all m sites
                yield tuple(combo[a] for a in assign)


@lru_cache(maxsize=1)
def _four_pt_perm_table():
    """Sign and index-role data for all 4! ways a strictly increasing site
    quadruple (a,b,c,d) can be assigned to (i,j,k,l) of <Cdag_i C_j Cdag_k
    C_l> -- a direct port of the same table built in
    Chain::four_correlation_tensor_sweep (mpscpp3/chain_session.h; see its
    docstring for the full derivation, including the empirically-found
    extra sign for non-alternating Cdag/C type patterns). Returns a tuple
    of (mask, irank, jrank, krank, lrank, sign) rows."""
    table = []
    for p in itertools.permutations(range(4)):
        inv = [0, 0, 0, 0]
        for r in range(4):
            inv[p[r]] = r
        inversions = sum(1 for x in range(4) for y in range(x + 1, 4) if p[x] > p[y])
        mask = 0
        for r in range(4):
            if p[r] % 2 == 0:
                mask |= (1 << r)
        sign = 1 if inversions % 2 == 0 else -1
        if mask not in (5, 10):
            sign = -sign
        table.append((mask, inv[0], inv[1], inv[2], inv[3], sign))
    return tuple(table)



def _max_link_dim(psi):
    """Largest bond dimension of an MPS, i.e. ITensor's own
    maxLinkDim(psi). Used by Chain.gs_energy() to keep the bond-dimension
    ramp from truncating a warm starting wavefunction."""
    out = 0
    for i in range(1, psi.length()):
        link = _link_at(psi, i, i + 1)
        if link is not None and link.dim > out:
            out = link.dim
    return out


def _op_names(name):
    """A one-site operator of the sweeps (Chain.sweep_measure) as a tuple
    of names. A string is one name; a tuple or list of names is their
    product on one site in the written order, as AutoMPO multiplies
    ("N","N") or ("Cdagup","Cdn")."""
    if isinstance(name, str):
        return (name,)
    names = tuple(name)
    if not names or not all(isinstance(x, str) for x in names):
        raise TypeError("a one-site operator is a name or a tuple of "
                        "names, got %r" % (name,))
    return names


def _odd(names):
    """Whether a product of names is odd under fermion parity, by
    is_fermionic, the rule AutoMPO threads its Jordan-Wigner string by."""
    return sum(1 for x in names if is_fermionic(x)) % 2 == 1


class SweepCells:
    """The one-cell operators of a sweep (sweep_values).

    A cell is one site, or, when `cells` gives the number of sites of every
    cell from the left, a run of neighbouring sites whose tensors are merged
    into one: the two spinless sites of an orbital, where a spin operator
    c^dag_up c_dn is then a one-cell operator. An operator is a tuple of
    (name, offset) factors multiplied in the written order, the offset
    counted inside the cell; without `cells` it is given as in _op_names. A
    fermionic name carries its Jordan-Wigner string over the sites of the
    cell before it, so an operator odd in total follows the rule of an odd
    one-site operator, with the parity of the whole cell as the string."""

    def __init__(self, sites, cells=None):
        n = sites.length()
        sizes = (1,)*n if cells is None else tuple(int(c) for c in cells)
        if sum(sizes) != n or min(sizes) < 1:
            raise ValueError("sweep_measure: cells of %s sites do not cover "
                             "the %d sites of the chain" % (sizes, n))
        self.sites, self.sizes = sites, sizes
        self.merged = cells is not None
        self.first = [0]  # first site of every cell, 0-based
        for c in sizes:
            self.first.append(self.first[-1] + c)
        codes = tuple(sites.site_codes())
        self.kind = [codes[self.first[k]:self.first[k + 1]]
                     for k in range(len(sizes))]
        self._mats, self._adjoint = {}, {}

    def length(self):
        return len(self.sizes)

    def operator(self, op):
        if not self.merged:
            return tuple((x, 0) for x in _op_names(op))
        return tuple((str(x), int(o)) for x, o in op)

    def site_factors(self, op, k):
        """The factors of op on cell k as (name, 1-based site)."""
        return [(x, self.first[k] + o + 1) for x, o in op]

    @staticmethod
    def odd(op):
        return _odd([x for x, _ in op])

    def _factor(self, name, offset, k):
        if not 0 <= offset < self.sizes[k]:
            raise IndexError("sweep_measure: no site %d in a cell of %d sites"
                             % (offset, self.sizes[k]))
        M = np.ones((1, 1))
        for l in range(self.sizes[k]):
            site = self.first[k] + l + 1
            if l == offset:
                m = self.sites.site_type(site).matrix(name)
            elif l < offset and is_fermionic(name):
                m = self.sites.site_type(site).matrix("F")
            else:
                m = np.eye(self.sites.dim(site))
            M = np.kron(M, m.T)  # (out, in); sites/base.py stores (in, out)
        return M

    def matrix(self, op, k, string=False):
        """The (out, in) matrix of op on cell k, times the parity of the
        cell on its right (which acts first) when `string` is set. Real
        when no element has an imaginary part."""
        key = (op, self.kind[k], string)
        M = self._mats.get(key)
        if M is None:
            M = self._factor(*op[0], k)
            for x, o in op[1:]:
                M = M @ self._factor(x, o, k)
            if string:
                M = M @ np.asarray(self.parity(k))
            if not np.any(np.imag(M)):
                M = np.real(M)
            M = self._mats[key] = _bk.xp().asarray(np.ascontiguousarray(M))
        return M

    def parity(self, k):
        """F on every site of cell k, the string of an odd pair."""
        return self.matrix(tuple(("F", o) for o in range(self.sizes[k])), k)

    def adjoint(self, a, b, k):
        """Whether b = a^dagger on cell k. When it holds on cells i and j,
        <a_i b_j> = conj(<a_j b_i>) exactly. False when cell k does not
        define one of the two, as in a pair of a spin and a boson, or of a
        spin site and an orbital of two sites."""
        key = (a, b, self.kind[k])
        if key not in self._adjoint:
            try:
                ma = np.asarray(self.matrix(a, k))
                mb = np.asarray(self.matrix(b, k))
            except (ValueError, IndexError):
                self._adjoint[key] = False
                return False
            scale = max(1.0, float(np.max(np.abs(ma))))
            self._adjoint[key] = bool(np.allclose(mb, ma.conj().T, rtol=0.0,
                                                  atol=1e-14*scale))
        return self._adjoint[key]


def sweep_requests(ops, ones, twos):
    """The `ones` and `twos` of a sweep_measure call with their operators in
    the form of `ops` (a SweepCells), checked: every cell is in the chain,
    and no odd one-cell operator and no pair of one odd and one even
    operator, whose string runs to the end of the chain."""
    n = ops.length()
    ones = [(ops.operator(a), [int(s) for s in where]) for a, where in ones]
    twos = [(ops.operator(a), ops.operator(b),
             [(int(i), int(j)) for i, j in pairs]) for a, b, pairs in twos]

    def text(op):
        return "*".join(x for x, _ in op)

    def in_chain(s):
        if not 0 <= s < n:
            raise IndexError("sweep_measure: site %d outside the chain's "
                             "sites 0..%d" % (s, n - 1))
    for a, where in ones:
        if ops.odd(a):
            raise ValueError(
                "sweep_measure: %s is odd under fermion parity, so its "
                "Jordan-Wigner string runs to the end of the chain; "
                "take it from the per-term vev" % (text(a),))
        for s in where:
            in_chain(s)
    for a, b, pairs in twos:
        if ops.odd(a) != ops.odd(b):
            raise ValueError(
                "sweep_measure: the pair %s, %s mixes a fermion-odd and "
                "an even operator, whose string runs to the end of the "
                "chain; take it from the per-term vev" % (text(a), text(b)))
        for i, j in pairs:
            in_chain(i)
            in_chain(j)
    return ones, twos


def _sweep_fold(L, A, O=None):
    """The left environment L (ket link, bra link) moved over one site, with
    the (out, in) operator O on it when given."""
    T = contract_arrays(L, A, [0], [0])  # (bra link, s, r)
    if O is None:
        return contract_arrays(T, A.conj(), [0, 1], [0, 1])
    T = contract_arrays(T, O, [1], [1])  # (bra link, r, s out)
    return contract_arrays(T, A.conj(), [0, 2], [0, 1])


def sweep_values(ops, arrays, ones, twos):
    """The values of the `ones` and `twos` of sweep_requests from one walk
    over the site arrays of a state: (list of arrays for ones, list of
    arrays for twos, <wf|wf>). `arrays` is a function that returns the
    arrays (left link, site, right link), in any gauge; it is called after
    every operator matrix is built, so that a name without one raises first.

    What does not depend on the left end of a pair is built once: a pass
    from the right makes, for every cell b and every operator that ends
    there, the block of cell b with that operator, closed on the rest of the
    chain, chi^2 numbers. The walk from a left end then costs one fold of
    O(chi^3 d) per cell, and each value a sum over the block. A state with
    no imaginary part at all runs in float64. The arrays are those of
    backend.py's namespace, so this runs on a device as well."""
    xp = _bk.xp()
    # The plan. A slot is (output array, index, how): how is 0 for the
    # value, 1 for minus it, 2 for its conjugate.
    out1 = [np.zeros(len(where), dtype=complex) for _, where in ones]
    out2 = [np.zeros(len(pairs), dtype=complex) for _, _, pairs in twos]
    local = {}  # cell -> {operator: [slot]}, one-cell values and pairs i = j
    walks = {}  # left cell -> {left operator: {right cell: {right: [slot]}}}
    for (a, where), arr in zip(ones, out1):
        for k, s in enumerate(where):
            local.setdefault(s, {}).setdefault(a, []).append((arr, k, 0))
    for (na, nb, pairs), arr in zip(twos, out2):
        # how of a lower entry with its own walk: minus when both are odd
        low = 1 if ops.odd(na) else 0
        for k, (i, j) in enumerate(pairs):
            if i == j:
                local.setdefault(i, {}).setdefault(na + nb, []).append(
                    (arr, k, 0))
                continue
            if i < j:
                a, left, b, right, how = i, na, j, nb, 0
            elif ops.adjoint(na, nb, i) and ops.adjoint(na, nb, j):
                a, left, b, right, how = j, na, i, nb, 2
            else:
                a, left, b, right, how = j, nb, i, na, low
            walks.setdefault(a, {}).setdefault(left, {}).setdefault(
                b, {}).setdefault(right, []).append((arr, k, how))
    ends = {k: dict.fromkeys(items) for k, items in local.items()}
    for a, lefts in walks.items():
        for left, targets in lefts.items():
            ops.matrix(left, a, ops.odd(left))
            for b, rights in targets.items():
                ends.setdefault(b, {}).update(dict.fromkeys(rights))
    for b, items in ends.items():
        for x in items:
            ops.matrix(x, b)

    A = [xp.asarray(a) for a in arrays()]
    if not any(xp.iscomplexobj(a) and bool(xp.any(a.imag != 0)) for a in A):
        A = [a.real for a in A]
    if not _bk.is_device():
        A = [np.ascontiguousarray(a) for a in A]
    if ops.merged:
        cells = []
        for k in range(ops.length()):
            T = A[ops.first[k]]
            for B in A[ops.first[k] + 1:ops.first[k + 1]]:
                T = contract_arrays(T, B, [2], [0])  # (l, s, s', r)
                T = T.reshape(T.shape[0], -1, T.shape[3])
            cells.append(T)
        A = cells

    blocks = {}  # (cell, operator) -> (ket link, bra link) array
    R = xp.ones((1, 1), dtype=A[-1].dtype)
    for k in range(len(A) - 1, -1, -1):
        bra = A[k].conj()
        X = contract_arrays(A[k], R, [2], [0])  # (ket link, s, bra r)
        for x in ends.get(k, ()):
            T = contract_arrays(X, ops.matrix(x, k), [1], [1])
            blocks[k, x] = contract_arrays(T, bra, [2, 1], [1, 2])
        R = contract_arrays(X, bra, [1, 2], [1, 2])
    norm = complex(R[0, 0])

    def put(L, block, slots):
        val = complex(L.reshape(-1) @ block.reshape(-1))
        for arr, k, how in slots:
            arr[k] = val if how == 0 else (-val if how == 1 else np.conj(val))

    last = max(set(local) | set(walks), default=-1)
    L = xp.ones((1, 1), dtype=A[0].dtype)
    for a in range(last + 1):
        for x, slots in local.get(a, {}).items():
            put(L, blocks[a, x], slots)
        for left, targets in walks.get(a, {}).items():
            string = ops.odd(left)
            run = _sweep_fold(L, A[a], ops.matrix(left, a, string))
            pos = a  # run holds the cells up to pos
            for b in sorted(targets):
                while pos < b - 1:
                    pos += 1
                    run = _sweep_fold(run, A[pos],
                                      ops.parity(pos) if string else None)
                for right, slots in targets[b].items():
                    put(run, blocks[b, right], slots)
        if a < last:
            L = _sweep_fold(L, A[a])
    return out1, out2, norm


def kpm_doubling_gap(doubled, direct):
    """The truncation check of the accelerated KPM recursion: the largest
    |<vi|a_k> - mu_k| over the orders k that both carry, relative to
    mu_0. mu_k of the doubling formula (2<a_j|a_j> - mu_0 and
    2<a_j|a_j+1> - mu_1) and the direct overlap <vi|a_k> are the same
    number for exact Chebyshev vectors, whatever H and vi, and differ by
    the error the truncation of the vectors to kpmmaxm puts in the
    moments."""
    k = min(len(doubled), len(direct))
    if k < 3:
        return 0.0
    d = np.abs(np.asarray(direct[2:k]) - np.asarray(doubled[2:k]))
    return float(np.max(d) / max(abs(doubled[0]), 1e-300))


def _stops_on_moving_terms(solve):
    """The local solves of this method of Chain stop relative to the terms of
    H that move something (Chain._stop_scale), in the bond bases of a penalty
    in H (dmrg._LargeTermBases). In a sector too: the dense sweeps of a sector
    left electrons under a penalty of 1e6 up to 0.1 too high."""
    @wraps(solve)
    def run(self, *args, **kwargs):
        with stop_scale_cap(self._stop_scale() if self.have_H else None,
                            self.have_H
                            and _bk.pad_bonds() is None
                            and self._has_large_terms()):
            return solve(self, *args, **kwargs)
    return run


class PairGap:
    """The truncation check of the recursion of two different vectors, which
    has no doubling formula for its own moments <vj|a_k>. The vectors
    a_k = T_k|vi> are those of the autocorrelator of vi, so
    <vi|a_2k> = 2<a_k|a_k> - <vi|vi> holds for exact ones, and the largest
    difference relative to <vi|vi> is the error that their truncation puts
    in the moments. add(a, overlap, norm2) takes a_1, a_2, ... in turn and
    computes only the numbers the identity needs, about one overlap per
    step."""
    def __init__(self, mu0, n):
        self.k, self.last = 0, n + 1
        self.norms, self.direct = [mu0], [mu0]

    def add(self, a, overlap, norm2):
        self.k += 1
        if 2 * self.k <= self.last:
            self.norms.append(norm2(a))
        if self.k % 2 == 0:
            self.direct.append(overlap(a))

    def gap(self):
        x, y = np.asarray(self.norms), np.asarray(self.direct)
        k = min(len(x), len(y))
        if k < 2 or not abs(x[0]) > 0.0:
            return 0.0
        return float(np.max(np.abs(2.0 * x[1:k] - x[0] - y[1:k])) / abs(x[0]))


class Chain:
    def __init__(self, site_types):
        self.site_types = list(site_types)
        self.sites = SiteX(site_types)
        # The chain's own dense site set, kept for the whole lifetime of the
        # session: conserved-sector mode swaps self.sites for a graded one
        # (see set_conserved_sector) and promote_to_dense() rebases states
        # back onto *this* set rather than a freshly minted one, so two
        # states promoted from different sectors stay comparable. Mirrors
        # chain_session.h's dense_sites_.
        self.dense_sites = self.sites
        # Requested sector as a sorted list of (name,target) pairs, empty
        # when sector mode is off. See sector.py for what it does.
        self.sector = []
        self.sector_penalty = None  # None = derive from the Hamiltonian
        self._penalty = None  # cached penalty MPO, at the chosen strength
        self._penalty_strength = None  # the strength _penalty was built at
        self._probe = None  # cached penalty MPO at strength 1, for checks
        self._grading_cache = None  # charge labels of the sector, grading.py
        self._grading_for_cache = {}  # ...and of other sectors, for KPM
        self.kpm_sector_loss = None  # largest weight a KPM projection removed
        self._solve_H_cache = None
        self._h_terms = []
        self._sector_draws = 0
        # the seed of every sector start is this base plus the count of
        # draws: the base is drawn from numpy's global stream at the first
        # sector start (_sector_seed), so new chains start differently,
        # np.random.seed reproduces a run, and a chain with no sector
        # leaves the global stream where it was
        self._sector_seed_base = None
        self.H = None
        self.have_H = False
        self.wf0 = None
        self._wf0_energy = None
        self._bandwidth_min = None
        self._bandwidth_max = None
        # Ground state handed across the one Hamiltonian re-send that
        # promote_to_dense() forces, see there and set_hamiltonian().
        self._promoted_gs = None

        self.maxm = 64
        self.nsweeps = 15
        self.cutoff = 1e-12
        self.noise = 1e-1
        self.mpomaxm = 5000
        self.verbose = False

        # Ground-state solver, see set_dmrg_method(): "TWO_SITE" is dmrg.py's
        # two-site DMRG, "CBE" one-site DMRG with controlled bond expansion
        # (cbe.py). cbe_delta is the expansion fraction of the CBE paper,
        # used by "CBE" and by the CBE-TDVP methods below.
        self.dmrg_method = "TWO_SITE"
        self.cbe_delta = 0.1

        # Ground-state bond-dimension ramp, see set_bond_ramp()/
        # _make_sweeps_ramped(). Defaults mirror both the C++ backends'
        # and Many_Body_Chain's own (manybodychain.py), which is what
        # actually drives them in practice.
        self.bond_ramp = True
        self.bond_ramp_start = 10
        self.bond_ramp_fraction = 0.5
        self.bond_ramp_noise_decay = 0.1

        # KPM energy truncation (Holzner et al. PRB 83, 195115 (2011),
        # Sec. III-B), see kpm_energy_truncation.py -- off by default, so
        # kpm_scale/kpm_dynamical_correlator()'s existing behavior is
        # unaffected unless a caller opts in via set_kpm_energy_truncation.
        self.kpm_energy_truncate = False
        self.kpm_truncate_dK = 10
        self.kpm_truncate_nsweeps = 1
        self.kpm_truncate_threshold = 1.0

        # How the sums with MPO-MPS products of KPM, NH-KPM and BiCGSTAB
        # are truncated, see set_compress_method.
        self.compress_method = "auto"
        self._sketch_rng = None  # set by _kpm_moments for its recursion
        # The generator of the sketched operations of one public call,
        # None outside one, see begin_sketch_stream
        self._stream = None
        self._stream_depth = 0

    def num_sites(self):
        return self.sites.length()

    def site_dim(self, site):
        return self.sites.dim(site)

    def random_mps(self, real=False):
        return self._default_mps(real=real)

    def product_mps(self, vecs):
        """The product state with local vector vecs[j-1] on site j (bond
        dimension 1), the same as v3's Chain::product_mps."""
        self._reject_sector("product_mps")
        n = self.sites.length()
        if len(vecs) != n:
            raise ValueError("Chain.product_mps: one local vector per site is needed")
        for j in range(1, n + 1):
            if len(vecs[j - 1]) != self.sites.dim(j):
                raise ValueError("Chain.product_mps: local vector of the wrong dimension")
        from .metts import product_state
        return product_state(self.sites, vecs)

    def set_sweep_params(self, maxm, nsweeps, cutoff, noise):
        self.maxm = maxm
        self.nsweeps = nsweeps
        self.cutoff = cutoff
        self.noise = noise

    def set_mpomaxm(self, mpomaxm):
        self.mpomaxm = mpomaxm

    def set_dmrg_method(self, method, cbe_delta=0.1):
        """The ground-state solver of gs_energy(): "TWO_SITE" (dmrg.py,
        the default) or "CBE" (cbe.py's dmrg_cbe, one-site DMRG with
        controlled bond expansion). cbe_delta, the expansion fraction, is
        also what the CBE-TDVP methods read. Only gs_energy() reads the
        method; the excited-state, generalized and band-edge solves stay
        two-site (the Python layer refuses the first two under "CBE")."""
        if method not in ("TWO_SITE", "CBE"):
            raise ValueError("set_dmrg_method: unknown method %r, expected "
                             "'TWO_SITE' or 'CBE'" % (method,))
        if not cbe_delta >= 0:
            raise ValueError("set_dmrg_method: cbe_delta must be >= 0, got %r"
                             % (cbe_delta,))
        self.dmrg_method = method
        self.cbe_delta = float(cbe_delta)

    def set_bond_ramp(self, enabled, start, fraction, noise_decay):
        """Ground-state bond-dimension ramp -- the counterpart of
        mpscppN/chain_session.h's Chain::set_bond_ramp(). See
        _make_sweeps_ramped() for what the schedule looks like;
        enabled=False restores the original flat-maxm schedule exactly."""
        self.bond_ramp = enabled
        self.bond_ramp_start = start
        self.bond_ramp_fraction = fraction
        self.bond_ramp_noise_decay = noise_decay

    def set_verbose(self, verbose):
        self.verbose = verbose

    def set_compress_method(self, method):
        """How the recursions that add MPO-MPS products truncate them:
        "deterministic", by density matrices (KPM, NH-KPM) or by the exact
        product and an SVD sweep (BiCGSTAB); "sketch", by the random sketch
        of sketch.py in one truncation per sum; "auto" (the default), the
        sketch in those three. The method also holds for one MPO applied to
        a state, a product of two MPOs and a sum of several states, where
        "auto" takes the sketch from the size at which it is faster
        (mpsalgebra.SKETCH_APPLY_BOND and the next two) and "sketch"
        always. With the KPM energy truncation it is always deterministic,
        and in a conserved sector too, but for the KPM recursion, whose
        vectors are projected into the sector at every step."""
        from .mpsalgebra import COMPRESS_METHODS
        if method not in COMPRESS_METHODS:
            raise ValueError("set_compress_method: unknown method %r (have: %s)"
                             % (method, ", ".join(COMPRESS_METHODS)))
        self.compress_method = method

    def begin_sketch_stream(self):
        """Open a stream of random draws for the sketched operations that
        follow, until the matching end_sketch_stream(): the apply of an MPO
        (_apply_mpo, _apply_mpo_with), the sum of several states
        (sum_mps_weighted) and the product of two MPOs (_mult_mpo) all draw
        from one generator, seeded with 0 here, so that a public call that
        runs a recursion of them (the Taylor anneal of Thermal_Spin_Chain,
        a root-N resolvent, an MPO time evolution) draws differently at
        every step and still repeats bit for bit. Outside a stream each
        draws from its own generator of seed 0, so that one call repeats.
        A stream opened inside another keeps the outer one. The certificates
        (residual_norm, the CLIK residuals) and the recursions that carry
        their own generator (KPM, NH-KPM, the sketched BiCGSTAB) do not read
        it. Mirrors Chain::begin_sketch_stream of mpscpp3/chain_session.h.

        Reusing one draw at every step correlates the error of the sketch
        from step to step where maxm cuts: the Taylor anneal of 10 spins
        (J1-J2-J3 Heisenberg, maxm=24, T=0.05) ended 1.6 times further
        from ED than the density matrices, against 1.05 times with one
        generator carried over the steps (2026-12-18b hole hunt)."""
        if self._stream_depth == 0:
            self._stream = np.random.default_rng(0)
        self._stream_depth += 1

    def end_sketch_stream(self):
        """Close the stream of begin_sketch_stream; the outermost end goes
        back to the generator of seed 0 per operation. An end with no open
        stream does nothing."""
        if self._stream_depth > 0:
            self._stream_depth -= 1
        if self._stream_depth == 0:
            self._stream = None

    @contextmanager
    def _sketch_stream(self):
        """begin_sketch_stream and end_sketch_stream around a block, also
        when it raises"""
        self.begin_sketch_stream()
        try:
            yield
        finally:
            self.end_sketch_stream()

    def _takes_sketch(self, projected=True, filtered=False):
        """Whether the sums take the sketch. In a sector only those whose
        result is projected on it afterwards (projected=True), since a
        sketch mixes the charges of the directions it drops. Under
        kpm_energy_truncate only the steps of the recursion do
        (filtered=True, _kpm_moments): t_0 and t_1 keep the density
        matrices, with which kpmwindow.py compares them at 1e-4."""
        return (self.compress_method != "deterministic"
                and (not self.sector or (projected and KPM_SECTOR_PROJECT))
                and (filtered or not self.kpm_energy_truncate))

    def _sketch_from(self, size, start, projected=True):
        """Whether an operation of this size takes the sketch: from `start`,
        where it is the faster one, under "auto", and always under
        "sketch" """
        return (self._takes_sketch(projected)
                and (self.compress_method == "sketch" or size >= start))

    def _sketched_sum(self, terms, cutoff, maxdim, rng=None, sector=None):
        """The sum of the terms (c, K, x) by the sketch, or None where the
        deterministic route has to form it. In a conserved sector the
        result is projected on the sector of the first state (read off its
        labels, the chain's own without them), or on `sector`, and a result
        that is not there, a charged operator or a state of another sector,
        gives None."""
        from . import mpsalgebra as _ma
        if not _ma.sketchable(terms):
            return None
        if self.sector and sector is None:
            # the projection would drop a part of a sum over two sectors, or
            # of a state that holds two
            sector = self._sector_of(terms[0][2])
            if sector is None or any(self._sector_of(x) != sector
                                     for _, _, x in terms[1:]):
                return None
        out = _ma.sketched_sum(terms, cutoff=cutoff, maxdim=maxdim,
                               rng=self._stream if rng is None else rng)
        return self._in_sector(out, terms[0][2], sector)

    def _sector_of(self, x):
        """The sector of the state x, off its labels, or by its weight in the
        sector of the chain; None for a state that holds more"""
        grading = self._grading()
        sector = grading.sector_of(x)
        if sector is None:
            grading.project(x.copy())
            if grading.last_loss < max(SECTOR_LOSS, 10*self.cutoff):
                sector = [(k, int(v)) for k, v in self.sector]
        return sector

    def _in_sector(self, out, x, sector=None):
        """out projected on `sector`, by default that of the state x; None
        when more than SKETCH_LOSS_MAX of its weight is outside. out itself
        outside a sector."""
        if not self.sector:
            return out
        if sector is None:
            sector = self._grading().sector_of(x) or self.sector
        grading = self._grading_for(sector)
        grading.project(out)
        return out if grading.last_loss <= SKETCH_LOSS_MAX else None

    def set_kpm_energy_truncation(self, enabled, dK, n_sweeps, threshold):
        """Python-only KPM control knob (no C++ v2/v3 counterpart -- see
        kpmdmrg.py, which only calls this when itensor_version=="python").
        See kpm_energy_truncation.energy_truncate() for what dK/n_sweeps/
        threshold mean; enabled=False (the default) reproduces this
        class's original kpm_dynamical_correlator()/general_kpm()
        behavior exactly."""
        self.kpm_energy_truncate = enabled
        self.kpm_truncate_dK = dK
        self.kpm_truncate_nsweeps = n_sweeps
        self.kpm_truncate_threshold = threshold

    # -- conserved sector: opt-in quantum-number conservation ----------
    #
    # Everything below is inert while sector mode is off (self.sector
    # empty): the checks return immediately and _ampo()/_default_mps()
    # take exactly the paths they always did. See sector.py's module
    # docstring for how this differs from mpscpp3's QN-block-sparse
    # implementation of the same user-facing feature.

    def set_conserved_sector(self, qns, spins=None):
        """Confine every calculation on this chain to one quantum-number
        sector. `qns` is a list of (name,target) pairs -- [("Nf",6)],
        [("Sz",0)], [("Nf",8),("Sz",0)] -- with Sz in ITensor's integer
        2*Sz units; an empty list turns sector mode back off. `spins` gives
        spinless fermion modes a spin, +1 or -1 per site (SiteX), so that a
        chain of them can hold an Sz sector.

        Rebuilds the site set with a charge grading (SiteX(...,conserved)),
        which makes every state and operator built afterwards belong to it,
        so everything already built on the old site set is dropped and the
        next gs_energy() re-sends and re-solves. Mirrors chain_session.h's
        Chain::set_conserved_sector, including its rollback: a request that
        turns out to be impossible leaves the chain exactly as it was
        rather than half-switched into a sector whose every later call
        would fail.
        """
        qns = sorted((str(k), int(v)) for k, v in qns)
        if not qns:  # sector mode off: back to this chain's dense sites
            self.sites = self.dense_sites
            self.sector = []
            self._forget_everything_built_on_sites()
            return
        names = [k for k, _ in qns]
        if len(set(names)) != len(names):
            raise ValueError("set_conserved_sector: repeated quantum number "
                             "in %s" % (names,))
        old_sites, old_sector = self.sites, self.sector
        try:
            self.sites = SiteX(self.site_types, conserved=names,
                               spins=spins)
            self.sector = qns
            sectortk.sector_state_plan(self.sites, self.sector)  # reachable?
        except Exception:
            self.sites, self.sector = old_sites, old_sector
            raise
        self._forget_everything_built_on_sites()

    def conserved_sector(self):
        """The currently requested sector, empty when sector mode is off."""
        return list(self.sector)

    def set_sector_penalty(self, lam):
        """Strength of the charge penalty added to the *variational* solves
        in sector mode (see sector.py). None restores the default, which is
        derived from the Hamiltonian's own coefficient scale. The penalty
        is identically zero on the target sector, so this knob changes no
        converged number -- only how strongly an excursion out of the
        sector is suppressed on the way there."""
        self.sector_penalty = None if lam is None else float(lam)
        self._penalty = None
        self._solve_H_cache = None

    def promote_to_dense(self):
        """Leave sector mode while *keeping* the state computed inside it.

        The counterpart of set_conserved_sector([]), which switches the
        sector off but throws the ground state away with everything else
        built on the graded site set. Here the state is kept, rebased
        exactly onto this chain's own dense site indices, so the operations
        a sector forbids (applying a bare C, an Sx correlator, a
        charge-changing dynamical correlator) become available on a state
        that was nevertheless obtained inside one. Mirrors
        chain_session.h's Chain::promote_to_dense(); the conversion is
        exact and involves no re-solve.
        """
        if not self.sector:
            return  # already dense: nothing to promote
        promoted = None if self.wf0 is None else self.promote_mps(self.wf0)
        energy = self._wf0_energy
        terms = list(self._h_terms)
        self.sites = self.dense_sites
        self.sector = []
        self._forget_everything_built_on_sites()
        if promoted is not None:
            self.wf0 = promoted
            self._wf0_energy = energy
            # ...and hand both across the Hamiltonian re-send that is about
            # to happen. The MPO just dropped was built on the QN indices,
            # so manybodychain.promote_to_dense() drops groundstate.py's
            # send-cache and the next gs_energy() re-sends the *same* terms
            # to rebuild it on the dense ones -- through set_hamiltonian(),
            # whose job is to invalidate exactly what was kept here. That
            # re-send is a rebuild, not a change of Hamiltonian, and the
            # state converged inside the sector is still this operator's
            # answer; without the carry the session re-solves it
            # *unconstrained* (pyitensor confines a sector by a penalty on
            # the variational solve, not structurally, so nothing holds the
            # solve inside it once the penalty is gone) and silently
            # returns the global ground state instead of the sector's --
            # the exact opposite of what promote_to_dense's public
            # docstring guarantees. 2026-09 audit, finding 10.
            self._promoted_gs = (terms, promoted, energy)

    def drop_promoted_gs(self):
        """Forget the ground state kept by promote_to_dense()."""
        self._promoted_gs = None

    def promote_mps(self, wf):
        """One wavefunction converted from the sector's graded site indices
        to this chain's dense ones, exactly -- the per-wavefunction
        counterpart of promote_to_dense(). A no-op on a state that is
        already dense."""
        if wf is None:
            return None
        site = sectortk.chain_site_index(wf)
        if site is None or not site.hasqns():
            return wf
        return sectortk.promote_chain(wf, self.dense_sites)

    def rebase_sector_mps(self, wf, maxdim):
        """A state of this chain's conserved sector solved on another
        session (a copy of the chain, whose graded site set is its own),
        put on this session's sector sites and cut to at most maxdim
        states per bond (maxdim <= 0 cuts nothing), with its norm. The
        two site sets come from the same site types and quantum numbers,
        so the relabeling of promote_chain is exact; the state is then
        graded and cut by Grading.cut, which keeps the largest Schmidt
        values of every bond, merged over the charge blocks. Raises
        ValueError for a state whose sites carry no charges or other
        ones, and for a state with more than grading.LOSS_TOL of its
        weight outside the sector. The counterpart of chain_session.h's
        Chain::rebase_sector_mps; the warm start of the half head of
        nrgclustermps (_half_state). It runs on the array namespace of
        backend.py, and on JAX it gives the NumPy state to rounding
        (test_nrgclustermps_warm_half.py, full suite)."""
        if not self.sector:
            raise ValueError("Chain.rebase_sector_mps: no conserved sector is "
                             "set on this chain")
        n = self.sites.length()
        if wf.length() != n:
            raise ValueError("Chain.rebase_sector_mps: a state of %d sites on "
                             "a chain of %d" % (wf.length(), n))
        for i in range(1, n + 1):
            s = next((ind for ind in wf.A(i).inds
                      if ind.hastags("Site") and ind.plev == 0), None)
            t = self.sites.si(i)
            if (s is None or not s.hasqns() or s.dim != t.dim
                    or s.qnnames != t.qnnames or list(s.qn) != list(t.qn)):
                raise ValueError(
                    "Chain.rebase_sector_mps: the site %d of the state does "
                    "not carry the quantum numbers of the sector sites of "
                    "this chain (a dense state, or a state of other site "
                    "types or quantum numbers)" % i)
        out = sectortk.promote_chain(wf, self.sites)
        grading = Grading(self.sites, self.sector)
        maxdim = int(maxdim)
        if maxdim > 0:
            ok = grading.cut(out, maxdim)
        else:
            ok = grading.grade(out)
        if not ok:
            raise ValueError("Chain.rebase_sector_mps: %.3g of the weight of "
                             "the state is outside the sector %s"
                             % (grading.last_loss, self.sector))
        return out

    def _reject_sector(self, where):
        """Refuse a calculation that a sector cannot mean anything for.
        The METTS chain of the session is the case: its collapse on single
        sites samples states of every sector. The canonical average takes
        the collapse of vevtk/mettssector.py, which calls metts_evolve for
        each sample. mpscpp3 refuses the same call (its by-hand dense tensor
        assembly aborts under QN indices)."""
        if self.sector:
            raise ValueError(
                "conserved-sector mode (%s): %s is not available inside a "
                "sector -- it samples states from every sector at once. "
                "Clear the sector with set_conserved_sector(), or promote "
                "with promote_to_dense() first."
                % (", ".join("%s=%d" % kv for kv in self.sector), where))

    def _forget_everything_built_on_sites(self):
        """Drop every piece of session state built against the old site set
        -- which, after a site-set swap, is all of it."""
        self.H = None
        self.have_H = False
        self.wf0 = None
        self._wf0_energy = None
        self._bandwidth_min = None
        self._bandwidth_max = None
        self._penalty = None
        self._probe = None
        self._grading_cache = None
        self._grading_for_cache = {}
        self._solve_H_cache = None
        self._promoted_gs = None

    def _grading(self):
        """The charge labels of the current sector (grading.Grading), None
        outside a sector."""
        if not self.sector:
            return None
        if self._grading_cache is None:
            self._grading_cache = Grading(self.sites, self.sector)
        return self._grading_cache

    def _grading_for(self, sector):
        """The Grading of a sector of the quantities the chain conserves,
        the chain's own sector or another one (sector q+dq, where a
        charged operator maps the ground state). sector is a list of
        (name, target) pairs with the names of the chain's sector, since
        the site set is graded by those names only."""
        sector = sorted((str(k), int(v)) for k, v in sector)
        if not self.sector:
            raise ValueError("a sector %s needs a chain in a conserved sector "
                             "(set_conserved_sector)"
                             % sectortk._sector_string(sector))
        if [k for k, _ in sector] != [k for k, _ in self.sector]:
            raise ValueError(
                "the sector %s does not fix the quantities of the chain's "
                "sector (%s)" % (sectortk._sector_string(sector),
                                 sectortk._sector_string(self.sector)))
        if sector == self.sector:
            return self._grading()
        cache = getattr(self, "_grading_for_cache", None)
        if cache is None:
            cache = self._grading_for_cache = {}
        key = tuple(sector)
        if key not in cache:
            cache[key] = Grading(self.sites, sector)
        return cache[key]

    def _grade(self, wf, where):
        """Bring a solved sector state to graded form (Grading.grade), in
        place: its bond bases become charge eigenstates, as the hand-over
        of nrgmps.py needs, and the weight it has outside the sector is
        projected away. The sweeps hold the state in its sector by the
        penalty, but their dense SVD rotates every group of equal singular
        values across charge blocks and the truncation cuts through the
        group, so the bond bases of the solved state are not closed under
        the charges (grading.py's docstring has the measurement). A state
        that passed _check_in_sector and still has more than
        grading.LOSS_TOL of its weight outside the sector is returned as it
        is, with a warning."""
        import warnings
        g = self._grading()
        if not g.grade(wf):
            warnings.warn(
                "%s: the bond bases of the state could not be graded by the "
                "charges of the sector (%s), since %.1e of its weight is "
                "outside the sector; the state is returned as it is. Raise "
                "nsweeps." % (where, ", ".join("%s=%d" % kv
                                                 for kv in self.sector),
                              g.last_loss), RuntimeWarning, stacklevel=3)

    def _ampo(self, terms):
        """AutoMPO for a term list, sector-checked first. Every operator
        this session builds -- the Hamiltonian, but also anything passed to
        vev()/correlators/time evolution -- goes through here, so a term
        that does not conserve the sector is named in a ValueError instead
        of quietly producing an answer from the wrong Hilbert space."""
        if self.sector:
            terms = sectortk.sector_terms(self.sites, self.sector, terms)
        return AutoMPO.from_terms(self.sites, terms)

    def _mpo(self, terms, cutoff=_BUILD_CUTOFF, maxdim=None):
        return to_mpo(self._ampo(terms), cutoff=cutoff,
                      maxdim=self.mpomaxm if maxdim is None else maxdim)

    def _penalty_mpo(self, lam=None):
        """lambda*sum_k (Q_k-q_k)^2 for the current sector, with 1 minus
        the projector for a charge modulo n, cached. The
        default strength, with no set_sector_penalty(), is terms_scale of
        the Hamiltonian the session holds; set_hamiltonian() drops the
        cached MPO when that scale changes, so the strength is the one of
        the Hamiltonian being solved and not of the first one sent."""
        if lam is not None:
            return sectortk.charge_penalty_mpo(self.sites, self.sector, lam)
        if self._penalty is None:
            strength = self.sector_penalty
            if strength is None:
                strength = sectortk.terms_scale(self._h_terms, self.sites)
            self._penalty = sectortk.charge_penalty_mpo(self.sites,
                                                         self.sector, strength)
            self._penalty_strength = strength
        return self._penalty

    def _penalized(self, mpo):
        """`mpo` plus the sector's charge penalty; `mpo` unchanged outside
        sector mode. Only the variational solves (ground state, excited
        states, band edges) use this -- see sector.py on why they need it
        and why nothing else does."""
        if not self.sector:
            return mpo
        penalty = self._penalty_mpo()
        # The direct sum, placed block by block with no SVD sweep. A
        # compressed sum lost H next to the penalty, whose weight grows as
        # lambda*N^2: on the 80-site Heisenberg chain at Sz=0 the Neel
        # energy of the sum was +151.6 for -39.5 at any cutoff (2e-3 off
        # even at 1e-14 after an exact sweep), and the solve returned
        # +36.4 for -70.5 (docs/audit_2026_11_15_hole_hunt.md, finding 1).
        # The cost is a link dimension of H plus 3 instead of H plus 1.
        return sum_many([mpo, penalty], cutoff=0.0, maxdim=None)

    def _solve_H(self):
        if not self.sector:
            return self.H
        if self._solve_H_cache is None:
            self._solve_H_cache = self._penalized(self.H)
        return self._solve_H_cache

    def _sector_deviation(self, wf):
        """<(Q-q)^2> for a normalized state, and the weight outside the
        sector for a charge modulo n: 0 in the sector, positive outside
        it."""
        if self._probe is None:
            self._probe = self._penalty_mpo(lam=1.0)
        psi = wf.copy()
        psi.normalize()
        return abs(inner(psi, self._probe, psi))

    def _check_in_sector(self, wf, where, tol=1e-6, hint=None):
        if not self.sector:
            return
        dev = self._sector_deviation(wf)
        if dev > tol:
            if hint is None:
                hint = ("When H conserves the charge, raise the charge "
                        "penalty with set_sector_penalty(), or the sweep "
                        "count/bond dimension. When H itself drives the "
                        "charge to another value (a penalty on the charge), "
                        "no sector penalty helps: solve in that sector "
                        "instead.")
            raise RuntimeError(
                "%s: the converged state is not in the requested sector "
                "(<(Q-q)^2> = %.3g). %s" % (where, dev, hint))

    def _settle_in_sector(self, wf, where, record=None):
        """Bring a solved state of a sector into the sector exactly, in
        place: the grading of its bond bases (Grading.grade) projects away
        the weight it has outside the sector. The Hermitian sweep holds the
        state in its sector only by the charge penalty, and every split
        that truncates puts weight outside it again: the dense SVD mixes
        charges inside a group of equal singular values and the truncation
        cuts through the group. Measured on the seed solve of an NRG head
        (maxm 16, nrgmps.head_state), one truncating split took the
        out-of-sector part from 1.8e-7 to 1.0e-3 in <(Q-q)^2>, and the
        sweep left about 1e-6, in 3 of 200 draws above 1e-6, where a
        RuntimeError used to stop the solve (2026-12-10 hole hunt). The
        state is projected whenever the weight removed is below
        SECTOR_LEAK_RAISE: silently up to grading.LOSS_TOL or up to what
        the truncation of the last sweep explains (record, the sweep record
        of the solve: its largest discarded weight times the number of
        bonds), and with a RuntimeWarning above that. Above
        SECTOR_LEAK_RAISE the state is in another sector, and the
        RuntimeError of _check_in_sector is raised, the state untouched."""
        import warnings
        from .grading import LOSS_TOL
        if not self.sector:
            return
        dev = self._sector_deviation(wf)
        g = self._grading()
        # a refusal here is often what the bond dimension cuts in the
        # blocks, with nothing outside: judged against the truncation below
        if dev <= 1e-6 and g.grade(wf):
            return
        if not g.grade(wf, tol=SECTOR_LEAK_RAISE):
            self._check_in_sector(wf, where, tol=0.0)
        bound = LOSS_TOL
        if record:
            bound = max(bound, (wf.length() - 1)*float(record[-1]["truncerr"]))
        if g.last_loss > bound:
            warnings.warn(
                "%s: the solved state had %.1e of its weight outside the "
                "sector (%s), more than the truncation of its last sweep "
                "explains; it was projected into the sector, and the energy "
                "is that of the projected state. Raise nsweeps or maxm."
                % (where, g.last_loss, ", ".join("%s=%d" % kv
                                                  for kv in self.sector)),
                RuntimeWarning, stacklevel=3)

    def _check_nh_pair_in_sector(self, psil, psir, where):
        """The guard of the non-Hermitian solves in a sector: both states
        of the pair in the sector, or RuntimeError, which the retry loops
        of dmrgpy's nhdmrg.py treat as a bad draw. The graded sweep keeps
        them there exactly (pyitensor/nhdmrg.py), so this fires only if
        that is broken."""
        hint = ("The non-Hermitian sweep of itensor_version='python' left "
                "the sector %s; itensor_version=3 holds it by QN indices."
                % ", ".join("%s=%d" % kv for kv in self.sector))
        self._check_in_sector(psir, where, hint=hint)
        self._check_in_sector(psil, where, hint=hint)

    def _check_wf_sites(self, wf, where, op=None):
        """Refuse a wavefunction whose site indices are not those of this
        session's site set, or, when op is given, of the MPO op it meets:
        a state of another chain, of a copy of this chain (a clone builds
        its own site set), or of another conserved-sector setting, even
        the same sector set again. Contracting it would not fail loudly
        (dense storage: the mismatched site indices would simply not
        contract, silently producing an outer product, and later an
        unclear "scalar() called on a rank-24 ITensor"), so it is checked
        rather than discovered. v3 throws the same ValueError
        (chain_session.h's require_sites); only the ket is checked there,
        since ITensor matches the bra itself (2026-12-10 audit)."""
        if wf is None:
            return
        site = sectortk.chain_site_index(wf)
        if site is None:
            return
        mine = self.sites.si(1) if op is None else sectortk.chain_site_index(op)
        if mine is None:
            return
        if site != mine:
            raise ValueError(
                "%s: this wavefunction belongs to a different site set than "
                "the chain currently has (a state of another chain, of a "
                "copy of this chain, or of another conserved-sector "
                "setting). Rebuild it on this chain; a state of another "
                "sector converts with promote_mps() after "
                "promote_to_dense()." % where)

    def _h_constant(self):
        """The constant of H, the sum of the coefficients of its terms that
        are identities only. The Davidson stop of the solves leaves it out
        of its scale (dmrg._davidson_ground_state), so that a constant does
        not loosen it."""
        return float(sum(complex(c).real for c, f in self._h_terms
                         if all(name == "Id" for name, _ in f)))

    def _stop_scale(self):
        """The largest scale the stops of the local solves may take
        (dmrg.stop_scale_cap): MOVING_SHARE times the sum of the coefficients
        of the terms that move something, as in groundstate.sweep_tolerance.
        None for a diagonal H."""
        from ..groundstate import MOVING_SHARE
        moving = self._term_scales()[1]
        return MOVING_SHARE*moving if moving > 0 else None

    def _term_scales(self):
        """(diagonal, moving): the sums of the magnitudes of the coefficients
        of the terms of H that are diagonal, the constants left out, and of
        those that move something (mpobuilder.term_moves)."""
        out, cache = [0.0, 0.0], {}
        for c, f in self._h_terms:
            if term_moves(self.sites, f, cache):
                out[1] += abs(complex(c))
            elif any(x[0] != "Id" for x in f):
                out[0] += abs(complex(c))
        return tuple(out)

    def set_hamiltonian(self, terms):
        ampo = self._ampo(terms)
        h_terms = [(complex(c), list(f)) for c, f in terms]
        changed = h_terms != self._h_terms
        self._h_terms = h_terms
        self.H = to_mpo(ampo, cutoff=_BUILD_CUTOFF, maxdim=self.mpomaxm)
        self.have_H = True
        self._solve_H_cache = None  # the penalized operator is stale too
        if (self.sector_penalty is None and self._penalty is not None
                and sectortk.terms_scale(h_terms, self.sites)
                != self._penalty_strength):
            # The default penalty strength is the scale of H. Kept from an
            # earlier H, it was that of the first Hamiltonian solved on the
            # chain: 61.75 from the hopping stage of
            # surrogate._warm_sector_solve, where the true H has 59.41.
            self._penalty = None
        self._wf0_energy = None  # any cached energy is now stale
        self._bandwidth_min = None  # ...and so is any cached bandwidth
        self._bandwidth_max = None
        if changed:
            # A *different* Hamiltonian invalidates the start state too, not
            # only the caches: gs_energy() warm-starts DMRG from self.wf0,
            # and the previous Hamiltonian's converged state is a terrible
            # start for the new one -- when it happens to be an exact
            # eigenstate of the new one (a sign flip, or any field sweep
            # passing through a polarized phase, where the fully polarized
            # product state is an eigenstate of the Heisenberg chain at
            # every field) the variational solve is *stationary* there and
            # never moves. Unlike the compiled backends this one has no
            # noise term for a warm start (see dmrg.py), so it simply reports
            # the stale eigenstate's energy: measured on a 6-site
            # Heisenberg chain swept on one chain object, B=0 came back as
            # +1.25, the ferromagnetic MAXIMUM retained from B=4, against
            # an exact -2.4936, and it survived maxm=40/nsweeps=40/
            # noise=1e-2. The Python layer already believes this is
            # handled -- Many_Body_Chain.set_hamiltonian calls restart(),
            # whose comment promises "a genuinely cold recalculation" --
            # and nothing propagated that here. 2026-09 audit, finding 2.
            # An explicitly requested warm start is unaffected:
            # groundstate.gs_energy_single sends it with
            # set_wavefunction() *after* this call.
            self.wf0 = None
        carry = self._promoted_gs
        self._promoted_gs = None
        if carry is not None and carry[0] == h_terms:
            # Same terms, rebuilt on the dense site set right after
            # promote_to_dense(): see there for why the state and its
            # energy survive this particular re-send.
            self.wf0, self._wf0_energy = carry[1], carry[2]

    @_stops_on_moving_terms
    def gs_energy(self, skip_dmrg=False):
        if not self.have_H:
            raise RuntimeError("Chain.gs_energy called before set_hamiltonian")
        if skip_dmrg and self.wf0 is not None and self._wf0_energy is not None:
            return self._wf0_energy
        # A warm start (set_wavefunction, or simply the previous
        # gs_energy() call's own solution) must not be truncated by the
        # ramp's early low-maxdim sweeps -- pass its bond dimension as the
        # ramp floor. A fresh start is built directly at the ramp's first
        # maxdim rather than at the full maxm only to be truncated.
        # A fresh start of a sector is built at the full maxm instead and
        # runs there from its first sweep (SECTOR_FULL_MAXM).
        floor_dim = 0 if self.wf0 is None else _max_link_dim(self.wf0)
        fresh = self.wf0 is None
        if fresh and self.sector and SECTOR_FULL_MAXM:
            sweeps = self._make_sweeps(self.nsweeps, self.maxm)
        else:
            sweeps = self._make_sweeps_ramped(self.nsweeps, self.maxm,
                                              floor_dim)
        # the sweep record of this solve (dmrg.dmrg's record=), read by
        # gs_sweep_record() and groundstate.check_gs_convergence
        record = []
        self._gs_record = record
        # A real H solved from a real start runs in float64 (REAL_ARITHMETIC,
        # backend.real_arithmetic): a fresh start is drawn real, a warm one
        # is taken when its imaginary parts are exactly zero, and the state
        # is made complex again afterwards for the rest of the engine.
        # In a sector the block-sparse sweep (qndmrg.py) solves exactly in
        # the sector, with no penalty, and makes the same choice itself; it
        # returns None for a case it does not serve, and the dense route
        # below runs, with the charge penalty real too.
        energy = (_qndmrg.sector_gs(self, sweeps, fresh, record)
                  if self.sector else None)
        if energy is not None:
            self._settle_in_sector(self.wf0, "gs_energy", record)
            if fresh:
                self._extra_charge_probe(sweeps, record)
        else:
            Hs = self._solve_H()
            penalty = self._penalty_mpo() if self.sector else None
            Hr = self._real_operator(Hs) if REAL_ARITHMETIC else None
            if Hr is not None and penalty is not None:
                with _bk.real_arithmetic():
                    pen_r = _real_mpo(penalty)
                if pen_r is None:
                    Hr = None
            if fresh:
                with _bk.real_arithmetic(Hr is not None):
                    self.wf0 = self._default_mps(sweeps.at(0)[0],
                                                 real=Hr is not None)
            self._check_wf_sites(self.wf0, "gs_energy")
            real = False
            if Hr is not None:
                with _bk.real_arithmetic():
                    psi_r = real_copy(self.wf0)
                if psi_r is not None:
                    self.wf0, Hs, real = psi_r, Hr, True
                    if penalty is not None:
                        penalty = pen_r
            try:
                with _bk.real_arithmetic(real):
                    energy = self._gs_sweeps(Hs, sweeps, fresh, record,
                                             penalty)
                    if self.sector:
                        # before the state is made complex, so that it stays
                        # exactly real and excited_states takes it as real
                        self._settle_in_sector(self.wf0, "gs_energy", record)
            finally:
                if real:
                    complex_copy_inplace(self.wf0)
            if fresh and self.sector:
                self._extra_charge_probe(sweeps, record)
        if self.sector:
            # The solve minimized H + the charge penalty; report <H>, which
            # is the sector's own energy (the penalty is identically zero
            # there, so the two agree to dust -- reporting <H> keeps that
            # true by construction rather than by argument).
            # The state was projected into the sector exactly, by the
            # grading of its bond bases (grading.py), and the energy is
            # that of the projected state (_settle_in_sector).
            psi = self.wf0.copy()
            psi.normalize()
            energy = inner(psi, self.H, psi).real
        self._wf0_energy = energy
        return energy

    def _gs_sweeps(self, Hs, sweeps, fresh, record, penalty=None,
                   method=None):
        """The sweeps of gs_energy on the solve operator Hs (H, or H plus
        the charge penalty in a sector, which penalty is then), on self.wf0
        in place. method replaces the dmrg_method of the chain."""
        # noise only on a fresh start: a warm start is a state the caller
        # chose, and noise would move it inside a degenerate level
        if (method or self.dmrg_method) == "CBE":
            # one-site route: no padded bonds, which a QR would complete
            # into live directions and which leave no room to expand
            # (see _strip_bond_padding)
            self.wf0 = _strip_bond_padding(self.wf0)
            with _bk.pad_bonds_suspended():
                return _dmrg_cbe(self.wf0, Hs, sweeps,
                                 delta=self.cbe_delta,
                                 quiet=not self.verbose, noisy_start=fresh,
                                 penalty=penalty, record=record)
        else:
            # in a sector the penalty goes along, so that the local solves
            # stop relative to the scale of H and not of the penalty (see
            # dmrg.dmrg); outside a sector nothing changes. The same holds
            # for the CBE route above, gs_energy_generalized and
            # excited_states.
            return dmrg(self.wf0, Hs, sweeps,
                        quiet=not self.verbose, noisy_start=fresh,
                        penalty=penalty, record=record,
                        shift=self._h_constant(),
                        charges=self._plain_charges(),
                        fresh_lanczos=bool(fresh and EXTRA_CHARGE_LANCZOS
                                           and self._has_extra_charge()))

    def _plain_charges(self):
        """The charges the late sweeps of a plain ground state may use
        (dmrg.dmrg), or None."""
        if self.sector or not self._site_charges():
            return None
        from .blocks import PlainCharges
        return PlainCharges(self.sites, self._h_terms, self._site_charges())

    def _has_extra_charge(self):
        """True in a sector when H conserves a charge the sector does not
        fix, or when the guard cannot tell (qndmrg.extra_charge)."""
        return bool(self.sector) and not _qndmrg._no_extra_charge(self)

    def _extra_charge_probe(self, sweeps, record):
        """The check of a fresh sector solve. No local solve leaves a block
        of a charge that H conserves and the sector does not fix, and the
        first sweep keeps the block its environments represent best, which
        need not hold the ground state. Without such a charge the sweeps can
        still stay in a local minimum: an easy-axis ferromagnet at Sz = 0
        ended in a wrong pattern of domains in 27 of 31 solves. The lowest
        diagonal energy of many product states of the sector is a
        variational bound: when it is below the energy of the solve, the
        solve is wrong, and it runs again from that product state, in complex
        arithmetic. The lower state is kept, with a RuntimeWarning, in
        self.wf0."""
        if not (EXTRA_CHARGE_PROBE and self.sector
                and _bk.pad_bonds() is None):
            return
        psi = self.wf0.copy()
        psi.normalize()
        e_main = inner(psi, self.H, psi).real
        bound, plan = sectortk.lowest_product_state(
            self.sites, self.sector, self._ampo(self._h_terms),
            EXTRA_CHARGE_STATES, seed=self._sector_seed())
        # relative to H, with no floor: H may be in small units
        tol = sectortk.bound_tolerance(self._h_terms, EXTRA_CHARGE_TOL)
        if not bound < e_main - tol:
            return
        import warnings
        head = ("gs_energy: the solve in the sector ended at %.10g, above "
                "the product state of the sector at %.10g: " % (e_main, bound))
        extra = self._has_extra_charge()
        head += ("H conserves a charge that the sector does not fix, and the "
                 "sweeps stayed in a wrong block of it. " if extra else
                 "the sweeps stayed in a local minimum. ")
        main, main_record = self.wf0, list(record)
        self.wf0 = complex_copy_inplace(sectortk.sector_product_mps(
            self.sites, [x + 1 for x in plan]))
        if self._start_takes_expansion(self._h_terms, self.wf0, self.maxm):
            # a two-site sweep cannot make a move of three sites or more
            # from a product state, and would return it
            K = self._mpo(list(self._h_terms) + [(-bound, [("Id", 1)])])
            self.wf0 = self._expand_start(K, self.wf0, "gs_energy")
        del record[:]
        try:
            # two-site sweeps also with CBE, whose bonds start at 1 here
            self._gs_sweeps(self._solve_H(), sweeps, True, record,
                            self._penalty_mpo(), method="TWO_SITE")
            self._settle_in_sector(self.wf0, "gs_energy", record)
            psi = self.wf0.copy()
            psi.normalize()
            e_new = inner(psi, self.H, psi).real
        except RuntimeError:
            e_new = np.inf # the second solve left the sector: not kept
        if not e_new < e_main - tol:
            self.wf0 = main
            record[:] = main_record
            warnings.warn(head + "A second solve from that product state did "
                          "not end lower, and the first one is returned: it "
                          "is not the ground state of the sector; raise "
                          "nsweeps or maxm", RuntimeWarning, stacklevel=4)
            return
        warnings.warn(
            head + "Solved again from that product state, which gives %.10g, "
            "and that state is returned%s%s" % (e_new, "" if e_new <= bound + tol
                else ", still above the product state, so it is not the "
                     "ground state of the sector",
                "; set_conserved_sector on the other charge too when H has one"
                if extra else ""),
            RuntimeWarning, stacklevel=4)

    def gs_sweep_record(self):
        """The sweep record of the solve that produced the state held, one
        dict per sweep (dmrg.dmrg's record=): energy, emin, emax, truncerr,
        maxdim. Empty when the state held is not a solve's own (a state
        set with set_wavefunction(), or none), which is exactly when the
        session has no energy for it."""
        if self.wf0 is None or self._wf0_energy is None:
            return []
        return list(getattr(self, "_gs_record", []))

    def gs_wavefunction(self):
        if self.wf0 is None:
            raise RuntimeError("Chain.gs_wavefunction called before gs_energy")
        return self.wf0

    def set_wavefunction(self, wf):
        self._check_wf_sites(wf, "set_wavefunction")
        self.wf0 = wf
        self._wf0_energy = None  # energy no longer matches wf0

    def clear_wavefunction(self):
        """Drop the warm start, so that the next gs_energy() solves from a
        fresh random MPS (Many_Body_Chain.restart()), as on the compiled
        backends."""
        self.wf0 = None
        self._wf0_energy = None
        self._promoted_gs = None # nor the state promoted from a sector

    @_stops_on_moving_terms
    def gs_energy_generalized(self, terms_a, lam0=None):
        """Smallest generalized eigenvalue lambda solving
        H|psi>=lambda*A|psi> for this chain's own Hamiltonian H (already
        built via set_hamiltonian()) and a metric operator A given by
        terms_a. A must be Hermitian positive definite for the
        self-consistent Lagrange-multiplier iteration in
        dmrg_generalized() (dmrg.py) to converge to the smallest
        generalized eigenvalue -- not checked here, same convention as
        set_hamiltonian() not checking H is Hermitian either. Mutates
        and stores self.wf0 like gs_energy(), but doesn't share its
        plain-<H> energy cache (skip_dmrg=True on a later gs_energy()
        call would otherwise return this generalized run's lambda,
        which is not <psi|H|psi>) -- invalidated below instead."""
        if not self.have_H:
            raise RuntimeError("Chain.gs_energy_generalized called before set_hamiltonian")
        A = self._mpo(terms_a)
        if self.wf0 is None:
            self.wf0 = self._default_mps()
        sweeps = self._make_sweeps()
        lam = dmrg_generalized(self.wf0, self._solve_H(), A, sweeps,
                                quiet=not self.verbose, lam0=lam0,
                                penalty=self._penalty_mpo() if self.sector else None)
        if self.sector:
            # The iteration's lambda is the quotient of the operator it
            # sweeps, H + the charge penalty as a compressed MPO sum, which
            # puts it 1e-12 to 5e-12 off the sector's own generalized
            # eigenvalue although the state is converged. Report the
            # quotient under the unpenalized H instead, as gs_energy does.
            self._settle_in_sector(self.wf0, "gs_energy_generalized")
            psi = self.wf0.copy()
            psi.normalize()
            lam = inner(psi, self.H, psi).real / inner(psi, A, psi).real
        self._wf0_energy = None  # stale: no longer <wf0|H|wf0>, see docstring
        return lam

    @_stops_on_moving_terms
    def excited_states(self, n, scale_lagrange=1.0, do_gram_schmidt=False,
                       nextra=0):
        """The n lowest eigenstates, one solve per state with a penalty on
        the overlap with the states found. The last nextra of them are the
        caller's own additions: fewer come back when no state is found for
        them.

        Each solve looks for the lowest state orthogonal to those found, so
        the energies come out in ascending order. Where H conserves a charge
        that the sector does not fix, one below an earlier one means that a
        solve ended too high, in another value of that charge, and that the
        states found may still have a gap. There more states are solved, at
        least one beyond those asked for, until the last does not come out
        among them; excited_open() says that this did not happen."""
        if not self.have_H:
            raise RuntimeError("Chain.excited_states called before set_hamiltonian")
        if self.wf0 is None:
            self.gs_energy()  # ensure a ground state is available
        sweeps = self._make_sweeps()
        psi0 = self.wf0.copy()
        psi0.normalize()
        wfs = [psi0]
        # in a sector the block-sparse sweeps, where they serve it
        block = _qndmrg.sector_excited(self, psi0) if self.sector else None
        bandwidth = self._bandwidth()
        # with one energy for every state (one electron and no hopping) the
        # bandwidth is zero, and without a floor nothing keeps the states
        # apart: they came out as random vectors that overlap
        unit = max([abs(complex(c)) for c, f in self._h_terms
                    if any(x[0] != "Id" for x in f)], default=0.0) or 1.0
        full = max(bandwidth, 1e-3 * unit) * scale_lagrange
        # A charge penalty in H is in the bandwidth and in no level: with that
        # weight a level was 1.6e-2 off at P = 4e3, and exact with this one. A
        # solve that ends in a state found before takes the full weight
        cap = self._stop_scale()
        first = full if cap is None else min(full, cap * scale_lagrange)
        # float64 when H and the ground state are real, as in gs_energy; in a
        # sector the charge penalty and the starts are real too
        Hs = self._solve_H()
        penalty = self._penalty_mpo() if self.sector else None
        Hr = self._real_operator(Hs) if REAL_ARITHMETIC else None
        real = False
        if Hr is not None:
            with _bk.real_arithmetic():
                psi_r = real_copy(psi0)
                pen_r = None if penalty is None else _real_mpo(penalty)
            if psi_r is not None and (penalty is None or pen_r is not None):
                wfs, Hs, penalty, real = [psi_r], Hr, pen_r, True
        # the sweeps each state took (dmrg_excited stops once they no
        # longer move it, relative to the bandwidth of H)
        self.excited_sweeps = []
        self._excited_open = False
        search = self._has_extra_charge()
        low_states = self._low_superposition()
        tie = 1e-6 * max(bandwidth, 1e-3 * unit)
        energies = [inner(wfs[0], self.H, wfs[0]).real]
        need = max(n - nextra, 1)
        more = n > 1
        with _bk.real_arithmetic(real):
            while more:
                extra = len(wfs) >= need
                # In a sector a solve can stop in a neighbouring sector (a
                # 2S^z off by one unit, <(Q-q)^2> = 4) when its start lies
                # almost inside the span of the states already found, as
                # for the last states of a sector that is nearly full: the
                # solve is then retried from new in-sector starts before
                # _check_in_sector raises.
                # The same goes for a solve that ends in a state already
                # found, pushed up by the penalty: where H conserves a
                # charge the sector does not fix, no local solve leaves it.
                tries = 2 if extra and self.sector else _EXCITED_SECTOR_TRIES
                for attempt in range(tries):
                    weight = first if attempt == 0 else full
                    changes = []
                    if block is not None:
                        try:
                            psi1 = block.solve(weight, sweeps, bandwidth,
                                               changes, self._h_constant())
                        except _qndmrg.NotBlockable:
                            block, changes = None, []
                    if block is None:
                        psi1 = self._default_mps(real=real)
                        if self.sector:
                            psi1 = self._orthogonal_start(psi1, wfs, real)
                        dmrg_excited(psi1, Hs, wfs, weight, sweeps,
                                     quiet=not self.verbose, penalty=penalty,
                                     stop_scale=bandwidth, record=changes,
                                     shift=self._h_constant(),
                                     slow=EXCITED_SLOW_SWEEPS if search else 0)
                    self.excited_sweeps.append(len(changes))
                    psi1.normalize()
                    trapped, outside = self._solve_failed(psi1, wfs)
                    if not (trapped or outside):
                        break
                if low_states is not None:
                    # a second solve, from the low states; the lower one stays
                    psi2, changes = self._low_start(low_states, wfs, real), []
                    dmrg_excited(psi2, Hs, wfs, first, sweeps,
                                 quiet=not self.verbose, penalty=penalty,
                                 stop_scale=bandwidth, record=changes,
                                 shift=self._h_constant(),
                                 slow=EXCITED_SLOW_SWEEPS if search else 0)
                    psi2.normalize()
                    if not any(self._solve_failed(psi2, wfs)) and (
                            trapped or outside or inner(psi2, self.H, psi2).real
                            < inner(psi1, self.H, psi1).real - 1e-9*cap):
                        psi1, block, trapped, outside = psi2, None, False, False
                        self.excited_sweeps[-1] = len(changes)
                if self.sector and extra and (trapped or outside):
                    # no state is left for the ones beyond those asked for
                    self._excited_open = False
                    break
                self._check_in_sector(psi1, "excited_states")
                e = inner(psi1, self.H, psi1).real
                low = sorted(energies[1:])[:need - 1]
                below = bool(low) and e < low[-1] - tie
                wfs.append(psi1)
                energies.append(e)
                if block is not None:
                    block.accept()
                self._excited_open = search and extra and below
                more = len(wfs) < n or (search and len(wfs) < 2*n + 2
                                        and (not extra or below))
        if len(wfs) > n:
            # the ground state of the session first, then the lowest others
            keep = sorted(range(1, len(wfs)), key=lambda k: energies[k])
            wfs = [wfs[k] for k in [0] + keep[:n - 1]]
        if real:
            wfs = [complex_copy_inplace(w) for w in wfs]
        if do_gram_schmidt:
            wfs = self._gram_schmidt(wfs)
        if self.sector:
            # see gs_energy; after the Gram-Schmidt, whose sums split densely
            for wf in wfs:
                self._grade(wf, "excited_states")
        energies, fluctuations, wavefunctions = [], [], []
        for wf in wfs:
            fluctuations.append(self._energy_fluctuation(wf, self.H))
            energies.append(inner(wf, self.H, wf).real)
            wavefunctions.append(wf)
        return energies, fluctuations, wavefunctions

    def _has_large_terms(self):
        """Whether the diagonal terms of H are far larger than those that move
        something, more than MOVING_SHARE times (a charge penalty)"""
        cap = self._stop_scale()
        return cap is not None and cap < self._term_scales()[0]

    def _low_superposition(self):
        """(plans, V): the product states of low energy
        (sector.low_product_states) and the eigenvectors of H between them,
        lowest first, when the diagonal terms of H are far larger than those
        that move something. None for any other H.

        A charge penalty joins its low states only through states that pay
        it. Two sites at a time do not cross them, and a random start ended
        in any of the low blocks: a level was skipped with no warning, in
        states that are all exact, for one random model in about fifteen."""
        if not self._has_large_terms() or _bk.pad_bonds() is not None:
            return None
        plans, H = sectortk.low_product_states(
            self.sites, self.sector or [], self._ampo(self._h_terms),
            LOW_PRODUCT_STATES, self._stop_scale())
        if len(plans) < 2:
            return None
        if not np.any(H.imag):
            H = H.real
        return plans, np.linalg.eigh(H)[1]

    def _low_start(self, low, wfs, real, k=None):
        """A random superposition of the lowest len(wfs)+1 (or k) vectors of
        _low_superposition(), without its part along the states wfs: one of
        them is not in the span of wfs. A small part of the others is in it,
        since a start with a symmetry of H keeps it."""
        plans, V = low
        k = min(k or len(wfs) + 1, V.shape[1])
        x = np.random.normal(size=V.shape[1])
        x[k:] *= .1*np.sqrt(k/V.shape[1])
        coefs = V@x
        psi = sectortk.superposition_mps(
            self.sites, self.sector or [], plans, coefs,
            max(1, int(self.maxm)), real=real)
        return self._orthogonal_start(psi, wfs, real)

    def _solve_failed(self, psi, wfs):
        """(trapped, outside): whether an excited state ended in one of the
        states wfs found before it, or outside the sector."""
        trapped = sum(abs(inner(w, psi))**2 for w in wfs) > TRAPPED_WEIGHT
        return trapped, (bool(self.sector) and not trapped
                         and self._sector_deviation(psi) > 1e-6)

    def excited_open(self):
        """Whether the last excited_states() may have missed a level."""
        return getattr(self, "_excited_open", False)

    def _orthogonal_start(self, psi, wfs, real=False):
        """psi without its part along the states wfs. The overlap penalty of
        that part, many times the bandwidth, falls on the values of an extra
        conserved charge that hold a state found: their weight was lost in
        the first local solves, and with it the next level when it has the
        same value of that charge. With little left beside that part, the
        solve went to the charges outside the sector."""
        cs = [inner(w, psi) for w in wfs]
        if real:
            cs = [c.real for c in cs]
        terms = [psi] + [w * (-c) for w, c in zip(wfs, cs) if c != 0]
        # psi lies in the span of the states found: nothing to keep
        if len(terms) == 1 or not 1 - sum(abs(c)**2 for c in cs) > 1e-6:
            return psi
        out = sum_many(terms, cutoff=self.cutoff, maxdim=self.maxm)
        out.normalize()
        return out

    @_stops_on_moving_terms
    def excited_states_sa(self, n, nguard=0):
        """The n lowest eigenstates by state-averaged two-site DMRG
        (sadmrg.py), from a fresh random MPS with the excited_states()
        schedule. Same return shape as excited_states(). Leaves the
        session's ground state (wf0) and its caches untouched, and solves
        no ground state first. In a conserved sector the sweeps run on H
        plus the charge penalty, and every state is checked and graded, as
        in excited_states()."""
        if not self.have_H:
            raise RuntimeError("Chain.excited_states_sa called before set_hamiltonian")
        from .sadmrg import dmrg_state_averaged
        # float64 for a real H, as in gs_energy
        H = self._solve_H()
        Hr = self._real_operator(H) if REAL_ARITHMETIC else None
        real = Hr is not None
        # Where H conserves a charge that the sector does not fix, the block
        # of states can settle without a level of another value of it: the
        # ground state of an electron next to two spins at Nf = 1 was absent.
        # One short solve orthogonal to the states found looks for it, and
        # the sweeps go on from their sum
        search = self._has_extra_charge()
        self._excited_open = False
        # Under a penalty in H a random start could keep one of two blocks of
        # low states that no sweep joins: it starts from all of them
        start, low = None, self._low_superposition()
        if low is not None:
            start = self._low_start(low, [], real, n + nguard)
        for attempt in range(SA_TRIES):
            with _bk.real_arithmetic(real):
                _, wfs = dmrg_state_averaged(
                    self._default_mps(real=real) if start is None else start,
                    Hr if real else H, n, self._make_sweeps(),
                    quiet=not self.verbose, nguard=nguard)
            if real:
                wfs = [complex_copy_inplace(w) for w in wfs]
            missed = self._missed_level(wfs, H) if search else None
            self._excited_open = missed is not None
            if missed is None:
                break
            start = sum_many(wfs + [missed], cutoff=self.cutoff,
                             maxdim=self.maxm)
            start.normalize()
            real = False # the sum is complex
        if self.sector:
            for wf in wfs:
                self._check_in_sector(wf, "excited_states_sa")
                self._grade(wf, "excited_states_sa")
        energies, fluctuations = [], []
        for wf in wfs:
            fluctuations.append(self._energy_fluctuation(wf, self.H))
            energies.append(inner(wf, self.H, wf).real)
        return energies, fluctuations, wfs

    def _missed_level(self, wfs, H):
        """A state of the sector orthogonal to the states wfs and below the
        highest of them, from one short solve with the overlap penalty at a
        small bond dimension, or None. H is the solve operator."""
        es = sorted(inner(w, self.H, w).real for w in wfs)
        unit = max([abs(complex(c)) for c, f in self._h_terms
                    if any(x[0] != "Id" for x in f)], default=0.0) or 1.0
        sweeps = self._make_sweeps(max(2, min(self.nsweeps, SA_PROBE_SWEEPS)),
                                   max(2, min(self.maxm, SA_PROBE_MAXM)))
        psi = self._orthogonal_start(self._default_mps(), wfs)
        dmrg_excited(psi, H, wfs, 10*max(es[-1] - es[0], unit), sweeps,
                     quiet=not self.verbose, penalty=self._penalty_mpo(),
                     shift=self._h_constant(), slow=EXCITED_SLOW_SWEEPS)
        psi.normalize()
        if (sum(abs(inner(w, psi))**2 for w in wfs) > TRAPPED_WEIGHT
                or self._sector_deviation(psi) > 1e-6):
            return None # no state is left
        e = inner(psi, self.H, psi).real
        return psi if e < es[-1] - 1e-6*max(es[-1] - es[0], unit) else None

    def vev(self, terms, wf, npow=1):
        self._check_wf_sites(wf, "vev")
        if npow == 1 and not _bk.is_device():
            from . import localvev
            ampo = self._ampo(terms)
            out, self._vev_env = localvev.vev(
                ampo, wf, getattr(self, "_vev_env", None))
            if out is not None:
                return out
            A = to_mpo(ampo, cutoff=_BUILD_CUTOFF, maxdim=self.mpomaxm)
        else:
            A = self._mpo(terms)
        psi = wf.copy()
        nrm = inner(psi, psi).real ** 0.5
        psi = psi * (1.0 / nrm)
        if npow == 1:
            return inner(psi, A, psi)
        psi1 = psi
        for _ in range(npow - 1):
            # exact: a power of (H-<H>) is how vev.energy_variance reads a
            # small variance, which the density-matrix floor would cut
            psi1 = self._apply_mpo(A, psi1, method="exact")
        return inner(psi, A, psi1)

    def apply_operator(self, terms, wf):
        self._check_wf_sites(wf, "apply_operator")
        A = self._mpo(terms)
        return self._apply_mpo(A, wf)

    def overlap(self, wf1, wf2):
        # inner() contracts the two states with each other only, so they
        # need one site set between them, not this chain's
        self._check_wf_sites(wf1, "overlap", op=wf2)
        return inner(wf1, wf2)

    def batched_bras(self, wfs):
        """Prepare a fixed family of bra MPS for repeated overlap against
        many different kets, returning an opaque handle whose .overlaps(ket)
        gives every <bra_b|ket> from a single batched sweep.

        Exists for tdz.py's complex-time correlator, which overlaps one
        evolving state against the same n_max+1 bras at every time step;
        see mpsalgebra.BatchedBras for what it does and why the batch is
        what makes those overlaps worth putting on a device. Backends
        without this method fall back to a loop over overlap(), which is
        what tdz.py does when hasattr() says so."""
        return BatchedBras(wfs)

    def overlap_aMb(self, wf1, terms, wf2):
        self._check_wf_sites(wf1, "overlap_aMb")
        self._check_wf_sites(wf2, "overlap_aMb")
        # The MPO of the last operator is kept: the purified excited states
        # (algebra/krylov.py's rediagonalize) ask for <i|H|j> of every
        # pair of states with the same H, and building the MPO was two
        # thirds of each call (20-site Heisenberg chain). The key is
        # everything _mpo reads, the array backend and its real and padding
        # modes included; the same terms give the same MPO.
        mode = (_bk.backend_name(), _bk.real_ok(), _bk.pad_bonds())
        c = getattr(self, "_overlap_mpo_cache", None)
        if (c is not None and c[0] is self.sites and c[1] == self.sector
                and c[2] == self.mpomaxm and c[3] == mode and c[4] == terms):
            A = c[5]
        else:
            A = self._mpo(terms)
            self._overlap_mpo_cache = (self.sites, list(self.sector),
                                       self.mpomaxm, mode, list(terms), A)
        return inner(wf1, A, wf2)

    def sum_mps(self, wf1, wf2):
        return mps_sum(wf1, wf2, cutoff=self.cutoff, maxdim=self.maxm)

    def sum_mps_weighted(self, wfs, coefs, method=None):
        """sum_k coefs[k]*wfs[k] in one sum_many at the chain's
        cutoff/maxm, as mpscpp3's Chain::sum_mps_weighted.

        `method` is sum_many's: None takes the module default (the
        density-matrix sum, whose floor is about 1e-8 of the input norms),
        "exact" the direct sum truncated once. A sum whose coefficients
        cancel between nearly parallel states, as the Ritz vectors of
        nhlevels.py, needs "exact": [b, a] with [1/eps, -1/eps] and
        b = a + eps c is 0.4 to 1 off c at eps = 1e-8 by the default,
        1.7e-6 by "exact" (8 sites). The exact sum places every operand in
        one block per site, (sum of bond dimensions)^2 numbers per site,
        so a caller with hundreds of states keeps the default.

        Outside a sector a sum of SKETCH_SUM_STATES states or more, and any
        "exact" one, goes through the sketch (mpsalgebra.sketched_sum), which
        forms neither: it is linear in the number of states, and a sum that
        cancels is found to the rounding of its terms, as by "exact"."""
        from . import mpsalgebra as _ma
        wfs, coefs = list(wfs), list(coefs)
        if not wfs or len(wfs) != len(coefs):
            raise ValueError("sum_mps_weighted: need as many coefficients "
                             "as states, at least one")
        start = (_ma.SKETCH_SUM_STATES_SECTOR if self.sector
                 else _ma.SKETCH_SUM_STATES)
        if (len(wfs) > 1 and method in (None, "exact")
                and self._sketch_from(len(wfs),
                                      0 if method == "exact" else start)):
            out = self._sketched_sum([(complex(c), None, w)
                                      for w, c in zip(wfs, coefs)],
                                     self.cutoff, self.maxm)
            if out is not None:
                return out
        terms = [w * complex(c) for w, c in zip(wfs, coefs)]
        if len(terms) == 1:
            return terms[0]
        return sum_many(terms, cutoff=self.cutoff, maxdim=self.maxm,
                        method=method)

    def combination(self, A, wfs, a, b):
        """sum_k (a_k A + b_k)|wfs_k> at the session's cutoff/maxm, A an MPO
        of this session: one sketched sum, truncated once, where the session
        takes the sketch (set_compress_method), and the applies and then
        the sum elsewhere. A zero coefficient costs nothing. As mpscpp3's
        Chain::combination."""
        wfs = list(wfs)
        if not wfs or len(wfs) != len(a) or len(wfs) != len(b):
            raise ValueError("combination: need as many coefficients of each "
                             "kind as states, at least one")
        for w in wfs:
            self._check_wf_sites(w, "combination")
        applied = [(complex(c), w) for c, w in zip(a, wfs) if c != 0]
        plain = [(complex(c), w) for c, w in zip(b, wfs) if c != 0]
        if not applied and not plain:
            return wfs[0] * 0.0
        terms = ([(c, A, w) for c, w in applied]
                 + [(c, None, w) for c, w in plain])
        if applied and self._takes_sketch():
            out = self._sketched_sum(terms, self.cutoff, self.maxm)
            if out is not None:
                return out
        states = ([self._apply_mpo(A, w) for _, w in applied]
                  + [w for _, w in plain])
        return self.sum_mps_weighted(states, [t[0] for t in terms])

    def residual_norm(self, terms, x, b):
        """||A x - b|| for the operator A of `terms`, with A x and the
        difference formed exactly, nothing truncated, and the norm read
        off the orthogonality centre (implicit.py's _residual). It is how
        mpsalgebra.check_bicgstab measures a BiCGSTAB answer: apply_operator
        and sum_mps take the density-matrix routes, and next to a level
        (||x|| >> ||b||) their floor reads 1.0 for a true residual of
        1.4e-7 (8 sites, ||x||/||b|| = 9e7). The MPO is built at the
        session's mpomaxm, which the check lifts.

        With the sketch (set_compress_method) the difference is compressed
        to a weight of 1e-3 instead, see _residual."""
        from .implicit import _residual
        self._check_wf_sites(x, "residual_norm")
        self._check_wf_sites(b, "residual_norm")
        return _residual(self._mpo(terms), x, b,
                         sketch=self._takes_sketch())

    def scale_mps(self, wf, z):
        """Rescale an MPS by a complex number, mirroring
        mpscppN/chain_session.h's scale_mps(). mpscontainer.MPS.__mul__
        already scales a single site tensor, so this is O(chi^2 d) with no
        contraction and no truncation -- see the C++ comment for why
        mps.py needs it (the alternative is a full identity-MPO sweep per
        scalar multiplication)."""
        return wf * complex(z)

    def conjugate(self, wf):
        out = wf.copy()
        for i in range(1, out.length() + 1):
            out.set_A(i, dag(out.A(i)))
        return out

    def mps_site_arrays(self, wf):
        """The site tensors of wf as (left link, site, right link) arrays,
        length-1 links at the open ends (mpscpp3/bindings.cc's
        mps_site_arrays)."""
        return _mps_arrays_lpr(wf)

    def mps_site_set(self, wf):
        """Where the site indices of wf are, as chain_session.h's
        Chain::mps_site_set: 0 for this session's current site set, 1 for
        its dense one while a sector is set (a promoted state), -1
        otherwise (a state of another session, another chain or another
        sector setting). The first and the last site are compared: every
        index of one site set is minted with it, so a state on this site
        set at both ends is on it everywhere."""
        n = self.sites.length()
        if wf.length() != n:
            return -1
        ends = []
        for i in (1, n):
            s = next((ind for ind in wf.A(i).inds
                      if ind.hastags("Site") and ind.plev == 0), None)
            ends.append(s)
        if ends == [self.sites.si(1), self.sites.si(n)]:
            return 0
        if self.sector and ends == [self.dense_sites.si(1),
                                    self.dense_sites.si(n)]:
            return 1
        return -1

    def mps_from_site_arrays(self, arrays, dense=False):
        """An MPS on this chain's sites from (left link, site, right link)
        arrays, the inverse of mps_site_arrays: fresh links, then one
        exact sweep each way, so the result is canonical with its centre
        on site 1. Dense sites only (the charge grading of a sector would
        have to be rebuilt from the data, which mpsinterop.py does): on
        the current sites without a sector, and with dense=True on the
        dense sites also while a sector is set."""
        if not dense:
            self._reject_sector("mps_from_site_arrays")
        sites = self.dense_sites if dense else self.sites
        n = sites.length()
        if len(arrays) != n:
            raise ValueError("mps_from_site_arrays: one array per site is needed")
        links = []
        for k in range(1, n):
            dl, dr = arrays[k - 1].shape[2], arrays[k].shape[0]
            if dl != dr:
                raise ValueError("mps_from_site_arrays: neighbouring bond "
                                 "dimensions differ")
            links.append(Index(int(dl), tags="Link,l={}".format(k)))
        tensors = []
        for i in range(1, n + 1):
            A = arrays[i - 1]
            s = sites.si(i)
            if A.ndim != 3 or A.shape[1] != s.dim:
                raise ValueError("mps_from_site_arrays: an array has the "
                                 "wrong site dimension")
            inds, shape = [], []
            if i > 1:
                inds.append(links[i - 2])
            inds.append(s)
            if i < n:
                inds.append(links[i - 1])
            shape = tuple(ind.dim for ind in inds)
            tensors.append(ITensor(tuple(inds), A.reshape(shape)))
        psi = MPS(tensors)
        psi.center = 1
        psi.position(n)
        psi.position(1)
        return psi

    def reduced_dm(self, wf, site):
        # The state is normalized by its norm, sqrt(<psi|psi>), so rho has
        # trace 1 for any wf. This used to divide by <psi|psi> itself, the
        # norm *squared*, ported from chain_session.h, harmless only while
        # every state reaching it was a unit-norm solver output: after
        # set_gs(c*s) the matrix came back as exactly rho/c^2 (trace 0.25
        # at c=2; 2026-09-25b audit, finding 11). A zero state is left
        # unscaled (zeros, as before).
        # commonIndex(psi.A(site),psi.A(site+1)) is called unconditionally
        # in the original too -- but ITensor's own MPS tolerates the
        # one-past-the-end access there, while this backend's tensor list
        # does not: get_rdm(i=ns-1), the last site, raised "IndexError:
        # list index out of range" here while itensor_version=2/3 both
        # returned the correct reduced density matrix. At the last site
        # there is no right link to prime; priming the physical index
        # alone is the same contraction (position(site) has already put
        # everything to the left into A(site)).
        psi = wf.copy()
        nrm2 = inner(psi, psi).real
        if nrm2 > 0:
            psi = psi * (1.0 / np.sqrt(nrm2))
        psi.position(site)
        s = self.sites.si(site)
        if site < psi.length():
            ir = commonIndex(psi.A(site), psi.A(site + 1))
            rho = psi.A(site) * dag(prime(psi.A(site), s, ir))
        else:
            rho = psi.A(site) * dag(prime(psi.A(site), s))
        for k in range(site + 1, psi.length() + 1):
            rho = rho * psi.A(k)
            rho = rho * dag(prime(psi.A(k), "Link"))
        out = []
        rho.visit(lambda z: out.append(z))
        dim = self.sites.dim(site)
        return np.array(out, dtype=complex).reshape(dim, dim)

    def exponential_apply(self, terms, wf, tau, nsteps):
        self._check_wf_sites(wf, "exponential_apply")
        H = self._mpo(terms)
        taui = tau / float(nsteps)
        with self._sketch_stream():   # one generator over the steps
            expH = self._custom_exp(H, taui)
            psi1 = wf
            for _ in range(nsteps):
                psi1 = self._apply_mpo(expH, psi1)
        return psi1

    def build_operator(self, terms):
        return self._mpo(terms)

    def nhdmrg(self, terms_h, terms_hadj, krylovdim=20, restarts=2, plans=()):
        """Non-Hermitian DMRG: optimize a biorthogonal left/right
        eigenpair of the non-Hermitian operator given by terms_h,
        targeting the eigenvalue with smallest real part; terms_hadj must
        be the adjoint operator's terms (MultiOperator.get_dagger() on
        the Python side). Port of mpscpp3/chain_session.h's Chain::nhdmrg
        (the annotated original) -- see nhdmrg.py in this package.
        plans: product states (1-based site states) that the start of a
        sector holds. Returns (energy, psil, psir)."""
        from .nhdmrg import nhdmrg as _nhdmrg
        H = self._mpo(terms_h)
        HA = self._mpo(terms_hadj)
        # fresh random start every run (never wf0): stalled runs are
        # detected by the caller's eigen-residual check and re-drawn
        # (see dmrgpy's nhdmrg.py retry loop)
        psi0 = self._default_mps(first=[tuple(int(x) for x in p) for p in plans])
        sweeps = self._make_sweeps()
        # in a sector the sweep keeps the pair graded, so that it stays in
        # the sector exactly (pyitensor/nhdmrg.py, _nhdmrg_one_sweep);
        # without the labels it returned another sector's level
        out = _nhdmrg(H, HA, psi0, sweeps, krylovdim=krylovdim,
                      restarts=restarts, quiet=not self.verbose,
                      grading=self._grading())
        self._check_nh_pair_in_sector(out[1], out[2], "nhdmrg")
        return out

    def nhdmrg_generalized(self, terms_h, terms_hadj, terms_a,
            krylovdim=20, restarts=2, lam0=None):
        """Non-Hermitian generalized-eigenvalue NH-DMRG: solves
        H|psi_R>=lambda*A|psi_R> for a possibly non-Hermitian operator
        (terms_h, with terms_hadj its adjoint -- same
        MultiOperator.get_dagger() convention as nhdmrg() above) and a
        Hermitian positive-definite metric operator A (terms_a). See
        nhdmrg.py's nhdmrg_generalized() for the self-consistent
        Lagrange-multiplier algorithm (the non-Hermitian counterpart of
        gs_energy_generalized()'s own, generalized to a complex lambda
        and biorthogonal expectation values). Returns
        (lambda, psil, psir) with <psil|psir> = 1, same convention as
        nhdmrg()."""
        from .nhdmrg import nhdmrg_generalized as _nhdmrg_generalized
        H = self._mpo(terms_h)
        HA = self._mpo(terms_hadj)
        A = self._mpo(terms_a)
        # fresh random start every run (never wf0), same rationale as
        # nhdmrg() above: the non-Hermitian "energy" is not a variational
        # bound, so a stalled run can only be detected/cured by the
        # caller's eigen-residual check and a redraw.
        psi0 = self._default_mps()
        sweeps = self._make_sweeps()
        out = _nhdmrg_generalized(H, HA, A, psi0, sweeps,
                krylovdim=krylovdim, restarts=restarts,
                quiet=not self.verbose, lam0=lam0, grading=self._grading())
        self._check_nh_pair_in_sector(out[1], out[2], "nhdmrg_generalized")
        return out

    def apply_pure_operator(self, A, wf):
        self._check_wf_sites(wf, "apply_pure_operator", op=A)
        return self._apply_mpo(A, wf)

    def implicit_step(self, wf, betas, shift, shift_energy=False, nsweeps=1,
                      tol=1e-10, krylov=10, maxiter=100):
        """One implicit imaginary-time step of wf under the chain's own H,
        normalized: the factors x -> (1 + b(H-shift))^-1 (1 - b(H-shift)) x
        for b in betas (pyitensor/implicit.py, arXiv:2606.02930), each a
        two-site sweep with local GMRES, truncated to this chain's
        cutoff/maxm. shift_energy=True takes the shift from the energy of
        wf. In a conserved sector the state keeps its graded form
        (grading.py). Mirrors mpscpp3's
        Chain::implicit_step."""
        if not self.have_H:
            raise RuntimeError("Chain.implicit_step called before set_hamiltonian")
        return _implicit_step(wf, self.H, [complex(b) for b in betas],
                              float(shift), self.cutoff, self.maxm,
                              nsweeps=int(nsweeps), tol=float(tol),
                              krylov=int(krylov), maxiter=int(maxiter),
                              shift_energy=bool(shift_energy),
                              grading=self._grading())

    def implicit_step_with(self, H, wf, betas, shift, shift_energy=False,
                           nsweeps=1, tol=1e-10, krylov=10, maxiter=100):
        """implicit_step under the MPO H (build_operator) instead of the
        chain's own H, as mpscpp3's Chain::implicit_step_with: nhlevels.py
        steps the left state under H^dagger. H need not be Hermitian."""
        return _implicit_step(wf, H, [complex(b) for b in betas],
                              float(shift), self.cutoff, self.maxm,
                              nsweeps=int(nsweeps), tol=float(tol),
                              krylov=int(krylov), maxiter=int(maxiter),
                              shift_energy=bool(shift_energy),
                              grading=self._grading())

    def implicit_evolve_with(self, H, wf, betas, keep, shift=None, tol=1e-6,
                             krylov=10, maxiter=100):
        """The normalized states after the last `keep` of the implicit steps
        with the coefficients betas, under the MPO H (build_operator):
        (1 + b(H-s))^-1 (1 - b(H-s)) with s the energy <H> of the state
        before the step, complex when H is not Hermitian, or, with a
        complex shift given, the resolvent (1 + b(H-shift))^-1. One
        half-sweep per step (pyitensor/implicitevol.py). For the
        eigenvectors at the end of an evolution (nhlevels.py), not for its
        curve in tau. In a conserved sector the states stay graded by its
        charges. None for a state it does not take, where the caller makes
        the steps with implicit_step_with."""
        from . import implicitevol as iev
        if not iev.available(wf, H):
            return None
        ev, out = iev.Evolver(wf, H, grading=self._grading()), []
        for k, b in enumerate(betas):
            ev.step(b, shift, self.cutoff, self.maxm, tol=float(tol),
                    krylov=int(krylov), maxiter=int(maxiter))
            if k >= len(betas) - int(keep):
                out.append(ev.mps())
        return out

    def _site_charges(self):
        """The charges a Hamiltonian on these sites may conserve, for the
        block-sparse TDVP step (blocks.candidate_charges)."""
        got = getattr(self, "_site_charges_cache", None)
        if got is None or got[0] is not self.sites:
            from .blocks import candidate_charges
            got = self._site_charges_cache = (self.sites,
                                              candidate_charges(self.sites))
        return got[1]

    def tdvp_step(self, H, wf, dt, num_center=2, niter=50, normalize=-1,
                  hermitian=None, env_cache=None):
        """One TDVP step of size dt, given an already-built MPO H (e.g.
        from build_operator()) and a raw MPS handle wf -- lets a caller
        (tdz.py's TDZ submode) drive the evolution one variable-sized step
        at a time, unlike quench_tdvp/evolve_and_measure_tdvp above,
        which loop internally over a fixed number of equal, real dt steps
        and thus can't be reused for a per-step-varying complex time
        increment. dt may be any complex number: tdvp.py's tdvp_step()
        forward/backward coefficients are already generic to complex dt
        (the backward half-sweep's coefficient is just the negative of
        the forward one, not its conjugate -- the real-time-only case
        just happens to make those coincide), so real time (dt purely
        imaginary by this module's own -i*dt convention, matching
        mpscpp3's chain_session.h) and complex time (TDZ) share this same
        code path unchanged. num_center=2 (default) is two-site TDVP;
        num_center=1 is one-site TDVP, which doesn't grow bond dimension
        on its own -- pair with global_subspace_expand() below. NOTE: this
        method's own (H, wf, dt) argument order (matching mpscpp3's
        Chain::tdvp_step(H, psi, dt, ...)) is the REVERSE of the
        module-level tdvp.py::tdvp_step(psi, H, dt, ...) it calls below --
        any new call site added here should double check which of the two
        orderings it means to match.

        num_center=1 runs with `backend.set_pad_bonds` suspended, as the
        whole one-site route does (see `_strip_bond_padding`). The padded
        zeros a caller's state may still carry are NOT stripped here: this
        is one step of a trajectory the caller drives, so a strip here
        would run on every step and delete the zero-weight directions a
        preceding global_subspace_expand() call exists to add.

        `hermitian` and `env_cache` are those of tdvp.py's tdvp_step, for
        a caller that steps one state many times under one H (the split
        evolution of submode="TD", timedependent.split_series): the
        local exponentiator decided once instead of at every step, and
        the right environments handed from one step to the next. The
        defaults keep the old behaviour. One dict per trajectory, dropped
        after anything but a rescaling of the state between two steps,
        such as a global subspace expansion. v3 has neither keyword."""
        self._check_wf_sites(wf, "tdvp_step", op=H)
        if num_center == 1:
            with _bk.pad_bonds_suspended():
                out = _tdvp_step_fn(wf.copy(), H, dt, cutoff=self.cutoff,
                        maxdim=self.maxm, niter=niter, num_center=num_center,
                        hermitian=hermitian, env_cache=env_cache)
        else:
            out = _tdvp_step_fn(wf.copy(), H, dt, cutoff=self.cutoff,
                    maxdim=self.maxm, niter=niter, num_center=num_center,
                    hermitian=hermitian, env_cache=env_cache,
                    charges=self._site_charges())
        # normalize as v3's Chain::tdvp_step takes it: 1 always, and -1
        # and 0 never here, since this step has never normalized (-1 on v3
        # normalizes after a real dt, which this route leaves to the
        # callers, all of which restore their own norm)
        if normalize == 1:
            out = _renormalized(out, 1.0)
        return out

    def global_subspace_expand(self, H, phi, krylov_order, cutoff, maxdim=0,
                               route="the global subspace expansion"):
        """Krylov-subspace global subspace expansion (arXiv:2005.06104),
        growing phi's bond dimension using H so one-site TDVP can keep up
        with two-site TDVP's own SVD-driven growth. maxdim=0 (matching
        the mpscpp3 binding's own sentinel) means "uncapped" for the
        per-Krylov-vector applyMPO steps; the *enlarged* bond dimension
        itself is always hard-capped at self.maxm (matching
        Chain::global_subspace_expand()'s own "MaxDim",maxm_ on the
        v3/mpscpp3 side -- see gse.py's own comment for why this is
        needed regardless of maxdim).

        Runs with `backend.set_pad_bonds` suspended, the way the MPO is
        exempted from it: padded, every bond already sits at K, so at the
        recommended K=maxm the expansion found no room to add any
        direction at any bond (2026-09-24 audit, finding 16). Suspended,
        the expansion's own lossless SVDs (its position(n) and the split
        at every bond) drop the padded zeros, so it sees, and returns, the
        true bond dimensions."""
        with _bk.pad_bonds_suspended():
            return _global_subspace_expand_fn(H, phi, krylov_order, cutoff,
                    maxdim=(maxdim if maxdim > 0 else None),
                    bond_maxdim=self.maxm, route=route,
                    method=("sketch" if self._takes_sketch(projected=False)
                            else "exact"))

    def _tdvp_onesite_step(self, psi, H, dt, hermitian=None, env_cache=None):
        """One one-site TDVP step (mutating psi, as _tdvp_step_fn does)
        with `backend.set_pad_bonds` suspended -- the per-step half of
        quench_tdvp_gse()/evolve_and_measure_tdvp_gse()'s exemption from
        padding, see `_strip_bond_padding` for the other half."""
        with _bk.pad_bonds_suspended():
            return _tdvp_step_fn(psi, H, dt, cutoff=self.cutoff, maxdim=self.maxm,
                    niter=50, num_center=1, hermitian=hermitian,
                    env_cache=env_cache)

    def evolve_taylor_step(self, H, wf, z):
        """Applies one Taylor-expanded exp(z*H) step (_evoloperator()
        above, z may be complex) to an already-built MPO H and MPS wf --
        the MPO-Taylor (non-TDVP) analogue of tdvp_step() above, used by
        tdz.py's "TDZ" submode as a cross-check / non-TDVP alternative
        here, matching mpscpp2/mpscpp3's own evolve_taylor_step()
        bindings (mpscpp2 has no TDVP, so this is its only route to
        TDZ)."""
        self._check_wf_sites(wf, "evolve_taylor_step", op=H)
        expH = self._evoloperator(H, z)
        return self._apply_mpo(expH, wf)

    def multiply_operators(self, A, B):
        """The operator product A*B, B acting first. _mult_mpo(X, Y) is
        Y*X (nmultMPO applies X to the ket first), hence the swap, as in
        chain_session.h's multiply_operators and clik.py's mpo_product."""
        return self._mult_mpo(B, A)

    def sum_operators(self, A, B):
        return self._sum_mpo(A, B)

    def scale_operator(self, A, z):
        return A * z

    def trace_operator(self, A):
        return traceC(A)

    def krylov_spectrum(self, terms_g, nk=20, dt=0.5, alpha=None,
                        gram_tol=1e-12, seed=0, starts=None,
                        exact_residuals=False, traceless=False,
                        sector_charge=None, substeps=1, project=None):
        """clik.krylov_spectrum on the MPO of terms_g, evolved at this
        chain's maxm and cutoff; returns the clik.KrylovSpectrum. `starts`
        is a pair of local-vector lists, one vector per site, for the two
        product-state starts (None: random starts). traceless=True, for a
        Lindbladian on a doubled chain, keeps the second branch traceless
        (clik.krylov_spectrum's `deflate`): against the identity of the
        sector of charge `sector_charge` when that identity is a left
        steady state of G, else against the full identity |1>>."""
        G = self._mpo(terms_g)
        deflate = None
        sector = False
        if traceless:
            from .vectorize import identity_mps
            deflate = identity_mps(self.sites)
            if sector_charge is not None:
                from .vectorize import sector_identity_mps
                # an integer, or the identity of the sector itself
                d = (sector_identity_mps(self.sites, sector_charge)
                     if np.isscalar(sector_charge) else sector_charge)
                if _is_left_zero_mode(G, d):
                    deflate = d
                    sector = True
        if starts is not None:
            from .metts import product_state
            starts = tuple(v if isinstance(v, MPS)
                           else product_state(self.sites, v) for v in starts)
        ks = _clik_krylov_spectrum(G, self.sites, nk=nk, dt=dt, alpha=alpha,
                maxdim=self.maxm, cutoff=self.cutoff, gram_tol=gram_tol,
                seed=seed, starts=starts, exact_residuals=exact_residuals,
                deflate=deflate, substeps=substeps,
                # with sector_charge, only in a sector that G keeps
                onto=project if sector or sector_charge is None else None,
                sketch=self._takes_sketch(projected=False))
        ks.sector_deflation = sector   # deflated against 1_q, verified
        return ks

    def hermitian_operator(self, A):
        return mpo_dagger(A)

    def overlap_aMb_operator(self, wf1, A, wf2):
        self._check_wf_sites(wf1, "overlap_aMb_operator", op=A)
        self._check_wf_sites(wf2, "overlap_aMb_operator", op=A)
        return inner(wf1, A, wf2)

    def bond_entropy(self, wf, b):
        """Entropy of the cut between sites b and b+1. With the centre on
        site b the singular values of that one tensor are the Schmidt
        coefficients of the cut."""
        from .tdvp import _gauge_center
        psi = _gauge_center(wf.copy(), b)
        right = _link_at(psi, b, b + 1)
        T = psi.A(b)
        M = T.transpose_to([x for x in T.inds if x != right] + [right])
        s = np.asarray(_bk.to_host(_bk.xp().linalg.svd(
            M.reshape(-1, right.dim), compute_uv=False)))
        p = s**2/np.sum(s**2)
        p = p[p > 1e-12]
        return float(-np.sum(p*np.log(p)))

    def quench(self, terms_h, terms_i, terms_j, nt, dt, fit_td=True):
        if self.wf0 is None:
            self.gs_energy()
        with self._sketch_stream():   # one generator over the steps
            return self._quench(terms_h, terms_i, terms_j, nt, dt, fit_td)

    def _quench(self, terms_h, terms_i, terms_j, nt, dt, fit_td):
        ampo_h = self._ampo(terms_h)
        H = to_mpo(ampo_h, cutoff=_BUILD_CUTOFF, maxdim=self.mpomaxm)
        EGS = inner(self.wf0, H, self.wf0).real / inner(self.wf0, self.wf0).real
        ampo_h.add(-EGS, "Id", 1)
        expH = self._evoloperator(to_mpo(ampo_h, cutoff=_BUILD_CUTOFF, maxdim=self.mpomaxm), dt)
        A1 = self._mpo(terms_i)
        A2 = self._mpo(terms_j)
        psi1 = self._apply_mpo(A1, self.wf0)
        psi2 = self._apply_mpo(A2, self.wf0)
        norm0 = np.sqrt(inner(psi1, psi1))
        correlator = []
        for _ in range(nt):
            # Measure before evolving, so correlator[k] is C(k*dt),
            # matching the ts=[0,dt,...,(nt-1)*dt] grid timedependent.py
            # pairs it with -- see evolution_dmrg_DC()'s own comment there.
            correlator.append(inner(psi2, psi1))
            psi1 = self._apply_mpo(expH, psi1, x0=psi1) if fit_td else self._apply_mpo(expH, psi1)
            psi1.normalize()
            psi1 = psi1 * norm0
        return correlator, psi1

    def evolve_and_measure(self, terms_h, terms_op, wf, nt, dt, fit_td=True):
        self._check_wf_sites(wf, "evolve_and_measure")
        with self._sketch_stream():   # one generator over the steps
            return self._evolve_and_measure(terms_h, terms_op, wf, nt, dt,
                                            fit_td)

    def _evolve_and_measure(self, terms_h, terms_op, wf, nt, dt, fit_td):
        ampo_h = self._ampo(terms_h)
        expH = self._evoloperator(to_mpo(ampo_h, cutoff=_BUILD_CUTOFF, maxdim=self.mpomaxm), dt)
        A = self._mpo(terms_op)
        # the state of a non-Hermitian H keeps the norm it starts with, as
        # in evolve_and_measure_tdvp()
        keep = not mpo_is_hermitian(self._mpo(terms_h))
        norm0 = np.sqrt(abs(inner(wf, wf)))
        psi = wf
        correlator = []
        for _ in range(nt):
            # Measure before evolving, so correlator[k] is C(k*dt),
            # matching the ts=[0,dt,...,(nt-1)*dt] grid timedependent.py
            # pairs it with -- see evolution_dmrg_DC()'s own comment there.
            correlator.append(inner(psi, A, psi))
            psi = self._apply_mpo(expH, psi, x0=psi) if fit_td else self._apply_mpo(expH, psi)
            if keep:
                psi = _renormalized(psi, norm0)
        return correlator, psi

    def _start_takes_expansion(self, terms, psi, cap):
        """Whether a two-site loop that builds or strips its own start psi
        expands it first: a term of `terms` skips a site
        (timedependent.terms_skip_a_site) and some bond of psi is below
        min(cap, the local space on either side). A two-site update sees a
        term only through the two sites it updates, so when psi is an
        eigenstate of the occupation of an end orbital and every term that
        changes it skips a site (Cdag_0|GS> on Spinful_Fermionic_Chain), no
        sweep and no step ever opens the bond: <n_0> stayed 1 and the
        spectral function of the end orbital was 0.54 to 0.78 of its peak
        off on 4 to 6 sites (2026-12-18b audit). Read off the terms and
        the bond dimensions, so a nearest-neighbour chain keeps its numbers
        bit for bit. mpscpp3/chain_session.h's start_takes_expansion is the
        same rule. Bonds padded to a fixed width (backend.set_pad_bonds)
        do not show their rank and count as below full; the expansion drops
        the padding first."""
        from ..timedependent import terms_skip_a_site, bonds_below_full
        n = psi.length()
        if n < 2 or not terms_skip_a_site(terms):
            return False
        if _bk.pad_bonds():
            return True
        return bonds_below_full([self.site_dim(i) for i in range(1, n + 1)],
                                _bond_dims(psi), int(cap))

    def _expand_start(self, H, psi, route):
        """psi after one global subspace expansion of Krylov order
        mettsvev.GSE_ORDER at the cutoff timedependent.START_GSE_CUTOFF
        (1e-8, never the chain's), each Krylov vector at maxm, as
        timedependent._evolve_with_start_expansion takes it. The state is
        the same; its bonds hold the directions H opens next. An expansion
        that raises is warned and skipped, as there."""
        from ..timedependent import START_GSE_CUTOFF
        from ..vevtk.mettsvev import GSE_ORDER
        try:
            return self.global_subspace_expand(H, psi, GSE_ORDER,
                                               START_GSE_CUTOFF, self.maxm,
                                               route=route)
        except (RuntimeError, ValueError, NotImplementedError) as exc:
            import warnings
            warnings.warn(route + ": a term of H skips a site and the start "
                          "could not be expanded (" + str(exc) + "), so the "
                          "result may stay close to the start",
                          RuntimeWarning, stacklevel=3)
            return psi

    def quench_tdvp(self, terms_h, terms_i, terms_j, nt, dt):
        """Two-site TDVP of A|GS> under H - E0, measuring <B GS|psi(t)>
        before each step. When a term of H skips a site and a bond of the
        start is below full, each of the first START_GSE_STEPS steps is
        preceded by an expansion of the start (_start_takes_expansion),
        and the environments handed between steps are dropped after it."""
        from ..timedependent import START_GSE_STEPS
        if self.wf0 is None:
            self.gs_energy()
        ampo_h = self._ampo(terms_h)
        H = to_mpo(ampo_h, cutoff=_BUILD_CUTOFF, maxdim=self.mpomaxm)
        EGS = inner(self.wf0, H, self.wf0).real / inner(self.wf0, self.wf0).real
        ampo_h.add(-EGS, "Id", 1)
        Hshift = to_mpo(ampo_h, cutoff=_BUILD_CUTOFF, maxdim=self.mpomaxm)
        A1 = self._mpo(terms_i)
        A2 = self._mpo(terms_j)
        psi1 = self._apply_mpo(A1, self.wf0)
        psi2 = self._apply_mpo(A2, self.wf0)
        norm0 = np.sqrt(inner(psi1, psi1))
        herm = mpo_is_hermitian(Hshift)  # once, not per step; see tdvp_step
        nexpand = (START_GSE_STEPS if
                   self._start_takes_expansion(terms_h, psi1, self.maxm) else 0)
        # the environments one step hands the next, see tdvp_step, and what is
        # measured on the state (qntdvp.py)
        envs = {"bras": [psi2]}
        correlator = []
        for it in range(nt):
            # Measure before evolving, so correlator[k] is C(k*dt),
            # matching the ts=[0,dt,...,(nt-1)*dt] grid timedependent.py
            # pairs it with -- see evolution_dmrg_DC()'s own comment there.
            correlator.append(inner(psi2, psi1))
            if it < nexpand:
                psi1 = self._expand_start(Hshift, psi1, "TDVP")
                envs = {"bras": [psi2]}
            psi1 = _tdvp_step_fn(psi1, Hshift, dt, cutoff=self.cutoff, maxdim=self.maxm, niter=50,
                                 hermitian=herm, env_cache=envs,
                                 charges=self._site_charges())
            psi1.normalize()
            psi1 = psi1 * norm0
        return correlator, psi1

    def evolve_and_measure_tdvp(self, terms_h, terms_op, wf, nt, dt,
                                keep_state=False):
        """`wf` is copied before evolving: _tdvp_step_fn mutates its input
        MPS's tensor list in place (via set_A()), so evolving it directly
        would silently corrupt the caller's own wavefunction object --
        including self.wf0 itself on the common wf=None default path in
        timedependent.py's evolve_and_measure_dmrg(). Confirmed directly:
        without this copy, a call with the default wf changes what
        self.get_gs() already computed, so a second, unrelated
        measurement on "the same" ground state silently sees a partially
        time-evolved state instead.

        The state is put back to `wf`'s own norm after every step, as
        quench_tdvp() above and the v3 and julia_live copies of this loop
        all do: real-time evolution conserves the norm, so what two-site
        TDVP's SVD truncation removes from it is truncation error, not
        physics, and leaving it in scaled every later <psi|O|psi> by the
        weight discarded so far. It did until 2026-09-26: on a 12-site
        Neel quench at maxm=8, <psi|psi> fell to 0.982 by t=5 and <H> with
        it, a drift of 4.9e-2 where v3 drifts 1.8e-4 -- the same 1.8e-4
        once divided by the norm. See _renormalized()."""
        # keep_state: the caller reads more off the last state than terms_op
        self._check_wf_sites(wf, "evolve_and_measure_tdvp")
        H = self._mpo(terms_h)
        A = self._mpo(terms_op)
        psi = wf.copy()
        norm0 = np.sqrt(abs(inner(psi, psi)))
        herm = mpo_is_hermitian(H)  # once, not per step; see tdvp_step
        # the environments one step hands the next, see tdvp_step, and what is
        # measured on the state (qntdvp.py)
        envs = {} if keep_state else {"observable": A}
        correlator = []
        for _ in range(nt):
            # Measure before evolving, so correlator[k] is C(k*dt),
            # matching the ts=[0,dt,...,(nt-1)*dt] grid timedependent.py
            # pairs it with -- see evolution_dmrg_DC()'s own comment there.
            correlator.append(inner(psi, A, psi))
            psi = _tdvp_step_fn(psi, H, dt, cutoff=self.cutoff, maxdim=self.maxm, niter=50,
                                hermitian=herm, env_cache=envs,
                                charges=self._site_charges())
            psi = _renormalized(psi, norm0)
        return correlator, psi

    def quench_tdvp_gse(self, terms_h, terms_i, terms_j, nt, dt, gse_sweeps,
            krylov_order, gse_cutoff):
        """GSE counterpart of quench_tdvp() above: identical setup/
        measurement, but each per-step evolution is one-site TDVP
        (num_center=1) preceded by a global_subspace_expand() call for
        the first gse_sweeps steps -- mirrors
        Chain::quench_tdvp_gse()/mpscpp3/chain_session.h.

        Exempt from `backend.set_pad_bonds`, like the MPO: the evolved
        state has its padded zeros stripped once, here at trajectory entry
        (`_strip_bond_padding`), and every expansion and one-site step
        runs with padding suspended, so a padded run follows the unpadded
        trajectory (2026-09-24 audit, finding 16). psi2, the bra, keeps
        its padding, which is exact for an overlap."""
        if self.wf0 is None:
            self.gs_energy()
        ampo_h = self._ampo(terms_h)
        H = to_mpo(ampo_h, cutoff=_BUILD_CUTOFF, maxdim=self.mpomaxm)
        EGS = inner(self.wf0, H, self.wf0).real / inner(self.wf0, self.wf0).real
        ampo_h.add(-EGS, "Id", 1)
        Hshift = to_mpo(ampo_h, cutoff=_BUILD_CUTOFF, maxdim=self.mpomaxm)
        A1 = self._mpo(terms_i)
        A2 = self._mpo(terms_j)
        psi1 = self._apply_mpo(A1, self.wf0)
        psi2 = self._apply_mpo(A2, self.wf0)
        psi1 = _strip_bond_padding(psi1)
        norm0 = np.sqrt(inner(psi1, psi1))
        herm = mpo_is_hermitian(Hshift)  # once, not per step; see tdvp_step
        envs = {}  # the environments one step hands the next, see tdvp_step
        correlator = []
        for it in range(nt):
            # Measure before evolving, so correlator[k] is C(k*dt),
            # matching the ts=[0,dt,...,(nt-1)*dt] grid timedependent.py
            # pairs it with -- see evolution_dmrg_DC()'s own comment there.
            correlator.append(inner(psi2, psi1))
            if it < gse_sweeps:
                psi1 = self.global_subspace_expand(Hshift, psi1, krylov_order, gse_cutoff,
                                                    route="TDVP_GSE")
            psi1 = self._tdvp_onesite_step(psi1, Hshift, dt, hermitian=herm,
                                           env_cache=envs)
            psi1.normalize()
            psi1 = psi1 * norm0
        return correlator, psi1

    def evolve_and_measure_tdvp_gse(self, terms_h, terms_op, wf, nt, dt, gse_sweeps,
            krylov_order, gse_cutoff):
        """GSE counterpart of evolve_and_measure_tdvp() above -- see
        quench_tdvp_gse()'s docstring and evolve_and_measure_tdvp()'s own
        docstring for why `wf` is copied here too, and quench_tdvp_gse()'s
        for the exemption from `backend.set_pad_bonds` (the strip below
        runs on the copy, so the caller's `wf` keeps its padding)."""
        self._check_wf_sites(wf, "evolve_and_measure_tdvp_gse")
        H = self._mpo(terms_h)
        A = self._mpo(terms_op)
        psi = _strip_bond_padding(wf.copy())
        norm0 = np.sqrt(abs(inner(psi, psi)))
        K = self._minus_energy(terms_h, H, psi) if gse_sweeps > 0 else H
        herm = mpo_is_hermitian(H)  # once, not per step; see tdvp_step
        envs = {}  # the environments one step hands the next, see tdvp_step
        correlator = []
        for it in range(nt):
            # Measure before evolving, so correlator[k] is C(k*dt),
            # matching the ts=[0,dt,...,(nt-1)*dt] grid timedependent.py
            # pairs it with -- see evolution_dmrg_DC()'s own comment there.
            correlator.append(inner(psi, A, psi))
            if it < gse_sweeps:
                psi = self.global_subspace_expand(K, psi, krylov_order, gse_cutoff,
                                                  route="TDVP_GSE")
            psi = self._tdvp_onesite_step(psi, H, dt, hermitian=herm,
                                          env_cache=envs)
            # One-site TDVP does not truncate, so this is a roundoff-level
            # correction here; kept for the symmetry with
            # evolve_and_measure_tdvp() and with v3's copy of this loop.
            psi = _renormalized(psi, norm0)
        return correlator, psi

    def _minus_energy(self, terms_h, H, psi):
        """The MPO of H - <H> on psi, for an expansion of psi: a constant
        in H hides the new directions of H|psi> below the cutoff. H itself
        for a zero state."""
        n2 = inner(psi, psi)
        if abs(n2) == 0:
            return H
        return self._mpo(list(terms_h) + [
            (-complex(inner(psi, H, psi)/n2), [("Id", 1)])])

    def _cbe_step(self, psi, H, dt, hermitian=None):
        """One CBE-TDVP step (cbe.py), mutating psi, with padding
        suspended as for the whole one-site route."""
        with _bk.pad_bonds_suspended():
            return _tdvp_cbe_step_fn(psi, H, dt, cutoff=self.cutoff,
                    maxdim=self.maxm, delta=self.cbe_delta, niter=50,
                    hermitian=hermitian)

    def tdvp_cbe_step(self, H, wf, dt):
        """One CBE-TDVP step of size dt (any complex number) on a copy of
        wf, for a caller that drives the evolution itself (tdz.py). Same
        argument order as tdvp_step() above. Padding is not stripped here,
        for the reason given there; the expansion itself is
        rank-revealing, and the SVD that trims each bond drops zero
        singular values."""
        self._check_wf_sites(wf, "tdvp_cbe_step", op=H)
        return self._cbe_step(wf.copy(), H, dt)

    def quench_tdvp_cbe(self, terms_h, terms_i, terms_j, nt, dt):
        """CBE counterpart of quench_tdvp(): the same setup and measurement,
        with each step one-site TDVP with controlled bond expansion
        (cbe.tdvp_cbe_step). The bond grows at every step, up to maxm,
        unlike TDVP_GSE, which expands only during its first
        tdvp_gse_sweeps steps. The start takes the expansion of
        quench_tdvp() before each of the first START_GSE_STEPS steps, after
        the strip of its padding, which would remove it."""
        from ..timedependent import START_GSE_STEPS
        if self.wf0 is None:
            self.gs_energy()
        ampo_h = self._ampo(terms_h)
        H = to_mpo(ampo_h, cutoff=_BUILD_CUTOFF, maxdim=self.mpomaxm)
        EGS = inner(self.wf0, H, self.wf0).real / inner(self.wf0, self.wf0).real
        ampo_h.add(-EGS, "Id", 1)
        Hshift = to_mpo(ampo_h, cutoff=_BUILD_CUTOFF, maxdim=self.mpomaxm)
        A1 = self._mpo(terms_i)
        A2 = self._mpo(terms_j)
        psi1 = self._apply_mpo(A1, self.wf0)
        psi2 = self._apply_mpo(A2, self.wf0)
        psi1 = _strip_bond_padding(psi1)
        norm0 = np.sqrt(inner(psi1, psi1))
        herm = mpo_is_hermitian(Hshift)  # once, not per step; see tdvp_step
        nexpand = (START_GSE_STEPS if
                   self._start_takes_expansion(terms_h, psi1, self.maxm) else 0)
        correlator = []
        for it in range(nt):
            # measure before evolving, see quench_tdvp()
            correlator.append(inner(psi2, psi1))
            if it < nexpand:
                psi1 = self._expand_start(Hshift, psi1, "TDVP_CBE")
            psi1 = self._cbe_step(psi1, Hshift, dt, hermitian=herm)
            psi1.normalize()
            psi1 = psi1 * norm0
        return correlator, psi1

    def evolve_and_measure_tdvp_cbe(self, terms_h, terms_op, wf, nt, dt):
        """CBE counterpart of evolve_and_measure_tdvp(): `wf` is copied
        (the step mutates its input) and the norm is put back after every
        step, since the SVD that trims each bond discards weight.

        The start takes the expansion of quench_tdvp() before each of the
        first START_GSE_STEPS steps, here, after the strip of its padding:
        the strip drops exactly-zero singular values, so an expansion made
        before the call was removed, and evolve_and_measure from
        Cdag_0|GS> of a Hubbard chain stayed at its start, 0.17 off on 4
        sites and 0.20 on 6 (2026-12-18b audit, the open lead of
        2026-12-13)."""
        from ..timedependent import START_GSE_STEPS
        self._check_wf_sites(wf, "evolve_and_measure_tdvp_cbe")
        H = self._mpo(terms_h)
        A = self._mpo(terms_op)
        psi = _strip_bond_padding(wf.copy())
        norm0 = np.sqrt(abs(inner(psi, psi)))
        herm = mpo_is_hermitian(H)  # once, not per step; see tdvp_step
        nexpand = (START_GSE_STEPS if
                   self._start_takes_expansion(terms_h, psi, self.maxm) else 0)
        if nexpand:
            K = self._minus_energy(terms_h, H, psi)
        correlator = []
        for it in range(nt):
            correlator.append(inner(psi, A, psi))
            if it < nexpand:
                psi = self._expand_start(K, psi, "TDVP_CBE")
            psi = self._cbe_step(psi, H, dt, hermitian=herm)
            psi = _renormalized(psi, norm0)
        return correlator, psi

    def quench_tebd(self, terms_h, terms_i, terms_j, nt, dt):
        """TEBD counterpart of quench_tdvp() above: identical setup/
        measurement, but each per-step evolution is a 2nd-order Trotter
        TEBD step (tebd.py's TEBDEvolver, gates built once up front) in
        place of TDVP's per-step Krylov exponentiation -- only valid for
        a strictly nearest-neighbor terms_h (TEBDEvolver/
        bond_hamiltonians() raise NotImplementedError otherwise). Folds
        the same ground-energy shift into the Hamiltonian passed to
        TEBDEvolver as quench_tdvp() applies to Hshift, for the same
        reason (removing the state's own e^{-i*EGS*t} global phase)."""
        if self.wf0 is None:
            self.gs_energy()
        ampo_h = self._ampo(terms_h)
        H = to_mpo(ampo_h, cutoff=_BUILD_CUTOFF, maxdim=self.mpomaxm)
        EGS = inner(self.wf0, H, self.wf0).real / inner(self.wf0, self.wf0).real
        terms_shifted = list(terms_h) + [(-EGS, [("Id", 1)])]
        evolver = _TEBDEvolver(self.sites, terms_shifted, dt, cutoff=self.cutoff, maxdim=self.maxm)
        A1 = self._mpo(terms_i)
        A2 = self._mpo(terms_j)
        psi1 = self._apply_mpo(A1, self.wf0)
        psi2 = self._apply_mpo(A2, self.wf0)
        norm0 = np.sqrt(inner(psi1, psi1))
        correlator = []
        for _ in range(nt):
            # Measure before evolving -- see quench()'s own comment.
            correlator.append(inner(psi2, psi1))
            psi1 = evolver.step(psi1)
            psi1.normalize()
            psi1 = psi1 * norm0
        return correlator, psi1

    def evolve_and_measure_tebd(self, terms_h, terms_op, wf, nt, dt):
        """TEBD counterpart of evolve_and_measure_tdvp() above -- see
        quench_tebd()'s docstring and evolve_and_measure_tdvp()'s own
        docstring for why `wf` is copied here too (TEBDEvolver.step()
        mutates its input in place, same as _tdvp_step_fn), and for why
        the state is put back to `wf`'s own norm after every step (the
        TEBD truncation loses norm exactly as two-site TDVP's does; on the
        12-site Neel quench at maxm=8, <psi|psi> reached 0.970 by t=5)."""
        self._check_wf_sites(wf, "evolve_and_measure_tebd")
        evolver = _TEBDEvolver(self.sites, terms_h, dt, cutoff=self.cutoff, maxdim=self.maxm)
        A = self._mpo(terms_op)
        psi = wf.copy()
        norm0 = np.sqrt(abs(inner(psi, psi)))
        correlator = []
        for _ in range(nt):
            # Measure before evolving -- see quench()'s own comment.
            correlator.append(inner(psi, A, psi))
            psi = evolver.step(psi)
            psi = _renormalized(psi, norm0)
        return correlator, psi

    def cvm_dynamical_correlator(self, terms_i, terms_j, omega, eta, energy, tol, max_it):
        if self.wf0 is None:
            raise RuntimeError("Chain.cvm_dynamical_correlator called before gs_energy")
        S1 = self._mpo(terms_i)
        S2 = self._mpo(terms_j)
        z = complex(omega + energy, eta)
        ampo = AutoMPO(self.sites)
        ampo.add(z, "Id", 1)
        zId = to_mpo(ampo, cutoff=_BUILD_CUTOFF, maxdim=self.mpomaxm)
        A = mps_sum(zId, self.H * (-1.0), cutoff=self.cutoff, maxdim=self.maxm)
        b = self._apply_mpo(S2, self.wf0)
        x = self._bicstab(A, b, tol, max_it)
        G = inner(self.wf0, S1, x)
        return -G.imag / np.pi

    def ddmrg_correction_vector(self, terms_i, terms_j, omega, eta, energy,
                                maxdim, nsweeps, x0=None, local_maxiter=200):
        """Correction-vector dynamical correlator by variational sweeping
        (ddmrg.py) rather than by cvm.py's global conjugate gradient.

        Returns (value, x, sweeps): the spectral weight -W_min/(pi*eta),
        the converged correction vector -- so a caller sweeping a
        frequency window can seed the next point with it (see
        ddmrg.correction_vector's note on why warm-starting is safe here
        and is not for the global CG) -- and one record per sweep (W, local
        solves, those at `local_maxiter`, those with negative curvature,
        the smallest curvature, the largest residual, matrix-vector
        products, seconds).

        M = (H-c)^2 + eta^2, c = energy + omega, is the operator set
        H H - 2c H + (c^2 + eta^2) (mposet.py): two layers of the
        uncompressed H, H itself, and a number. No MPO of M is formed, so
        M is exact at any size and cutoff and its local action is bounded
        below by eta^2. The right-hand side b = -eta B|GS> is applied
        exactly, without truncation, so that W of any x is not below the
        exact minimum of the functional. cvm.py checks the operator on the
        ground state first (ddmrg_operator_check).

        terms_i/terms_j are the two operators of <GS|A (z-H)^-1 B|GS>;
        this solver requires A = B^dagger and cvm.py checks that before
        calling, but both are taken so the signature matches
        cvm_dynamical_correlator's and so B is built from terms_j exactly
        as that path does."""
        from . import ddmrg
        if self.wf0 is None:
            raise RuntimeError("Chain.ddmrg_correction_vector called before gs_energy")
        c = energy + omega
        M = self._ddmrg_operator_set().with_coefficients(
            [1.0, -2.0*c], c*c + eta*eta)
        S2 = self._mpo(terms_j)
        b = applyMPO(S2, self.wf0, cutoff=0.0, maxdim=10**9, method="exact")
        b.noPrime("Site")
        b = b * (-eta)
        x, W, sweeps = ddmrg.correction_vector(
            M, b, maxdim, nsweeps, self.cutoff, x0=x0,
            local_maxiter=int(local_maxiter))
        return -W / (np.pi * eta), x, sweeps

    def _ddmrg_operator_set(self):
        """The terms H H and H of the operator set, built once per H; the
        numbers -2c and c^2 + eta^2 are set per frequency."""
        from .mposet import OperatorSet
        cached = getattr(self, "_ddmrg_opset_cache", None)
        if cached is None or cached[0] is not self.H:
            op = OperatorSet([(1.0, [self.H, self.H]), (1.0, [self.H])])
            self._ddmrg_opset_cache = (self.H, op)
        return self._ddmrg_opset_cache[1]

    def ddmrg_operator_check(self):
        """The two numbers the operator (H-c)^2 + eta^2 of the variational
        correction vector rests on, on the normalized ground state, from
        the operator set and from H applied without truncation:
        (<H H> set, <H> set, ||H gs||^2 exact, <H> exact). cvm.py turns
        them into <GS|M|GS> and its exact value at every frequency, and
        raises when they differ (cvm._check_ddmrg_operator)."""
        if self.wf0 is None:
            raise RuntimeError("Chain.ddmrg_operator_check called before gs_energy")
        wf = self.wf0
        n0 = float(np.real(inner(wf, wf)))
        hw = applyMPO(self.H, wf, cutoff=0.0, maxdim=10**9, method="exact")
        hw.noPrime("Site")
        vals, _ = self._ddmrg_operator_set().term_matrix_elements(wf, wf)
        return (float(np.real(vals[0])) / n0, float(np.real(vals[1])) / n0,
                float(np.real(inner(hw, hw))) / n0,
                float(np.real(inner(wf, hw))) / n0)

    # -- the operator set (mposet.py), the same surface as v3 ------------
    def hamiltonian_mpo(self):
        """The Hamiltonian MPO, the one the session solves with."""
        if self.H is None:
            raise RuntimeError("Chain.hamiltonian_mpo called before set_hamiltonian")
        return self.H

    def operator_set_matrix_element(self, terms, scalar, a, b):
        """<a|O|b> for O = sum_k coef_k (W_k^(n) ... W_k^(1)) + scalar, the
        terms given as [(coef, [MPO, ...]), ...], the first MPO of a list
        acting first, with nothing compressed (mposet.OperatorSet)."""
        from .mposet import OperatorSet
        return complex(OperatorSet(terms, scalar).matrix_element(a, b))

    def apply_inverse(self, terms, wf, tol, max_it):
        A = self._mpo(terms)
        return self._bicstab(A, wf, tol, max_it)

    def apply_inverse_sweep(self, terms, wf, tol, nsweeps):
        """A^-1 wf by two-site sweeps with local GMRES (implicit.py's
        linear_solve), truncated to this chain's cutoff/maxm, stopping once
        ||A x - wf|| <= tol or after nsweeps sweeps. Returns
        (x, residual history). The start wf takes one expansion before the
        sweeps when a term of A skips a site and a bond of wf is below
        full (_start_takes_expansion): from Cdag_0|GS> of a Hubbard chain
        the sweeps never opened its first bond, and <b|x> of z - H was
        0.76 off on 4 sites (2026-12-18b audit)."""
        from .implicit import linear_solve
        self._reject_sector("apply_inverse_sweep")
        A = self._mpo(terms)

        def expand(x):
            if not self._start_takes_expansion(terms, x, self.maxm):
                return x
            return self._expand_start(A, x, "applyinverse")

        K = []

        def widen(x):
            if not K:
                K.append(self._minus_energy(terms, A, wf))
            return self._expand_start(K[0], x, "applyinverse")
        x, history = linear_solve(wf, A, self.cutoff, self.maxm, float(tol),
                                  nsweeps=int(nsweeps),
                                  sketch=self._takes_sketch(), expand=expand,
                                  widen=widen)
        return x, history

    def resolvent_correlator(self, terms_h, terms_b, terms_a, wf, zs, maxdim,
                             nsweeps, tol, hermitian, monitor="imag"):
        """The resolvent elements G(z) = <a|(z - H)^-1|b> at every z of zs,
        b = B wf and a = A^dagger wf applied exactly (nothing truncated),
        by the two-site sweeps of resolvent.py at bond dimension maxdim
        and this chain's cutoff. terms_a are the terms of A^dagger, or
        None when A^dagger = B, and then a is b. H is built from terms_h.
        hermitian=True takes Lanczos for the local solves (H must be
        Hermitian), else GMRES. nsweeps is the cap on the sweeps and tol
        the relative tolerance whose tenth ends them (resolvent.py). The
        solve at z starts from the solution at the z before it when the
        two are neighbours (resolvent.warm_neighbour) and that solution
        passed its certificate (resolvent.certified), else from b; a warm
        solve that ends uncertified is done again from b, so a number
        that is not certified is the one of a cold start. Returns one
        record per z (resolvent.resolvent_solve), whose "redo_solves",
        "redo_at_cap", "redo_matvecs" and "redo_seconds" are the cost of
        the warm solve that was dropped, 0 where there was none.

        A cold start takes one expansion after its canonicalization when a
        term of H skips a site and a bond of the start is below maxdim or
        the local space (_start_takes_expansion): the sweeps from
        Cdag_0|GS> of a Hubbard chain never opened its first bond, and the
        spectral function of the end orbital was 0.54 of its peak off on 4
        sites and 0.78 on 6 (2026-12-18b audit)."""
        from .resolvent import certified, resolvent_solve, warm_neighbour
        self._reject_sector("resolvent_correlator")
        H = self._mpo(terms_h)

        K = []  # every cold start is the same state, so one operator

        def widen(y):
            if not K:
                K.append(self._minus_energy(terms_h, H, b))
            return self._expand_start(K[0], y, "the resolvent sweeps")

        def expand(y):
            if not self._start_takes_expansion(terms_h, y, maxdim):
                return y
            return widen(y)

        def exact(terms):
            out = applyMPO(self._mpo(terms), wf, cutoff=0.0, maxdim=10**9,
                           method="exact")
            out.noPrime("Site")
            return out
        b = exact(terms_b)
        a = b if terms_a is None else exact(terms_a)
        def solve(z, y0):
            return resolvent_solve(H, b, a, complex(z), int(maxdim),
                                   self.cutoff, int(nsweeps), float(tol),
                                   bool(hermitian), monitor=monitor, y0=y0,
                                   expand=expand, charges=charges,
                                   cache=cache, widen=widen)
        from .blocks import PlainCharges
        charges = PlainCharges(self.sites, terms_h, self._site_charges())
        cache = {}  # the block forms of H and b
        out = []
        y, z_prev = None, None
        for z in zs:
            warm = (warm_neighbour(z_prev, z) and
                    certified(out[-1], float(tol)))
            y, rec = solve(z, y if warm else None)
            if warm and not certified(rec, float(tol)):
                dropped = rec
                y, rec = solve(z, None)
                # the warm solve was paid for: its cost stays in the record
                for key in ("solves", "at_cap", "matvecs", "seconds"):
                    rec["redo_" + key] = sum(dropped[key])
            z_prev = z
            out.append(rec)
        return out

    # -- one-sweep measurements ------------------------------------------
    #
    # The walk of ITensorMPS.jl's expect and correlation_matrix(psi, A, B)
    # (ITensorMPS.jl 0.4.2, src/mps.jl), an environment to the right of
    # each site i for the pairs (i, j), with the closing site of a pair
    # built once for every i (sweep_values, which v3sweep.py shares).
    # Nothing builds an MPO, so a profile costs a few folds per site
    # instead of n MPO builds and n contractions of the whole chain. The
    # Jordan-Wigner convention is that of the per-term path, AutoMPO's
    # (autompo.HTerm.add and resolve), so every entry is the
    # inner(wf, MPO, wf) of expect_per_site and correlation_per_pair, the
    # references these are checked against.

    def _sector_key(self, factors):
        codes = tuple(zip(self.sites.site_codes(), self.sites.site_spins()))
        # and which factors share a site: C C is zero on one site and changes
        # the charge on two
        where = [s for _, s in factors]
        return tuple((x, codes[s - 1], where.index(s)) for x, s in factors)

    def conserves_sector(self, factors):
        """True when the product term `factors` ([(name, 1-based site),
        ...]) conserves the chain's sector by sector.sector_terms, the
        check of the per-term path. Always True outside a sector."""
        if not self.sector:
            return True
        try:
            self._check_sweep_sector([factors])
        except ValueError:
            return False
        return True

    def _check_sweep_sector(self, terms):
        """Raise the ValueError of the per-term path (_ampo) for the first
        product term that does not conserve the sector. Whether a term
        passes depends only on its names and the site types, so one term
        per distinct sequence of names, site types and shared sites is
        checked."""
        if not self.sector:
            return
        done = set()
        for factors in terms:
            key = self._sector_key(factors)
            if key in done:
                continue
            sectortk.sector_terms(self.sites, self.sector,
                                  [(1.0, list(factors))])
            done.add(key)

    def sweep_measure(self, wf, ones=(), twos=(), cells=None):
        """Several one-site profiles and two-point entries of one state in
        one sweep.

        `ones` is a list of (name, sites): <wf|O_s|wf> for each 0-based
        site s. `twos` is a list of (nameA, nameB, pairs): <wf|A_i B_j|wf>
        for each 0-based pair (i, j), any order. A name is a string or a
        tuple of names multiplied on one site. Returns (list of arrays for
        ones, list of arrays for twos), in the order given. Not
        renormalized: these are the raw inner(wf, MPO, wf).

        `cells`, the number of sites of every cell from the left, merges
        neighbouring sites into one (SweepCells). The positions then count
        cells, and an operator is a tuple of (name, offset in the cell).

        Conventions, all those of AutoMPO. A one-site product is the
        product in the written order; on the diagonal i = j of a pair it
        is A then B. For two fermion-odd names (is_fermionic) a pair with
        i < j is (A F)_i F...F B_j, the F of site i acting first, and a
        pair with i > j is -(B F)_j F...F A_i, the sign of exchanging two
        odd operators. Two even names get no string. An odd one-site
        operator, or a pair of one odd and one even name, needs a string
        to the end of the chain and raises ValueError: take those from
        the per-term vev. When B = A^dagger on both sites, the entry i > j
        is conj(<A_j B_i>), from the same walk as the upper entry;
        otherwise it gets its own walk. In a sector every term is checked
        as the per-term path checks it, and an operator that breaks the
        sector raises the same ValueError.

        The walk of one left site and one left operator serves every pair
        that starts there, one fold of O(chi^3 d) per site it crosses, and
        each value is then a sum of chi^2 products (sweep_values). It runs
        on the JAX backend; the site matrices are built on the host and
        only the scalars come back."""
        self._check_wf_sites(wf, "sweep_measure")
        ops = SweepCells(self.sites, cells)
        ones, twos = sweep_requests(ops, ones, twos)
        if self.sector:
            self._check_sweep_sector(
                [ops.site_factors(a, s) for a, where in ones for s in where]
                + [ops.site_factors(a, i) + ops.site_factors(b, j)
                   for a, b, pairs in twos for i, j in pairs])
        out1, out2, _ = sweep_values(
            ops, lambda: _mps_arrays_lpr_device(wf), ones, twos)
        return out1, out2

    def expect_sweep(self, wf, name, sites=None):
        """<wf|O_s|wf> on every 0-based site s of `sites` (all sites by
        default) in one sweep, the algorithm of ITensorMPS.jl's expect.
        `name` is a name or a tuple of names multiplied on one site. Not
        renormalized. See sweep_measure for the conventions;
        expect_per_site is the reference."""
        if sites is None:
            sites = range(self.sites.length())
        return self.sweep_measure(wf, ones=[(name, sites)])[0][0]

    def correlation_sweep(self, wf, nameA, nameB, pairs=None):
        """<wf|A_i B_j|wf> in one sweep, the algorithm of ITensorMPS.jl's
        correlation_matrix(psi, A, B): the full (n, n) matrix, or the
        entries of the 0-based `pairs` as a vector. Not renormalized. See
        sweep_measure for the conventions; correlation_per_pair is the
        reference."""
        if pairs is not None:
            return self.sweep_measure(wf, twos=[(nameA, nameB, pairs)])[1][0]
        n = self.sites.length()
        every = [(i, j) for i in range(n) for j in range(n)]
        vals = self.sweep_measure(wf, twos=[(nameA, nameB, every)])[1][0]
        return vals.reshape(n, n)

    def expect_per_site(self, wf, name, sites=None):
        """<wf|O_s|wf> one MPO per site, the per-term path expect_sweep is
        checked against: AutoMPO, sector check and string included, and a
        fermion-odd name too."""
        names = _op_names(name)
        if sites is None:
            sites = range(self.sites.length())
        out = []
        for s in sites:
            A = self._mpo([(1.0, [(x, int(s) + 1) for x in names])])
            out.append(inner(wf, A, wf))
        return np.array(out, dtype=complex)

    def correlation_per_pair(self, wf, nameA, nameB, pairs=None):
        """<wf|A_i B_j|wf> one MPO per entry, every entry computed, the
        reference correlation_sweep is checked against. The full (n, n)
        matrix, or the entries of the 0-based `pairs`."""
        na, nb = _op_names(nameA), _op_names(nameB)
        n = self.sites.length()
        full = pairs is None
        if full:
            pairs = [(i, j) for i in range(n) for j in range(n)]
        out = []
        for i, j in pairs:
            A = self._mpo([(1.0, [(x, int(i) + 1) for x in na]
                            + [(x, int(j) + 1) for x in nb])])
            out.append(inner(wf, A, wf))
        out = np.array(out, dtype=complex)
        return out.reshape(n, n) if full else out

    def correlation_matrix_sweep(self, wf):
        """<Cdag_i C_j> for every pair by one environment walk per i, the
        algorithm of ITensorMPS.jl's correlation_matrix, as
        correlation_sweep(wf, "Cdag", "C"): the environment carries Cdag_i
        (Cdag F is Cdag on a spinless site), then an F on every site it
        crosses, and each j closes it with C_j on the rest of the chain;
        the lower triangle is the conjugate, since C = Cdag^dagger. About
        n^2/2 one-site folds against the n^2/2 MPO builds and full
        contractions of correlation_matrix_per_pair, the reference it is
        checked against. Not renormalized: <wf|O|wf>, as there. It runs on
        the JAX backend; only the scalars come to the host. In a sector an
        entry that changes the charge (Cdag_up C_dn at fixed Sz) is zero and
        is not swept."""
        n = self.sites.length()
        kept, pairs = {}, []  # one check per kind of pair
        for i in range(n):
            for j in range(n):
                factors = [("Cdag", i + 1), ("C", j + 1)]
                key = self._sector_key(factors) if self.sector else ()
                if key not in kept:
                    kept[key] = self.conserves_sector(factors)
                if kept[key]:
                    pairs.append((i, j))
        if len(pairs) == n*n:
            return self.correlation_sweep(wf, "Cdag", "C")
        out = np.zeros((n, n), dtype=complex)
        out[tuple(np.array(pairs).T)] = self.correlation_sweep(
            wf, "Cdag", "C", pairs=pairs)
        return out

    def correlation_matrix(self, wf):
        """<Cdag_i C_j> for every pair, by correlation_matrix_sweep."""
        return self.correlation_matrix_sweep(wf)

    def correlation_matrix_per_pair(self, wf):
        """<Cdag_i C_j> for every pair, one MPO per pair: the reference
        correlation_matrix_sweep is checked against
        (tests/test_pyitensor_correlation_matrix_sweep.py), and the method
        correlation_matrix used before 2026-11-15, 39 times slower at 32
        sites."""
        n = self.sites.length()
        out = np.zeros((n, n), dtype=complex)
        for i in range(n):
            for j in range(i, n):
                ampo = AutoMPO(self.sites)
                ampo.add(1.0, "Cdag", i + 1, "C", j + 1)
                op = to_mpo(ampo, cutoff=_BUILD_CUTOFF, maxdim=self.mpomaxm)
                c = inner(wf, op, wf)
                out[i, j] = c
                out[j, i] = np.conj(c)
        return out

    def four_correlation_tensor(self, wf, accelerate=True):
        n = self.sites.length()
        return self._four_point_per_tuple(
            wf, n, lambda m: ("Cdag", m + 1), lambda m: ("C", m + 1),
            accelerate)

    def four_correlation_tensor_spinful(self, wf, accelerate=True):
        """<Cdag_i C_j Cdag_k C_l> over the 2n flat modes of n native
        spinful (Electron) sites, mode 2*s up and 2*s+1 down on site s:
        one MPO per tuple of the flavor-resolved names, whose Jordan-Wigner
        string AutoMPO threads, as Chain::four_correlation_tensor_spinful
        does on itensor_version=3 (mpscpp3/chain_session.h)."""
        n = 2 * self.sites.length()
        return self._four_point_per_tuple(
            wf, n,
            lambda m: ("Cdagup" if m % 2 == 0 else "Cdagdn", m // 2 + 1),
            lambda m: ("Cup" if m % 2 == 0 else "Cdn", m // 2 + 1),
            accelerate)

    def _four_point_per_tuple(self, wf, n, cdag, c_of, accelerate):
        """The four-point tensor of n modes, one exact MPO per tuple;
        cdag(m)/c_of(m) give the (name, site_1based) of mode m."""
        out = np.zeros((n, n, n, n), dtype=complex)
        for i in range(n):
            for j in range(n):
                for k in range(n):
                    for l in range(n):
                        current, conj_idx = (i, j, k, l), (l, k, j, i)
                        if accelerate and current > conj_idx:
                            continue
                        ampo = AutoMPO(self.sites)
                        ampo.add(1.0, *cdag(i), *c_of(j), *cdag(k), *c_of(l))
                        op = to_mpo(ampo, cutoff=_BUILD_CUTOFF, maxdim=self.mpomaxm)
                        c = inner(wf, op, wf)
                        out[i, j, k, l] = c
                        if current != conj_idx or not accelerate:
                            out[l, k, j, i] = np.conj(c)
        return out

    def four_correlation_tensor_sweep(self, wf, accelerate=True):
        """Single-sweep, environment-reuse four-point correlator tensor
        <Cdag_i C_j Cdag_k C_l> -- a close port of
        Chain::four_correlation_tensor_sweep (mpscpp3/chain_session.h; see
        its docstring for the full algorithm and the derivation of the
        sign table in _four_pt_perm_table() above), so itensor_version=
        "python" gets the same speedup over four_correlation_tensor()'s
        independent per-tuple AutoMPO builds that itensor_version=3 does.

        Only the pairwise-distinct-index entries go through the fast
        sweep. The remaining repeated-index entries -- there are O(n^3) of
        them, but each is a *local* operator on at most 3 distinct sites --
        are folded directly by `_four_pt_fill_repeated`. They used to fall
        back to four_correlation_tensor()'s per-tuple AutoMPO method, as
        the C++ version still does; that was measured at 96% of this
        method's total runtime at n=12, so "subdominant" (as this docstring
        used to call it) was exactly backwards.

        The "prime the bra's Link tags" trick chain_session.h uses to keep
        a self-overlap's bra and ket legs from colliding doesn't apply
        here (this engine never primes Link indices for that purpose, see
        mpsalgebra.py's inner()) -- instead, following inner()'s own
        convention, the bra side is built once per outer site 'a' via
        _fresh_link_copy(psi) (freshly relabeled Link indices, physical
        indices untouched), and the running environment carries one leg
        from the *ket*'s own (unrelabeled) links and one from this fresh
        bra copy's links.

        `accelerate` only gates the repeated-index entries, unlike
        four_correlation_tensor()'s own accelerate,
        which skips ~half of the *dominant* per-tuple AutoMPO builds via
        conjugate-pair symmetry. The pairwise-distinct fast-sweep body's
        dominant cost (the shared environment sweep, and the six
        per-pattern scalar() evaluations) is paid once regardless of how
        many output entries a given leaf value gets scattered into, so
        there is no equivalent saving to skip there -- don't expect
        accelerate=True to give the same speedup here it gives
        four_correlation_tensor().
        """
        n = self.sites.length()
        out = np.zeros((n, n, n, n), dtype=complex)

        # Deliberately NOT renormalized: four_correlation_tensor() computes
        # the raw inner(wf,op,wf) with no enforced normalization, and the
        # repeated-index fallback loop below calls inner(wf,...) on this
        # same, unmodified wf -- both must agree on that convention, or the
        # two halves of one output tensor would carry different,
        # inconsistent overall scales for any non-unit-norm wf (an earlier
        # version of this method normalized psi here, mirroring
        # chain_session.h's reduced_dm() convention, which is harmless for
        # an already-unit-norm ground state but silently mis-scaled the
        # pairwise-distinct entries against the repeated-index fallback for
        # any wf that wasn't already unit-normalized, e.g. wf*c). psi is
        # still copied (not aliased) because position() mutates its gauge
        # in place.
        psi = wf.copy()

        def apply_local(T, site, name):
            if name is None:
                return T
            return noPrime(T * self.sites.op(name, site), "Site")

        def fold(E, bra_tensors, site, apply_f, opname):
            T = psi.A(site)
            if apply_f:
                T = apply_local(T, site, "F")
            T = apply_local(T, site, opname)
            piece = dag(bra_tensors[site - 1])
            pieces = [p for p in (E, T, piece) if p is not None]
            return contract_many(pieces)

        for ai in range(0, n - 3):
            a = ai + 1
            psi.position(a)
            bra_tensors = _fresh_link_copy(psi)
            lbase = None
            if a > 1:
                ket_link = commonIndex(psi.A(a - 1), psi.A(a))
                bra_link = commonIndex(bra_tensors[a - 2], bra_tensors[a - 1])
                lbase = delta(ket_link, bra_link)
            for opa_i in range(2):
                opa = "Cdag" if opa_i == 0 else "C"
                la = fold(lbase, bra_tensors, a, False, opa)
                lab_running = la
                for bi in range(ai + 1, n - 2):
                    b = bi + 1
                    if bi > ai + 1:  # gap (a,b): 1 op so far -> F
                        lab_running = fold(lab_running, bra_tensors, b - 1, True, None)
                    for opb_i in range(2):
                        opb = "Cdag" if opb_i == 0 else "C"
                        lab = fold(lab_running, bra_tensors, b, False, opb)
                        labc_running = lab
                        for ci in range(bi + 1, n - 1):
                            c = ci + 1
                            if ci > bi + 1:  # gap (b,c): 2 ops -> no F
                                labc_running = fold(labc_running, bra_tensors, c - 1, False, None)
                            for opc_i in range(2):
                                opc = "Cdag" if opc_i == 0 else "C"
                                labc = fold(labc_running, bra_tensors, c, False, opc)
                                labcd_running = labc
                                for di in range(ci + 1, n):
                                    d = di + 1
                                    if di > ci + 1:  # gap (c,d): 3 ops -> F
                                        labcd_running = fold(labcd_running, bra_tensors, d - 1, True, None)
                                    for opd_i in range(2):
                                        mask = ((1 if opa_i == 0 else 0) | (2 if opb_i == 0 else 0) |
                                                (4 if opc_i == 0 else 0) | (8 if opd_i == 0 else 0))
                                        if bin(mask).count("1") != 2:
                                            continue  # not a Cdag,C,Cdag,C pattern
                                        opd = "Cdag" if opd_i == 0 else "C"
                                        labcd = fold(labcd_running, bra_tensors, d, False, opd)
                                        if d < n:
                                            ket_link = commonIndex(psi.A(d), psi.A(d + 1))
                                            bra_link = commonIndex(bra_tensors[d - 1], bra_tensors[d])
                                            labcd = labcd * delta(ket_link, bra_link)
                                        val = labcd.scalar()
                                        pos = (a - 1, b - 1, c - 1, d - 1)
                                        for (pmask, ir, jr, kr, lr, sign) in _four_pt_perm_table():
                                            if pmask != mask:
                                                continue
                                            i, j, k, l = pos[ir], pos[jr], pos[kr], pos[lr]
                                            out[i, j, k, l] = sign * val

        # Repeated-index entries (not covered by the sweep above). These
        # used to go through the same per-tuple AutoMPO+to_mpo+inner method
        # as four_correlation_tensor(), described as "subdominant" because
        # there are O(n^3) of them against the sweep's O(n^4). Measured,
        # that reasoning was exactly backwards: fewer tuples times a far
        # more expensive per-tuple cost dominated everything. At n=12 the
        # fallback was 96% of the total runtime (24.2s of 25.3s: 4500
        # to_mpo builds at 15.9s plus 4500 full-chain inner products at
        # 8.4s), against 1.1s for the actual sweep.
        #
        # Each of these operators is a product of four Cdag/C factors on at
        # most 3 distinct sites, i.e. a *local* operator -- there is no need
        # to compile an MPO over the whole chain and sweep it. Resolve it to
        # per-site matrices once (Jordan-Wigner threading included) and fold
        # it directly, over [mn,mx] only, with the same mixed-canonical
        # shortcut the sweep body uses at its two ends.
        self._four_pt_fill_repeated(out, psi, n, accelerate)
        return out

    def _four_pt_fill_repeated(self, out, psi, n, accelerate):
        """Fill `out`'s repeated-index entries by local operator folds.

        Two subtleties, both load-bearing:

        * `HTerm.resolve()` supplies the per-site matrices *and* the JW F
          strings, but drops the fermionic sign for reordering operators
          across different sites -- see `_four_pt_site_sort_sign`, which
          supplies it. Getting this wrong flips the sign of entries like
          (i,j,k,l)=(0,0,2,1) with no other symptom.
        * The fold must stay the *raw* <wf|Op|wf>, matching the sweep half
          of this same tensor (see the "deliberately NOT renormalized"
          comment above). `position()` is a gauge transformation and
          preserves it, so folding against the already-positioned `psi` is
          consistent -- verified on a deliberately non-unit-norm wf, the
          case the earlier normalization bug was found with.

        Work is grouped by the tuple's minimum site so one `position()` call
        serves every tuple starting there.

        The fold runs on plain NumPy arrays rather than ITensor objects.
        That is not premature: with the operator content resolved, every
        shape and axis order here is already known, so routing each step
        through `ITensor.__mul__` only pays for Index matching that answers a
        question we have the answer to. Profiled at n=12, the ITensor form
        spent ~80% of its time in `mul_plan`/`_pairwise_result_size`/
        `Index.__hash__` rather than in arithmetic. It also drops the
        `_fresh_link_copy` bra entirely -- a self-overlap's bra is just
        `conj()` of the same array, and the Link-identity collision that copy
        exists to avoid cannot arise when the contraction is positional."""
        from .sites.base import is_fermionic
        by_min = {}
        for (i, j, k, l) in _four_pt_repeated_tuples(n):
            if accelerate and (i, j, k, l) > (l, k, j, i):
                continue
            by_min.setdefault(min(i, j, k, l), []).append((i, j, k, l))

        # per-site operator matrices are fixed for the whole run
        mats = {}

        def site_matrix(site, name):
            key = (site, name)
            if key not in mats:
                mats[key] = self.sites.site_type(site).matrix(name)
            return mats[key]

        for mn0 in sorted(by_min):
            mn = mn0 + 1  # 1-based
            psi.position(mn)
            arrays = _mps_arrays_lpr(psi)   # (chi_l, d, chi_r) per site
            for (i, j, k, l) in by_min[mn0]:
                mx = max(i, j, k, l) + 1
                by_site = {}
                for nm, site in (("Cdag", i + 1), ("C", j + 1),
                                  ("Cdag", k + 1), ("C", l + 1)):
                    by_site.setdefault(site, []).append(nm)
                E = np.eye(arrays[mn - 1].shape[0], dtype=complex)
                carry = False
                for site in range(mn, mx + 1):
                    names = by_site.get(site)
                    if names is None:
                        mat = site_matrix(site, "F") if carry else None
                    else:
                        odd = sum(1 for nm in names if is_fermionic(nm)) % 2 == 1
                        mat = site_matrix(site, names[0])
                        for nm in names[1:]:
                            mat = site_matrix(site, nm) @ mat
                        if carry != odd:
                            mat = site_matrix(site, "F") @ mat
                        carry = carry != odd
                    A = arrays[site - 1]
                    # tensordot, not einsum: at these sizes np.einsum's
                    # `optimize=True` re-derives a contraction path on every
                    # call and costs more than the contraction itself (it
                    # made this loop measurably slower than the ITensor form
                    # it replaced), while `optimize=False` falls back to a
                    # slow C loop for 3-operand contractions.
                    if mat is not None:
                        A_op = np.tensordot(A, mat, axes=([1], [0]))   # (l,r,o)
                        A_op = np.ascontiguousarray(A_op.transpose(0, 2, 1))
                    else:
                        A_op = A
                    X = np.tensordot(E, A_op, axes=([0], [0]))         # (L,p,r)
                    E = np.tensordot(X, np.conj(A), axes=([0, 1], [0, 1]))  # (r,R)
                val = _four_pt_site_sort_sign((i, j, k, l)) * complex(np.trace(E))
                out[i, j, k, l] = val
                if (i, j, k, l) != (l, k, j, i) or not accelerate:
                    out[l, k, j, i] = np.conj(val)

    def four_correlation_tensor_fold(self, wf, cdag_ops, c_ops, accelerate=True):
        """<Cdag_i C_j Cdag_k C_l> for flat fermionic *modes*, by local
        operator folds -- no MPO is built for any tuple.

        `cdag_ops`/`c_ops` are one `(operator_name, site_1based)` pair per
        mode, so this covers both a spinless chain (mode == site, names
        "Cdag"/"C") and a native spinful one (two modes per site, names
        "Cdagup"/"Cup"/"Cdagdn"/"Cdn" on an ElectronSite). Nothing here is
        flavor-aware beyond those names: Jordan-Wigner threading and
        same-site composition come from the site type's own operator
        matrices and "F", exactly as `autompo.HTerm.resolve()` derives them,
        and the cross-site reordering sign from
        `_four_pt_site_sort_sign` (which `resolve()` does not supply --
        see its docstring).

        This exists because the only tensor available for native spinful
        sites was `ctmode="explicit"`, which builds an MPO and sweeps the
        whole chain per tuple; profiled at 4 sites, 55% of its time was in
        `to_mpo` and 38% in `inner`, i.e. 93% doing work a local operator
        does not need. Unlike `four_correlation_tensor_sweep` this does not
        reuse environments *across* tuples, so it is O(n_modes^4 * n_sites)
        rather than O(n_modes^4); it is a large constant-factor win over
        building an MPO per tuple, not an asymptotic one."""
        from .sites.base import is_fermionic
        nm = len(c_ops)
        if len(cdag_ops) != nm:
            raise ValueError("four_correlation_tensor_fold: cdag_ops and "
                              "c_ops must describe the same modes")
        out = np.zeros((nm, nm, nm, nm), dtype=complex)
        n = self.sites.length()
        psi = wf.copy()
        mats = {}

        def site_matrix(site, name):
            key = (site, name)
            if key not in mats:
                mats[key] = self.sites.site_type(site).matrix(name)
            return mats[key]

        by_min = {}
        for i in range(nm):
            for j in range(nm):
                for k in range(nm):
                    for l in range(nm):
                        if accelerate and (i, j, k, l) > (l, k, j, i):
                            continue
                        sites4 = (cdag_ops[i][1], c_ops[j][1],
                                  cdag_ops[k][1], c_ops[l][1])
                        by_min.setdefault(min(sites4), []).append((i, j, k, l))

        for mn in sorted(by_min):
            psi.position(mn)
            arrays = _mps_arrays_lpr(psi)
            for (i, j, k, l) in by_min[mn]:
                factors = [cdag_ops[i], c_ops[j], cdag_ops[k], c_ops[l]]
                site_list = [f[1] for f in factors]
                mx = max(site_list)
                by_site = {}
                for name, site in factors:
                    by_site.setdefault(site, []).append(name)
                E = np.eye(arrays[mn - 1].shape[0], dtype=complex)
                carry = False
                for site in range(mn, mx + 1):
                    names = by_site.get(site)
                    if names is None:
                        mat = site_matrix(site, "F") if carry else None
                    else:
                        odd = sum(1 for x in names if is_fermionic(x)) % 2 == 1
                        mat = site_matrix(site, names[0])
                        for x in names[1:]:
                            mat = site_matrix(site, x) @ mat
                        if carry != odd:
                            mat = site_matrix(site, "F") @ mat
                        carry = carry != odd
                    A = arrays[site - 1]
                    if mat is not None:
                        A_op = np.tensordot(A, mat, axes=([1], [0]))
                        A_op = np.ascontiguousarray(A_op.transpose(0, 2, 1))
                    else:
                        A_op = A
                    X = np.tensordot(E, A_op, axes=([0], [0]))
                    E = np.tensordot(X, np.conj(A), axes=([0, 1], [0, 1]))
                val = _four_pt_site_sort_sign(tuple(site_list)) * complex(np.trace(E))
                out[i, j, k, l] = val
                if (i, j, k, l) != (l, k, j, i) or not accelerate:
                    out[l, k, j, i] = np.conj(val)
        return out

    def four_correlation_tensor_batched(self, wf, cdag_ops, c_ops,
                                        accelerate=True):
        """<Cdag_i C_j Cdag_k C_l> with every transfer contraction batched
        over the site combinations that share it -- see
        `pyitensor/fourpoint.py` for the trie this rests on.

        Same signature and same answer as `four_correlation_tensor_fold`,
        whose conventions it inherits wholesale. `accelerate` is accepted
        and ignored: the conjugate half of the tensor is always skipped
        here, shape by shape rather than tuple by tuple."""
        from .fourpoint import four_correlation_tensor_batched
        return four_correlation_tensor_batched(self, wf, cdag_ops, c_ops)

    def kpm_dynamical_correlator(self, terms_i, terms_j, kpmmaxm, kpm_scale, kpm_accelerate,
                                  kpm_n_scale, delta, kpm_cutoff):
        if not self.have_H:
            raise RuntimeError("Chain.kpm_dynamical_correlator called before set_hamiltonian")
        if self.wf0 is None:
            self.gs_energy()
        if self.kpm_energy_truncate:
            scaled_H, emin, emax, scale = self._scaled_hamiltonian_gs_anchored(kpm_scale)
        else:
            scaled_H, emin, emax, scale = self._scaled_hamiltonian(kpm_scale, delta)
        # The calibrated moment count every KPM route in this codebase
        # shares (algebra/kpm.py::polynomials_for_broadening): 1/scale is
        # the physical half-width of the interval the spectrum was
        # rescaled onto, and delta is the same broadening the resolvent
        # submodes give it, FWHM = 2*delta at the band centre. It used to
        # be round((emax-emin)/delta)*kpm_n_scale, which came out at about
        # 1.6*delta instead.
        from ..algebra.kpm import polynomials_for_broadening
        n = polynomials_for_broadening(1.0/scale,delta,n_scale=kpm_n_scale)
        # A pair of equal operators (an autocorrelator) is built and applied
        # once: the second build and apply gave the same arrays bit for bit,
        # and the check of the accelerated recursion then needs no MPS sum.
        same_ops = KPM_FAST and _same_terms(terms_i, terms_j)
        m1 = self._mpo(terms_i)
        m2 = m1 if same_ops else self._mpo(terms_j)
        wf = self.wf0
        # float64 when H, both operators and the state are real, as in
        # gs_energy, in a sector too (the projection of _kpm_moments keeps a
        # real vector real); the moments come back as Python complex either way
        real = False
        if REAL_ARITHMETIC:
            with _bk.real_arithmetic():
                rm1 = _real_mpo(m1)
                parts = [_real_mpo(scaled_H), rm1, rm1 if same_ops else _real_mpo(m2),
                         real_copy(self.wf0)]
            if all(p is not None for p in parts):
                scaled_H, m1, m2, wf = parts
                real = True
        with _bk.real_arithmetic(real):
            psi1 = self._apply_mpo_with(m1, wf, kpm_cutoff, kpmmaxm)
            psi2 = psi1 if same_ops else self._apply_mpo_with(m2, wf, kpm_cutoff, kpmmaxm)
            moments = self._kpm_moments(scaled_H, psi1, psi2, n, kpmmaxm,
                                        kpm_cutoff, kpm_accelerate)
        return moments, emin, emax, scale, n

    def general_kpm(self, terms_x, wfa, wfb, kpmmaxm, kpm_accelerate, num_polynomials, kpm_cutoff,
                    sector=None):
        """Chebyshev moments <wfb|T_k(X)|wfa> of the operator X of terms_x.
        sector: the sector the recursion runs in, a list of (name, target)
        pairs; None takes the chain's own (none outside a sector). Every
        Chebyshev vector is projected on it (_kpm_moments). A pair of
        states of sector q+dq, from apply_charged_terms, passes that
        sector, with X a scaled H that conserves the charge."""
        m = self._mpo(terms_x)
        # float64 when X and both states are real, as in
        # kpm_dynamical_correlator
        real = False
        if REAL_ARITHMETIC:
            with _bk.real_arithmetic():
                a = real_copy(wfa)
                b = a if wfb is wfa or a is None else real_copy(wfb)
                rm = None if a is None or b is None else _real_mpo(m)
            if rm is not None:
                m, wfa, wfb, real = rm, a, b, True
        with _bk.real_arithmetic(real):
            return self._kpm_moments(m, wfa, wfb, num_polynomials, kpmmaxm,
                                     kpm_cutoff, kpm_accelerate, sector=sector)

    def apply_charged_terms(self, terms, wf, maxm, cutoff, sector):
        """terms|wf> for an operator that changes the conserved charge by
        dq, projected on the target sector q+dq: the "python" primitive of
        KPM in a sector for a charged pair (docs/kpm_cross_sector_plan.md).

        terms is a to_terms() list that the caller normalized with
        sector.combine_terms(sector.expand_xy_terms(...)); every term must
        carry the charge target - q, which is checked here, term by term,
        since a term of another charge would be projected away silently.
        sector is the target as a list of (name, target) pairs. The MPO
        is built without the sector check of _ampo, which every other
        operator of the chain keeps (vev and the Hamiltonian still refuse
        a charged operator), applied at maxm and cutoff by the
        density-matrix apply, and the result is projected on the target
        sector by its grading (Grading.project: no rescale of the norm,
        so <out|out> = <wf|B^dag B|wf> up to the truncation). A result
        with no weight in the target, B|wf> = 0, comes back as a state of
        zero norm."""
        grading = self._grading_for(sector)
        self._check_wf_sites(wf, "apply_charged_terms")
        names = grading.names
        dq = tuple(grading.reduced(
            grading.target - [[int(q) for _, q in self.sector]])[0].tolist())
        for coef, factors in terms:
            total = [0]*len(names)
            for name, site in factors:
                q = sectortk.op_charge(self.sites, name, site, names)
                if q is None:
                    raise ValueError(
                        "apply_charged_terms: operator \"%s\" at site %d "
                        "carries no definite charge; split it into parts of "
                        "definite charge first" % (name, site))
                total = [a + b for a, b in zip(total, q)]
            total = grading.reduced(np.array([total]))[0].tolist()
            if tuple(total) != dq:
                raise ValueError(
                    "apply_charged_terms: the term %s changes the charge by "
                    "%s, and the target %s needs %s"
                    % (sectortk._term_string(factors),
                       sectortk._charge_string(names, total) or "0",
                       sectortk._sector_string(sector),
                       sectortk._charge_string(names, dq)))
        K = to_mpo(AutoMPO.from_terms(self.sites, terms), cutoff=_BUILD_CUTOFF,
                   maxdim=self.mpomaxm)
        out = self._apply_mpo_with(K, wf, cutoff, maxm, sector=sector)
        return grading.project(out)

    def metts_vev(self, terms_ops, T, nsamples=200, nwarmup=20,
                  dbeta_half_step=0.05, basis_ops=("Sz", "Sx"), seed=None, niter=30,
                  njobs=1, implicit=None, gse_order=3):
        """Finite-temperature <A> for one or more operators A via METTS
        sampling (White & Stoudenmire, arXiv:1002.1305 -- see metts.py for
        the full algorithm). Reuses self.H (already built by
        set_hamiltonian) and this chain's own cutoff/maxm as the TDVP
        truncation controls, same convention as every other method here.
        njobs is a keyword-only addition of this session; the compiled v3
        one gets its worker processes from vevtk/mettsjobs.py.

        terms_ops: a list of MultiOperator.to_terms() outputs, one per
        observable. All operators are measured on the *same* sampled
        Markov chain of METTS states -- the (nwarmup+nsamples) imaginary-
        time evolutions are the expensive part of this method, and
        metts_thermal_average() already shares them across every op in
        `ops`, so this just exposes that instead of forcing one full
        sampling run per operator (see vevtk/mettsvev.py, the
        Many_Body_Chain-facing wrapper, for the single-operator
        convenience path built on top of this).

        Returns (means, stderrs), each a list matching terms_ops -- see
        metts_thermal_average()'s own docstring for what these mean and
        their (Markov-correlated, so optimistic) error bars.
        """
        if not self.have_H:
            raise RuntimeError("Chain.metts_vev called before set_hamiltonian")
        self._reject_sector("metts_vev")
        # one- and two-site terms are read off one sweep over each sample,
        # where that folds fewer tensors than one MPO per operator
        sweep = _metts_local_sweep(self.sites, terms_ops)
        served = sweep.served if sweep is not None else ()
        ops = [None if k in served else self._mpo(terms_op)
               for k, terms_op in enumerate(terms_ops)]
        beta = 1.0 / T
        return _metts_thermal_average(
            self.H, self.sites, ops, beta, nsamples, nwarmup=nwarmup,
            dbeta_half_step=dbeta_half_step, cutoff=self.cutoff, maxdim=self.maxm,
            basis_ops=basis_ops, seed=seed, niter=niter, njobs=njobs,
            implicit=implicit, gse_order=gse_order, sweep=sweep)

    def metts_evolve(self, wf, T, dbeta_half_step=0.05, niter=30,
                     implicit=None, gse_order=3):
        """One METTS sample: wf (a product state) evolved by
        exp(-H/(2T)) and normalized, in a sector projected on it after each
        step (vevtk/mettssector.py), exactly as metts_vev evolves each
        collapsed state (the optional expansion of order gse_order, then
        the TDVP steps of dbeta_half_step or the implicit plan). The
        audit tests build the METTS Markov chain from it with no
        sampling noise (tests/test_audit_2026_12_10_metts.py)."""
        if not self.have_H:
            raise RuntimeError("Chain.metts_evolve called before set_hamiltonian")
        beta_half = 0.5 / T
        nsteps = max(1, int(np.ceil(beta_half / dbeta_half_step)))
        return _metts_imaginary_time_evolve(
            wf.copy(), self.H, beta_half, nsteps, self.cutoff, self.maxm,
            niter=niter, implicit=implicit, gse_order=gse_order,
            grading=self._grading() if self.sector else None)

    def metts_dynamical_correlator(self, terms_a, terms_b, T, nt, dt, nsamples,
                                    nwarmup=20, dbeta_half_step=0.05,
                                    basis_ops=("Sz", "Sx"), seed=None, niter=30,
                                    tdvp_cutoff=None, tdvp_maxdim=None,
                                    tdvp_niter=50, njobs=1, implicit=None,
                                    gse_order=3):
        """Real-time finite-temperature correlator C_AB(t)=<A(t)B>_T via
        dynamical METTS sampling (arXiv:2405.18484, Sec. II) -- see
        metts.py's metts_dynamical_correlator() for the algorithm itself.
        Reuses self.H (already built by set_hamiltonian) and this chain's
        own cutoff/maxm for the imaginary-time METTS sampling; tdvp_cutoff/
        tdvp_maxdim (default None -> this chain's own cutoff/maxm, same as
        metts.py's own default) separately control the real-time evolution
        of |v_i(t)>/|w_i(t)> -- see metts.py's own tdvp_cutoff/tdvp_maxdim
        docstring for why that evolution generally wants a looser cutoff/
        larger bond dimension than the imaginary-time sampling step.

        terms_a, terms_b: MultiOperator.to_terms() outputs for A and B --
        used exactly as given (no dagger), same convention as
        vev()/apply_operator() above.

        Returns (means, stderrs), each a length-nt array -- see
        metts_dynamical_correlator()'s own docstring for their meaning.
        """
        self._reject_sector("metts_dynamical_correlator")
        if not self.have_H:
            raise RuntimeError("Chain.metts_dynamical_correlator called before set_hamiltonian")
        A = self._mpo(terms_a)
        B = self._mpo(terms_b)
        beta = 1.0 / T
        return _metts_dynamical_correlator(
            self.H, self.sites, A, B, beta, nt, dt, nsamples, nwarmup=nwarmup,
            dbeta_half_step=dbeta_half_step, cutoff=self.cutoff, maxdim=self.maxm,
            tdvp_cutoff=tdvp_cutoff, tdvp_maxdim=tdvp_maxdim,
            basis_ops=basis_ops, seed=seed, niter=niter, tdvp_niter=tdvp_niter,
            njobs=njobs, implicit=implicit, gse_order=gse_order)

    def nhkpm_moments(self, terms_hs, terms_hs_dag, wfa, wfb, n, kpmmaxm,
                      kpmcutoff, symmetric=False):
        """Non-Hermitian KPM (port of NHKPM.jl, see
        mpscpp3/chain_session.h's Chain::nhkpm_moments for the full
        algorithm comment and nonhermitian/kpm.py for the calling
        convention): biorthogonal Chebyshev moments from a coupled
        forward/adjoint recursion built from hs=(z*Id-H)/E_max and its
        dagger (terms_hs/terms_hs_dag, built at the MultiOperator level in
        Python -- one call per requested frequency z). Returns mu_n,
        length n, with mu_n[k] = <wfb|vn_{2k-1}> in the 1-based notation
        of the reference.

        symmetric=True says that hs^T = hs and that wfb is a multiple of
        conj(wfa). The second half of the moments then follows from the
        first half of the vectors (nhkpm.doubled), at half the sums.

        In a sector the two vectors and those of the recursion are projected
        on it, as in _kpm_moments: E_max bounds H inside the sector, and
        the weight that a truncation puts into another sector grows when H
        is larger there (1e10 for a density of 0.03 on three bosons)."""
        if n < 1:
            raise ValueError("Chain.nhkpm_moments: n must be >= 1")
        hs = self._mpo(terms_hs)
        hsd = self._mpo(terms_hs_dag)
        self.kpm_sector_loss = None
        keep, project = (lambda a: a), None
        if self.sector and KPM_SECTOR_PROJECT:
            grading = self._grading_for(self.sector)
            self.kpm_sector_loss = 0.0

            def keep(a):
                return self._kpm_project(a, grading)
            wfa, wfb, project = keep(wfa.copy()), keep(wfb.copy()), keep
        if KPM_DEVICE and _bk.kpm_backend() == "jax":
            from . import kpmdevice
            if (kpmdevice.supported(hs, (wfa, wfb))
                    and kpmdevice.supported(hsd, (wfa,))):
                return kpmdevice.nh_moments(hs, hsd, wfa, wfb, n, kpmmaxm,
                                            kpmcutoff,
                                            sketch=self._takes_sketch(),
                                            project=project)
            _warn_kpm_on_host("this MPO or vector")

        from . import blockkpm, nhkpm
        from .mpsalgebra import sketchable, sketched_sum
        if (self._takes_sketch()
                and sketchable([(1.0, hs, wfa), (1.0, hsd, wfa)])):
            if project is None and not _bk.is_device():
                got = blockkpm.nh_moments(hs, hsd, wfa, wfb, n, kpmmaxm,
                                          kpmcutoff, self._site_charges(),
                                          symmetric)
                if got is not None:
                    return got
            rng = np.random.default_rng(0)

            def add(*terms):
                return keep(sketched_sum(terms, cutoff=kpmcutoff,
                                         maxdim=kpmmaxm, rng=rng))
            if symmetric:
                return nhkpm.doubled(
                    add, inner, lambda x, y: inner(self.conjugate(x), y),
                    hs, hsd, wfa, wfb, n)
            return nhkpm.moments(add, inner, hs, hsd, wfa, wfb, n)

        def total(a, b):
            return keep(mps_sum(a, b, cutoff=kpmcutoff, maxdim=kpmmaxm))
        v = wfa * 1.0
        alpha_prev2 = keep(self._apply_mpo_with(hsd, v, kpmcutoff, kpmmaxm))  # alpha[1]
        alpha_prev1 = total(self._apply_mpo_with(hs, alpha_prev2, kpmcutoff, kpmmaxm) * 2.0,
                            v * (-1.0))  # alpha[2]

        vn_prev2 = v * 1.0  # vn[1]
        vn_prev1 = keep(self._apply_mpo_with(hs, vn_prev2, kpmcutoff, kpmmaxm)) * 2.0  # vn[2]

        mu = [inner(wfb, vn_prev2)]
        for _ in range(1, n):
            alpha_x = total(self._apply_mpo_with(hsd, alpha_prev1, kpmcutoff, kpmmaxm) * 2.0,
                            alpha_prev2 * (-1.0))
            alpha_y = total(self._apply_mpo_with(hs, alpha_x, kpmcutoff, kpmmaxm) * 2.0,
                            alpha_prev1 * (-1.0))
            t = total(self._apply_mpo_with(hsd, vn_prev1, kpmcutoff, kpmmaxm) * 2.0,
                      vn_prev2 * (-1.0))
            vn_x = total(alpha_prev1 * 2.0, t)
            vn_y = total(self._apply_mpo_with(hs, vn_x, kpmcutoff, kpmmaxm) * 2.0,
                         vn_prev1 * (-1.0))

            mu.append(inner(wfb, vn_x))

            alpha_prev2, alpha_prev1 = alpha_x, alpha_y
            vn_prev2, vn_prev1 = vn_x, vn_y
        return mu

    # -- private helpers, mirroring chain_session.h's own private section --

    def _default_mps(self, maxm=None, real=False, first=()):
        """Random starting MPS. maxm defaults to self.maxm; gs_energy()
        passes the ramp's first sweep dimension instead (see
        _make_sweeps_ramped()).

        In sector mode the start is a sum of random *in-sector* product
        states instead (sector.py's sector_mps): a plain random MPS spreads
        over every sector at once, which the charge penalty would then have
        to sweep back out. Making every solve on this chain -- ground
        state, excited states, band edges -- start in the sector comes for
        free from routing them all through here. real=True draws real
        coefficients in both cases, in float64 inside
        backend.real_arithmetic(). first: product states that a sector
        start always holds (sector_mps)."""
        if maxm is None:
            maxm = self.maxm
        if self.sector:
            self._sector_draws += 1
            return sectortk.sector_mps(self.sites, self.sector,
                                        max(1, int(maxm)),
                                        seed=self._sector_seed(), real=real,
                                        first=first)
        return randomMPS(self.sites, max(1, int(maxm)), real=real)

    def _sector_seed(self):
        """The seed of the sector start of the current draw."""
        if getattr(self, "_sector_seed_base", None) is None:
            self._sector_seed_base = int(np.random.randint(0, 2**30))
        return self._sector_seed_base + self._sector_draws

    def _real_operator(self, M):
        """_real_mpo of M, cached on the identity of M (the solve operator
        is rebuilt whenever H or the sector changes, so a new object means
        a new operator). None when M is not real."""
        c = getattr(self, "_real_op_cache", None)
        if c is not None and c[0] is M:
            return c[1]
        with _bk.real_arithmetic():
            R = _real_mpo(M)
        self._real_op_cache = (M, R)
        return R

    def _apply_mpo(self, K, x, x0=None, method=None):
        # method=None takes mpsalgebra.APPLY_METHOD (the density-matrix
        # route); the callers whose result is small by cancellation ask for
        # "exact" (docs/development.md, the density-matrix route). The
        # sketch squares no small weight either, so it serves both.
        return self._apply_mpo_with(K, x, self.cutoff, self.maxm, x0=x0,
                                    method=method)

    def _apply_mpo_with(self, K, x, cutoff, maxdim, x0=None, method=None,
                        sector=None):
        """K|x> at this cutoff and bond dimension: by the sketch from an MPO
        bond dimension of SKETCH_APPLY_BOND, and by `method` (None, the
        density matrices, or "exact") otherwise. sector: that of K|x>, for
        an operator that changes the charge."""
        from . import mpsalgebra as _ma
        if self._sketch_from(_ma.mpo_bond(K), _ma.SKETCH_APPLY_BOND):
            out = self._sketched_sum([(1.0, K, x)], cutoff, maxdim,
                                     sector=sector)
            if out is not None:
                return out
        out = applyMPO(K, x, x0=x0, cutoff=cutoff, maxdim=maxdim,
                       method=method, rng=self._stream)
        out.noPrime("Site")
        return out

    def _make_sweeps(self, ns=None, maxdim=None):
        if ns is None:
            ns = self.nsweeps
        if maxdim is None:
            maxdim = self.maxm
        sweeps = Sweeps(ns)
        sweeps.maxdim = maxdim
        sweeps.cutoff = self.cutoff
        sweeps.noise = self.noise
        for i in range(ns // 2, ns):
            sweeps.setnoise(i, 0.0)
        return sweeps

    def _make_sweeps_ramped(self, ns, maxdim, floor_dim):
        """Sweep schedule with a bond-dimension ramp: spend the first
        bond_ramp_fraction of the schedule growing the bond dimension
        geometrically from bond_ramp_start up to the target maxdim, then
        hold it there, instead of running every sweep at the full target.
        The early sweeps are much cheaper (two-site DMRG is ~O(m^3)) while
        still doing most of the work of finding the right variational
        subspace, so the expensive full-maxdim sweeps start from an
        already-good state -- the standard ITensor sweep-table idiom.

        Growing as fast as possible instead (doubling every sweep until
        maxdim is reached) minimizes the number of *cheap* sweeps and so
        gives away almost all of the speedup -- see
        mpscpp3/chain_session.h's make_sweeps_ramped(), of which this is
        the exact counterpart, for the measurement.

        floor_dim is the bond dimension of an already-present starting
        wavefunction, or 0 when starting fresh: ramping down from a
        converged warm state would truncate exactly the information the
        caller wanted kept, so the ramp never starts below it.

        Noise decays by bond_ramp_noise_decay per ramping sweep and is off
        entirely once the schedule reaches full maxdim, so the final,
        converged sweeps are noise-free. (Note the pure-Python DMRG in
        dmrg.py reads only the first sweep's noise, and only on a fresh
        start, as the weight of a random part in its Lanczos starts -- see
        its docstring -- so the rest of the schedule's noise is carried for
        parity with the compiled backends rather than acted on here.)
        """
        if not self.bond_ramp or ns < 2 or maxdim <= 1:
            return self._make_sweeps(ns, maxdim)
        start = self.bond_ramp_start if self.bond_ramp_start > 0 else 10
        start = max(start, floor_dim)
        if start >= maxdim:
            return self._make_sweeps(ns, maxdim)
        nr = int(ns * self.bond_ramp_fraction)
        nr = min(max(nr, 1), ns - 1)  # always ends at full maxdim
        sweeps = Sweeps(ns)
        sweeps.cutoff = self.cutoff
        for i in range(ns):
            if i < nr:
                # floor(x+0.5), matching C++'s std::llround exactly
                # (Python's round() is banker's rounding, which differs
                # by one on an exact .5)
                m = int(np.floor(start * (maxdim / start) ** (i / nr) + 0.5))
                m = min(max(m, 1), maxdim)
                nz = self.noise * self.bond_ramp_noise_decay ** i
            else:
                m = maxdim
                nz = 0.0
            sweeps.setmaxdim(i, m)
            sweeps.setnoise(i, nz)
        return sweeps

    def _minimum_energy(self):
        if self._bandwidth_min is None:
            if self.wf0 is None or self._wf0_energy is not None:
                self._bandwidth_min = self.gs_energy(skip_dmrg=True)
            else:
                # A state held without its energy is one set_wavefunction()
                # handed in, and gs_energy() would sweep it in place: solve
                # from a fresh start and put the state back, the band edge
                # being the Hamiltonian's (2026-09-24c audit, finding 9; the
                # same in both chain_session.h minimum_energy()).
                keep = self.wf0
                self.wf0 = None
                try:
                    self._bandwidth_min = self.gs_energy()
                finally:
                    self.wf0 = keep
                    self._wf0_energy = None
        return self._bandwidth_min

    def _maximum_energy(self):
        if self._bandwidth_max is None:
            # Reduced-effort DMRG on -H, mirroring the compiled
            # backends' maximum_energy(): only a spectral *bound*
            # (Chebyshev window / excited-state penalty weight), never a
            # physical result. A variational underestimate is tolerated
            # by kpm_scale's margin (~bandwidth/6 of headroom) and only
            # shrinks the KPM moment count; a too-tight bound is caught
            # loudly by _check_kpm_moment.
            #
            # The local solves are capped at 20 Krylov steps rather than
            # floored at the ground-state solver's 200: at the top of an
            # SU(2)-symmetric spectrum (a Heisenberg chain's ferromagnetic
            # multiplet) the value-criterion Lanczos ran up to 193 steps
            # per local solve, making this bound cost 5 to 9 full
            # ground-state solves on 24 sites, while 20 steps give Emax to
            # 1e-10 at the cost of about one (2026-09-24c audit, finding 10).
            sweeps = self._make_sweeps(ns=min(self.nsweeps, 5),
                                       maxdim=min(self.maxm, 20))
            neg_H = self._penalized(self.H * (-1.0))
            # In a sector the penalty goes along and the local solves are
            # Davidson, whose preconditioner holds the diagonal of the
            # penalty. 20 Lanczos steps spend themselves on its large range:
            # on bosons with 8 levels the edge came out 20% of the bandwidth
            # short.
            penalty = self._penalty_mpo() if self.sector else None
            # float64 for a real H, as in gs_energy
            real = False
            if REAL_ARITHMETIC:
                with _bk.real_arithmetic():
                    neg_Hr = _real_mpo(neg_H)
                    pen_r = None if penalty is None else _real_mpo(penalty)
                if neg_Hr is not None and (penalty is None
                                           or pen_r is not None):
                    neg_H, penalty, real = neg_Hr, pen_r, True
            with _bk.real_arithmetic(real):
                psi = self._default_mps(real=real)
                self._bandwidth_max = -dmrg(psi, neg_H, sweeps,
                                            quiet=not self.verbose,
                                            penalty=penalty,
                                            niter_floor=(None if penalty
                                                is not None else _BOUND_NITER),
                                            shift=-self._h_constant(),
                                            fresh_lanczos=(
                                                EXTRA_CHARGE_LANCZOS and
                                                self._has_extra_charge()))
                if self.sector:
                    # a product state is a lower bound of the edge, also
                    # where the sweeps stay in a local minimum of -H
                    self._bandwidth_max = max(
                        self._bandwidth_max, -sectortk.lowest_product_state(
                            self.sites, self.sector, self._ampo(
                                [(-c, f) for c, f in self._h_terms]),
                            EXTRA_CHARGE_STATES, seed=self._sector_seed())[0])
        return self._bandwidth_max

    def _bandwidth(self):
        return self._maximum_energy() - self._minimum_energy()

    def _energy_fluctuation(self, psi1, H):
        """<psi|(H-<H>)^2|psi> of the normalized psi, as ||(H-E) psi||^2
        with nothing truncated: H psi truncated to maxm keeps E psi and
        cuts the residual, the quantity measured. H-E is the direct sum of
        H and -E times the identity, and two layers of it are contracted
        with psi in one environment, chi^3 D^2 + chi^2 D^3 per site for an
        MPO of bond dimension D. That number is a sum of terms of order
        E^2, so where it is not above their rounding
        (VARIANCE_ROUND_TOL) the residual is formed instead: the exact
        apply, (chi D)^3 per site, leaves every site but the last
        left-orthonormal and the norm is read off the last tensor, with no
        cancellation. H is the Hamiltonian of the session."""
        psi1 = psi1.copy()
        psi1.normalize()
        e = inner(psi1, H, psi1).real
        ampo = AutoMPO(self.sites)
        ampo.add(1.0, "Id", 1)
        dh = mps_sum(H, to_mpo(ampo, cutoff=_BUILD_CUTOFF, maxdim=self.mpomaxm) * (-e),
                     cutoff=0.0, maxdim=None)
        ws = [psi1]
        var = overlap_matrix(ws, ws, K=dh, square=True)[0, 0].real
        scale = max(abs(e), sum(abs(complex(c)) for c, _ in self._h_terms))
        if var > VARIANCE_ROUND_TOL * scale ** 2:
            return float(var)
        r = applyMPO(dh, psi1, cutoff=0.0, maxdim=None, method="exact")
        c = r.A(r.center).array
        xp = _bk.xp()
        return float(abs(_bk.scalar(xp.vdot(c, c))))

    def _gram_schmidt(self, wfs):
        wfs = list(wfs)
        for i in range(1, len(wfs)):
            for j in range(i):
                proj = wfs[j] * inner(wfs[j], wfs[i])
                wf = mps_sum(wfs[i], proj * (-1.0), cutoff=self.cutoff, maxdim=self.maxm)
                wf.normalize()
                wfs[i] = wf
        return wfs

    def _scaled_hamiltonian(self, kpm_scale, delta=0.0):
        """(H scaled onto the Chebyshev interval, emin, emax, scale). A band
        narrower than 10*delta, delta the broadening, is scaled as one of
        that width about its own centre: the line keeps the width delta, and
        a space of one energy level is no division by zero. emin and emax
        stay the band edges, which fix the energy axis."""
        emin = self._minimum_energy()
        emax = self._maximum_energy()
        shift = -(emin + emax) / 2.0
        ampo = AutoMPO(self.sites)
        ampo.add(shift, "Id", 1)
        shift_mpo = to_mpo(ampo, cutoff=_BUILD_CUTOFF, maxdim=self.mpomaxm)
        m = mps_sum(self.H, shift_mpo, cutoff=self.cutoff, maxdim=self.mpomaxm)
        scale = 1.0 / (max(emax - emin, 10.0 * delta) * kpm_scale)
        m = m * scale
        return m, emin, emax, scale

    def _scaled_hamiltonian_gs_anchored(self, kpm_scale, safety=0.025):
        """Ground-state-anchored rescaling (Holzner et al., PRB 83,
        195115 (2011), Eqs. (20)-(21b)): places the ground state energy
        E0 at -(1-safety/2) and E0+Ws at +(1-safety/2), where
        Ws=(emax-emin)*kpm_scale is the *same* window-width formula
        _scaled_hamiltonian() uses (so kpm_scale keeps the same meaning/
        units in both) -- but anchored at E0 rather than centered on the
        full many-body bandwidth's midpoint.

        Used by kpm_dynamical_correlator() instead of
        _scaled_hamiltonian() whenever kpm_energy_truncate is enabled:
        shrinking kpm_scale only delivers Sec. III-B's promised
        resolution gain if the narrowed window also sits where a typical
        correlator's spectral weight actually lives -- just above the
        ground state, since its Chebyshev vectors are built by acting
        operators on |0>, not around the geometric middle of the entire
        many-body spectrum. Confirmed directly: with
        _scaled_hamiltonian()'s own bandwidth-midpoint centering, any
        kpm_scale below the safe ~0.5 floor clips the ground state
        itself out of the window first (before ever reaching a genuinely
        useful, narrower-but-still-correlator-covering regime), since
        the ground state already sits at the spectrum's own lower edge,
        not near its middle.

        Returns (m, emin, emax, scale) with the *same* meaning
        downstream (kpm_dynamical_correlator()/kpmdmrg.py's moment-count
        and energy-axis reconstruction) as _scaled_hamiltonian()'s own
        return value, even though emin/emax are no longer literally the
        true many-body band edges: emin=E0 (still correct -- the energy
        axis kpmdmrg.py reconstructs is "excitation energy above the
        ground state", i.e. E_phys-E0, unchanged), and
        emax=E0+Ws (the actual retained window's top, which is what
        should set the polynomial order N via kpmdmrg.py's
        n=(emax-emin)/delta, not the full, unused many-body bandwidth).
        """
        e0 = self._minimum_energy()
        w = self._bandwidth()
        ws = w * kpm_scale
        wp = 1.0 - safety / 2.0
        a = ws / (2.0 * wp)
        scale = 1.0 / a
        shift = -e0 - wp * a
        ampo = AutoMPO(self.sites)
        ampo.add(shift, "Id", 1)
        shift_mpo = to_mpo(ampo, cutoff=_BUILD_CUTOFF, maxdim=self.mpomaxm)
        m = mps_sum(self.H, shift_mpo, cutoff=self.cutoff, maxdim=self.mpomaxm)
        m = m * scale
        return m, e0, e0 + ws, scale

    def _same_mps(self, vi, vj, maxm, cutoff):
        # Relative to the vectors' own size: they are A^dagger|gs> and
        # B|gs>, never normalized, and the absolute ||vi-vj|| < 1e-10 this
        # used to be declared any two small images equal, so
        # C[eps*Sz0,eps*Sz3] came back as C[Sz3,Sz3] from eps=1.2e-10 down
        # (2026-09-25b audit, finding 23). Strict <, so two zero vectors take
        # the full recursion, which returns their zero moments.
        d = mps_sum(vi * 1.0, vj * (-1.0), cutoff=cutoff, maxdim=maxm,
                    method="exact")  # a difference at 1e-10 of the norms
        dd = np.sqrt(inner(d, d).real)
        ref = max(np.sqrt(inner(vi, vi).real), np.sqrt(inner(vj, vj).real))
        return dd < 1e-10 * ref

    def _sum_mpo(self, A1, A2):
        return mps_sum(A1, A2, cutoff=self.cutoff, maxdim=max(self.maxm, self.mpomaxm))

    def _mult_mpo(self, A1, A2):
        """The MPO of A2*A1: A1 acts on the ket first. Only H*H-type
        products call it directly; multiply_operators swaps. Two large MPOs
        are multiplied by the sketch (mpsalgebra.sketched_product)."""
        from . import mpsalgebra as _ma
        if self._sketch_from(_ma.mpo_bond(A1) * _ma.mpo_bond(A2),
                             _ma.SKETCH_PRODUCT_BOND, projected=False):
            out = _ma.sketched_product(A2, A1, cutoff=self.cutoff,
                                       maxdim=self.mpomaxm, rng=self._stream)
            if out is not None:
                return out
        out = nmultMPO(A1, A2.copy().prime(), cutoff=self.cutoff, maxdim=self.mpomaxm)
        out.mapPrime(2, 1)
        return out

    def _bicstab_sketch(self, A, b, tol, max_it):
        """BiCGSTAB as in _bicstab, but with the Hermitian product in its
        coefficients (_bicstab takes the bilinear one, so the iterates
        differ for complex states), and with every update one sketched sum of
        products (mpsalgebra.sketched_sum), truncated once. The sketch
        forms no density matrix of the terms of a sum, so a residual that
        cancels is found to the rounding of its terms, as on the exact
        route, at a cost linear in the bond dimension of A. In a sector
        every vector is projected on that of b."""
        from .mpsalgebra import sketched_sum, sum_many_real
        sector = self.sector and (self._grading().sector_of(b) or self.sector)
        rng = np.random.default_rng(0)

        def add(*terms):
            return self._kept_in(sector, sketched_sum(
                terms, cutoff=self.cutoff, maxdim=self.maxm, rng=rng))
        # The residual r of the recurrence leaves the true one as the
        # truncations of x add up (v3, 100 sites at maxm 32: a true 6.9e-2
        # of ||b|| when r had converged), so a recurrence that ends starts
        # again from b - A x, as long as the true residual halves
        #
        # x is summed exactly and truncated once by SVDs. A sketch drops its
        # weight in random directions, which A amplifies by the bandwidth,
        # and an SVD mostly at low energy: in the same case on v3 the
        # residual was 5.7e-2 with x sketched too, against 2.0e-2
        from .implicit import _residual
        x = best = b
        lowest, k = np.inf, 0
        while k < max_it:
            r = add((1.0, None, b), (-1.0, A, x))
            r0, p = r, r
            while k < max_it and inner(r, r) != 0:  # 0: x is exact
                k += 1
                Ap = add((1.0, A, p))
                rho = inner(r0, r)
                alpha = rho / inner(r0, Ap)
                s = add((1.0, None, r), (-alpha, None, Ap))
                As = add((1.0, A, s))
                n2 = inner(As, As)
                w = inner(As, s) / n2 if n2 != 0 else 0.0   # s = 0: exact
                x = self._kept_in(sector, sum_many_real(
                    [x, p * alpha, s * w], cutoff=self.cutoff,
                    maxdim=self.maxm, method="exact"))
                r = add((1.0, None, s), (-w, None, As))
                if np.sqrt(abs(inner(r, r).real)) <= tol:
                    break
                beta = (alpha / w) * inner(r0, r) / rho
                p = add((1.0, None, r), (beta, None, p), (-beta * w, None, Ap))
            res = _residual(A, x, b, sketch=True)
            halved = res < 0.5 * lowest
            if res < lowest:
                best, lowest = x, res
            if res <= tol or not halved:
                break
        return best

    def _kept_in(self, sector, out):
        """out projected, in place, on the sector, itself without one"""
        if sector:
            self._grading_for(sector).project(out)
        return out

    def _bicstab(self, A, b, tol, max_it):
        if self.compress_method != "deterministic" and (
                not self.sector or KPM_SECTOR_PROJECT):
            return self._bicstab_sketch(A, b, tol, max_it)
        # every sum and product by the exact route: the residuals r, s and
        # r_new are differences that cancel, below the density-matrix floor
        x = b.copy()
        r_old = mps_sum(b, self._apply_mpo(A, x, method="exact") * (-1.0), cutoff=self.cutoff, maxdim=self.maxm, method="exact")
        r_ = r_old.copy()
        p = r_old.copy()
        k = 0
        while k < max_it:
            Ap = self._apply_mpo(A, p, method="exact")
            alpha = inner(self.conjugate(r_old), r_) / inner(self.conjugate(Ap), r_)
            s = mps_sum(r_old, Ap * (-alpha), cutoff=self.cutoff, maxdim=self.maxm, method="exact")
            As = self._apply_mpo(A, s, method="exact")
            w = inner(self.conjugate(As), s) / inner(self.conjugate(As), As)
            x = mps_sum(x, mps_sum(p * alpha, s * w, cutoff=self.cutoff, maxdim=self.maxm, method="exact"),
                        cutoff=self.cutoff, maxdim=self.maxm, method="exact")
            r_new = mps_sum(s, As * (-w), cutoff=self.cutoff, maxdim=self.maxm, method="exact")
            res = np.sqrt(abs(inner(self.conjugate(r_new), r_new).real))
            if res <= tol:
                break
            beta = (alpha / w) * inner(self.conjugate(r_new), r_) / inner(self.conjugate(r_old), r_)
            p = mps_sum(r_new, mps_sum(p, Ap * (-w), cutoff=self.cutoff, maxdim=self.maxm, method="exact") * beta,
                        cutoff=self.cutoff, maxdim=self.maxm, method="exact")
            r_old = r_new
            k += 1
        return x

    def _custom_exp(self, H, z):
        Iden = self._identity_mpo()
        out = self._sum_mpo(Iden, H * z)
        H2 = self._mult_mpo(H, H)
        out = self._sum_mpo(out, H2 * (0.5 * z * z))
        return out

    def _evoloperator(self, H, dt):
        # exp(-i*dt*H) Taylor-expanded to (nominally) 3rd order -- verbatim
        # port of mpscpp3/chain_session.h's evoloperator(), including its
        # deliberately-reproduced quirk: H3 is computed but the z^3/6 term
        # multiplies H2 again, not H3. See that file's own comment for why
        # this is preserved rather than fixed. dt may be complex (see
        # evolve_taylor_step() below, used by tdz.py's "TDZ" submode):
        # z=-1j*dt generalizes complex(0.0,-dt) correctly for that case
        # (the two coincide whenever dt is real).
        Iden = self._identity_mpo()
        z = -1j * dt
        out = self._sum_mpo(Iden, H * z)
        H2 = self._mult_mpo(H, H)
        H3 = self._mult_mpo(H, H2)  # computed to match the original; unused below, see note
        del H3
        out = self._sum_mpo(out, H2 * (0.5 * z * z))
        out = self._sum_mpo(out, H2 * (z * z * z / 6.0))  # NOTE: original uses H2 here, not H3
        return out

    def _identity_mpo(self):
        ampo = AutoMPO(self.sites)
        ampo.add(1.0, "Id", 1)
        return to_mpo(ampo, cutoff=_BUILD_CUTOFF, maxdim=self.mpomaxm)

    def _maybe_energy_truncate(self, psi, m):
        """Opt-in post-processing of a freshly-formed Chebyshev vector
        `psi` (mutated in place), per set_kpm_energy_truncation() /
        kpm_energy_truncation.py -- a no-op unless explicitly enabled, so
        existing kpm_scale callers see no behavior change. `m` must be
        the same rescaled/shifted Hamiltonian MPO used to build `psi`'s
        own recursion."""
        if not self.kpm_energy_truncate:
            return
        from .mpsalgebra import inner as _inner
        nrm_before = _inner(psi, psi).real
        _avg, change = _kpm_energy_truncate(
            psi, m, dK=self.kpm_truncate_dK,
            n_sweeps=self.kpm_truncate_nsweeps,
            threshold=self.kpm_truncate_threshold)
        # Holzner's Eq. (41) diagnostic, previously computed and dropped.
        # Energy truncation is valid only while the correlator's weight
        # actually fits in the ground-state-anchored window kpm_scale
        # sets; push kpm_scale low enough and the discarded weight is not
        # removed but piled onto the window edges, giving a plausible
        # spectrum peaked at the window top with several times the right
        # amplitude -- and moments that stay bounded by mu0, so
        # _check_kpm_moment cannot see it either. The unambiguous end of
        # that spectrum is the truncation annihilating the vector
        # outright (relative change ~1, against 0.01-0.17 on healthy runs
        # on the same chain); only that is rejected here. See
        # docs/known_issue_kpm_energy_truncation_window.md.
        if nrm_before > 0. and change/nrm_before > 0.5:
            raise RuntimeError(
                "kpm_energy_truncate: the energy truncation removed %.1f%% "
                "of a Chebyshev vector, i.e. essentially all of it -- the "
                "retained energy window (kpm_scale) is far too small for "
                "this correlator, and the moments it produces are "
                "meaningless. Raise kpm_scale, or set "
                "kpm_energy_truncate=False." % (100.*change/nrm_before))

    def _kpm_filter_start(self, psi, m, grading=None):
        """A filtered copy of a vector that starts the KPM recursion, t_0 =
        B|GS>, the bra A^dagger|GS> of a cross pair or t_1 = H' t_0, under
        kpm_energy_truncate, and psi itself when it is off. The recursion
        filters every later vector; with t_0 and t_1 left unfiltered, mu_0
        and mu_1 kept the weight outside the window while every later moment
        had lost it, and the doubling formula carried that difference into
        every moment, a line at the window edges (2026-12-19,
        docs/known_issue_kpm_energy_truncation_window.md)."""
        if not self.kpm_energy_truncate:
            return psi
        out = psi.copy()
        self._maybe_energy_truncate(out, m)
        if grading is not None:
            self._kpm_project(out, grading)  # the truncation leaks too
        return out

    def _chebyshev_step(self, m, a, am, kpmcutoff, kpmmaxm, grading=None):
        """2 m|a> - |am>, as the apply of m truncated to kpmmaxm and then
        the sum truncated to kpmmaxm, projected on the sector of grading
        when one is given (_kpm_project). The density-matrix apply returns a
        state with center 1 and right-orthogonal tensors on sites 2..n, so
        the density-matrix sum is told that its first input has the
        identity as its self-environment (mpsalgebra._sum_densitymatrix);
        the state is the same as through mps_sum to rounding. Any other
        apply or sum method, or KPM_FAST = False, takes mps_sum. With the
        sketch (set_compress_method) it is one truncation of the sum
        itself, of center n, with new random states at every step."""
        from . import mpsalgebra as _ma
        if self._sketch_rng is not None:
            out = _ma.sketched_sum([(2.0, m, a), (-1.0, None, am)],
                                   cutoff=kpmcutoff, maxdim=kpmmaxm,
                                   rng=self._sketch_rng)
            if grading is not None:
                self._kpm_project(out, grading)
            return out
        ap = self._apply_mpo_with(m, a, kpmcutoff, kpmmaxm)
        if (KPM_FAST and _ma.APPLY_METHOD == "densitymatrix"
                and _ma.SUM_METHOD == "densitymatrix" and ap.center == 1
                and isinstance(am, MPS)):
            out = _ma._sum_densitymatrix([ap * 2.0, am * (-1.0)], cutoff=kpmcutoff,
                                         maxdim=kpmmaxm, right_orthogonal=(True, False))
        else:
            out = mps_sum(ap * 2.0, am * (-1.0), cutoff=kpmcutoff, maxdim=kpmmaxm)
        if grading is not None:
            self._kpm_project(out, grading)
        return out

    def _kpm_project(self, a, grading):
        """a projected, in place, on the sector of grading
        (Grading.project), for a vector of the KPM recursion. The
        projection keeps the orthogonality centre, so a sum output stays
        centre n and left-orthogonal and an apply output centre 1 and
        right-orthogonal, which _chebyshev_norm2 and the right_orthogonal=
        of the next sum rely on, and it keeps the norm of the part inside
        the sector, since the norm of a Chebyshev vector is a moment.
        kpm_sector_loss keeps the largest weight one projection removed,
        relative to the vector, over the last recursion."""
        grading.project(a)
        self.kpm_sector_loss = max(self.kpm_sector_loss or 0.0,
                                   grading.last_loss)
        return a

    def _chebyshev_norm2(self, a):
        """<a|a> for a vector of the recursion. Every one of them is an
        apply output (center 1, right-orthogonal on sites 2..n) or a sum
        output (center n, left-orthogonal on sites 1..n-1), whose tensors
        are eigenvectors of a density matrix, so the norm is that of the
        center tensor to rounding. The energy truncation changes the gauge,
        so it, KPM_FAST = False or another center takes inner()."""
        n = a.length()
        if KPM_FAST and not self.kpm_energy_truncate and a.center in (1, n):
            arr = a.A(a.center).array
            return _bk.scalar(_bk.xp().vdot(arr, arr))
        return inner(a, a)

    def _kpm_moments_full(self, m, vi, vj, n, kpmmaxm, kpmcutoff, grading=None):
        out = []
        # under kpm_energy_truncate t_0, t_1 and the bra are filtered too,
        # the bra by the same filter, so that a pair and its adjoint are
        # read the same way and an autocorrelator gives the moments of the
        # accelerated recursion
        same = vj is vi
        vi = self._kpm_filter_start(vi, m, grading)
        vj = vi if same else self._kpm_filter_start(vj, m, grading)
        v = vi * 1.0
        am = vi * 1.0
        a = self._apply_mpo_with(m, v, kpmcutoff, kpmmaxm)
        if grading is not None:
            self._kpm_project(a, grading)
        a = self._kpm_filter_start(a, m, grading)
        # legitimate moments <vj|T_k|vi> are bounded by ||vi||*||vj||
        # (NOT by the zeroth moment <vj|vi>, which can be ~0 for a
        # near-orthogonal cross-correlator pair)
        norm = inner(vi, vi)
        bound = np.sqrt(abs(norm.real * inner(vj, vj).real))
        out.append(inner(vj, v))
        out.append(inner(vj, a))
        # the energy-filtered route has the checks of kpmwindow.py
        pair = None if self.kpm_energy_truncate else PairGap(norm, n)
        def judge(x):
            if pair is not None:
                pair.add(x, lambda y: inner(vi, y), self._chebyshev_norm2)
        judge(a)
        for _ in range(n):
            ap = self._chebyshev_step(m, a, am, kpmcutoff, kpmmaxm, grading)
            self._maybe_energy_truncate(ap, m)
            if grading is not None and self.kpm_energy_truncate:
                self._kpm_project(ap, grading)  # the truncation leaks too
            out.append(inner(vj, ap))
            self._check_kpm_moment(out[-1], bound)
            judge(ap)
            am = a * 1.0
            a = ap * 1.0
        if pair is not None:
            self.kpm_doubling_gap = pair.gap()
        return out

    def _kpm_moments_accelerated(self, m, vi, n, kpmmaxm, kpmcutoff, grading=None):
        out = []
        # t_0 and t_1 filtered too under kpm_energy_truncate, so that mu_0,
        # mu_1 and the doubling formula read the filtered vectors
        vi = self._kpm_filter_start(vi, m, grading)
        a = self._apply_mpo_with(m, vi, kpmcutoff, kpmmaxm)
        if grading is not None:
            self._kpm_project(a, grading)
        a = self._kpm_filter_start(a, m, grading)
        am = vi * 1.0
        mu0 = inner(vi, vi)
        mu1 = inner(vi, a)
        # here vi==vj, so the moment bound ||vi||*||vj|| is just mu0
        bound = abs(mu0)
        out.append(mu0)
        out.append(mu1)
        # the truncation check: <vi|a_k> read directly against the moment
        # mu_k of the doubling formula, which agree exactly when nothing
        # is truncated (kpm_doubling_gap)
        direct = [mu0, mu1]
        for _ in range(n // 2):
            ap = self._chebyshev_step(m, a, am, kpmcutoff, kpmmaxm, grading)
            self._maybe_energy_truncate(ap, m)
            if grading is not None and self.kpm_energy_truncate:
                self._kpm_project(ap, grading)  # the truncation leaks too
            bk = 2.0 * self._chebyshev_norm2(a) - mu0
            bk1 = 2.0 * inner(a, ap) - mu1
            out.append(bk)
            out.append(bk1)
            direct.append(inner(vi, ap))
            # both moments of the step, since the pair is appended together
            self._check_kpm_moment(bk, bound)
            self._check_kpm_moment(bk1, bound)
            am = a * 1.0
            a = ap * 1.0
        # on the energy-filtered route too: kpmwindow.py judges it against
        # its own tolerance, and v3's filtered loop stores it the same way
        self.kpm_doubling_gap = kpm_doubling_gap(out, direct)
        return out

    @staticmethod
    def _check_kpm_moment(mu, bound):
        # Chebyshev moments of a correctly scaled Hamiltonian (spectrum
        # inside [-1,1]) satisfy |<vj|T_k|vi>| <= ||vi||*||vj|| = bound
        # exactly; growth beyond it means the scaled spectrum leaked
        # outside [-1,1] (band-edge estimate too tight, or kpm_scale below
        # 1/2 on the bandwidth-centred window, where E0 sits at
        # -1/(2*kpm_scale)) and the spectrum is wrong. The threshold is
        # algebra/kpm.py's KPM_MOMENT_BOUND_FACTOR (1.5) times the bound,
        # shared with the ED recursion and mirrored by the compiled
        # backends' and julia_live's check_kpm_moment. It used to be
        # 1e3*(bound+1): three orders of magnitude of silently wrong
        # spectra below kpm_scale=1/2, and an absolute threshold for
        # operators of small norm, where the moments, being bilinear in vi
        # and vj, have no scale of their own (2026-09-24b audit, finding
        # 3). A correct run stays at a ratio of at most 1, truncated
        # (kpmmaxm or energy truncation) or not; only a truncation harsh
        # enough to leave the spectrum wrong by its own peak or more
        # (kpmmaxm=2 or 3 on 4 sites) pushes the accelerated loop above.
        from ..algebra.kpm import check_kpm_moment
        check_kpm_moment(mu, bound)

    def _judged(self, out, check):
        """The moments of the block and device recursions, with the gap that
        their check gives: the direct moments of one vector, or the PairGap
        of two"""
        self.kpm_doubling_gap = (check.gap() if isinstance(check, PairGap)
                                 else kpm_doubling_gap(out, check))
        return out

    def _kpm_moments(self, m, vi, vj, n, kpmmaxm, kpmcutoff, accelerate,
                     sector=None):
        """The Chebyshev moments <vj|T_k(m)|vi>. sector: the sector the
        recursion runs in, a list of (name, target) pairs; None (or [])
        takes the chain's own, and outside a sector the recursion runs as
        before, bit for bit. In a sector, copies of vi and vj and every Chebyshev
        vector are projected on it (KPM_SECTOR_PROJECT), since every
        truncation of the dense recursion puts weight into other sectors,
        which grows there when they lie outside the window."""
        self.kpm_doubling_gap = None
        if not sector:
            sector = self.sector
        grading = (self._grading_for(sector)
                   if sector and KPM_SECTOR_PROJECT else None)
        self.kpm_sector_loss = None if grading is None else 0.0
        same = vi is vj
        accelerated = accelerate and (same or self._same_mps(vi, vj, self.maxm, self.cutoff))
        from .mpsalgebra import sketchable
        # in a sector only with the projection: the sketch mixes the charges
        # of the directions it drops, and the leak of one step, up to 1e-3
        # of the weight where kpmmaxm cuts, would grow. With it the curve
        # has the error of the density matrices (12 sites against ED,
        # 2026-12-17)
        self._sketch_rng = (np.random.default_rng(0)
                            if self._takes_sketch(grading is not None,
                                                  filtered=True)
                            and sketchable([(1.0, m, vi), (1.0, m, vj)])
                            else None)
        if grading is not None:
            vi = self._kpm_project(vi.copy(), grading)
            if not accelerated:
                vj = vi if same else self._kpm_project(vj.copy(), grading)
        if (not self.kpm_energy_truncate and _bk.kpm_backend() == "numpy"
                and not _bk.is_device() and _bk.pad_bonds() is None
                and self.compress_method != "deterministic"):
            from . import blockkpm
            got = blockkpm.moments(m, vi, None if accelerated else vj, n,
                                   kpmmaxm, kpmcutoff, self._check_kpm_moment,
                                   self._site_charges())
            if got is not None:
                return self._judged(*got)
        if KPM_DEVICE and _bk.kpm_backend() == "jax":
            from . import kpmdevice
            vectors = (vi,) if accelerated else (vi, vj)
            if not self.kpm_energy_truncate and kpmdevice.supported(m, vectors):
                project = (None if grading is None
                           else lambda a: self._kpm_project(a, grading))
                out, direct = kpmdevice.moments(
                    m, vi, None if accelerated else vj, n, kpmmaxm, kpmcutoff,
                    self._check_kpm_moment, project,
                    sketch=self._sketch_rng is not None)
                return self._judged(out, direct)
            _warn_kpm_on_host("kpm_energy_truncate" if self.kpm_energy_truncate
                              else "this MPO or vector")
        if accelerated:
            return self._kpm_moments_accelerated(m, vi, n, kpmmaxm, kpmcutoff, grading)
        return self._kpm_moments_full(m, vi, vj, n, kpmmaxm, kpmcutoff, grading)


def _same_terms(terms_i, terms_j):
    """Whether two term lists (MultiOperator.to_terms()) are literally the
    same list, coefficient for coefficient. Anything that does not compare
    cleanly counts as different, which only costs the second build."""
    try:
        return bool(terms_i == terms_j)
    except (TypeError, ValueError):
        return False


def _is_left_zero_mode(G, d, rtol=1e-10):
    """Whether <d|G = 0, read as ||G^dag d|| <= rtol ||G d||: the sector
    identity is a left steady state exactly when the Lindbladian conserves
    the charge on both sides of rho. Measured on the 3-site Bose-Hubbard
    Lindbladian: 6.7e-14 of ||d|| with number-conserving jumps, 0.15 once a
    decay of one site is added."""
    x = applyMPO(mpo_dagger(G), d, method="exact")  # a ratio at 1e-10
    x.noPrime("Site")
    y = applyMPO(G, d, method="exact")
    y.noPrime("Site")
    nx = np.sqrt(abs(inner(x, x)))
    ny = np.sqrt(abs(inner(y, y)))
    return nx <= rtol * max(ny, np.sqrt(abs(inner(d, d))))
