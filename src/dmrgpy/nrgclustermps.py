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
bond dimension scan_maxm, and then the lowest one at maxm. The state is
promoted to dense indices, so that its left bases are graded.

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
  R = exp(-i pi S^y_tot) (nrgmps._joined_basis), for a head with
  2Sz != 0; a head with 2Sz = 0 gets the plain basis, as
  nrgmps.handover_shell(symmetric="auto").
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
a few T of the lowest one. The union is checked only on small heads
(tests/test_nrgclustermps.py), not on the cluster of the plan where two
sectors compete (its measurement M3).

nrgspectral is real (it transposes, it never conjugates), so the cluster
Hamiltonian must be real: a cluster with complex coefficients is refused
and has to be brought to its real gauge first (section "The real gauge"
of docs/new_methods/impurity_cluster_nrg/README.md). A real H gives a
real state on "python", and nrgmps.real_gauge makes the v3 state real.
"""

import copy
import numbers

import numpy as np

from . import nrgmps, nrgspectral

VERSIONS = ("python", 3) # the backends with conserved sectors
BASES = ("plain", "joined", "enriched")
DEFAULT_BASIS = "joined" # provisional, until the author's pick of the
# default hand-over basis (mps_gpu_plan.md section 11, pick 2)
ENRICH_TOL = 1e-3 # the Gram matrix of a union is cut at ENRICH_TOL^2 of its
# largest eigenvalue, as in the prototype of the plan
UNION_GRADE_TOL = 1e-6 # the labels of a union are integers to this
SCAN_MAXM = 32 # the bond dimension of the charge scan
REAL_TOL = 1e-12 # a coefficient of H_cluster is real to this, relative
SECTOR_TIE = 1e-12 # a sector is lower when below the best by this, relative


def _hop(fc, a, b):
    return (fc.Cdagup[a]*fc.Cup[b] + fc.Cdagdn[a]*fc.Cdn[b]
            + fc.Cdagup[b]*fc.Cup[a] + fc.Cdagdn[b]*fc.Cdn[a])


def _check_version(itensor_version):
    if itensor_version not in VERSIONS:
        raise ValueError("nrgclustermps needs conserved sectors: "
                         "itensor_version=\"python\" or 3, got %r"
                         % (itensor_version,))


def _check_cluster(h, no):
    """Raise unless h acts on the cluster sites 0..no-1 only and has real
    coefficients in its canonical form."""
    if isinstance(h, numbers.Number):
        if h != 0:
            raise ValueError("hcluster must return a MultiOperator, got the "
                             "number %r" % (h,))
        return None
    hs = h.simplify()
    cmax = max([abs(term[0]) for term in hs.op], default=0.0)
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
    return h


def cluster_head_chain(hcluster, v, tD, eps, t, mu=0.0, order=None,
                       itensor_version=3, maxm=128, nsweeps=20,
                       cutoff=1e-12):
    """The head chain of a cluster of no = len(v) spinful orbitals
    coupled to the first nh = len(eps) sites of a Wilson chain (module
    docstring): a Spinful_Fermionic_Chain_Native of no + nh sites, the
    cluster on sites 0..no-1, the Wilson site k on site no + k.

    hcluster(fc, pos) returns the cluster Hamiltonian as a MultiOperator
    on fc with orbital i on site pos[i]; it must be real (module
    docstring) and act on the cluster sites only. v: the real coupling
    vector, one weight per orbital. tD: the hopping of d = sum_i v_i a_i
    to the Wilson site 0. eps: the nh onsite energies, t: the nh - 1
    hoppings between the Wilson sites of the head. mu is subtracted as
    -mu N_cluster. order: the orbitals in the order of the sites (order[j]
    is the orbital on site j); by default the orbital of largest |v_i|
    is on site no - 1, next to the Wilson chain, and the others keep their
    order. maxm, nsweeps and cutoff are the DMRG settings of the chain.

    The chain stores what the hand-over reads: impurity (the cluster
    sites), wilson (the Wilson sites), wilson_chain = (eps, t), tD, v,
    mu, orbital_pos (the site of each orbital), n_orbitals and B_imp = 0."""
    _check_version(itensor_version)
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
    eps = np.asarray(eps, dtype=float).ravel()
    t = np.asarray(t, dtype=float).ravel()
    nh = len(eps)
    if nh < 2 or len(t) != nh - 1:
        raise ValueError("the head needs at least 2 Wilson sites, with nh "
                         "energies and nh - 1 hoppings; got %d and %d"
                         % (nh, len(t)))
    if order is None:
        u = int(np.argmax(np.abs(v)))
        order = [i for i in range(no) if i != u] + [u]
    order = [int(i) for i in order]
    if sorted(order) != list(range(no)):
        raise ValueError("order must be a permutation of the %d orbitals, "
                         "got %r" % (no, order))
    pos = [0]*no
    for site, i in enumerate(order):
        pos[i] = site
    fc = fermionchain.Spinful_Fermionic_Chain_Native(
        no + nh, itensor_version=itensor_version)
    hc = _check_cluster(hcluster(fc, list(pos)), no)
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
    graded. Returns (chain, E0); the chain records head_sector and
    head_energy."""
    _check_version(fc.itensor_version)
    if Sz is None:
        Sz = Nf % 2
    if (Nf - Sz) % 2:
        raise ValueError("Nf and 2Sz must have the same parity, got %r and %r"
                         % (Nf, Sz))
    c = copy.deepcopy(fc)
    if maxm is not None:
        c.maxm = maxm
    if nsweeps is not None:
        c.nsweeps = nsweeps
    c.set_conserved_sector(Nf=int(Nf), Sz=int(Sz))
    e0 = float(np.real(c.gs_energy()))
    c.promote_to_dense()
    c.head_sector = dict(Nf=int(Nf), Sz=int(Sz))
    c.head_energy = e0
    return c, e0


def charge_scan(fc, ne=None, span=1, scan_maxm=SCAN_MAXM, scan_nsweeps=None):
    """The ground state of the head chain fc over the sectors
    Nf = n0 - span .. n0 + span, n0 = ne + nh (ne the electrons of the
    cluster, default one per orbital), 2Sz = Nf mod 2. Every sector is
    solved at min(scan_maxm, fc.maxm) and scan_nsweeps (default
    fc.nsweeps), and the lowest one again at fc.maxm when scan_maxm is
    below it. A tie within SECTOR_TIE goes to the smaller Nf.

    Returns (chain, E0, energies): the solved and promoted chain of the
    lowest sector, its energy at fc.maxm, and {(Nf, 2Sz): energy} of every
    sector scanned at the scan bond dimension. The chain records
    head_scan = dict(energies, scan_maxm, maxm)."""
    no = len(fc.impurity)
    nh = len(fc.wilson)
    n0 = (no if ne is None else int(ne)) + nh
    m_scan = fc.maxm if scan_maxm is None else min(int(scan_maxm), fc.maxm)
    energies, best = {}, None
    for nf in range(n0 - span, n0 + span + 1):
        if not 0 <= nf <= 2*(no + nh):
            continue
        c, e = sector_state(fc, nf, nf % 2, maxm=m_scan, nsweeps=scan_nsweeps)
        energies[(nf, nf % 2)] = e
        if best is None or e < best[1] - SECTOR_TIE*max(1.0, abs(e)):
            best = (c, e)
    if best is None:
        raise ValueError("charge_scan: no sector of n0 = %d within %d is "
                         "possible on %d sites" % (n0, span, no + nh))
    c, e0 = best
    if m_scan < fc.maxm:
        s = c.head_sector
        c, e0 = sector_state(fc, s["Nf"], s["Sz"])
    c.head_scan = dict(energies=dict(energies), scan_maxm=m_scan,
                       maxm=fc.maxm)
    return c, e0, energies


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


def _union_basis(c, exports, p, tips, flip, enrich, tol):
    """The union of the left bases of bond p of exports (and of their
    flipped partners with flip, and of a^dag_{u s}, a_{u s} applied to all
    of them with enrich, u over the tip orbitals), orthonormalized through
    the Gram matrix, cut at tol^2 of its largest eigenvalue and graded.
    Returns (bm, labels, nunion): bm(op) the matrix of a block operator in
    the graded basis, nunion the number of vectors before the cut."""
    base = []
    for ex in exports:
        base.append(ex)
        if flip:
            base.append(ex.flipped(nrgmps.spin_flip_matrix(c, ex)))
    gens = list(base)
    if enrich:
        for u in sorted(set(tips.values())):
            s = c.orbital_pos[u]
            for op in (c.Cdagup[s], c.Cdagdn[s], c.Cup[s], c.Cdn[s]):
                gens += [applied(b, op, p) for b in base]

    def M(op, symmetric=False):
        n = len(gens)
        blk = [[None]*n for _ in range(n)]
        for i, g in enumerate(gens):
            for j, h in enumerate(gens):
                if symmetric and j < i:
                    blk[i][j] = blk[j][i].T
                elif op is None:
                    blk[i][j] = g.overlap(h, p)
                else:
                    blk[i][j] = g.block_matrix(op, p, h)
        return np.block(blk)

    G = M(None, True)
    G = 0.5*(G + G.T)
    w, V = np.linalg.eigh(G)
    keep = w > tol**2*np.max(w)
    C = V[:, keep]/np.sqrt(w[keep])
    Nop, Szop = nrgmps.block_charges(c, p)
    V2, labels = nrgmps.graded_basis(C.T @ M(Nop, True) @ C,
                                     C.T @ M(Szop, True) @ C,
                                     tol=UNION_GRADE_TOL)
    R = C @ V2
    def bm(op, symmetric=False):
        return R.T @ M(op, symmetric) @ R
    return bm, labels, G.shape[0]


def handover_shell(c, k0, tips, basis=DEFAULT_BASIS, states=None,
                   tol=ENRICH_TOL, omega=None, export=None):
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
    pass identity isometries for the whole block.

    Returns (StartShell, Export). Its info holds k0, p, chi (the size of
    the hand-over basis), basis, nunion (the vectors of a union before
    its cut, None otherwise) and B = 0, which turns on the average of
    (Q, 2Sz) and (Q, -2Sz) in spectral_poles."""
    if basis not in BASES:
        raise ValueError("basis must be one of %s, got %r" % (BASES, basis))
    no, nh = len(c.impurity), len(c.wilson)
    if not 0 <= k0 < nh - 1:
        raise ValueError("k0 must be a Wilson site of the head before its "
                         "last one, 0..%d, got %r" % (nh - 2, k0))
    for name, u in tips.items():
        if not (isinstance(u, (int, np.integer)) and 0 <= u < no):
            raise ValueError("tip %r: the orbital must be an index 0..%d, "
                             "got %r" % (name, no - 1, u))
    if not tips:
        raise ValueError("handover_shell needs at least one tip")
    p = no + k0
    eps, t = c.wilson_chain
    hops = np.concatenate([[c.tD], t])
    if omega is None:
        omega = abs(hops[k0])
    ex = export if export is not None else nrgmps.Export(c)
    states = list(states or [])
    nunion = None
    if basis == "enriched" or states:
        exports = [_with_cached_mpo(ex)]
        for s in states:
            exports.append(_with_cached_mpo(
                s if isinstance(s, nrgmps.Export) else nrgmps.Export(s)))
        bm, labels, nunion = _union_basis(c, exports, p, tips,
                                          flip=(basis != "plain"),
                                          enrich=(basis == "enriched"),
                                          tol=tol)
    else:
        Nop, Szop = nrgmps.block_charges(c, p)
        if basis == "joined" and c.head_sector["Sz"] != 0:
            bm, labels = nrgmps._joined_basis(c, ex, p, Nop, Szop)
        else:
            V, labels = nrgmps.graded_basis(ex.block_matrix(Nop, p),
                                            ex.block_matrix(Szop, p))
            bm = lambda op: V.T @ ex.block_matrix(op, p) @ V
    H = bm(nrgmps.block_hamiltonian(c, p))
    H = 0.5*(H + H.T)
    cf = {1: bm(c.Cup[p]), -1: bm(c.Cdn[p])}
    ops, anti, shift = {}, {}, {}
    for name, u in tips.items():
        ops[name + "_up"] = bm(c.Cdagup[c.orbital_pos[u]])
        anti[name + "_up"] = np.eye(len(labels))
        shift[name + "_up"] = (1, 1)
    sh = nrgspectral._shell_from_dense(
        H, labels, cf, ops, shift, omega, anti=anti,
        block_tol=nrgmps.BLOCK_TOL,
        info=dict(k0=k0, p=p, chi=len(labels), basis=basis, nunion=nunion,
                  B=0.0))
    return sh, ex


def tail_poles(c, k0, tips, wilson=None, keep=2000, T=0.0,
               basis=DEFAULT_BASIS, states=None, tol=ENRICH_TOL,
               export=None, **kwargs):
    """Poles of the spectra of a^dag_{u up} of the tip orbitals (tips:
    {name: orbital}) from the head state c with its hand-over at the
    Wilson site k0 (handover_shell with basis, states, tol and export)
    and the NRG tail on the Wilson sites after k0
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
    of the hand-over, omega_k0 (the scale of the hand-over shell), tD,
    eps and t (the tail chain)."""
    # TODO (plan steps 4 and 5): the certificates of section 7 of
    # mps_gpu_plan.md (basis_change, handover_change, ecut_next, tail
    # weight, twist scatter), info=True, and the public calls parallel to
    # impurity_poles and impurity_didv.
    eps_h, t_h = c.wilson_chain
    if wilson is None:
        eps, t = eps_h, t_h
    else:
        eps, t = (np.asarray(x, dtype=float).ravel() for x in wilson)
        if len(t) != len(eps) - 1:
            raise ValueError("wilson=(eps, t) needs n energies and n - 1 "
                             "hoppings, got %d and %d" % (len(eps), len(t)))
        nrgmps._check_prefix(eps, t, eps_h, t_h)
    sh, ex = handover_shell(c, k0, tips, basis=basis, states=states,
                            tol=tol, export=export)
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
    r.omega_k0 = sh.omega
    r.tD, r.eps, r.t = c.tD, eps[k0 + 1:], t[k0:]
    return r
