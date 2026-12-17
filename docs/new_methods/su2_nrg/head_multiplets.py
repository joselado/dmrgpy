"""How many states per spin multiplet the MPS head of the cluster NRG
(nrgclustermps) holds, on the Hubbard head of the twist driver: ns
orbitals in a chain (U = 0.6, t = 0.3, -U/2 n on each), the bath on
orbital 0 (Gamma = 0.02), 14 Wilson sites (Lambda = 2, D = 0.5, z = 0,
zp mesh), v3 in (Nf, 2Sz) sectors. head_multiplets.md has the numbers.

usage: python head_multiplets.py NS MAXM OUT [union]
       python head_multiplets.py curve OUT.npz BOND [BOND ...]

Without "union" only the sector (ns + 14, 0) is solved, which is the head
of the 10-orbital twists. With "union" the three charges ns + 14 - 1 ..
ns + 14 + 1 are solved once each, the lowest is the head, and the hand-over
basis of a twist at T > 0 (the head, its two charge neighbours and the
state of 2Sz = 2S + 2, with members and flip images) is measured too.

Prints one JSON line per stage and writes OUT.npz with the per-state
arrays of every bond (Schmidt weight, Q, 2Sz, S, I). For each bond j the
left basis of the state (Export.As, the basis of the hand-over) is graded
by (Q, 2Sz); in each (Q, 2Sz) block the projected block S^2 is
diagonalized first, then the projected pseudospin I^2 in each S space,
then the reduced density matrix in each (S, I) space. S^2 and I^2 are
block operators of the backend's own MPO, contracted with the left
isometries as the block Hamiltonian is (Export.block_matrix).

"curve" reads OUT.npz back: at each bond the states sorted by Schmidt
weight w (order "w"), or by the weight of their multiplet (2S+1)w
(order "(2S+1)w"), the multiplets K(m) = sum of 1/(2S+1) over the first
m states (a last multiplet cut in the middle counts in part), the
discarded weight eps(m) = 1 - (weight of the first m states), and the
number of states m(K) that the first K multiplets hold."""
import sys
import json
import time
import warnings

import numpy as np

if sys.argv[1] == "curve":
    data = np.load(sys.argv[2])
    for j, order in [(j, o) for j in sys.argv[3:] for o in ("w", "(2S+1)w")]:
        arr = data["bond%s" % j]
        # by the weight of a state (the span of the abelian head), or by
        # the weight of its multiplet, the rule of an SU(2) truncation
        key = arr[:, 0] if order == "w" else arr[:, 0]*(2*arr[:, 3] + 1)
        o = np.argsort(-key, kind="stable")
        w, S = arr[o, 0], arr[o, 3]
        K = np.cumsum(1.0/(2*S + 1))
        eps = 1.0 - np.cumsum(w)
        d = dict(bond=int(j), order=order, states=len(w))
        for m in (32, 64, 96, 128, 192, 256):
            if m <= len(w):
                d["K(%d)" % m] = float(K[m - 1])
                d["eps(%d)" % m] = float(eps[m - 1])
        for k in (32, 64, 96, 128):
            hit = np.where(K >= k - 1e-9)[0]
            d["m(K=%d)" % k] = int(hit[0]) + 1 if len(hit) else None
            if len(hit):
                d["eps(m(K=%d))" % k] = float(eps[hit[0]])
        print(json.dumps(d), flush=True)
    sys.exit(0)

from dmrgpy import nrgclustermps as ncm, nrgmps, nrgspectral, wilsonchain

ns, maxm, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
union = len(sys.argv) > 4 and sys.argv[4] == "union"
U, tc, nh, k0, nsweeps = 0.6, 0.3, 14, 2, 20
warnings.simplefilter("ignore")


def hcluster(fc, pos):
    h = 0
    for p in pos:
        h = h + U*fc.Nup[p]*fc.Ndn[p] - 0.5*U*(fc.Nup[p] + fc.Ndn[p])
    for a, b in zip(pos[:-1], pos[1:]):
        for x, y in ((a, b), (b, a)):
            h = h + tc*(fc.Cdagup[x]*fc.Cup[y] + fc.Cdagdn[x]*fc.Cdn[y])
    return h


def emit(d):
    print(json.dumps(d), flush=True)


eps, t = wilsonchain.wilson_chain(40, Lambda=2.0, band=(-0.5, 0.5), z=0.0,
                                  mesh="zp")
tD = nrgspectral.bath_hopping(0.02, D=0.5, Lambda=2.0, mesh="zp")
np.random.seed(0)
fc = ncm.cluster_head_chain(hcluster, [1.0] + [0.0]*(ns - 1), tD, eps[:nh],
                            t[:nh - 1], itensor_version=3, maxm=maxm,
                            nsweeps=nsweeps)
L, p0, n0 = ns + nh, ns + k0, ns + nh
emit(dict(stage="model", ns=ns, maxm=maxm, L=L, p_handover=p0,
          max_abs_eps=float(np.max(np.abs(eps[:nh]))),
          orbital_pos=list(fc.orbital_pos)))

# the sectors
t0 = time.perf_counter()
keys = [(n0 - 1, 1), (n0, 0), (n0 + 1, 1)] if union else [(n0, 0)]
solved = {}
for key in keys:
    c, e = ncm.sector_state(fc, key[0], key[1])
    solved[key] = (c, e)
    emit(dict(stage="solve", sector=key, energy=e,
              truncerr=c.head_sweeps[-1]["truncerr"],
              maxdim=c.head_sweeps[-1]["maxdim"],
              t=time.perf_counter() - t0))
head_key = min(solved, key=lambda k: solved[k][1])
c = solved[head_key][0]
ex = nrgmps.Export(c)
info, _ = ncm.multiplet_members(c, ex, c.head_sector["Sz"]/2.0)
emit(dict(stage="head", sector=head_key, energy=solved[head_key][1],
          S2=info["S2"], S=info["S"], mixing=info["mixing"],
          real_dropped=ex.real_dropped,
          chi=[int(A.shape[2]) for A in ex.As]))


def site_sum(f, j, sign=False):
    op = 0
    for i in range(j + 1):
        op = op + ((-1.0)**i if sign else 1.0)*f(i)
    return op


def ladders(j):
    """S^+, S^-, eta^+, eta^- of the block 0..j (eta^+ = sum (-1)^i
    c^dag_up c^dag_dn, the pseudospin of the particle-hole symmetric
    chain), and the products S^- S^+ and eta^- eta^+."""
    Sp = site_sum(lambda i: c.Cdagup[i]*c.Cdn[i], j)
    Sm = site_sum(lambda i: c.Cdagdn[i]*c.Cup[i], j)
    Ep = site_sum(lambda i: c.Cdagup[i]*c.Cdagdn[i], j, sign=True)
    Em = site_sum(lambda i: c.Cdn[i]*c.Cup[i], j, sign=True)
    return Sp, Sm, Sm*Sp, Em*Ep


# right environments of the left-canonical export: rho_L(j) = E[j + 1]
E = [None]*(L + 1)
E[L] = np.ones((1, 1))
for k in range(L - 1, -1, -1):
    X = np.tensordot(ex.As[k], E[k + 1], axes=(2, 0))
    E[k] = np.tensordot(X, ex.As[k], axes=([1, 2], [1, 2]))


def allowed(x, z):
    """the spin (or pseudospin) nearest to x of the parity of |z|"""
    a = abs(z)
    return a + max(0, int(round(x - a)))


def spin_of(lam):
    return 0.5*(np.sqrt(1.0 + 4.0*max(lam, 0.0)) - 1.0)


def analyse(S2, I2, labels, nb, rho=None):
    """Per state of a graded basis: S (from S^2), I (from I^2 in each S
    space) and, with rho, the weight (rho diagonalized in each (S, I)
    space). Returns the arrays and the deviations of S^2 and I^2 from
    S(S+1) and I(I+1)."""
    lab = np.array(labels)
    Q, m2 = lab[:, 0], lab[:, 1]
    rows = []
    dS = dI = 0.0
    Wcols = []
    for key in sorted(set(map(tuple, lab))):
        ix = np.where((Q == key[0]) & (m2 == key[1]))[0]
        lam, Us = np.linalg.eigh(S2[np.ix_(ix, ix)])
        Sv = np.array([allowed(spin_of(x), key[1]/2.0) for x in lam])
        dS = max(dS, float(np.max(np.abs(lam - Sv*(Sv + 1)))))
        etaz = (key[0] - nb)/2.0
        for S in sorted(set(Sv)):
            Ug = Us[:, Sv == S]
            mu, Ui = np.linalg.eigh(Ug.T @ I2[np.ix_(ix, ix)] @ Ug)
            Iv = np.array([allowed(spin_of(x), etaz) for x in mu])
            dI = max(dI, float(np.max(np.abs(mu - Iv*(Iv + 1)))))
            for Ival in sorted(set(Iv)):
                Ugi = Ug @ Ui[:, Iv == Ival]
                if rho is not None:
                    w, Ur = np.linalg.eigh(Ugi.T @ rho[np.ix_(ix, ix)] @ Ugi)
                    Ugi = Ugi @ Ur
                else:
                    w = np.full(Ugi.shape[1], np.nan)
                col = np.zeros((len(Q), Ugi.shape[1]))
                col[ix] = Ugi
                Wcols.append(col)
                for x in w:
                    rows.append((x, key[0], key[1], S, Ival))
    arr = np.array(rows, dtype=float)
    off = None
    if rho is not None:
        W = np.hstack(Wcols)
        r = W.T @ rho @ W
        off = float(np.linalg.norm(r - np.diag(np.diag(r)))
                    / np.linalg.norm(r))
    return arr, dS, dI, off


def counts(arr, labels):
    """states, multiplets (sum 1/(2S+1)), the label count n(Q, 0) +
    n(Q, 1), SU(2) x SU(2) multiplets (sum 1/((2S+1)(2I+1))) and the
    ratios, unweighted and weighted by the Schmidt weight."""
    w, S, I = arr[:, 0], arr[:, 3], arr[:, 4]
    lab = np.array(labels)
    nlab = int(np.sum(lab[:, 1] == 0) + np.sum(lab[:, 1] == 1))
    mult = float(np.sum(1.0/(2*S + 1)))
    so4 = float(np.sum(1.0/((2*S + 1)*(2*I + 1))))
    d = dict(states=len(S), multiplets=mult, label_count=nlab,
             ratio=len(S)/mult, so4_multiplets=so4, so4_ratio=len(S)/so4,
             Smax=float(np.max(S)))
    if not np.any(np.isnan(w)):
        d["ratio_weighted"] = float(1.0/np.sum(w/(2*S + 1)))
        d["so4_ratio_weighted"] = float(1.0/np.sum(w/((2*S + 1)*(2*I + 1))))
        d["weight_by_S"] = {str(s): float(np.sum(w[S == s]))
                            for s in sorted(set(S))}
    d["states_by_S"] = {str(s): int(np.sum(S == s)) for s in sorted(set(S))}
    return d


def leak(S2, Sp, Sm, m2, rho=None):
    """The part of S^- (and S^+) of the basis outside its span, relative:
    Tr P S^+ (1 - P) S^- P / Tr P S^+ S^- P, and with rho the same
    weighted by the reduced density matrix."""
    m = np.asarray(m2)/2.0
    pm = S2 - np.diag(m*m) + np.diag(m) # P S^+ S^- P
    mp = S2 - np.diag(m*m) - np.diag(m) # P S^- S^+ P
    Lm, Lp = pm - Sp @ Sm, mp - Sm @ Sp
    d = dict(minus=float(np.trace(Lm)/np.trace(pm)),
             plus=float(np.trace(Lp)/np.trace(mp)),
             minus_max=float(np.max(np.linalg.eigvalsh(0.5*(Lm + Lm.T)))),
             transpose=float(np.max(np.abs(Sm - Sp.T))))
    if rho is not None:
        d["minus_weighted"] = float(np.trace(rho @ Lm)/np.trace(rho @ pm))
        d["plus_weighted"] = float(np.trace(rho @ Lp)/np.trace(rho @ mp))
    return d


def basis_report(name, bm, labels, j, rho=None):
    Sp, Sm, SmSp, EmEp = ladders(j)
    lab = np.array(labels)
    m = lab[:, 1]/2.0
    etaz = (lab[:, 0] - (j + 1))/2.0
    S2 = bm(SmSp)
    S2 = 0.5*(S2 + S2.T) + np.diag(m*m + m)
    I2 = bm(EmEp)
    I2 = 0.5*(I2 + I2.T) + np.diag(etaz*etaz + etaz)
    arr, dS, dI, off = analyse(S2, I2, labels, j + 1, rho)
    d = dict(stage="handover", basis=name, bond=j, dS2=dS, dI2=dI,
             **counts(arr, labels))
    d["leak"] = leak(S2, bm(Sp), bm(Sm), lab[:, 1], rho)
    return d, arr


# the Schmidt spectrum, bond by bond, in the graded left basis
store = {}
bonds = list(range(0, min(L - 1, p0 + 6)))
for j in bonds:
    t1 = time.perf_counter()
    Nop, Szop = nrgmps.block_charges(c, j)
    try:
        V, labels = nrgmps.graded_basis(ex.block_matrix(Nop, j),
                                        ex.block_matrix(Szop, j))
    except RuntimeError as err:
        emit(dict(stage="schmidt", bond=j, error=str(err)[:200]))
        continue
    rho = V.T @ E[j + 1] @ V
    bm = lambda op: V.T @ ex.block_matrix(op, j) @ V
    Sp, Sm, SmSp, EmEp = ladders(j)
    lab = np.array(labels)
    m = lab[:, 1]/2.0
    etaz = (lab[:, 0] - (j + 1))/2.0
    S2 = bm(SmSp)
    S2 = 0.5*(S2 + S2.T) + np.diag(m*m + m)
    I2 = bm(EmEp)
    I2 = 0.5*(I2 + I2.T) + np.diag(etaz*etaz + etaz)
    arr, dS, dI, off = analyse(S2, I2, labels, j + 1, rho)
    store["bond%d" % j] = arr
    comm = float(np.linalg.norm(rho @ S2 - S2 @ rho)
                 / (np.linalg.norm(rho)*np.linalg.norm(S2)))
    d = dict(stage="schmidt", bond=j, trace=float(np.trace(rho)),
             dS2=dS, dI2=dI, rho_off=off, comm_rho_S2=comm,
             wmin=float(np.min(arr[:, 0])), t=time.perf_counter() - t1,
             **counts(arr, labels))
    if j == p0:
        d["leak_plain"] = leak(S2, bm(Sp), bm(Sm), lab[:, 1], rho)
    emit(d)

def flipped_outside(p):
    """How far the flipped partner R|GS> lies outside the plain left basis
    at bond p: for every label, the norms sqrt(1 - sigma^2) of the parts
    outside, sigma the singular values of the overlap of the basis with
    the flipped basis of that label. _joined_basis keeps a flipped
    direction when this is above JOIN_TOL."""
    Nop, Szop = nrgmps.block_charges(c, p)
    VA, la = nrgmps.graded_basis(ex.block_matrix(Nop, p),
                                 ex.block_matrix(Szop, p))
    lr = [(q, -s) for (q, s) in la]
    O = ex.overlap(ex.flipped(nrgmps.spin_flip_matrix(c, ex)), p)
    out = []
    for lab in sorted(set(la)):
        a = VA[:, [i for i, x in enumerate(la) if x == lab]]
        b = VA[:, [i for i, x in enumerate(lr) if x == lab]]
        sig = np.linalg.svd(a.T @ O @ b, compute_uv=False)
        out += list(np.sqrt(np.clip(1.0 - sig**2, 0.0, None)))
    out = np.array(out)
    return {">%g" % x: int(np.sum(out > x)) for x in (1e-4, 1e-3, 1e-2,
                                                     1e-1, 0.5)}, \
        float(np.max(out))


# the hand-over bases at k0
Nop, Szop = nrgmps.block_charges(c, p0)
t1 = time.perf_counter()
bmJ, labJ = nrgmps._joined_basis(c, ex, p0, Nop, Szop, flips=())
d, arr = basis_report("joined", bmJ, labJ, p0)
d["flipped_outside"], d["flipped_outside_max"] = flipped_outside(p0)
d["t"] = time.perf_counter() - t1
store["joined"] = arr
emit(d)
if union:
    t1 = time.perf_counter()
    states = [solved[k][0] for k in keys if k != head_key]
    S = info["S"]
    s2 = int(round(2*S)) + 2
    cs, es = ncm.sector_state(fc, head_key[0], s2)
    emit(dict(stage="solve", sector=(head_key[0], s2), energy=es,
              t=time.perf_counter() - t1))
    states.append(cs)
    exports, su2_info = ncm._su2_exports(c, ex, None, states, "measure")
    bmU, labU, nunion = ncm._union_basis(c, exports, p0, {"end": 0},
                                         flip=True, enrich=False,
                                         tol=ncm.ENRICH_TOL, flips=())
    d, arr = basis_report("union", bmU, labU, p0)
    d["nunion"], d["members"] = nunion, su2_info["members"]
    d["states_S2"] = [x["S2"] for x in su2_info["states"]]
    d["t"] = time.perf_counter() - t1
    store["union"] = arr
    emit(d)
np.savez(out + ".npz", **store)
emit(dict(stage="done"))
