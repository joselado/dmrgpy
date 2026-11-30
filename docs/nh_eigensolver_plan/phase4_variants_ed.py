"""Phase 4, the Hatano-Nelson chain with open ends at t_r/t_l = 0.05, 10
sites, four levels, tol 1e-6, ED vectors: three ways to build the pairs of
a group of distinct levels joined by kappa*r, from the same right and left
runs. (a) the pick: the left states rotated so that L'^dag R = 1 in the
group. (b) the rotation only inside the Ritz tie window, each other left
state kept and scaled to <l|r> = 1. (c) the two-sided Rayleigh-Ritz in the
group: the eigenvectors of L^dag H R y = theta L^dag R y, both sides
changed. Each with the residuals of both sides at its energy, kappa, and
the distance to the exact level."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "../../src"))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "../../tests"))
import numpy as np, scipy.linalg as dlg
from dmrgpy.algebra import algebra, blockdavidson as bd
from test_block_davidson import hatano_nelson, nonreciprocal_chain, dense

for name, fn, tol in [("Hatano-Nelson 0.05", hatano_nelson, 1e-6),
                      ("Hatano-Nelson 0.2", lambda: hatano_nelson(tr=0.2), 1e-6),
                      ("non-reciprocal", nonreciprocal_chain, 1e-6)]:
    ch, h = fn()
    A = dense(ch, h); Ad = A.conj().T
    w, VL, VR = dlg.eig(A, left=True, right=True)
    o = algebra.eigen_order(w)
    kex = np.array([np.linalg.norm(VL[:, k]) * np.linalg.norm(VR[:, k])
                    / abs(np.vdot(VL[:, k], VR[:, k])) for k in range(len(w))])
    rscale, e_id = bd._scale(h)
    print("==", name, "tol", tol, "lowest", np.round(w[o[:5]], 6))
    for seed in range(3):
        es, R, rs, _ = bd.block_davidson(ch, h, 4, tol=tol, seed=seed, mode="ED")
        ra = rs * (rscale + abs(es - e_id))
        el, L, rls, _ = bd.block_davidson(ch, h.get_dagger(), 4, tol=tol, seed=seed,
                mode="ED", targets=np.conj(es), target_residuals=ra)
        rl = rls * (rscale + abs(el - np.conj(e_id)))
        R = np.array([r.v for r in R]).T; L = np.array([l.v for l in L]).T
        M = L.conj().T @ R; G = L.conj().T @ L
        groups, X, kappa, ass = bd.pair_left_right(es, ra, el, rl, M, G)
        def report(tag, E, Rv, Lv):
            out = []
            for i in range(len(E)):
                r, l = Rv[:, i], Lv[:, i]
                sc = rscale + abs(E[i] - e_id)
                rr = np.linalg.norm(A @ r - E[i] * r) / np.linalg.norm(r) / sc
                lr = np.linalg.norm(Ad @ l - np.conj(E[i]) * l) / np.linalg.norm(l) / sc
                k = np.linalg.norm(l) * np.linalg.norm(r) / abs(np.vdot(l, r))
                j = o[:6][int(np.argmin(abs(w[o[:6]] - E[i])))]
                out.append("r %.0e l %.0e kappa %.1e (exact %.1e) dist %.1e"
                           % (rr, lr, k, kex[j], abs(w[j] - E[i])))
            B = Lv.conj().T @ Rv
            off = np.abs(B - np.diag(np.diag(B))).max() / np.abs(np.diag(B)).min()
            print("  %s  max|offdiag|/min|diag| of L^dag R %.1e" % (tag, off))
            for s in out: print("    " + s)
        print(" seed", seed, "groups", [g[0] for g in groups],
              "one-sided dist", ["%.0e" % min(abs(w[o[:6]] - e)) for e in es])
        # (a) the pick
        La = np.zeros_like(R)
        for (ri, li), Xg in zip(groups, X):
            for a, i in enumerate(ri):
                v = L[:, li] @ Xg[:, a]; La[:, i] = v / np.conj(np.vdot(v, R[:, i]))
        Ea = np.array([np.vdot(La[:, i], A @ R[:, i]) for i in range(4)])
        report("(a) rotate in the kappa*r group", Ea, R, La)
        # (b) rotation only inside the tie window
        g2, X2, _, _ = bd.pair_left_right(es, 0 * ra, el, 0 * rl, M, G)
        Lb = np.zeros_like(R)
        for (ri, li), Xg in zip(g2, X2):
            for a, i in enumerate(ri):
                v = L[:, li] @ Xg[:, a]; Lb[:, i] = v / np.conj(np.vdot(v, R[:, i]))
        Eb = np.array([np.vdot(Lb[:, i], A @ R[:, i]) for i in range(4)])
        report("(b) rotate in the tie window only", Eb, R, Lb)
        # (c) two-sided Rayleigh-Ritz in each kappa*r group
        Rc, Lc, Ec = np.zeros_like(R), np.zeros_like(R), np.zeros(4, complex)
        for ri, li in groups:
            T = L[:, li].conj().T @ A @ R[:, ri]; Mg = L[:, li].conj().T @ R[:, ri]
            if len(li) != len(ri): raise SystemExit("rectangular")
            th, VLs, VRs = dlg.eig(T, Mg, left=True, right=True)
            # assign the new pairs to the old slots by value
            from scipy.optimize import linear_sum_assignment
            a, b = linear_sum_assignment(np.abs(es[ri][:, None] - th[None, :]))
            for x, y in zip(a, b):
                i = ri[x]
                r = R[:, ri] @ VRs[:, y]; r = r / np.linalg.norm(r)
                l = L[:, li] @ VLs[:, y]; l = l / np.conj(np.vdot(l, r))
                Rc[:, i], Lc[:, i], Ec[i] = r, l, np.vdot(l, A @ r)
        report("(c) two-sided Rayleigh-Ritz in the group", Ec, Rc, Lc)
