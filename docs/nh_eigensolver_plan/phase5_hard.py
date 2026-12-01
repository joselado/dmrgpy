# Phase 5 of docs/nh_eigensolver_plan.md: the hard cases, one task per call.
#   MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=<repo>/src python3 phase5_hard.py TASK [TASK ...]
# A TASK is CASE:SEED, CASE one of
#   probe16_mMAXM   the PT chain at 16 sites, block_davidson_pairs up to the first restart of
#                   the right run, with the peak memory and the time read there
#   ptN_mMAXM       the PT chain at N sites, block_davidson_pairs for four levels, against
#                   ED, get_nh_levels() and nhdmrg() at the same maxm
#   nonrec14_mMAXM  the non-reciprocal chain at 14 sites, three levels, against ED
#   lindN_mMAXM     the driven XXZ Lindbladian of N sites, four levels, against ED and
#                   get_krylov_spectrum()
# Every number of a pair is the measured one of block_davidson_pairs (module docstring of
# algebra/blockdavidson.py). Peak memory is ru_maxrss of the process, so tasks run one per
# process.
import os, sys, time, resource, warnings
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "../../tests"))
import numpy as np
import scipy.sparse as sp, scipy.sparse.linalg as slg
from dmrgpy.algebra import algebra, blockdavidson as bd
from test_block_davidson import pt_chain, nonreciprocal_chain, driven_xxz


def peak_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.


def exact_levels(make, n, k=40):
    """The k levels of smallest real part by scipy eigs on the sparse matrix (dense eig
    below 4097 states), in eigen_order."""
    ch, h = make(n) if n is not None else make()
    m = sp.csr_matrix(ch.get_ED_obj().MO2matrix(h))
    if m.shape[0] <= 4096:
        w = np.linalg.eigvals(m.toarray())
    else:
        w = slg.eigs(m, k=k, which="SR", tol=0, ncv=3 * k)[0]
    return w[algebra.eigen_order(w)]


def mps_chain(make, n, maxm):
    ch, h = make(n) if n is not None else make()
    ch.setup_python()
    ch.maxm, ch.cutoff = maxm, 1e-12
    ch.set_hamiltonian(h)
    return ch, h


def match(es, wo, cert, rscale, e_id, depth=40):
    """For each returned value the nearest exact level not taken yet, its distance and the
    ratio to the absolute certificate; and how many of the returned values sit on the
    lowest levels, as sets by real part (a tie with a returned level counts)."""
    left = list(wo[:depth])
    out = []
    for e, c in zip(es, cert):
        d = np.abs(np.array(left) - e)
        k = int(np.argmin(d))
        out.append((left.pop(k), d[k], d[k] / (c * (rscale + abs(e - e_id)))))
    return out


def report_pairs(tag, es, info, wo, rscale, e_id, dt, ws):
    ri, li = info["right_info"], info["left_info"]
    print("%s: %.0f s, products %d + %d, peak %.0f MB, groups %s" % (tag, dt, ri["nmv"],
          li["nmv"], peak_mb(), [g[0] for g in info["groups"]]))
    for w in ws: print("   warning:", str(w.message)[:220])
    for (lev, d, ratio), e, c, rr, lr, k, one in zip(
            match(es, wo, info["residuals"], rscale, e_id), es, info["residuals"],
            info["right_residuals"], info["left_residuals"], info["kappa"], info["one_sided"]):
        print("   E %+.8f%+.8fj cert %.1e (r %.1e l %.1e) kappa %.3g kappa*r %.1e | level "
              "%+.8f%+.8fj dist %.1e (%.2g cert) one-sided dist %.1e"
              % (e.real, e.imag, c, rr, lr, k, k * c, lev.real, lev.imag, d, ratio,
                 abs(lev - one)))
    sys.stdout.flush()


def run_pairs(make, n, maxm, nwant, seed, wo):
    ch, h = mps_chain(make, n, maxm)
    rscale, e_id = bd._scale(h)
    t0 = time.time()
    with warnings.catch_warnings(record=True) as ws:
        warnings.simplefilter("always")
        try:
            es, R, L, info = bd.block_davidson_pairs(ch, h, nwant, mps=True, seed=seed)
        except Exception:
            for w in ws: print("   warning before the error:", str(w.message)[:220])
            sys.stdout.flush()
            raise
    report_pairs("block_davidson_pairs", es, info, wo, rscale, e_id, time.time() - t0, ws)
    return ch, h


class _Stop(Exception): pass


def probe(n, maxm, seed):
    """Up to the first restart of the right run: the basis is rebuilt there, so the second
    _MPSBasis is the restart."""
    count = [0]
    init = bd._MPSBasis.__init__
    def spy(self, *a, **k):
        count[0] += 1
        if count[0] == 2:
            print("restart reached: %.0f s, products %d, peak %.0f MB"
                  % (time.time() - t0, prev[0].nmv, peak_mb()))
            sys.stdout.flush()
            raise _Stop()
        init(self, *a, **k)
        prev[0] = self
    prev = [None]
    ch, h = mps_chain(pt_chain, n, maxm)
    bd._MPSBasis.__init__ = spy
    t0 = time.time()
    try:
        bd.block_davidson_pairs(ch, h, 4, mps=True, seed=seed)
        print("no restart: %.0f s, peak %.0f MB" % (time.time() - t0, peak_mb()))
    except _Stop:
        pass
    finally:
        bd._MPSBasis.__init__ = init


def main(task):
    case, seed = task.split(":")
    seed = int(seed)
    name, m = case.split("_m")
    maxm = int(m)
    print("=== task %s (maxm %d, seed %d), pid %d" % (task, maxm, seed, os.getpid()))
    sys.stdout.flush()
    if name == "probe16":
        probe(16, maxm, seed)
        return
    if name.startswith("pt"):
        n = int(name[2:])
        wo = exact_levels(pt_chain, n)
        print("exact lowest:", np.round(wo[:20], 6))
        ch, h = run_pairs(pt_chain, n, maxm, 4, seed, wo)
        rscale, e_id = bd._scale(h)
        # get_nh_levels and nhdmrg on a fresh chain at the same maxm
        ch, h = mps_chain(pt_chain, n, maxm)
        np.random.seed(seed)
        t0 = time.time()
        with warnings.catch_warnings(record=True) as ws:
            warnings.simplefilter("always")
            el, rl = ch.get_nh_levels()
        print("get_nh_levels: %.0f s, %d levels, peak %.0f MB" % (time.time() - t0, len(el),
              peak_mb()))
        for w in ws: print("   warning:", str(w.message)[:220])
        for e, r in zip(el, rl):
            print("   E %+.8f%+.8fj r %.1e dist %.1e" % (e.real, e.imag, r,
                  np.min(np.abs(wo - e))))
        ch, h = mps_chain(pt_chain, n, maxm)
        t0 = time.time()
        with warnings.catch_warnings(record=True) as ws:
            warnings.simplefilter("always")
            try:
                e, psil, psir = ch.nhdmrg()
                print("nhdmrg: %.0f s, E %+.8f%+.8fj dist %.1e, peak %.0f MB"
                      % (time.time() - t0, e.real, e.imag, np.min(np.abs(wo - e)), peak_mb()))
            except Exception as ex:
                print("nhdmrg: raised after %.0f s: %s" % (time.time() - t0, str(ex)[:200]))
        for w in ws: print("   warning:", str(w.message)[:220])
    elif name == "nonrec14":
        wo = exact_levels(nonreciprocal_chain, 14)
        print("exact lowest:", np.round(wo[:8], 6))
        run_pairs(nonreciprocal_chain, 14, maxm, 3, seed, wo)
    elif name.startswith("lind"):
        n = int(name[4:])
        make = lambda: driven_xxz(n)
        wo = exact_levels(make, None)
        print("exact lowest:", np.round(wo[:8], 6))
        run_pairs(make, None, maxm, 4, seed, wo)
        ch, h = mps_chain(make, None, maxm)
        t0 = time.time()
        with warnings.catch_warnings(record=True) as ws:
            warnings.simplefilter("always")
            ev, res, obs = ch.get_krylov_spectrum(exact_residuals=True)
        ev = -np.asarray(ev) # the eigenvalues of G = -H: the energies are -ev
        print("get_krylov_spectrum: %.0f s, peak %.0f MB" % (time.time() - t0, peak_mb()))
        for w in ws: print("   warning:", str(w.message)[:220])
        for e, r in zip(ev[:8], res[:8]):
            print("   E %+.8f%+.8fj r %.1e dist %.1e" % (e.real, e.imag, r,
                  np.min(np.abs(wo - e))))
    else:
        raise SystemExit("unknown case " + case)


if __name__ == "__main__":
    for t in sys.argv[1:]:
        main(t)
