# Phase 5 of docs/nh_eigensolver_plan.md: phase5_hard.py with every SVD that numpy's gesdd
# does not converge on saved to CAPTURE_DIR, with its shape, its finite check and whether
# LAPACK's gesvd converges on it, before pyitensor.svd.thin_svd takes over.
#   CAPTURE_DIR=<dir> PYTHONPATH=<repo>/src python3 phase5_capture.py TASK [TASK ...]
import os, sys, time
import numpy as np
import scipy.linalg

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
out = os.environ.get("CAPTURE_DIR", ".")
os.makedirs(out, exist_ok=True)
host = os.uname().nodename.split(".")[0]
_svd = np.linalg.svd
count = [0]


def svd(a, *args, **kwargs):
    try:
        return _svd(a, *args, **kwargs)
    except np.linalg.LinAlgError:
        count[0] += 1
        name = os.path.join(out, "gesdd_fail_%s_%s_%d.npy" % (host, os.getpid(), count[0]))
        np.save(name, a)
        finite = bool(np.all(np.isfinite(a)))
        try:
            s = scipy.linalg.svd(a, compute_uv=False, lapack_driver="gesvd")
            how = "gesvd converges, s_max %.3e s_min %.3e" % (s[0], s[-1])
        except Exception as ex:
            how = "gesvd raises too: %s" % ex
        print("gesdd failure %d at %s: shape %s, %s, finite %s; %s; saved %s"
              % (count[0], time.strftime("%H:%M:%S"), a.shape, a.dtype, finite, how,
                 name))
        sys.stdout.flush()
        raise


np.linalg.svd = svd
import phase5_hard

if __name__ == "__main__":
    for t in sys.argv[1:]:
        phase5_hard.main(t)
    print("gesdd failures in this process: %d" % count[0])
