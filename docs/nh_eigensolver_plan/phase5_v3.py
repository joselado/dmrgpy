# Phase 5 of docs/nh_eigensolver_plan.md: the tasks of phase5_hard.py on itensor_version=3
# instead of "python", to separate the cost of the backend from the cost of the method.
#   MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=<repo>/src taskset -c 2 python3 phase5_v3.py TASK
import os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import phase5_hard


def mps_chain(make, n, maxm):
    ch, h = make(n) if n is not None else make()
    ch.setup_cpp(version=3)
    ch.maxm, ch.cutoff = maxm, 1e-12
    ch.set_hamiltonian(h)
    return ch, h


phase5_hard.mps_chain = mps_chain

if __name__ == "__main__":
    for t in sys.argv[1:]:
        phase5_hard.main(t)
