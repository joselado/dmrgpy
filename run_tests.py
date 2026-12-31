#!/usr/bin/python

# Run the full pytest suite under tests/, then clean up the working
# directories (.mpsfolder, .pychainfolder, .dmrgfolder, ...) that DMRG/ED
# runs leave behind, the same way clean.py does after running examples.
#
#   python run_tests.py                       one process
#   python run_tests.py -j 2                  two processes at once
#   python run_tests.py -j 2 -k "not julia_live"
#
# With -j N the processes share the test files: each one takes the next file
# that no other has taken (tests/conftest.py). Every other argument goes to
# pytest. The return value is not zero when any process failed or died.

import os
import shutil
import subprocess
import sys
import tempfile
import time

pwd = os.path.dirname(os.path.abspath(__file__))


def pop_jobs(args):
    """Take "-j N" or "-jN" out of the arguments"""
    args = list(args)
    for i, a in enumerate(args):
        if a == "-j":
            if i+1 == len(args):
                sys.exit("run_tests.py: -j needs a number of processes")
            n = args[i+1]
            del args[i:i+2]
        elif a.startswith("-j") and a[2:].isdigit():
            n = a[2:]
            del args[i]
        else:
            continue
        if not n.isdigit() or int(n) < 1:
            sys.exit("run_tests.py: -j needs a number of processes")
        return int(n), args
    return 1, args


def run_shared(jobs, args):
    """Run the suite in several processes that share the test files"""
    folder = tempfile.mkdtemp(prefix="dmrgpy_suite_")
    claims = os.path.join(folder, "claims")
    os.mkdir(claims)
    env = dict(os.environ, DMRGPY_SUITE_CLAIMS=claims)
    # one thread each, or the processes slow each other down
    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS",
                 "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS"):
        env.setdefault(name, "1")
    logs = [os.path.join(folder, f"process_{i}.log") for i in range(jobs)]
    print("The output of each process is in", *logs, sep="\n  ", flush=True)
    start = time.time()
    procs = []
    for log in logs:
        with open(log, "w") as fh:
            procs.append(subprocess.Popen(
                [sys.executable, "-u", "-m", "pytest", "tests",
                 "-p", "no:cacheprovider"] + args,
                cwd=pwd, env=env, stdout=fh, stderr=subprocess.STDOUT))
    try:
        codes = [p.wait() for p in procs]
    except KeyboardInterrupt:
        for p in procs:
            p.terminate()
        raise
    for i, (log, code) in enumerate(zip(logs, codes)):
        print(f"\n===== process {i}, exit code {code} =====", flush=True)
        with open(log, errors="replace") as fh:
            shutil.copyfileobj(fh, sys.stdout)
    print(f"\n{jobs} processes, {(time.time()-start)/60:.1f} minutes,"
          f" exit codes {codes}", flush=True)
    ret = next((c for c in codes if c != 0), 0)
    if ret == 0:
        shutil.rmtree(folder, ignore_errors=True)
    return ret


jobs, args = pop_jobs(sys.argv[1:])
if jobs == 1:
    ret = subprocess.call([sys.executable, "-m", "pytest", "tests"] + args,
                          cwd=pwd)
else:
    ret = run_shared(jobs, args)

os.system(f"python \"{os.path.join(pwd, 'clean.py')}\"")

sys.exit(ret)
