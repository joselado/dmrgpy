"""Run cost.py for a list of argument sets, one after the other.
python batch.py "7 3 16 4 0.0 0.1 2000" "7 python 16 4 0.0 0.1 2000" ..."""
import subprocess
import sys

for args in sys.argv[1:]:
    r = subprocess.run([sys.executable, "cost.py"] + args.split(),
                       capture_output=True, text=True)
    lines = [l for l in r.stdout.splitlines() if l.startswith(("eta=", "ns="))]
    print(" ".join(args.split()), "->", lines[-1] if lines else r.stderr[-500:],
          flush=True)
