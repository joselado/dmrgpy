"""Group the full cases of phase5.py into Triton tasks by estimated wall
time, from the walls of the small cases (keep 1000 and 400), scaled as
keep^2; run from the repository root: python groups.py SMALL_OUT NTASKS."""
import os, sys, subprocess
import numpy as np
small = sys.argv[1]
full = subprocess.run([sys.executable, "-W", "ignore", "docs/adaptive_broadening/phase5.py", "list", "--full"],
                      capture_output=True, text=True, env=dict(os.environ, PYTHONPATH="src")).stdout.split()
wall = {}
for f in os.listdir(small):
    if f.endswith(".npz"):
        z = np.load(os.path.join(small, f), allow_pickle=True)
        wall[str(z["case"])] = float(z["wall"])
def est(c):
    m, pt, k = c.split(":")
    kk = k if not k.startswith("ref") else "ref32"
    nzf = 2.0 if k == "ref64" else 1.0
    if pt[0] == "d":
        base = wall.get("%s:d1000:%s" % (m, kk))
        f = (int(pt[1:])/1000.0)**2
    elif pt[0] == "s":
        base = wall.get("%s:s400:%s" % (m, kk))
        f = (int(pt[1:])/400.0)**2
    else:
        base = wall.get("%s:p1000:%s" % (m, kk))
        f = (int(pt[1:])/1000.0)**2
    if base is None and k.endswith("x2"): # twice the plain kind
        b2 = est(c.replace(k, k[:-2]))
        return 2.0*b2
    if base is None:
        print("no base for", c, file=sys.stderr); base = 100.0
    return base*f*nzf
cost = {c: est(c) for c in full}
ntask = int(sys.argv[2])
tasks = [[0.0, []] for _ in range(ntask)]
for c in sorted(full, key=lambda c: -cost[c]): # longest first, least loaded task
    t = min(tasks, key=lambda t: t[0])
    t[0] += cost[c]; t[1].append(c)
tot = sum(cost.values())
print("total %.1f h in %d tasks" % (tot/3600, len(tasks)), file=sys.stderr)
for t in tasks:
    print("%.2f h, %d cases" % (t[0]/3600, len(t[1])), file=sys.stderr)
    print(" ".join(t[1]))
