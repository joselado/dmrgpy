# Audit, 2026-12-13: seven-lens hole hunt of the cluster NRG with an MPS head

This hunt ran in the night of 2026-12-12 to 2026-12-13 on commit
`11de86a7`, a clean tree, over the 37 commits `a826799c..11de86a7`, which
are all on the cluster NRG with an MPS head (`nrgclustermps.py`,
`nrgmps.py`, `pyitensor/task.py`, `pyitensor/backend.py`). Seven Opus
hunters read the code and wrote repro scripts without running them, as
the author asked on 2026-11-15; the lead ran every script, on a frozen
copy of `11de86a7` with its compiled extensions once the fixes started,
and every finding below was handed to a reviewer briefed to refute it.
Five lenses hunted bugs and two hunted speed. One finding, the first,
came from a measurement of the lead and was diagnosed by a Fable agent.
Refuted candidates are listed at the end without their scripts.

This file is the evidence, not a task list. Each finding keeps its repro
and gains a **Status** line. The outputs below are the outputs that ran,
with the warning lines and the shell job lines left out.

## The seven lenses

| Lens | Brief |
|---|---|
| `scan` | the head chain, its order, the charge scan, sector=, the states joined at T > 0 |
| `su2` | the hand-over basis, the SU(2) closure, the union and its flip images, the real gauge |
| `task` | the correctness of TASK on the head: block Krylov, the stop on the curve, the join |
| `certificates` | the certificates of head_tail_poles, cluster_poles, cluster_didv, didv_from_twists |
| `deferred` | TASK in two stages: the pending data, finish_task, its checks |
| `perf-task` | the cost of TASK on "python" |
| `perf-head` | the cost of the rest of a twist: sector solves, hand-over, tail |

## Scope

Out of scope by construction: the vendored ITensor and TDVP folders, the
legacy quirks of `.claude/rules/cpp-backend.md`, the open
`docs/known_issue_*.md` items, everything recorded in an earlier
`docs/audit_*.md` record, and `julia_live`. Already known and not new:
basis_change re-solves the half head from one cold start
(`docs/new_methods/impurity_cluster_nrg/reproducible_head_design.md`),
and the sector solves of a 34-site head vary by 5e-3 to 1.3e-2 from
start to start. Every repro ran as

```bash
MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=<this worktree>/src python3 <script>
```

with at most two such processes at once and 4 GB each.

## Findings

### 1. A truncated cluster head with 2Sz = 0 hands over its up or its down spectrum, chosen by the start: two curves 4.3e-2 of the peak apart, and 0.26 or 0.33 of the peak off the exact route where the closed basis is 0.156

`bug` &middot; severity **HIGH** &middot; CONFIRMED &middot; lead, diagnosed by a Fable agent

**Status**: FIXED. `nrgclustermps.handover_shell` gives every head the
joined basis with `basis="joined"`, and `nrgmps.head_tail_poles` takes
`symmetric="auto"` as closed for every 2Sz at B = 0. NUMBERS CHANGE (see
the table below and `docs/numerical_changes.md`). Pinned by
`tests/test_audit_2026_12_13_handover.py`. The choice between keeping
the closure, reverting it, a new cut and a new "python" truncation was
handed to a Fable agent as the author's delegate, which kept the closure
on both backends: it is closer to the exact route in every measured row,
and it removes the outcome chosen by the start on v3 (4.4e-2 to 1.7e-4).
It costs reproducibility on "python": the number of flipped directions
it joins follows the truncation of "python", which does not respect
degenerate multiplets, so its curve moves with the start by up to 8.9e-2
of the peak at maxm 32 (3.6e-2 with the plain basis), and on the trimer
of the backend test v3 and "python" now differ by 3.3e-2 (3.2e-3), with
"python" the closer one to the exact route. The tests of both were
measured again and re-bounded; see "Left open".

**Where**: `nrgclustermps.py` `handover_shell` (the branch
`basis == "joined" and c.head_sector["Sz"] != 0`), `nrgmps.py`
`head_tail_poles` (`symmetric = ... and s2 != 0`).

Three identical calls of `cluster_poles` in one process, on the dimer of
`tests/test_nrgclustermps_api.py` at maxm 32 and keep 200, gave two
results: call 0 had 2200 tail poles and a total weight of 0.90731, calls
1 and 2 had 2199 poles and 0.90196, with the head energy equal to 1e-15.
A second process gave the same three numbers, so on v3 the outcome
followed the position of the call; on "python" it followed start noise.

```python
import sys, warnings
sys.path.insert(0, "<repo>/tests")
import numpy as np
from dmrgpy import nrgclustermps, nrgspectral
from test_nrgclustermps import hcluster
from test_nrgclustermps_api import GAMMA, KW as API, MODEL, TIPS, V, Z, ES
warnings.simplefilter("ignore")
kw = dict(API, z=Z, nkry=20, maxm=32, keep=200)
version = sys.argv[1]
version = int(version) if version == "3" else version
curves = []
for k in range(3):
    r = nrgclustermps.cluster_poles(hcluster(MODEL), V, GAMMA, TIPS, itensor_version=version, **kw)
    key = sorted(r.by_operator)[0]
    om, wt = r.by_operator[key]
    om, wt = np.asarray(om), np.asarray(wt)
    nt = len(np.asarray(r.tail.by_operator[key][0])) if hasattr(r, "tail") and hasattr(r.tail, "by_operator") else None
    curves.append((om, wt))
    print("call %d: head E %.15f, poles %d, tail poles %s, sum w %.12f, chi %s, states %s" % (
        k, float(getattr(r, "head_energy", np.nan)), len(om), nt, wt.sum(), getattr(r, "chi", None),
        getattr(r, "states", None)), flush=True)
grid = np.linspace(-0.3, 0.3, 601)
def cv(om, wt, b=0.02):
    return (wt[None, :]/np.pi*b/((grid[:, None]-om[None, :])**2+b*b)).sum(1)
c = [cv(*x) for x in curves]
pk = np.max(np.abs(c[0]))
print("diff 0-1 %.3g, 0-2 %.3g, 1-2 %.3g (of the peak, Lorentzian b 0.02)" % (
    np.max(np.abs(c[0]-c[1]))/pk, np.max(np.abs(c[0]-c[2]))/pk, np.max(np.abs(c[1]-c[2]))/pk))
```

```
call 0: head E -2.529639712341928, poles 2137, tail poles 2200, sum w 0.907312119025, chi 32, states []
call 1: head E -2.529639712341928, poles 2137, tail poles 2199, sum w 0.901960760473, chi 32, states []
call 2: head E -2.529639712341927, poles 2137, tail poles 2199, sum w 0.901960760470, chi 32, states []
diff 0-1 0.0439, 0-2 0.0439, 1-2 2.01e-09 (of the peak, Lorentzian b 0.02)
```

```
call 0: head E -2.529639712341928, poles 2137, tail poles 2200, sum w 0.907312119025, chi 32, states []
call 1: head E -2.529639712341928, poles 2137, tail poles 2199, sum w 0.901960760473, chi 32, states []
call 2: head E -2.529639712341927, poles 2137, tail poles 2199, sum w 0.901960760470, chi 32, states []
diff 0-1 0.0439, 0-2 0.0439, 1-2 2.01e-09 (of the peak, Lorentzian b 0.02)
```

```
call 0: head E -2.529635224925831, poles 2137, tail poles 2199, sum w 0.901853625624, chi 32, states []
call 1: head E -2.529640216219354, poles 2137, tail poles 2200, sum w 0.907218844457, chi 32, states []
call 2: head E -2.529638907002894, poles 2137, tail poles 2199, sum w 0.901849560625, chi 32, states []
diff 0-1 0.0459, 0-2 0.000177, 1-2 0.0459 (of the peak, Lorentzian b 0.02)
```

The keep cut of the tail, the ground manifold of the last shell and the
Schmidt values were the same in both outcomes. The mechanism: a truncated
head with 2Sz = 0 is not an eigenstate of the flip of all spins
R = exp(-i pi S^y_tot), so two starts of one sector reach |GS> and R|GS>
at one energy. The plain left basis of each is not closed under R, and
since the tail holds a^dag_{u up} only, the two hand over the up and the
down spectrum. The v3 start seed is `1234 + 104729*count` of a session
counter, which is why the outcome followed the call position. The basis
for 2Sz != 0 was already closed under R (2026-11-14), and so was a head
with members or joined states; a bare 2Sz = 0 head at T = 0 was left with
the plain basis on purpose, on the reasoning that it is a singlet. The
three measurements of the Fable agent decide it:

```python
"""m1: is the truncated 2Sz = 0 head an eigenstate of the spin flip
R = exp(-i pi S^y_tot), and is the head of one call the R image of the head
of another call?

Usage: python fable_m1.py 3 [nshift]     (or "python" for the backend)
nshift (default 0): cluster_poles calls with starts=1 made before the three
measured calls. They only move the session counter of v3
(next_sector_seed_base), so the class of each call position should change
with nshift if the class follows the seed and not the position.

Three calls with task=False, as sztrace.py. The heads are kept and read
after the three calls, so the sequence of sessions is that of sztrace.py.

PREDICTIONS
A  (the truncated head breaks R; the two outcomes are psi and R psi):
   - 1 - |<psi|R|psi>| and <S^z_j> are far above roundoff, <S^z_j> has
     opposite signs in the two classes;
   - the left basis at the hand-over bond (after site p = no + k0 = 3) is
     not closed under R: singular values of <a|R|b> below 1;
   - calls of different tail weight: 1 - |<psi_a|R|psi_b>| is orders below
     1 - |<psi_a|psi_b>|; calls of equal weight: the reverse.
B  (the head is R symmetric and the same in every call; a cut downstream
   decides): all R defects at roundoff, <S^z_j> = 0, both overlaps 1.
C  (two unrelated states of equal energy, a cut inside a multiplet at the
   hand-over bond): neither overlap is 1; the label counts at the bond
   differ between calls.

The computed verdict is set for v3, whose solves agree to 1e-15 (ROUND).
On "python" the solves differ by 5e-6 in energy, so read the numbers.
"""
import sys
import warnings
sys.path.insert(0, "<11de86a7>/tests")
import numpy as np
from dmrgpy import nrgclustermps as ncm, nrgmps
from test_nrgclustermps import hcluster
from test_nrgclustermps_api import GAMMA, KW as API, MODEL, TIPS, V, Z
warnings.simplefilter("ignore")
kw = dict(API, z=Z, nkry=20, maxm=32, keep=200, task=False)
version = sys.argv[1] if len(sys.argv) > 1 else "3"
version = 3 if version == "3" else version
nshift = int(sys.argv[2]) if len(sys.argv) > 2 else 0
NCALLS = 3
ROUND = 1e-8 # an R defect below this is roundoff or the accuracy of the solve

for _ in range(nshift): # moves the seed counter only
    ncm.cluster_poles(hcluster(MODEL), V, GAMMA, TIPS, itensor_version=version,
                      **dict(kw, starts=1))

heads = []
_h0 = ncm.head_tail_poles
def grab(c, k0, tips, **k):
    heads.append((c, k0))
    return _h0(c, k0, tips, **k)
ncm.head_tail_poles = grab

weights = []
for k in range(NCALLS):
    r = ncm.cluster_poles(hcluster(MODEL), V, GAMMA, TIPS,
                          itensor_version=version, **kw)
    key = sorted(r.by_operator)[0]
    weights.append(float(np.sum(r.by_operator[key][1])))
ncm.head_tail_poles = _h0


def norm_inner(a, b):
    """<a|b> of two lists of site arrays, normalized."""
    return nrgmps._mps_inner(a, b)/np.sqrt(
        abs(nrgmps._mps_inner(a, a))*abs(nrgmps._mps_inner(b, b)))


exs, exrs, broken = [], [], []
for k, (c, k0) in enumerate(heads):
    ex = nrgmps.Export(c)
    exr = ex.flipped(nrgmps.spin_flip_matrix(c, ex))
    exs.append(ex)
    exrs.append(exr)
    L = ex.L
    p = len(c.impurity) + k0 # handover_shell: block = sites 0..p
    nrm = float(np.real(ex.overlap(ex, L - 1)[0, 0]))
    rexp = float(np.real(ex.overlap(exr, L - 1)[0, 0]))/nrm
    sz = [float(np.real(ex.block_matrix(c.Sz[j], L - 1)[0, 0]))/nrm
          for j in range(L)]
    defect = []
    for j in range(L - 1):
        sv = np.linalg.svd(ex.overlap(exr, j), compute_uv=False)
        defect.append(1.0 - float(sv.min()))
    print("call %d: head E %.15f, sum w %.12f, chi at the hand-over bond "
          "(after site %d) %d" % (k, c.head_energy, weights[k], p, ex.chi(p)))
    sec = (c.head_sector["Nf"], c.head_sector["Sz"])
    print("  solves of the sector %s in the scan, in order (maxm, energy); "
          "the lowest is kept, the first one on a tie: %s"
          % (sec, " ".join("(%d, %.15f)" % (x["maxm"], x["energy"])
                           for x in c.head_scan["solves"][sec])))
    print("  1 - |<psi|R|psi>| = %.3e" % (1.0 - abs(rexp)))
    print("  <S^z_j>, j = 0..%d: %s" % (L - 1, " ".join("%+.3e" % x
                                                        for x in sz)))
    print("  R defect of the left basis after site j (1 - smallest singular "
          "value of <a|R|b>): %s" % " ".join("%.2e" % x for x in defect))
    # by label at the hand-over bond
    Nop, Szop = nrgmps.block_charges(c, p)
    VA, la = nrgmps.graded_basis(ex.block_matrix(Nop, p),
                                 ex.block_matrix(Szop, p))
    O = ex.overlap(exr, p)
    unequal, worst = [], (0.0, None)
    for (q, s) in sorted(set(la)):
        ia = [i for i, x in enumerate(la) if x == (q, s)]
        ib = [i for i, x in enumerate(la) if x == (q, -s)]
        if len(ia) != len(ib):
            unequal.append(((q, s), len(ia), len(ib)))
            continue
        sv = np.linalg.svd(VA[:, ia].T @ O @ VA[:, ib], compute_uv=False)
        d = 1.0 - float(sv.min())
        if d > worst[0]:
            worst = (d, (q, s))
    counts = {}
    for lab in la:
        counts[lab] = counts.get(lab, 0) + 1
    print("  labels (Q, 2Sz): states at the hand-over bond: %s"
          % sorted(counts.items()))
    print("  labels whose partner (Q, -2Sz) has another number of states "
          "(the flip average skips them): %s" % (unequal or "none"))
    print("  largest R defect of a label with equal counts: %.2e at %s"
          % worst, flush=True)
    broken.append(max(defect) > ROUND or abs(1.0 - abs(rexp)) > ROUND)

print()
relation = {}
for a in range(NCALLS):
    for b in range(a + 1, NCALLS):
        d_same = 1.0 - abs(norm_inner(exs[a].As, exs[b].As))
        d_flip = 1.0 - abs(norm_inner(exs[a].As, exrs[b].As))
        p = len(heads[a][0].impurity) + heads[a][1]
        s_same = np.linalg.svd(exs[a].overlap(exs[b], p), compute_uv=False)
        s_flip = np.linalg.svd(exs[a].overlap(exrs[b], p), compute_uv=False)
        if max(d_same, d_flip) < ROUND:
            rel = "same state, R symmetric"
        elif d_flip < 1e-2*d_same:
            rel = "R partner"
        elif d_same < 1e-2*d_flip:
            rel = "same state"
        else:
            rel = "neither"
        relation[(a, b)] = rel
        print("calls %d, %d: 1 - |<a|b>| = %.3e, 1 - |<a|R|b>| = %.3e; "
              "hand-over spans: 1 - min sv direct %.2e, flipped %.2e; "
              "sum w differ by %.3e -> %s"
              % (a, b, d_same, d_flip, 1.0 - s_same.min(), 1.0 - s_flip.min(),
                 abs(weights[a] - weights[b]), rel))

gap = max(weights) - min(weights)
two = gap > 1e-6
consistent = all(
    (rel == "R partner") == (abs(weights[a] - weights[b]) > 0.5*gap)
    for (a, b), rel in relation.items()) if two else False
if not any(broken):
    verdict = ("B: every head is R symmetric to %.0e, so the head is not "
               "the source; look downstream of the hand-over" % ROUND)
elif two and consistent and all(rel != "neither" for rel in relation.values()):
    verdict = ("A: the truncated head breaks the spin flip, and calls of "
               "different weight hold psi and R psi")
elif not two:
    verdict = ("the heads break R but the three calls gave one outcome here; "
               "run again with another nshift")
else:
    verdict = ("C or mixed: the heads break R but the pairs are not all "
               "'same' or 'R partner' in step with the weights; read the "
               "label counts above")
print("VERDICT:", verdict)
```

```
call 0: head E -2.529639712341928, sum w 0.356125870361, chi at the hand-over bond (after site 3) 32
  solves of the sector (8, 0) in the scan, in order (maxm, energy); the lowest is kept, the first one on a tie: (32, -2.529639712341928) (32, -2.529639712341926)
  1 - |<psi|R|psi>| = 7.824e-06
  <S^z_j>, j = 0..7: -6.736e-05 +1.233e-05 -2.105e-05 +5.639e-06 -1.303e-05 +1.424e-05 +2.540e-06 +6.669e-05
  R defect of the left basis after site j (1 - smallest singular value of <a|R|b>): 0.00e+00 2.22e-16 1.91e-06 1.00e+00 1.00e+00 7.58e-04 1.58e-05
  labels (Q, 2Sz): states at the hand-over bond: [((2, -2), 1), ((2, 0), 3), ((2, 2), 1), ((3, -3), 1), ((3, -1), 3), ((3, 1), 3), ((4, -2), 3), ((4, 0), 7), ((4, 2), 3), ((5, -1), 3), ((5, 1), 3), ((6, 0), 1)]
  labels whose partner (Q, -2Sz) has another number of states (the flip average skips them): [((3, -3), 1, 0)]
  largest R defect of a label with equal counts: 8.82e-04 at (4, 2)
call 1: head E -2.529639712341928, sum w 0.350529964906, chi at the hand-over bond (after site 3) 32
  solves of the sector (8, 0) in the scan, in order (maxm, energy); the lowest is kept, the first one on a tie: (32, -2.529639712341928) (32, -2.529639620273546)
  1 - |<psi|R|psi>| = 7.824e-06
  <S^z_j>, j = 0..7: +6.736e-05 -1.233e-05 +2.105e-05 -5.639e-06 +1.303e-05 -1.424e-05 -2.540e-06 -6.669e-05
  R defect of the left basis after site j (1 - smallest singular value of <a|R|b>): 1.11e-16 4.44e-16 1.91e-06 1.00e+00 1.00e+00 7.58e-04 1.58e-05
  labels (Q, 2Sz): states at the hand-over bond: [((2, -2), 1), ((2, 0), 3), ((2, 2), 1), ((3, -1), 3), ((3, 1), 3), ((3, 3), 1), ((4, -2), 3), ((4, 0), 7), ((4, 2), 3), ((5, -1), 3), ((5, 1), 3), ((6, 0), 1)]
  labels whose partner (Q, -2Sz) has another number of states (the flip average skips them): [((3, 3), 1, 0)]
  largest R defect of a label with equal counts: 8.82e-04 at (4, 2)
call 2: head E -2.529639712341927, sum w 0.350529964910, chi at the hand-over bond (after site 3) 32
  solves of the sector (8, 0) in the scan, in order (maxm, energy); the lowest is kept, the first one on a tie: (32, -2.529639712341927) (32, -2.529639712341927)
  1 - |<psi|R|psi>| = 7.824e-06
  <S^z_j>, j = 0..7: +6.736e-05 -1.233e-05 +2.105e-05 -5.639e-06 +1.303e-05 -1.424e-05 -2.540e-06 -6.669e-05
  R defect of the left basis after site j (1 - smallest singular value of <a|R|b>): 1.11e-16 3.33e-16 1.91e-06 1.00e+00 1.00e+00 7.58e-04 1.58e-05
  labels (Q, 2Sz): states at the hand-over bond: [((2, -2), 1), ((2, 0), 3), ((2, 2), 1), ((3, -1), 3), ((3, 1), 3), ((3, 3), 1), ((4, -2), 3), ((4, 0), 7), ((4, 2), 3), ((5, -1), 3), ((5, 1), 3), ((6, 0), 1)]
  labels whose partner (Q, -2Sz) has another number of states (the flip average skips them): [((3, 3), 1, 0)]
  largest R defect of a label with equal counts: 8.82e-04 at (4, 2)

calls 0, 1: 1 - |<a|b>| = 7.824e-06, 1 - |<a|R|b>| = 0.000e+00; hand-over spans: 1 - min sv direct 1.00e+00, flipped 7.77e-16; sum w differ by 5.596e-03 -> R partner
calls 0, 2: 1 - |<a|b>| = 7.824e-06, 1 - |<a|R|b>| = 1.110e-16; hand-over spans: 1 - min sv direct 1.00e+00, flipped 7.77e-16; sum w differ by 5.596e-03 -> R partner
calls 1, 2: 1 - |<a|b>| = -2.220e-16, 1 - |<a|R|b>| = 7.824e-06; hand-over spans: 1 - min sv direct 1.22e-15, flipped 1.00e+00; sum w differ by 4.213e-12 -> same state
VERDICT: A: the truncated head breaks the spin flip, and calls of different weight hold psi and R psi
```

```python
"""m2: the swap. The tail computes a^dag_{u up} only. On the hand-over
basis R B the up spectrum is the down spectrum of B (H commutes with R,
R c_up R^dag = c_dn), so the tail from export=ex.flipped(u) is the down
spectrum of the same head.

Usage: python fable_m2.py 3      (or "python")

Three calls with task=False, heads kept and read after the calls. For each
head: the tail weight and curve on B (the route) and on R B.

PREDICTIONS
A  (the head breaks R; outcomes are psi and R psi): inside every call the
   weight on B and on R B differ by the gap between the two outcomes
   (0.3561 against 0.3505 through the join, about 1.6%), and between two
   calls of different outcome they swap: w_B(a) = w_RB(b) and
   w_RB(a) = w_B(b) to the accuracy of the solves (1e-8 or better on v3).
B  (the basis is closed under R): w_B = w_RB to roundoff in every call,
   while w_B still differs between calls.
C  (unrelated states): the two weights of a call differ or not, but they
   do not swap between calls.

"route sum w" is the result of cluster_poles(task=False), the tail poles
below w_join (the step of _join_poles), the number of sztrace.py (0.3561
or 0.3505). "tail" is the raw tail of tail_poles, every pole, so its sum is
larger; the two are not meant to agree.
"""
import sys
import warnings
sys.path.insert(0, "<11de86a7>/tests")
import numpy as np
from dmrgpy import nrgclustermps as ncm, nrgmps
from test_nrgclustermps import hcluster
from test_nrgclustermps_api import GAMMA, KW as API, MODEL, TIPS, V, Z
warnings.simplefilter("ignore")
kw = dict(API, z=Z, nkry=20, maxm=32, keep=200, task=False)
version = sys.argv[1] if len(sys.argv) > 1 else "3"
version = 3 if version == "3" else version
NCALLS = 3

heads = []
_h0 = ncm.head_tail_poles
def grab(c, k0, tips, **k):
    heads.append((c, k0, dict(tips), k["wilson"], k["keep"]))
    return _h0(c, k0, tips, **k)
ncm.head_tail_poles = grab
route = []
for k in range(NCALLS):
    r = ncm.cluster_poles(hcluster(MODEL), V, GAMMA, TIPS,
                          itensor_version=version, **kw)
    key = sorted(r.by_operator)[0]
    route.append(float(np.sum(r.by_operator[key][1])))
ncm.head_tail_poles = _h0

grid = np.linspace(-0.3, 0.3, 601)
def curve(om, wt, b=0.02):
    om, wt = np.asarray(om), np.asarray(wt)
    return (wt[None, :]/np.pi*b/((grid[:, None] - om[None, :])**2 + b*b)).sum(1)

wB, wR, cB, cR = [], [], [], []
for k, (c, k0, tips, wil, keep) in enumerate(heads):
    ex = nrgmps.Export(c)
    exr = ex.flipped(nrgmps.spin_flip_matrix(c, ex))
    out = []
    for e in (ex, exr):
        t = ncm.tail_poles(c, k0, tips, wilson=wil, keep=keep, T=0.0,
                           export=e)
        om, wt = t.by_operator[key]
        out.append((float(np.sum(wt)), curve(om, wt), len(np.asarray(om))))
    wB.append(out[0][0]); cB.append(out[0][1])
    wR.append(out[1][0]); cR.append(out[1][1])
    print("call %d: head E %.15f, route sum w (below w_join) %.12f | raw "
          "tail on B: %d poles, sum w %.12f | raw tail on R B: %d poles, "
          "sum w %.12f | B - R B %+.3e"
          % (k, c.head_energy, route[k], out[0][2], out[0][0], out[1][2],
             out[1][0], out[0][0] - out[1][0]), flush=True)

peak = max(np.max(np.abs(x)) for x in cB)
gap = max(wB) - min(wB)
inside = max(abs(a - b) for a, b in zip(wB, wR))
print()
swaps = []
for a in range(NCALLS):
    for b in range(a + 1, NCALLS):
        direct = abs(wB[a] - wB[b])
        swap = max(abs(wB[a] - wR[b]), abs(wR[a] - wB[b]))
        cdir = np.max(np.abs(cB[a] - cB[b]))/peak
        cswp = max(np.max(np.abs(cB[a] - cR[b])),
                   np.max(np.abs(cR[a] - cB[b])))/peak
        print("calls %d, %d: |w_B(a) - w_B(b)| = %.3e, swap error "
              "max(|w_B(a) - w_RB(b)|, |w_RB(a) - w_B(b)|) = %.3e; curves: "
              "direct %.3e, swapped %.3e of the peak"
              % (a, b, direct, swap, cdir, cswp))
        if direct > 0.5*gap and gap > 1e-6:
            swaps.append(swap/gap)
if inside < 1e-2*max(gap, 1e-7):
    verdict = ("B: up and down weights agree inside every call (%.1e), the "
               "hand-over basis is closed under R; the head is not the "
               "source" % inside)
elif gap <= 1e-6:
    verdict = ("the basis is not closed under R (B - R B = %.3e) but the "
               "three calls gave one outcome; repeat" % inside)
elif swaps and max(swaps) < 1e-2:
    verdict = ("A: the two outcomes are the up and the down spectrum of one "
               "R-broken head (swap error %.1e of the gap %.3e)"
               % (max(swaps), gap))
else:
    verdict = ("C: the weights differ inside a call (%.3e) but do not swap "
               "between calls (swap error %s of the gap)"
               % (inside, ["%.2e" % x for x in swaps]))
print("VERDICT:", verdict)
```

```
call 0: head E -2.529639712341928, route sum w (below w_join) 0.356125870361 | raw tail on B: 2200 poles, sum w 0.725752736936 | raw tail on R B: 2199 poles, sum w 0.723523606364 | B - R B +2.229e-03
call 1: head E -2.529639712341928, route sum w (below w_join) 0.350529964906 | raw tail on B: 2199 poles, sum w 0.723523606338 | raw tail on R B: 2200 poles, sum w 0.725752736910 | B - R B -2.229e-03
call 2: head E -2.529639712341927, route sum w (below w_join) 0.350529964910 | raw tail on B: 2199 poles, sum w 0.723523606286 | raw tail on R B: 2200 poles, sum w 0.725752736858 | B - R B -2.229e-03

calls 0, 1: |w_B(a) - w_B(b)| = 2.229e-03, swap error max(|w_B(a) - w_RB(b)|, |w_RB(a) - w_B(b)|) = 2.616e-11; curves: direct 4.348e-02, swapped 4.181e-11 of the peak
calls 0, 2: |w_B(a) - w_B(b)| = 2.229e-03, swap error max(|w_B(a) - w_RB(b)|, |w_RB(a) - w_B(b)|) = 7.813e-11; curves: direct 4.348e-02, swapped 1.251e-10 of the peak
calls 1, 2: |w_B(a) - w_B(b)| = 5.181e-11, swap error max(|w_B(a) - w_RB(b)|, |w_RB(a) - w_B(b)|) = 2.229e-03; curves: direct 8.325e-11, swapped 4.348e-02 of the peak
VERDICT: A: the two outcomes are the up and the down spectrum of one R-broken head (swap error 3.5e-08 of the gap 2.229e-03)
```

```python
"""m3: the candidate fix. handover_shell gives a head with 2Sz = 0 the
plain basis also with basis="joined" (nrgclustermps.py, the branch
`basis == "joined" and c.head_sector["Sz"] != 0`). Here the same heads are
handed over with nrgmps._joined_basis, whose 2Sz = 0 branch exists and is
closed under R exactly.

Usage: python fable_m3.py 3      (or "python")

The repository is not edited: handover_shell reads head_sector["Sz"] only
in that branch when su2=False (a singlet head has no member, so su2="auto"
gives the same basis), so the entry is set to 2 for the one call and put
back. Nothing else on the path of tail_poles reads it at T = 0, except the
copy in r.sector.

PREDICTIONS
A  (the head breaks R; outcomes are psi and R psi): the joined basis is
   larger than the plain one (chi above 32), and since
   span(B, R B) = span(R B, R R B), the three calls agree on it: the
   spread of the joined curves is orders below the spread of the plain
   ones (down to the accuracy of the solves).
B  (the plain basis is closed under R): chi joined = chi plain = 32, the
   joined result is the plain one, and the spread between calls stays.
C  (unrelated states): chi grows, the spread shrinks at most partly.
"""
import sys
import warnings
sys.path.insert(0, "<11de86a7>/tests")
import numpy as np
from dmrgpy import nrgclustermps as ncm, nrgmps
from test_nrgclustermps import hcluster
from test_nrgclustermps_api import GAMMA, KW as API, MODEL, TIPS, V, Z
warnings.simplefilter("ignore")
kw = dict(API, z=Z, nkry=20, maxm=32, keep=200, task=False)
version = sys.argv[1] if len(sys.argv) > 1 else "3"
version = 3 if version == "3" else version
NCALLS = 3

heads = []
_h0 = ncm.head_tail_poles
def grab(c, k0, tips, **k):
    heads.append((c, k0, dict(tips), k["wilson"], k["keep"]))
    return _h0(c, k0, tips, **k)
ncm.head_tail_poles = grab
for k in range(NCALLS):
    r = ncm.cluster_poles(hcluster(MODEL), V, GAMMA, TIPS,
                          itensor_version=version, **kw)
    key = sorted(r.by_operator)[0]
ncm.head_tail_poles = _h0

grid = np.linspace(-0.3, 0.3, 601)
def curve(om, wt, b=0.02):
    om, wt = np.asarray(om), np.asarray(wt)
    return (wt[None, :]/np.pi*b/((grid[:, None] - om[None, :])**2 + b*b)).sum(1)


def joined_tail(c, k0, tips, wil, keep):
    """tail_poles on _joined_basis for a head of 2Sz = 0 (docstring)."""
    true = c.head_sector
    if true["Sz"] != 0:
        raise SystemExit("the head is not at 2Sz = 0: %r" % (true,))
    c.head_sector = dict(true, Sz=2)
    try:
        return ncm.tail_poles(c, k0, tips, wilson=wil, keep=keep, T=0.0,
                              su2=False)
    finally:
        c.head_sector = true


plain, joined = [], []
for k, (c, k0, tips, wil, keep) in enumerate(heads):
    tp = ncm.tail_poles(c, k0, tips, wilson=wil, keep=keep, T=0.0)
    tj = joined_tail(c, k0, tips, wil, keep)
    row = []
    for t in (tp, tj):
        om, wt = t.by_operator[key]
        row.append((t.chi, len(np.asarray(om)), float(np.sum(wt)),
                    curve(om, wt)))
    plain.append(row[0])
    joined.append(row[1])
    print("call %d: head E %.15f | plain: chi %d, %d poles, sum w %.12f | "
          "joined at 2Sz = 0: chi %d, %d poles, sum w %.12f"
          % (k, c.head_energy, row[0][0], row[0][1], row[0][2], row[1][0],
             row[1][1], row[1][2]), flush=True)

peak = max(np.max(np.abs(x[3])) for x in plain)
def spread(rows):
    return max(np.max(np.abs(rows[a][3] - rows[b][3]))/peak
               for a in range(NCALLS) for b in range(a + 1, NCALLS))
sp, sj = spread(plain), spread(joined)
wp = max(x[2] for x in plain) - min(x[2] for x in plain)
wj = max(x[2] for x in joined) - min(x[2] for x in joined)
grew = max(x[0] for x in joined) > max(x[0] for x in plain)
print()
print("spread of the three calls, plain : curve %.3e of the peak, sum w %.3e"
      % (sp, wp))
print("spread of the three calls, joined: curve %.3e of the peak, sum w %.3e"
      % (sj, wj))
print("largest change plain -> joined of one call: %.3e of the peak"
      % max(np.max(np.abs(a[3] - b[3]))/peak for a, b in zip(plain, joined)))
if not grew:
    verdict = ("B: the joined basis is the plain one (chi %d), the plain "
               "basis is closed under R and the fix changes nothing"
               % plain[0][0])
elif sp < 1e-4:
    verdict = ("the three calls gave one outcome on the plain basis; chi "
               "grew, so the head breaks R, but the spread is not tested; "
               "repeat")
elif sj < 1e-2*sp:
    verdict = ("A, and the fix works: closing the hand-over basis of a "
               "2Sz = 0 head under R removes the two outcomes (%.1e -> %.1e "
               "of the peak)" % (sp, sj))
else:
    verdict = ("C: the basis grows but the calls still differ (%.1e -> %.1e "
               "of the peak); R breaking is not the whole mechanism"
               % (sp, sj))
print("VERDICT:", verdict)
```

```
call 0: head E -2.529639712341928 | plain: chi 32, 2200 poles, sum w 0.725752736936 | joined at 2Sz = 0: chi 44, 2213 poles, sum w 0.773554257716
call 1: head E -2.529639712341928 | plain: chi 32, 2199 poles, sum w 0.723523606338 | joined at 2Sz = 0: chi 44, 2212 poles, sum w 0.773551874942
call 2: head E -2.529639712341927 | plain: chi 32, 2199 poles, sum w 0.723523606286 | joined at 2Sz = 0: chi 44, 2212 poles, sum w 0.773551875326

spread of the three calls, plain : curve 4.348e-02 of the peak, sum w 2.229e-03
spread of the three calls, joined: curve 1.900e-04 of the peak, sum w 2.383e-06
largest change plain -> joined of one call: 2.210e-01 of the peak
VERDICT: A, and the fix works: closing the hand-over basis of a 2Sz = 0 head under R removes the two outcomes (4.3e-02 -> 1.9e-04 of the peak)
```

**Expected**: one result per input, and the closed basis is the more
accurate one. Against the exact-shell route below w_join/2:

```python
"""Plain against R-closed (joined at 2Sz=0) hand-over basis of a 2Sz=0 head, against the
exact-shell route, below w_join/2 (the metric of test_cluster_poles_against_the_exact_shell)."""
import sys, warnings
sys.path.insert(0, "<11de86a7>/tests")
import numpy as np
from dmrgpy import nrgclustermps as ncm, nrgspectral
from test_nrgclustermps import hcluster
import test_nrgclustermps_api as api
warnings.simplefilter("ignore")
version = sys.argv[1]; version = 3 if version == "3" else version
rr = api.exact_route()
heads = []
_h0 = ncm.head_tail_poles
def grab(c, k0, tips, **k):
    heads.append((c, k0, dict(tips), k["wilson"], k["keep"]))
    return _h0(c, k0, tips, **k)
ncm.head_tail_poles = grab
for maxm in (24, 32, 64):
    for rep in range(3):
        kw = dict(api.KW, z=api.Z, nkry=20, maxm=maxm, task=False)
        heads.clear()
        r = ncm.cluster_poles(hcluster(api.MODEL), api.V, api.GAMMA, api.TIPS, itensor_version=version, **kw)
        c, k0, tips, wil, keep = heads[0]
        if c.head_sector["Sz"] != 0:
            print("maxm", maxm, "head", c.head_sector, "not 2Sz=0, skip"); continue
        out = {}
        for name in ("plain", "joined"):
            true = c.head_sector
            if name == "joined":
                c.head_sector = dict(true, Sz=2)
            try:
                t = ncm.tail_poles(c, k0, tips, wilson=wil, keep=keep, T=0.0, su2=False)
            finally:
                c.head_sector = true
            floor = nrgspectral.FLOOR*max(t.omega_n[-1], rr.omega_n[-1])
            A = nrgspectral.curve(api.ES, *rr.by_operator["o0_up"], T=0.0, omega_N=rr.omega_n[-1], b=0.6, floor=floor)
            A1 = nrgspectral.curve(api.ES, *t.by_operator["o0_up"], T=0.0, omega_N=t.omega_n[-1], b=0.6, floor=floor)
            wj = r.w_join
            sel = (np.abs(api.ES) < wj/2) & (np.abs(api.ES) > floor)
            out[name] = (np.max(np.abs(A1 - A)[sel])/np.max(A), t.chi, float(np.sum(t.by_operator["o0_up"][1])))
        print("maxm %d rep %d: plain err %.4f (chi %d, w %.5f) | joined err %.4f (chi %d, w %.5f)" % (
            maxm, rep, out["plain"][0], out["plain"][1], out["plain"][2], out["joined"][0], out["joined"][1], out["joined"][2]), flush=True)
```

```
maxm 24 rep 0: plain err 0.4686 (chi 24, w 0.67768) | joined err 0.2672 (chi 39, w 0.72013)
maxm 24 rep 1: plain err 0.7486 (chi 24, w 0.62705) | joined err 0.2672 (chi 39, w 0.72009)
maxm 24 rep 2: plain err 0.7486 (chi 24, w 0.62705) | joined err 0.2672 (chi 39, w 0.72009)
maxm 32 rep 0: plain err 0.3290 (chi 32, w 0.72405) | joined err 0.1558 (chi 44, w 0.77381)
maxm 32 rep 1: plain err 0.3290 (chi 32, w 0.72405) | joined err 0.1558 (chi 44, w 0.77381)
maxm 32 rep 2: plain err 0.2587 (chi 32, w 0.72622) | joined err 0.1559 (chi 44, w 0.77381)
maxm 64 rep 0: plain err 0.0528 (chi 64, w 0.84911) | joined err 0.0528 (chi 64, w 0.84911)
maxm 64 rep 1: plain err 0.0528 (chi 64, w 0.84911) | joined err 0.0528 (chi 64, w 0.84911)
maxm 64 rep 2: plain err 0.0528 (chi 64, w 0.84911) | joined err 0.0528 (chi 64, w 0.84911)
```

```
maxm 24 rep 0: plain err 0.4635 (chi 24, w 0.67894) | joined err 0.2641 (chi 39, w 0.72102)
maxm 24 rep 1: plain err 0.7516 (chi 24, w 0.62697) | joined err 0.2641 (chi 39, w 0.72099)
maxm 24 rep 2: plain err 0.4635 (chi 24, w 0.67894) | joined err 0.2641 (chi 39, w 0.72102)
maxm 32 rep 0: plain err 0.3289 (chi 32, w 0.72420) | joined err 0.1625 (chi 44, w 0.77251)
maxm 32 rep 1: plain err 0.3289 (chi 32, w 0.72415) | joined err 0.1636 (chi 43, w 0.77217)
maxm 32 rep 2: plain err 0.2589 (chi 32, w 0.72631) | joined err 0.1639 (chi 44, w 0.77248)
maxm 64 rep 0: plain err 0.0524 (chi 64, w 0.84913) | joined err 0.0421 (chi 70, w 0.85449)
maxm 64 rep 1: plain err 0.0540 (chi 64, w 0.84934) | joined err 0.0541 (chi 67, w 0.85572)
maxm 64 rep 2: plain err 0.0529 (chi 64, w 0.84913) | joined err 0.0411 (chi 81, w 0.87058)
```

**Reviewer**: the Fable diagnosis came with three measurements and their
predictions per hypothesis, and all three came out as the hypothesis of
the broken flip predicted (m1: call 0 holds R|GS> of calls 1 and 2
exactly; m2: the tail of R B in one call equals the tail of B in the
other to 4e-11 of the peak; m3: the joined basis removes the spread). The
lead's own first reading of the labels was at the bond after site 2, one
bond before the hand-over, which the Fable agent corrected.

**Note**: at T > 0 the states joined by `states="auto"` send the
hand-over through the union with flip images, which was already closed
under R, so the production twists at T = 4.5 K were not affected. What
moves is every T = 0 result of a 2Sz = 0 head with no SU(2) member, on the
cluster route and on the spin-head route of `nrgmps.head_tail_poles`.

### 2. A Zeeman field on the cluster passes silently, and the route returns the higher member of the head with a flip-averaged tail: the field 0.02 puts the solved 2Sz = +1 head 3.7e-2 above 2Sz = -1

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `scan`

**Status**: FIXED. `_check_cluster` refuses a cluster that breaks R,
before any solve: a symbolic proof first, then the exact root mean square
of H - R H R^dag at `FLIP_TOL` = 1e-6 of the largest coefficient (the v3
MPO builder rounds an exactly symmetric difference to 4.9e-9). Pinned by
`tests/test_audit_2026_12_13_cluster.py`.

**Where**: `nrgclustermps.py` `_check_cluster`, which checked only that H
is real and on the cluster sites; the route assumes B = 0 in the scan
keys (Nf, Nf mod 2), in `B=0.0` of the shell, in the flip average of the
tail and in the single tip spin with `spin_factor=2`.

```bash
MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=<11de86a7>/src python3 cand6.py
```

```python
"""cand6: nothing refuses a cluster Hamiltonian with a Zeeman term. The route
assumes B = 0 throughout (the scan holds 2Sz = Nf mod 2 >= 0 only,
_check_sector refuses a negative 2Sz "with no field", spin_states steps 2Sz
up, the head chain sets B_imp = 0, and the start shell records B = 0, so the
tail averages (Q, 2Sz) with (Q, -2Sz)), while _check_cluster checks only that
H is real and on the cluster sites. A real field h (n_up - n_dn) on an
orbital passes, and the head is solved at 2Sz = +1 although the state at
2Sz = -1 is lower by about the Zeeman energy. Two sector solves of a 5-site
head on "python"."""
import sys
import warnings
import numpy as np

sys.path.insert(0, "<repo>/tests")
from dmrgpy import nrgclustermps  # noqa: E402
from test_impurity_cluster_nrg import CLUSTERS  # noqa: E402
from test_nrgclustermps import TD, hcluster, wilson  # noqa: E402

warnings.simplefilter("ignore")
H = 0.02 # the Zeeman energy per unit of 2Sz on both orbitals
base = hcluster(CLUSTERS["dimer"])


def with_field(fc, pos):
    out = base(fc, pos)
    for i in range(2):
        out = out + H*(fc.Nup[pos[i]] - fc.Ndn[pos[i]])
    return out


eps, t = wilson(3)
try:
    fc = nrgclustermps.cluster_head_chain(with_field, [1.0, 0.0], TD, eps, t,
                                          itensor_version="python", maxm=64)
    refused = None
except Exception as err:
    refused = "%s: %s" % (type(err).__name__, err)
print("cluster_head_chain refused the field:", refused)
if refused is None:
    print("B_imp of the head chain:", fc.B_imp)
    np.random.seed(0)
    _, ep = nrgclustermps.sector_state(fc, 5, 1)
    np.random.seed(0)
    _, em = nrgclustermps.sector_state(fc, 5, -1)
    print("E(Nf=5, 2Sz=+1) = %.10f, E(Nf=5, 2Sz=-1) = %.10f, difference %.3e"
          % (ep, em, ep - em))
    try:
        nrgclustermps._check_sector((5, -1), 5)
        neg = "accepted"
    except ValueError as err:
        neg = "refused (%s)" % str(err)[:60]
    print("sector=(5, -1):", neg)
    hole = ep - em > 1e-6
else:
    hole = False
print("VERDICT: %s" % ("HOLE: a field passes and the scan solves only the "
                       "higher 2Sz = +1 member" if hole else "no hole"))
```

```
cluster_head_chain refused the field: None
B_imp of the head chain: 0.0
E(Nf=5, 2Sz=+1) = -1.1581648254, E(Nf=5, 2Sz=-1) = -1.1949220526, difference 3.676e-02
sector=(5, -1): refused (sector: 2Sz must be >= 0, its spin flip -2Sz is the same sta)
VERDICT: HOLE: a field passes and the scan solves only the higher 2Sz = +1 member
exit 0
```

**Reviewer (CONFIRMED)**: every place that assumes no field was checked,
and none of them would be right with one; a field can change the charge
sector that wins, not only the member. `cluster_from_operator` has the
same hole. A real term that breaks S^z raises at the first sector solve
and is not silent. Not recorded anywhere. New lead: a cluster that keeps
the flip and breaks SU(2) (an XXZ coupling) passes too.

### 3. A certificate that is inf or NaN passes: with b=nan, basis_change and handover_change come back inf with converged True and no warning

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `certificates`

**Status**: FIXED. Every bound test of `_phase_b` reads `not x <= bound`,
so inf and NaN fail with one warning and converged False. Pinned by
`tests/test_audit_2026_12_13_cluster.py`.

**Where**: `nrgclustermps.py` `_phase_b`, the tests
`np.isfinite(change) and change > TOL`, which existed to keep the failed
path to one warning and also swallowed every inf that `_change` returns
(a zero peak or a NaN curve). The reviewer found the reachable form with
the default b: a tip whose returned poles are all cut by the join while
the other route's are not.

The script is the one of finding 4, case (b).

### 4. Bad arguments are refused only after the expensive work: a typo in `task` after 6 sector solves, b=0 after three tails and two TASK stages, seven keywords of cluster_poles after the charge scan

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lenses `certificates` and `deferred`

**Status**: FIXED. `_check_tail_args` and `_check_extra` run in
`_check_public` and at the top of `head_tail_poles`, before the head chain
is built; `_join_window` runs before `_auto_states`; `cluster_didv`
checks b, omega0 and spin_factor before its twists; `task` is no longer
cast by `bool()`. Pinned by `tests/test_audit_2026_12_13_cluster.py`.

```bash
MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=<11de86a7>/src python3 cand3.py
```

```python
"""cand3: the inputs of the certificates and of the join are checked only
after the solves. (a) head_tail_poles(info=True, b=0) solves the tail, the
half head, the tail at k0 + 1 and TASK on both heads, then raises in
broaden_poles; (e) on the deferred route the same b=0 is refused only by
finish_task, after its TASK runs. (b) b=nan is never refused: every curve
is NaN, _change turns that into inf, and the bound test
`np.isfinite(change) and change > TOL` lets inf pass without a warning
and without setting converged False. (c) cluster_poles reaches
charge_scan before join=, window=, task= or states= is checked.
(d) cluster_didv(b=0) runs every twist before broaden_poles refuses b."""
import warnings
import numpy as np
from common import (ncm, hcluster, MODEL, V, GAMMA, TIPS, LAMBDA, D, MESH,
                    MU, head)

warnings.simplefilter("ignore")
NH, K0, N, MAXM, KEEP, NKRY = 4, 1, 16, 32, 200, 30
c, wil = head(NH, N, 0.3, MAXM)
kw = dict(wilson=wil, keep=KEEP, T=0.0, Lambda=LAMBDA, nkry=NKRY)
calls = dict(tail_poles=0, task_stage=0)
real_tp, real_ts = ncm.tail_poles, ncm._task_stage


def tp(*a, **k):
    calls["tail_poles"] += 1
    return real_tp(*a, **k)


def ts(*a, **k):
    calls["task_stage"] += 1
    return real_ts(*a, **k)


ncm.tail_poles, ncm._task_stage = tp, ts
late = 0
# (a)
try:
    ncm.head_tail_poles(c, K0, TIPS, info=True, b=0.0, **kw)
    print("(a) b=0: accepted")
except ValueError as err:
    print("(a) b=0: ValueError (%s) after %d tail_poles and %d TASK stages"
          % (err, calls["tail_poles"], calls["task_stage"]))
    late += calls["tail_poles"] > 0 and "b must be positive" in str(err)
# (e)
calls.update(tail_poles=0, task_stage=0)
pend = ncm.head_tail_poles(c, K0, TIPS, info=True, b=0.0, task="defer", **kw)
n1 = dict(calls)
try:
    ncm.finish_task(pend)
    print("(e) deferred b=0: accepted")
except ValueError as err:
    print("(e) deferred b=0: first stage returned a %s after %d tail_poles; "
          "finish_task raised ValueError (%s) after %d TASK stages"
          % (type(pend).__name__, n1["tail_poles"], err,
             calls["task_stage"] - n1["task_stage"]))
    late += (calls["task_stage"] - n1["task_stage"] > 0
             and "b must be positive" in str(err))
# (b)
r_ref, inf_ref = ncm.head_tail_poles(c, K0, TIPS, info=True, **kw)
print("(b) default b on the same head: basis_change %.4g, handover_change "
      "%s, converged %s" % (inf_ref["basis_change"]["max"],
                            inf_ref["handover_change"],
                            inf_ref["converged"]))
with warnings.catch_warnings(record=True) as ws:
    warnings.simplefilter("always")
    r, inf = ncm.head_tail_poles(c, K0, TIPS, info=True, b=float("nan"),
                                 **kw)
named = [str(w.message)[:60] for w in ws
         if "basis_change" in str(w.message)
         or "handover_change" in str(w.message)]
print("(b) b=nan: basis_change %s, handover_change %s, converged %s, "
      "warnings on them: %s" % (inf["basis_change"],
                                inf["handover_change"], inf["converged"],
                                named))
silent = (not np.isfinite(inf["basis_change"]["max"])) and not named
print("(b) converged with b=nan %s, with the default b %s"
      % (inf["converged"], inf_ref["converged"]))
late += silent
ncm.tail_poles, ncm._task_stage = real_tp, real_ts
# (c)


class Reached(Exception):
    pass


def stub(*a, **k):
    raise Reached()


real_cs = ncm.charge_scan
ncm.charge_scan = stub
KW = dict(nh=NH, k0=K0, n=N, Lambda=LAMBDA, D=D, mesh=MESH, mu=MU,
          maxm=MAXM, keep=KEEP, nkry=NKRY, itensor_version="python")
after = []
for bad in (dict(join="step"), dict(window=0.5), dict(task="later"),
            dict(states="x"), dict(keep=0), dict(nkyr=30),
            dict(wilson=([0.0], []))):
    try:
        ncm.cluster_poles(hcluster(MODEL), V, GAMMA, TIPS, **dict(KW, **bad))
    except Reached:
        after.append(bad)
    except Exception as err:
        print("(c) %s refused first: %s" % (bad, type(err).__name__))
ncm.charge_scan = real_cs
print("(c) refused only after charge_scan was reached (%d of 7): %s"
      % (len(after), after))
late += len(after) > 0
# (d)
n_twists = [0]


def fake(hc, v, Gamma, tips, z=0.0, T=0.0, info=False, **k):
    n_twists[0] += 1
    import types
    rr = types.SimpleNamespace(
        by_operator={"o0_up": (np.array([-5e-5, 5e-5]), np.array([.5, .5]))},
        tail=types.SimpleNamespace(omega_n=np.array([1e-6])),
        sector=dict(Nf=7, Sz=1))
    return (rr, {"converged": True}) if info else rr


real_cp = ncm.cluster_poles
ncm.cluster_poles = fake
try:
    ncm.cluster_didv(np.linspace(-0.1, 0.1, 5), None, V, GAMMA, TIPS, 0.0,
                     nz=4, b=0.0)
    print("(d) cluster_didv b=0: accepted")
except ValueError as err:
    print("(d) cluster_didv b=0: ValueError (%s) after %d twists"
          % (err, n_twists[0]))
    late += n_twists[0] > 0 and "b must be positive" in str(err)
ncm.cluster_poles = real_cp
# (f) at T > 0 the states of the basis are solved before window= is read
nsec = [0]
real_ss = ncm.sector_state


def ss(*a, **k):
    nsec[0] += 1
    return real_ss(*a, **k)


ncm.sector_state = ss
try:
    ncm.head_tail_poles(c, K0, TIPS, wilson=wil, keep=KEEP, T=0.01,
                        Lambda=None, window=0.5, nkry=NKRY)
    print("(f) T=0.01, window=0.5: accepted")
except ValueError as err:
    print("(f) T=0.01, window=0.5: ValueError (%s) after %d sector solves"
          % (str(err)[:70], nsec[0]))
    late += nsec[0] > 0 and "window" in str(err)
ncm.sector_state = real_ss
print("VERDICT: %s" % ("CONFIRMED, %d of 6 cases refuse late or not at all"
                       % late if late else "NOT CONFIRMED"))
```

```
(a) b=0: ValueError (b must be positive, got 0.0) after 3 tail_poles and 2 TASK stages
(e) deferred b=0: first stage returned a PendingTask after 3 tail_poles; finish_task raised ValueError (b must be positive, got 0.0) after 2 TASK stages
(b) default b on the same head: basis_change 0.01545, handover_change {'o0_up': 0.029245134999394268, 'max': 0.029245134999394268}, converged True
(b) b=nan: basis_change {'o0_up': inf, 'max': inf}, handover_change {'o0_up': inf, 'max': inf}, converged True, warnings on them: []
(b) converged with b=nan True, with the default b True
(c) refused only after charge_scan was reached (7 of 7): [{'join': 'step'}, {'window': 0.5}, {'task': 'later'}, {'states': 'x'}, {'keep': 0}, {'nkyr': 30}, {'wilson': ([0.0], [])}]
(d) cluster_didv b=0: ValueError (b must be positive, got 0.0) after 4 twists
(f) T=0.01, window=0.5: ValueError (head_tail_poles: the window of the fade join must be finite and above ) after 1 sector solves
VERDICT: CONFIRMED, 6 of 6 cases refuse late or not at all
exit 0
```

```python
"""cand3: cluster_poles refuses a task that is neither True, False nor
"defer" (a typo such as task="Defer") only inside head_tail_poles, after
cluster_head_chain and the whole charge scan have run: _check_public,
"the refusals of cluster_poles ... before any chain is built or solved",
does not look at task. On a production head the scan is hours of
sector solves lost to a typo. Model of tests/test_nrgclustermps_api.py
on "python" at maxm 32."""
import sys
import warnings

sys.path.insert(0, "<repo>/tests")
import numpy as np
from dmrgpy import nrgclustermps
from test_nrgclustermps import hcluster
from test_nrgclustermps_api import GAMMA, KW, MODEL, TIPS, V, Z

real, calls = nrgclustermps.sector_state, []


def counted(*a, **kw):
    calls.append(1)
    return real(*a, **kw)


nrgclustermps.sector_state = counted
kw = dict(KW, z=Z, itensor_version="python", maxm=32, keep=200, nkry=20)
results = {}
for task in ("Defer", "later"):
    del calls[:]
    np.random.seed(0)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            nrgclustermps.cluster_poles(hcluster(MODEL), V, GAMMA, TIPS,
                                        task=task, **kw)
        results[task] = ("accepted", len(calls))
    except ValueError as err:
        results[task] = ("refused: %s" % err, len(calls))
    print("task=%r: %s after %d sector solves" % ((task,) + results[task]))
late = [t for t, (msg, n) in results.items()
        if msg.startswith("refused") and n > 0]
print("VERDICT: %s (%d of 2 typos refused only after the scan solved)"
      % ("CONFIRMED" if late else "REFUTED", len(late)))
```

```
task='Defer': refused: task must be True, False or "defer", got 'Defer' after 6 sector solves
task='later': refused: task must be True, False or "defer", got 'later' after 6 sector solves
VERDICT: CONFIRMED (2 of 2 typos refused only after the scan solved)
exit 0
```

**Reviewer (CONFIRMED, MEDIUM)**: the docstring of `cluster_poles` does
not promise these refusals, but the package principle (refuse before any
solve) does. On the deferred route a b=0 raises only in `finish_task`,
possibly in another job.

### 5. didv_from_twists averages results without checking them: a twist given twice gives a twist scatter of 0, so its certificate passes while the curve is 0.20 of the peak off

`bug` &middot; severity **MEDIUM** &middot; NARROWED &middot; lenses `certificates` and `deferred`

**Status**: FIXED. T is read from the results; a different T, a repeated
z and results of another model are refused, and a comb that is not
complete warns. Pinned by `tests/test_audit_2026_12_13_cluster.py`.

```python
"""cand2: didv_from_twists averages whatever results it is given. It
does not check that the T it is given is the T of the poles, that the
twists share their settings (maxm, keep), or that each z appears once (a
twist given twice is averaged as two, its scatter is 0 and the twist
certificate passes), although every result carries T, z and head_scan.
The configuration is that of
tests/test_nrgclustermps_operator.py::test_didv_from_twists_is_the_average_of_cluster_didv
(dimer, nh 4, maxm 32, keep 200, the other keywords at their defaults)."""
import warnings
import numpy as np
from common import ncm, hcluster, MODEL

warnings.simplefilter("ignore")
V, TIPS, GAMMA = [1.0, 0.0], {"end": 0}, 0.05
ES = np.linspace(-0.3, 0.3, 31)
KEY = "end_up"


def poles(z, maxm, seed=0):
    np.random.seed(seed)
    return ncm.cluster_poles(hcluster(MODEL), V, GAMMA, TIPS, z=z, nh=4,
                             maxm=maxm, keep=200, itensor_version="python")


r0, r5 = poles(0.0, 32), poles(0.5, 32)
ref, ex = ncm.didv_from_twists(ES, [r0, r5], 0.0)
print("reference [z=0, z=0.5] at T=0: scatter %s, warned %s"
      % (ex["twist_scatter"], ex["warned"]))
cases = [("T=0.02 on poles of T=%g" % r0.T, lambda: [r0, r5], 0.02)]


def mixed():
    return [r0, poles(0.5, 64)]


cases.append(("maxm 32 with maxm 64", mixed, 0.0))
cases.append(("the twist z=0 twice", lambda: [r0, r0], 0.0))
accepted = 0
for name, make, T in cases:
    try:
        rs = make()
    except Exception as err:
        print("%s: the solve failed (%s: %s), case skipped"
              % (name, type(err).__name__, err))
        continue
    try:
        cur, ex = ncm.didv_from_twists(ES, rs, T)
    except Exception as err:
        print("%s: refused, %s: %s" % (name, type(err).__name__, err))
        continue
    accepted += 1
    d = np.max(np.abs(cur[KEY] - ref[KEY]))/np.max(np.abs(ref[KEY]))
    print("%s: accepted, z = %s, T of the poles %s, maxm %s, scatter %s, "
          "warned %s, off the reference by %.3g of its peak"
          % (name, [x.z for x in rs], [x.T for x in rs],
             [x.head_scan["maxm"] for x in rs], ex["twist_scatter"],
             ex["warned"], d))
print("VERDICT: %s" % ("CONFIRMED, %d inconsistent twist sets averaged "
                       "without a refusal" % accepted if accepted else
                       "NOT CONFIRMED, no inconsistent set was averaged"))
```

```
reference [z=0, z=0.5] at T=0: scatter {'end_up': 0.01864241498179059}, warned False
T=0.02 on poles of T=0: accepted, z = [0.0, 0.5], T of the poles [0.0, 0.0], maxm [32, 32], scatter {'end_up': 0.009369004668064122}, warned False, off the reference by 0.0522 of its peak
maxm 32 with maxm 64: accepted, z = [0.0, 0.5], T of the poles [0.0, 0.0], maxm [32, 64], scatter {'end_up': 0.018642414867048367}, warned False, off the reference by 2.03e-07 of its peak
the twist z=0 twice: accepted, z = [0.0, 0.0], T of the poles [0.0, 0.0], maxm [32, 32], scatter {'end_up': 0.0}, warned False, off the reference by 0.202 of its peak
VERDICT: CONFIRMED, 3 inconsistent twist sets averaged without a refusal
exit 0
```

```python
"""cand1: didv_from_twists, the second half of the deferred pipeline that
cluster_didv's refusal of task="defer" points to, does not check that the
results it averages belong to one average: a T other than the T the
twists were solved at, and the same twist twice, are both accepted
without a word and give another curve. The results carry T and z.

Model and sizes as tests/test_nrgclustermps_operator.py::
test_didv_from_twists_is_the_average_of_cluster_didv (dimer, nz=2, nh=4,
maxm=32, keep=200, "python")."""
import sys
import warnings

import numpy as np

sys.path.insert(0, "<repo>/tests")
from dmrgpy import nrgclustermps as ncm
from test_impurity_cluster_nrg import CLUSTERS
from test_nrgclustermps import hcluster

T = 1e-3
es = np.linspace(-0.3, 0.3, 31)
kw = dict(nz=2, keep=200, nh=4, maxm=32, itensor_version="python")
np.random.seed(0)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    es, ref, info = ncm.cluster_didv(es, hcluster(CLUSTERS["dimer"]),
                                     [1.0, 0.0], 0.05, {"end": 0}, T,
                                     info=True, **kw)
res = info["results"]
print("T of the results:", [r.T for r in res], " z:", [r.z for r in res])
peak = float(np.max(np.abs(ref["end_up"])))


def attempt(label, results, Tc):
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            c, _ = ncm.didv_from_twists(es, results, Tc)
    except ValueError as err:
        print("%-34s refused: %s" % (label, err))
        return None
    d = float(np.max(np.abs(c["end_up"] - ref["end_up"])))/peak
    print("%-34s accepted, max change %.3g of the peak" % (label, d))
    return d


same = attempt("same twists, same T", res, T)
cases = [attempt("T = 0 for twists solved at T=1e-3", res, 0.0),
         attempt("T = 1e-2 for twists solved at 1e-3", res, 1e-2),
         attempt("the twist z=%g twice" % res[0].z, [res[0], res[0]], T)]
silent = [d for d in cases if d is not None and d > 1e-6]
print("VERDICT: %s (%d of 3 inconsistent inputs accepted with a change "
      "above 1e-6 of the peak; same inputs change %.1g)"
      % ("CONFIRMED" if silent else "REFUTED", len(silent),
         same if same is not None else float("nan")))
```

```
T of the results: [0.001, 0.001]  z: [np.float64(0.0), np.float64(0.5)]
same twists, same T                accepted, max change 0 of the peak
T = 0 for twists solved at T=1e-3  accepted, max change 0.0474 of the peak
T = 1e-2 for twists solved at 1e-3 accepted, max change 0.108 of the peak
the twist z=0 twice                accepted, max change 0.137 of the peak
VERDICT: CONFIRMED (3 of 3 inconsistent inputs accepted with a change above 1e-6 of the peak; same inputs change 0)
exit 0
```

**Reviewer (NARROWED)**: mixing maxm is not a hole (2e-7 of the peak). The
holes are a T other than that of the results (0.047 and 0.108 of the
peak) and a repeated z.

### 6. TASK on a "python" head runs in complex128: the dense sector solve leaves a complex gauge (max|Im| 0.82), and its real gauge, which drops 1.1e-15 of the weight, makes TASK 2.68 times faster

`performance` &middot; CONFIRMED &middot; lenses `perf-task` and `task`

**Status**: FIXED. `nrgmps._task_state` hands TASK the real gauge of the
state of a real H when it drops at most `TASK_REAL_DROP` = 1e-12. NUMBERS
CHANGE by 3.1e-7 of the peak on "python" heads; v3 unchanged to the bit.
Pinned by `tests/test_audit_2026_12_13_task.py`.

```python
"""perf-task cand2: on a "python" cluster head, TASK runs in complex128,
because the dense sector solve returns a state in a complex gauge and
nrgmps.task_inputs hands s.wf0 to TangentSpace with no real gauge
(task.mixed_gauge's real_if_exact needs imaginary parts exactly zero).
The same TASK on the real gauge of the state (nrgmps.real_export) runs in
float64. Prints the dtypes, the time of both runs at the same nkry, the
distance of their curves, and the dropped weight of the real gauge, which
is the tolerance of the change (not rounding). Also prints the fill of the
tangent-space tensors (lead: block sparsity of a sector state)."""
import sys
import time
import warnings
import numpy as np
sys.path.insert(0, "<repo>/tests")
from dmrgpy import cppext, nrgclustermps, nrgmps
from dmrgpy.pyitensor import task
from test_nrgclustermps import hcluster, wilson, TD
from test_impurity_cluster_nrg import CLUSTERS

warnings.simplefilter("ignore")
NKRY = 40
es = np.linspace(-1.5, 1.5, 601)
b = 0.05


def curve(p):
    z = es[:, None] + 1j * b
    return -np.imag(np.sum(p["weight"][None, :] / (z - p["omega"][None, :]), axis=1))


def fill(arrs, cut=1e-12):
    tot = sum(a.size for a in arrs)
    nz = sum(int(np.sum(np.abs(a) > cut * np.max(np.abs(a)))) for a in arrs)
    return nz / tot


results = []
for version in ["python"] + ([3] if cppext.available(3) else []):
    model = CLUSTERS["trimer"]
    eps, t = wilson(7)  # 3 + 7 = 10 sites
    fc = nrgclustermps.cluster_head_chain(hcluster(model), [1.0, 0.0, 0.0], TD,
                                          eps, t, mu=0.0,
                                          itensor_version=version, maxm=32)
    c, e0 = nrgclustermps.sector_state(fc, 10, 0)
    x = nrgclustermps._head_task_inputs(c, [0])
    Ms, Ws = x["Ms"], x["Ws"]
    imag = max(float(np.max(np.abs(np.imag(M)))) for M in Ms)
    ts = task.TangentSpace([np.asarray(M) for M in Ms], Ws)
    print("[%s] head e0 %.10f, max|Im| of the exported state %.2e, "
          "TangentSpace dtype %s, H dtype %s, tangent dimension %d"
          % (version, e0, imag, ts.As[0].dtype, ts.Ws[0].dtype, ts.dimension()))
    big = [a for a in ts.As if min(a.shape[0], a.shape[2]) >= 16]
    print("[%s] fill above 1e-12 of max: A (bonds >= 16) %.3f, LH %.3f"
          % (version, fill(big), fill([E for E in ts.LH if E.size > 1000])))
    spin = x["spins"][0][0]
    inp = dict(spin, Ms=Ms, Ws=Ws)
    t0 = time.perf_counter()
    p = nrgmps.task_poles_from_inputs(inp, nkry=NKRY)
    t_c = time.perf_counter() - t0
    As, Bs, Cs = task.mixed_gauge([np.asarray(M) for M in Ms])
    Ar, res, dropped = nrgmps.real_export([np.asarray(A) for A in As],
                                          [np.asarray(C) for C in Cs], allowed=1.0)
    inp_r = dict(spin, Ms=Ar, Ws=Ws)
    ts_r = task.TangentSpace(Ar, Ws)
    t0 = time.perf_counter()
    pr = nrgmps.task_poles_from_inputs(inp_r, nkry=NKRY)
    t_r = time.perf_counter() - t0
    A0, A1 = curve(p), curve(pr)
    dev = float(np.max(np.abs(A1 - A0)) / np.max(np.abs(A0)))
    print("[%s] real gauge: residual %.2e, dropped weight %.2e, dtype %s; "
          "e0 %.12f vs %.12f" % (version, res, dropped, ts_r.As[0].dtype,
                                 p["e0"], pr["e0"]))
    print("[%s] TASK nkry %d: complex-gauge run %.2f s, real-gauge run %.2f s, "
          "speedup %.2fx; curve |real-orig|/peak = %.2e; weights %.12f %.12f"
          % (version, NKRY, t_c, t_r, t_c / t_r, dev, np.sum(p["weight"]),
             np.sum(pr["weight"])))
    results.append((version, ts.As[0].dtype, t_c / t_r, dev))

v, dt, sp, dev = results[0]
ok = np.issubdtype(dt, np.complexfloating) and sp > 1.3 and dev < 1e-3
print("VERDICT: %s (python TASK dtype %s, real gauge %.2fx faster, curve moved "
      "%.1e of the peak)" % ("python heads run TASK complex; real gauge is "
                             "faster within tolerance" if ok else
                             "claim NOT supported", dt, sp, dev))
```

```
VERDICT: python heads run TASK complex; real gauge is faster within tolerance (python TASK dtype complex128, real gauge 2.68x faster, curve moved 3.1e-07 of the peak)
exit 0
```

**Reviewer**: the first version took the gauge up to the truncation weight
that Export accepts (1.4e-3), and the reviewer showed that the e0 guard
of TASK (1e-7) would then raise on a correct truncated head, and that a
complex H was not excluded. The bound and the real-H condition are the
answer to that review.

### 7. The fused apply of TASK copies five arrays of n chi^2 d D per site inside tensordot: laid out once per operator and contracted by matmul, it is 1.15 to 1.23 times faster, equal to 1e-15

`performance` &middot; CONFIRMED &middot; lens `perf-task`

**Status**: FIXED in `pyitensor/task.py` (`_fixed_left`,
`_apply_many_fused`, `_add_into`). Equal to rounding. Pinned by
`tests/test_audit_2026_12_13_task.py`; the old bit-level test
`test_task_krylov_stop.py::test_the_laid_out_operands_give_the_old_apply`
now compares to 1e-12.

```python
"""perf-task cand1: the TASK apply (TangentSpace._apply_many_fused, HEAD)
against the same products in layouts where every GEMM reads views and
writes what the next one reads (no transpose copies before tensordot,
in-place adds). Same products, same flops; only memory traffic changes.

1) equality at chi 16 (apply, and the Ritz values of block_krylov with
   the new apply patched in), 2) timing at chi 256, d 4, D_mpo 12 and 24,
   n = 1 (what batch_size() gives at production size) and n = 2.
Run with BLAS on one thread."""
import time
import numpy as np
from dmrgpy.pyitensor import task

rng = np.random.default_rng(1)


def random_chain(L, chi, d, D, symmetric=False):
    bonds = [min(d ** l, d ** (L - l), chi) for l in range(L + 1)]
    Ms = [rng.standard_normal((bonds[l], d, bonds[l + 1])) for l in range(L)]
    wb = [1] + [D] * (L - 1) + [1]
    Ws = []
    for l in range(L):
        W = rng.standard_normal((wb[l], d, d, wb[l + 1])) / np.sqrt(D * d)
        if symmetric:  # real symmetric operator: every site symmetric in (t, s)
            W = W + W.transpose(0, 2, 1, 3)
        Ws.append(W)
    return Ms, Ws


def new_fixed(ts, op):
    """The operands that do not depend on the vectors, laid out once per
    operator (as _fixed_left does for FX and RE1)."""
    Ws, LE, RE = op
    L, As = ts.L, ts.As
    LEc = [np.ascontiguousarray(E).reshape(E.shape[0] * E.shape[1], E.shape[2])
           for E in LE[:L]]  # (bra mpo, ket)
    REo = [None] + [np.ascontiguousarray(R.transpose(1, 2, 0)).reshape(
        R.shape[1] * R.shape[2], R.shape[0]) for R in RE[1:]]  # (mpo ket, bra)
    REk = [None, None] + [np.ascontiguousarray(R.transpose(2, 1, 0)).reshape(
        R.shape[2], R.shape[1] * R.shape[0]) for R in RE[2:]]  # (ket, mpo bra)
    FX2 = []
    for l in range(L - 1):
        X = np.tensordot(LE[l], As[l], axes=(2, 0))  # a w s z
        X = np.tensordot(X, Ws[l], axes=([1, 2], [0, 2]))  # a z t y
        a, z, t, y = X.shape
        FX2.append(np.ascontiguousarray(X.transpose(0, 2, 1, 3)).reshape(a * t, z * y))
    WL = [np.ascontiguousarray(W.transpose(1, 3, 0, 2)).reshape(
        W.shape[1] * W.shape[3], W.shape[0] * W.shape[2]) for W in Ws]  # (t y, w s)
    WR = [np.ascontiguousarray(W).reshape(W.shape[0] * W.shape[1],
                                          W.shape[2] * W.shape[3]) for W in Ws]  # (w t, s y)
    return LEc, REo, REk, FX2, WL, WR


def new_apply(ts, op, T, fx):
    """apply_many(op, T) with Rc stored as (n, ket, mpo, bra), Lc as
    (n, bra, mpo, ket), the left sum X as (n, bra, mpo, s, ket'), Z as
    (n, bra, t, mpo', ket') and the right sum as (n, ket, s, mpo', bra')."""
    LEc, REo, REk, FX2, WL, WR = fx
    Ws = op[0]
    L, As, Bs = ts.L, ts.As, ts.Bs
    n = T[0].shape[0]
    Rc = [None] * (L + 1)
    for l in range(L - 1, 0, -1):
        a, s, b = As[l].shape
        wl, t, _, wr = Ws[l].shape
        X = np.matmul(T[l].reshape(n, a * s, b), REk[l + 1])  # n, a s, wr b'
        if l < L - 1:
            X += np.matmul(As[l].reshape(a * s, b), Rc[l + 1].reshape(n, b, wr * b))
        X = np.matmul(WR[l], X.reshape(n * a, s * wr, b))  # n a, wl t, b'
        Rc[l] = np.matmul(X.reshape(n * a * wl, t * b),
                          Bs[l].conj().reshape(a, s * b).T).reshape(n, a, wl, a)
    out, Lc = [], None
    for l in range(L):
        a, s, b = As[l].shape
        wl, t, _, wr = Ws[l].shape
        X = np.matmul(LEc[l], T[l].reshape(n, a, s * b))  # n, a wl, s b
        if l > 0:
            X += np.matmul(Lc.reshape(n, a * wl, a), Bs[l].reshape(a, s * b))
        Z = np.matmul(WL[l], X.reshape(n * a, wl * s, b))  # n a, t wr, b
        del X
        Z = Z.reshape(n, a * t, wr * b)
        y = np.matmul(Z, REo[l + 1])  # n, a t, b
        if l < L - 1:
            y += np.matmul(FX2[l], Rc[l + 1].reshape(n, b * wr, b))
            Lc = np.matmul(As[l].conj().reshape(a * s, b).T, Z)  # n, b, wr b
        del Z
        Rc[l + 1] = None
        A2 = As[l].reshape(a * s, b)
        y = y - np.matmul(A2, np.matmul(A2.conj().T, y))  # gauge
        out.append(y.reshape(n, a, s, b))
    return out


def stack(ts, n):
    V = rng.standard_normal((n, ts.flat_size()))
    return ts.unflat_many(ts.gauge_many(V))


def rel(X, Y):
    return max(float(np.max(np.abs(x - y))) for x, y in zip(X, Y)) / \
        max(float(np.max(np.abs(y))) for y in Y)


# ---------------------------------------------------------------- 1) equality
Ms, Ws = random_chain(8, 16, 4, 12, symmetric=True)
ts = task.TangentSpace(Ms, Ws)
op = (ts.Ws, ts.LH, ts.RH)
fx = new_fixed(ts, op)
T = stack(ts, 2)
old = ts.apply_many(op, T)
unf = ts._apply_many_unfused(op, T)
new = new_apply(ts, op, T, fx)
e_apply = rel(new, old)
e_unf = rel(old, unf)
print("chi 16: |new-old|/|old| = %.2e   (HEAD fused vs unfused: %.2e)"
      % (e_apply, e_unf))

starts = [ts.unflat(rng.standard_normal(ts.flat_size())) for _ in range(2)]
_, n0, Hq0 = task.block_krylov(ts, starts, 10)
orig = task.TangentSpace._apply_many_fused
cache = {}
def patched(self, op, T):
    key = (id(self), id(op[1]))
    if key not in cache:
        cache[key] = new_fixed(self, op)
    return new_apply(self, op, T, cache[key])
task.TangentSpace._apply_many_fused = patched
try:
    _, n1, Hq1 = task.block_krylov(ts, starts, 10)
finally:
    task.TangentSpace._apply_many_fused = orig
w0, w1 = np.linalg.eigvalsh(Hq0), np.linalg.eigvalsh(Hq1)
e_ritz = float(np.max(np.abs(w0 - w1)) / np.max(np.abs(w0))) if n0 == n1 else np.inf
print("chi 16: block_krylov 10 blocks, %d/%d vectors, Ritz values |new-old|/max = %.2e"
      % (n0, n1, e_ritz))

# ---------------------------------------------------------------- 2) timing
def best(f, reps=2):
    out = []
    for _ in range(reps):
        t0 = time.perf_counter()
        f()
        out.append(time.perf_counter() - t0)
    return min(out)

speed = []
for D, n in [(12, 1), (12, 2), (24, 1), (24, 2)]:
    Ms, Ws = random_chain(12, 256, 4, D)
    ts = task.TangentSpace(Ms, Ws)
    op = (ts.Ws, ts.LH, ts.RH)
    ts._fixed_left(op)  # warm HEAD's constant operands
    t0 = time.perf_counter()
    fx = new_fixed(ts, op)
    t_fixed = time.perf_counter() - t0
    T = stack(ts, n)
    old = ts.apply_many(op, T)
    new = new_apply(ts, op, T, fx)
    e = rel(new, old)
    t_old = best(lambda: ts.apply_many(op, T))
    t_new = best(lambda: new_apply(ts, op, T, fx))
    speed.append(t_old / t_new)
    print("chi 256 D %2d n %d: HEAD %.2f s  new %.2f s  speedup %.2fx  "
          "(per vector %.2f / %.2f s; new layouts once per operator %.2f s)  "
          "|new-old|/|old| = %.1e" % (D, n, t_old, t_new, t_old / t_new,
                                      t_old / n, t_new / n, t_fixed, e))
    assert e < 1e-12
    del ts, op, fx, T, old, new

ok = e_apply < 1e-12 and e_ritz < 1e-10 and min(speed) > 1.05
print("VERDICT: %s (apply equal to %.1e, Ritz to %.1e, speedup %.2fx to %.2fx)"
      % ("layout rewrite is equal and faster" if ok else "claim NOT supported",
         e_apply, e_ritz, min(speed), max(speed)))
```

```
chi 16: |new-old|/|old| = 9.29e-16   (HEAD fused vs unfused: 1.06e-15)
chi 16: block_krylov 10 blocks, 22/22 vectors, Ritz values |new-old|/max = 1.17e-15
chi 256 D 12 n 1: HEAD 2.74 s  new 2.34 s  speedup 1.17x  (per vector 2.74 / 2.34 s; new layouts once per operator 0.54 s)  |new-old|/|old| = 1.1e-15
chi 256 D 12 n 2: HEAD 5.98 s  new 4.86 s  speedup 1.23x  (per vector 2.99 / 2.43 s; new layouts once per operator 0.54 s)  |new-old|/|old| = 1.2e-15
chi 256 D 24 n 1: HEAD 5.86 s  new 5.09 s  speedup 1.15x  (per vector 5.86 / 5.09 s; new layouts once per operator 1.28 s)  |new-old|/|old| = 1.4e-15
chi 256 D 24 n 2: HEAD 12.06 s  new 9.98 s  speedup 1.21x  (per vector 6.03 / 4.99 s; new layouts once per operator 1.29 s)  |new-old|/|old| = 1.5e-15
VERDICT: layout rewrite is equal and faster (apply equal to 9.3e-16, Ritz to 1.2e-15, speedup 1.15x to 1.23x)
exit 0
```

**Reviewer**: no finding in the apply (every layout traced, the first and
last site, bonds of 1, aliasing of the in-place adds, JAX).

### 8. For a head of S >= 1 the state joined at T > 0 is its own member: spin_states solves (Nf, 2Sz + 2), 2.9e-13 from the head, and the larger multiplet it promises is never joined

`cost` &middot; severity **LOW** &middot; NARROWED &middot; lenses `scan` and `su2`

**Status**: FIXED. `spin_states` solves (Nf, 2S + 2), S read once per head
(`_head_multiplet`), with Sz + 2 as a warned fallback. NUMBERS CHANGE for
heads of S >= 1 at T > 0 (0.0000 of the peak on the triplet dimer).
Pinned by `tests/test_audit_2026_12_13_cluster.py`.

```python
"""cand2: at T > 0, spin_states joins the lowest state of (Nf, 2Sz + 2). For a
head of S >= 1 solved at 2Sz = Nf mod 2 (a triplet as |1, 0>) that state is
the head's own member |1, 1>, which the SU(2) closure already builds, so the
solve adds nothing and the low excited multiplet of the same charge (the
singlet of two ferromagnetically coupled end spins) is missing from the
hand-over basis, the error spin_states was added to remove.

The model mirrors tests/test_nrgclustermps.py::test_the_spin_state_of_the_
head_charge_joins_the_basis_at_finite_temperature: the same two singly
occupied orbitals on 4 Wilson sites, once with the antiferromagnetic
superexchange of that test (singlet head, triplet above) and once with a
ferromagnetic Hund coupling of about the same size (triplet head, singlet
above). Runs on "python", maxm 64, keep None."""
import sys
import numpy as np

sys.path.insert(0, "<repo>/tests")
from dmrgpy import nrgclustermps, nrgspectral  # noqa: E402
from test_nrgclustermps import TD, ES, exact_route, hcluster, wilson  # noqa

import warnings  # noqa: E402
warnings.simplefilter("ignore")

V, TIPS, T, K0 = [1.0, 0.0], {"o0": 0}, 0.01, 1
MODELS = {
    "AF (test)": dict(e=[-0.5, -0.5], hop={(0, 1): 0.05}, U=[1.0, 1.0],
                      Jp=0.0, JH=0.0),
    "FM": dict(e=[-0.5, -0.5], hop={}, U=[1.0, 1.0], Jp=0.0, JH=0.005),
}
out = {}
for name, model in MODELS.items():
    eps, t = wilson(4)
    fc = nrgclustermps.cluster_head_chain(hcluster(model), V, TD, eps, t,
                                          itensor_version="python", maxm=64)
    np.random.seed(0)
    c, e0, _ = nrgclustermps.charge_scan(fc)
    sp = nrgclustermps.spin_states(c)
    dE = sp[0].head_energy - e0 if sp else float("nan")
    info, mem = nrgclustermps.multiplet_members(
        c, None, c.head_sector["Sz"]/2.0)
    rr = exact_route(model, V, TIPS, eps, t, 0.0, T)
    A = nrgspectral.curve(ES, *rr.by_operator["o0_up"], T=T, b=0.6)

    def err(states):
        r = nrgclustermps.tail_poles(c, K0, TIPS, keep=None, T=T,
                                     basis="joined", states=states)
        B = nrgspectral.curve(ES, *r.by_operator["o0_up"], T=T, b=0.6)
        return float(np.max(np.abs(A - B))/np.max(np.abs(A))), r.chi

    e_scan, chi_scan = err(nrgclustermps.scan_states(c))
    e_auto, chi_auto = err("auto")
    out[name] = (info["S"], dE, e_scan, e_auto)
    print("%-9s head %s S = %g (<S^2> %.6f), spin state %s at %+.3e from the "
          "head; error of the curve over the peak: scan states only %.4f "
          "(chi %d), auto %.4f (chi %d)"
          % (name, c.head_sector, info["S"], info["S2"],
             [s.head_sector for s in sp], dE, e_scan, chi_scan, e_auto,
             chi_auto))

S_fm, dE_fm, es_fm, ea_fm = out["FM"]
S_af, dE_af, es_af, ea_af = out["AF (test)"]
redundant = S_fm >= 1 and abs(dE_fm) < 1e-6
print("VERDICT: %s (FM: S = %g, spin state %.1e from the head, auto %.4f vs "
      "scan-only %.4f; AF: auto %.4f)"
      % ("HOLE: for the S >= 1 head the spin state is its own member and the "
         "FM curve stays off" if redundant and ea_fm > 2*ea_af else
         ("spin state redundant, but the FM error is small" if redundant
          else "no hole: the spin state is a new multiplet"),
         S_fm, dE_fm, ea_fm, es_fm, ea_af))
```

```
AF (test) head {'Nf': 6, 'Sz': 0} S = 0 (<S^2> 0.000000), spin state [{'Nf': 6, 'Sz': 2}] at +9.626e-03 from the head; error of the curve over the peak: scan states only 0.1076 (chi 80), auto 0.0257 (chi 128)
FM        head {'Nf': 6, 'Sz': 0} S = 1 (<S^2> 2.000000), spin state [{'Nf': 6, 'Sz': 2}] at +2.891e-13 from the head; error of the curve over the peak: scan states only 0.0517 (chi 112), auto 0.0517 (chi 112)
VERDICT: HOLE: for the S >= 1 head the spin state is its own member and the FM curve stays off (FM: S = 1, spin state 2.9e-13 from the head, auto 0.0517 vs scan-only 0.0517; AF: auto 0.0257)
exit 0
```

```python
"""cand1: spin_states of a head of S >= 1 solves a member of the head's own
multiplet, not an excited multiplet of larger spin.

spin_states(c) solves the lowest state of (Nf, 2Sz + 2) of the head. Its
docstring and kondo.md say this is "an excited multiplet of the same charge
and a larger spin". That holds only when the head has S = |M0|. The triplet
head of test_nrgclustermps_su2.py is found as |1, 0> (sector (6, 0)), so
(6, 2) holds |1, 1>, a member of the head's own triplet, degenerate with it
and equal to S^+|GS>/norm, which the SU(2) closure already joins. The
excited multiplet of larger spin, the quintet in (6, 4), is not joined. The
same head pinned with sector=(6, 2) gets the quintet instead, so the T > 0
basis depends on which member of the head multiplet was solved.

The verdict reads only exact facts: the sector and energy of spin_states
for both heads, and the overlap of the (6, 2) state with the member. The
curves at T = 0.1 against the exact route are printed as context."""
import sys
import warnings

import numpy as np

sys.path.insert(0, "<repo>/tests")
from dmrgpy import nrgclustermps as ncm, nrgmps, nrgspectral
from test_nrgclustermps import VERSIONS, ES, exact_route, wilson
from test_nrgclustermps_su2 import NF, NH, TIPS, TRIPLET, V, triplet_chain

warnings.simplefilter("ignore")
T = 0.1
ok = True
d02 = None
for version in VERSIONS:
    np.random.seed(0)
    fc = triplet_chain(version, 64)
    c0, e0, _ = ncm.charge_scan(fc, sector=(NF, 0), starts=1, scan_maxm=64)
    c2, e2, _ = ncm.charge_scan(fc, sector=(NF, 2), starts=1, scan_maxm=64)
    sp0 = ncm.spin_states(c0)
    sp2 = ncm.spin_states(c2)
    info, mem = ncm.multiplet_members(c0)
    ov = abs(nrgmps._mps_inner(mem[0].As, nrgmps.Export(sp0[0]).As))
    gap0 = sp0[0].head_energy - e0
    gap2 = sp2[0].head_energy - e0
    print(version, "head (6,0): S =", info["S"], "S2 =", info["S2"],
          "members =", info["members"])
    print(version, "spin_states of the (6,0) head:", sp0[0].head_sector,
          "E - E_head = %.3e" % gap0,
          "|<S^+GS/norm | spin state>| = %.12f" % ov)
    print(version, "spin_states of the (6,2) head:", sp2[0].head_sector,
          "E - E_head = %.6f" % gap2)
    ok = ok and (sp0[0].head_sector == dict(Nf=NF, Sz=2)
                 and abs(gap0) < 1e-6 and ov > 0.9999
                 and sp2[0].head_sector == dict(Nf=NF, Sz=4))
    if version == "python": # context: the curve at T = 0.1, python only
        eps, t = wilson(NH)
        rr = exact_route(TRIPLET, V, TIPS, eps, t, 0.0, T)
        A = nrgspectral.curve(ES, *rr.by_operator["o0_up"], T=T, b=0.6)
        quintet = ncm.sector_state(c0.head_scan["source"], NF, 4,
                                   maxm=c0.maxm)[0]

        def err(c, states):
            r = ncm.tail_poles(c, 1, TIPS, keep=None, T=T, states=states)
            B = nrgspectral.curve(ES, *r.by_operator["o0_up"], T=T, b=0.6)
            return r, B, float(np.max(np.abs(A - B))/np.max(np.abs(A)))
        out = {}
        for name, c, st in (
                ("(6,0) head, states=auto", c0, "auto"),
                ("(6,2) head, states=auto", c2, "auto"),
                ("(6,0) head, auto + quintet", c0,
                 ncm.scan_states(c0) + ncm.spin_states(c0) + [quintet])):
            r, B, e = err(c, st)
            out[name] = B
            print(version, name, "chi =", r.chi, "members =",
                  r.su2["members"], "states =", r.states,
                  "curve error against the exact route / peak = %.4f" % e)
        d02 = float(np.max(np.abs(out["(6,0) head, states=auto"]
                                  - out["(6,2) head, states=auto"]))
                    / np.max(np.abs(A)))
        print(version, "the same head solved as |1,0> and as |1,1>, "
              "states=auto: curves differ by %.4f of the peak at T = %g"
              % (d02, T))
print("VERDICT:", ("CONFIRMED, spin_states of an S=1 head at 2Sz=0 is the "
      "head's own member and the quintet is never joined" if ok else
      "REFUTED, spin_states joins a state outside the head multiplet")
      + ("" if d02 is None else "; the two members of one head give curves "
         "%.4f of the peak apart at T = %g" % (d02, T)))
```

```
python head (6,0): S = 1.0 S2 = 1.999999999999994 members = 1
python spin_states of the (6,0) head: {'Nf': 6, 'Sz': 2} E - E_head = 1.071e-12 |<S^+GS/norm | spin state>| = 1.000000000000
python spin_states of the (6,2) head: {'Nf': 6, 'Sz': 4} E - E_head = 0.372481
python (6,0) head, states=auto chi = 112 members = 2 states = [{'Nf': 5, 'Sz': 1}, {'Nf': 7, 'Sz': 1}, {'Nf': 6, 'Sz': 2}] curve error against the exact route / peak = 0.0423
python (6,2) head, states=auto chi = 112 members = 3 states = [{'Nf': 5, 'Sz': 1}, {'Nf': 7, 'Sz': 1}, {'Nf': 6, 'Sz': 4}] curve error against the exact route / peak = 0.0423
python (6,0) head, auto + quintet chi = 112 members = 4 states = [{'Nf': 5, 'Sz': 1}, {'Nf': 7, 'Sz': 1}, {'Nf': 6, 'Sz': 2}, {'Nf': 6, 'Sz': 4}] curve error against the exact route / peak = 0.0423
python the same head solved as |1,0> and as |1,1>, states=auto: curves differ by 0.0000 of the peak at T = 0.1
3 head (6,0): S = 1.0 S2 = 1.9999999999999996 members = 1
3 spin_states of the (6,0) head: {'Nf': 6, 'Sz': 2} E - E_head = -1.954e-14 |<S^+GS/norm | spin state>| = 1.000000000000
3 spin_states of the (6,2) head: {'Nf': 6, 'Sz': 4} E - E_head = 0.372481
VERDICT: CONFIRMED, spin_states of an S=1 head at 2Sz=0 is the head's own member and the quintet is never joined; the two members of one head give curves 0.0000 of the peak apart at T = 0.1
exit 0
```

**Reviewer (NARROWED)**: the curve does not move on the test dimer, with
or without the quintet, so this is a wasted full-maxm solve and a broken
promise of the docstring, not a wrong number there.

### 9. The edge warning of charge_scan says "raise span", a keyword cluster_poles did not take

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `scan`

**Status**: FIXED. `cluster_poles(span=1)` forwards it; the warning also
names `sector=`.

```python
"""cand4: the edge warning of charge_scan tells the caller to "raise span
(span=1)", but cluster_poles and cluster_didv, the public routes that call
charge_scan, have no span keyword and pass none (cluster_didv forwards its
kwargs to cluster_poles, whose extra kwargs go to head_tail_poles), so the
keyword the warning names cannot be given from them. Scripted solves (no
DMRG): the lowest sector stays at the edge after SCAN_EXTEND more sectors."""
import inspect
import types
import warnings

from dmrgpy import nrgclustermps

# energies fall with Nf without end, so the head is always at the top edge
SCRIPT = {nf: {32: [-1.0 - 0.01*nf], 256: [-1.001 - 0.01*nf]}
          for nf in range(10, 30)}
fc = types.SimpleNamespace(impurity=[0, 1, 2, 3], wilson=list(range(4, 18)),
                           maxm=256, nsweeps=30)


def fake(chain, Nf, Sz=None, maxm=None, nsweeps=None):
    m = chain.maxm if maxm is None else maxm
    e = SCRIPT[Nf][m][0]
    return types.SimpleNamespace(
        maxm=m, nsweeps=chain.nsweeps, head_sweeps=None,
        head_sector=dict(Nf=Nf, Sz=Nf % 2 if Sz is None else Sz),
        head_energy=e, head_source=chain), e


nrgclustermps.sector_state = fake
with warnings.catch_warnings(record=True) as wl:
    warnings.simplefilter("always")
    c, e0, en = nrgclustermps.charge_scan(fc, ne=3)
msgs = [str(w.message) for w in wl if "edge" in str(w.message)]
for m in msgs:
    print("warning:", m)
params = inspect.signature(nrgclustermps.cluster_poles.__wrapped__
                           if hasattr(nrgclustermps.cluster_poles,
                                      "__wrapped__")
                           else nrgclustermps.cluster_poles).parameters
src = inspect.getsource(inspect.unwrap(nrgclustermps.cluster_poles))
call = [ln.strip() for ln in src.splitlines() if "charge_scan(fc" in ln]
print("cluster_poles has a span keyword:", "span" in params)
print("its call of charge_scan:", call)
named = any("raise span" in m for m in msgs)
print("VERDICT: %s" % ("HOLE: the edge warning names span, which "
                       "cluster_poles cannot take" if named and
                       "span" not in params else "no hole"))
```

```
warning: charge_scan: the lowest sector Nf = 21 is at the edge of the scan 16..21, also after 3 more sectors were scanned beyond it, so a sector outside it may be lower; raise span (span=1) or give ne
cluster_poles has a span keyword: False
its call of charge_scan: ['c, _, _ = charge_scan(fc, ne=ne, scan_maxm=scan_maxm, starts=starts,']
VERDICT: HOLE: the edge warning names span, which cluster_poles cannot take
exit 0
```

### 10. order= given as a NumPy permutation is refused with "the truth value of an array is ambiguous" while a list works

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `scan`

**Status**: FIXED (`isinstance(order, str)` before the string compares).

```python
"""cand3: cluster_head_chain (and so cluster_poles and cluster_didv) refuses an
order given as a NumPy permutation, the natural output of np.argsort, with an
unrelated error: `order == "index"` on an int array is an elementwise
comparison (all False since NumPy 1.25), and `if` on it raises "The truth
value of an array ... is ambiguous". The same permutation as a list works.
No solve: the chain is only built."""
import sys
import numpy as np

sys.path.insert(0, "<repo>/tests")
from dmrgpy import nrgclustermps  # noqa: E402
from test_impurity_cluster_nrg import CLUSTERS  # noqa: E402
from test_nrgclustermps import TD, hcluster, wilson  # noqa: E402

eps, t = wilson(4)
model = CLUSTERS["trimer"]
res = {}
for label, order in (("list", [2, 0, 1]), ("tuple", (2, 0, 1)),
                     ("np.array", np.array([2, 0, 1])),
                     ("np.argsort", np.argsort([0.3, 0.5, 0.1]))):
    try:
        fc = nrgclustermps.cluster_head_chain(
            hcluster(model), [0.5, 0.5, 0.7], TD, eps, t, order=order,
            itensor_version="python")
        res[label] = ("ok", fc.orbital_pos)
    except Exception as err:  # what the claim is about
        res[label] = (type(err).__name__, str(err)[:90])
    print("order as %-10s -> %s" % (label, res[label]))
bad = res["list"][0] == "ok" and res["np.array"][0] != "ok"
print("VERDICT: %s" % ("HOLE: a NumPy permutation is refused with %s while "
                       "the list works" % res["np.array"][0] if bad else
                       "no hole: a NumPy permutation is accepted"))
```

```
order as list       -> ('ok', [1, 2, 0])
order as tuple      -> ('ok', [1, 2, 0])
order as np.array   -> ('ValueError', 'The truth value of an array with more than one element is ambiguous. Use a.any() or a.all(')
order as np.argsort -> ('ValueError', 'The truth value of an array with more than one element is ambiguous. Use a.any() or a.all(')
VERDICT: HOLE: a NumPy permutation is refused with ValueError while the list works
exit 0
```

### 11. Terms of zero coefficient set the default order of the head: two spellings of one Hamiltonian give [3, 2, 0, 1] and [0, 2, 3, 1]

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `scan`

**Status**: FIXED. The default order is read from the simplified operator;
the H set on the chain is unchanged. NUMBERS CHANGE through the order
(truncation and start noise of the head).

```python
"""cand5: graph_order reads the raw terms of the cluster operator, and
`0.0*op` keeps its terms (MultiOperator.multiply_scalar), so a term with a
zero coefficient, such as the pair hopping or the Hund term of an hcluster
written for every model with Jp = 0 and JH = 0, counts as a neighbour of
the bath orbital and sets the default order of the head. _check_cluster
simplifies only for its own checks and hands graph_order the raw operator.
No solve: the head chain is only built."""
import sys

sys.path.insert(0, "<repo>/tests")
from dmrgpy import fermionchain, nrgclustermps  # noqa: E402
from test_nrgclustermps import TD, hcluster, wilson  # noqa: E402

# four orbitals, bath on orbital 1, its one real neighbour orbital 2; the
# hcluster of the tests always adds Jp and JH terms on orbitals 0 and 1
model = dict(e=[0.0, 0.0, 0.0, 0.0], hop={(1, 2): 0.3, (2, 3): 0.2,
                                         (0, 3): 0.1},
             U=[1.0, 1.0, 1.0, 1.0], Jp=0.0, JH=0.0)
v = [0.0, 1.0, 0.0, 0.0]
fc0 = fermionchain.Spinful_Fermionic_Chain_Native(4)
h = hcluster(model)(fc0, list(range(4)))
raw = nrgclustermps.graph_order(h, v)
clean = nrgclustermps.graph_order(h.simplify(), v)
eps, t = wilson(4)
fc = nrgclustermps.cluster_head_chain(hcluster(model), v, TD, eps, t,
                                      itensor_version="python")
default = [fc.orbital_pos.index(j) for j in range(4)]
print("terms raw %d, simplified %d" % (len(h.op), len(h.simplify().op)))
print("graph_order on the raw operator:        ", raw)
print("graph_order on the simplified operator: ", clean)
print("default order of cluster_head_chain:    ", default)
print("VERDICT: %s" % ("HOLE: terms of zero coefficient set the default "
                       "order" if raw != clean and default == raw else
                       "no hole"))
```

```
terms raw 33, simplified 16
graph_order on the raw operator:         [3, 2, 0, 1]
graph_order on the simplified operator:  [0, 2, 3, 1]
default order of cluster_head_chain:     [3, 2, 0, 1]
VERDICT: HOLE: terms of zero coefficient set the default order
exit 0
```

### 12. The union of the hand-over contracts the blocks between two flipped partners again, which follow from the others by symmetry to 1.5e-15: 27% of the union contractions

`performance` &middot; CONFIRMED &middot; lens `perf-head`

**Status**: FIXED the same night (`UNION_FLIP_SHORTCUT`): the blocks
between two flip images come from blocks computed anyway, with two of
them per operator still contracted in full as a check that falls back
with a warning above `UNION_FLIP_TOL` = 1e-7 (a wrong image differs at
order one; the v3 builder leaves an exactly symmetric H asymmetric by
about 5e-9). Equal to rounding: on the trimer with k0 = 3 at T = 0.03
the curves with and without it agree to 1e-13 of the peak on both
backends, with no fallback; the wall time of that small call did not
move (114 against 112 s on v3), since the union is a small part of it
there. Pinned by `tests/test_audit_2026_12_13_union.py`. The same symmetry holds in
`nrgmps._joined_basis`, where it would save 42% of the contractions; that
one is open (second hunt, below).

```python
"""cand3 (perf-head): the block contractions of _union_basis.

With m exports (head, states and members) and flip=True the union has
n = 2m generators [e_1, R e_1, e_2, R e_2, ...], R = (x)u the spin flip of
spin_flip_matrix, real and orthogonal. M(op) contracts every pair from
site 0: n(n+1)/2 block_matrix (or overlap) calls for G, N, Sz and H, n^2
for f_up, f_dn and each tip. For two flipped partners

    <R g|O|R h> = <g|R^T O R|h>,

and R^T O R is O for G (R orthogonal), N, and the block H of a B = 0,
SU(2) head; -Sz for Sz; -f_dn for f_up and f_up for f_dn (from
R c_up R^T = c_dn, R c_dn R^T = -c_up, the relations spin_flip_matrix
fixes, and R keeps the parity of every site, so it commutes with the
Jordan-Wigner string). So the m(m+1)/2 (R, R) blocks of each symmetric
operator and the m^2 of f_up and f_dn follow from blocks computed anyway.

Part A checks these relations on the trimer head at T > 0 (exports of the
head, scan_states and spin_states) and measures the share of the
contraction time they would save. Part B prints the dtype of the MPO
arrays Export.mpo returns (a complex W runs every contraction in complex
arithmetic on real isometries). Part C times one block_matrix at the
production shape (chi 256, d 4, 23 block sites, MPO bond 12, random real
isometries) with a real and with a complex W.
"""
import sys
import time
import warnings

import numpy as np

sys.path.insert(0, "<11de86a7>/tests")

from dmrgpy import cppext, nrgclustermps, nrgmps, wilsonchain
from test_impurity_cluster_nrg import CLUSTERS
from test_nrgclustermps import TD, hcluster

version = 3 if cppext.available(3) else "python"
NH, MAXM, K0 = (7, 48, 2) if version == 3 else (5, 24, 1)
eps, t = wilsonchain.wilson_chain(NH, Lambda=2.0, band=(-0.5, 0.5), z=0.3,
                                  mesh="zp")
fc = nrgclustermps.cluster_head_chain(hcluster(CLUSTERS["trimer"]),
                                      [0.0, 0.6, 0.8], TD, eps, t,
                                      itensor_version=version, maxm=MAXM)
np.random.seed(3)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    c, e0, en = nrgclustermps.charge_scan(fc, scan_maxm=MAXM//3)
    states = nrgclustermps.scan_states(c) + nrgclustermps.spin_states(c)
    exs = [nrgmps.Export(c)] + [nrgmps.Export(s) for s in states]
p = len(c.impurity) + K0
shared = nrgclustermps._with_cached_mpo(exs[0])
for e in exs:
    e.mpo = shared.mpo # one cache, so that part A times contractions only
u = nrgmps.spin_flip_matrix(c, exs[0])
gens = []
for e in exs:
    gens += [e, e.flipped(u)]
Nop, Szop = nrgmps.block_charges(c, p)
ops = dict(G=None, N=Nop, Sz=Szop, H=nrgmps.block_hamiltonian(c, p),
           Cup=c.Cup[p], Cdn=c.Cdn[p])
for name, op in ops.items():
    if op is not None:
        shared.mpo(op) # build once, outside the timings
print("backend", version, "head", len(fc.impurity) + NH, "sites, maxm",
      MAXM, "bond p =", p, "exports", len(exs), "generators", len(gens),
      "chi", [g.chi(p) for g in exs])

# Part B
print("Part B, dtype of Export.mpo:",
      {k: str(shared.mpo(op)[0].dtype) for k, op in ops.items()
       if op is not None})
cplx = any(np.iscomplexobj(shared.mpo(op)[0]) for op in ops.values()
           if op is not None)

# Part A
SYM = ("G", "N", "Sz", "H")
blocks, times = {}, {}
for name, op in ops.items():
    n = len(gens)
    for i in range(n):
        for j in range(n):
            if name in SYM and j < i:
                continue
            t0 = time.perf_counter()
            b = (gens[i].overlap(gens[j], p) if op is None
                 else gens[i].block_matrix(op, p, gens[j]))
            times[(name, i, j)] = time.perf_counter() - t0
            blocks[(name, i, j)] = b
rule = dict(G=("G", 1.0), N=("N", 1.0), Sz=("Sz", -1.0), H=("H", 1.0),
            Cup=("Cdn", -1.0), Cdn=("Cup", 1.0))
t_all = sum(times.values())
t_save, worst = 0.0, {}
for name in ops:
    src, sign = rule[name]
    scale = max(np.max(np.abs(b)) for (k, _, _), b in blocks.items()
                if k == name)
    dev = 0.0
    for (k, i, j), b in blocks.items():
        if k != name or i % 2 == 0 or j % 2 == 0:
            continue
        ref = blocks[(src, i - 1, j - 1)]
        dev = max(dev, float(np.max(np.abs(b - sign*ref)))/scale)
        t_save += times[(k, i, j)]
    worst[name] = dev
    print("Part A %-3s blocks %3d, (R,R) blocks %3d, max |<Rg|O|Rh> - "
          "rule|/max %.2e" % (name, sum(1 for k in blocks if k[0] == name),
                              sum(1 for k in blocks if k[0] == name
                                  and k[1] % 2 and k[2] % 2), dev))
print("Part A: (R,R) blocks take %.3f s of %.3f s of contractions (%.0f%%)"
      % (t_save, t_all, 100*t_save/t_all))

# Part C
rng = np.random.default_rng(0)
chi, d, L, w = 256, 4, 23, 12
As, a = [], 1
for j in range(L):
    b = min(chi, a*d)
    Q, _ = np.linalg.qr(rng.standard_normal((a*d, b)))
    As.append(np.ascontiguousarray(Q.reshape(a, d, b)))
    a = b
W = [rng.standard_normal((1 if j == 0 else w, d, d, 1 if j == L - 1 else w))
     for j in range(L)]
ex = nrgmps.Export.__new__(nrgmps.Export)
ex.As, ex.L = As, L
tc = {}
for kind, WW in (("real", W), ("complex", [x.astype(complex) for x in W])):
    ex.mpo = lambda op, WW=WW: WW
    t0 = time.perf_counter()
    Mr = ex.block_matrix(None, L - 1)
    tc[kind] = time.perf_counter() - t0
print("Part C, one block_matrix at chi %d, w %d, %d sites: real W %.2f s, "
      "complex W %.2f s (x%.1f)" % (chi, w, L, tc["real"], tc["complex"],
                                    tc["complex"]/tc["real"]))
ok = max(worst.values()) < 1e-10
print("VERDICT: the (R,R) blocks %s the rule to %.1e and are %.0f%% of the "
      "union contractions; Export.mpo is %s, so a real W would save %s" % (
          "follow" if ok else "do NOT follow", max(worst.values()),
          100*t_save/t_all, "complex" if cplx else "real",
          "x%.1f per contraction" % (tc["complex"]/tc["real"]) if cplx
          else "nothing"))
```

```
backend 3 head 10 sites, maxm 48 bond p = 5 exports 4 generators 8 chi [48, 48, 48, 48]
Part B, dtype of Export.mpo: {'N': 'float64', 'Sz': 'float64', 'H': 'float64', 'Cup': 'float64', 'Cdn': 'float64'}
Part A G   blocks  36, (R,R) blocks  10, max |<Rg|O|Rh> - rule|/max 3.87e-24
Part A N   blocks  36, (R,R) blocks  10, max |<Rg|O|Rh> - rule|/max 8.83e-18
Part A Sz  blocks  36, (R,R) blocks  10, max |<Rg|O|Rh> - rule|/max 2.22e-16
Part A H   blocks  36, (R,R) blocks  10, max |<Rg|O|Rh> - rule|/max 5.74e-16
Part A Cup blocks  64, (R,R) blocks  16, max |<Rg|O|Rh> - rule|/max 1.45e-15
Part A Cdn blocks  64, (R,R) blocks  16, max |<Rg|O|Rh> - rule|/max 1.45e-15
Part A: (R,R) blocks take 0.068 s of 0.255 s of contractions (27%)
Part C, one block_matrix at chi 256, w 12, 23 sites: real W 3.40 s, complex W 11.71 s (x3.4)
VERDICT: the (R,R) blocks follow the rule to 1.5e-15 and are 27% of the union contractions; Export.mpo is real, so a real W would save nothing
exit 0
```

## The second hunt, over the fixes of the night

Three more read-only Opus lenses then hunted over the three fix commits
(`d925e7fa`, `07f3dfdc`, `763cfda5`) and what they make reachable, with
the same rules. What they found, with the outputs on `763cfda5` (S1, S2)
or on the tree of its fixes (S3, S4):

### S1. A constant of H loosened the spin-flip check by its own size: a field of 4e-5, refused bare, passed with a constant of 100

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `refusals`

**Status**: FIXED. The scale of `_check_cluster` leaves out the constant
terms, as the thresholds rule asks. Pinned by
`tests/test_audit_2026_12_13_cluster.py::test_a_constant_does_not_loosen_the_field_check`.

```python
"""cand4: the spin flip check scales its bound by cmax, the largest
coefficient of the canonical form of H, and that includes a constant
(an identity term, an energy offset such as a core energy or the U/4 of
U(n_up - 1/2)(n_dn - 1/2)). The offset is its own flip image and cancels
in H - R H R^dag, but it loosens the bound FLIP_TOL*cmax: a Zeeman field
that is refused on the bare cluster passes silently once a constant of
100 is added, although the physics (and the solved head) is the same.
On the test dimer (cmax = U = 1) a field h (n_up - n_dn) on both
orbitals gives rms 2h: h = 2e-5 gives 4e-5, refused at 1e-6 and passed
at 1e-4."""
import sys
import warnings
sys.path.insert(0, "<11de86a7>2/tests")
from dmrgpy import nrgclustermps as ncm  # noqa: E402
from test_impurity_cluster_nrg import CLUSTERS  # noqa: E402
from test_nrgclustermps import TD, hcluster, wilson  # noqa: E402

H = 2e-5
base = hcluster(CLUSTERS["dimer"])
eps, t = wilson(3)


def with_field(offset):
    def h(fc, pos):
        out = base(fc, pos)
        for i in range(2):
            out = out + H*(fc.Nup[pos[i]] - fc.Ndn[pos[i]])
        return out + offset # a constant: offset times the identity
    return h


res = {}
for offset in (0.0, 100.0):
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        try:
            ncm.cluster_head_chain(with_field(offset), [1.0, 0.0], TD, eps, t,
                                   itensor_version="python", maxm=64)
            res[offset] = "accepted"
        except ValueError as err:
            res[offset] = "REFUSED (%s)" % str(err)[100:170]
    fw = [w for w in wl if "spin flip" in str(w.message)]
    print("offset %g: %s, flip warnings %d" % (offset, res[offset], len(fw)))
hole = res[0.0].startswith("REFUSED") and res[100.0] == "accepted"
print("VERDICT: %s" % ("CONFIRMED: a constant offset lets the same field "
                       "pass silently" if hole else "REFUTED"))
```

```
offset 0: REFUSED (_up): H - R H R^dag has eigenvalues of root mean square 4e-05, 4e-05 o), flip warnings 0
offset 100: accepted, flip warnings 0
VERDICT: CONFIRMED: a constant offset lets the same field pass silently
exit 0
```

### S2. didv_from_twists compared the model fields of its twists exactly: a mu, a Gamma or a T one ulp apart, as two nodes give, was refused as another model

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `refusals`

**Status**: FIXED (`TWIST_FIELD_TOL` = 1e-12 relative, and a 0-d array T
is a T). Pinned by
`tests/test_audit_2026_12_13_cluster.py::test_twists_of_one_model_agree_to_the_last_bits`.

```python
"""cand2: didv_from_twists compares the model fields of its twists
(_TWIST_FIELDS: Gamma, D, Lambda, mesh, n, nh, mu, k0) with exact `!=`,
while T gets a relative tolerance of 1e-12 and z one of 1e-12. Twists run
as separate jobs (the documented use) with mu or Gamma computed by
floating point arithmetic (mu from a dense eigh, as in
calibrate_certificates.py, on nodes with other BLAS kernels; or simply
0.1 + 0.2 against 0.3) are refused as "not the twists of one model"."""
import sys
import warnings
import numpy as np
sys.path.insert(0, "<11de86a7>2/tests")
from dmrgpy import nrgclustermps as ncm  # noqa: E402
from test_audit_2026_12_13_cluster import twist  # noqa: E402

warnings.simplefilter("ignore")
es = np.linspace(-1e-3, 1e-3, 21)
out = {}
cases = {
    "mu 0.3 vs 0.1+0.2": [twist(0.0, mu=0.3), twist(0.5, mu=0.1 + 0.2)],
    "Gamma 1 ulp": [twist(0.0), twist(0.5, Gamma=np.nextafter(0.05, 1.0))],
    "T 1 ulp, T=None (default path)": [twist(0.0),
                                       twist(0.5, T=np.nextafter(1e-3, 1))],
}
contrast = [twist(0.0), twist(0.5, T=np.nextafter(1e-3, 1))]
for name, rs in cases.items():
    try:
        c, _ = ncm.didv_from_twists(es, rs)
        out[name] = "averaged"
    except ValueError as err:
        out[name] = "REFUSED: %s" % str(err)[:110]
    print(name, "->", out[name])
try:
    ncm.didv_from_twists(es, contrast, 1e-3)
    ctr = "averaged"
except ValueError as err:
    ctr = "REFUSED: %s" % str(err)[:80]
print("T 1 ulp with T=1e-3 given (contrast, 1e-12 tolerance) ->", ctr)
refused = [k for k in cases if out[k].startswith("REFUSED")]
print("VERDICT: %s (%d of 3 one-ulp differences refused; with T given: %s)"
      % ("CONFIRMED" if refused else "REFUTED", len(refused),
         ctr.split(":")[0]))
```

```
mu 0.3 vs 0.1+0.2 -> REFUSED: didv_from_twists: the twists differ in mu (0.3, 0.30000000000000004), so they are not the twists of one model 
Gamma 1 ulp -> REFUSED: didv_from_twists: the twists differ in Gamma (0.05, np.float64(0.05000000000000001)), so they are not the twis
T 1 ulp, T=None (default path) -> REFUSED: didv_from_twists: the results were solved at different T (0.001, 0.001); one average has one T
T 1 ulp with T=1e-3 given (contrast, 1e-12 tolerance) -> averaged
VERDICT: CONFIRMED (3 of 3 one-ulp differences refused; with T given: averaged)
exit 0
```

### S3. The closure of finding 1 also reaches the spin-head route of nrgmps, where a test still pinned the plain basis (chi 64) and another passed blind

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `closure`

**Status**: FIXED. On the spin heads of `test_sector_graded_bonds.py`
the hand-over joins 0 to 9 directions (64 to 73 states), the curve moves
by 8e-5 of the peak and the missing weight falls from 2.8e-2 to 1.7e-2 of
the sum rule; the test now allows 64 to 128 states. The test of
`symmetric="auto"` in `test_nrgmps.py`, whose head is exact and so adds
nothing, is renamed and says what it pins. Four texts that still said
"a 2Sz = 0 head gets the plain basis" are corrected, and the warning on
an explicit plain basis with TASK now fires for every 2Sz.

```python
"""cand1 (closure): the hand-over of the 2Sz = 0 "python" head of
tests/test_sector_graded_bonds.py::test_the_nrg_head_is_graded_and_hands_over.

That test calls nrgmps.head_tail_poles(c, m=4, keep=200, task=False,
solved=True) on one spin and 7 Wilson sites (Nf = 8, 2Sz = 0, maxm 64) and
pins r.chi == 64 and a warning that matches "holds 64 states". Since
763cfda5 symmetric="auto" takes the joined basis for this head, whose
truncated bond 3 (128 states cut to 64) the "python" truncation can cut
through a spin multiplet, so the closed basis can hold more than 64 states.
The commit did not touch this test (the test is unseeded, so the script
takes three seeds per coupling). For the case that joins the most it
prints the text of the warning of the default call, how far the default
curve moved from the plain-basis curve (the spin route has no measurement
in docs/numerical_changes.md), and the missing weight, which
tests/test_nrgmps.py::test_head_tail_join_carries_the_sum_rule bounds
below at 1e-3 of the sum rule on the same model at jf = 0.4 (fresh solve).
"""
import copy
import warnings

import numpy as np

from dmrgpy import nrgmps, nrgspectral, ysr


def nrg_head(jf):
    fc = ysr.spin_chain_on_metal(1, 7, JK=jf*ysr.lambda_factor(4.0),
                                 Lambda=4.0, itensor_version="python")
    fc.maxm, fc.nsweeps = 64, 20
    return fc


rows, raised = [], []
for jf in (0.3, 0.4, 0.5):
    for seed in (0, 1, 2):
        np.random.seed(seed)
        c = copy.deepcopy(nrg_head(jf))
        c.set_conserved_sector(Nf=8, Sz=0)
        c.gs_energy()
        c.promote_to_dense()
        c.head_sector = dict(Nf=8, Sz=0)
        ex = nrgmps.Export(c)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            shp, _ = nrgmps.handover_shell(c, 2, Lambda=4.0, export=ex)
            try:
                shj, _ = nrgmps.handover_shell(c, 2, Lambda=4.0, export=ex,
                                               symmetric=True)
                cj = shj.info["chi"]
            except RuntimeError as e:
                raised.append((jf, seed, str(e)[:90]))
                cj = -1
        print("jf %.1f seed %d: chi plain %d, joined %d"
              % (jf, seed, shp.info["chi"], cj))
        rows.append((cj - shp.info["chi"], jf, seed, c))

grow = [r for r in rows if r[0] > 0]
dev, mw, msg, chi_def = 0.0, None, [], None
if grow:
    _, jf, seed, c = max(grow, key=lambda r: r[0])
    es = np.concatenate([-np.logspace(0, -6, 61), np.logspace(-6, 0, 61)])
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        r = nrgmps.head_tail_poles(c, m=4, keep=200, task=False,
                                   solved=True, n_tail=40)
    msg = [str(w.message)[:75] for w in rec
           if "hand-over basis" in str(w.message)]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r0 = nrgmps.head_tail_poles(c, m=4, keep=200, task=False,
                                    solved=True, n_tail=40, symmetric=False)
    floor = nrgspectral.FLOOR*max(r.omega_N, r0.omega_N)
    A = nrgspectral.curve(es, r.omega, r.weight, omega_N=r.omega_N, b=0.8,
                          floor=floor)
    A0 = nrgspectral.curve(es, r0.omega, r0.weight, omega_N=r0.omega_N,
                           b=0.8, floor=floor)
    dev = float(np.max(np.abs(A - A0))/np.max(A0))
    mw = (r.missing_weight/r.sum_rule, r0.missing_weight/r0.sum_rule)
    chi_def = r.chi
    print("largest join: jf %.1f seed %d, default chi %d, warning %r"
          % (jf, seed, r.chi, msg))
    print("default curve - plain curve: %.3e of the peak; missing weight "
          "%.3e default, %.3e plain (of the sum rule)" % (dev, mw[0], mw[1]))
print("raised:", raised)
print("VERDICT: %d of %d heads join directions, %d raise; the asserts "
      "r.chi == 64 and 'holds 64 states' of test_the_nrg_head_is_graded_"
      "and_hands_over %s; the spin-route curve moved by %.2e of the peak; "
      "missing weight %s 1e-3 of the sum rule"
      % (len(grow), len(rows), len(raised),
         "FAIL on those heads" if grow or raised else "still hold",
         dev, "n/a" if mw is None else ("above" if mw[0] > 1e-3
                                         else "BELOW")))
```

```
jf 0.3 seed 0: chi plain 64, joined 64
jf 0.3 seed 1: chi plain 64, joined 64
jf 0.3 seed 2: chi plain 64, joined 68
jf 0.4 seed 0: chi plain 64, joined 68
jf 0.4 seed 1: chi plain 64, joined 67
jf 0.4 seed 2: chi plain 64, joined 68
jf 0.5 seed 0: chi plain 64, joined 70
jf 0.5 seed 1: chi plain 64, joined 73
jf 0.5 seed 2: chi plain 64, joined 64
largest join: jf 0.5 seed 1, default chi 73, warning ['head_tail_poles: the hand-over basis at the Wilson site 2 holds 73 states, ']
default curve - plain curve: 7.967e-05 of the peak; missing weight 1.719e-02 default, 2.779e-02 plain (of the sum rule)
raised: []
VERDICT: 6 of 9 heads join directions, 0 raise; the asserts r.chi == 64 and 'holds 64 states' of test_the_nrg_head_is_graded_and_hands_over FAIL on those heads; the spin-route curve moved by 7.97e-05 of the peak; missing weight above 1e-3 of the sum rule
exit 0
```

```
python: head_sector {'Nf': 8, 'Sz': 0}, bond dimensions [2, 4, 6, 24, 52, 16, 4] (maxm 64); chi {'auto': 52, True: 52, False: 52}; _joined_basis calls {'auto': 1, True: 1, False: 0}
3: head_sector {'Nf': 8, 'Sz': 0}, bond dimensions [2, 4, 6, 24, 52, 16, 4] (maxm 64); chi {'auto': 52, True: 52, False: 52}; _joined_basis calls {'auto': 1, True: 1, False: 0}
VERDICT: the docstring and name of the test say 'auto' is the plain basis on the 2Sz = 0 head, and its assert chi['auto'] == chi[False] [('python', 'passes blind: auto calls _joined_basis and all three chi are equal'), (3, 'passes blind: auto calls _joined_basis and all three chi are equal')]
exit 0
```

### S4. The layouts of the TASK apply keep two more copies of the environments per operator, not counted by batch_size: 0.4 to 0.8 GB at 34 sites and chi 256, 1.5 to 3 GB at chi 512

`cost` &middot; CONFIRMED &middot; lens `taskfix`

**Status**: OPEN, documented in the docstrings of `_fixed_left` and
`batch_size`. It matters for a card of 12 GB at maxm 512.

```
L 5, d 4, chi per bond [4, 16, 16, 4], D per bond [11, 6, 6, 5], dtype float64
bytes: LH 26640 RH 26640, fixed before 98312, fixed now 151576 (extra 2.00 env copies)
L 34 chi 256 D 11: one env copy 0.19 GB, extra of d925e7fa 0.38 GB, all fixed operands 1.33 GB, BATCH_BYTES 0.27 GB
L 34 chi 256 D 22: one env copy 0.38 GB, extra of d925e7fa 0.76 GB, all fixed operands 2.66 GB, BATCH_BYTES 0.27 GB
L 34 chi 512 D 11: one env copy 0.76 GB, extra of d925e7fa 1.52 GB, all fixed operands 5.33 GB, BATCH_BYTES 0.27 GB
L 34 chi 512 D 22: one env copy 1.52 GB, extra of d925e7fa 3.05 GB, all fixed operands 10.66 GB, BATCH_BYTES 0.27 GB
VERDICT: CONFIRMED, the fixed operands grew by 2.00 env copies, not counted by batch_size
exit 0
```

Not confirmed by their own run: the REAL_TOL branch of `_task_state`
reaches at most 0.064 of the e0 guard (its docstring now names the
branch); the matmul apply agrees with the unfused one on every shape
tried (per-site D, a complex non-Hermitian operator, `pad_bonds`,
`expand()`, L = 1 and 2) to 7e-16; a spin head gives a float64 TASK run.
Left open: the values of `device=` and `store=` are still checked after
the solves.

The cost of the joined basis of `nrgmps` (closure, candidate 5, measured:
the four rules hold to 2.3e-15, and 42% of the block contractions of a
joined hand-over follow from the others) was then taken the same night
(`JOINED_FLIP_SHORTCUT`): <Ra|O|Rb> is the block of the image of O under
the flip and <Ra|O|b> the transpose of <a|O|Rb> for a symmetric O, each
operator checked first on a random probe basis of bond dimension 3 at
`JOINED_FLIP_TOL` = 1e-7, and the MPO of each operator is built once.
A hand-over contracts 22 blocks in place of 38, the cluster route at
T = 0 takes the same rules, and on a spin head at bond 12 the resolvent
agrees with the full contraction to 3e-12 of the peak on both backends,
with no fallback. Pinned by `tests/test_audit_2026_12_13_joined.py`.

```python
import sys, time, warnings
import numpy as np
from dmrgpy import nrgmps, ysr
warnings.simplefilter("error", RuntimeWarning)
for version in (3, "python"):
    fc = ysr.spin_chain_on_metal(1, 15, site=0, JK=0.3, Js=0.0, Lambda=3.0, itensor_version=version)
    fc.maxm, fc.nsweeps = 64, 20
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        c, e0 = nrgmps.head_state(fc)
    out = {}
    for flag in (True, False):
        nrgmps.JOINED_FLIP_SHORTCUT = flag
        t0 = time.time()
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            r = nrgmps.head_tail_poles(c, k0=11, keep=150, task=False, n_tail=20, solved=True, symmetric=True)
        out[flag] = (r, time.time() - t0, [str(w.message)[:90] for w in wl if "_joined_basis" in str(w.message)])
    a, b = out[True][0], out[False][0]
    z = np.linspace(-1, 1, 401)*1e-3 + 1e-5j
    ga = np.sum(a.weight[None, :]/(z[:, None] - a.omega[None, :]), axis=1)
    gb = np.sum(b.weight[None, :]/(z[:, None] - b.omega[None, :]), axis=1)
    print(version, "sector", c.head_sector, "chi", a.chi, b.chi, "resolvent diff %.2e of peak" % (np.max(np.abs(ga - gb))/np.max(np.abs(gb))),
          "warnings", out[True][2], "time %.1f s vs %.1f s" % (out[True][1], out[False][1]), flush=True)
```

```
3 sector {'Nf': 16, 'Sz': 0} chi 64 64 resolvent diff 1.79e-12 of peak warnings [] time 0.4 s vs 0.5 s
python sector {'Nf': 16, 'Sz': 0} chi 92 92 resolvent diff 3.30e-12 of peak warnings [] time 0.7 s vs 0.7 s
```

## The third hunt, over the NRG tail and the spin route

Three more read-only Opus lenses then read code the night had not touched:
`tail` (the physics of the NRG tail in `nrgspectral.py`), `tailcost` (its
cost at production keep) and `spinroute` (the Kondo NRG with an MPS head
of `nrgmps.py` beyond the flip closure). Their repros ran on `a47ffffe`.

### T1. On the exact route a cluster with a Zeeman field was averaged over the spin flip, which gave the zero-field curve to 1e-14 of the peak

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `tail`

**Status**: FIXED (`d6708eb7`): `fermion_impurity_shell` compares the
spectra of 2Sz and -2Sz and switches the average off, with a warning,
above `FLIP_SPECTRUM_TOL` = 1e-8 of the spread of the energies. Pinned by
`tests/test_audit_2026_12_13_tail.py`.

```python
"""cand1 (tail): a Zeeman field on a fermion cluster is erased silently by
fermion_impurity_shell(flip=True), the default.

With H(B) = H(0) + B Sz_tot the eigenvectors do not depend on B (Sz_tot is
conserved) and the energies of (Ne, 2Sz) are E0 + B Sz. The default flip
sets (Ne, 2Sz) and (Ne, -2Sz) to their mean, which is E0: the start shell
of B is that of B = 0 to roundoff, info["B"] is 0.0, so the iteration
averages too, and impurity_didv returns the B = 0 curve with no warning.
The MPS cluster route refuses such a cluster since 2026-12-13
(nrgclustermps._check_cluster, finding 2 of that record).

PREDICTION: flip default, B = 0.05 against B = 0: max diff below 1e-10 of
the peak. flip=False, B = 0.05 against B = 0: above 5e-2 of the peak. No
RuntimeWarning on the default call.
One core, below 1 GB, about 1 to 3 minutes."""
import os
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "1"
import sys
sys.path.insert(0, "<11de86a7>3/src")
import warnings
import numpy as np # before dmrgpy
from dmrgpy import nrgspectral

TRIMER = dict(e=[0.05, -0.1, 0.02], hop={(0, 1): 0.3, (1, 2): -0.25,
                                         (0, 2): 0.05},
              U=[0.9, 0.6, 0.8], Jp=0.12, JH=0.08)


def modes(nm):
    Z, a = np.diag([1.0, -1.0]), np.array([[0.0, 1.0], [0.0, 0.0]])
    out = []
    for j in range(nm):
        m = np.ones((1, 1))
        for o in [Z]*j + [a] + [np.eye(2)]*(nm - j - 1):
            m = np.kron(m, o)
        out.append(m)
    return out


def cluster_h(cu, cd, e, hop, U, Jp=0.0, JH=0.0):
    no = len(e)
    n = [cu[i].T @ cu[i] + cd[i].T @ cd[i] for i in range(no)]
    H = sum(e[i]*n[i] + U[i]*(cu[i].T @ cu[i]) @ (cd[i].T @ cd[i])
            for i in range(no))
    for (i, j), t in hop.items():
        for c in (cu, cd):
            h = c[i].T @ c[j]
            H = H + t*(h + h.T)
    p = cu[0].T @ cu[1] @ cd[0].T @ cd[1]
    H = H + Jp*(p + p.T)
    z0, p0 = 0.5*(cu[0].T @ cu[0] - cd[0].T @ cd[0]), cu[0].T @ cd[0]
    z1, p1 = 0.5*(cu[1].T @ cu[1] - cd[1].T @ cd[1]), cu[1].T @ cd[1]
    H = H - 2*JH*(z0 @ z1 + 0.5*(p0 @ p1.T + p0.T @ p1))
    return H


c = modes(6)
cu, cd = c[0::2], c[1::2]
H0 = cluster_h(cu, cd, **TRIMER)
Sz = 0.5*sum(cu[i].T @ cu[i] - cd[i].T @ cd[i] for i in range(3))
es = np.linspace(-0.6, 0.6, 121) + 1e-3
T, GAMMA = 0.01, 0.05
KW = dict(nz=2, b=0.3, spin_factor=1.0, n=30, keep=300, D=1.0, Lambda=2.0)


def run(B, flip):
    E, F, ops = nrgspectral.dense_cluster_blocks(H0 + B*Sz, cu, cd,
                                                 v=[0.6, 0.0, 0.8],
                                                 tips={"o0": 0, "o2": 2})
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        st = nrgspectral.fermion_impurity_shell(E, F, ops, mu=0.12, flip=flip)
        _, out, info = nrgspectral.impurity_didv(es, st, GAMMA, T, **KW)
    # the comb warning of nz*b < 1 is about the twist average, not the field
    runtime = [str(w.message)[:90] for w in rec
               if issubclass(w.category, RuntimeWarning)
               and "comb" not in str(w.message)]
    return out, info, runtime, st


A0, i0, w0, s0 = run(0.0, True)
AB, iB, wB, sB = run(0.05, True)
AF, iF, wF, sF = run(0.05, False)
print("start info B (default flip, B=0.05):", sB.info["B"],
      " flip used:", iB["results"][0].flip)
print("RuntimeWarnings of the default call at B=0.05:", wB)
dflip, dtrue = 0.0, 0.0
for k in A0:
    peak = np.max(np.abs(A0[k]))
    a = np.max(np.abs(AB[k] - A0[k]))/peak
    b = np.max(np.abs(AF[k] - A0[k]))/peak
    dflip, dtrue = max(dflip, a), max(dtrue, b)
    print("%s: peak %.4g, |A(B, flip=True) - A(0)|/peak = %.3e, "
          "|A(B, flip=False) - A(0)|/peak = %.3e" % (k, peak, a, b))
ok = dflip < 1e-10 and dtrue > 5e-2 and not wB
print("VERDICT: %s (default flip erases B: %.2e; the field moves the curve "
      "by %.2e; warnings on the default call: %d)"
      % ("CONFIRMED" if ok else "NOT CONFIRMED", dflip, dtrue, len(wB)))
```

```
  E, F, ops = nrgspectral.dense_cluster_blocks(H0 + B*Sz, cu, cd,
start info B (default flip, B=0.05): 0.0  flip used: True
o0_up: peak 2.736, |A(B, flip=True) - A(0)|/peak = 6.493e-15, |A(B, flip=False) - A(0)|/peak = 2.872e-01
o2_up: peak 1.664, |A(B, flip=True) - A(0)|/peak = 1.054e-14, |A(B, flip=False) - A(0)|/peak = 2.917e-01
VERDICT: CONFIRMED (default flip erases B: 1.05e-14; the field moves the curve by 2.92e-01; warnings on the default call: 0)
exit 0
```

### T2. On the spin route any field, even 1e-9, dropped the joined basis, and the tail was 61% max and -19% mean relative off the exact route

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `spinroute`

**Status**: FIXED. The joined basis is a larger variational basis and
needs no symmetry of H, so `symmetric="auto"` takes it at any field,
with H left out of the flip rules of the shortcut there; the partner
average of the tail stays off at B != 0. At B = 1e-9 the tail is 6% max
and -0.4% mean off the exact route (as at B = 0), at B = 1e-3 7% and
-0.3% (7% and -0.4% before). NUMBERS CHANGE for every spin-route call at
B != 0. Pinned by
`tests/test_nrgmps.py::test_a_symmetric_handover_at_a_field_leaves_h_out_of_the_shortcut`.

```python
"""cand1 (spinroute): at any B != 0 the spin-head route hands over the
plain left basis of a doublet head with no flip average, the combination
docs/new_methods/kondo_nrg_mps/README.md section 5 measured at 60% max
relative (-23% mean) off the exact route on 3 spins with the metal under
the middle spin, where the joined basis is 5.6% (-0.4%). A field far below
every scale (1e-9) therefore moves the curve by the README's gap, silently.

Mechanism: head_tail_poles takes symmetric = (B_imp == 0) for "auto"
(nrgmps.py:1123-1124), handover_shell refuses symmetric=True at B != 0
(nrgmps.py:856-858) although the joined basis is only a larger variational
basis, and nrgspectral._flip_symmetric turns the partner average off for
any recorded B != 0 (nrgspectral.py:1383-1384). Nothing warns.

Model of the README: 3 spins, Js = 1e-2, rho JK = 0.15, metal under the
middle spin (site=1), Lambda = 4, one mesh; head of 10 Wilson sites
(Nf = 13, a doublet) at maxm 128 to stay inside 15 minutes; task=False,
so only the tail is compared, read from w_join/3 down to 1e-6 (both
signs). keep = 800 on both sides, the same stop rule. Every head is the
member 2Sz = -1 (the lower one for B > 0), solved from seed 0.

Usage: python cand1.py [B]   (default 1e-9; run also with 1e-3, a field
that is physical but still below w_join)

PREDICTION (B = 1e-9): exact(B) vs exact(0) < 1e-3 of the peak; head B=0
(joined + average) within about 2% of the peak and below 10% relative of
the exact route; head B=1e-9 2% to 10% of the peak and 30% to 60% max
relative, |mean relative| above 5%; head B=0 with symmetric=False,
flip=False within about 1e-3 of the peak of head B=1e-9 (exposed to the
start noise of two v3 solves). No warning names the field or the basis.
PREDICTION (B = 1e-3, less sure): the plain-basis error persists (max
relative above 20%) against chain_poles at B = 1e-3.
"""
import os
for k in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[k] = "1"
import sys
sys.path.insert(0, "<11de86a7>3/src")
import time
import warnings

import numpy as np

from dmrgpy import cppext, nrgmps, nrgspectral, ysr

V = 3 if cppext.available(3) else "python"
BF = float(sys.argv[1]) if len(sys.argv) > 1 else 1e-9
NS, SITE, JS, LAM, N = 3, 1, 0.01, 4.0, 10
JK = 0.3
KEEP, MAXM = 800, 128
t0 = time.time()


def head(B):
    fc = ysr.spin_chain_on_metal(NS, N, site=SITE, Js=JS, JK=JK, Lambda=LAM,
                                 B=B, itensor_version=V)
    fc.maxm, fc.nsweeps = MAXM, 20
    return fc


def run(fc, **kw):
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        r = nrgmps.head_tail_poles(fc, m=4, keep=KEEP, task=False, **kw)
    return r, [str(w.message)[:100] for w in rec]


np.random.seed(0)
r0, w0 = run(head(0.0), Sz=-1)               # B = 0: joined + average
c0 = r0.chain
print("backend %r; B=0 head %s chi %d w_join %.3e (%.0f s)"
      % (V, c0.head_sector, r0.chi, r0.w_join, time.time() - t0))
rp, _ = run(c0, solved=True, symmetric=False, flip=False)
print("B=0 same head, plain and no average: chi %d" % rp.chi)
np.random.seed(0)
rb, wb = run(head(BF), Sz=-1)                # B = BF: the route's own choice
print("B=%g head %s chi %d (%.0f s)" % (BF, rb.chain.head_sector, rb.chi,
                                        time.time() - t0))
print("warnings at B=%g: %s" % (BF, wb))

ex = {}
for B in (0.0, BF):
    ex[B] = nrgspectral.chain_poles(ns=NS, n=nrgmps.max_sites(LAM), site=SITE,
                                    Js=JS, JK=JK, Lambda=LAM, B=B, keep=KEEP,
                                    stop_tol=1e-4, stop_extra=6)
print("exact routes done (%.0f s)" % (time.time() - t0))

wj = min(r0.w_join, rb.w_join)
pos = np.logspace(np.log10(wj/3.0), -6, 80)
es = np.concatenate([-pos, pos[::-1]])
wN = [r.omega_N for r in (r0, rp, rb)] + [x.omega_n[-1] for x in ex.values()]
floor = nrgspectral.FLOOR*max(wN)


def A(r, wn):
    return nrgspectral.curve(es, r.omega, r.weight, omega_N=wn, b=0.8,
                             floor=floor)


A0, Ap, Ab = A(r0, r0.omega_N), A(rp, rp.omega_N), A(rb, rb.omega_N)
E0, Eb = A(ex[0.0], ex[0.0].omega_n[-1]), A(ex[BF], ex[BF].omega_n[-1])


def dev(X, R):
    """max |X - R| / peak, max relative and mean relative where R is above
    5% of its peak."""
    pk = np.max(R)
    m = R > 0.05*pk
    rel = (X[m] - R[m])/R[m]
    return np.max(np.abs(X - R))/pk, np.max(np.abs(rel)), np.mean(rel)


rows = {}
for name, X, R in (("exact B vs exact 0", Eb, E0),
                   ("head 0 joined vs exact 0", A0, E0),
                   ("head B vs exact B", Ab, Eb),
                   ("head 0 plain/no-avg vs exact 0", Ap, E0),
                   ("head 0 plain/no-avg vs head B", Ap, Ab)):
    rows[name] = dev(X, R)
    print("%-32s %.3e of the peak, max rel %.3e, mean rel %+.3e"
          % ((name,) + rows[name]))
j, b = rows["head 0 joined vs exact 0"], rows["head B vs exact B"]
silent = not [m for m in wb if "field" in m or "flip" in m or "basis" in m
              and "holds" not in m]
print("time %.0f s" % (time.time() - t0))
print("VERDICT: B = %g: head route %.2e of the peak, %.0f%% max and %+.1f%% "
      "mean relative off the exact route, against %.2e, %.0f%% and %+.1f%% "
      "for the joined basis at B = 0; %s"
      % (BF, b[0], 100*b[1], 100*b[2], j[0], 100*j[1], 100*j[2],
         ("CONFIRMED, silent" if silent else "CONFIRMED, but warned")
         if b[1] > 2*j[1] and abs(b[2]) > 2*abs(j[2]) else "NOT CONFIRMED"))
```

```
backend 3; B=0 head {'Nf': 13, 'Sz': -1} chi 252 w_join 3.902e-02 (40 s)
B=0 same head, plain and no average: chi 127
B=1e-09 head {'Nf': 13, 'Sz': -1} chi 127 (76 s)
warnings at B=1e-09: []
exact routes done (92 s)
exact B vs exact 0               2.455e-03 of the peak, max rel 6.773e-03, mean rel -2.368e-04
head 0 joined vs exact 0         6.469e-02 of the peak, max rel 6.469e-02, mean rel -3.713e-03
head B vs exact B                7.044e-02 of the peak, max rel 6.066e-01, mean rel -1.937e-01
head 0 plain/no-avg vs exact 0   7.017e-02 of the peak, max rel 6.074e-01, mean rel -1.938e-01
head 0 plain/no-avg vs head B    5.256e-07 of the peak, max rel 9.989e-06, mean rel +4.547e-07
time 93 s
VERDICT: B = 1e-09: head route 7.04e-02 of the peak, 61% max and -19.4% mean relative off the exact route, against 6.47e-02, 6% and -0.4% for the joined basis at B = 0; CONFIRMED, silent
exit 0
```

After the fix:

```
backend 3; B=0 head {'Nf': 13, 'Sz': -1} chi 252 w_join 3.902e-02 (41 s)
B=0 same head, plain and no average: chi 127
B=1e-09 head {'Nf': 13, 'Sz': -1} chi 252 (79 s)
warnings at B=1e-09: []
exact routes done (95 s)
exact B vs exact 0               2.455e-03 of the peak, max rel 6.773e-03, mean rel -2.368e-04
head 0 joined vs exact 0         6.469e-02 of the peak, max rel 6.469e-02, mean rel -3.713e-03
head B vs exact B                6.486e-02 of the peak, max rel 6.486e-02, mean rel -3.846e-03
head 0 plain/no-avg vs exact 0   7.017e-02 of the peak, max rel 6.074e-01, mean rel -1.938e-01
head 0 plain/no-avg vs head B    5.259e-02 of the peak, max rel 6.061e-01, mean rel -1.902e-01
time 95 s
VERDICT: B = 1e-09: head route 6.49e-02 of the peak, 6% max and -0.4% mean relative off the exact route, against 6.47e-02, 6% and -0.4% for the joined basis at B = 0; NOT CONFIRMED
```

```
backend 3; B=0 head {'Nf': 13, 'Sz': -1} chi 252 w_join 3.902e-02 (40 s)
B=0 same head, plain and no average: chi 127
B=0.001 head {'Nf': 13, 'Sz': -1} chi 254 (76 s)
warnings at B=0.001: []
exact routes done (90 s)
exact B vs exact 0               6.712e-02 of the peak, max rel 5.107e-01, mean rel -2.311e-01
head 0 joined vs exact 0         6.469e-02 of the peak, max rel 6.469e-02, mean rel -3.713e-03
head B vs exact B                6.616e-02 of the peak, max rel 6.616e-02, mean rel -2.753e-03
head 0 plain/no-avg vs exact 0   7.017e-02 of the peak, max rel 6.074e-01, mean rel -1.938e-01
head 0 plain/no-avg vs head B    7.228e-02 of the peak, max rel 1.131e+00, mean rel +1.484e-01
time 90 s
VERDICT: B = 0.001: head route 6.62e-02 of the peak, 7% max and -0.3% mean relative off the exact route, against 6.47e-02, 6% and -0.4% for the joined basis at B = 0; NOT CONFIRMED
```

### T3. The spin route certified nothing: TASK ran nkry blocks with no stop, and nkry 8 against 90 moved the curve by 0.17 of the peak, silently

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `spinroute`

**Status**: FIXED in part. `head_tail_poles` now carries the certificate
of the cluster's Krylov stop (`task["krylov"]`), run as an observer so
the poles stay those of nkry blocks, and warns naming nkry when the curve
has not stopped changing, and naming maxm when the TASK missing weight is
above `TASK_MISSING_TOL`. The residual gate of the cluster route is kept
in the certificate but not in the warning: on this head it reads 1.97 at
nkry 90 and at 180, while the window weights move by 0.4% between them,
so `TASK_RESIDUAL`, tuned on cluster heads, does not fit a spin head; its
retuning is open. Pinned by `tests/test_audit_2026_12_13_spinroute.py`.

```python
"""cand2 (spinroute): head_tail_poles of nrgmps (the spin-head route behind
ysr.get_stm_spectrum(submode="NRG")) returns its certificates and warns on
none: the TASK part runs exactly nkry blocks with no stop and no residual
or missing-weight check (head_task_poles, nrgmps.py:1574-1587, drops the
residuals), the tail missing weight and the window weights `overlap` are
returned only (nrgmps.py:1160-1194), and get_stm_spectrum drops all of it
unless return_poles. The cluster route checks the same quantities
(nrgclustermps.py:2841-2871: TASK_MISSING_TOL, the Krylov stop naming
nkry). kondo.md records TASK 11% off the exact route at nkry = 30 and the
window weights 8 to 29% apart there.

One spin at rho J = 0.2, Lambda = 4, head of 10 Wilson sites at maxm 64,
one mesh; one solved head, then nkry = 8 and nkry = 90 with keep = 400.

PREDICTION: the curve at nkry = 8 is more than 5% of the peak off the one
at nkry = 90 from w_join/Lambda to D; the window weights of tail and TASK
on one side of w_join differ by more than 20% at nkry = 8; the only
warnings are the hand-over size (chi < 100) or none: nothing names nkry,
the Krylov space or the missing weight.
"""
import os
for k in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[k] = "1"
import sys
sys.path.insert(0, "<11de86a7>3/src")
import time
import warnings

import numpy as np

from dmrgpy import cppext, nrgmps, nrgspectral, ysr

V = 3 if cppext.available(3) else "python"
LAM = 4.0
t0 = time.time()
fc = ysr.spin_chain_on_metal(1, 10, JK=0.4*ysr.lambda_factor(LAM),
                             Lambda=LAM, itensor_version=V)
fc.maxm, fc.nsweeps = 64, 20
np.random.seed(0)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    c, e0 = nrgmps.head_state(fc)
print("backend %r, head %s (%.0f s)" % (V, c.head_sector, time.time() - t0))

res = {}
for nk in (8, 90):
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        r = nrgmps.head_tail_poles(c, solved=True, m=4, keep=400, nkry=nk)
    msgs = [str(w.message)[:110] for w in rec
            if "Experimental" not in type(w.message).__name__]
    res[nk] = (r, msgs)
    ov = r.overlap
    print("nkry %d: warnings %s" % (nk, msgs))
    print("   window weights tail/task positive %.4f/%.4f negative %.4f/%.4f"
          % (ov[("tail", "positive")], ov[("task", "positive")],
             ov[("tail", "negative")], ov[("task", "negative")]))
    print("   TASK missing %.3e, tail missing %.3e of the sum rule %.4f"
          % (r.task["missing_weight"]/r.sum_rule, r.missing_weight/r.sum_rule,
             r.sum_rule))

r8, r90 = res[8][0], res[90][0]
pos = np.logspace(np.log10(r90.w_join/LAM), 0, 80)
es = np.concatenate([-pos[::-1], pos])
floor = nrgspectral.FLOOR*max(r8.omega_N, r90.omega_N)
A8 = nrgspectral.curve(es, r8.omega, r8.weight, omega_N=r8.omega_N, b=0.8,
                       floor=floor)
A90 = nrgspectral.curve(es, r90.omega, r90.weight, omega_N=r90.omega_N,
                        b=0.8, floor=floor)
d = float(np.max(np.abs(A8 - A90))/np.max(A90))
ov = r8.overlap
gap = max(abs(ov[("tail", s)] - ov[("task", s)])
          / max(ov[("tail", s)], ov[("task", s)], 1e-300)
          for s in ("positive", "negative"))
named = [m for m in res[8][1] if "nkry" in m or "Krylov" in m
         or "missing" in m or "window" in m]
print("time %.0f s" % (time.time() - t0))
print("VERDICT: nkry 8 vs 90: %.2e of the peak above w_join/Lambda; window "
      "weights %.0f%% apart at nkry 8; warnings naming nkry/missing/window: "
      "%d; %s" % (d, 100*gap, len(named),
                  "CONFIRMED (uncertified and silent)"
                  if d > 0.05 and not named else "NOT CONFIRMED"))
```

```
backend 3, head {'Nf': 11, 'Sz': 1} (20 s)
nkry 8: warnings []
   window weights tail/task positive 0.0677/0.0952 negative 0.0677/0.0952
   TASK missing 5.427e-16, tail missing 5.705e-01 of the sum rule 0.6138
nkry 90: warnings []
   window weights tail/task positive 0.0677/0.0688 negative 0.0677/0.0688
   TASK missing 1.085e-15, tail missing 5.705e-01 of the sum rule 0.6138
time 40 s
VERDICT: nkry 8 vs 90: 1.73e-01 of the peak above w_join/Lambda; window weights 29% apart at nkry 8; warnings naming nkry/missing/window: 0; CONFIRMED (uncertified and silent)
exit 0
```

### T4. A triplet head was closed under the flip but not under S^+: 57% off the exact route, with the triplet split by 1.8e-2 omega_N

`bug` &middot; severity **HIGH** &middot; CONFIRMED &middot; lens `spinroute`

**Status**: FIXED in part (`su2="auto"`): the other members of the
multiplet join the hand-over basis through the union of the cluster
route, and a doublet keeps the joined basis exactly. On this head at
maxm 64 the tail moves from 57% to 45% off and the split from 1.8e-2 to
8.8e-3 omega_N; the rest is the truncation of the head, since at maxm 128
the same route is 16% off with a split of 1.7e-5 omega_N. NUMBERS CHANGE
for heads of S >= 1. Pinned by
`tests/test_audit_2026_12_13_spinroute.py::test_a_triplet_head_joins_its_members`.

After the fix, at maxm 64 and at maxm 128:

```
backend 3 head {'Nf': 14, 'Sz': 0} <S^2> 1.957385 chi 270 w_join 1.953e-02 (40 s)
head: ground label (102, 0), lowest of 2Sz -2/0/2 ['3.479e-32', '0.000e+00', '3.479e-32'], split 8.821e-03 omega_N
exact: ground label (99, -2), lowest of 2Sz -2/0/2 ['0.000e+00', '3.696e-43', '0.000e+00'], split 9.370e-14 omega_N
time 51 s
VERDICT: triplet head, chi 270: 4.55e-01 of the peak and 45% relative off the exact route, last-shell triplet split 8.82e-03 omega_N; CONFIRMED
```

```
backend 3 head {'Nf': 14, 'Sz': 0} <S^2> 2.000000 chi 358 w_join 1.953e-02 (47 s)
head: ground label (102, -2), lowest of 2Sz -2/0/2 ['0.000e+00', '6.900e-35', '0.000e+00'], split 1.749e-05 omega_N
exact: ground label (99, 0), lowest of 2Sz -2/0/2 ['6.316e-43', '0.000e+00', '6.316e-43'], split 1.601e-13 omega_N
time 57 s
VERDICT: triplet head, chi 358: 1.63e-01 of the peak and 16% relative off the exact route, last-shell triplet split 1.75e-05 omega_N; NOT CONFIRMED
```

```python
"""cand4 (spinroute): a triplet head on the spin route is closed under the
flip R only, never under S^+, so the hand-over can split the multiplet
like an anisotropy. The cluster route joins the members (S^+)^k|GS>
(nrgclustermps._su2_exports, su2="auto", 2026-12-11) because of exactly
this; nrgmps._joined_basis has no such step (nrgmps.py:612-775), and
nrgmps.real_export's docstring itself quotes a triplet split 1.29, 1.29,
1.32 on the plain basis (nrgmps.py:416-417). The README's 3-spin heads of
12 sites are doublets; its triplet (7 spins under spin 3) was measured
only at 168 to 422 states.

Model: 3 spins, Js = 1e-2, rho JK = 0.15, metal under the middle spin,
Lambda = 4, head of 11 Wilson sites (Nf = 14: a triplet, 2Sz = 0), maxm
64 (a truncated head), keep 800 in the tail and in the exact route,
task=False, read from w_join/3 down to 1e-6. Also the lowest level of
the last shell in (Q0, 2Sz) for 2Sz = -2, 0, 2, Q0 the charge of the
ground state, in units of omega_N.

PREDICTION (less sure): the head route is further from the exact route
than the doublet head of cand1 at B = 0 (more than 3% of the peak, more
than 10% relative), and its last shell splits 2Sz = 0 from +-2 by more
than DEG_TOL = 1e-4 omega_N, where the exact route has them degenerate to
1e-10 omega_N. If the split is below 1e-4 omega_N and the error below 2%,
NOT CONFIRMED (the joined basis is enough at this size).
"""
import os
for k in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[k] = "1"
import sys
sys.path.insert(0, "<11de86a7>3/src")
import time
import warnings

import numpy as np

from dmrgpy import cppext, nrgmps, nrgspectral, ysr

V = 3 if cppext.available(3) else "python"
NS, SITE, JS, LAM, N, JK, KEEP = 3, 1, 0.01, 4.0, 11, 0.3, 800
t0 = time.time()
fc = ysr.spin_chain_on_metal(NS, N, site=SITE, Js=JS, JK=JK, Lambda=LAM,
                             itensor_version=V)
fc.maxm, fc.nsweeps = 64, 20
np.random.seed(0)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    r = nrgmps.head_tail_poles(fc, m=4, keep=KEEP, task=False)
c = r.chain
St = [0, 0, 0]
for i in range(c.ns):
    St = [St[0] + c.Sx[i], St[1] + c.Sy[i], St[2] + c.Sz[i]]
S2 = float(np.real(c.vev(St[0]*St[0] + St[1]*St[1] + St[2]*St[2])))
print("backend %r head %s <S^2> %.6f chi %d w_join %.3e (%.0f s)"
      % (V, c.head_sector, S2, r.chi, r.w_join, time.time() - t0))
ex = nrgspectral.chain_poles(ns=NS, n=nrgmps.max_sites(LAM), site=SITE, Js=JS,
                             JK=JK, Lambda=LAM, keep=KEEP, stop_tol=1e-4,
                             stop_extra=6)


def split(res, wN):
    lab = res.labels
    e = np.asarray(res.spectrum)
    g = lab[int(np.argmin(e))]
    low = {}
    for s2 in (-2, 0, 2):
        ix = [i for i, l in enumerate(lab) if l == (g[0], s2)]
        low[s2] = float(np.min(e[ix])) if ix else np.nan
    return g, (max(low.values()) - min(low.values()))/wN, low


for name, res, wN in (("head", r.tail, r.omega_N),
                      ("exact", ex, ex.omega_n[-1])):
    g, sp, low = split(res, wN)
    print("%s: ground label %s, lowest of 2Sz -2/0/2 %s, split %.3e omega_N"
          % (name, g, ["%.3e" % v for v in low.values()], sp))
pos = np.logspace(np.log10(r.w_join/3.0), -6, 80)
es = np.concatenate([-pos, pos[::-1]])
floor = nrgspectral.FLOOR*max(r.omega_N, ex.omega_n[-1])
A = nrgspectral.curve(es, r.omega, r.weight, omega_N=r.omega_N, b=0.8,
                      floor=floor)
E = nrgspectral.curve(es, ex.omega, ex.weight, omega_N=ex.omega_n[-1], b=0.8,
                      floor=floor)
pk = np.max(E)
m = E > 0.05*pk
d, rel = np.max(np.abs(A - E))/pk, np.max(np.abs(A[m] - E[m])/E[m])
sp = split(r.tail, r.omega_N)[1]
print("time %.0f s" % (time.time() - t0))
print("VERDICT: triplet head, chi %d: %.2e of the peak and %.0f%% relative "
      "off the exact route, last-shell triplet split %.2e omega_N; %s"
      % (r.chi, d, 100*rel, sp, "CONFIRMED" if (sp > 1e-4 and d > 0.02)
         else "NOT CONFIRMED"))
```

```
backend 3 head {'Nf': 14, 'Sz': 0} <S^2> 1.957385 chi 128 w_join 1.953e-02 (39 s)
head: ground label (102, 0), lowest of 2Sz -2/0/2 ['7.048e-32', '0.000e+00', '7.048e-32'], split 1.787e-02 omega_N
exact: ground label (99, 0), lowest of 2Sz -2/0/2 ['5.192e-43', '0.000e+00', '5.192e-43'], split 1.316e-13 omega_N
time 51 s
VERDICT: triplet head, chi 128: 5.69e-01 of the peak and 57% relative off the exact route, last-shell triplet split 1.79e-02 omega_N; CONFIRMED
exit 0
```

### T5. Keywords the spin route did not read were accepted: head="exact" with join, symmetric, m, k0 or nkry, and Nf, Sz with solved=True

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `spinroute`

**Status**: FIXED: both raise a ValueError naming the keywords; the late
refusal of `symmetric=True` at B != 0 is gone with T2. Pinned by
`tests/test_nrgmps.py::test_keywords_that_are_not_read_are_refused`.

```
(a) ValueError after 12.1 s: handover_shell: symmetric=True needs B = 0, where H commutes with the 
(b) returned a curve of 5 points, no exception
(c) asked Nf=4, Sz=-1; the result's head {'Nf': 7, 'Sz': 1}; warnings naming them []
VERDICT: (a) ValueError after 12.1 s: handover_shell: symmetric=True needs B = 0, where H commutes with the  | (b) returned a curve of 5 points, no exception | (c) asked Nf=4, Sz=-1; the result's head {'Nf': 7, 'Sz': 1}; warnings naming them []
exit 0
```

### T6. The NRG tail binned the poles once per tip and the sum over tips a second time: 1.30x on the tail at keep 3000

`cost` &middot; CONFIRMED &middot; lens `tailcost`

**Status**: FIXED: `_lean_poles` runs shell by shell with one bin index
per block pair shared by the tips (`_Collector.index`, `add_indexed`),
the sum over tips is the sum of the tip bins, and `_Lean.trim` shares the
index of its discarded pairs. On the module at keep 1500 the Lehmann pass
went from 6.42 to 2.42 s and the trim with its binning from about 3.9 to
2.3 s. Same bins to rounding. Pinned by
`tests/test_audit_2026_12_13_tailcost.py`, which keeps the old code
verbatim as the reference.

Before, and the module after the fix at keep 1500 (the "current" rows are
the verbatim old code of the script, the "module call" row is the
module):

```
keep 1500: k0 3, 33 shells, omega 0.161..2.75e-06 (T 0.000388), states per shell up to 6032, largest block 536, labels on the last 60, lean store 649 MB
  DD bins: replica vs module 1.70e-16, prototype vs module 0.00e+00 (87835412 DD pairs over all tips, 21955424 with a live x per tip)
  Lehmann replica vs module _lean_poles 0.00e+00 (bit-equal expected); prototype vs replica 0.00e+00 per tip, 6.81e-16 for allc
  part B, last shell: W 0.356 s -> 0.057 s (diff 0.0e+00), U R U^T 0.094 s -> 0.022 s (diff 8.1e-16)
  forward 15.80 s net (eigh 6.53, carry 6.42, site_f 0.22, block H 0.30, module trim 2.26 incl. its DD binning ~3.89)
  backward: density 0.40 s, Lehmann current 6.14 s (module call with density 2.42 s), prototype 1.66 s; 64496042 KD+DK pairs over the tips
  DD binning in the forward: current 3.89 s, prototype 1.53 s
  tail: current 22.34 s, prototype 15.50 s, speedup 1.441
VERDICT: NOT CONFIRMED: the prototype or the replica differs above 1e-12 (see the diffs above)
```

```
keep 700: k0 3, 33 shells, omega 0.161..2.75e-06 (T 0.000388), states per shell up to 2840, largest block 270, labels on the last 52, lean store 154 MB
  DD bins: replica vs module 0.00e+00, prototype vs module 1.05e-16 (20713608 DD pairs over all tips, 5178404 with a live x per tip)
  Lehmann replica vs module _lean_poles 0.00e+00 (bit-equal expected); prototype vs replica 0.00e+00 per tip, 2.88e-16 for allc
  part B, last shell: W 0.042 s -> 0.015 s (diff 0.0e+00), U R U^T 0.012 s -> 0.005 s (diff 1.1e-15)
  forward 3.79 s net (eigh 1.32, carry 0.94, site_f 0.06, block H 0.13, module trim 1.29 incl. its DD binning ~1.07)
  backward: density 0.09 s, Lehmann current 1.63 s (module call with density 1.72 s), prototype 0.42 s; 15301174 KD+DK pairs over the tips
  DD binning in the forward: current 1.07 s, prototype 0.46 s
  tail: current 5.50 s, prototype 3.69 s, speedup 1.491
keep 1500: k0 3, 33 shells, omega 0.161..2.75e-06 (T 0.000388), states per shell up to 6032, largest block 536, labels on the last 60, lean store 649 MB
  DD bins: replica vs module 0.00e+00, prototype vs module 2.00e-16 (87835412 DD pairs over all tips, 21955424 with a live x per tip)
  Lehmann replica vs module _lean_poles 0.00e+00 (bit-equal expected); prototype vs replica 1.11e-21 per tip, 6.81e-16 for allc
  part B, last shell: W 0.326 s -> 0.056 s (diff 0.0e+00), U R U^T 0.094 s -> 0.021 s (diff 4.2e-16)
  forward 18.06 s net (eigh 6.37, carry 6.36, site_f 0.22, block H 0.30, module trim 4.74 incl. its DD binning ~3.92)
  backward: density 0.40 s, Lehmann current 5.94 s (module call with density 6.42 s), prototype 1.61 s; 64496042 KD+DK pairs over the tips
  DD binning in the forward: current 3.92 s, prototype 1.55 s
  tail: current 24.40 s, prototype 17.69 s, speedup 1.379
  extrapolated to keep 3000: fwd_net      74.8 s (exponent 2.05)
  extrapolated to keep 3000: eigh         26.7 s (exponent 2.07)
  extrapolated to keep 3000: carry        36.0 s (exponent 2.50)
  extrapolated to keep 3000: dens          1.6 s (exponent 1.96)
  extrapolated to keep 3000: leh_cur      19.3 s (exponent 1.70)
  extrapolated to keep 3000: leh_pro       5.5 s (exponent 1.77)
  extrapolated to keep 3000: dd_cur       12.8 s (exponent 1.71)
  extrapolated to keep 3000: dd_pro        4.7 s (exponent 1.59)
keep 3000 (extrapolated): tail 95.6 s -> 73.7 s, speedup 1.299 (binning part 32.1 s -> 10.1 s)
VERDICT: HOLE: shared bin index and allc from the tip sums give 1.30x on the tail at keep 3000, same bins to 1e-12
exit 0
```

### T7. The thermal curve built one kernel per tip: 4.4x on a curve of four tips

`cost` &middot; CONFIRMED &middot; lens `tailcost`

**Status**: FIXED: `nrgspectral.curves` broadens several tips with one
kernel on the union of their poles, grouped by their omega0, and
`nrgclustermps._curves` takes it; the kernel builds its columns by class
(h = 1, h = 0, the rest), with the old entries bit for bit. Same curves
to 1e-14 of the peak. Pinned by `tests/test_audit_2026_12_13_tailcost.py`.

```
tail at keep 700: 5.6 s, 33 shells, omega_N 2.75e-06
tail poles: 4 tips, poles per tip [3647, 3647, 3647, 3647], union 3647, thermal grid 12697 points
  curve of all tips: current 7.90 s, column classes 6.47 s (1.22x, diff 8.1e-16 of the peak), one kernel for the union 1.67 s (4.72x, diff 1.1e-14)
tail + 300 TASK-like poles: 4 tips, poles per tip [3947, 3947, 3947, 3947], union 4847, thermal grid 12697 points
  curve of all tips: current 8.47 s, column classes 6.75 s (1.26x, diff 6.2e-16 of the peak), one kernel for the union 1.92 s (4.41x, diff 9.6e-15)
per curve call (one tip): 1.97 s tail only, 2.12 s with lines
VERDICT: HOLE: curve at T > 0 is 1.22x (classes) and 4.41x (one kernel for all tips) faster, same curves to 1e-12
exit 0
```

Not confirmed by their own run: the share of the sum rule of
`impurity_didv` summed over tips (no window where one tip falls below
0.99 while the sum stays above it); a spike of the zero bin at T = 0
without omega_N (the zero-bin weight is 4e-23). Leads: `_carry` forms a
block nothing reads at T = 0 (1.57x on `_carry` there, nothing at
T > 0, where production runs); at T = 0 the per-spin channels of a doublet
split by B below DEG_TOL omega_N are mixed equally, while any T far below
B polarizes them (0.26 on one channel, the spin sum unaffected, so dI/dV
is not); the eigh of the (Q, -2Sz) blocks could come from the flip at
B = 0; and two TASK runs on one state agree to 1e-10 of a sum rule of
0.6, not to the bit, when the hand-over before them contracts its blocks
in another order (mechanism not found).

```
keep 700: k0 3, 32 shells, last omega 2.75e-06 (T 0.000388)
  eigh 1.38 s, site_f 0.07 s; carry: current 0.96 s, restricted T=0 0.76 s, restricted T>0 0.97 s, restricted+stacked T>0 0.99 s
  share of the output products formed: T=0 0.467, T>0 0.952 (XCUT), T>0 exact zeros of x only 1.000
  max diff on the formed region: res0 1.7e-15, resT 1.1e-15, stkT 1.2e-15; largest dropped DD weight / largest DD weight of its shell: 1.27e-26
keep 1500: k0 3, 32 shells, last omega 2.75e-06 (T 0.000388)
  eigh 6.65 s, site_f 0.25 s; carry: current 6.51 s, restricted T=0 4.62 s, restricted T>0 6.63 s, restricted+stacked T>0 6.80 s
  share of the output products formed: T=0 0.466, T>0 0.959 (XCUT), T>0 exact zeros of x only 1.000
  max diff on the formed region: res0 1.7e-15, resT 1.3e-15, stkT 1.4e-15; largest dropped DD weight / largest DD weight of its shell: 6.33e-27
  extrapolated to keep 3000: eigh      27.9 s (exponent 2.07)
  extrapolated to keep 3000: cur       37.3 s (exponent 2.52)
  extrapolated to keep 3000: res0      23.8 s (exponent 2.36)
  extrapolated to keep 3000: resT      37.9 s (exponent 2.52)
  extrapolated to keep 3000: stkT      39.2 s (exponent 2.53)
carry speedup at keep 3000 (extrapolated): T=0 1.57, T>0 0.98, T>0 stacked 0.95
VERDICT: HOLE: the carry forms blocks nobody reads: 0.98x at T > 0 and 1.57x at T = 0 on _carry at keep 3000
exit 0
```

## The fourth hunt, over the sector solve, the superconducting substrate and the infinite chains

Three more read-only Opus lenses: `sector` (the conserved-sector solve
and its starts, motivated by the step 0 measurement of the design note of
spin control), `ysrsc` (the spin chain on a superconductor, `ysr`,
`ysrtk`, `nrgthermo`) and `infinite` (iDMRG and VUMPS). Their repros ran
on `40031751`.

### F1. With a scan below maxm, charge_scan had one solve per sector at maxm and reported its spread as 0, so a head with sector= was a single draw that its certificate called measured

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `sector`

**Status**: FIXED, the certificate (the number of solves is the author's
pick): `_start_spread` is None when no two solves of a sector share a
bond dimension, the error of the order is unknown then and not
START_TOL, and charge_scan warns, naming starts, when the head rests on
one solve at maxm (starts=3 gives two there). Every default call of
charge_scan, cluster_poles and cluster_didv now warns, as it should on
this head, where four starts at maxm 128 landed in orthogonal states up
to 1e-2 apart. Pinned by `tests/test_audit_2026_12_13_scanspread.py`.

```python
"""cand2: with scan_maxm < fc.maxm, charge_scan(starts=2) solves every
sector ONCE at fc.maxm (the scan is the other "start"), and _start_spread
then reports 0 for every sector, since a solve at a larger maxm below one
at a smaller maxm is never counted. With sector= the recheck is skipped,
so the head returned at fc.maxm is one random start and its spread is 0,
and the check on the neighbours uses err = START_TOL. Retries (again())
fire only when the solve at fc.maxm is ABOVE the scan, which a large
truncation gain hides (Step 0: o10 at maxm 128, one start in four lowest).

The script runs a tiny head (2 Hubbard orbitals on 4 Wilson sites, 6
sites, maxm 16, scan_maxm 8) through charge_scan with sector= and without,
and prints how many solves each sector had at each maxm, the spread and
the recheck list. This checks the logic only; the size on the real head
is Step 0's table (P(lowest) about 1/4 per sector at maxm 128 for o10 and
o13, energies up to 1e-2 apart).

PREDICTION (sector=): every sector has exactly 1 solve at maxm 8 and 1 at
maxm 16; spread is 0.0 for every sector; recheck []. Free scan: the
sectors outside the two lowest have 1 solve at maxm 16; spread 0.0 for
those. Cost: under a minute.
"""
import os
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import sys
import warnings
import numpy as np
sys.path.insert(0, "<11de86a7>5/src")
from dmrgpy import cppext, nrgclustermps, nrgspectral, wilsonchain

warnings.simplefilter("ignore")
version = 3 if cppext.available(3) else "python"
U, e, t12 = 0.5, -0.25, 0.3


def hcl(fc, pos):
    out = 0
    for i in range(2):
        p = pos[i]
        out = out + e*(fc.Nup[p] + fc.Ndn[p]) + U*fc.Nup[p]*fc.Ndn[p]
    return out + t12*nrgclustermps._hop(fc, pos[0], pos[1])


nh = 4
eps, t = wilsonchain.wilson_chain(20, Lambda=2.0, band=(-0.5, 0.5), z=0.0,
                                  mesh="zp")
tD = nrgspectral.bath_hopping(0.05, D=0.5, Lambda=2.0, mesh="zp")
np.random.seed(0)
fc = nrgclustermps.cluster_head_chain(hcl, [1.0, 0.3], tD, eps[:nh],
                                      t[:nh - 1], itensor_version=version,
                                      maxm=16, nsweeps=12)
n0 = 2 + nh
bad = False
for label, kw in (("sector=", dict(sector=(n0, n0 % 2))),
                  ("free scan", dict(ne=2))):
    c, e0, en = nrgclustermps.charge_scan(fc, scan_maxm=8, **kw)
    hs = c.head_scan
    print("%s (version %s): head %s E0 %.10f recheck %s"
          % (label, version, c.head_sector, e0, hs["recheck"]))
    for key, sv in sorted(hs["solves"].items()):
        n8 = sum(1 for x in sv if x["maxm"] == 8)
        n16 = sum(1 for x in sv if x["maxm"] == 16)
        print("  sector %s: solves at maxm 8: %d, at maxm 16: %d, spread %r"
              % (key, n8, n16, hs["spread"][key]))
        if label == "sector=" and (n16 != 1 or hs["spread"][key] != 0.0):
            bad = True
print("VERDICT: %s (with sector= each sector has one solve at fc.maxm and "
      "a spread of 0 by construction)" % ("REFUTED" if bad else "CONFIRMED"))
```

```
sector= (version 3): head {'Nf': 6, 'Sz': 0} E0 -1.8910972040 recheck []
  sector (5, 1): solves at maxm 8: 1, at maxm 16: 1, spread 0.0
  sector (6, 0): solves at maxm 8: 1, at maxm 16: 1, spread 0.0
  sector (7, 1): solves at maxm 8: 1, at maxm 16: 1, spread 0.0
free scan (version 3): head {'Nf': 6, 'Sz': 0} E0 -1.8910972040 recheck []
  sector (5, 1): solves at maxm 8: 1, at maxm 16: 1, spread 0.0
  sector (6, 0): solves at maxm 8: 1, at maxm 16: 1, spread 0.0
  sector (7, 1): solves at maxm 8: 1, at maxm 16: 1, spread 0.0
VERDICT: CONFIRMED (with sector= each sector has one solve at fc.maxm and a spread of 0 by construction)
exit 0
```

A measurement of the same lens, not a finding: on a smaller head (4
orbitals on 14 Wilson sites, maxm 32), a solve that first sweeps 10 times
with a random field that keeps S^z, then 20 times without it, reaches
the lowest state in 23 of 30 against 23 of 30 for the plain solve (three
positions of the v3 counter, ten starts each), so that field does not
help. Whether that carries to the 34-site head is open. The v3
start does not follow numpy's seed (a static counter of the process), so
two processes that build their chains in one order solve the same
starts; "python" follows the seed.

```
version 3 numpy seed 0: [-6.4870068796968745, -6.491279917908431, -6.493180677206325]
version 3 numpy seed 1: [-6.4870068796968745, -6.491279917908431, -6.493180677206325]
version python numpy seed 0: [-6.4734487661139894, -6.47662686794979, -6.475706830511735]
version python numpy seed 1: [-6.472610522944386, -6.461644184314266, -6.4875042315057225]
v3: seed 0 == seed 1 to 1e-9: True; three chains differ: True
python: seed 0 == seed 1: False
VERDICT: CONFIRMED (v3 sector start ignores numpy's seed and repeats across processes; python follows it)
exit 0
```

### F2. broaden_poles gave exactly 0 at the grid point w = 0 at gap 0, a hole at zero bias on the substrate route

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `ysrsc`

**Status**: FIXED: w = 0 takes the mean of the limits from both sides,
as `nrgspectral.broaden` already did. Pinned by
`tests/test_audit_2026_12_13_ysr.py`.

```
bdg_chain_dos at Delta=0, n=30, Lambda=4:
  w = -1.0e-05   A = 0.500000
  w = -1.0e-150   A = 0.066971
  w = +0.0e+00   A = 0.000000
  w = +1.0e-150   A = 0.066971
  w = +1.0e-05   A = 0.500000
z=0 mesh: broaden_poles A(0) = 0.000000, nrgspectral.broaden A(0) = 0.057971, A(+-1e-150) = 0.057971 0.057971
VERDICT: CONFIRMED
exit 0
```

### F3. subgap_energies read a surrogate chain of two spins as one spin, and two free doublets came back as a singlet

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `ysrsc`

**Status**: FIXED: refused, naming `surrogate.sector_energies`. Pinned by
`tests/test_audit_2026_12_13_ysr.py`.

```
W = 0.561768, zero-bandwidth E_ysr(N=1) = 3JW/4 - Delta = -0.3736022995
N=1: E_ysr = -0.3736022995  ground_state = doublet
N=2: E_ysr = +0.3736022995  ground_state = singlet  (E_even -1.0000000000, E_odd -0.6263977005)
VERDICT: CONFIRMED
exit 0
```

### F4. tip_convolution shifted the bias by half a grid step: 8.75 at V = +0.30 and 0 at V = -0.30 for a flat sample

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `ysrsc`

**Status**: FIXED: the grid point w = 0 has half weight (the midpoint
rule), and the curve of a flat sample is symmetric in V. Pinned by
`tests/test_audit_2026_12_13_ysr.py`.

```
V=+0.29  tip_convolution=0.0000  exact rho_tip(V)=0.0000  rho_tip(V+dw/2)=0.0000
V=+0.30  tip_convolution=8.7465  exact rho_tip(V)=0.0000  rho_tip(V+dw/2)=8.7465
V=+0.31  tip_convolution=3.6578  exact rho_tip(V)=4.7324  rho_tip(V+dw/2)=3.6578
V=+0.32  tip_convolution=2.7650  exact rho_tip(V)=3.1094  rho_tip(V+dw/2)=2.7650
V=-0.30  tip_convolution=0.0000  exact rho_tip(V)=0.0000  rho_tip(V+dw/2)=0.0000
V=-0.31  tip_convolution=8.7465  exact rho_tip(V)=4.7324  rho_tip(V+dw/2)=8.7465
V=-0.32  tip_convolution=3.6578  exact rho_tip(V)=3.1094  rho_tip(V+dw/2)=3.6578
VERDICT: CONFIRMED
exit 0
```

### F5. The crossing T_K of nrgthermo moves with Lambda (1.034, 1.073, 1.116 at Lambda 2, 3, 4) because its even-odd average interpolates linearly in T on a geometric grid; in ln T the spread is 1%

`physics` &middot; CONFIRMED &middot; lens `ysrsc`

**Status**: OPEN, the author's pick: interpolate in ln T, or keep the
form of the reference and correct the documented "finite-Lambda" ratios.
The default Wilson T_K is not affected.

```
Lambda=2 n=70 bb=1.5 keep=800  T_K(wilson)=1.139210e-05  T_cross(module)=1.177611e-05  T_cross(lnT)=1.143436e-05  ratio_module=1.0337  ratio_lnT=1.0037  module/lnT=1.0299  first-order prediction=1.0302  (4 s)
Lambda=3 n=50 bb=1 keep=800  T_K(wilson)=1.238183e-05  T_cross(module)=1.329029e-05  T_cross(lnT)=1.234884e-05  ratio_module=1.0734  ratio_lnT=0.9973  module/lnT=1.0762  first-order prediction=1.0764  (3 s)
Lambda=4 n=40 bb=0.75 keep=400  T_K(wilson)=1.339179e-05  T_cross(module)=1.494252e-05  T_cross(lnT)=1.328926e-05  ratio_module=1.1158  ratio_lnT=0.9923  module/lnT=1.1244  first-order prediction=1.1225  (1 s)
spread over Lambda: module 0.0821, lnT 0.0114
VERDICT: CONFIRMED (the Lambda dependence of the crossing T_K is mostly the linear-in-T interpolation)
exit 0
```

### F6. rate_parameters(Lambda=) multiplies by A_Lambda on every mesh, also on "zp", where the chain weight is already the continuum residue (1.155 of it)

`interface` &middot; CONFIRMED &middot; lens `ysrsc`

**Status**: OPEN, the author's pick (a `mesh=` or `dos_factor=` keyword).

```
continuum residue 1.005113e-03
mean mesh, rate_parameters(Lambda=4): 1.004596e-03  ratio 0.9995
zp mesh,   rate_parameters(Lambda=4): 1.160103e-03  ratio 1.1542
zp/mean 1.1548  A_Lambda 1.1552
VERDICT: CONFIRMED
exit 0
```

### F7. The grouped VUMPS correlator held two rank-4 transfer tensors: 860 MB at D = 72, 8.6 GB at D = 128

`cost` &middot; CONFIRMED &middot; lens `infinite`

**Status**: FIXED on "python" (a matrix-free walk of two tensordots per
cell step, the same numbers to 1e-14), and the spectral radius of
`overlap` by Arnoldi above the dense size; the v3 twin in C++ is open, a
memory limit and not a wrong number. Pinned by
`tests/test_audit_2026_12_13_infinite.py`.

```
D= 24  grouped peak     10.7 MB   0.032 s | sequential peak   0.08 MB   0.003 s | rel diff 4.4e-15 | 16*D^4 = 5.3 MB
D= 48  grouped peak    170.3 MB   0.160 s | sequential peak   0.30 MB   0.002 s | rel diff 1.3e-15 | 16*D^4 = 84.9 MB
D= 72  grouped peak    860.7 MB   0.836 s | sequential peak   0.67 MB   0.003 s | rel diff 1.6e-14 | 16*D^4 = 430.0 MB
peak ratio D=72/D=48 = 5.05 (D^4: 5.06, D^2: 2.25)
extrapolated grouped peak at D=128: 8.6 GB
VERDICT: CONFIRMED quartic memory in grouped VUMPS correlator, routes agree
exit 0
```

### F8. After a change of maxm, vev and correlator of an infinite chain served the state of the older solve, on both backends

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `infinite`

**Status**: FIXED: the settings of the solve are kept with its state
(`_solve_settings`), and every reader solves again when they changed
(`_stored_state_holds`, `_ensure_ground_state`). Pinned by
`tests/test_audit_2026_12_13_infinite.py`.

```
  Sx Sx at r=12: stale 0.116833  fresh maxm=16 0.088036  maxm=2 0.116833
backend python: exact e0 -1.2732395447
  maxm=2 solve, then maxm=16 set : correlator 0.0955026437  e0 -1.2725424859
  fresh maxm=16                  : correlator 0.1012188677  e0 -1.2732389399
  maxm=2 value                   : correlator 0.0955026437
  Sx Sx at r=12: stale 0.116833  fresh maxm=16 0.087891  maxm=2 0.116833
backend 3: exact e0 -1.2732395447
  maxm=2 solve, then maxm=16 set : correlator 0.0955026437  e0 -1.2725424859
  fresh maxm=16                  : correlator 0.1012452826  e0 -1.2732388660
  maxm=2 value                   : correlator 0.0955026437
VERDICT: CONFIRMED stale state served after maxm change on ['python', 3]
exit 0
```

Not confirmed: a cell of two local dimensions and the per-site values of
non-uniform fermion cells agree with their references on every route.

One more lead from the full suite on `40031751`: the test that the head
of a fixed sector is the head of the free scan failed on v3 on a
cluster, and passes here. Over 8 positions of the static seed counter of
v3, the fixed head on the dimer agreed with the free one to 1.2e-4 of the
peak in 7, and in 1 it ended 9.2e-8 higher in energy with a curve
8.5e-2 of the peak away. A difference of the head state that the energy
barely sees moves the curve by 8%, which is the head question of the
design notes in a small form; the test now takes the bound of "python".

```
shift 0: sectors {'Nf': 8, 'Sz': 0} {'Nf': 8, 'Sz': 0}, dE 0.000e+00, curve 1.168e-04 of the peak, energies -2.529639712342 -2.529639712342
shift 1: sectors {'Nf': 8, 'Sz': 0} {'Nf': 8, 'Sz': 0}, dE 9.207e-08, curve 8.454e-02 of the peak, energies -2.529639712342 -2.529639620274
shift 2: sectors {'Nf': 8, 'Sz': 0} {'Nf': 8, 'Sz': 0}, dE 1.332e-15, curve 1.168e-04 of the peak, energies -2.529639712342 -2.529639712342
shift 3: sectors {'Nf': 8, 'Sz': 0} {'Nf': 8, 'Sz': 0}, dE 5.329e-15, curve 1.168e-04 of the peak, energies -2.529639712342 -2.529639712342
```

```
shift 4: sectors {'Nf': 8, 'Sz': 0} {'Nf': 8, 'Sz': 0}, dE 8.882e-16, curve 1.168e-04 of the peak, energies -2.529639712342 -2.529639712342
shift 5: sectors {'Nf': 8, 'Sz': 0} {'Nf': 8, 'Sz': 0}, dE 4.441e-16, curve 1.051e-09 of the peak, energies -2.529639712342 -2.529639712342
shift 6: sectors {'Nf': 8, 'Sz': 0} {'Nf': 8, 'Sz': 0}, dE 0.000e+00, curve 3.119e-10 of the peak, energies -2.529639712342 -2.529639712342
shift 7: sectors {'Nf': 8, 'Sz': 0} {'Nf': 8, 'Sz': 0}, dE 1.332e-15, curve 1.168e-04 of the peak, energies -2.529639712342 -2.529639712342
```

## The fifth hunt, over the Lindblad chain, the entanglement readers and the boson and Z_n chains

Three short read-only Opus lenses at the end of the night: `lindblad`,
`entangle` and `bosonzn`. Their repros ran on `40031751`.

### G1. The steady state of a Lindblad chain was the mode of largest real part divided by its own trace: an imaginary mode tied at rounding gave inf, and a degenerate zero set gave 2.57 - 1.33i for <S^z>, both silently

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `lindblad`

**Status**: FIXED: when the first mode carries no trace (below
`STEADY_TRACE_TOL`, since every mode with lambda != 0 is traceless), the
member of the zero set with the largest trace takes its place, and a
warning says when several modes of the zero set carry a trace (the
steady state is not unique, give start=) or none does. Pinned by
`tests/test_audit_2026_12_13_lindblad.py`.

```python
# cand1: the "steady state" is the eigenvalue of largest real part, normalized
# by its own trace with no check. With a decoherence-free subspace (purely
# imaginary eigenvalues) or a degenerate steady-state set, lam[0] can be a
# traceless mode, and Tr(O R)/Tr(R) is then arbitrary. No warning.
import os
os.environ["MKL_NUM_THREADS"] = "1"; os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import sys
sys.path.insert(0, "<11de86a7>5/src")
import warnings
import numpy as np
from dmrgpy import spinchain
from dmrgpy.lindblad import Lindblad_Chain

bad = []
# A: 2 spins, Heisenberg H, collective dephasing Sz0+Sz1 (strong symmetry);
#    T0-S coherence has lambda = +-iJ exactly, plus several lambda = 0.
# B: same H, collective decay sqrt(g)(Sm0+Sm1): singlet is dark, the
#    S-|dd> coherence has a purely imaginary eigenvalue.
for case in ("A", "B"):
    sc = spinchain.Spin_Chain([2, 2], itensor_version="python")
    sc.maxm = 16
    H = (sc.Sx[0]*sc.Sx[1] + sc.Sy[0]*sc.Sy[1] + sc.Sz[0]*sc.Sz[1]
         + 0.3*(sc.Sz[0] + sc.Sz[1]))
    if case == "A":
        jumps = [0.7*(sc.Sz[0] + sc.Sz[1])]
    else:
        sm = lambda i: sc.Sx[i] - 1j*sc.Sy[i]
        jumps = [0.7*(sm(0) + sm(1))]
    lc = Lindblad_Chain(sc, jumps, H=H)
    for mode in ("ED", "DMRG"):
        try:
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                if mode == "ED":
                    val = lc.steady_state_vev(sc.Sz[0], mode="ED")
                else:
                    val = lc.steady_state_vev(sc.Sz[0], mode="DMRG", nk=20, dt=2.0)
                lam = lc._spectrum[0]
            print(case, mode, "lam[:6] =", np.round(lam[:6], 8))
            print(case, mode, "steady_state_vev(Sz0) =", val,
                  " warnings:", [str(x.message)[:60] for x in w])
        except Exception as e:
            print(case, mode, "RAISED", type(e).__name__, str(e)[:200])
            continue
        # a physical steady state has |<Sz0>| <= 1/2
        if not np.isfinite(val) or abs(val) > 0.5 + 1e-6 or abs(lam[0].imag) > 1e-6:
            bad.append((case, mode, lam[0], val))
# PREDICTION: in at least one of the four runs lam[0] is a purely imaginary
# mode (|Im| ~ 0.3 to 1) or a traceless member of the lambda=0 set, and
# |<Sz0>| comes out above 1/2 (often 1e3 to 1e16), with no warning.
print("VERDICT:", "BUG (steady state not certified)" if bad else "no bug", bad)
```

```
A ED lam[:6] = [ 0.-0.j  0.+1.j  0.+0.j  0.+0.j -0.+0.j -0.-1.j]
A ED steady_state_vev(Sz0) = (inf-infj)  warnings: ['divide by zero encountered in scalar divide']
A DMRG lam[:6] = [ 0.   -0.j   0.   -1.j   0.   +0.j   0.   +1.j  -0.245+0.7j -0.245-0.3j]
A DMRG steady_state_vev(Sz0) = (2.568980388474156-1.332022284574418j)  warnings: []
B ED lam[:6] = [ 0.  +0.7j  0.  -0.j   0.  +0.j  -0.  -0.7j -0.49+1.j  -0.49+1.3j]
B ED steady_state_vev(Sz0) = (0.9027926404905242+0.593671747660848j)  warnings: []
B DMRG lam[:6] = [ 0.  -0.j   0.  +0.7j -0.  -0.7j -0.  +0.j  -0.49+1.3j -0.49+1.j ]
B DMRG steady_state_vev(Sz0) = (-3.4396062008904487-3.571622121568083j)  warnings: []
VERDICT: BUG (steady state not certified) [('A', 'ED', np.complex128(1.8262950269763203e-18-3.7195788374530983e-17j), np.complex128(inf-infj)), ('A', 'DMRG', np.complex128(1.975168059699372e-15-1.0895819844332731e-15j), np.complex128(2.568980388474156-1.332022284574418j)), ('B', 'ED', np.complex128(6.499338557264359e-17+0.7000000000000001j), np.complex128(0.9027926404905242+0.593671747660848j)), ('B', 'DMRG', np.complex128(2.516967847786775e-16-5.944818299848175e-16j), np.complex128(-3.4396062008904487-3.571622121568083j))]
exit 0
```

### G2. get_spectrum(mode="ED") ignored start=: a seeded DMRG run gave S^z_tot = 0.5 and ED -0.5 for one call

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `lindblad`

**Status**: FIXED: refused on ED; the numerics of the Krylov route (nk,
dt and the rest) stay accepted, so one call runs on both modes. Pinned by
`tests/test_audit_2026_12_13_lindblad.py`.

```
DMRG seeded: lam0 (4.2434006812840955e-16+3.5544334652241624e-17j)  Sz_tot (0.5000000000000004-3.2864797162875454e-15j)
ED (start ignored): lam0 (2.1106598992897595e-18+4.534740668253392e-16j)  Sz_tot (-0.5-3.8474961226845016e-17j)
VERDICT: BUG (ED ignores start=) DMRG=(0.5000000000000004-3.2864797162875454e-15j) ED=(-0.5-3.8474961226845016e-17j)
exit 0
```

### G3. The correlation entropy in the Nambu basis counted each mode twice: exactly 2 S_electron on a state that conserves N

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `entangle`

**Status**: FIXED: -Tr G ln G, half of the two-term sum, in the entropy
and its density. NUMBERS CHANGE: every `basis="Nambu"` correlation
entropy is half of what it was. Pinned by
`tests/test_audit_2026_12_13_entangle.py`.

```
ED U=0.5 S_electron 0.2231133079  S_Nambu 0.4462266158  ratio 2.0000000000  -TrGlnG 0.2231133079  n*log2 4.1589
ED U=1.5 S_electron 1.1485534520  S_Nambu 2.2971069040  ratio 2.0000000000  -TrGlnG 1.1485534520  n*log2 4.1589
python U=0.5 S_electron 0.2231133079  S_Nambu 0.4462266158  ratio 2.0000000000  -TrGlnG 0.2231133079  n*log2 4.1589
python U=1.5 S_electron 1.1485534520  S_Nambu 2.2971069040  ratio 2.0000000000  -TrGlnG 1.1485534520  n*log2 4.1589
PREDICTION: S_Nambu/(-TrGlnG) = 2.0000000000 on every line (any state, Nambu eigenvalues pair as nu,1-nu); S_Nambu/S_electron = 2.0000000000 (number-conserving ground states)
ratios to S_electron [np.float64(1.9999999999999964), np.float64(2.0000000000000004), np.float64(2.0000000000000564), np.float64(1.9999999999999953)]
VERDICT: CONFIRMED Nambu correlation entropy is twice the electron one
exit 0
```

### G4. With wf=, get_correlation_matrix swallowed every unknown keyword: a typo of operators= returned the matrix of the whole chain

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `entangle`

**Status**: FIXED: a TypeError names them. Pinned by
`tests/test_audit_2026_12_13_entangle.py`.

```
wf=,operator= (typo) -> returned shape (6, 6)
wf.get_correlation_matrix(operator=) -> returned shape (6, 6)
wf.get_correlation_entropy(dmmod=explicit) -> returned shape ()
no wf, operator= (typo) -> raised TypeError gs_energy_single() got an unexpected keyword argument 'operator'
PREDICTION: the three wf= calls return silently (shape (6, 6) for the matrices, a float for the entropy); the no-wf call raises TypeError
VERDICT: CONFIRMED 3 of 3 wf= calls swallow an unknown keyword
exit 0
```

### G5. An unchecked entry of maxnb aborted the process on v3 (SIGABRT), where "python" raises

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `bosonzn`

**Status**: FIXED: `Bosonic_Chain` refuses an entry outside 1..99 before
any session is built. Pinned by `tests/test_audit_2026_12_13_entangle.py`.

```
maxnb0=0 v=3 returncode=-6 ::  | SpinX cannot read index of size
maxnb0=0 v=python returncode=1 ::     raise ValueError("SiteX cannot build a site of type code {}".format(e.args[0])) | ValueError: SiteX cannot build a site of type code 100
maxnb0=100 v=3 returncode=-6 ::  | SpinX cannot read index of size
maxnb0=100 v=python returncode=1 ::     raise ValueError("SiteX cannot build a site of type code {}".format(e.args[0])) | ValueError: SiteX cannot build a site of type code 200
VERDICT process abort on an unchecked maxnb
```

Left as picks or leads: the two-particle correlation matrix scales with
the norm of wf= (v3's four-point tensor is deliberately not renormalized,
so this is a convention to decide); `Psi` of the Z_n chains has
Psi^Z = -1 for Z = 2 and 4, without the phase of the usual definition,
which is a convention of the code and agrees on every backend; a conserved
sector on a Lindblad chain is not refused; `maxm` of a Lindblad chain is
copied once. Not confirmed: the Z_2, Z_3 and Z_4 chains with string
hoppings and a Bose-Hubbard chain with non-uniform maxnb, a drive and a
sector agree with ED to 1e-12 on both backends, and the pair entropy of
distant fermion sites agrees with the Gaussian value to 6e-15.

## The sixth hunt, over small modules, mixed chains, SECTOR spectra and the cost of operators and readers

Six more read-only Opus lenses: `small` (distribution, degeneracy,
reconstruct, statefile), `mixed` (chains of mixed site types),
`sector_dc` (submode SECTOR and the spectral functions), `moperf` (the
cost of building operators), `readers` (the cost of static readers) and
`examples` (tonight's refusals against the examples and guide snippets:
none raises; two cluster snippets now warn on one solve at maxm, and the
Nambu example plots half its old entropy). Their repros ran on
`c6808ec6`.

### H1. The spin-resolved spectral function took mu from its own target sectors, which cancelled a Zeeman field: A_up equal to A_dn to 6e-6, both 0.84 off the exact curves

`bug` &middot; severity **HIGH** &middot; CONFIRMED &middot; lens `sector_dc`

**Status**: FIXED: mu and the gap come from the lowest N + 1 and N - 1
energies over every spin sector. NUMBERS CHANGE for spin-resolved calls
on a reference with S^z != 0 or a field. Pinned by
`tests/test_audit_2026_12_13_sectordc.py`.

```
exact: E0=-3.57536562  mu=(E0^{N+1}-E0^{N-1})/2=0.50000000
exact: max|A_up - A_dn| = 0.9798 (peak 1.0595)
v=python mu_up=0.300000 mu_dn=0.700000 (exact mu 0.500000); mu_up-mu_true=-0.200000 mu_dn-mu_true=0.200000
v=python max|A_up-A_dn| = 1.69e-08 ; max|A_up - exact| = 0.8416 ; max|A_dn - exact| = 0.8416
v=python gap up=1.330923 dn=1.330923 exact=0.930923 (PREDICTION: both exact+B = exact+0.4)
VERDICT v=python: CONFIRMED, spin-resolved mu shifts out the Zeeman field
v=3      mu_up=0.300000 mu_dn=0.700000 (exact mu 0.500000); mu_up-mu_true=-0.200000 mu_dn-mu_true=0.200000
v=3      max|A_up-A_dn| = 6.10e-06 ; max|A_up - exact| = 0.8416 ; max|A_dn - exact| = 0.8416
v=3      gap up=1.330923 dn=1.330923 exact=0.930923 (PREDICTION: both exact+B = exact+0.4)
VERDICT v=3: CONFIRMED, spin-resolved mu shifts out the Zeeman field
exit 0
```

### H2. The particle and hole halves solved separate references, so a degenerate reference broke the sum rule (0.67 to 1.16)

`bug` &middot; severity **HIGH** &middot; CONFIRMED &middot; lens `sector_dc`

**Status**: FIXED: one reference state per reference sector, shared by
both halves and the spin channels, on one clone. Pinned by
`tests/test_audit_2026_12_13_sectordc.py`.

```
v=3      seed=0 <c c+>=0.8116 <c+ c>=0.3658 sum=1.177456
v=3      seed=1 <c c+>=0.6850 <c+ c>=0.1668 sum=0.851769
v=3      seed=2 <c c+>=0.6854 <c+ c>=0.2077 sum=0.893166
v=3      seed=3 <c c+>=0.4329 <c+ c>=0.3043 sum=0.737226
v=python seed=0 <c c+>=0.6603 <c+ c>=0.2332 sum=0.893567
v=python seed=1 <c c+>=0.7474 <c+ c>=0.4113 sum=1.158652
v=python seed=2 <c c+>=0.4392 <c+ c>=0.2325 sum=0.671692
v=python seed=3 <c c+>=0.6432 <c+ c>=0.3107 sum=0.953913
VERDICT: CONFIRMED, halves use different reference states (worst |sum-1|: {3: 0.2627744779159047, 'python': 0.32830823418837274})
exit 0
```

### H3. get_spectral_function truncated silently (0.40 to 0.46 of the weight captured, no warning), and its layer-2 methods took delta <= 0

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `sector_dc`

**Status**: FIXED: a warning on a captured weight below 0.9 naming nex,
and delta checked before any solve. Pinned by
`tests/test_audit_2026_12_13_sectordc.py`.

```
v=python spin_spectral_function captured={'pm': 0.39718498590902335, 'mp': 0.39718497790153057, 'zz': 0.29609106744378977}, weight warnings=0; dynamical_correlator(SECTOR) weight warnings=1
VERDICT v=python: CONFIRMED, silent truncation
v=3      spin_spectral_function captured={'pm': 0.39718497981428574, 'mp': 0.3971849798148872, 'zz': 0.2960910723975369}, weight warnings=0; dynamical_correlator(SECTOR) weight warnings=1
VERDICT v=3: CONFIRMED, silent truncation
python spectral_function captured particle=0.463 hole=0.456, weight warnings=0; integral of A = 0.458 (sum rule 1)
VERDICT spectral_function: CONFIRMED, silent truncation
exit 0
```

```
v=python delta=0.1 peak 1.0429 | delta=0 -> max|S|=0 | delta=-0.1 -> max|S+S(0.1)|=0, min S=-1.0429 | dispatcher delta=0 -> ValueError: delta must be positive, got 0.0
VERDICT v=python: CONFIRMED, delta<=0 accepted silently
v=3      delta=0.1 peak 1.0429 | delta=0 -> max|S|=0 | delta=-0.1 -> max|S+S(0.1)|=0, min S=-1.0429 | dispatcher delta=0 -> ValueError: delta must be positive, got 0.0
VERDICT v=3: CONFIRMED, delta<=0 accepted silently
exit 0
```

### H4. ED get_distribution(wf=) read a state of another sector in the wrong basis (-0.046 for 0.356), DMRG swallowed wf0= and typos, maxent ignored delta, n and kernel, and non-Hermitian maxent ran with wrong moments

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `small`

**Status**: FIXED: the ED route goes through `state_vector`, unknown
keywords raise on both routes (wf0= with one message), maxent reads n=
and refuses delta and kernel, and maxent is refused for a non-Hermitian
H as the guide says. Pinned by
`tests/test_audit_2026_12_13_distribution.py`.

```
own sector Sz=+2: <Sz0> = 0.355710   distribution weight 1.000000 first moment 0.355700
vev(wf=) refuses: vev: the state was computed in the conserved sector {'Sz': 2} and this chain is in {'Sz': 
chain moved to Sz=-2: distribution weight 1.000000 first moment -0.046194 (true 0.355710)
VERDICT: HOLE: other-sector state read silently in the wrong basis (first moment -0.0462 vs 0.3557)
note: own sector, wf=wf*2: weight 4.000000 first moment 1.422798
exit 0
```

```
E0 -2.493577  E1 -2.001995
<Sz0 Sz1>: ground -0.22249   first excited -0.10221
DMRG mean of X: no state -0.22221   wf=other -0.10208   wf0=other -0.22221
DMRG wf0=other equals the ground-state curve: True
DMRG accepts typo_keyword=3: True
ED with wf0=: TypeError: distribution_kpm() got multiple values for argument 'wf0'
VERDICT (get_distribution): HOLE: DMRG swallows wf0= and typos (ED raises: TypeError: distribution_kpm() got multiple values for argument 'wf0')
maxent: max|y(delta=0.05) - y(delta=0.5,n=20,kernel=lorentz)| = 0.000e+00
VERDICT (maxent): HOLE: delta/n/kernel accepted and unused
exit 0
```

```
E0 = (-1.7469796037174767-3.732135709554682e-18j)
house moments  w 0.796877  m1 0.298747  m2 0.136807
power_vev form w 0.796877  m1 0.298747  m2 0.328634
DMRG e0 (-1.7469796037174685+1.3141981998719248e-16j); power_vev mu0 0.796877 m1 0.298747 m2 0.328634
VERDICT: HOLE: the moments of non-Hermitian maxent leave the house convention at k=2 (0.3286 vs 0.1368)
maxent returned a curve: weight 121435093842826379993372782264310548088905376537836195506119149579971435617083944602759237052581980222472056779493696544615897830768863667666883157691105994911771905657868751139488581629057049065977926694909927419226864618609887529643475883603065689650418124133376034348200803650196927525809369361940480.00000 m1 2.39750 m2 8.91548 (house m2 0.13681)
exit 0
```

### H5. The label "S=3" (site code 7) aborted the process on v3, also for a chain meant for ED

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `mixed`

**Status**: FIXED (`c2b597eb`): the code is checked before the session is
built. Pinned by `tests/test_audit_2026_12_13_entangle.py`.

```
RESULT ED no output returncode -6 SpinX cannot read index of size
RESULT 3 no output returncode -6 SpinX cannot read index of size
VERDICT: HOLE (v3 aborts the process on a label label2site accepts)
```

### H6. The "python" MPO builder resolved every term on every site: 14.4 s of a 22.4 s build at L = 100

`cost` &middot; CONFIRMED &middot; lens `moperf`

**Status**: FIXED: a cache of resolved site matrices and the support of
each term only (x13.8 on that part, the same MPO to the bit), and the
spinful Jordan-Wigner string and the HTerm build written in one step.
Pinned by `tests/test_audit_2026_12_13_moperf.py`.

```
L=25 T=900 machine old 0.205s new 0.022s x9.3 identical=True
   to_mpo total 0.429s, sweeps share 52%; machine bond 74, final bond 20
L=50 T=3675 machine old 1.901s new 0.144s x13.2 identical=True
   to_mpo total 2.438s, sweeps share 22%; machine bond 149, final bond 23
L=100 T=14850 machine old 14.436s new 1.047s x13.8 identical=True
   to_mpo total 22.385s, sweeps share 36%; machine bond 299, final bond 26
exponent in L: old 3.07 new 2.79
spinless L=40 T=1560 machine old 0.499s new 0.051s x9.8 identical=True
cluster no=20 L=34 T=2432: to_terms 0.166s from_terms 0.064s machine old 0.918s new 0.092s x10.0 identical=True
   to_mpo 2.825s (sweeps about 1.907s), machine bond 192, final bond 92
VERDICT cand1: machine speedup x13.8 at L=100 (identical MPO: see above)
```

```
no=10 L=17 terms=564 product2jw old 0.042s new 0.009s x4.7 identical=True
   HTerm build old 0.018s new 0.009s x2.1 identical=True
no=20 L=34 terms=3132 product2jw old 0.377s new 0.066s x5.7 identical=True
   HTerm build old 0.208s new 0.080s x2.6 identical=True
no=20 L=100 terms=3396 product2jw old 0.542s new 0.201s x2.7 identical=True
   HTerm build old 0.281s new 0.097s x2.9 identical=True
one_fermion site 50 old 1.34e-04 s new 7.11e-06 s identical=True
one_fermion site 100 old 2.37e-04 s new 1.05e-05 s identical=True
one_fermion site 200 old 5.48e-04 s new 1.80e-05 s identical=True
one_fermion site 400 old 1.31e-03 s new 3.71e-05 s identical=True
exponent in the site: old 1.11 new 0.79
VERDICT cand3: product2jw speedup x5.7 at the 20-orbital cluster on 34 sites
```

### H7. The native spinful density profiles took one vev per site (31x at L = 100), and the entropy at every bond paid a full contraction per bond on "python" (15x)

`cost` &middot; CONFIRMED &middot; lens `readers`

**Status**: FIXED: the profiles go through one sweep, and the entropies
of every bond come from one sweep on "python", the same numbers to
1e-12. Pinned by `tests/test_audit_2026_12_13_readers.py`.

```
L= 20  per-term vev 3.23 s  one sweep 0.371 s  speedup 8.7x  max|diff| 7.33e-15
L= 40  per-term vev 16.35 s  one sweep 0.873 s  speedup 18.7x  max|diff| 1.44e-14
L= 60  per-term vev 30.79 s  one sweep 1.389 s  speedup 22.2x  max|diff| 2.13e-14
L=100  per-term vev 81.93 s  one sweep 2.651 s  speedup 30.9x  max|diff| 3.31e-14
exponent in L: per-term 1.99, one sweep 1.22
peak RSS 0.16 GB
VERDICT cand4 native spinful density profiles: speedup 30.9x at L=100 (measured), 30.9x at L=100 (measured), agreement OK
exit 0
```

```
L= 20  reference 1.283 s  one sweep 0.376 s  speedup 3.4x  max|diff| 3.11e-15
L= 40  reference 4.825 s  one sweep 0.564 s  speedup 8.6x  max|diff| 4.00e-15
L= 60  reference 8.609 s  one sweep 1.085 s  speedup 7.9x  max|diff| 3.55e-15
L=100  reference 24.294 s  one sweep 1.592 s  speedup 15.3x  max|diff| 4.88e-15
exponent in L: reference 1.80, one sweep 0.94
peak RSS 0.12 GB
VERDICT cand2 all-bond entropy: speedup 15.3x at L=100 (measured), 15.3x at L=100 (measured), agreement OK
exit 0
```

Left open or not confirmed: the Nambu correlation matrix by one sweep
(the prototype did not agree); `MO2matrix` by one COO matrix (x1.5 only);
the two-sided automaton of the MPO builder (a design question); the
mixed Kondo chain across an S = 3/2 site agrees with a dense reference on
every backend to 3.5e-9.

## The seventh hunt, a workflow of twenty lenses

At the end of the night twenty read-only Opus lenses ran as one workflow,
one per area (DMRG, TDVP, KPM and ED cost; excited states, vev, time
evolution, Gaussian states, the Kondo cloud, YSR and ESR spectra, the
Ternes spectrum, infinite-chain excitations, the capability table, the
guide's claims, flaky tests, stored results, the cluster overhead, finite
temperature, MPS algebra). They returned 41 candidates; the lead ran the
19 that claim a wrong number or a crash, on `c6808ec6`. 15 confirmed, 3
not (two probes of Gaussian states, which agree with the exact states to
2e-12, and the TEBD route of TDZ), 1 inconclusive. The cost and test
items are in the folder of the workflow and listed under the leads.

What they found and what was fixed, each with its script and output in
the workflow's folder:

- **FIXED** Two-site TDVP from a product start froze under terms that
  skip a site: 0.40 off expm on an interleaved Hubbard chain, silently.
  The start takes a global subspace expansion before its first two
  steps there, as METTS does. TDVP_CBE stays frozen (open).
  `tests/test_audit_2026_12_13_tdvpstart.py`.
- **FIXED** The right-hand side of the CVM conjugate gradient was cut at
  maxm, not cvm_maxm: 4.2e-2 of ||B gs||^2 lost, 3.7e-2 on the value.
  `tests/test_audit_2026_12_13_cvmrhs.py`.
- **FIXED** Implicit purification missed a term that skips a site (8.4e-4
  at T = 1 on a ring), and maxent with an odd n used n - 1 moments.
  `tests/test_audit_2026_12_13_thermal.py`.
- **FIXED** get_excited_states(n) with n + 2 above the sector dimension
  raised, n = 1 refused scale=, and get_kondo_screening raised in an S^z
  sector. `tests/test_audit_2026_12_13_excited.py`.
- **FIXED** excitation_gap() read the minimum of a 41-point grid; the
  cat state raised RuntimeError where the table promises its refusal.
  `tests/test_audit_2026_12_13_infgap.py`.
- **FIXED**: zaverage_stm_spectrum
  ignored parity=, get_stm_spectrum on ED read a one-member level through
  an absolute window (0.33 of the peak off its T = 0 level on the singlet
  side), and get_esr_spectrum accepted nkry= and nstates= where it reads
  neither. `tests/test_audit_2026_12_13_ysrstm.py`.
- **OPEN** A v3 sum of states of other site sets aborts the process
  (`Chain::sum_mps` has no site check; a C++ edit); the SECTOR cache key
  leaves out excited_gram_schmidt (3e-5); the CVM readout is cut at maxm.

Cost items measured or predicted, not done: the fused two-site MPO pair
of the "python" matvec, the einsum path search of `_heff_diagonal`, the
environments of CBE-TDVP and TDZ, the ED KPM autocorrelator, the ED vev
through a full sparse matrix, the Kondo screening reads, the eight MPOs
per step of `anneal`, the cluster overhead outside the sweeps. Test items:
two bounds measured at one start (the hand-over joined-basis test and
the triplet test), two probes of the capability table that cannot fail,
and no TASK-against-ED test of the Ternes spectrum with a field off z.

## The eighth hunt, a last workflow of twelve lenses

Twelve read-only Opus lenses with a nine-minute box at 08:40; the lead
ran the nine scripts of medium severity on `c6808ec6`. Confirmed: the
coupling of a boson bath (`wilsonchain.boson_bath_chain`) was off by
sqrt(wc), 33% on the oscillator susceptibility at wc = 2 (**FIXED**,
`tests/test_open_wilson_chain.py`); `Fermionic_Chain.get_gr` does not
return the retarded Green's function (relative error 1.05); the charge
gap at a ground level holding N and N + 1 is refused or biased; the IETS
spin-flip readers subtract the vev of one ground state (3.9% off the
connected reference); two README examples are wrong (the bond-dimension
convergence script, and the bilinear-biquadratic energy, -4.79 where the
AKLT point gives -3.33). All but the first are open. Not confirmed: the
sweep record of v3 CBE, the charge gap of a Hamiltonian that breaks N,
and the discarded weight reported by v3.

## Refuted, or not confirmed by their own run

- `scan` cand1, a recheck that leaves a third sector unchecked: the
  existing spread warning fires.
- `deferred` cand2, constants of the finish not in `_FINISH_CONSTANTS`: a
  changed THERMAL_POINTS moved nothing measurable.
- `certificates` cand1, a grid that stops below the cluster bands: the
  extended grid moves the change by less than 1e-3; the change grows from
  0.33 to 0.56 as b goes from 0.6 to 0.15.
- `task` cand1 and cand2, a TASK stop that certifies a curve it does not
  converge: 1.7e-6 of the peak at b 0.3, 4.1e-5 with a deeper join; only
  b = 0.1 reaches 4e-3.
- `perf-head` cand1, an energy stop for the v3 sector solves: in the sweep
  records of a production twist (maxm 256) no solve has two sweeps below
  3.3e-9 in 30, so it would save nothing there.
- `perf-head` cand2, repeated Export, MPO and member builds: bit-equal,
  but 1% of the call.

## Left open, and new leads

- The start spread of the "python" route with the closed basis (finding
  1): 8.9e-2 of the peak at maxm 32 on the dimer, 39 to 44 states. A cut
  of the flipped directions by their weight in the symmetrized density
  matrix (rho + R rho R^dag)/2 was gated on a decade of weight between
  the joined directions of v3 and the "python" extras. The gate fails:
  the joined directions weigh 1e-12 to 1.3e-6 and the largest cut ones
  up to 3e-10, with no gap, and on the trimer four directions of weight
  1e-12 to 2.3e-9 move the curve by 3e-2, so weight is not what the
  tail needs. The diagnostic, run on 763cfda5:

```python
"""What the cut of nrgmps._joined_basis decides on, direction by direction.

For a solved cluster head, at the bond of the hand-over, every flipped
direction that _joined_basis looks at is printed with two numbers:

  geo     the number the cut reads today. For a label with 2Sz > 0 it is
          w, the squared norm of the part of the flipped vector outside
          the span of the state's own vectors (joined when w > JOIN_TOL^2).
          For 2Sz = 0 it is g, an eigenvalue of the overlap matrix of
          [a, R a] on its lower branch, g = 1 - sigma (joined when
          g > JOIN_TOL^2 max g).
  weight  the weight of that direction in the flip-symmetric density
          matrix of the block, rho_sym = (rho + R rho R^dag)/2, rho the
          reduced density matrix of the head on the block. It is the
          number a DMRG truncation would read.

Read-only: it calls the public route once per head to get the head, and
then only Export, graded_basis, overlap and block_matrix.

Usage (one Python process at a time, BLAS on one thread):
  python join_dump.py <version> <case> <maxm> [nheads]
    version  3 or python
    case     dimer (tests/test_nrgclustermps_api.py) or trimer
             (tests/test_nrgclustermps_backends.py)
    maxm     32 or 64 for the dimer, 48 for the trimer
    nheads   heads solved in this process (default 3)
"""
import functools
import sys
import warnings

REPO = "<repo>"
sys.path.insert(0, REPO + "/tests")
sys.path.insert(0, REPO + "/src")

import numpy as np # before dmrgpy

from dmrgpy import nrgclustermps, nrgmps
from test_nrgclustermps import hcluster


def solve_head(case, version, maxm):
    """The head of cluster_poles (task=False) and its k0."""
    got = []
    real = nrgclustermps.head_tail_poles

    @functools.wraps(real) # keeps the signature that cluster_poles checks
    def grab(c, k0, tips, **k):
        got.append((c, k0))
        return real(c, k0, tips, **k)

    if case == "dimer":
        import test_nrgclustermps_api as api
        args = (hcluster(api.MODEL), api.V, api.GAMMA, api.TIPS)
        kw = dict(api.KW, z=api.Z, nkry=20, maxm=maxm, keep=200, task=False)
    elif case == "trimer":
        import test_nrgclustermps_backends as tb
        from test_impurity_cluster_nrg import CLUSTERS
        args = (hcluster(CLUSTERS["trimer"]), [0.6, 0.0, 0.8], tb.GAMMA,
                {"o0": 0, "o2": 2})
        kw = dict(tb.KW, maxm=maxm, task=False)
    else:
        raise SystemExit("case must be dimer or trimer")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        nrgclustermps.head_tail_poles = grab
        try:
            r = nrgclustermps.cluster_poles(*args, itensor_version=version,
                                            **kw)
        finally:
            nrgclustermps.head_tail_poles = real
    c, k0 = got[0]
    return c, k0, r


def block_density(ex, p):
    """The reduced density matrix of the sites 0..p in the left basis of
    bond p: the right environment of the left-canonical tensors."""
    Rm = np.ones((1, 1))
    for j in range(ex.L - 1, p, -1):
        A = ex.As[j]
        X = np.tensordot(A, Rm, axes=(2, 0)) # a, d, b'
        Rm = np.tensordot(X, A.conj(), axes=([1, 2], [1, 2])) # a, a'
    Rm = np.real(Rm)
    return 0.5*(Rm + Rm.T)/np.trace(Rm)


def dump(c, k0, tag):
    tol2 = nrgmps.JOIN_TOL**2
    ex = nrgmps.Export(c)
    p = len(c.impurity) + k0
    Nop, Szop = nrgmps.block_charges(c, p)
    exr = ex.flipped(nrgmps.spin_flip_matrix(c, ex))
    O = ex.overlap(exr, p)
    VA, la = nrgmps.graded_basis(ex.block_matrix(Nop, p),
                                 ex.block_matrix(Szop, p))
    lr = [(q, -s) for (q, s) in la]
    rho = VA.T @ block_density(ex, p) @ VA
    schmidt = np.linalg.eigvalsh(rho)
    rows = [] # (label, geo, weight, joined)
    extra = 0
    for lab in sorted(set(la) | set(lr)):
        q, s = lab
        if s < 0:
            continue
        ia = [i for i, x in enumerate(la) if x == lab]
        ib = [i for i, x in enumerate(lr) if x == lab]
        if not ib:
            continue
        a, b = VA[:, ia], VA[:, ib]
        S = a.T @ O @ b
        rb = rho[np.ix_(ib, ib)]
        if s > 0:
            w, U = np.linalg.eigh(np.eye(len(ib)) - S.T @ S)
            wt = 0.5*w*np.einsum("ik,ij,jk->k", U, rb, U)
            joined = w > tol2
            for k in range(len(w)):
                rows.append((lab, w[k], wt[k], bool(joined[k])))
            extra += int(np.sum(joined))
        else:
            n = len(ia)
            Z = np.zeros((n, n))
            g, Vg = np.linalg.eigh(np.block([[np.eye(n), S],
                                             [S.T, np.eye(n)]]))
            Dm = 0.5*np.block([[rb, Z], [Z, rb]])
            wt = g*np.einsum("ik,ij,jk->k", Vg, Dm, Vg)
            joined = g > tol2*np.max(g)
            for k in range(n): # the lower branch, g = 1 - sigma
                rows.append((lab, g[k], wt[k], bool(joined[k])))
            extra += int(np.sum(joined)) - n
    chi = len(la)
    print("%s: chi plain %d, joined %d, real residual %.2e, real dropped "
          "%.2e, truncation %.2e, smallest Schmidt weight %.2e"
          % (tag, chi, chi + extra, ex.real_residual, ex.real_dropped,
             nrgmps.truncation_weight(c, ex.L - 1), schmidt[0]))
    rows = [x for x in rows if x[1] > 1e-12]
    rows.sort(key=lambda x: -x[2])
    for lab, geo, wt, joined in rows:
        print("%s   label %-8s geo %.3e  weight %.3e  %s"
              % (tag, lab, geo, wt, "joined" if joined else "cut"))
    jw = [x[2] for x in rows if x[3]]
    cw = [x[2] for x in rows if not x[3]]
    print("%s: joined directions %d, their weight %.2e to %.2e (sum %.2e); "
          "largest weight cut %.2e"
          % (tag, len(jw), min(jw, default=0.0), max(jw, default=0.0),
             sum(jw), max(cw, default=0.0)), flush=True)


if __name__ == "__main__":
    version = 3 if sys.argv[1] == "3" else sys.argv[1]
    case, maxm = sys.argv[2], int(sys.argv[3])
    nheads = int(sys.argv[4]) if len(sys.argv) > 4 else 3
    for k in range(nheads):
        c, k0, r = solve_head(case, version, maxm)
        tag = "%s %s maxm %d head %d" % (version, case, maxm, k)
        print("%s: sector %s, E %.12f, chi of the route %s"
              % (tag, c.head_sector, c.head_energy, getattr(r, "chi", None)))
        dump(c, k0, tag)
```

```
3 trimer maxm 48 head 0: chi plain 46, joined 46, real residual 0.00e+00, real dropped 0.00e+00, truncation 3.53e-06, smallest Schmidt weight 5.43e-09
3 trimer maxm 48 head 0: joined directions 0, their weight 0.00e+00 to 0.00e+00 (sum 0.00e+00); largest weight cut 0.00e+00
3 dimer maxm 64 head 0: chi plain 64, joined 64, real residual 0.00e+00, real dropped 0.00e+00, truncation 4.42e-06, smallest Schmidt weight 9.74e-08
3 dimer maxm 64 head 0: joined directions 0, their weight 0.00e+00 to 0.00e+00 (sum 0.00e+00); largest weight cut 0.00e+00
python dimer maxm 32 head 0: chi plain 32, joined 37, real residual 2.13e-13, real dropped 0.00e+00, truncation 3.87e-04, smallest Schmidt weight 2.51e-06
python dimer maxm 32 head 0: joined directions 5, their weight 5.83e-11 to 2.04e-09 (sum 5.10e-09); largest weight cut 3.71e-11
python dimer maxm 32 head 1: chi plain 32, joined 39, real residual 8.38e-10, real dropped 0.00e+00, truncation 3.87e-04, smallest Schmidt weight 2.63e-06
python dimer maxm 32 head 1: joined directions 7, their weight 2.74e-11 to 1.32e-06 (sum 1.35e-06); largest weight cut 2.91e-10
python dimer maxm 32 head 2: chi plain 32, joined 37, real residual 1.54e-12, real dropped 0.00e+00, truncation 3.87e-04, smallest Schmidt weight 2.31e-06
python dimer maxm 32 head 2: joined directions 5, their weight 9.23e-11 to 1.28e-08 (sum 2.46e-08); largest weight cut 7.65e-11
python dimer maxm 64 head 0: chi plain 64, joined 71, real residual 1.80e-05, real dropped 2.82e-10, truncation 4.08e-06, smallest Schmidt weight 9.84e-08
python dimer maxm 64 head 0: joined directions 7, their weight 3.52e-13 to 9.12e-11 (sum 2.15e-10); largest weight cut 8.25e-13
python dimer maxm 64 head 1: chi plain 64, joined 65, real residual 1.15e-07, real dropped 1.74e-14, truncation 5.97e-06, smallest Schmidt weight 9.71e-08
python dimer maxm 64 head 1: joined directions 1, their weight 2.35e-12 to 2.35e-12 (sum 2.35e-12); largest weight cut 6.89e-14
python dimer maxm 64 head 2: chi plain 64, joined 64, real residual 6.94e-06, real dropped 1.18e-10, truncation 5.25e-06, smallest Schmidt weight 1.04e-07
python dimer maxm 64 head 2: joined directions 0, their weight 0.00e+00 to 0.00e+00 (sum 0.00e+00); largest weight cut 2.96e-13
python trimer maxm 48 head 0: chi plain 48, joined 52, real residual 3.25e-11, real dropped 0.00e+00, truncation 4.79e-06, smallest Schmidt weight 4.79e-10
python trimer maxm 48 head 0: joined directions 4, their weight 1.10e-12 to 2.29e-09 (sum 2.30e-09); largest weight cut 1.29e-13
python trimer maxm 48 head 1: chi plain 48, joined 52, real residual 4.44e-09, real dropped 8.88e-16, truncation 4.79e-06, smallest Schmidt weight 4.91e-10
python trimer maxm 48 head 1: joined directions 4, their weight 1.09e-12 to 2.29e-09 (sum 2.30e-09); largest weight cut 1.29e-13
python trimer maxm 48 head 2: chi plain 48, joined 52, real residual 5.07e-10, real dropped 0.00e+00, truncation 4.79e-06, smallest Schmidt weight 4.76e-10
python trimer maxm 48 head 2: joined directions 4, their weight 1.10e-12 to 2.29e-09 (sum 2.30e-09); largest weight cut 1.29e-13
3 dimer maxm 32 head 0: chi plain 32, joined 39, real residual 0.00e+00, real dropped 0.00e+00, truncation 1.61e-04, smallest Schmidt weight 2.66e-06
3 dimer maxm 32 head 0: joined directions 7, their weight 4.72e-11 to 1.33e-06 (sum 1.37e-06); largest weight cut 3.07e-10
```

  The lead left is a truncation of the "python" head solves that keeps
  whole multiplets, as ITensor v3 does (v3 joins nothing at maxm 64 and
  on the trimer), as a keyword for the head only, measured by the spread
  of the head energy over starts.
- Finding 12, the symmetry of the union blocks.
- An anisotropic cluster that keeps the flip and breaks SU(2) passes the
  check; whether to refuse it, or refuse it without sector=, is the
  author's pick.
- The 136 s that a production profile charged to `check_gs_convergence`
  are not explained by its own code (it would need 7e6 terms of H).
- The Gram cut of `_union_basis` is relative to the largest eigenvalue,
  which grows with near-duplicate generators.
- `multiplet_members` with M0 None checks only the mean of S^z.
- The `_head_multiplet` cache keys on the head energy, which `set_gs`
  does not change; no code path does that today.
- `_fixed_left` keeps three copies of the environments per operator,
  not counted by `batch_size`; the JAX store is sized by the cap of
  blocks, not by the stop.
- Two tests fail when run after the other `test_nrgmps*.py` files and
  pass alone, on `11de86a7` too: `test_nrgmps_real_export.py::test_a_truncated_head_is_handed_over[1-3]`
  (chi 11 against 12) and `test_task_bond_padding.py::test_an_int_pad_inflates_the_pole_variances`
  (1.87e-12 against 1e-12, a lead of the 2026-12-10 record).

## Not a finding: the GPU stage of TASK

The two-stage route of 2026-12-12 was validated the same night on a GPU node:
on an H100 the finish of two production twists (20 orbitals, maxm 256)
took 66 and 78 s against 1964 and 2089 s with NumPy on one core, the
Krylov stop took the same decisions, and the curves agree to 4.2e-8 of
the peak at b 0.5 and 4.6e-7 at b 0.15.
