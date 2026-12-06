# Audit, 2026-12-06 (third): four-lens hole hunt of the last merges of the night

Before the morning of 2026-12-06 we ran a third, smaller hole hunt over the
commits `9ce6153e..e4290ae9`: the second group of leads, the bias
certificate of `CVMimag`, the METTS guard for symmetries with weights per
site, and the second pass of ED speedups. Four hunters, one per lens, ran
their repros on the workstation d22 against `e4290ae9` and against
`9ce6153e`, and every candidate went to a reviewer briefed to refute it.
All nine agents ran on Opus. The `ed-speed2` and `leads2` lenses returned
no candidate (their leads and ruled-out lines are below); the other two
returned five, none refuted, below as five findings.

This file is the evidence, not a task list. Each finding keeps its repro
and has a `**Status**` line.

## The four lenses

| Lens | Brief |
|---|---|
| `ed-speed2` | real ARPACK, dense real eigh, the closed thermal kernel, the shared evolution, the pychain cache, the matrix-free apply and its caches |
| `leads2` | the sector dimension on DMRG, `kpm_extrapolate` on ED, the METTS refusal of a missing name, `summps`, the CVM info cost fields, the charge-gap capability |
| `cvmimag-bias` | the second grid of `CVMimag` and its bias certificate |
| `metts-lattice` | the lattice test of the METTS guard |

## Scope

The window `9ce6153e..e4290ae9`, with the scope rules of the first two
records of the night. Every repro ran as

```bash
<scratch>/d22run.sh hunt3 <script>   # e4290ae9
<scratch>/d22run.sh hunt2 <script>   # 9ce6153e
```

## Findings

### 1. The METTS guard accepts a basis frozen by a kinetic constraint: PXP with basis_ops=("Sz",) gives <P_up P_up> = 1 and <H> = -0.305 at stderr 0, against exact 0.0579 and -1.6748

severity **MEDIUM** &middot; CONFIRMED &middot; lens `metts-lattice` &middot; id `metts-1` &middot; introduced by: older (the 9ce6153e tree gives identical output). 88218579's new docstring claims exactness ("frozen exactly when Z^dim/L is not trivial"), which this contradicts.

**Status**: FIXED in `0fb40b76` to `5a96b30c`. A basis that does not mix the states of a site is accepted only when a closure over free sites shows every product state connected (`mettsvev._check_connected`), with a RuntimeWarning when that needs moves conditioned on other sites; otherwise it raises naming `basis_ops=("Sz","Sx")` or `mode="ED"`. The PXP chain with ("Sz",) is refused; a fuzz against the exact connected-component oracle found no false accept in about 170000 cases (103 on master), with false refusals of 0.6 to 1.8% of the connected cases. Pinned by `tests/test_audit_2026_12_06c_metts.py`.

**Where**: src/dmrgpy/vevtk/mettsvev.py:357-427 (_check_weighted; its docstring says "the sampling is frozen exactly when Z^dim/L is not trivial"); docs/guide/finite-temperature.md:181 ("raises if the samples cannot leave one sector of a charge ... that H conserves")

_check_weighted only finds conserved products of one-site phases. It reads the moves from the traceless pieces of H. For a constrained term such as P_dn(i-1) Sx_i P_dn(i+1), the pieces contain a bare (1/4)Sx_i, so every single-site flip counts as a move and the lattice fills, and the guard accepts. In the Sz basis, though, the true move graph is fragmented: a spin can flip only when both neighbours are down. The number of up-up bonds, sum_i P_up(i) P_up(i+1), is a conserved diagonal charge, but it is not a product of one-site phases. So the Markov chain stays in the fragment of its first sample. The lattice part itself is exact: 1.83M random lattices matched the gcd-of-minors test with 0 mismatches. The miss is in the class of symmetry the guard tests, not in its arithmetic.

**Expected**: The guard should refuse, as it does for a frozen charge, or the docs should state the limit. Exact thermal values at T=0.5 on 6 spins 1/2 with OBC, H = sum_i P_dn(i-1) Sx_i P_dn(i+1) + 0.3 sum_i Sz_i: <H> = -1.6748, <P_up(2)P_up(3)> = 0.0579, from a dense diagonalization whose E0 = -2.486419 matches ED gs_energy. Oracle, the connected components of H in the product basis the sampler builds from per-site eigh: 21 for ("Sz",). The default ("Sz","Sx") is ergodic (1 union component).

Repro:

```bash
d22run.sh hunt3 pxp.py python 3 ; d22run.sh hunt2 pxp.py python
```

```python
import numpy as np, warnings, io, contextlib, time, sys
from scipy.sparse.csgraph import connected_components
from dmrgpy import spinchain
from dmrgpy.vevtk.mettsvev import _check_basis, _site_types
warnings.simplefilter("ignore")
T = 0.5; n = 6; hz = 0.3
def build(v):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=v, maxm=32, nsweeps=6, cutoff=1e-12)
    Pd = [0.5 - sc.Sz[i] for i in range(n)]   # projector on down
    h = 0
    for i in range(n):
        t = sc.Sx[i]
        if i > 0: t = Pd[i-1]*t
        if i < n-1: t = t*Pd[i+1]
        h = h + t
    h = h + sum(hz*sc.Sz[i] for i in range(n))
    sc.set_hamiltonian(h)
    obs = (0.5+sc.Sz[2])*(0.5+sc.Sz[3])  # up-up projector on (2,3): commutes with H
    return sc, h, obs
def dense(sc, MO):
    types = _site_types(sc)
    D = int(np.prod([t.dim for t in types]))
    out = np.zeros((D, D), dtype=complex)
    for term in MO.op:
        c = term[0]; M = np.eye(D, dtype=complex)
        for (name, k) in term[1:]:
            if name == "Id": continue
            mats = [np.eye(t.dim) for t in types]
            mats[k] = np.asarray(types[k].matrix(name), dtype=complex).T
            F = np.ones((1, 1))
            for m in mats: F = np.kron(F, m)
            M = M @ F
        out += c*M
    return out
def components(sc, H, names):
    types = _site_types(sc)
    Ps = []
    for nm in names:
        B = np.ones((1, 1))
        for t in types:
            w, V = np.linalg.eigh(np.asarray(t.matrix(nm), dtype=complex).T)
            B = np.kron(B, V)
        Hb = np.abs(B.conj().T @ H @ B) > 1e-10*np.abs(H).max()
        nc, lab = connected_components(Hb, directed=False)
        Ps.append([(B[:, lab == r]) for r in range(nc)])
    nodes = [(a, r) for a in range(len(Ps)) for r in range(len(Ps[a]))]
    A = np.zeros((len(nodes), len(nodes)), dtype=bool)
    for x, (a, r) in enumerate(nodes):
        for y, (b, s) in enumerate(nodes):
            if a == b: A[x, y] = (r == s)
            else: A[x, y] = np.linalg.norm(Ps[a][r].conj().T @ Ps[b][s]) > 1e-8
    return [len(p) for p in Ps], connected_components(A, directed=False)[0]
sc, h, obs = build("python")
H = dense(sc, h)
w, V = np.linalg.eigh(H)
sc2, _, obs2 = build("python"); sc2.mode = "ED"
with contextlib.redirect_stdout(io.StringIO()):
    e0 = sc2.gs_energy()
print("my dense e0 %.6f  ED gs_energy %.6f" % (w[0], e0))
rho = V @ np.diag(np.exp(-(w-w[0])/T)) @ V.conj().T; rho /= np.trace(rho)
print("exact thermal <H>=%.4f <PuPu_23>=%.4f" % (np.trace(rho@H).real, np.trace(rho@dense(sc, obs)).real))
for b in [("Sz",), ("Sx",), ("Sz", "Sx")]:
    try:
        with contextlib.redirect_stdout(io.StringIO()): _check_basis(sc, b)
        g = "accept"
    except ValueError as e: g = "REFUSE " + str(e)[:100]
    print(b, "guard:", g, "oracle (per-basis comps, union comps):", components(sc, H, b))
for v in sys.argv[1:] or ["python"]:
    v = v if v == "python" else int(v)
    for seed in [1, 2, 3]:
        sc, h, obs = build(v)
        t = time.time()
        with contextlib.redirect_stdout(io.StringIO()):
            r = sc.metts_vev([obs, h], T, nsamples=30, nwarmup=5, basis_ops=("Sz",), seed=seed)
        print(v, "seed", seed, "metts [obs,stderr],[H,stderr]", np.round(np.real(r), 4).tolist(), "t=%.0f" % (time.time()-t), flush=True)
```

Observed:

```
master e4290ae9:
my dense e0 -2.486419  ED gs_energy -2.486419
exact thermal <H>=-1.6748 <PuPu_23>=0.0579
('Sz',) guard: accept oracle (per-basis comps, union comps): ([21], 21)
('Sx',) guard: accept oracle (per-basis comps, union comps): ([1], 1)
('Sz', 'Sx') guard: accept oracle (per-basis comps, union comps): ([21, 1], 1)
python seed 1 metts [obs,stderr],[H,stderr] [[1.0, 0.0], [-0.305, 0.0]] t=3
python seed 2 metts [obs,stderr],[H,stderr] [[0.0, 0.0], [-1.9558, 0.0416]] t=4
python seed 3 metts [obs,stderr],[H,stderr] [[0.0, 0.0], [-1.9032, 0.0489]] t=4
3 seed 1 metts [obs,stderr],[H,stderr] [[1.0, 0.0], [0.6, 0.0]] t=1
3 seed 2 metts [obs,stderr],[H,stderr] [[0.0, 0.0], [-0.7946, 0.0314]] t=1
3 seed 3 metts [obs,stderr],[H,stderr] [[0.0, 0.0], [-1.8841, 0.0576]] t=2
The 9ce6153e tree (hunt2) prints the same guard verdicts and the same python numbers. Size: <H> is off by 1.37 (python) and 2.27 (v3) at stderr 0. The seeds that start in the blockaded fragment are off by 0.23 to 0.28 at stderr 0.04 to 0.05. In a fuzz of 41388 random spin models (S=1/2, 1, 3/2 mixed, 2 to 4 sites, 1 or 2 basis names), 103 were frozen and accepted, all of this constraint type. On bosons, 1997 of the 3882 accepted random models were frozen.
```

**Reviewer (CONFIRMED)**: The METTS guard (`mettsvev._check_basis` / `_check_weighted`) only looks for conserved symmetries that are products of one-site phases. It misses Hilbert-space fragmentation caused by a kinetic constraint. On the PXP-type chain H = sum_i P_dn(i-1) Sx_i P_dn(i+1) + 0.3 sum_i Sz_i (6 spins 1/2, OBC, T=0.5), `basis_ops=("Sz",)` is accepted. The Markov chain then stays in the fragment of its first sample. Each seed returns that fragment's thermal value, at stderr 0 or near it. Exact values are <H> = -1.6748 and <P_up(2)P_up(3)> = 0.0579. "python" returns <H> = -0.305, -1.956 and -1.903 by seed. v3 returns 0.600, -0.795 and -1.884. The worst <H> error is 2.27 (v3, seed 1). Seeds that start in the 21-state blockaded fragment are 0.23 to 0.28 off at stderr 0.04 to 0.05. The hole is pre-existing: the 9ce6153e tree gives the same output digit for digit. It needs a non-default basis. The default ("Sz","Sx") samples correctly.

I re-ran the hunter's pxp.py unchanged on d22 against master e4290ae9 ("python" and v3, three seeds) and against 9ce6153e ("python"). Every printed digit matches the candidate. Then I tried to refute it.

(1) Wrong reference: I rebuilt H, the conserved count N_uu = sum_i P_up(i)P_up(i+1) and the observable in plain numpy kron, with no dmrgpy code. ||[H,N_uu]|| = 0.0 exactly. H splits into 21 connected fragments in the Sz product basis, and the exact thermal values are again -1.6748 and 0.0579. So the anchor holds.

(2) Probe artifact or unconverged sampler: the default basis ("Sz","Sx") on the same chains, with 60 samples and two seeds per backend, gives <H> = -1.679+-0.077, -1.725+-0.071 ("python") and -1.735+-0.071, -1.784+-0.069 (v3). The observable comes out 0.04 to 0.11 at stderr 0.02 to 0.035. All of these are within about 1 to 2 stderr of exact, so the sampler and the time evolution are fine. The bias comes from the basis.

(3) Random-start noise: the frozen seeds land on fragment-restricted thermal values that I computed independently. Python seeds 2 and 3 give -1.956 and -1.903. The 21-dimensional fragment with N_uu=0 has <H> = -1.9591 and <O> = 0. v3 seed 1 gives exactly 0.6 at stderr 0, which is a frozen 1-state fragment with O=1 and N_uu=4 (H=0.6). The other seeds move between fragments only by their start, never by the dynamics. So this is a real freeze, not noise.

(4) Intended or documented: the _check_basis docstring lists the classes it tests: uniform charges, Z_p remnants, and per-site-weighted products prod_k u_k. The first sentence of _check_weighted also scopes "exactly" to symmetries of the form prod_k u_k. So the claim that 88218579's docstring contradicts this is weak: inside its stated class the docstring is right. What the bug does contradict is the public promise in docs/guide/finite-temperature.md:181, "raises if the samples cannot leave one sector of a charge or a parity that H conserves", since N_uu is a conserved charge. Nothing in .claude/rules/thermal.md, docs/audit_2026_12_06_hole_hunt.md, docs/audit_2026_12_06b_hole_hunt.md, the known_issue files or ROADMAP.md mentions kinetic constraints, fragmentation, PXP or blockade. So it is not a listed duplicate and not documented as a limit.

(5) Size and exposure: it needs a non-default basis made only of commuting (diagonal) names, plus a constrained Hamiltonian such as a Rydberg-blockade or PXP chain, a realistic model. This is the same exposure class as the 06b weighted-charge finding, which the record kept at MEDIUM. Since the bug is pre-existing, LOW would also be defensible. I did not verify the hunter's fuzz counts (103 frozen spin models, and 1997 of 3882 on bosons). The boson number may mix in a separate mechanism: fragments from the finite local occupation cutoff, which a lattice test cannot see. It should not be quoted without its own check.

Reviewer's run:

```
Master e4290ae9 (d22, pxp.py unchanged): guard verdict for ('Sz',) is accept, oracle 21 components. python seeds 1 to 3 give [[1.0,0.0],[-0.305,0.0]], [[0.0,0.0],[-1.9558,0.0416]], [[0.0,0.0],[-1.9032,0.0489]]. v3 seeds 1 to 3 give [[1.0,0.0],[0.6,0.0]], [[0.0,0.0],[-0.7946,0.0314]], [[0.0,0.0],[-1.8841,0.0576]]. Tree 9ce6153e, python: identical. My own numpy check (frag.py): ||[H,Nuu]|| = 0.0, 21 fragments, exact <H>=-1.6748 and <O>=0.0579. The largest fragment (dim 21, Nuu=0) has <H>=-1.9591 and <O>=0. A 1-dim fragment with H=0.6 and O=1 matches v3 seed 1. Default basis ("Sz","Sx"), 60 samples: python [[0.1115,0.0353],[-1.6793,0.0769]] and [[0.0922,0.0322],[-1.7249,0.0708]]; v3 [[0.0641,0.0238],[-1.735,0.0709]] and [[0.0422,0.0169],[-1.7839,0.0691]], all consistent with exact.
```

**Suggested fix** (hunter): Either state the limit in the _check_weighted docstring, the guide and thermal.md (the guard covers products of one-site phases, not kinetic constraints or fragmentation), or add a cheap constraint detector. When the basis names all commute on each site (one diagonal family), look for a piece of H whose off-diagonal block, in the class basis, depends on the class of a spectator site in its support. That is a conditional move. Then warn or refuse, naming basis_ops=("Sz","Sx").

Other defects the reviewer met:

- Unverified: the hunter's boson fuzz (1997 of 3882 accepted models frozen) may come from a second mechanism. A finite occupation cutoff makes boundary fragments (a move needs room in the local space), which the lattice test cannot see by construction. It is worth a separate probe on a Bose-Hubbard chain with a small nmax and a non-default ('N',) basis, once a basis with an off-diagonal Hermitian boson name exists.

### 2. CVMimag ignores the truncation certificate of its own inputs. With cvm_maxm=3 on a 10-site XXZ chain it returns a curve 0.66 of the peak off ED. Its inputs carry estimated_error=14.4, and neither the spread nor the new bias warns.

severity **MEDIUM** &middot; NARROWED &middot; lens `cvmimag-bias` &middot; id `cvmimag-1` &middot; introduced by: Pre-existing: identical output at 9ce6153e. The bias certificate of 15d43473/f99f30ca does not close it. It catches m=6 on some v3 runs but not m=2 to 4 at delta=0.2. The guide ('It warns when either is above 10% of the peak... Use CVM_explicit where it warns') implies that a silent CVMimag curve is close.

**Status**: FIXED in `b2e29bd6`. `CVMimag` reads the truncation certificate of its inputs by the rule of `CVM_explicit` (`cvmexplicit.truncated`) and warns naming `cvm_maxm` above `cvm_weight_tol`: on the 10-site XXZ chain `cvm_maxm=4` (0.23 of the peak off ED) and 3 (0.66 off) now warn. Pinned by `tests/test_audit_2026_12_06c_cvmimag.py`.

**Where**: src/dmrgpy/cvm.py, dynamical_correlator_analytic_continuation and _continuation_inputs. _continuation_inputs appends DISCARDED_FACTOR*discarded and the sweep change of each point to rep, but nothing reads them. The only warning is the spread/bias test against CONTINUATION_SPREAD.

The continuation assumes its 40 inputs are solved to CONTINUATION_TOL=1e-10. When cvm_maxm truncates the correction vector, the inputs are biased smoothly and in the same way on both grids. So the fit through the main grid and the fit through both grids agree (bias 0.03 to 0.08), and leaving one point out moves nothing (spread 0.008). The truncated curve then passes both certificates. The sweeps already estimate this truncation per point (estimated_error, up to 14 here), and CVM_explicit warns on the same number, naming cvm_maxm. CVMimag puts it in info and never checks it. This is older than 9ce6153e. The bias certificate of 15d43473 was measured only on untruncated inputs (6 to 8 sites, maxm 64), and it does not close this case.

**Expected**: A warning naming cvm_maxm whenever max estimated_error is far above CONTINUATION_TOL. The untruncated runs sit at 1.2e-10 to 2e-10, so a bound near 1e-8 separates the two regimes. CVM_explicit on the same chain at cvm_maxm=3 warns ('the estimated relative error of the weight from the bond dimension...'). ED reference: exact Lehmann sum, mode='ED' submode='ED'.

Repro:

```bash
<scratch>/d22run.sh hunt3 <scratch>/hunt3/cvmimag-bias/p10.py   (and hunt2 for 9ce6153e; p6.py for v3 + CVM_explicit)
```

```python
(script not kept: import)
```

Observed:

```
python, e4290ae9 (p10_new.out):
C python xxz10 Jz=2 Sz0 d=0.2 cvm_maxm=3 err=0.661 spread=0.00754 bias=0.03772299631037395 max_est_err=14.4 warned=0
C python xxz10 Jz=2 Sz0 d=0.2 cvm_maxm=None err=0.158 spread=0.0163 bias=0.13740971696817408 max_est_err=1.99e-10 warned=1
Same numbers at 9ce6153e (p10_old.out): cvm_maxm=3 err=0.661 spread=0.00754 max_est_err=14.4 warned=0.
v3, e4290ae9 (p6_new.out, same chain):
CVMimag      m=3    err=0.661 spread=0.0118 bias=0.0302 max_estimated_error=14.42 warnings=[]
CVMimag      m=6    err=0.236 spread=0.0645 bias=0.314 max_estimated_error=0.0516 warnings=['CVMimag: the analytic continuation is ill conditioned here...']
CVM_explicit m=3    err=0.725 max_estimated_error=33.2 warnings=['CVM_explicit: the estimated relative error of the weight from the bond dimension of the co...', 'CVM_explicit: the weight still changed by 1.2 ...']
Other v3 runs at delta=0.2 (p4/p5, 10 sites, Jz=2, Sz0), all silent: cvm_maxm=2 err=0.887 bias=0.081 est=30; m=3 err=0.66 bias=0.064 est=14; m=4 err=0.227 bias=0.045 est=0.56; m=6 err=0.198 bias=0.045 est=0.052. In another run m=6 warned with bias 0.31, because v3 varies from run to run. TFIM hx=1.5, 10 sites, (Sz5,Sz5), delta=0.1, cvm_maxm=2: err=0.311, bias=0.064, est=0.0087, silent. Size: 0.2 to 0.89 of the peak, with no CVMimag warning. One limit: on 16 sites at maxm=16 (cvm_maxm=None) the truncation was mild (est 4.75e-5) and the call warned (err 0.19, bias 0.139). So the cases I demonstrated are cvm_maxm set below what the correction vector needs.
```

**Reviewer (NARROWED)**: submode="CVMimag" never reads the truncation certificate of its own inputs (rep["estimated_error"], 100 times the discarded weight of the sweeps), and truncation of the correction vector switches its bias certificate off. When cvm_maxm is set explicitly below what the correction vector needs, the 20+20 inputs are biased smoothly and the same way on both grids. Bias and spread then fall below 0.1, and the call returns a curve further from ED than the untruncated one, with no warning. On a 10-site XXZ chain (Jz=2, (Sz0,Sz0), delta=0.2, "python"), the untruncated call is 0.15 to 0.16 of the peak off and warns (bias 0.135 to 0.195). At cvm_maxm=4 it is 0.23 off and silent (est 0.56). At cvm_maxm=3 it is 0.66 off and silent (est 14.4). Three seeds give the same digits. CVM_explicit on the same chain at the same cvm_maxm warns, naming cvm_maxm. The trigger is an explicit cvm_maxm that is too small. With the default (cvm_maxm=None following a small chain maxm), the ground-state warning and the CVMimag certificate fired in 5 of 6 runs. The error that truncation adds above the floor of the continuation is about 0.07 (m=4) to 0.5 (m=3) of the peak. The 0.89 at m=2 and the v3 numbers are the candidate's own, and I did not re-run them. The behaviour is pre-existing: the candidate's p10_old.out at 9ce6153e matches, and I did not re-run it.

I re-ran the repro on d22 hunt3 (e4290ae9) as r1.py, over seeds 2, 5 and 11 and cvm_maxm 3, 4, 8 and None. E0 of DMRG matches ED to 6e-12, and the change between sweeps is about 3e-12 at every point. So the sweeps are converged at the truncated bond dimension, the reference is right, and the seed does not matter: "python" gives the same digits on every seed.

Refutation attempts:
(1) Intended or documented: no. The 06b fix of the bias certificate was measured on 6 to 8 sites with untruncated inputs, and the 06 record says "maxm=40 truncates nothing". The cvm_maxm item of the guide names only "CVM and CVM_explicit", so a CVMimag user is never told that cvm_maxm truncates the inputs. The docstring states that cvm_maxm is used and that estimated_error is returned in info, but nothing reads it. The package principle "an uncertified result is returned and warned" applies, and CVM_explicit warns on this same number.
(2) Already recorded: I grepped both 2026-12-06 records for cvm_maxm and truncat next to CVMimag and found no truncated-input entry. The left-open item at line 3153 is 10 sites at delta=0.05 with converged inputs, which is another case.
(3) Smaller than claimed: yes, in part. The "0.2 to 0.89" of the candidate includes runs whose error sits at the untruncated floor at delta=0.2 (0.15 to 0.16). Only the excess above that floor comes from truncation: about 0.07 at m=4 and 0.5 at m=3. At m=8 (est 1.4e-3) the error is near the floor and the call warned on 2 of 3 seeds.
(4) Realistic trigger: r2.py lets cvm_maxm follow a small chain maxm (4, 6 or 10) on "python" and v3. In that case the ground-state convergence warning fires, and CVMimag warned in 5 of 6 runs. So the hole needs an explicit cvm_maxm below what the correction vector needs, which a user might set to save time on a long chain.

On the fix: the 1e-8 threshold the candidate suggests would also flag m=8, where the curve is already at the floor. Reusing the CVM_explicit rule (est above cvm_weight_tol=1e-2) flags m=3 (14.4) and m=4 (0.56) and leaves m=8 (1.4e-3) alone, which matches the backend's existing convention. Severity stays MEDIUM: the 0.66 curve is silent while CVM_explicit warns on the same input.

Reviewer's run:

```
r1.py on d22 hunt3 (e4290ae9), "python", 10-site XXZ Jz=2, (Sz0,Sz0), delta=0.2:
E0 dmrg-ed 6.3655747339907975e-12
2 3 err=0.661 spread=0.00754 bias=0.0377 max_est=14.4 max_change=2.76e-12 []
2 4 err=0.231 spread=0.00926 bias=0.0495 max_est=0.559 max_change=3.46e-12 []
2 8 err=0.196 spread=0.0792 bias=0.0746 max_est=0.00139 max_change=2.72e-12 []
2 None err=0.158 spread=0.0163 bias=0.137 max_est=1.99e-10 max_change=1.33e-12 ['CVMimag: the analytic continuation is ill conditio']
5 3 err=0.66 spread=0.013 bias=0.0296 max_est=14.4 []
5 4 err=0.228 spread=0.0139 bias=0.0486 max_est=0.559 []
5 8 err=0.22 bias=0.1 max_est=0.00139 [warned]
5 None err=0.163 bias=0.135 [warned]
11 3 err=0.661 bias=0.0305 max_est=14.4 []
11 4 err=0.23 bias=0.0449 max_est=0.559 []
11 8 err=0.233 bias=0.14 [warned]
11 None err=0.153 bias=0.195 [warned]
r2.py, default cvm_maxm=None following a small chain maxm (CVMimag err / bias / max_est, warned?):
python maxm=4: 0.133 / 0.485 / 0.233, warned (with the GS-not-converged warning)
python maxm=6: 0.237 / 1.2 / 0.0453, warned
python maxm=10: 0.133 / 6.1 / 3.8e-4, warned
v3 maxm=4: 0.187 / 0.068 / 0.233, warned on spread
v3 maxm=6: 0.231 / 0.195 / 0.0454, warned
v3 maxm=10: 0.135 / 0.0144 / 3.8e-4, SILENT. The error is at the untruncated floor here, so truncation does not drive it (see new_candidates).
CVM_explicit warned naming cvm_maxm in all six runs.
```

**Suggested fix** (hunter): In dynamical_correlator_analytic_continuation, read rep['estimated_error'] (and rep['change']) after the solves. Warn, naming cvm_maxm (and inverse_nsweeps), when the largest is above about 1e-8 (CONTINUATION_TOL times 100), as CVM_explicit does. Expose it as a third certificate in info.

Other defects the reviewer met:

- Lead (one v3 run, which varies from run to run): the CVMimag bias certificate misses at 10 sites, delta=0.2. XXZ Jz=2, (Sz0,Sz0), v3, maxm=10, cvm_maxm=None: the curve is 0.135 of the peak off ED with bias 0.0144 and spread 0.096, and there is no warning. Its est is 3.8e-4, so truncation does not drive it. This is outside the 06b calibration sample (6 to 8 sites, delta 0.05 and 0.1). Script: review_cvmimag-bias_0/r2.py. It needs several v3 runs before it is a candidate.
- Doc gap: the cvm_maxm item of docs/guide/correlator-methods.md names only 'CVM and CVM_explicit', but CVMimag also solves its inputs at correction_vector_maxm(self), so cvm_maxm truncates them.

### 3. A degenerate basis name on a Z3/Z4 clock chain is accepted while frozen in Z3: Potts with basis_ops=("Proj0",) gives <Prod Tau + h.c.> = -1 or 2 at stderr 0 against an exact 0.2910

severity **LOW** &middot; CONFIRMED &middot; lens `metts-lattice` &middot; id `metts-2` &middot; introduced by: older (the 9ce6153e tree gives identical output). 88218579 put degenerate names through _classes but did not cover this case.

**Status**: FIXED in `0fb40b76`. `_collapse_classes` labels the states the sampler collapses onto, one class per eigenvector, so the projector names of a clock chain (Proj0, Proj1, Proj2 and pairs) are refused by the Z3 (Z4: Z2) charge. Pinned by `tests/test_audit_2026_12_06c_metts.py`.

**Where**: src/dmrgpy/vevtk/mettsvev.py:344-354 (_classes merges the eigenvectors of one eigenvalue into one class) and :576-585 (the charges list: a Parafermionic_Chain has no sector charge, since get_sector_charge_operators raises)

The collapse uses the eigenvectors np.linalg.eigh picks for each name. For Proj0 = diag(1,0,0), these are the number states |0>,|1>,|2>, so the samples are number states. The guard instead treats Proj0 by its distinct eigenvalues: classes {|0>} and {|1>,|2>}. The Z3 charge exp(2 pi i sum N/3), which the Potts chain conserves, is not a function of those classes. Both the uniform test and _check_weighted see a full lattice and accept. On spin and boson chains the sector charge (2Sz, Nb), with its own nondegenerate classes, catches every diagonal symmetry, so this miss is only reachable where no sector charge exists. On a Z3 site every Hermitian table name (N, Proj0, Proj1, Proj2) is diagonal, and only ("N",) is refused.

**Expected**: Refusal, as for basis_ops=("N",) on the same chain, which the guard refuses with the Z3 message. Exact thermal values at T=0.5 for Parafermionic_Chain(4, Z=3), H = -sum (Sig_i SigDag_{i+1} + h.c.) - 0.6 sum (Tau_i + TauDag_i): <H> = -6.8268, <Prod Tau + Prod TauDag> = 0.2910, by dense diagonalization with E0 = -6.999555 matching ED. Oracle: 3 components for ("Proj0",), ("Proj1",) and ("N",).

Repro:

```bash
d22run.sh hunt3 zn.py python 3 ; d22run.sh hunt2 zn.py
```

```python
import numpy as np, warnings, io, contextlib, time, sys
from scipy.sparse.csgraph import connected_components
from dmrgpy import parafermionchain
from dmrgpy.vevtk.mettsvev import _check_basis, _site_types
warnings.simplefilter("ignore")
T = 0.5; n = 4; f = 0.6
def build(v):
    sc = parafermionchain.Parafermionic_Chain(n, Z=3, itensor_version=v, maxm=32, nsweeps=6, cutoff=1e-12)
    h = 0
    for i in range(n-1): h = h - (sc.Sig[i]*sc.Sigd[i+1] + sc.Sigd[i]*sc.Sig[i+1])
    for i in range(n): h = h - f*(sc.Tau[i] + sc.Taud[i])
    sc.set_hamiltonian(h)
    P = sc.Tau[0]; Pd = sc.Taud[0]
    for i in range(1, n): P = P*sc.Tau[i]; Pd = Pd*sc.Taud[i]
    return sc, h, P + Pd
def dense(sc, MO):
    types = _site_types(sc)
    D = int(np.prod([t.dim for t in types]))
    out = np.zeros((D, D), dtype=complex)
    for term in MO.op:
        c = term[0]; M = np.eye(D, dtype=complex)
        for (name, k) in term[1:]:
            if name == "Id": continue
            mats = [np.eye(t.dim) for t in types]
            mats[k] = np.asarray(types[k].matrix(name), dtype=complex).T
            F = np.ones((1, 1))
            for m in mats: F = np.kron(F, m)
            M = M @ F
        out += c*M
    return out
def components(sc, H, names):
    types = _site_types(sc)
    Ps = []
    for nm in names:
        B = np.ones((1, 1))
        for t in types:
            w, V = np.linalg.eigh(np.asarray(t.matrix(nm), dtype=complex).T)
            B = np.kron(B, V)
        Hb = np.abs(B.conj().T @ H @ B) > 1e-10*np.abs(H).max()
        nc, lab = connected_components(Hb, directed=False)
        Ps.append([(B[:, lab == r]) for r in range(nc)])
    nodes = [(a, r) for a in range(len(Ps)) for r in range(len(Ps[a]))]
    A = np.zeros((len(nodes), len(nodes)), dtype=bool)
    for x, (a, r) in enumerate(nodes):
        for y, (b, s) in enumerate(nodes):
            if a == b: A[x, y] = (r == s)
            else: A[x, y] = np.linalg.norm(Ps[a][r].conj().T @ Ps[b][s]) > 1e-8
    return [len(p) for p in Ps], connected_components(A, directed=False)[0]
sc, h, obs = build("python")
H = dense(sc, h)
print("hermitian", np.abs(H - H.conj().T).max())
w, V = np.linalg.eigh(H)
sc2, _, _ = build("python"); sc2.mode = "ED"
with contextlib.redirect_stdout(io.StringIO()):
    e0 = sc2.gs_energy()
print("my dense e0 %.6f  ED gs_energy %.6f" % (w[0], e0))
rho = V @ np.diag(np.exp(-(w-w[0])/T)) @ V.conj().T; rho /= np.trace(rho)
print("exact thermal <H>=%.4f <Q+Q^dag>=%.4f" % (np.trace(rho@H).real, np.trace(rho@dense(sc, obs)).real))
for t in _site_types(sc)[:1]:
    for nm in ["Proj0", "N"]:
        ww, VV = np.linalg.eigh(np.asarray(t.matrix(nm), dtype=complex).T)
        print(nm, "eigvals", np.round(ww, 3), "eigvecs\n", np.round(VV, 3))
for b in [("Proj0",), ("N",), ("Proj1",)]:
    try:
        with contextlib.redirect_stdout(io.StringIO()): _check_basis(sc, b)
        g = "accept"
    except ValueError as e: g = "REFUSE " + str(e)[:120]
    print(b, "guard:", g, "oracle:", components(sc, H, b))
for v in sys.argv[1:] or ["python"]:
    v = v if v == "python" else int(v)
    for seed in [1, 2, 3]:
        sc, h, obs = build(v)
        t = time.time()
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                r = sc.metts_vev([obs, h], T, nsamples=30, nwarmup=5, basis_ops=("Proj0",), seed=seed)
            print(v, "seed", seed, "metts [Q+Qd,stderr],[H,stderr]", np.round(np.real(r), 4).tolist(), "t=%.0f" % (time.time()-t), flush=True)
        except Exception as e: print(v, "seed", seed, "ERR", repr(e)[:200])
```

Observed:

```
hermitian 0.0
my dense e0 -6.999555  ED gs_energy -6.999555
exact thermal <H>=-6.8268 <Q+Q^dag>=0.2910
Proj0 eigvals [0. 0. 1.] eigvecs (unit vectors)
('Proj0',) guard: accept oracle: ([3], 3)
('N',) guard: REFUSE metts_vev: H conserves the Z3 symmetry exp(2 pi i Q/3), with Q sum_i N_i ... oracle: ([3], 3)
('Proj1',) guard: accept oracle: ([3], 3)
python seed 1 metts [Q+Qd,stderr],[H,stderr] [[-1.0, 0.0], [-6.736, 0.0058]] t=4
python seed 2 metts [Q+Qd,stderr],[H,stderr] [[2.0, 0.0], [-6.9652, 0.0092]] t=3
python seed 3 metts [Q+Qd,stderr],[H,stderr] [[2.0, 0.0], [-6.9617, 0.0058]] t=3
3 seed 1 metts [Q+Qd,stderr],[H,stderr] [[-1.0, 0.0], [-6.7242, 0.0077]] t=2
3 seed 2 metts [Q+Qd,stderr],[H,stderr] [[-1.0, 0.0], [-6.7237, 0.0093]] t=2
3 seed 3 metts [Q+Qd,stderr],[H,stderr] [[2.0, 0.0], [-6.9528, 0.0105]] t=2
Size: <H> is off by 0.09 to 0.14, which is 10 to 16 times its reported stderr, and the Z3 observable sits at +-1 sector values with stderr 0. The 9ce6153e tree prints the same verdicts and numbers. In the clock fuzz, every frozen accept had a Proj_k basis or a constraint.
```

**Reviewer (CONFIRMED)**: On a Parafermionic_Chain (Z=3 and Z=4), the METTS guard accepts collapse bases made of the degenerate projector names: ("Proj0",), ("Proj1",), ("Proj2",) and also ("Proj0","Proj1"). The sampler collapses onto number states, so the Markov chain stays frozen in one sector of the conserved Z_Z charge exp(2 pi i sum N/Z). The same chain refuses ("N",). On the 4-site Z3 Potts chain at T=0.5, <Prod Tau + h.c.> comes out as 2 or -1 at stderr 0, against an exact 0.2910. <H> comes out as -6.724 to -6.965 at stderr 0.006 to 0.009, against an exact -6.8268, so it is off by 0.10 to 0.14, which is 10 to 16 stderr. Each seed reproduces, within its stderr, the thermal values restricted to one sector: q=0 gives <H> -6.9584 and <Q+Qd> 2, q=1,2 give -6.7273 and -1. This holds on "python" and v3. LOW: it needs a parafermion chain and a non-default basis. Still, every Hermitian table name of a Z_N site is diagonal, so every table basis there is frozen, and the guide promises a refusal.

I re-ran the hunter's zn.py on d22 against e4290ae9. The output matches theirs line for line: the dense E0 equals ED's -6.999555, the guard accepts Proj0 and Proj1 and refuses N, and the exact oracle gives 3 components for each name. "python" seeds 1 to 3 give [-1,-6.736], [2,-6.965], [2,-6.962], and v3 seeds 1 and 2 give [-1,-6.724], [-1,-6.724]. The v3 seed 3 line was not in the captured output, and the five lines I have are enough.

Then I tried to refute the claim.
(1) Noise or an unconverged probe. ext.py splits the exact thermal state by the Z3 sector q = sum N mod 3. H has no elements between sectors (0.0). Sector q=0 gives <H>=-6.9584 and <Q+Qd>=2.0000, and sectors q=1 and 2 give -6.7273 and -1.0000. Every METTS seed sits on one of these sector values within its stderr. So the run is a frozen chain, not noise and not truncation.
(2) Wrong reference. The site tables show Tau = diag(1, w, w^2), N = diag(0,1,2), Sig the cyclic shift and Proj0 = diag(1,0,0). So Prod Tau = exp(2 pi i sum N/3) is exactly the conserved charge, and the observable is a sector label. The thermal reference 0.2910 is right.
(3) Intended or documented. In docs/guide/finite-temperature.md, lines 180 to 182 promise that METTS "raises if the samples cannot leave one sector of a charge or a parity that H conserves". The docstring of _check_basis says that the weighted test covers symmetries u_k that are "a function of the eigenvalue of q_k". That is exactly the gap here: exp(2 pi i N/3) is not a function of the eigenvalue of Proj0, while the samples are eigenvectors that eigh picks inside the degenerate class. Neither audit record of 2026-12-06 lists the degenerate-class case. Record 06b finding 3 (metts-1, fixed in 88218579, which is in range) is the same class, and this case escapes that fix.
(4) Smaller than claimed. No, it is wider. ext.py also shows that ("Proj2",) and ("Proj0","Proj1") are accepted at Z=3, and that ("Proj0",), ("Proj1",), ("Proj2",) and ("Proj0","Proj1") are accepted at Z=4. In every case H keeps sum N mod Z, and the collapse basis is number states. At Z=4 the guard refuses ("N",) by the Z2 subgroup.

I did not re-run the 9ce6153e tree. The claim that the bug is older rests on the hunter's run, and it is consistent with the code: the classes come from distinct eigenvalues in both trees.

Reviewer's run:

```
Re-run of zn.py on hunt3 (e4290ae9):
hermitian 0.0
my dense e0 -6.999555  ED gs_energy -6.999555
exact thermal <H>=-6.8268 <Q+Q^dag>=0.2910
('Proj0',) guard: accept oracle: ([3], 3)
('N',) guard: REFUSE metts_vev: H conserves the Z3 symmetry exp(2 pi i Q/3), ... oracle: ([3], 3)
('Proj1',) guard: accept oracle: ([3], 3)
python seed 1 metts [[-1.0, 0.0], [-6.736, 0.0058]]
python seed 2 metts [[2.0, 0.0], [-6.9652, 0.0092]]
python seed 3 metts [[2.0, 0.0], [-6.9617, 0.0058]]
3 seed 1 metts [[-1.0, 0.0], [-6.7242, 0.0077]]
3 seed 2 metts [[-1.0, 0.0], [-6.7237, 0.0093]]
ext.py (hunt3):
Sig [[0,0,1],[1,0,0],[0,1,0]]  Tau diag(1, -0.5+0.866j, -0.5-0.866j)  N diag(0,1,2)  Proj0 diag(1,0,0)
H couples sectors: 0.0
sector q=0 <H>=-6.9584 <Q+Qd>=2.0000
sector q=1 <H>=-6.7273 <Q+Qd>=-1.0000
sector q=2 <H>=-6.7273 <Q+Qd>=-1.0000
Z 3 ('Proj0',) accept / ('Proj1',) accept / ('Proj2',) accept / ('Proj0','Proj1') accept / ('N',) REFUSE (Z3)
Z 4 ('Proj0',) accept / ('Proj1',) accept / ('Proj2',) accept / ('Proj0','Proj1') accept / ('N',) REFUSE (parity exp(i pi Q))
```

**Suggested fix** (hunter): For a basis name, define the classes by the collapse basis itself: each eigh eigenvector is its own class, or the classes are the joint eigenbasis of the commuting names. Then a function of the actual sample labels is tested. Alternatively, on a Parafermionic_Chain, add sum N mod Z as a charge of the guard.

Other defects the reviewer met:

- The guard tests each basis name's classes separately: ('Proj0','Proj1') on a Z3 or Z4 parafermion chain is accepted although the joint eigenbasis is number states and the chain is frozen in sum N mod Z. A fix that keeps per-name classes but splits degenerate classes by the eigh vectors would still need the joint basis of commuting names.
- On a Parafermionic_Chain every Hermitian table name is diagonal in N, so no table basis can sample a Z_N-symmetric H. The guide could say that METTS is not for parafermion chains with a conserved Z_N, as it already says for fermion parity and boson pair terms.

### 4. CVMimag on a degenerate es grid (one point, or all values equal) returns NaN and reports spread=0 and bias=0, with no CVMimag warning

severity **LOW** &middot; CONFIRMED &middot; lens `cvmimag-bias` &middot; id `cvmimag-2` &middot; introduced by: Pre-existing (identical at 9ce6153e). The new certificate inherits the 'peak>0.0' guard and reports bias=0.0 on a NaN curve.

**Status**: FIXED in `b2e29bd6`. An `es` of zero width raises ValueError before the ground state, and a non-finite curve reads NaN in both certificates and warns. Pinned by `tests/test_audit_2026_12_06c_cvmimag.py`.

**Where**: src/dmrgpy/cvm.py, dynamical_correlator_analytic_continuation: xr = np.linspace(min(es),max(es),20) gives 20 identical points on both grids. The Thiele coefficients in padetk/bruteforcepade.py divide by zs[i]-zs[p-1]=0. peak = np.max(np.abs(out)) is NaN, so 'if peak>0.0' is False, spread and bias stay 0.0, and the warning test passes.

With es of zero width, the main grid and the second grid are each 20 copies of one complex point. The Pade fit is 0/0, so the curve is NaN. The certificate guard compares peak>0.0, which is False for NaN, so the certificate reads as clean (0, 0). The only signals are hundreds of numpy 'divide by zero'/'invalid value' RuntimeWarnings, which do not name the cause.

**Expected**: Refuse es with max(es)==min(es) (ValueError, as es.size==0 already does), or report NaN certificates and warn. ED gives 0.2255 at w=1.0 for (Sz0,Sz0) on the 6-site Heisenberg chain at delta=0.1.

Repro:

```bash
<scratch>/d22run.sh hunt3 <scratch>/hunt3/cvmimag-bias/p7.py
```

```python
(script not kept: import)
```

Observed:

```
e4290ae9:
es=[1.] CVMimag=[nan+0.j] ED=[0.2255+0.j] spread=0.0 bias=0.0  (398 'divide by zero', 4390 'invalid value' numpy warnings, no CVMimag warning)
es=[1. 1. 1. 1. 1.] CVMimag=[nan ...] ED=[0.2255 ...] spread=0.0 bias=0.0
es=[1. 1.] (1+1e-9) CVMimag=[0.0196 0.0196] ED=[0.2255 0.2255] spread=0.0063 bias=4.56 -> the CVMimag warning fires
9ce6153e: the same NaN with spread=0.0, and the near-degenerate grid is silent (spread 0.0063, no bias). So the new bias catches the near-degenerate case and misses only the exactly degenerate one.
```

**Reviewer (CONFIRMED)**: CVMimag with an es grid of zero width (one point, or all values equal) returns a NaN curve with info spread=0.0 and bias=0.0 and no CVMimag warning. ED and CVM_explicit give 0.2255 at w=1.0 for (Sz0,Sz0) on the 6-site Heisenberg chain at delta=0.1. The bug was already there at 9ce6153e (NaN, spread 0.0). The new bias certificate inherits the `peak>0.0` guard, which is False for a NaN peak, so it also reads 0.0. Severity LOW: the curve is NaN, not a plausible number, and numpy prints hundreds of divide-by-zero and invalid-value warnings. Only the certificate is silently wrong.

I ran my own probe (review_cvmimag-bias_1/r1.py) on d22 on both trees. It counts the warnings by category and adds a 3-point control and a CVM_explicit control.

Ways I tried to refute it:
(1) Unconverged run or random-start noise. This does not apply. The NaN is exact 0/0 in the Thiele coefficients. `xr = np.linspace(min(es), max(es), 20)` gives 20 identical points, and padetk divides by zs[i]-zs[p-1]=0. It does not depend on the seed or on the sweeps.
(2) Wrong reference. ED submode="ED" and CVM_explicit on "python" both give 0.2255 at w=1.0, so a single-frequency es is a valid input that the other submodes answer correctly.
(3) Intended or documented. It is not. The docstring and docs/guide/correlator-methods.md say the grid spans the range of es, but nothing says a zero-width es is refused or gives NaN. The function already raises ValueError for es.size==0, so the degenerate case was simply missed. Neither 2026-12-06 audit record lists it.
(4) Smaller than claimed. The curve is NaN rather than a plausible wrong number, and numpy floods the output with RuntimeWarnings (398 divide by zero, 5089 to 6849 invalid value), so a user sees something is off. The silent part is the certificate: info reports spread=0.0 and bias=0.0, the values of a perfectly clean fit, and the CVMimag warning does not fire. The candidate states this correctly, so I keep it at LOW and do not narrow it further.

Regression check: on 9ce6153e it is the same NaN with spread=0.0 (no bias key) and no CVMimag warning. It is pre-existing, and the new commit extends the same blind guard to the new bias certificate. On the nearly degenerate grid [1, 1+1e-9] the result is 0.0196 against 0.2255. The old tree was silent there (spread 0.0063). The new tree warns there (bias 4.56), so the new commits improved that case.

Reviewer's run:

```
e4290ae9 (hunt3):
es=[1.] CVMimag=[nan+0.j] ED=[0.2255+0.j] spread=0.0 bias=0.0 warns={'RuntimeWarning:divide by zero encountered in ': 398, 'RuntimeWarning:invalid value encountered in s': 5089}
es=[1. 1. 1. 1. 1.] CVMimag=[nan+0.j x5] ED=[0.2255+0.j x5] spread=0.0 bias=0.0 warns={'RuntimeWarning:divide by zero encountered in ': 398, 'RuntimeWarning:invalid value encountered in s': 6849}
es=[1. 1.] (1+1e-9) CVMimag=[0.0196 0.0196] ED=[0.2255 0.2255] spread=0.00635 bias=4.558 warns={'RuntimeWarning:CVMimag': 1}
es=[0.9 1. 1.1] CVMimag=[0.0961 0.1695 0.2897] ED=[0.1029 0.2255 0.3095] spread=0.547 bias=0.226 warns={'RuntimeWarning:CVMimag': 1}
CVM_explicit at es=[1.0]: [0.2255+0.j]
9ce6153e (hunt2):
es=[1.] CVMimag=[nan+0.j] spread=0.0 bias=None (379 divide by zero, 4257 invalid value, no CVMimag warning)
es=[1.]*5 NaN, spread=0.0, no CVMimag warning
es=[1, 1+1e-9] CVMimag=[0.0196 0.0196] spread=0.00635 warns={} (silent on the old tree)
es=[0.9,1,1.1] CVMimag warning fires, same numbers.
```

**Suggested fix** (hunter): Raise ValueError when np.ptp(es)==0. Alternatively, test 'not np.isfinite(peak)' and report NaN certificates with a warning.

Other defects the reviewer met:

- The fix should test np.isfinite(peak) as well as ptp(es)==0. Any NaN or inf in the Pade output (for example a pole of the fit exactly on a w point) passes the same 'peak>0.0' guard as a clean fit with spread=bias=0. Not probed beyond the zero-width grid.

### 5. One term on a support above 256 states sends the METTS guard back to the MPO witness: 318 s at 30 all-pairs spins 1/2, 82 s at 100 nearest-neighbour spins, 0.1 s without it

severity **LOW** &middot; NARROWED &middot; lens `metts-lattice` &middot; id `metts-3` &middot; introduced by: older: 442be413 (proven flag) and 8c63bb968 (the witness), both before 9ce6153e

**Status**: FIXED in `0fb40b76` to `5a96b30c`. A term on a support above 256 states is split sparsely into traceless products, so the exact verdict holds without the random witness unless two products on one large support can cancel: 0.08 s against 15.7 s at 20 all-pairs spins, 0.15 s against 318 s at 30. Pinned by `tests/test_audit_2026_12_06c_metts.py`.

**Where**: src/dmrgpy/vevtk/mettsvev.py:614-629 (when a group sits on a support above _DENSE_SUPPORT=256, _shift_gcd returns proven=False, and the loop builds C = H*Q - Q*H and applies it to MB.random_state())

_shift_gcd returns exact=False as soon as any group goes to `large`. The charge then falls through to the old random-witness test, which applies the MPO of the commutator of H with Q to a random MPS. Its cost grows with the number of terms in H and the chain length, which is the cost the exact test was introduced to remove ("killed at 6 GB on 100" in thermal.md). The weighted check of 88218579 handles `large` term by term and adds no cost here.

**Expected**: A guard cost close to that of the same H without the long term (0.04 to 0.13 s), or at least no MPO application. The term-by-term reading of a large group can only add moves, so it never misses a refusal the exact path would make, except for a U(1) whose violations cancel between terms.

Repro:

```bash
d22run.sh hunt3 cost3.py ; d22run.sh hunt2 cost3.py
```

```python
import numpy as np, warnings, io, contextlib, time, sys, resource
from dmrgpy import spinchain
from dmrgpy.vevtk import mettsvev as mv
warnings.simplefilter("ignore")
def rss(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6
def run(spin, n, nbig, basis, allpairs=True):
    sc = spinchain.Spin_Chain([spin]*n, itensor_version="python")
    pairs = [(i, j) for i in range(n) for j in range(i+1, n)] if allpairs else [(i, i+1) for i in range(n-1)]
    h = sum(sc.Sx[i]*sc.Sx[j] for i, j in pairs)
    h = h + sum(0.3*sc.Sz[i] for i in range(n))
    if nbig:
        t = 0.2
        for k in range(nbig): t = t*sc.Sx[k]
        h = h + t
    h = h + 0.4*sc.Sx[n-1]
    sc.set_hamiltonian(h)
    calls = []
    orig = type(sc).random_state
    def rs(self, *a, **k):
        calls.append(time.time()); return orig(self, *a, **k)
    type(sc).random_state = rs
    t = time.time()
    try:
        with contextlib.redirect_stdout(io.StringIO()): mv._check_basis(sc, basis)
        g = "accept"
    except ValueError as e: g = "REFUSE " + str(e)[:150]
    type(sc).random_state = orig
    print(spin, n, "allpairs" if allpairs else "nn", "big=%d" % nbig, basis, "guard", g, "t=%.2f s" % (time.time()-t),
          "witness drawn" if calls else "no witness", "maxrss %.2f GB" % rss(), flush=True)

import sys
for n, ap in [(20, True), (30, True), (100, False)]:
    run("S=1/2", n, 9, ("Sz",), allpairs=ap)
    run("S=1/2", n, 0, ("Sz",), allpairs=ap)
```

Observed:

```
master:
S=1/2 20 allpairs big=9 ('Sz',) guard accept t=15.71 s witness drawn maxrss 0.55 GB
S=1/2 20 allpairs big=0 ('Sz',) guard accept t=0.04 s no witness
S=1/2 30 allpairs big=9 ('Sz',) guard accept t=317.69 s witness drawn maxrss 1.61 GB
S=1/2 30 allpairs big=0 ('Sz',) guard accept t=0.13 s no witness
S=1/2 100 nn big=9 ('Sz',) guard accept t=82.47 s witness drawn maxrss 2.02 GB
S=1/2 100 nn big=0 ('Sz',) guard accept t=0.08 s no witness
9ce6153e: 15.88 s, 243.24 s and 105.63 s for the same three cases. A first run at 60 all-pairs spins with the 9-site term was killed at the 4 GB cap.
```

**Reviewer (NARROWED)**: On itensor_version="python", a METTS guard call with a basis frozen by a charge (here ("Sz",)) on an H with one term on a support above _DENSE_SUPPORT=256 skips the exact _shift_gcd verdict and runs the random-MPO witness. That costs 15 to 35 s at 20 all-pairs spins 1/2 and 149 s at 100 nearest-neighbour spins 1/2 with a 9-site term. The same H with an 8-site term takes 0.13 to 0.24 s. The verdict is right in every case (accept), so no number is wrong. This is pre-existing: 9ce6153e gives the same cost (31.7 s against 34.9 s at 20 spins under the same load), so it is not a regression of 9ce6153e..e4290ae9. It is much smaller on v3 (1.1 to 1.3 s at 20 spins, 3.4 s at 100 spins) and on spin 1 (0.85 s at 20 spins with a 6-site term, against 0.02 s with a 5-site term). The default basis never reaches this path. It is a cost cliff on python, and it contradicts the claim in .claude/rules/thermal.md that the exact test replaced the witness on chains with no fermion sites.

I re-ran the guard on d22 with my own probe, <scratch>/hunt3/review_metts-lattice_2/rv1.py. I used the candidate's H, an 8-site control right at 256 states, spin 1, v3, and the old tree.

What holds:
- The witness path is taken exactly when a group exceeds 256 states. With 9 sites the guard takes 15 to 35 s at 20 all-pairs spins and 149 s at 100 nn spins. With 8 sites it takes 0.13 to 0.24 s.
- The breakdown at 20 spins is C*wf 5.2 s and (H*Q)*wf 3.75 s. The commutator C has 8988 terms against 214 in H. Building C and calling is_zero take under 0.05 s, so the time is in the MPO applications.

What shrinks or refutes the candidate:
- No wrong number. In every case the witness accepts, which is correct, because 0.4 Sx_{n-1} breaks Sz_tot.
- Not a regression of the commit range. At 20 spins, 9ce6153e gives 31.7 s and e4290ae9 gives 34.9 s under the same load, and the candidate's own numbers agree. The 82 s and 318 s figures depend on load: I measured 149 s at 100 spins where the candidate had 82 s.
- Intended by design. The `not large` flag is documented in the _shift_gcd docstring ("exact is False"). The loop comment says "else the witness below may still find a U(1) the term-by-term count missed". Only the cost is undocumented, and thermal.md overstates that the witness was replaced.
- Python only in practice. v3 takes 1.1 to 1.3 s at 20 spins and 3.4 s at 100 spins. Spin 1 with a 6-site term at 20 spins takes 0.85 s.
- Rare exposure. It needs a non-default frozen basis and a term on 9 or more spins 1/2, 6 or more spins 1, or 4 or more sites of S>=2.
- The suggested fix "accept the term-by-term verdict" is not safe. The terms of a large group are read without the traceless split, so changes can cancel between them or against small pieces. A U(1) that H keeps through such a cancellation would then be missed, and METTS would freeze silently. That is the failure the witness exists to catch.

A safe fix keeps correctness and removes the MPO work, along one of these lines:
- Decompose the large group into traceless pieces through its terms, which is sparse because they are products.
- Run the witness on v3's cheaper apply.
- Run the witness only when the exact pieces leave m == 0.

Reviewer's run:

```
d22, master e4290ae9 (hunt3), python unless marked:
S=1/2 20 allpairs big=9 accept t=21.05 s maxrss 0.54 GB
S=1/2 20 allpairs big=8 accept t=0.22 s maxrss 0.54 GB
S=1/2 20 allpairs big=0 accept t=0.09 s maxrss 0.54 GB
  breakdown big=9: buildC 0.00 is_zero(False) 0.04 random_state 0.06 C*wf 5.19 HQ*wf 3.75 nterms H=214 C=8988
S=1/2 20 allpairs big=9 rerun accept t=15.58 s
S=1/2 100 nn big=9 accept t=149.48 s maxrss 2.01 GB
S=1/2 100 nn big=8 accept t=0.13 s maxrss 2.01 GB
S=1 20 nn big=6 accept t=0.85 s maxrss 2.01 GB
S=1 20 nn big=5 accept t=0.02 s maxrss 2.01 GB
v3 S=1/2 100 nn big=9 accept t=3.42 s maxrss 2.01 GB
Same load, back to back:
9ce6153e (hunt2): S=1/2 20 allpairs big=9 accept t=31.71 s | big=8 t=0.20 s | v3 big=9 t=1.13 s
e4290ae9 (hunt3): S=1/2 20 allpairs big=9 accept t=34.88 s | big=8 t=0.24 s | v3 big=9 t=1.32 s
```

**Suggested fix** (hunter): Do not run the witness when the only inexact part is a `large` group. Either sum the large group on its support when it fits a sparse representation, or accept the term-by-term verdict. A missed U(1) through a cancellation between large terms is far less likely than this cost. The thresholds that trigger it are 9 sites for S=1/2, 6 for S=1 and 4 for S=2 (625 > 256).

Other defects the reviewer met:

- Documentation drift: .claude/rules/thermal.md says that on a chain with no fermion sites the exact _shift_gcd test replaced the random witness. It does not when any group of H sits on a support above _DENSE_SUPPORT=256: _shift_gcd returns exact=False and the witness runs (9-site spin-1/2 term: 15 to 35 s at 20 spins, 149 s at 100 spins on python).
- Fix hazard: the hunter's suggestion to accept the term-by-term verdict for large groups would drop the witness's protection against a U(1) kept through cancellations inside a large group or between a large group and a small piece. Large groups are not split into traceless pieces, so that change could let a frozen METTS basis through silently. Any fix should keep an exact or witness check for that case.

## Refuted


## Left open, and new leads

- The METTS guard can refuse a basis that does mix (0.6 to 1.8% of the connected cases of the fuzz), since its connectivity test is sufficient and not necessary; whether a basis connected only through conditional moves should warn or raise is an author's pick (it warns).
- `CVMimag` does not read the sweep-change certificate of its inputs, and the applyinverse route (a sector, v2, `julia_live`) has no truncation certificate.
- `multioperator._monomial_cache` holds two arrays over every row of the basis per cached operator, about 24 MB per one-site operator at 20 fermionic modes.


## The hunters' leads, not reviewed


### `ed-speed2`

- Memory of multioperator._monomial_cache. Each cached operator keeps two dense arrays over every row of the basis: intp columns and the values, 24 bytes per row for complex values, including the rows with no entry. These live as long as the operator matrix lives. Measured on hunt3 (e4290ae9) with p5_kernel_mem.py: Spinful_Fermionic_Chain(8) in ED (dim 65536), 64 hopping MultiOperators applied to a state, 32 entries cached, 50.3 MB of cache against 29.4 MB for the C and Cdag matrices themselves (ratio 1.7), maxrss 376 MB. Extrapolated to MBFermion's nmax=20 modes (dim about 1e6), the cache adds roughly 24 MB per single-site operator, about 1 GB for C and Cdag on every mode. No number is wrong, so it is not a candidate. It only matters if a 20-mode ED that fitted at 9ce6153e now fails to fit. I did not measure peak RSS on hunt2.
- The docstring of pychainwrapper._pychain_key says that a MultiOperator has no in-place operation. That is not exactly true: MultiOperator.clean(), add_operator() and new_term() mutate self.op. set_hamiltonian stores the object itself, so if a caller mutated chain.hamiltonian in place, get_full_hamiltonian would now return the old matrix. This is not a regression in practice. At 9ce6153e the cached ED object (has_ED_obj) was already stale in the same case, and a grep of src/ and examples/ finds new_term/add_operator only in multioperator.py and mpsjulialive/sector.py (constructor-side). clean() does not change the operator's matrix.
- MBFermion now returns shared cached matrices from get_cd and get_density, which used to be fresh objects. A caller that did an in-place scipy op on them (A *= c mutates .data for csr/csc) would corrupt both the per-site cache and the monomial cache keyed on that object. A grep of src/ (outside the vendored and julia folders) found no such in-place operation on an operator returned by get_operator.

### `leads2`

- kpmextrapolate.extrapolate_moments (src/dmrgpy/algebra/kpmextrapolate.py) refuses complex moments with `np.max(mus0.imag)>1e-4`, not np.max(np.abs(...)). Moments whose imaginary parts are all <= 1e-4 but strongly negative pass the guard, and the next line `mus = mus0.real` drops the imaginary part without a word. Since 9db6194c the ED KPM route reaches this too; before, it ignored the flag. Measured on d22 at e4290ae9 (statsmodels absent): mus = 0.1-0.07j repeated 20 times went on to `ModuleNotFoundError: No module named 'statsmodels'`, past the guard, while conj(mus) gave `NotImplementedError: Moment extrapolation is not implemented for complex moments, max imaginary part 0.07`. I could not show a wrong spectrum. The real AutoReg path cannot run on d22, and on a 6-site chain the complex pair (Sy0,Sx1) has imaginary moments of both signs (max +0.061, min -0.071), so both backends raise there. The bypass needs one-signed imaginary moments, which means weight concentrated near one end of the window. It is pre-existing on DMRG, and not in either 2026-12-06 record.
- warn_unconverged (de3c7075) now goes through warnings.warn(RuntimeWarning, stacklevel=3). Python's default filter shows an identical message only once per location, and the message is fixed for a stored state (same residual and tol). The old print repeated on every reuse, which is what the docstring still promises. Read, not run. This is not a wrong number, and the 2026-12-06 record lists only the print-vs-warn half.
- get_distribution with kpm_extrapolate=True: the DMRG route (kpmdmrg.general_kpm_moments, kpm_moments_wfa_wfb) widens delta and extrapolates, but it does not call require_statsmodels before the moments, so it still pays the whole moment computation and then fails on the import. The ED route (edtk/distribution.py::distribution_kpm) ignores kpm_extrapolate, the same silent ignore that 9db6194c closed for the correlator only. Read, not run. The two distribution routes already differ in scale conventions, so this is low priority.
- edtk/dynamics.py::dynamical_correlator_kpm now reads kpm_extrapolate from the cached ED object. Only Many_Body_Chain.get_dynamical_correlator(mode="ED") pushes it there. A path that calls the cached EDchain's get_dynamical_correlator directly would read a stale value after the user toggles the chain's flag. The same pattern holds for kpm_scale and kpm_n_scale. I found no such direct caller in src; read only.
- excited.sector_dimension duplicates multioperatortk/charge.py::sector_dimension (sectordc uses the latter to cap nex). On the genuinely mixed spin+fermion chain it would miscount an ED-only Sz, because spinless fermion modes add 0. For example, ["1/2","F"] at Sz=0 gives 0, while the true count is 2. d1bed85c only returns None when no site carries the charge. This is unreachable on DMRG today: a sector on such a chain is ED-only, get_excited_states on ED does not use the count, and space_dimension(mode="ED") reads the ED matrix. It is a trap for a future caller. Read, not run.

### `cvmimag-bias`

- The sweep-change certificate rep['change'] (convergence in inverse_nsweeps) is also never read by CVMimag, the same mechanism as candidate 1. A call with inverse_nsweeps=1 probably passes unconverged inputs silently. Not measured.
- False alarm on an exactly zero correlator. (Sz0,Sx1) on a 6-site Heisenberg chain returns max|y| = 2e-13 (python) and 6e-15 (v3), which is correct, yet it warns 'can be off by' 0.94 and 10.2 of the peak. The peak is normalized to noise. At 9ce6153e the spread alone already warned (0.255, 0.846), so this is pre-existing and LOW. A floor on peak relative to the sum rule <GS|AB|GS> or the norm of B|GS> would fix it (p10.py part B).
- The new combined fit at_w(xall, concat(vals,vc)) calls pade.fit, which raises ValueError on any exactly zero value. The np.any guard only skips the fit when every value is zero. If one grid gives exact zeros and the other gives rounding-level values, the new code raises where the old code ran. I did not see this on the zero pair: both backends gave nonzero rounding-level values on both grids.
- The guide and the rule claim the bias 'sees' bad curves. That holds on untruncated inputs, but a truncated correction vector biases both grids alike (candidate 1). The 140-run statistic of 15d43473 covered only maxm=64 at 6 to 8 sites.

### `metts-lattice`

- The ITensor v3 eigensolver may pick different vectors than numpy eigh inside a degenerate eigenspace of a basis name, for example Sx2/Sy2 on spin 1 and spin 2. If it does, one chain is frozen on python and ergodic on v3, and the guard's commutation test cannot be right on both. I did not probe v3's chosen vectors. With numpy, every eigenvector of Sx2/Sy2/Sz2 on S=1 and S=2 is a Z2(Sz) eigenvector, so the sector backstop is consistent on python.
- Bosons with a truncated maxnb fragment easily: in the random fuzz, 1997 of the 3882 accepted boson models were frozen. Many involve an N0 projector times a hopping, or the cutoff itself. Same class as candidate 1, and worth a realistic model check (Bose-Hubbard with a conditional, density-assisted hopping).
- metts_dynamical_correlator shares _check_basis, so candidates 1 and 2 apply to it too. I did not run it.
- The guide (finite-temperature.md:180-201) and thermal.md state the refusal as general for any frozen sector. Whatever the decision on candidate 1, the wording should say products of one-site phases.

## Ruled out by the hunters


### `ed-speed2`

- Matrix-free apply (multioperator.apply_to_vector) against ed.MO2matrix(MO)@v on hunt3 (p1_mfree.py), with random complex vectors. Bosons with maxnb [3,4,2] (A, Adag, N, the N2 projector) max diff 5.7e-17. Z3 parafermions (Sig, SigDag, Tau, H, H*H) at most 1.3e-15 on |ref| 8.0. Mixed_Spin_Fermion_Chain ['1/2','F','1/2','F'], with spin, fermion and Jordan-Wigner products, at most 2.8e-17. Spinless fermions on 7 sites with long-range strings (Cdag0 C6, C5 C2 Cdag0 Cdag6) exactly 0. Mixed S=1/2 and S=1: Sz(S=1) times Sx(S=1/2) exactly 0, and Sx(S=1) correctly falls back. The gather composition val*vb[col], col=cb[col] is F1 F2 ... Fk v in the factor order MO2matrix uses. Inside a sector, State.__mul__ skips the gather because _sector_mask is set.
- Monomial cache lifetime: over five rounds of building an 8-mode Fermionic_Chain ED object, applying 8 hoppings, deleting it and running gc, the cache size stayed at 46, so entries are dropped with their matrix (p1_mfree.py). The weakref check got[0]() is F guards against id reuse.
- Real ARPACK in _deflated_lowest_hermitian. On the FM Heisenberg chain N=12 (dim 4096) with n=16, the real route finds all 16 levels of the 13-fold multiplet and the next ones: max error 4.6e-14 against dense eigvalsh, orthogonality 1.5e-15. The complex route gives 4.6e-14 and 7.0e-15 (p2_real.py). Public route on both trees (p4_trees.py), FM and AF, N=12 plus 0.05*Sz0, with J scaled by 1 and by 1e-3 (the second goes through the hinf<1 recursion): gs_energy is identical to the last digit on hunt2 and hunt3, and get_excited(n=8) error divided by the scale is 1.6e-14 to 4.6e-14 on both trees. The KPM Sz-Sz correlator at N=12 is identical to 10 digits on both trees. The real route needs every stored imaginary part to be exactly zero, so a Hermitian complex H with any nonzero imaginary entry stays complex. A real H with exactly zero imaginary parts that passes the Hermiticity check is symmetric. Lowest_states reaches the real route only after the ishermitian check. Within a degenerate level the choice of vector was already arbitrary with ARPACK.
- Dense real eigh in get_diagonalized_hamiltonian, and the closed thermal kernel, toggled together on hunt3 (p3_dc.py). On 7-site FM and AF Heisenberg chains (both with degenerate ground manifolds), submode='ED' at T=0 and T=0.3 for (Sx0,Sx3) and (Sx0,Sy0): real against complex differ by at most 6.7e-15 on peaks of 0.2 to 0.3. The Lehmann sums at T=0 (dex manifold, equal weights), with an injected state, and at T>0 are traces over whole levels. The KondoSpectrum eigenpairs in edkondo.py are unchanged by these commits.
- Closed thermal kernel alone. The identity 1/(x+i d)-1/(x-i d) = -2i d/(x^2+d^2) holds exactly. With only thermal_closed_kernel flipped, on a 6-site spinless fermion chain with complex hoppings exp(0.7i*i), interactions and T=0.4, for the non-adjoint pair (Cdag0, C2), whose result has an imaginary part up to 0.249: closed against old loop max diff 2.2e-16 on max|y| 0.387 (p5_kernel_mem.py).
- evolution_ABC evolving once when C is A. evolve_and_measure from Sx0|GS> on a 6-site chain with a field along y and a 0.3*Sx0*Sy2 term (complex H), and evolution_ABA with A=Sx0, B=Sz1: identical to 12 digits on hunt2 and hunt3 at steps 1, 10 and 19 (p4_trees.py). The same state is measured twice, so the result is bit-identical by construction.
- Pychain cache (get_pychain keyed by H object, sector dict by value, sites by value). After set_conserved_sector(Sz=0) and clearing it, get_full_hamiltonian shapes go (64,64), then (20,20), then (64,64). Reassigning chain.hamiltonian by attribute to H+0.5*Sz0 changes the returned matrix by 0.25, as it should (p2_real.py). has_ED_obj=False appears only in __init__, restart() and set_hamiltonian(restart=False), and the latter two also drop pychain_object. deepcopy sets pychain_object to None. get_ED_obj uses build_pychain, so it is a different object from the cache. get_full_hamiltonian returns a copy of the cached matrix.
- lowest_eigenvalues dense branch: only eigenvalues are involved, so the basis choice inside a degenerate level plays no role. The complex dense ndarray input to h.todense() fails the same way at 9ce6153e.

### `leads2`

- excited.sector_dimension against the ED sector (p_secdim.py, d22 hunt3): python, v3 and ED agree on every sector tried. Spin [2]*4 Sz=0,2,4,-2 -> 6,4,1,4. Spin [3,2,4] Sz=0 -> 6, and Sz=1,3,-5 are refused as empty by all three. Spin [5,3] Sz=0,2,6 -> 3,3,1. Fermion 5 sites Nf=0,2,5 -> 1,10,1. Native Hubbard 3 sites: Nf=3 -> 20, Sz=1 -> 15, Nf=3,Sz=1 -> 9, Nf=2,Sz=0 -> 9, Nf=6,Sz=0 -> 1. Boson maxnb=[3,4,2] Nb=0,3,6 -> 1,6,1. SpinBoson [1/2,B3,B,1] Nb=1,Sz=1 -> 4 and Nb=2,Sz=-1 -> 6 on python and v3, which is the hand count; ED is not implemented for SpinBoson. Mixed all-spin Sz=2 -> 3, mixed all-fermion Nf=2 -> 6.
- get_excited_states n-cap against the sector (p_exc_n.py): XXZ 4 sites, Sz=2 (dimension 4). ED gives [-0.66539959 -0.00858027 0.63879121 1.03518866]. On python and v3, n=3 and n=4 return those levels with maxdev <= 1.4e-15. n=5 raises `ValueError get_excited_states: asked for 5 states, but the conserved sector {'Sz': 2} of this chain has dimension 4` on both.
- search_space_dimension now counts the sector at any size (p_nharn.py, both trees). This is an improvement, not a regression. Non-Hermitian XXZ with hopping 0.6/0.4 at 6 sites, Sz=0: ED [-2.071448,-1.571387,-1.112649], and python and v3 match to <= 4.4e-15 on both trees. At 14 sites, Sz=12 (sector dimension 14, full 16384): ED [1.984713,2.167113,2.317069]. The new tree gives python maxdev 3.64e-15 and v3 1.08e-14. The old tree 9ce6153e raised `RuntimeError random_state: 20 random starts found no direction orthogonal to the 14 given states...` on both backends.
- kpm_extrapolate on the ED KPM route (p_kpmx.py), plumbing only: statsmodels is not installed on d22, so I replaced kpm.extrapolate_moments with a zero-padding stand-in and require_statsmodels with a no-op. The real AutoReg extrapolation never ran. On a 6-site XXZ chain in a field, ED, v3 and python feed it the same 59 moments (same delta*factor count). With the flag, ED against v3 is max 3.6e-4 for SzSz (peak 0.282) and 2.7e-4 for SySx (peak 0.123). Without it, the gaps are 1.7e-4 and 1.4e-4, so the extra difference is the DMRG moments amplified by the longer kernel. The imaginary parts of the moments have the same sign on both routes (SySx: max 0.0610, min -0.0712 on each), so ED and DMRG take the same branch of the complex-moment guard.
- The METTS refusal of a basis name some sites lack (09450ed6), p_metts.py on hunt3 and hunt2. It refuses no input the old tree accepted. SpinBoson [1/2,B3,1/2] with (Sz,), (Sz,N) and (Sz,Sx,N): the new tree raises `ValueError metts_vev: basis operator 'Sz' is not defined on sites [1] (site types BosonSite3)`. The old tree raised `ValueError Operator 'Sz' not recognized for site type BosonSite3` on python and `RuntimeError Operator Sz name not recognized` on v3. Spin [2,3,2] with (Sx,Sz2): new raises ValueError, old raised ValueError on python and RuntimeError on v3. Control: spin [2,3,2] with (Sz,Sx) gives identical numbers on both trees (python 0.49634702209584225, v3 0.3053461753636295, same seed). The pyitensor spin and boson tables mirror the v3 op() names (spinhalf.h, spinone.h, bosonfour.h), so no name is known to v3 and missing from the tables.
- summps without **kwargs (b6d5cab1): no caller in src, examples or docs/guide passes a keyword. The only keyword callers are the new test, which expects TypeError, and mode=, which is kept. infinitechain's own summps is separate. Read only.
- redo_* cost fields of CVM_explicit info (5b174d95): the v3 binding returns redo_solves, redo_at_cap, redo_matvecs and redo_seconds (record keys checked on the built .so). On python the keys are present, and info solves equal the record sum, with 840 at cvm_maxm=4 and 196 at cvm_maxm=30 on 8 sites. No warm solve was redone in either run, so the redo summation path was read, not run. It changes cost fields only, never G or converged.
- gap.charge row and probe (53a50c2f): all four gate test names exist as functions. p_gap.py, against ED: spinless 6 sites with d=1,2,-1, with and without Nf=3, gives [1.16176769, 3.76791192, 0.29388861] identically on ED, python and v3. Native Hubbard 4 sites with d=1,-2, under no sector, Nf=4, Sz=0 and Nf=4,Sz=0, gives 1.16499538 and 1.04867779 on all three. One v3 penalty-route value is 1.04867821, 4e-7 off.
- require_statsmodels and the AutoReg-only import (d1bed85c) were read. The check sits in check_kpm_arguments and in the Hermitian ED KPM branch, before any solve. On d22 (no statsmodels) the real extrapolation path was not exercisable.

### `cvmimag-bias`

- The order of solves for non-adjoint pairs (f99f30ca) leaves the returned curve unchanged. On python with seed 3, (Sz0,Sz2) on 6 sites gives bit-identical sums at both trees (3.491372312571181, y[50]=0.01797455134584279+0.00025973435558822495j), and at e4290ae9 the bias is 0.203 against an error of 0.195. On v3 the curve scatters within one tree: three same-seed runs give err 0.19/0.25/0.49 at e4290ae9 and 0.22/0.41/0.66 at 9ce6153e. So the v3 difference I first saw is run-to-run noise (v3's random start), not a change of the returned curve.
- The solve counts in info are right. info['solves'] equals len(rep['z']): 40 for an adjoint pair and 80 for a non-adjoint pair on every exact-input and sweep run.
- No silent bad curves with exact Lehmann inputs. I scanned 54 cases: Heisenberg, XXZ Jz=2, XX in hz, TFIM hx=0.5 and 1.5 at 8 sites, S=1 Heisenberg at 6 sites, three pairs, delta 0.05/0.1/0.2. None had err>0.1 without a warning, and the bias tracked the error, mostly within a factor of 1.5 (p3.py).
- No false alarms caused by the bias on accurate curves with sweep inputs. On 25 v3/python runs of XXZ, TFIM and S=1 at 6 to 8 sites (p9.py), every warning with err<0.06 came from the spread at about 0.1 (pre-existing), and the bias stayed at or below 0.1 there.
- Peak normalization for a negative or complex curve is fine: abs() is used, and non-adjoint pairs (Sz0,Sz2) and (C0,Cdag2) gave bias equal to the error to 1e-3 with exact inputs.
- Extreme windows and broadenings with exact inputs: es in a gap (negative w, err 2e-6), a narrow window 0.8 to 1.2 (err 0.35, warned with bias 0.475), the tail 2 to 5 (err 0.29, warned), delta 0.01 to 0.5, and a wide window 0 to 20 all behave. The near-degenerate es=[1,1+1e-9] now warns (bias 4.56) where 9ce6153e was silent.

### `metts-lattice`

- The Hermite form of _Lattice and character(): 1,831,710 random lattices (dim 1 to 6, 0 to 8 generators, entries -3..3) against the gcd of the maximal minors, with 0 disagreements. Every returned character a was checked to satisfy a.l = 0 (mod m) on every generator with a nonzero mod m.
- A valid METTS refused by the new weighted check: 0 false refusals in 41,388 random spin models (S=1/2, 1, 3/2 and mixed, 2 to 4 sites, bases Sz, Sx, Sy, (Sz,Sx), (Sz,Sy), terms with S+, S+^2, SxSz, Sz^2) and in 95,374 random boson (mixed maxnb 2 to 4) and Z3/Z4 clock models, all against an exact component oracle built from the sampler's own per-site eigh basis.
- Cost of _check_weighted itself: ("Sz",) with all-pairs SxSx + hz + one hx is 1.65 s on 100 spins 1/2, 1.75 s on 100 spins 1 and 1.38 s on 60 spins 2, with maxrss 0.3 GB. The default basis on 100 spins 1 is 0.05 s and never reads H.
- Degenerate spin names (Sz2, Sx2, Sy2 on S=1 and S=2): numpy eigh returns eigenvectors of exp(i pi Sz), and the sector charge 2Sz with its full classes is a backstop for every diagonal symmetry on spin and boson chains, so there is no wrong verdict there on python.
- Missing-name check (09450ed6): a SpinBoson chain has no Hermitian name common to its spin and boson tables, so no valid basis can be refused there.
- Table versus operator convention: _classes (eigh of q.T), the collapse moves (M.T) and the pieces (op() takes m.T) are consistent. The kron and unravel order in the pieces loop matches the sorted support.
- The early return of the default basis on a full lattice: the collapse moves of Sx between Sz classes fill the lattice on S=1/2, 1, 3/2 and 2.
