# Audit, 2026-12-18: four-lens hole hunt over the work of the night

This hunt ran in the night of 2026-12-17 to 2026-12-18 on commit
`865c8081`, a clean tree, over the merges of that night: the
block-sparse `"python"` sector solve on by default behind its charge
guard, the Lanczos first sweep of a fresh plain solve and the
frozen-charge check, float32 TASK on a device, the opt-in `join_factor`,
the T = 0 carry, the interleaved NRG of two channels, and the route on
spin multiplets of `impurity_poles` and `impurity_didv`. Three Opus
hunters, one per lens, wrote and ran their repro scripts on a frozen
copy of `865c8081` with its compiled extensions on the workstation d22,
through its job queue, and every candidate was handed to a reviewer
briefed to refute it. A fourth lens, `post-frame`, ran later on a
frozen copy of `0a91f79c` over the commits after the frame (the
surrogate block charges, the shared bath, the fixes of the first
findings). Refuted candidates are not reproduced here. Finding 5 was
confirmed by its reviewer and withdrawn after the record, when an exact
diagonalization showed that its probe had forced the head into a sector
above the ground state; it stays here with that status. Finding 10
came out of that diagnosis and had its own reviewer.

This file is the evidence, not a task list. Each finding keeps its repro
and gains a **Status** line. The outputs below are the outputs that ran,
with the job lines of the queue left out.

## The four lenses

| Lens | Brief |
|---|---|
| `python-solve` | the block-sparse sector solve and its guard, `START_MAXM`, the degenerate cut, the Lanczos first sweep, `check_frozen_charge` |
| `nrg-exact` | `nrgsu2`, the T = 0 carry, the interleaved NRG and the two-bath route, the SU(2) dispatch of `impurity_poles` and `impurity_didv` |
| `nrg-mps` | the warm half head, the TASK kernels and their padding, float32 TASK and its check, `join_factor`, `task="defer"` |
| `post-frame` | the commits `865c8081..0a91f79c`: the block charges of a surrogate chain, the shared bath of two contacts, the field record of the start shell, the bracket check of the critical coupling |

## Scope

Out of scope by construction: the vendored ITensor and TDVP folders, the
legacy quirks of `.claude/rules/cpp-backend.md`, the open
`docs/known_issue_*.md` items, everything recorded in an earlier
`docs/audit_*.md` record, and `julia_live`. Already known and not new:
the cold sector solve of the uncoupled surrogate dimer stops in a wrong
S^z split (34 of 200 draws on `"python"`, 22 of 60 on v3), recorded as
open in `.claude/rules/pyitensor.md` and `kondo.md` the same night.
Every repro ran as

```bash
d22run --mem 3G --cpus 1 -- env MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONPATH=<frozen 865c8081>/src python <script>
```

with at most three such processes at once across the agents. The fourth
lens and its reviewer used a frozen copy of `0a91f79c` the same way.

## Findings

### 1. `surrogate_kondo_chain` sets no `fc.penalized`, so the frozen-charge check never reads it: a "python" solve from a start with an empty spin stays 2.68 above ED with no warning

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED, NARROWED &middot; lens `python-solve`

**Status**: FIXED in 12f23e2a. `surrogate_kondo_chain` lists its spins
in `fc.penalized`. A plain solve that misses now warns and is solved
again; correct solves do not move (bit for bit on `"python"` over 40
draws, 1.9e-15 on v3). Pinned by
`tests/test_frozen_spin_charge.py::test_a_frozen_spin_left_empty_is_solved_again[surrogate]`.

**Where**: `src/dmrgpy/ysrtk/surrogate.py` (`surrogate_kondo_chain`, the
penalty Upen (N_i - 1)^2 on every spin and the attributes it stores),
`src/dmrgpy/groundstate.py` (`frozen_sites` reads only `fc.penalized`
and returns [] without it, so `check_frozen_charge` returns at once).

The frozen-charge check of 2026-12-17 runs after every plain solve and
reads the sites a builder lists in `fc.penalized`. The four builders of
`ysr.py` list them; the surrogate builder in `ysrtk/` puts the same
penalty on its spins and lists none. No term of that builder moves
charge on a spin (t_b hops between baths, J12 is spin-spin, V sits on
the first bath site), so its spins are frozen exactly as on
`kondo_chain`. `tests/test_frozen_spin_charge.py` built only the
chains of `ysr.py`, and v3 leaves the empty block by itself.

**Expected**: the warning and a fresh solve, as on `kondo_chain`.

Repro (the construction of `test_frozen_spin_charge.py`, a warm start
with the impurity emptied by Cup):

```python
"""Probe 2: check_frozen_charge on the frozen spins of surrogate_kondo_chain.

The surrogate chain has Upen (N_i - 1)^2 on every impurity, as kondo_chain,
but does not set fc.penalized. The construction is the one of
test_frozen_spin_charge.py::test_a_frozen_spin_left_empty_is_solved_again:
a warm start with the impurity emptied by Cup."""
import copy
import warnings
import numpy as np
from dmrgpy import ysr, groundstate
from dmrgpy.ysrtk import surrogate

def kondo(v):
    return ysr.kondo_chain(3, J=0.5, itensor_version=v)

def surr(v):
    return surrogate.surrogate_kondo_chain(1, J=0.5, Delta=0.1, L=3,
                                           itensor_version=v)

for name, make in (("kondo_chain(3)", kondo), ("surrogate(N=1,L=3)", surr)):
    for v in ("python", 3):
        np.random.seed(0)
        fc = make(v)
        imp = fc.impurity[0]
        e0 = fc.gs_energy(mode="ED")
        fc.maxm, fc.nsweeps = 32, 10
        fc.gs_energy()
        empty = fc.applyoperator(fc.Cup[imp], fc.get_gs())
        fc.set_initial_wf_guess(empty)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            e = fc.gs_energy()
        nfw = sum(issubclass(x.category, groundstate.FrozenChargeWarning)
                  for x in w)
        q = fc.Nup[imp] + fc.Ndn[imp] - 1
        wq = float(np.real(fc.vev(q*q)))
        print("%-20s %-6s penalized=%s frozen_sites=%s Upen=%.3f  E-E_ED=%+.4e"
              "  <(N-1)^2>=%.3e  FrozenChargeWarnings=%d  other warnings=%d"
              % (name, v, getattr(fc, "penalized", None),
                 groundstate.frozen_sites(fc), getattr(fc, "Upen", np.nan),
                 e - e0, wq, nfw, len(w) - nfw), flush=True)
    c = copy.deepcopy(make("python"))
    print("   deepcopy keeps penalized:", getattr(c, "penalized", None))
```

Observed at `865c8081`:

```
kondo_chain(3)       python penalized=[0] frozen_sites=[0] Upen=nan  E-E_ED=+3.9968e-15  <(N-1)^2>=-3.886e-16  FrozenChargeWarnings=1  other warnings=0
kondo_chain(3)       3      penalized=[0] frozen_sites=[0] Upen=nan  E-E_ED=+4.4409e-15  <(N-1)^2>=0.000e+00  FrozenChargeWarnings=0  other warnings=0
   deepcopy keeps penalized: [0]
surrogate(N=1,L=3)   python penalized=None frozen_sites=[] Upen=2.660  E-E_ED=+2.6815e+00  <(N-1)^2>=1.000e+00  FrozenChargeWarnings=0  other warnings=0
surrogate(N=1,L=3)   3      penalized=None frozen_sites=[] Upen=2.660  E-E_ED=-4.7740e-15  <(N-1)^2>=1.096e-35  FrozenChargeWarnings=0  other warnings=0
   deepcopy keeps penalized: None
```

A fresh start shows the same gap only with the Davidson first sweep of
the code before 2026-12-17 (`FRESH_SWEEP_LANCZOS = 0`); with the default
Lanczos first sweep no draw missed:

```python
"""Probe 11 (probe 3 with NIMP spins and t_b): fresh plain solves of chains with frozen spins, counting the (miss: more than 1e-3 above ED)
starts that end with a frozen spin empty or doubly occupied.

surrogate_kondo_chain sets no fc.penalized, so groundstate.check_frozen_charge
never looks at it. Cases: python with the Lanczos first sweep (default) and
with FRESH_SWEEP_LANCZOS = 0 (Davidson, the state before 2026-12-17), and
v3; bond ramp started at maxdim 2 as in test_frozen_spin_charge.py."""
import sys
import warnings
import numpy as np
from dmrgpy import groundstate
from dmrgpy.pyitensor import dmrg as pdmrg
from dmrgpy.ysrtk import surrogate

warnings.simplefilter("ignore")
NS = int(sys.argv[1]) if len(sys.argv) > 1 else 100
NIMP = int(sys.argv[2]) if len(sys.argv) > 2 else 3
CASES = sys.argv[3].split(",") if len(sys.argv) > 3 else ["lanczos", "davidson", "v3"]

def make(v):
    fc = surrogate.surrogate_kondo_chain(NIMP, J=0.671, Delta=0.1, L=2, J12=0.3, t_b=0.2,
                                         itensor_version=v)
    fc.maxm, fc.nsweeps, fc.bond_ramp_start = 64, 30, 2
    return fc

ref = make("python")
e0 = ref.gs_energy(mode="ED")
imps = ref.impurities
print("ED", e0, "impurities", imps, "Upen", ref.Upen, flush=True)

ALL = {"lanczos": ("python lanczos10", "python", 10),
       "davidson": ("python davidson", "python", 0),
       "v3": ("v3", 3, 10)}
for label, v, nl in (ALL[c] for c in CASES):
    pdmrg.FRESH_SWEEP_LANCZOS = nl
    miss, worst, fw = 0, 0.0, 0
    for s in range(NS):
        np.random.seed(s)
        fc = make(v)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            e = fc.gs_energy()
        fw += sum(issubclass(x.category, groundstate.FrozenChargeWarning)
                  for x in w)
        q = 0
        for p in imps:
            n = fc.Nup[p] + fc.Ndn[p] - 1
            q = q + n*n
        wq = float(np.real(fc.vev(q)))
        if e - e0 > 1e-3:
            miss += 1
            worst = max(worst, e - e0)
            print("   %s seed %d: E-E_ED=%+.4e  sum<(N-1)^2>=%.3e" % (label, s, e - e0, wq),
                  flush=True)
    print("%-18s misses %d of %d, worst %+.3e, FrozenChargeWarnings %d"
          % (label, miss, NS, worst, fw), flush=True)
```

```
ED -1.5894126579340635 impurities [0, 3, 6] Upen 3.532984343232905
python lanczos10   misses 0 of 200, worst +0.000e+00, FrozenChargeWarnings 0
   python davidson seed 7: E-E_ED=+3.6237e+00  sum<(N-1)^2>=1.000e+00
python davidson    misses 1 of 200, worst +3.624e+00, FrozenChargeWarnings 0
```

**Reviewer (CONFIRMED, NARROWED)**: reproduced at `865c8081` and at
`293c640e`, the same numbers. Struck: a wrong number on a public default
path. Every warm start of a surrogate chain inside the library is a
sector solve, which skips the check by design and raises on its own
through `_impurity_charge_error`, and the plain solve of
`surrogate.get_stm_spectrum(parity="auto")` starts fresh. The only path
to the wrong number is a start the caller builds with an empty spin
(`set_initial_wf_guess`, `wf0=`), so a backstop is missing, MEDIUM. The
fix was checked outside the tree: it catches the warm start and the
Davidson miss, and it does not move a correct solve or the sector tools:

```python
"""Review of the candidate: surrogate_kondo_chain sets no fc.penalized.

A: frozen_sites with penalized set, on gapped chains (does the check engage
   at Delta > 0 and with t_b, J12, V, B all nonzero?).
B: the warm start of test_frozen_spin_charge.py on the surrogate, with
   penalized set by hand (is the wrong state caught, does it reach ED?).
C: the Davidson fresh miss of p12 (3 spins, t_b, seed 7), with and without
   penalized.
D: neutrality: the same draw with and without penalized, default settings,
   20 draws of the J12 dimer and 20 of a t_b dimer on "python", 5 on v3.
"""
import sys
import warnings
import numpy as np
import dmrgpy
from dmrgpy import ysr, groundstate
from dmrgpy.ysrtk import surrogate

print("dmrgpy from", dmrgpy.__file__, flush=True)
PARTS = sys.argv[1] if len(sys.argv) > 1 else "ABCD"

def nfw(w):
    return sum(issubclass(x.category, groundstate.FrozenChargeWarning)
               for x in w)

def qsum(fc, sites):
    q = 0
    for p in sites:
        n = fc.Nup[p] + fc.Ndn[p] - 1
        q = q + n*n
    return float(np.real(fc.vev(q)))

if "A" in PARTS:
    print("== A: frozen_sites with penalized set", flush=True)
    chains = {
        "surrogate N=2 L=2 t_b J12 V B": surrogate.surrogate_kondo_chain(
            2, J=0.671, Delta=0.1, L=2, J12=0.3, t_b=0.2, V=0.1, B=0.05,
            itensor_version="python"),
        "surrogate N=3 L=2 t_b J12": surrogate.surrogate_kondo_chain(
            3, J=0.671, Delta=0.1, L=2, J12=0.3, t_b=0.2,
            itensor_version="python"),
        "kondo_chain(3) Delta=0.1": ysr.kondo_chain(
            3, J=0.5, Delta=0.1, itensor_version="python"),
        "island_chain(2,2,2) default": ysr.island_chain(
            2, 2, 2, itensor_version="python"),
    }
    for name, fc in chains.items():
        before = groundstate.frozen_sites(fc)
        if not hasattr(fc, "penalized"):
            fc.penalized = list(fc.impurities)
        fc._frozen_sites_cache = None
        print("%-32s Delta_sc=%s penalized=%s frozen_sites before=%s after=%s"
              % (name, getattr(fc, "Delta_sc", None), fc.penalized, before,
                 groundstate.frozen_sites(fc)), flush=True)

if "B" in PARTS:
    print("== B: warm start with the impurity emptied (construction of "
          "test_frozen_spin_charge.py)", flush=True)
    for v in ("python", 3):
        for pen in (False, True):
            np.random.seed(0)
            fc = surrogate.surrogate_kondo_chain(1, J=0.5, Delta=0.1, L=3,
                                                 itensor_version=v)
            if pen:
                fc.penalized = list(fc.impurities)
            imp = fc.impurities[0]
            e0 = fc.gs_energy(mode="ED")
            fc.maxm, fc.nsweeps = 32, 10
            fc.gs_energy()
            empty = fc.applyoperator(fc.Cup[imp], fc.get_gs())
            fc.set_initial_wf_guess(empty)
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                e = fc.gs_energy()
            print("%-6s penalized=%-5s E-E_ED=%+.4e <(N-1)^2>=%.3e "
                  "FrozenChargeWarnings=%d cert frozen_charge=%s"
                  % (v, pen, e - e0, qsum(fc, fc.impurities), nfw(w),
                     (fc.gs_certificate or {}).get("frozen_charge")),
                  flush=True)

if "C" in PARTS:
    print("== C: Davidson first sweep (FRESH_SWEEP_LANCZOS=0), 3 spins, "
          "t_b, seed 7", flush=True)
    from dmrgpy.pyitensor import dmrg as pdmrg

    def make3():
        fc = surrogate.surrogate_kondo_chain(3, J=0.671, Delta=0.1, L=2,
                                             J12=0.3, t_b=0.2,
                                             itensor_version="python")
        fc.maxm, fc.nsweeps, fc.bond_ramp_start = 64, 30, 2
        return fc
    e0 = make3().gs_energy(mode="ED")
    for nl in (0, 10):
        pdmrg.FRESH_SWEEP_LANCZOS = nl
        for pen in (False, True):
            np.random.seed(7)
            fc = make3()
            if pen:
                fc.penalized = list(fc.impurities)
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                e = fc.gs_energy()
            print("FRESH_SWEEP_LANCZOS=%-2d penalized=%-5s E-E_ED=%+.4e "
                  "sum<(N-1)^2>=%.3e FrozenChargeWarnings=%d"
                  % (nl, pen, e - e0, qsum(fc, fc.impurities), nfw(w)),
                  flush=True)
    pdmrg.FRESH_SWEEP_LANCZOS = 10

if "D" in PARTS:
    print("== D: neutrality on correct fresh solves, default settings",
          flush=True)
    cases = {
        "J12 dimer": dict(N=2, J=0.671, Delta=0.1, L=2, J12=0.3),
        "t_b dimer": dict(N=2, J=0.671, Delta=0.1, L=2, t_b=0.2, V=0.1),
    }
    for name, kw in cases.items():
        for v, ndraw in (("python", 20), (3, 5)):
            ref = surrogate.surrogate_kondo_chain(itensor_version=v, **kw)
            e0 = ref.gs_energy(mode="ED")
            maxdiff, worst, fw0, fw1, other0, other1 = 0.0, 0.0, 0, 0, 0, 0
            for s in range(ndraw):
                es = []
                for pen in (False, True):
                    np.random.seed(s)
                    fc = surrogate.surrogate_kondo_chain(itensor_version=v,
                                                         **kw)
                    if pen:
                        fc.penalized = list(fc.impurities)
                    with warnings.catch_warnings(record=True) as w:
                        warnings.simplefilter("always")
                        es.append(float(np.real(fc.gs_energy())))
                    if pen:
                        fw1 += nfw(w)
                        other1 += len(w) - nfw(w)
                        cert = (fc.gs_certificate or {}).get("frozen_charge")
                    else:
                        fw0 += nfw(w)
                        other0 += len(w) - nfw(w)
                maxdiff = max(maxdiff, abs(es[1] - es[0]))
                worst = max(worst, abs(es[0] - e0), abs(es[1] - e0))
            print("%-10s %-6s draws=%2d max|E_pen-E_plain|=%.3e "
                  "max|E-E_ED|=%.3e FrozenChargeWarnings plain=%d pen=%d "
                  "other warnings plain=%d pen=%d last cert=%s"
                  % (name, v, ndraw, maxdiff, worst, fw0, fw1, other0,
                     other1, cert), flush=True)
```

```python
"""Review: the sector tools with and without fc.penalized on a surrogate
dimer (sector_energies and parity_ground_state), same seeds."""
import warnings
import numpy as np
import dmrgpy
from dmrgpy import groundstate
from dmrgpy.ysrtk import surrogate, paritystate

print("dmrgpy from", dmrgpy.__file__, flush=True)
for v in ("python", 3):
    for kw in (dict(J12=0.3), dict(t_b=0.2, V=0.1)):
        res = []
        for pen in (False, True):
            np.random.seed(3)
            fc = surrogate.surrogate_kondo_chain(2, J=0.671, Delta=0.1, L=2,
                                                 itensor_version=v, **kw)
            fc.maxm, fc.nsweeps = 64, 20
            if pen:
                fc.penalized = list(fc.impurities)
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                out = surrogate.sector_energies(fc)
                np.random.seed(4)
                c, info = paritystate.parity_ground_state(fc)
                ep = float(info["E0"])
            fw = sum(issubclass(x.category, groundstate.FrozenChargeWarning)
                     for x in w)
            res.append((out["E_even"], out["E_odd"], ep, fw))
        ed = surrogate.sector_energies(fc, mode="ED")
        print("%-6s %-22s plain: E_even=%.12f E_odd=%.12f parity E0=%.12f "
              "FCW=%d | pen: diff even %.1e odd %.1e parity %.1e FCW=%d | "
              "ED even %.12f odd %.12f" % (v, kw, res[0][0], res[0][1],
                res[0][2], res[0][3], abs(res[1][0]-res[0][0]),
                abs(res[1][1]-res[0][1]), abs(res[1][2]-res[0][2]),
                res[1][3], ed["E_even"], ed["E_odd"]), flush=True)
```

```
##### p2_surrogate.py at master 293c640e
kondo_chain(3)       python penalized=[0] frozen_sites=[0] Upen=nan  E-E_ED=+3.9968e-15  <(N-1)^2>=-3.886e-16  FrozenChargeWarnings=1  other warnings=0
kondo_chain(3)       3      penalized=[0] frozen_sites=[0] Upen=nan  E-E_ED=+4.4409e-15  <(N-1)^2>=0.000e+00  FrozenChargeWarnings=0  other warnings=0
   deepcopy keeps penalized: [0]
surrogate(N=1,L=3)   python penalized=None frozen_sites=[] Upen=2.660  E-E_ED=+2.6815e+00  <(N-1)^2>=1.000e+00  FrozenChargeWarnings=0  other warnings=0
surrogate(N=1,L=3)   3      penalized=None frozen_sites=[] Upen=2.660  E-E_ED=-4.3299e-15  <(N-1)^2>=2.408e-36  FrozenChargeWarnings=0  other warnings=0
   deepcopy keeps penalized: None
##### r1_fix.py at 865c8081
dmrgpy from /l/ladovj1/night/hunt/src/dmrgpy/__init__.py
== A: frozen_sites with penalized set
surrogate N=2 L=2 t_b J12 V B    Delta_sc=0.1 penalized=[0, 3] frozen_sites before=[] after=[0, 3]
surrogate N=3 L=2 t_b J12        Delta_sc=0.1 penalized=[0, 3, 6] frozen_sites before=[] after=[0, 3, 6]
kondo_chain(3) Delta=0.1         Delta_sc=0.1 penalized=[0] frozen_sites before=[0] after=[0]
island_chain(2,2,2) default      Delta_sc=0.1 penalized=[0, 1] frozen_sites before=[0, 1] after=[0, 1]
== B: warm start with the impurity emptied (construction of test_frozen_spin_charge.py)
python penalized=False E-E_ED=+2.6815e+00 <(N-1)^2>=1.000e+00 FrozenChargeWarnings=0 cert frozen_charge=None
python penalized=True  E-E_ED=+3.2196e-15 <(N-1)^2>=-3.886e-16 FrozenChargeWarnings=1 cert frozen_charge=-3.8857805861863686e-16
3      penalized=False E-E_ED=-4.9960e-15 <(N-1)^2>=8.474e-36 FrozenChargeWarnings=0 cert frozen_charge=None
3      penalized=True  E-E_ED=-4.3299e-15 <(N-1)^2>=5.722e-36 FrozenChargeWarnings=0 cert frozen_charge=5.722461962797277e-36
== C: Davidson first sweep (FRESH_SWEEP_LANCZOS=0), 3 spins, t_b, seed 7
FRESH_SWEEP_LANCZOS=0  penalized=False E-E_ED=+3.6237e+00 sum<(N-1)^2>=1.000e+00 FrozenChargeWarnings=0
FRESH_SWEEP_LANCZOS=0  penalized=True  E-E_ED=+1.0184e-06 sum<(N-1)^2>=4.429e-15 FrozenChargeWarnings=1
FRESH_SWEEP_LANCZOS=10 penalized=False E-E_ED=+1.0184e-06 sum<(N-1)^2>=4.238e-15 FrozenChargeWarnings=0
FRESH_SWEEP_LANCZOS=10 penalized=True  E-E_ED=+1.0184e-06 sum<(N-1)^2>=4.238e-15 FrozenChargeWarnings=0
== D: neutrality on correct fresh solves, default settings
J12 dimer  python draws=20 max|E_pen-E_plain|=0.000e+00 max|E-E_ED|=6.661e-15 FrozenChargeWarnings plain=0 pen=0 other warnings plain=0 pen=0 last cert=1.4530456498843597e-15
J12 dimer  3      draws= 5 max|E_pen-E_plain|=1.887e-15 max|E-E_ED|=2.442e-15 FrozenChargeWarnings plain=0 pen=0 other warnings plain=0 pen=0 last cert=1.7799959066595066e-15
t_b dimer  python draws=20 max|E_pen-E_plain|=0.000e+00 max|E-E_ED|=3.442e-15 FrozenChargeWarnings plain=0 pen=0 other warnings plain=0 pen=0 last cert=1.4137371366068843e-15
t_b dimer  3      draws= 5 max|E_pen-E_plain|=1.776e-15 max|E-E_ED|=1.665e-15 FrozenChargeWarnings plain=0 pen=0 other warnings plain=0 pen=0 last cert=1.6679878470833857e-15
##### r2_sector.py at 865c8081
dmrgpy from /l/ladovj1/night/hunt/src/dmrgpy/__init__.py
python {'J12': 0.3}           plain: E_even=-0.901793231293 E_odd=-0.775710984018 parity E0=-0.901793231293 FCW=0 | pen: diff even 0.0e+00 odd 0.0e+00 parity 0.0e+00 FCW=0 | ED even -0.901793231293 odd -0.775710984018
python {'t_b': 0.2, 'V': 0.1} plain: E_even=-0.777479994037 E_odd=-0.714020807369 parity E0=-0.777479994037 FCW=0 | pen: diff even 0.0e+00 odd 0.0e+00 parity 0.0e+00 FCW=0 | ED even -0.777479994037 odd -0.714020807369
3      {'J12': 0.3}           plain: E_even=-0.901793231293 E_odd=-0.775710984018 parity E0=-0.901793231293 FCW=0 | pen: diff even 3.3e-16 odd 4.4e-16 parity 2.2e-16 FCW=0 | ED even -0.901793231293 odd -0.775710984018
3      {'t_b': 0.2, 'V': 0.1} plain: E_even=-0.777479994037 E_odd=-0.714020807369 parity E0=-0.777479994037 FCW=0 | pen: diff even 4.4e-16 odd 1.6e-15 parity 1.1e-16 FCW=0 | ED even -0.777479994037 odd -0.714020807369
```

### 2. `su2="auto"` erases a field the start shell recorded: one Anderson orbital at B = 2e-9 gives n_up = 0.500 where the exact value is 0

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED, NARROWED &middot; lens `nrg-exact`

**Status**: FIXED in 0a91f79c. `nrgsu2.multiplets` refuses a shell that
records a field (`info["B"]` other than exactly 0, None included) before
its spectral checks, so "auto" takes the abelian route for it. NUMBERS
CHANGE, for results of the same night only (between `865c8081` and the
fix): see `docs/numerical_changes.md`. Pinned by
`tests/test_nrgsu2.py::test_a_field_the_shell_records_keeps_the_abelian_route`.

**Where**: `src/dmrgpy/nrgspectral.py` (`_su2_route`, called by
`impurity_poles` and once by `impurity_didv`), `src/dmrgpy/nrgsu2.py`
(`multiplets`, the commutator check at `SU2_TOL` = 1e-8 of the spread
of the start-shell energies).

The route on multiplets was decided by the spectral checks of
`multiplets` only. A Zeeman field below 1e-8 of the spread of the
cluster passes the commutator check, and the route then runs the
zero-field problem. The shell builder had kept that field:
`fermion_impurity_shell` records `info["B"] = None` for `flip=False`
and for a flip gap it detects and warns about, and
`nrgsu2.spin_cluster_shell` records B itself, while its docstring says a
shell with B != 0 is refused. Such a field polarizes a free moment at
T = 0 (B/omega_N = 1016 here), so the answer is O(1) wrong. The same
B = 1e-8 is refused at U = 1 (spread 0.5) and erased at U = 10 (spread
5). The tests of the fallback used B = 0.02 and 1e-3, five to seven
decades above the tolerance. The defect came with `865c8081`: its parent
has no `_su2_route`, and on these shells `su2=False` is that code path.

**Expected**: the abelian route on such a shell, n_up = 0 at Gamma = 0
and 0.010003 at Gamma = 0.01 (converged in keep: 0.010022 at 800 and
1600).

Repro (the reviewer's version of the hunter's script, with the anchors;
R5 runs the fix as a rule outside the tree, R6 checks the other fix):

```python
"""Review of candidate 1 (nrg-exact): su2="auto" erases a field below
SU2_TOL of the spread. T = 0, Lambda 4, n 40, D 1, raw poles.
n_up = w < 0 weight of the up spectrum of a tip (= <n_up> of the state).

R1. Reproduce A (Anderson, U = 1, flip=False, B = 2e-9) with anchors:
    the abelian route at keep 200, 800 and 1600, and Gamma = 0 exact (0).
R2. B = 1e-8: U = 1 against U = 10 (the check is relative to the spread).
R3. Ferromagnetic dimer, default flip=True, B between the two tolerances.
R4. nrgsu2.spin_cluster_shell(B=1e-9) against the abelian shell, keep
    200 and 800, and the abelian B = 0 and B = 1e-6.
R5. Fix A: auto takes multiplets only for info["B"] == 0.0; consequence
    on field-free shells built with flip=False and flip=True.
R6. Fix B: a tolerance relative to the smallest scale, DEG_TOL*omega_N:
    the absolute commutator of field-free shells (rounding) against it."""
import warnings
import numpy as np
from dmrgpy import nrgspectral, nrgsu2, wilsonchain
from dmrgpy.capabilities import ExperimentalWarning

warnings.simplefilter("ignore", ExperimentalWarning)
KW = dict(n=40, Lambda=4.0, D=1.0, T=0.0, bins_per_decade=None)

def modes(nm):
    Z, a = np.diag([1.0, -1.0]), np.array([[0.0, 1.0], [0.0, 0.0]])
    out = []
    for j in range(nm):
        m = np.ones((1, 1))
        for o in [Z]*j + [a] + [np.eye(2)]*(nm - j - 1):
            m = np.kron(m, o)
        out.append(m)
    return out

def nup(r, name):
    om, wt = r.by_operator[name]
    return float(np.sum(wt[om < 0]))

def run(st, Gamma, su2, keep=200, **kw):
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        r = nrgspectral.impurity_poles(st, Gamma, su2=su2, keep=keep,
                                       **dict(KW, **kw))
    w = [str(x.message)[:50] for x in rec
         if not issubclass(x.category, ExperimentalWarning)]
    return r, w

def comm(st):
    """(relative commutator, absolute commutator) or refused."""
    try:
        c = nrgsu2.multiplets(st).checks["commutator"]
        return c, c*nrgsu2._spread(st.E)
    except nrgsu2.SU2Error:
        return None, None

def anderson(B, U=1.0, flip=False):
    cu, cd = modes(2)
    nu, nd = cu.T @ cu, cd.T @ cd
    H = -0.5*U*(nu + nd) + U*nu @ nd + 0.5*B*(nu - nd)
    E, F, ops = nrgspectral.dense_cluster_blocks(H, [cu], [cd])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return nrgspectral.fermion_impurity_shell(E, F, ops, flip=flip)

def fixA(st):
    return "auto" if st.info.get("B", 0.0) == 0.0 else False

print("R1. Anderson U=1, flip=False, B=2e-9")
st = anderson(2e-9)
print("  info[B] %r, commutator rel/abs %s" % (st.info["B"], comm(st)))
for G in (0.0, 0.01):
    rs, w = run(st, G, "auto")
    line = "  Gamma %g: auto route su2=%s n_up %.6f warn %s |" % (
        G, rs.su2, nup(rs, "d_up"), w)
    for keep in (200, 800, 1600):
        ra, _ = run(st, G, False, keep=keep)
        line += " abelian keep %d n_up %.6f" % (keep, nup(ra, "d_up"))
    print(line + " | omega_N %.2e, B/omega_N %.0f"
          % (ra.omega_n[-1], 2e-9/ra.omega_n[-1]))

print("R2. B=1e-8, Gamma=0, flip=False")
for U in (1.0, 10.0):
    st = anderson(1e-8, U=U)
    rs, _ = run(st, 0.0, "auto")
    ra, _ = run(st, 0.0, False)
    print("  U %g: spread %.2f, commutator %s, auto su2=%s n_up %.6f, "
          "abelian n_up %.6f" % (U, nrgsu2._spread(st.E), comm(st), rs.su2,
                                 nup(rs, "d_up"), nup(ra, "d_up")))

print("R3. ferromagnetic dimer, default flip=True")
c = modes(4)
cu, cd = c[0::2], c[1::2]
n = [cu[i].T @ cu[i] + cd[i].T @ cd[i] for i in range(2)]
H0 = sum(-0.5*n[i] + (cu[i].T @ cu[i]) @ (cd[i].T @ cd[i]) for i in range(2))
for cc in (cu, cd):
    h = cc[0].T @ cc[1]
    H0 = H0 + 0.05*(h + h.T)
z0, p0 = 0.5*(cu[0].T @ cu[0] - cd[0].T @ cd[0]), cu[0].T @ cd[0]
z1, p1 = 0.5*(cu[1].T @ cu[1] - cd[1].T @ cd[1]), cu[1].T @ cd[1]
H0 = H0 - 0.3*(z0 @ z1 + 0.5*(p0 @ p1.T + p0.T @ p1))
Sz = z0 + z1
E0, _, _ = nrgspectral.dense_cluster_blocks(H0, cu, cd, v=1)
allE = np.concatenate(list(E0.values()))
s = float(np.max(allE) - np.min(allE))
dim = {}
for B in (0.6e-8*s, 0.0):
    E, F, ops = nrgspectral.dense_cluster_blocks(H0 + B*Sz, cu, cd, v=1,
                                                 tips={"o0": 0})
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        st = nrgspectral.fermion_impurity_shell(E, F, ops)
    bw = [str(x.message)[:45] for x in rec
          if not issubclass(x.category, ExperimentalWarning)]
    dim[B] = st
    print("  B %.3e: builder warnings %s, info[B] %r, commutator %s"
          % (B, bw, st.info["B"], comm(st)))
    for G in (0.0, 0.02):
        ra, _ = run(st, G, False)
        rs, w = run(st, G, "auto")
        print("    Gamma %g: abelian n_up(o0) %.6f | auto su2=%s n_up(o0) "
              "%.6f warn %s" % (G, nup(ra, "o0_up"), rs.su2,
                                nup(rs, "o0_up"), w))

print("R4. spin_cluster_shell, JK=-0.2 (ferromagnetic, the spin stays free)")
eps, t = wilsonchain.wilson_chain(40, Lambda=4.0, band=(-1.0, 1.0), z=0.0,
                                  mesh="mean")
for B in (0.0, 1e-9, 1e-6):
    kw = dict(ns=1, JK=-0.2, B=B, eps0=eps[0], omega=2.0*abs(t[0]))
    line = "  B %.0e:" % B
    for keep in (200, 800):
        ra = nrgspectral.spectral_poles(nrgspectral.spin_cluster_shell(**kw),
                                        eps[1:], t, keep=keep, T=0.0,
                                        bins_per_decade=None)
        line += " abelian keep %d (flip %s) %.6f;" % (keep, ra.flip,
                                                      nup(ra, "up"))
    ss = nrgsu2.spin_cluster_shell(**kw)
    try:
        rs = nrgsu2.spectral_poles(ss, eps[1:], t, keep=200, T=0.0,
                                   bins_per_decade=None)
        line += " nrgsu2 accepted %.6f (commutator %.1e)" % (
            nup(rs, "up"), rs.checks["commutator"])
    except nrgsu2.SU2Error as e:
        line += " nrgsu2 refused"
    print(line)

print("R5. fix A (multiplets only for info[B] == 0.0) on field-free shells")
for label, st in (("Anderson B=0 flip=False", anderson(0.0)),
                  ("Anderson B=0 flip=True", anderson(0.0, flip=True)),
                  ("Anderson B=2e-9 flip=False", anderson(2e-9)),
                  ("dimer B=0 flip=True", dim[0.0]),
                  ("dimer B=0.6e-8 s (detected)", dim[0.6e-8*s])):
    name = "o0_up" if "dimer" in label else "d_up"
    for G in ((0.0, 0.01) if "Anderson" in label else (0.0, 0.02)):
        rs, _ = run(st, G, "auto")
        rf, w = run(st, G, fixA(st))
        ra, _ = run(st, G, False)
        print("  %s Gamma %g: info[B] %r | now: su2=%s n_up %.6f | fix A: "
              "su2=%s n_up %.6f | su2=False %.6f"
              % (label, G, st.info["B"], rs.su2, nup(rs, name), rf.su2,
                 nup(rf, name), nup(ra, name)))

print("R6. fix B: absolute commutator against DEG_TOL*omega_N")
om = {}
for Lam in (2.0, 4.0):
    for nn in (40, 60):
        r, _ = run(anderson(0.0, flip=True), 0.01, False, keep=100,
                   Lambda=Lam, n=nn)
        om[(Lam, nn)] = r.omega_n[-1]
print("  DEG_TOL*omega_N:", {k: "%.1e" % (nrgspectral.DEG_TOL*v)
                             for k, v in om.items()})
rng = np.random.default_rng(0)
cases = [("Anderson B=0", anderson(0.0, flip=True)),
         ("dimer B=0", dim[0.0])]
# a Hubbard trimer with random hoppings, zero field
c = modes(6)
cu, cd = c[0::2], c[1::2]
Ht = 0.0
for i in range(3):
    Ht = Ht + 0.7*(cu[i].T @ cu[i]) @ (cd[i].T @ cd[i]) \
        - 0.35*(cu[i].T @ cu[i] + cd[i].T @ cd[i])
for i, j in ((0, 1), (1, 2), (0, 2)):
    tij = rng.uniform(0.1, 0.5)
    for cc in (cu, cd):
        h = cc[i].T @ cc[j]
        Ht = Ht + tij*(h + h.T)
E, F, ops = nrgspectral.dense_cluster_blocks(Ht, cu, cd, v=0,
                                             tips={"o2": 2})
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    cases.append(("Hubbard trimer B=0", nrgspectral.fermion_impurity_shell(
        E, F, ops)))
for label, st in cases:
    print("  %s: commutator rel/abs %s" % (label, comm(st)))
```

Observed at `865c8081`:

```
R1. Anderson U=1, flip=False, B=2e-9
  info[B] None, commutator rel/abs (3.999999989894577e-09, 1.9999999989472883e-09)
  Gamma 0: auto route su2=True n_up 0.500000 warn [] | abelian keep 200 n_up 0.000000 abelian keep 800 n_up 0.000000 abelian keep 1600 n_up 0.000000 | omega_N 1.97e-12, B/omega_N 1016
  Gamma 0.01: auto route su2=True n_up 0.500000 warn [] | abelian keep 200 n_up 0.010003 abelian keep 800 n_up 0.010022 abelian keep 1600 n_up 0.010022 | omega_N 1.97e-12, B/omega_N 1016
R2. B=1e-8, Gamma=0, flip=False
  U 1: spread 0.50, commutator (None, None), auto su2=False n_up 0.000000, abelian n_up 0.000000
  U 10: spread 5.00, commutator (2.0000001634807417e-09, 1.000000082740371e-08), auto su2=True n_up 0.500000, abelian n_up 0.000000
R3. ferromagnetic dimer, default flip=True
  B 6.526e-09: builder warnings ['fermion_impurity_shell: the spectra of 2Sz an'], info[B] None, commutator (8.485281341646568e-09, 9.229400391516784e-09)
    Gamma 0: abelian n_up(o0) 0.000000 | auto su2=True n_up(o0) 0.500000 warn []
    Gamma 0.02: abelian n_up(o0) 0.003291 | auto su2=True n_up(o0) 0.500000 warn []
  B 0.000e+00: builder warnings [], info[B] 0.0, commutator (2.056747316451486e-18, 2.237114317075739e-18)
    Gamma 0: abelian n_up(o0) 0.500000 | auto su2=True n_up(o0) 0.500000 warn []
    Gamma 0.02: abelian n_up(o0) 0.500000 | auto su2=True n_up(o0) 0.500000 warn []
R4. spin_cluster_shell, JK=-0.2 (ferromagnetic, the spin stays free)
  B 0e+00: abelian keep 200 (flip True) 0.084169; abelian keep 800 (flip True) 0.084170; nrgsu2 accepted 0.084169 (commutator 0.0e+00)
  B 1e-09: abelian keep 200 (flip False) 0.025011; abelian keep 800 (flip False) 0.025012; nrgsu2 accepted 0.084169 (commutator 5.0e-09)
  B 1e-06: abelian keep 200 (flip False) 0.024770; abelian keep 800 (flip False) 0.024770; nrgsu2 refused
R5. fix A (multiplets only for info[B] == 0.0) on field-free shells
  Anderson B=0 flip=False Gamma 0: info[B] None | now: su2=True n_up 0.500000 | fix A: su2=False n_up 0.500000 | su2=False 0.500000
  Anderson B=0 flip=False Gamma 0.01: info[B] None | now: su2=True n_up 0.500000 | fix A: su2=False n_up 0.016870 | su2=False 0.016870
  Anderson B=0 flip=True Gamma 0: info[B] 0.0 | now: su2=True n_up 0.500000 | fix A: su2=True n_up 0.500000 | su2=False 0.500000
  Anderson B=0 flip=True Gamma 0.01: info[B] 0.0 | now: su2=True n_up 0.500000 | fix A: su2=True n_up 0.500000 | su2=False 0.500000
  Anderson B=2e-9 flip=False Gamma 0: info[B] None | now: su2=True n_up 0.500000 | fix A: su2=False n_up 0.000000 | su2=False 0.000000
  Anderson B=2e-9 flip=False Gamma 0.01: info[B] None | now: su2=True n_up 0.500000 | fix A: su2=False n_up 0.010003 | su2=False 0.010003
  dimer B=0 flip=True Gamma 0: info[B] 0.0 | now: su2=True n_up 0.500000 | fix A: su2=True n_up 0.500000 | su2=False 0.500000
  dimer B=0 flip=True Gamma 0.02: info[B] 0.0 | now: su2=True n_up 0.500000 | fix A: su2=True n_up 0.500000 | su2=False 0.500000
  dimer B=0.6e-8 s (detected) Gamma 0: info[B] None | now: su2=True n_up 0.500000 | fix A: su2=False n_up 0.000000 | su2=False 0.000000
  dimer B=0.6e-8 s (detected) Gamma 0.02: info[B] None | now: su2=True n_up 0.500000 | fix A: su2=False n_up 0.003291 | su2=False 0.003291
R6. fix B: absolute commutator against DEG_TOL*omega_N
  DEG_TOL*omega_N: {(2.0, 40): '1.4e-10', (2.0, 60): '1.3e-13', (4.0, 40): '2.0e-16', (4.0, 60): '1.9e-22'}
  Anderson B=0: commutator rel/abs (0.0, 0.0)
  dimer B=0: commutator rel/abs (2.056747316451486e-18, 2.237114317075739e-18)
  Hubbard trimer B=0: commutator rel/abs (5.132905574427056e-16, 1.099064721078643e-15)
```

**Reviewer (CONFIRMED, NARROWED)**: every number holds. Struck: the
citation of the rule of `kondo.md` on the flip average, which is about
`_flip_symmetric` and not this code. What the code broke is its own
documentation (README section 8 of `docs/new_methods/su2_nrg/`, the
paragraph of `kondo.md` on the route, the ledger entry of the night),
which said a field stays on the abelian route. It is not finding T1 of
the 2026-12-13 record: case A uses `flip=False`, the escape T1's fix
offers, and the dimer sits above `FLIP_SPECTRUM_TOL`, where T1's fix
works. A tolerance relative to the scale the chain resolves (R6) is
refuted: DEG_TOL omega_N is 2e-16 at Lambda 4 and n 40 and 1.9e-22 at
n 60, below the rounding of the commutator of a symmetric trimer
(1.1e-15), so only the record can decide. One consequence of the fix
is left as a lead: a zero-field shell built with `flip=False` also goes
back to the abelian route, where it gives 0.016870 at Gamma = 0.01
instead of 0.5, wrong by symmetry, as before `865c8081`.

### 3. On a short chain `channel_critical_coupling` accepts a bracket that holds no critical point and returns 1.013 J1c

`bug` &middot; severity **LOW** &middot; CONFIRMED, NARROWED &middot; lens `nrg-exact`

**Status**: FIXED in 0a91f79c. Each end of the bracket must also be
nearer the Fermi liquid of its own channel (the levels at (J0, 0) and
at (0, J1)) than that of the other, or it raises. A refusal only; a
bracket that holds the critical point gives the same coupling. Pinned by
`tests/test_nrg_interleaved.py::test_a_bracket_without_the_critical_point_is_refused_on_a_short_chain`.

**Where**: `src/dmrgpy/nrgspectral.py` (`channel_critical_coupling`,
the guard on `CRITICAL_GAP` = 0.1).

The guard asked only that the two end spectra differ. At n = 16 an end
of the bracket [1.008, 1.092] J1c(16) is still in its crossover, so the
two ends differ (gap 0.447) although neither is the Fermi liquid of
channel 0, and the bisection returns 1.01263 J1c(16). The same bracket
raises at n = 24 and 40. The tests used the bracket around equal
couplings, which holds J1c.

**Expected**: a ValueError naming n.

Repro (a spin 1/2 on two channels, interleaved, Lambda 8, keep 300):

```python
"""Review of candidate 2: channel_critical_coupling accepts a bracket that
holds no critical point on a short chain. Spin 1/2 on two channels,
interleaved, Lambda 8, J0 = 0.4, rtol 1e-7.

C1. J1c(16) on the bracket around 0.4, then the bracket [1.008, 1.092]
    J1c(16) at n = 16; T of the last shell of n = 16.
C2. Entropy on n = 40 at J1c(16), at the returned coupling, at J1c(40),
    at temperatures from 1e-4 down, against T_16: is the returned
    coupling wrong where n = 16 resolves it, or only below T_16?
C3. A fixed-point check of each end: the lowest 16 levels of the last
    shell against those 4 shells earlier (n - 2 sites per chain, the
    same place in the period of 4), on the bad bracket and on the
    brackets of tests/test_nrg_interleaved.py."""
import sys
import time
import warnings
import numpy as np
from dmrgpy import nrgspectral
from dmrgpy.capabilities import ExperimentalWarning

warnings.simplefilter("ignore", ExperimentalWarning)
SZ, SP = np.diag([0.5, -0.5]), np.array([[0.0, 1.0], [0.0, 0.0]])
H0, labs, sp = np.zeros((2, 2)), [1, -1], [(SZ, SP)]*2

def thermo(J1, n, keep=300, z=0.0):
    return nrgspectral.channel_thermo(H0, labs, sp, [0.4, J1], n=n,
                                      Lambda=8.0, keep=keep, z=z,
                                      beta_bar=1.5, step="interleaved")

def levels(J1, n, keep=300, z=0.0, nlev=16):
    lev = thermo(J1, n, keep, z)["levels"]
    return np.sort(np.concatenate(list(lev.values())))[:nlev]

def crit(J1, n, detune, keep=300, z=0.0, rtol=1e-7):
    try:
        return nrgspectral.channel_critical_coupling(
            H0, labs, sp, [0.4, J1], n=n, Lambda=8.0, keep=keep, z=z,
            rtol=rtol, detune=detune)
    except ValueError as e:
        return None, str(e)[:70]

def fixed_point(J1, n, keep=300, z=0.0):
    a, b = levels(J1, n, keep, z), levels(J1, n - 2, keep, z)
    m = min(len(a), len(b))
    return float(np.max(np.abs(a[:m] - b[:m])))

part = sys.argv[1] if len(sys.argv) > 1 else "all"
if part in ("all", "c12"):
    J16, i16 = crit(0.4, 16, 0.05)
    J40, i40 = crit(0.4, 40, 0.05)
    Jb, ib = crit(1.05*J16, 16, 0.04)
    th16 = thermo(J16, 16)
    print("C1. J1c(16) %.7f (gap %.3f), J1c(40) %.7f, J1c(16)/J1c(40) "
          "%.6f" % (J16, i16["gap"], J40, J16/J40))
    print("    bracket [%.5f, %.5f] at n 16: returned %.7f = %.5f J1c(16), "
          "gap %.3f" % (1.008*J16, 1.092*J16, Jb, Jb/J16, ib["gap"]))
    print("    T of the last shell of n = 16: %.2e (omega %.2e)"
          % (th16["T"][-1], th16["omega"][-1]))
    print("C2. entropy on n = 40 (shell average over 4)")
    S = {}
    for k, J in (("J1c(16)", J16), ("returned", Jb), ("J1c(40)", J40)):
        th = thermo(J, 40)
        T, S[k] = nrgspectral.shell_average(th["T"], th["S_imp"], 4)
    for Tr in (1e-4, 1e-5, 1e-6, 3e-7, 1e-7, th16["T"][-1], 1e-8):
        i = np.argmin(np.abs(np.log(T/Tr)))
        print("    T %.1e: %s; ln sqrt 2 = %.4f" % (
            T[i], ", ".join("%s %.4f" % (k, v[i]) for k, v in S.items()),
            0.5*np.log(2.0)))
    print("C3. fixed-point distance of each end (levels at n against n - 2)")
    for lab, n, lo, hi in (
            ("bad bracket n 16", 16, 1.008*J16, 1.092*J16),
            ("good bracket n 16", 16, 0.95*0.4, 1.05*0.4),
            ("bad bracket n 24", 24, 1.008*J16, 1.092*J16),
            ("test n 40 keep 300 z 0", 40, 0.38, 0.42)):
        t0 = time.time()
        print("    %s: lower end %.3f, upper end %.3f (%.0f s)"
              % (lab, fixed_point(lo, n), fixed_point(hi, n),
                 time.time() - t0))
    sys.stdout.flush()
if part in ("all", "c3k"):
    for z in (0.0, 0.5):
        t0 = time.time()
        print("    test n 34 keep 1000 z %.1f: lower end %.3f, upper end "
              "%.3f (%.0f s)" % (z, fixed_point(0.38, 34, 1000, z),
                                 fixed_point(0.42, 34, 1000, z),
                                 time.time() - t0))
        sys.stdout.flush()
if part in ("all", "c4"):
    # C4. Each end against the two Fermi liquids: FL0 = [J0, 0] (channel 0
    # screens, channel 1 free), FL1 = [0, J0] (channel 1 screens). The
    # lower end of a bracket that holds J1c is nearer FL0, the upper end
    # nearer FL1.
    J16 = 0.3893635 # J1c(16) of part c12
    print("C4. distance of each end to FL0 = [0.4, 0] and FL1 = [0, 0.4]")

    def dist(J0, J1, n, keep, z, ref):
        a = np.sort(np.concatenate(list(nrgspectral.channel_thermo(
            H0, labs, sp, [J0, J1], n=n, Lambda=8.0, keep=keep, z=z,
            beta_bar=1.5, step="interleaved")["levels"].values())))[:16]
        m = min(len(a), len(ref))
        return float(np.max(np.abs(a[:m] - ref[:m])))

    for lab, n, keep, z, lo, hi in (
            ("bad bracket n 16", 16, 300, 0.0, 1.008*J16, 1.092*J16),
            ("good bracket n 16", 16, 300, 0.0, 0.38, 0.42),
            ("test n 40 keep 300 z 0", 40, 300, 0.0, 0.38, 0.42),
            ("test n 34 keep 1000 z 0", 34, 1000, 0.0, 0.38, 0.42),
            ("test n 34 keep 1000 z 0.5", 34, 1000, 0.5, 0.38, 0.42)):
        refs = []
        for J in ((0.4, 0.0), (0.0, 0.4)):
            refs.append(np.sort(np.concatenate(list(nrgspectral.channel_thermo(
                H0, labs, sp, list(J), n=n, Lambda=8.0, keep=keep, z=z,
                beta_bar=1.5, step="interleaved")["levels"].values())))[:16])
        d = [[dist(0.4, J1, n, keep, z, r) for r in refs] for J1 in (lo, hi)]
        print("    %s: lower end to FL0 %.3f, to FL1 %.3f | upper end to FL0 "
              "%.3f, to FL1 %.3f" % (lab, d[0][0], d[0][1], d[1][0], d[1][1]))
        sys.stdout.flush()
```

Observed at `865c8081`:

```
C1. J1c(16) 0.3893635 (gap 0.634), J1c(40) 0.3904820, J1c(16)/J1c(40) 0.997135
    bracket [0.39248, 0.42518] at n 16: returned 0.3942828 = 1.01263 J1c(16), gap 0.447
    T of the last shell of n = 16: 3.01e-07 (omega 4.51e-07)
C2. entropy on n = 40 (shell average over 4)
    T 9.2e-05: J1c(16) 0.4116, returned 0.4069, J1c(40) 0.4116; ln sqrt 2 = 0.3466
    T 1.1e-05: J1c(16) 0.3618, returned 0.3387, J1c(40) 0.3644; ln sqrt 2 = 0.3466
    T 8.5e-07: J1c(16) 0.3182, returned 0.1854, J1c(40) 0.3504; ln sqrt 2 = 0.3466
    T 3.0e-07: J1c(16) 0.2915, returned 0.0968, J1c(40) 0.3494; ln sqrt 2 = 0.3466
    T 1.1e-07: J1c(16) 0.2100, returned 0.0445, J1c(40) 0.3489; ln sqrt 2 = 0.3466
    T 3.0e-07: J1c(16) 0.2915, returned 0.0968, J1c(40) 0.3494; ln sqrt 2 = 0.3466
    T 7.9e-09: J1c(16) 0.0424, returned 0.0035, J1c(40) 0.3486; ln sqrt 2 = 0.3466
C3. fixed-point distance of each end (levels at n against n - 2)
    bad bracket n 16: lower end 0.216, upper end 0.027 (1 s)
    good bracket n 16: lower end 0.286, upper end 0.037 (1 s)
    bad bracket n 24: lower end 0.002, upper end 0.000 (1 s)
    test n 40 keep 300 z 0: lower end 0.000, upper end 0.000 (2 s)
    test n 34 keep 1000 z 0.0: lower end 0.000, upper end 0.000 (13 s)
    test n 34 keep 1000 z 0.5: lower end 0.000, upper end 0.000 (14 s)
C4. distance of each end to FL0 = [0.4, 0] and FL1 = [0, 0.4]
    bad bracket n 16: lower end to FL0 1.088, to FL1 0.451 | upper end to FL0 0.641, to FL1 0.004
    good bracket n 16: lower end to FL0 0.060, to FL1 0.635 | upper end to FL0 0.642, to FL1 0.005
    test n 40 keep 300 z 0: lower end to FL0 0.000, to FL1 0.637 | upper end to FL0 0.637, to FL1 0.000
    test n 34 keep 1000 z 0: lower end to FL0 0.000, to FL1 0.637 | upper end to FL0 0.637, to FL1 0.000
    test n 34 keep 1000 z 0.5: lower end to FL0 0.000, to FL1 0.637 | upper end to FL0 0.637, to FL1 0.000
```

**Reviewer (CONFIRMED, NARROWED)**: struck, the hunter's headline that
the returned coupling has entropy 0.0035 at T = 7.9e-9: that is below
the last shell of n = 16 (T_16 = 3.0e-7), where J1c(16) itself gives
0.042. At T_16 the returned coupling gives 0.097 against 0.292 at
J1c(16). The hunter's fix, a fixed-point check of each end (C3), also
refuses the good bracket at n = 16 (0.286 against 0.216 for the bad
one). The distance to the two Fermi liquids (C4) separates them: the
lower end of the bad bracket is 1.088 from FL0 and 0.451 from FL1, the
good one 0.060 and 0.635, and the brackets of the tests 0.000 and 0.637.

### 4. The inline TASK cache of a cluster head ignores `set_task_precision` and the backend: after a single-precision run warns "run it in double", a call in double on the same head returns the single poles with no warning

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED, NARROWED &middot; lens `nrg-mps`

**Status**: FIXED in cb4fa940. `tip_task_poles` keys its cache on the head
with `_tip_task_key` plus `_run_setting()`, the backend and the
precision the run takes ("double" on NumPy). `_tip_task_key` itself is
unchanged, since it is also the key of the saved inputs of the deferred
route. NUMBERS CHANGE only for a call in double after one in single on
the same head (`docs/numerical_changes.md`). Pinned by
`tests/test_nrgclustermps_deferred_task.py::test_a_call_in_double_after_one_in_single_runs_task_again`.

**Where**: `src/dmrgpy/nrgclustermps.py` (`tip_task_poles` and
`_tip_task_key`: the key is u, nkry, tol, the join, T, b, the head
energy and maxm), `src/dmrgpy/nrgmps.py` (`task_poles_from_inputs`
reads the precision at run time).

`tip_task_poles` keeps the TASK result on the head so that a scan over
keep on one head runs TASK once. The precision of the products, set by
`pyitensor.backend.set_task_precision`, and the backend are read when
the run starts and are not in the key. So after a run in single on a
device whose check warns, naming `set_task_precision("double")`, the
next `head_tail_poles` on the same head runs no TASK at all, on JAX in
double and on NumPy alike, and returns the single poles of the head and
of the half head, with no warning. The single-precision tests go
through `finish_task`, which has no cache, or call
`task_poles_from_inputs` with `precision=` given.

**Expected**: a call after `set_task_precision("double")` runs TASK in
double.

Repro (the hunter's probe, a constant C added to the cluster
Hamiltonian, which moves E0 and not the spectrum and makes the error of
single products visible; JAX on the CPU; steps 5 and 6 are the review):

```python
"""Review of F1 and F2 (lens nrg-mps). The probe of the hunter (r11): the
dimer of the tests on NH Wilson sites, a core energy C added to H, JAX on
the CPU. Steps:
 1. single, inline, on the head (fills the TASK cache of the head)
 2. double, inline, same head (the hunter's claim: served from the cache)
 3. double, deferred route on the same head (head_tail_poles(task="defer")
    then finish_task): does it avoid the cache?
 4. the reference: double, inline, cache dropped
 5. the hunter's fix as worded: (backend, precision) appended to
    _tip_task_key; stage 1 on NumPy in double, the finish on JAX in single
    (the GPU job of mps_gpu_plan.md): does the finish still run?
 6. a narrower fix: the key of the inline cache only (tip_task_poles),
    _tip_task_key unchanged: single inline then double inline on a new head.
F2: what info carries of the single check, and whether another certificate
fails in the same run."""
import os, sys, warnings, copy
sys.path.insert(0, "/l/ladovj1/night/hunt/tests")
import numpy as np
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)
from dmrgpy import nrgclustermps as ncm, nrgmps, nrgspectral
from dmrgpy.pyitensor import backend
from test_impurity_cluster_nrg import CLUSTERS
from test_nrgclustermps import TD, hcluster, wilson

C, NH, MAXM, K0 = -3e4, 7, 96, 1
base = hcluster(CLUSTERS["dimer"])

def hc(fc, pos):
    return base(fc, pos) + C

def head(seed=0):
    np.random.seed(seed)
    eps, t = wilson(NH)
    fc = ncm.cluster_head_chain(hc, [1.0, 0.0], TD, eps, t, mu=0.3,
                                itensor_version=3, maxm=MAXM, nsweeps=10)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        c, e0 = ncm.sector_state(fc, NH + 2)
    print("head energy %.10f" % e0)
    return c

TIPS = {"o0": 0}
KW = dict(keep=300, Lambda=2.0, info=True, check_basis=True)
runs, checks = [], []
real_run = nrgmps.task_poles_from_inputs

def counted(*a, **kw):
    runs.append(backend.task_precision() + "/" + backend.backend_name())
    return real_run(*a, **kw)

nrgmps.task_poles_from_inputs = counted
real_check = nrgmps._single_precision_check

def spy(*a, **kw):
    out = real_check(*a, **kw)
    checks.append(out)
    return out

nrgmps._single_precision_check = spy

def find(d, words, path="info"):
    """paths in a nested dict/list whose key contains one of words"""
    out = []
    if isinstance(d, dict):
        for k, v in d.items():
            if any(w in str(k) for w in words):
                out.append(path + "[%r]" % (k,))
            out += find(v, words, path + "[%r]" % (k,))
    elif isinstance(d, (list, tuple)):
        for i, v in enumerate(d):
            out += find(v, words, path + "[%d]" % i)
    return out

def report(label, info, wl):
    msgs = [str(w.message) for w in wl
            if "ExperimentalWarning" not in type(w.message).__name__]
    single = [m for m in msgs if "set_task_precision" in m]
    print("%-40s TASK runs %s | warnings naming set_task_precision %d | "
          "converged %s | basis_change %.6f | handover_change %.6f"
          % (label, runs, len(single), info["converged"],
             info["basis_change"]["max"], info["handover_change"]["max"]))
    print("   paths in info naming precision/far_band/single:",
          find(info, ("precision", "far_band", "single")))
    print("   task_krylov o0_up converged %s, keys %s"
          % (info["task_krylov"]["o0_up"]["converged"],
             sorted(info["task_krylov"]["o0_up"])))
    for x in checks:
        print("   check: error %.4g bound %.1g" % (x["error"], x["bound"]))
    for m in msgs:
        if m.startswith("head_tail_poles") or m.startswith("task_poles"):
            print("   warning:", m[:150])

def inline(c, label, name, prec):
    runs.clear()
    checks.clear()
    backend.set_backend(name)
    backend.set_task_precision(prec)
    try:
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            r, info = ncm.head_tail_poles(c, K0, TIPS, **KW)
    finally:
        backend.set_backend("numpy")
        backend.set_task_precision("double")
    report(label, info, wl)
    return r, info

def deferred(c, label, name1, prec1, name2, prec2):
    runs.clear()
    checks.clear()
    backend.set_backend(name1)
    backend.set_task_precision(prec1)
    try:
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            pending = ncm.head_tail_poles(c, K0, TIPS, task="defer", **KW)
        backend.set_backend(name2)
        backend.set_task_precision(prec2)
        with warnings.catch_warnings(record=True) as wl2:
            warnings.simplefilter("always")
            r, info = ncm.finish_task(pending)
    finally:
        backend.set_backend("numpy")
        backend.set_task_precision("double")
    report(label, info, list(wl) + list(wl2))
    return r, info

def drop(c):
    c.__dict__.pop("_tip_task_cache", None)
    for ch in c.__dict__.get("head_half", {}).values():
        ch.__dict__.pop("_tip_task_cache", None)

k = "o0_up"
c = head()
r1, i1 = inline(c, "1. single, JAX, inline", "jax", "single")
r2, i2 = inline(c, "2. double, JAX, inline, same head", "jax", "double")
r3, i3 = deferred(c, "3. double, JAX, deferred, same head", "jax", "double",
                  "jax", "double")
drop(c)
r4, i4 = inline(c, "4. double, JAX, inline, cache dropped", "jax", "double")
es = ncm._check_grid(c, r1.tail)
A = {n: nrgspectral.curve(es, *r.by_operator[k], b=ncm.CHECK_B)
     for n, r in (("1", r1), ("2", r2), ("3", r3), ("4", r4))}
pk = np.max(np.abs(A["4"]))
for n in ("1", "2", "3"):
    print("max|A%s - A4|/peak = %.3e" % (n, np.max(np.abs(A[n] - A["4"]))/pk))
print("poles of 2 equal to those of 1 to the bit:",
      np.array_equal(r1.by_operator[k][0], r2.by_operator[k][0])
      and np.array_equal(r1.by_operator[k][1], r2.by_operator[k][1]))
print("TASK_TOL %.1e, TASK_TOL/10 %.1e, SINGLE_SHARE*TASK_TOL %.1e"
      % (ncm.TASK_TOL, ncm.TASK_TOL/10, nrgmps.SINGLE_SHARE*ncm.TASK_TOL))

print("\n--- 5. the hunter's fix as worded: (backend, precision) in "
      "_tip_task_key")
real_key = ncm._tip_task_key

def key_with_precision(*a):
    return real_key(*a) + (backend.backend_name(), backend.task_precision())

ncm._tip_task_key = key_with_precision
drop(c)
try:
    deferred(c, "5. stage 1 NumPy double, finish JAX single", "numpy",
             "double", "jax", "single")
except Exception as err:
    print("5. finish refused: %s: %s" % (type(err).__name__, str(err)[:300]))
ncm._tip_task_key = real_key

print("\n--- 6. a narrower fix: the key of the inline cache only")
real_tip = ncm.tip_task_poles

def tip_task_poles(c, u, nkry=90, tol=None, w_join=None, window=None,
                   join="fade", T=0.0, b=ncm.CHECK_B):
    key = real_key(u, nkry, tol, w_join, window, join, T, b,
                   getattr(c, "head_energy", None), c.maxm) + (
        backend.backend_name(), backend.task_precision())
    cache = c.__dict__.setdefault("_tip_task_cache", {})
    if key in cache:
        return copy.deepcopy(cache[key])
    out = ncm._tip_task_run(ncm._head_task_inputs(c, [u]), u, nkry, tol,
                            w_join, window, join, T, b)
    cache[key] = copy.deepcopy(out)
    return out

ncm.tip_task_poles = tip_task_poles
drop(c)
r6a, _ = inline(c, "6a. single, JAX, inline (narrow fix)", "jax", "single")
r6b, _ = inline(c, "6b. double, JAX, inline, same head (narrow fix)", "jax",
                "double")
r6c, _ = inline(c, "6c. double, JAX, inline again (cache hit expected)",
                "jax", "double")
r6d, _ = deferred(c, "6d. stage 1 NumPy double, finish JAX single", "numpy",
                  "double", "jax", "single")
for n, r in (("6a", r6a), ("6b", r6b), ("6c", r6c), ("6d", r6d)):
    a = nrgspectral.curve(es, *r.by_operator[k], b=ncm.CHECK_B)
    print("max|A%s - A4|/peak = %.3e" % (n, np.max(np.abs(a - A["4"]))/pk))
ncm.tip_task_poles = real_tip
```

Observed at `865c8081`, C = -3e4:

```
dmrgpy from /l/ladovj1/night/hunt/src/dmrgpy/__init__.py
head energy -30002.6208282390
1. single, JAX, inline                   TASK runs ['single/jax', 'single/jax', 'single/jax', 'single/jax'] | warnings naming set_task_precision 2 | converged True | basis_change 0.013863 | handover_change 0.015888
   paths in info naming precision/far_band/single: []
   task_krylov o0_up converged True, keys ['blocks', 'change', 'checks', 'converged', 'exhausted', 'held', 'nkry', 'residual', 'stopped', 'tol']
   check: error 0.01135 bound 0.0003
   check: error 0.01197 bound 0.0003
   check: error 0.01437 bound 0.0003
   check: error 0.01269 bound 0.0003
   warning: task_poles: the single-precision products of TASK on the device move the curve by about 0.011 of its peak (the error 0.00018 of the projected matrix o
   warning: task_poles: the single-precision products of TASK on the device move the curve by about 0.012 of its peak (the error 0.00019 of the projected matrix o
2. double, JAX, inline, same head        TASK runs [] | warnings naming set_task_precision 0 | converged True | basis_change 0.013863 | handover_change 0.015888
   paths in info naming precision/far_band/single: []
   task_krylov o0_up converged True, keys ['blocks', 'change', 'checks', 'converged', 'exhausted', 'held', 'nkry', 'residual', 'stopped', 'tol']
3. double, JAX, deferred, same head      TASK runs ['double/jax', 'double/jax', 'double/jax', 'double/jax'] | warnings naming set_task_precision 0 | converged True | basis_change 0.013865 | handover_change 0.015890
   paths in info naming precision/far_band/single: []
   task_krylov o0_up converged True, keys ['blocks', 'change', 'checks', 'converged', 'exhausted', 'held', 'nkry', 'residual', 'stopped', 'tol']
4. double, JAX, inline, cache dropped    TASK runs ['double/jax', 'double/jax', 'double/jax', 'double/jax'] | warnings naming set_task_precision 0 | converged True | basis_change 0.013865 | handover_change 0.015890
   paths in info naming precision/far_band/single: []
   task_krylov o0_up converged True, keys ['blocks', 'change', 'checks', 'converged', 'exhausted', 'held', 'nkry', 'residual', 'stopped', 'tol']
max|A1 - A4|/peak = 8.403e-04
max|A2 - A4|/peak = 8.403e-04
max|A3 - A4|/peak = 0.000e+00
poles of 2 equal to those of 1 to the bit: True
TASK_TOL 3.0e-03, TASK_TOL/10 3.0e-04, SINGLE_SHARE*TASK_TOL 3.0e-04

--- 5. the hunter's fix as worded: (backend, precision) in _tip_task_key
5. finish refused: ValueError: finish_task: the TASK inputs of orbital 0 were saved for (0, 90, 0.003, 0.28995936745995293, 2.0, 'fade', 0.0, 0.5, -30002.620828239003, 96, 'numpy', 'double'), and the finish asks for (0, 90, 0.003, 0.28995936745995293, 2.0, 'fade', 0.0, 0.5, -30002.620828239003, 96, 'jax', 'single') (u, nkry, task

--- 6. a narrower fix: the key of the inline cache only
6a. single, JAX, inline (narrow fix)     TASK runs ['single/jax', 'single/jax', 'single/jax', 'single/jax'] | warnings naming set_task_precision 2 | converged True | basis_change 0.013863 | handover_change 0.015888
   paths in info naming precision/far_band/single: []
   task_krylov o0_up converged True, keys ['blocks', 'change', 'checks', 'converged', 'exhausted', 'held', 'nkry', 'residual', 'stopped', 'tol']
   check: error 0.01135 bound 0.0003
   check: error 0.01197 bound 0.0003
   check: error 0.01437 bound 0.0003
   check: error 0.01269 bound 0.0003
   warning: task_poles: the single-precision products of TASK on the device move the curve by about 0.011 of its peak (the error 0.00018 of the projected matrix o
   warning: task_poles: the single-precision products of TASK on the device move the curve by about 0.012 of its peak (the error 0.00019 of the projected matrix o
6b. double, JAX, inline, same head (narrow fix) TASK runs ['double/jax', 'double/jax', 'double/jax', 'double/jax'] | warnings naming set_task_precision 0 | converged True | basis_change 0.013865 | handover_change 0.015890
   paths in info naming precision/far_band/single: []
   task_krylov o0_up converged True, keys ['blocks', 'change', 'checks', 'converged', 'exhausted', 'held', 'nkry', 'residual', 'stopped', 'tol']
6c. double, JAX, inline again (cache hit expected) TASK runs [] | warnings naming set_task_precision 0 | converged True | basis_change 0.013865 | handover_change 0.015890
   paths in info naming precision/far_band/single: []
   task_krylov o0_up converged True, keys ['blocks', 'change', 'checks', 'converged', 'exhausted', 'held', 'nkry', 'residual', 'stopped', 'tol']
6d. stage 1 NumPy double, finish JAX single TASK runs ['single/jax', 'single/jax', 'single/jax', 'single/jax'] | warnings naming set_task_precision 2 | converged True | basis_change 0.013863 | handover_change 0.015888
   paths in info naming precision/far_band/single: []
   task_krylov o0_up converged True, keys ['blocks', 'change', 'checks', 'converged', 'exhausted', 'held', 'nkry', 'residual', 'stopped', 'tol']
   check: error 0.01135 bound 0.0003
   check: error 0.01197 bound 0.0003
   check: error 0.01437 bound 0.0003
   check: error 0.01269 bound 0.0003
   warning: task_poles: the single-precision products of TASK on the device move the curve by about 0.011 of its peak (the error 0.00018 of the projected matrix o
   warning: task_poles: the single-precision products of TASK on the device move the curve by about 0.012 of its peak (the error 0.00019 of the projected matrix o
max|A6a - A4|/peak = 8.403e-04
max|A6b - A4|/peak = 0.000e+00
max|A6c - A4|/peak = 0.000e+00
max|A6d - A4|/peak = 8.403e-04
```

At C = 0 (`v1b_cache_review_C.py` is the script above with C read from
the command line), where the single run passes its own check:

```
dmrgpy from /l/ladovj1/night/hunt/src/dmrgpy/__init__.py
C = 0.0
head energy -2.6208282390
1. single, JAX, inline                   TASK runs ['single/jax', 'single/jax', 'single/jax', 'single/jax'] | warnings naming set_task_precision 0 | converged True | basis_change 0.013865 | handover_change 0.015890
   paths in info naming precision/far_band/single: []
   task_krylov o0_up converged True, keys ['blocks', 'change', 'checks', 'converged', 'exhausted', 'held', 'nkry', 'residual', 'stopped', 'tol']
   check: error 6.654e-07 bound 0.0003
   check: error 6.562e-07 bound 0.0003
   check: error 7.233e-07 bound 0.0003
   check: error 7.192e-07 bound 0.0003
2. double, JAX, inline, same head        TASK runs [] | warnings naming set_task_precision 0 | converged True | basis_change 0.013865 | handover_change 0.015890
   paths in info naming precision/far_band/single: []
   task_krylov o0_up converged True, keys ['blocks', 'change', 'checks', 'converged', 'exhausted', 'held', 'nkry', 'residual', 'stopped', 'tol']
3. double, JAX, deferred, same head      TASK runs ['double/jax', 'double/jax', 'double/jax', 'double/jax'] | warnings naming set_task_precision 0 | converged True | basis_change 0.013865 | handover_change 0.015890
   paths in info naming precision/far_band/single: []
   task_krylov o0_up converged True, keys ['blocks', 'change', 'checks', 'converged', 'exhausted', 'held', 'nkry', 'residual', 'stopped', 'tol']
4. double, JAX, inline, cache dropped    TASK runs ['double/jax', 'double/jax', 'double/jax', 'double/jax'] | warnings naming set_task_precision 0 | converged True | basis_change 0.013865 | handover_change 0.015890
   paths in info naming precision/far_band/single: []
   task_krylov o0_up converged True, keys ['blocks', 'change', 'checks', 'converged', 'exhausted', 'held', 'nkry', 'residual', 'stopped', 'tol']
max|A1 - A4|/peak = 6.322e-08
max|A2 - A4|/peak = 6.322e-08
max|A3 - A4|/peak = 0.000e+00
poles of 2 equal to those of 1 to the bit: True
TASK_TOL 3.0e-03, TASK_TOL/10 3.0e-04, SINGLE_SHARE*TASK_TOL 3.0e-04

--- 5. the hunter's fix as worded: (backend, precision) in _tip_task_key
5. finish refused: ValueError: finish_task: the TASK inputs of orbital 0 were saved for (0, 90, 0.003, 0.28995936745995293, 2.0, 'fade', 0.0, 0.5, -2.620828238991184, 96, 'numpy', 'double'), and the finish asks for (0, 90, 0.003, 0.28995936745995293, 2.0, 'fade', 0.0, 0.5, -2.620828238991184, 96, 'jax', 'single') (u, nkry, task_t

--- 6. a narrower fix: the key of the inline cache only
6a. single, JAX, inline (narrow fix)     TASK runs ['single/jax', 'single/jax', 'single/jax', 'single/jax'] | warnings naming set_task_precision 0 | converged True | basis_change 0.013865 | handover_change 0.015890
   paths in info naming precision/far_band/single: []
   task_krylov o0_up converged True, keys ['blocks', 'change', 'checks', 'converged', 'exhausted', 'held', 'nkry', 'residual', 'stopped', 'tol']
   check: error 6.654e-07 bound 0.0003
   check: error 6.562e-07 bound 0.0003
   check: error 7.233e-07 bound 0.0003
   check: error 7.192e-07 bound 0.0003
6b. double, JAX, inline, same head (narrow fix) TASK runs ['double/jax', 'double/jax', 'double/jax', 'double/jax'] | warnings naming set_task_precision 0 | converged True | basis_change 0.013865 | handover_change 0.015890
   paths in info naming precision/far_band/single: []
   task_krylov o0_up converged True, keys ['blocks', 'change', 'checks', 'converged', 'exhausted', 'held', 'nkry', 'residual', 'stopped', 'tol']
6c. double, JAX, inline again (cache hit expected) TASK runs [] | warnings naming set_task_precision 0 | converged True | basis_change 0.013865 | handover_change 0.015890
   paths in info naming precision/far_band/single: []
   task_krylov o0_up converged True, keys ['blocks', 'change', 'checks', 'converged', 'exhausted', 'held', 'nkry', 'residual', 'stopped', 'tol']
6d. stage 1 NumPy double, finish JAX single TASK runs ['single/jax', 'single/jax', 'single/jax', 'single/jax'] | warnings naming set_task_precision 0 | converged True | basis_change 0.013865 | handover_change 0.015890
   paths in info naming precision/far_band/single: []
   task_krylov o0_up converged True, keys ['blocks', 'change', 'checks', 'converged', 'exhausted', 'held', 'nkry', 'residual', 'stopped', 'tol']
   check: error 6.654e-07 bound 0.0003
   check: error 6.562e-07 bound 0.0003
   check: error 7.233e-07 bound 0.0003
   check: error 7.192e-07 bound 0.0003
max|A6a - A4|/peak = 6.322e-08
max|A6b - A4|/peak = 0.000e+00
max|A6c - A4|/peak = 0.000e+00
max|A6d - A4|/peak = 6.322e-08
```

On the RTX A2000 (`--gpu 4G`, the hunter's script without step 2a and
without the spy on the check):

```python
"""Lead 1 and 2: the inline TASK cache of a cluster head is keyed without the
precision of set_task_precision, and the verdict of the single-precision check
does not reach info["converged"].

Dimer head of test_nrgclustermps_task_stop.head (6 Wilson sites, maxm 32,
Nf = 8), with a core energy C added to the cluster Hamiltonian (a constant,
which moves E0 and not the spectrum). JAX on the CPU (no card), which
TangentSpace counts as a device."""
import os, sys, warnings, copy
sys.path.insert(0, "/l/ladovj1/night/hunt/tests")
import numpy as np
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)
from dmrgpy import nrgclustermps as ncm, nrgmps, nrgspectral
from dmrgpy.pyitensor import backend
from test_impurity_cluster_nrg import CLUSTERS
from test_nrgclustermps import TD, hcluster, wilson

C = float(sys.argv[1]) if len(sys.argv) > 1 else -3e4
VERSION = 3 if (len(sys.argv) < 3 or sys.argv[2] == "3") else "python"
NH, MAXM, K0 = (int(x) for x in (sys.argv[3:6] if len(sys.argv) > 5 else (6, 32, 1)))
CHECK = len(sys.argv) > 6 and sys.argv[6] == "check"
print("nh", NH, "maxm", MAXM, "k0", K0, "check_basis", CHECK)
print("C =", C, "version", VERSION)
base = hcluster(CLUSTERS["dimer"])

def hc(fc, pos):
    return base(fc, pos) + C   # a core energy: C times the identity

np.random.seed(0)
eps, t = wilson(NH)
fc = ncm.cluster_head_chain(hc, [1.0, 0.0], TD, eps, t, mu=0.3,
                            itensor_version=VERSION, maxm=MAXM, nsweeps=10)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    c, e0 = ncm.sector_state(fc, NH + 2)
print("head energy", e0)
TIPS = {"o0": 0}
KW = dict(keep=300, Lambda=2.0, info=True, check_basis=CHECK)
runs = []
real = nrgmps.task_poles_from_inputs

def counted(*a, **kw):
    runs.append(backend.task_precision())
    return real(*a, **kw)

nrgmps.task_poles_from_inputs = counted

def call(label):
    runs.clear()
    backend.set_backend("jax")
    try:
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            r, info = ncm.head_tail_poles(c, K0, TIPS, **KW)
    finally:
        backend.set_backend("numpy")
    msgs = [str(w.message) for w in wl if "ExperimentalWarning" not in
            type(w.message).__name__]
    single = [m for m in msgs if "set_task_precision" in m]
    print("%-34s TASK runs %s, warnings naming set_task_precision: %d, "
          "converged %s, task_krylov converged %s, basis_change %s, "
          "handover_change %.3g"
          % (label, runs, len(single), info["converged"],
             info["task_krylov"]["o0_up"]["converged"],
             None if info["basis_change"] is None else
             "%.3g" % info["basis_change"]["max"],
             info["handover_change"]["max"]))
    print("   info keys:", sorted(info))
    for m in single[:1]:
        print("   warning:", m[:200])
    for m in msgs:
        if m.startswith("head_tail_poles"):
            print("   other warning:", m[:160])
    return r, info

es = None
backend.set_task_precision("single")
r1, i1 = call("1. single, inline")
backend.set_task_precision("double")
r2, i2 = call("2. double, same head")
c.__dict__.pop("_tip_task_cache", None)
for ch in c.__dict__.get("head_half", {}).values():
    ch.__dict__.pop("_tip_task_cache", None)
r3, i3 = call("3. double, cache dropped")

es = ncm._check_grid(c, r1.tail)
k = "o0_up"
A1, A2, A3 = (nrgspectral.curve(es, *r.by_operator[k], b=ncm.CHECK_B)
              for r in (r1, r2, r3))
peak = np.max(np.abs(A3))
print("poles of 2 equal to those of 1, to the bit:",
      np.array_equal(r1.by_operator[k][0], r2.by_operator[k][0])
      and np.array_equal(r1.by_operator[k][1], r2.by_operator[k][1]))
print("max|A1 - A3|/peak = %.3e (single against double)"
      % (np.max(np.abs(A1 - A3))/peak))
print("max|A2 - A3|/peak = %.3e (the double call on the cached head "
      "against double)" % (np.max(np.abs(A2 - A3))/peak))
print("TASK_TOL/10 = %.1e, SINGLE_SHARE*TASK_TOL = %.1e"
      % (ncm.TASK_TOL/10, nrgmps.SINGLE_SHARE*ncm.TASK_TOL))
print("keys of a TASK dict of the result:", sorted(r1.task[k]))
```

```
dmrgpy from /l/ladovj1/night/hunt/src/dmrgpy/__init__.py
nh 7 maxm 96 k0 1 check_basis True
C = -30000.0 version 3
head energy -30002.620828239003
1. single, inline                  TASK runs ['single', 'single', 'single', 'single'], warnings naming set_task_precision: 2, converged True, task_krylov converged True, basis_change 0.0139, handover_change 0.0159
   info keys: ['basis_change', 'bounds', 'converged', 'cost', 'ecut_next', 'ecut_next_min', 'handover_change', 'tail_against_task', 'tail_weight', 'task_krylov', 'task_missing']
   warning: task_poles: the single-precision products of TASK on the device move the curve by about 0.01 of its peak (the error 0.00016 of the projected matrix over the width 0.016 of its narrowest line), above 0
2. double, same head               TASK runs [], warnings naming set_task_precision: 0, converged True, task_krylov converged True, basis_change 0.0139, handover_change 0.0159
   info keys: ['basis_change', 'bounds', 'converged', 'cost', 'ecut_next', 'ecut_next_min', 'handover_change', 'tail_against_task', 'tail_weight', 'task_krylov', 'task_missing']
3. double, cache dropped           TASK runs ['double', 'double', 'double', 'double'], warnings naming set_task_precision: 0, converged True, task_krylov converged True, basis_change 0.0139, handover_change 0.0159
   info keys: ['basis_change', 'bounds', 'converged', 'cost', 'ecut_next', 'ecut_next_min', 'handover_change', 'tail_against_task', 'tail_weight', 'task_krylov', 'task_missing']
poles of 2 equal to those of 1, to the bit: True
max|A1 - A3|/peak = 1.347e-03 (single against double)
max|A2 - A3|/peak = 1.347e-03 (the double call on the cached head against double)
TASK_TOL/10 = 3.0e-04, SINGLE_SHARE*TASK_TOL = 3.0e-04
keys of a TASK dict of the result: ['dimension', 'e0', 'krylov', 'missing_weight', 'omega', 'residual', 'sum_rule', 'weight']
```

**Reviewer (CONFIRMED, NARROWED)**: struck, 8.4e-4 of the peak as the
size of the defect, which is the error of single products on a probe
whose constant was chosen to make the check fire; the size is that of
the single run, 6.3e-8 without the constant. So the stale result
matters only after a first call whose check warned, whose own remedy is
then ignored on that head. Struck, a contradiction of the docstring of
`set_task_precision` ("on NumPy the run is the double one to the bit"):
in step 2a no TASK ran, so it is the same defect. Reach: the deferred
route does not read the cache (step 3, 0 from the reference), and
`cluster_poles` and `cluster_didv` build and solve a new head on every
call, so the path is `head_tail_poles` called again on one solved head:
the scan over keep the cache exists for, or a caller who follows the
warning. The hunter's fix, the setting in `_tip_task_key`, is refuted:
the finish then refuses stage 1 on NumPy in double with a finish on JAX
in single (step 5) or in double (`v3_small_review.py`, below), which is
the GPU job of the route. The fix in the key of the inline cache only
(step 6) runs TASK again after the switch (6b, 0 from the reference),
hits the cache on a repeat (6c), and leaves the deferred route as it is
(6d).

### 5. WITHDRAWN: `join_factor=0.5` on the exact dimer heads of 7 and 9 Wilson sites is 0.143 and 0.062 of the peak off the exact route with `converged` True, against 0.007 and 0.010 at the default join

`calibration` &middot; no defect &middot; WITHDRAWN after the record (was CONFIRMED, NARROWED, MEDIUM) &middot; lens `nrg-mps`

**Status**: WITHDRAWN on 2026-12-18 after an exact diagonalization of the
same chains, built twice and independently of the routes (Fock space by
Jordan-Wigner products and sector by sector, equal to 2.4e-12 of the
peak). The hunter and the reviewer forced the head into Nf = nh + 2
(`sector_state(fc, NH + 2)`). On 7 and 9 Wilson sites that is a doublet
1.161e-3 and 1.432e-3 above the ground state, the singlet of Nf = nh + 1,
which `charge_scan` finds by itself on the 7-site head chain. TASK is
exact for the state it is given (0.0000 of the peak against the exact
spectrum of that state, in every band), and the 0.55, 0.52 and 0.26 of
"TASK alone" below omega_k0 are the distance between the spectra of the
two states. With the head in the ground sector, join_factor 0.5 is closer
to exact than the default join: 0.0055, 0.0065, 0.0032, 0.0002, 0.0000
against 0.0060, 0.0075, 0.0033, 0.0016, 0.0002 on 7 sites and 0.0067,
0.0071, 0.0007, 0.0002, 0.0000 against 0.0068, 0.0070, 0.0028, 0.0012,
0.0005 on 9, in [1/8, 1/4] to [2, 8] omega_k0, and what is left below
omega_k0/2 is the mesh of 200 bins per decade (within 6e-4 of exact with
2000 bins). The bound on `tail_against_task` struck below was judged on
the forced head: it reads 0.26 and 0.11 on the two forced heads and
0.0028 to 0.0046 on the five heads of 5 to 9 sites in their ground
sector. The warning of cb4fa940 for `join_factor` below 1 is removed in
09cbb292 and the README paragraph corrected. What the probe found instead
is that a head out of the ground sector passes with `converged` True,
finding 10. The diagnosis, its scripts and its verbatim logs are below,
after the review.

**Where**: `src/dmrgpy/nrgclustermps.py` (`_phase_a`, the factor;
`_phase_b`, `tail_against_task` with no bound, and `converged`).

The opt-in `join_factor` of 2026-12-17 moves the join to f omega_k0, so
that TASK takes the energies from there up. The README measured it on
four heads where the tail was the error (a truncated trimer, the
10-orbital head) and wrote that the lower join lowers the error on all
four. On exact heads where TASK is off below omega_k0 the lower join
gives that error more share, and nothing reads it: `basis_change` reads
the tail share, `handover_change` the tail below omega_k0/2, and
`tail_against_task`, which does see it (0.61), has no bound.

**Expected**: a curve no worse than the default join, or a certificate
that says it is worse.

Repro (the hunter's, the dimer of the tests at maxm 256 against the
exact-shell route at keep 4000, whose keep 2000 differs by 0.0023):

```python
"""The 7-site head of r3 (dimer, mu 0.3, Nf 9, maxm 256, k0 1, keep 300)
against the exact-shell route (the cluster diagonalized whole, then the same
7 Wilson sites by the NRG) at keep 2000 and 4000, T = 0. Curves at b =
CHECK_B on the grid of the certificates, in units of the anchor's peak."""
import sys, warnings, time
sys.path.insert(0, "/l/ladovj1/night/hunt/tests")
import numpy as np
from dmrgpy import nrgclustermps as ncm, nrgspectral
from test_impurity_cluster_nrg import CLUSTERS, cluster_shell
from test_nrgclustermps import TD, hcluster, wilson

NH, MAXM, K0, MU = 7, 256, 1, 0.3
KEEP = int(sys.argv[1])
print("tail keep", KEEP)
TIPS = {"o0": 0}
eps, t = wilson(NH)
np.random.seed(0)
fc = ncm.cluster_head_chain(hcluster(CLUSTERS["dimer"]), [1.0, 0.0], TD,
                            eps, t, mu=MU, itensor_version=3, maxm=MAXM,
                            nsweeps=10)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    c, e0 = ncm.sector_state(fc, NH + 2)
k = "o0_up"
routes = {}
for jf in (None, 0.5, 2.0, 4.0):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r, info = ncm.head_tail_poles(c, K0, TIPS, keep=KEEP, Lambda=2.0,
                                      info=True, join_factor=jf)
    routes[jf] = (r, info)
es = ncm._check_grid(c, routes[None][0].tail)
om0 = routes[None][0].omega_k0
st = cluster_shell(CLUSTERS["dimer"], [1.0, 0.0], TIPS, mu=MU)
st = nrgspectral.StartShell(st.E, st.F, st.ops, st.shift, anti=st.anti,
                            omega=0.5, info=st.info)
anchors = {}
for keep in (4000,):
    t0 = time.time()
    rr = nrgspectral.spectral_poles(st, eps, np.concatenate([[TD], t]),
                                    keep=keep, T=0.0)
    anchors[keep] = nrgspectral.curve(es, *rr.by_operator[k], b=ncm.CHECK_B)
    print("anchor keep %d: %.0f s, sum rule %.6f" % (keep, time.time() - t0,
                                                     rr.sum_rule), flush=True)
X = anchors[4000]
pk = np.max(np.abs(X))
for jf, (r, info) in routes.items():
    A = nrgspectral.curve(es, *r.by_operator[k], b=ncm.CHECK_B)
    err = np.abs(A - X)/pk
    i = int(np.argmax(err))
    print("join_factor %-4s error to the anchor %.4f at w = %.3g omega_k0 | "
          "basis_change %.4f handover_change %.4f tail_against_task %s "
          "converged %s"
          % (jf, err[i], es[i]/om0, info["basis_change"]["max"],
             info["handover_change"]["max"],
             None if info["tail_against_task"] is None else
             "%.4f" % info["tail_against_task"]["max"], info["converged"]))
```

```
tail keep 2000
anchor keep 4000: 7 s, sum rule 1.000000
join_factor None error to the anchor 0.0071 at w = -0.709 omega_k0 | basis_change 0.0001 handover_change 0.0010 tail_against_task 0.2634 converged True
join_factor 0.5  error to the anchor 0.1428 at w = -0.422 omega_k0 | basis_change 0.0000 handover_change 0.0011 tail_against_task 0.6056 converged True
join_factor 2.0  error to the anchor 0.0031 at w = -2 omega_k0 | basis_change 0.0009 handover_change 0.0010 tail_against_task 0.0078 converged True
join_factor 4.0  error to the anchor 0.0023 at w = 1 omega_k0 | basis_change 0.0013 handover_change 0.0010 tail_against_task 0.0078 converged True
```

The same with TASK at 180 blocks per spin and no stop (`r12`, the
script above with `nkry=` and `task_tol=` from the command line, for
f = 1 and 0.5 only):

```
tail keep 2000 nkry 180 task_tol None
anchor keep 4000: 6 s, sum rule 1.000000
join_factor None error to the anchor 0.0072 at w = -0.709 omega_k0 | basis_change 0.0001 handover_change 0.0010 tail_against_task 0.2634 converged True, TASK blocks [180, 180]
join_factor 0.5  error to the anchor 0.1428 at w = -0.422 omega_k0 | basis_change 0.0000 handover_change 0.0011 tail_against_task 0.6056 converged True, TASK blocks [180, 180]
```

**Reviewer (CONFIRMED, NARROWED)**: the error is TASK's own offset
below omega_k0, which the lower join hands more share: on 7 sites the
tail alone is 0.0000 to 0.0023 off the anchor in every band, TASK alone
0.55, 0.52 and 0.26 in [1/8, 1/4], [1/4, 1/2] and [1/2, 1] omega_k0,
with its Krylov stop passed and no missing weight. On no head of this
dimer at maxm 256 does f = 0.5 help; on two of five it is 6 and 20
times worse. Struck: that the README is contradicted (its sentence
holds on its four heads, whose dimer was a truncated head at maxm 24),
that `converged` True is the defect (the README records that a lower
join blinds `basis_change`), and the hunter's fix, a bound on
`tail_against_task`.

```python
"""Review of F3 (lens nrg-mps): join_factor=0.5 on the dimer head of the
tests, against the exact-shell route at keep KEEP_ANCHOR. Arguments: NH,
MAXM, K0, KEEP (tail), KEEP_ANCHOR. For each join the error of the joined
curve, and per band of |w|/omega_k0 the distance to the anchor of the
TASK curve alone and of the tail curve alone (each without its share), to
say whether the error is the join or an offset of TASK."""
import sys, warnings, time
sys.path.insert(0, "/l/ladovj1/night/hunt/tests")
import numpy as np
from dmrgpy import nrgclustermps as ncm, nrgspectral, nrgmps
from test_impurity_cluster_nrg import CLUSTERS, cluster_shell
from test_nrgclustermps import TD, hcluster, wilson

NH, MAXM, K0, KEEP, KA = (int(x) for x in sys.argv[1:6])
MU = 0.3
print("nh %d maxm %d k0 %d tail keep %d anchor keep %d, Nf %d"
      % (NH, MAXM, K0, KEEP, KA, NH + 2))
TIPS = {"o0": 0}
eps, t = wilson(NH)
np.random.seed(0)
t0 = time.time()
fc = ncm.cluster_head_chain(hcluster(CLUSTERS["dimer"]), [1.0, 0.0], TD,
                            eps, t, mu=MU, itensor_version=3, maxm=MAXM,
                            nsweeps=10)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    c, e0 = ncm.sector_state(fc, NH + 2)
print("head energy %.10f, solve %.0f s" % (e0, time.time() - t0))
k = "o0_up"
routes = {}
for jf in (None, 0.5):
    t0 = time.time()
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        r, info = ncm.head_tail_poles(c, K0, TIPS, keep=KEEP, Lambda=2.0,
                                      info=True, join_factor=jf)
    msgs = [str(w.message)[:110] for w in wl
            if "Experimental" not in type(w.message).__name__]
    routes[jf] = (r, info, msgs, time.time() - t0)
es = ncm._check_grid(c, routes[None][0].tail)
om0 = routes[None][0].omega_k0
st = cluster_shell(CLUSTERS["dimer"], [1.0, 0.0], TIPS, mu=MU)
st = nrgspectral.StartShell(st.E, st.F, st.ops, st.shift, anti=st.anti,
                            omega=0.5, info=st.info)
t0 = time.time()
rr = nrgspectral.spectral_poles(st, eps, np.concatenate([[TD], t]), keep=KA,
                                T=0.0)
X = nrgspectral.curve(es, *rr.by_operator[k], b=ncm.CHECK_B)
pk = np.max(np.abs(X))
print("anchor keep %d: %.0f s, sum rule %.6f, omega_k0 %.4g"
      % (KA, time.time() - t0, rr.sum_rule, om0))
bands = ((0.125, 0.25), (0.25, 0.5), (0.5, 1.0), (1.0, 2.0))
x = np.abs(es)/om0
for jf, (r, info, msgs, dt) in routes.items():
    A = nrgspectral.curve(es, *r.by_operator[k], b=ncm.CHECK_B)
    At = nrgspectral.curve(es, *r.tail.by_operator[k], b=ncm.CHECK_B)
    Ak = nrgspectral.curve(es, r.task[k]["omega"], r.task[k]["weight"],
                           b=ncm.CHECK_B)
    err = np.abs(A - X)/pk
    i = int(np.argmax(err))
    share = nrgmps.join_share(np.array([es[i]]), r.w_join, r.window, r.join)
    print("join_factor %-4s (%.0f s) error %.4f at w = %.3g omega_k0 (tail "
          "share there %.2f) | basis_change %.4f handover_change %.4f "
          "tail_against_task %s | converged %s | task blocks %s, krylov "
          "converged %s, task_missing %s"
          % (jf, dt, err[i], es[i]/om0, share[0], info["basis_change"]["max"],
             info["handover_change"]["max"],
             None if info["tail_against_task"] is None else
             "%.4f" % info["tail_against_task"]["max"], info["converged"],
             info["task_krylov"][k]["blocks"],
             info["task_krylov"][k]["converged"], info["task_missing"]))
    for lo, hi in bands:
        s = (x >= lo) & (x <= hi)
        print("   |w|/omega_k0 in [%.3g, %.3g]: joined %.4f, TASK alone "
              "%.4f, tail alone %.4f"
              % (lo, hi, np.max(np.abs(A - X)[s])/pk,
                 np.max(np.abs(Ak - X)[s])/pk, np.max(np.abs(At - X)[s])/pk))
    for m in msgs:
        print("   warning:", m)
```

```
nh 7 maxm 256 k0 1 tail keep 2000 anchor keep 4000, Nf 9
head energy -2.6208285831, solve 5 s
anchor keep 4000: 6 s, sum rule 1.000000, omega_k0 0.29
join_factor None (32 s) error 0.0071 at w = -0.709 omega_k0 (tail share there 0.85) | basis_change 0.0001 handover_change 0.0010 tail_against_task 0.2634 | converged True | task blocks [35, 30], krylov converged True, task_missing {'o0_up': -5.551115123125783e-16}
   |w|/omega_k0 in [0.125, 0.25]: joined 0.0002, TASK alone 0.5516, tail alone 0.0000
   |w|/omega_k0 in [0.25, 0.5]: joined 0.0041, TASK alone 0.5191, tail alone 0.0002
   |w|/omega_k0 in [0.5, 1]: joined 0.0071, TASK alone 0.2640, tail alone 0.0023
   |w|/omega_k0 in [1, 2]: joined 0.0057, TASK alone 0.0072, tail alone 0.0023
join_factor 0.5  (28 s) error 0.1428 at w = -0.422 omega_k0 (tail share there 0.69) | basis_change 0.0000 handover_change 0.0011 tail_against_task 0.6056 | converged True | task blocks [35, 30], krylov converged True, task_missing {'o0_up': -5.551115123125783e-16}
   |w|/omega_k0 in [0.125, 0.25]: joined 0.0508, TASK alone 0.5516, tail alone 0.0000
   |w|/omega_k0 in [0.25, 0.5]: joined 0.1428, TASK alone 0.5191, tail alone 0.0002
   |w|/omega_k0 in [0.5, 1]: joined 0.1252, TASK alone 0.2640, tail alone 0.0023
   |w|/omega_k0 in [1, 2]: joined 0.0078, TASK alone 0.0072, tail alone 0.0023
nh 7 maxm 256 k0 2 tail keep 2000 anchor keep 4000, Nf 9
head energy -2.6208285831, solve 5 s
anchor keep 4000: 6 s, sum rule 1.000000, omega_k0 0.2769
join_factor None (31 s) error 0.0084 at w = -0.776 omega_k0 (tail share there 0.77) | basis_change 0.0032 handover_change 0.4170 tail_against_task 0.2647 | converged False | task blocks [35, 30], krylov converged True, task_missing {'o0_up': -1.7763568394002505e-15}
   |w|/omega_k0 in [0.125, 0.25]: joined 0.0003, TASK alone 0.5516, tail alone 0.0004
   |w|/omega_k0 in [0.25, 0.5]: joined 0.0039, TASK alone 0.5419, tail alone 0.0010
   |w|/omega_k0 in [0.5, 1]: joined 0.0084, TASK alone 0.2640, tail alone 0.0021
   |w|/omega_k0 in [1, 2]: joined 0.0073, TASK alone 0.0134, tail alone 0.0124
   warning: head_tail_poles: below w_join/2 the tail curve of o0_up changes by 0.417 of the peak between the hand-over at 
join_factor 0.5  (28 s) error 0.1616 at w = -0.442 omega_k0 (tail share there 0.64) | basis_change 0.0015 handover_change 0.4981 tail_against_task 0.6462 | converged False | task blocks [35, 30], krylov converged True, task_missing {'o0_up': -1.7763568394002505e-15}
   |w|/omega_k0 in [0.125, 0.25]: joined 0.0412, TASK alone 0.5516, tail alone 0.0004
   |w|/omega_k0 in [0.25, 0.5]: joined 0.1616, TASK alone 0.5419, tail alone 0.0010
   |w|/omega_k0 in [0.5, 1]: joined 0.1499, TASK alone 0.2640, tail alone 0.0021
   |w|/omega_k0 in [1, 2]: joined 0.0077, TASK alone 0.0134, tail alone 0.0124
   warning: head_tail_poles: below w_join/2 the tail curve of o0_up changes by 0.498 of the peak between the hand-over at 
nh 8 maxm 256 k0 1 tail keep 2000 anchor keep 4000, Nf 10
head energy -2.7338127870, solve 7 s
anchor keep 4000: 8 s, sum rule 1.000000, omega_k0 0.29
join_factor None (57 s) error 0.0013 at w = 1.07 omega_k0 (tail share there 0.43) | basis_change 0.0013 handover_change 0.0024 tail_against_task 0.0046 | converged True | task blocks [30, 30], krylov converged True, task_missing {'o0_up': -1.2212453270876722e-15}
   |w|/omega_k0 in [0.125, 0.25]: joined 0.0000, TASK alone 0.0098, tail alone 0.0000
   |w|/omega_k0 in [0.25, 0.5]: joined 0.0006, TASK alone 0.0094, tail alone 0.0000
   |w|/omega_k0 in [0.5, 1]: joined 0.0012, TASK alone 0.0046, tail alone 0.0003
   |w|/omega_k0 in [1, 2]: joined 0.0013, TASK alone 0.0017, tail alone 0.0003
join_factor 0.5  (52 s) error 0.0031 at w = -0.378 omega_k0 (tail share there 0.80) | basis_change 0.0009 handover_change 0.0025 tail_against_task 0.0094 | converged True | task blocks [30, 30], krylov converged True, task_missing {'o0_up': -1.2212453270876722e-15}
   |w|/omega_k0 in [0.125, 0.25]: joined 0.0009, TASK alone 0.0098, tail alone 0.0000
   |w|/omega_k0 in [0.25, 0.5]: joined 0.0031, TASK alone 0.0094, tail alone 0.0000
   |w|/omega_k0 in [0.5, 1]: joined 0.0016, TASK alone 0.0046, tail alone 0.0003
   |w|/omega_k0 in [1, 2]: joined 0.0018, TASK alone 0.0017, tail alone 0.0003
nh 9 maxm 256 k0 1 tail keep 2000 anchor keep 4000, Nf 11
head energy -2.7772719112, solve 10 s
anchor keep 4000: 10 s, sum rule 1.000000, omega_k0 0.29
join_factor None (105 s) error 0.0100 at w = 1.2 omega_k0 (tail share there 0.30) | basis_change 0.0002 handover_change 0.0004 tail_against_task 0.1117 | converged True | task blocks [45, 35], krylov converged True, task_missing {'o0_up': -9.992007221626409e-16}
   |w|/omega_k0 in [0.125, 0.25]: joined 0.0000, TASK alone 0.2450, tail alone 0.0000
   |w|/omega_k0 in [0.25, 0.5]: joined 0.0009, TASK alone 0.1841, tail alone 0.0002
   |w|/omega_k0 in [0.5, 1]: joined 0.0086, TASK alone 0.1117, tail alone 0.0034
   |w|/omega_k0 in [1, 2]: joined 0.0100, TASK alone 0.0134, tail alone 0.0040
join_factor 0.5  (97 s) error 0.0618 at w = -0.407 omega_k0 (tail share there 0.72) | basis_change 0.0001 handover_change 0.0004 tail_against_task 0.1960 | converged True | task blocks [45, 35], krylov converged True, task_missing {'o0_up': -9.992007221626409e-16}
   |w|/omega_k0 in [0.125, 0.25]: joined 0.0165, TASK alone 0.2450, tail alone 0.0000
   |w|/omega_k0 in [0.25, 0.5]: joined 0.0618, TASK alone 0.1841, tail alone 0.0002
   |w|/omega_k0 in [0.5, 1]: joined 0.0497, TASK alone 0.1117, tail alone 0.0034
   |w|/omega_k0 in [1, 2]: joined 0.0137, TASK alone 0.0134, tail alone 0.0040
```

On 5 and 6 sites the hunter measured 0.0052 at both joins (maxm 128)
and 0.0021 against 0.0029 (maxm 256, exact anchor at keep None).

**Diagnosis (WITHDRAWN)**: an Opus agent built the exact
diagonalization of the dimer plus nh Wilson sites twice, independently
of the routes: `ed_dimer.py` on the full Fock space from Jordan-Wigner
Kronecker products, `ed_sector.py` sector by sector from bit strings.
Both reproduce the head energy (-2.6208285831 in Nf 9, 2Sz 1) and agree
to 2.4e-12 of the peak. It found the ground sector of every chain (5 to
9 Wilson sites), the exact spectrum of each state against each route,
and that P(H-E0)P of the forced head has a Ritz energy at -1.160669e-3
(residual 1e-15), exactly E(Nf 8) - E(Nf 9), while every head in its
ground sector has its lowest Ritz energy positive. Before it, padding
the tangent space of the forced head to the whole space
(`pad_bonds="full"`, `pad_full.py`) changed nothing to the last digit.
The scripts are those of the agent; the outputs are verbatim but for
the ExperimentalWarning lines, which it removed.

```bash
d22run --mem 6G --cpus 1 -- env MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  OPENBLAS_NUM_THREADS=1 PYTHONPATH=<frozen tree>/src python pad_full.py 7 90
d22run ... python ed_dimer.py 7 800
d22run ... python right_sector.py
d22run ... python ed_sector.py 7 600 1   # and 9 300 1, and 5, 6, 8 300 1
d22run ... python extra.py
```

`pad_full.py`:

```python
"""Lead of finding 5 (audit 2026-12-18): TASK on the exact dimer head of
nh Wilson sites (maxm 256, v3) against the exact-shell route of the same
nh sites (keep 4000), per band of |w|/omega_k0, with the one-site tangent
space as it is and padded to the whole space (pad_bonds="full"). If the
padded TASK agrees, the error is the tangent space, not the Krylov space."""
import sys, warnings, time
sys.path.insert(0, "/l/ladovj1/night/gate2/tests")
import numpy as np
from dmrgpy import nrgclustermps as ncm, nrgspectral
from dmrgpy.pyitensor import task
from test_impurity_cluster_nrg import CLUSTERS, cluster_shell
from test_nrgclustermps import TD, hcluster, wilson

NH, NKRY = int(sys.argv[1]), int(sys.argv[2])
MU, k, TIPS = 0.3, "o0_up", {"o0": 0}
eps, t = wilson(NH)
np.random.seed(0)
fc = ncm.cluster_head_chain(hcluster(CLUSTERS["dimer"]), [1.0, 0.0], TD,
                            eps, t, mu=MU, itensor_version=3, maxm=256,
                            nsweeps=10)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    c, e0 = ncm.sector_state(fc, NH + 2)
st = cluster_shell(CLUSTERS["dimer"], [1.0, 0.0], TIPS, mu=MU)
st = nrgspectral.StartShell(st.E, st.F, st.ops, st.shift, anti=st.anti,
                            omega=0.5, info=st.info)
rr = nrgspectral.spectral_poles(st, eps, np.concatenate([[TD], t]),
                                keep=4000, T=0.0)
Real = task.TangentSpace

class Padded(Real):
    def __init__(self, Ms, Ws, **kw):
        kw.setdefault("pad_bonds", "full")
        super().__init__(Ms, Ws, **kw)

print("nh %d nkry %d, head energy %.10f" % (NH, NKRY, e0))
for pad in (False, True):
    task.TangentSpace = Padded if pad else Real
    c.__dict__.pop("_tip_task_cache", None)
    t0 = time.time()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r, info = ncm.head_tail_poles(c, 1, TIPS, keep=2000, Lambda=2.0,
                                      info=True, check_basis=False,
                                      nkry=NKRY, task_tol=None)
    task.TangentSpace = Real
    es = ncm._check_grid(c, r.tail)
    om0 = r.omega_k0
    X = nrgspectral.curve(es, *rr.by_operator[k], b=ncm.CHECK_B)
    pk = np.max(np.abs(X))
    Ak = nrgspectral.curve(es, r.task[k]["omega"], r.task[k]["weight"],
                           b=ncm.CHECK_B)
    A = nrgspectral.curve(es, *r.by_operator[k], b=ncm.CHECK_B)
    x = np.abs(es)/om0
    print("pad_bonds %-6s (%.0f s): dimension %s, task_missing %.2e, joined "
          "curve %.4f off" % ("full" if pad else "None", time.time() - t0,
                              r.task[k]["dimension"], info["task_missing"][k],
                              np.max(np.abs(A - X))/pk))
    for lo, hi in ((0.125, 0.25), (0.25, 0.5), (0.5, 1.0), (1.0, 2.0),
                   (2.0, 8.0)):
        s = (x >= lo) & (x <= hi)
        if np.any(s):
            print("   |w|/omega_k0 in [%.3g, %.3g]: TASK alone %.4f"
                  % (lo, hi, np.max(np.abs(Ak - X)[s])/pk))
```

Output:

```
nh 7 nkry 90, head energy -2.6208285831
pad_bonds None   (59 s): dimension [182, 182], task_missing -2.22e-15, joined curve 0.0072 off
   |w|/omega_k0 in [0.125, 0.25]: TASK alone 0.5516
   |w|/omega_k0 in [0.25, 0.5]: TASK alone 0.5191
   |w|/omega_k0 in [0.5, 1]: TASK alone 0.2640
   |w|/omega_k0 in [1, 2]: TASK alone 0.0072
   |w|/omega_k0 in [2, 8]: TASK alone 0.0062
pad_bonds full   (90 s): dimension [182, 182], task_missing -3.33e-15, joined curve 0.0072 off
   |w|/omega_k0 in [0.125, 0.25]: TASK alone 0.5516
   |w|/omega_k0 in [0.25, 0.5]: TASK alone 0.5191
   |w|/omega_k0 in [0.5, 1]: TASK alone 0.2640
   |w|/omega_k0 in [1, 2]: TASK alone 0.0072
   |w|/omega_k0 in [2, 8]: TASK alone 0.0062
```

`ed_dimer.py`:

```python
"""Lead of finding 5 (audit 2026-12-18): exact diagonalization of the dimer
of the tests (coupled through orbital 0, mu 0.3) on nh Wilson sites, built
here with its own Jordan-Wigner operators, against TASK on the exact head
(Nf = nh + 2, maxm 256, v3), the NRG tail of the hand-over at k0 = 1 and
the exact-shell route at keep 4000. Arguments: NH, MLAN (Lanczos steps).

What it prints: the lowest energy of every (N_up, N_dn) sector around half
filling, against the head energy; the ground manifold of the anchor's last
shell; the exact T = 0 spectra of a^dag_{0 up} from (a) the M = +1/2
member of Nf = nh + 2, up and dn averaged as TASK does, (b) the doublet
average of a^dag_up, (c) the global ground manifold of the chain (all
states within DEG_TOL omega_N of the lowest one); and the distance of
every route to each of them, per band of |w|/omega_k0, in units of the
anchor's peak, with each curve's own omega0 (as the scripts of the finding)
and with one common omega0; and kernel-free weights per band."""
import sys, time, warnings
from functools import reduce
sys.path.insert(0, "/l/ladovj1/night/lead/tests")
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from dmrgpy import nrgclustermps as ncm, nrgspectral
from test_impurity_cluster_nrg import CLUSTERS, cluster_shell
from test_nrgclustermps import TD, hcluster, wilson

NH, MLAN = int(sys.argv[1]), int(sys.argv[2])
MU, k, TIPS = 0.3, "o0_up", {"o0": 0}
model = CLUSTERS["dimer"]
eps, t = wilson(NH)
L = 2 + NH          # sites: cluster orbitals 0, 1, then Wilson sites
NM = 2*L            # modes: 2*site + spin (0 up, 1 dn)
DIM = 2**NM
print("nh %d, %d sites, %d modes, Fock dimension %d, Lanczos steps %d"
      % (NH, L, NM, DIM, MLAN), flush=True)

# --- the Hamiltonian, built here -------------------------------------------
t0 = time.time()
Z = sp.csr_matrix(np.diag([1.0, -1.0]))
A = sp.csr_matrix(np.array([[0.0, 1.0], [0.0, 0.0]]))  # |1> -> |0>
I2 = sp.identity(2, format="csr")

def mode_op(m):
    return reduce(lambda x, y: sp.kron(x, y, format="csr"),
                  [Z]*m + [A] + [I2]*(NM - m - 1))

a = [mode_op(m) for m in range(NM)]
cu = [a[2*i] for i in range(L)]
cd = [a[2*i + 1] for i in range(L)]
n_u = [c.T @ c for c in cu]
n_d = [c.T @ c for c in cd]

def hop(i, j):
    """sum_s c^dag_is c_js + h.c."""
    h = cu[i].T @ cu[j] + cd[i].T @ cd[j]
    return h + h.T

H = sp.csr_matrix((DIM, DIM))
e, U = model["e"], model["U"]
for i in range(2):
    H = H + (e[i] - MU)*(n_u[i] + n_d[i]) + U[i]*(n_u[i] @ n_d[i])
for (i, j), tt in model["hop"].items():
    H = H + tt*hop(i, j)
p = cu[0].T @ cu[1] @ cd[0].T @ cd[1]
H = H + model["Jp"]*(p + p.T)
sz = [0.5*(n_u[i] - n_d[i]) for i in range(2)]
spl = [cu[i].T @ cd[i] for i in range(2)]  # S^+
H = H - 2*model["JH"]*(sz[0] @ sz[1] + 0.5*(spl[0] @ spl[1].T
                                            + spl[0].T @ spl[1]))
H = H + TD*hop(0, 2)                       # d = c_0 (v = [1, 0])
for m in range(NH):
    H = H + eps[m]*(n_u[2 + m] + n_d[2 + m])
    if m < NH - 1:
        H = H + t[m]*hop(2 + m, 3 + m)
H = sp.csr_matrix(H)
H.eliminate_zeros()
print("H built in %.0f s, nnz %d, symmetric to %.1e"
      % (time.time() - t0, H.nnz, abs(H - H.T).max()), flush=True)

idx = np.arange(DIM)
bits = [(idx >> (NM - 1 - m)) & 1 for m in range(NM)]
NU = sum(bits[2*i] for i in range(L))
ND = sum(bits[2*i + 1] for i in range(L))

def sector(nu, nd):
    s = np.nonzero((NU == nu) & (ND == nd))[0]
    return s, H[s][:, s].tocsr()

def lowest(nu, nd, kk=4):
    s, Hs = sector(nu, nd)
    kk = min(kk, len(s) - 2)
    w, v = sla.eigsh(Hs, k=kk, which="SA", tol=1e-13)
    o = np.argsort(w)
    return w[o], v[:, o], s, Hs

NF = NH + 2
print("\nlowest energies by sector (N_up, N_dn):", flush=True)
E = {}
for nf in range(NF - 2, NF + 3):
    for nu in range(nf//2 - 1, nf - nf//2 + 2):
        nd = nf - nu
        if 0 <= nu <= L and 0 <= nd <= L and nu >= nd:
            w = lowest(nu, nd)[0]
            E[(nu, nd)] = w
            print("  Nf %2d 2Sz %+d (%d,%d): %s" % (nf, nu - nd, nu, nd,
                  " ".join("%.10f" % x for x in w[:3])), flush=True)
emin = min(float(w[0]) for w in E.values())
print("global lowest %.10f; Nf %d 2Sz %d lowest %.10f (head energy "
      "-2.6208285831 for nh 7)" % (emin, NF, NF % 2,
                                   E[((NF + NF % 2)//2, (NF - NF % 2)//2)][0]))
print("each sector's lowest minus the global lowest:")
for key in sorted(E, key=lambda q: E[q][0]):
    print("  (%d,%d) Nf %d: %.3e" % (key[0], key[1], sum(key),
                                      E[key][0] - emin))

# --- exact poles ------------------------------------------------------------
def lanczos(Hs, v0, m):
    nrm = np.linalg.norm(v0)
    V = np.zeros((m, len(v0)))
    q = v0/nrm
    al, be = [], []
    for j in range(m):
        V[j] = q
        w = Hs @ q
        al.append(float(q @ w))
        for _ in range(2):
            w = w - V[:j + 1].T @ (V[:j + 1] @ w)
        b = np.linalg.norm(w)
        if b < 1e-12*max(1.0, abs(al[-1])) or j == m - 1:
            break
        be.append(b)
        q = w/b
    T = np.diag(al) + np.diag(be[:len(al) - 1], 1) + np.diag(
        be[:len(al) - 1], -1)
    th, Ut = np.linalg.eigh(T)
    return th, nrm**2*Ut[0]**2, len(al)

def poles_of(state, s_from, e0, ops, m=MLAN):
    """Electron and hole poles of the creation operators ops (list of
    (op, weight)) from the state (vector on sector s_from), electron at
    +w, hole at -w, each times its weight."""
    full = np.zeros(DIM)
    full[s_from] = state
    om, wt, steps = [], [], []
    for op, f in ops:
        for O, sign in ((op, 1.0), (op.T, -1.0)):
            y = O @ full
            nz = np.nonzero(np.abs(y) > 0)[0]
            if not len(nz):
                continue
            nu, nd = NU[nz[0]], ND[nz[0]]
            s, Hs = sector(nu, nd)
            th, wv, n = lanczos(Hs, y[s], m)
            om.append(sign*(th - e0))
            wt.append(f*wv)
            steps.append(n)
    return np.concatenate(om), np.concatenate(wt), steps

nu0, nd0 = (NF + NF % 2)//2, (NF - NF % 2)//2
wP, vP, sP, _ = lowest(nu0, nd0)
wM, vM, sM, _ = lowest(nd0, nu0)
print("\nNf %d: M=+1/2 lowest %.12f (next %.3e above), M=-1/2 lowest %.12f"
      % (NF, wP[0], wP[1] - wP[0], wM[0]))
t0 = time.time()
ED = {}
ED["member"] = poles_of(vP[:, 0], sP, wP[0], [(cu[0].T, 0.5),
                                               (cd[0].T, 0.5)])
ED["doublet"] = tuple(np.concatenate(x) for x in zip(
    poles_of(vP[:, 0], sP, wP[0], [(cu[0].T, 0.5)])[:2],
    poles_of(vM[:, 0], sM, wM[0], [(cu[0].T, 0.5)])[:2]))
print("member and doublet poles in %.0f s, Lanczos steps %s, sum rules "
      "%.12f %.12f" % (time.time() - t0, ED["member"][2],
                       np.sum(ED["member"][1]), np.sum(ED["doublet"][1])),
      flush=True)
# a shorter Lanczos, for its convergence
ED["member_half"] = poles_of(vP[:, 0], sP, wP[0], [(cu[0].T, 0.5),
                                                    (cd[0].T, 0.5)],
                             m=MLAN//2)

# --- the routes -------------------------------------------------------------
np.random.seed(0)
t0 = time.time()
fc = ncm.cluster_head_chain(hcluster(model), [1.0, 0.0], TD, eps, t, mu=MU,
                            itensor_version=3, maxm=256, nsweeps=10)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    c, e0 = ncm.sector_state(fc, NF)
    r, info = ncm.head_tail_poles(c, 1, TIPS, keep=2000, Lambda=2.0,
                                  info=True, check_basis=False)
print("\nhead energy %.10f (ED %.10f, diff %.2e), TASK e0 %.10f, head+tail "
      "%.0f s" % (e0, wP[0], e0 - wP[0], r.task[k]["e0"], time.time() - t0))
st = cluster_shell(model, [1.0, 0.0], TIPS, mu=MU)
st = nrgspectral.StartShell(st.E, st.F, st.ops, st.shift, anti=st.anti,
                            omega=0.5, info=st.info)
t0 = time.time()
rr = nrgspectral.spectral_poles(st, eps, np.concatenate([[TD], t]),
                                keep=4000, T=0.0)
omN = float(rr.omega_n[-1])
print("anchor keep 4000 in %.0f s, sum rule %.6f, omega_N %.4g, E0 of the "
      "last shell %.10f" % (time.time() - t0, rr.sum_rule, omN, rr.E0[-1]))
o = np.argsort(rr.spectrum)
tol = nrgspectral.DEG_TOL*omN
print("anchor last shell, lowest levels (E - E0, label), DEG_TOL*omega_N = "
      "%.3g:" % tol)
for i in o[:10]:
    print("   %.6e  %s%s" % (rr.spectrum[i], rr.labels[i],
                             "  <- ground manifold" if rr.spectrum[i] <= tol
                             else ""))
g = int(np.sum(rr.spectrum <= tol))
print("anchor ground manifold: %d states" % g)

# the global ground manifold of ED, by the anchor's rule
gm = [(key, j) for key, w in E.items() for j in range(len(w))
      if w[j] - emin <= tol]
print("ED ground manifold within DEG_TOL*omega_N of %.10f: %s (and their "
      "spin partners)" % (emin, gm))
om_g, wt_g = [], []
members = []
for nf in range(NF - 2, NF + 3):
    for nu in range(0, L + 1):
        nd = nf - nu
        if not 0 <= nd <= L:
            continue
        w, v, s, _ = lowest(nu, nd) if abs(nu - nd) <= 3 else (None,)*4
        if w is None:
            continue
        for j in range(len(w)):
            if w[j] - emin <= tol:
                members.append((nu, nd, j, w[j], v[:, j], s))
print("ED ground manifold members: %s" % [(m[0], m[1], m[2], "%.10f" % m[3])
                                          for m in members])
for (nu, nd, j, ej, vj, sj) in members:
    oo, ww, _ = poles_of(vj, sj, ej, [(cu[0].T, 1.0/len(members))])
    om_g.append(oo)
    wt_g.append(ww)
ED["global"] = (np.concatenate(om_g), np.concatenate(wt_g), None)

# --- curves -----------------------------------------------------------------
es = ncm._check_grid(c, r.tail)
om0 = r.omega_k0
B = ncm.CHECK_B
sets = {"anchor": rr.by_operator[k], "tail": r.tail.by_operator[k],
        "TASK": (r.task[k]["omega"], r.task[k]["weight"]),
        "joined": r.by_operator[k],
        "ED member": ED["member"][:2], "ED member half": ED["member_half"][:2],
        "ED doublet": ED["doublet"][:2], "ED global": ED["global"][:2]}

def own_omega0(om):
    x = np.abs(om)
    return float(np.min(x[x > 0])) if np.any(x > 0) else 1e-12

w0c = own_omega0(rr.by_operator[k][0])
print("\nomega_k0 %.4g; own omega0 of each set: %s; common omega0 (the "
      "anchor's) %.3g" % (om0, ", ".join("%s %.3g" % (n, own_omega0(v[0]))
                                         for n, v in sets.items()), w0c))
curv = {n: nrgspectral.curve(es, *v, b=B) for n, v in sets.items()}
curc = {n: nrgspectral.curve(es, *v, b=B, omega0=w0c)
        for n, v in sets.items()}
pk = np.max(np.abs(curv["anchor"]))
x = np.abs(es)/om0
bands = ((0.125, 0.25), (0.25, 0.5), (0.5, 1.0), (1.0, 2.0), (2.0, 8.0))
pairs = (("TASK", "ED member"), ("TASK", "ED global"),
         ("anchor", "ED global"), ("anchor", "ED member"),
         ("tail", "ED global"), ("joined", "ED global"),
         ("ED member", "ED doublet"), ("ED member", "ED global"),
         ("ED member", "ED member half"), ("TASK", "anchor"))
for label, cv in (("own omega0", curv), ("common omega0", curc)):
    print("\ndistance in units of the anchor's peak, %s:" % label)
    print("   %-28s" % "pair" + "".join("  [%.3g,%.3g]" % bd for bd in bands)
          + "   all")
    for a_, b_ in pairs:
        d = np.abs(cv[a_] - cv[b_])/pk
        print("   %-28s" % (a_ + " vs " + b_) + "".join(
            "  %11.4f" % np.max(d[(x >= lo) & (x <= hi)]) for lo, hi in bands)
            + "  %7.4f" % np.max(d))

print("\nkernel-free: weight of the poles per band of |w|/omega_k0, "
      "electron (w > 0) / hole (w < 0):")
print("   %-16s" % "set" + "".join("  [%.3g,%.3g]      " % bd
                                   for bd in bands) + "  total")
for n, (om, wt) in sets.items():
    row = ""
    for lo, hi in bands:
        sel = (np.abs(om)/om0 >= lo) & (np.abs(om)/om0 < hi)
        row += "  %.4f/%.4f" % (np.sum(wt[sel & (om > 0)]),
                                np.sum(wt[sel & (om < 0)]))
    print("   %-16s%s  %.6f" % (n, row, np.sum(wt)))

print("\nlowest poles with weight > 1e-4 (w/omega_k0: weight):")
for n in ("ED member", "ED global", "TASK"):
    om, wt = sets[n]
    sel = wt > 1e-4
    oo, ww = om[sel], wt[sel]
    j = np.argsort(np.abs(oo))[:10]
    print("   %-10s " % n + " ".join("%+.4f:%.4f" % (oo[i]/om0, ww[i])
                                     for i in j))
np.savez("/l/ladovj1/night/lead/lead_task/ed_dimer_nh%d.npz" % NH, es=es,
         om0=om0, **{n.replace(" ", "_") + "_om": v[0]
                     for n, v in sets.items()},
         **{n.replace(" ", "_") + "_wt": v[1] for n, v in sets.items()})
print("saved")
```

```
nh 7, 9 sites, 18 modes, Fock dimension 262144, Lanczos steps 800
H built in 0 s, nnz 2424520, symmetric to 0.0e+00

lowest energies by sector (N_up, N_dn):
  Nf  7 2Sz +1 (4,3): -2.5176275404 -2.4543694616 -2.3985954412
  Nf  7 2Sz +3 (5,2): -2.3825653226 -2.3004181787 -2.2299054243
  Nf  8 2Sz +0 (4,4): -2.6219892521 -2.5387834461 -2.5048388479
  Nf  8 2Sz +2 (5,3): -2.5387834461 -2.4761164874 -2.4350932017
  Nf  9 2Sz +1 (5,4): -2.6208285831 -2.5411263373 -2.4955615144
  Nf  9 2Sz +3 (6,3): -2.4803207231 -2.3886742207 -2.3543307496
  Nf 10 2Sz +0 (5,5): -2.6131522520 -2.5062387948 -2.4854607160
  Nf 10 2Sz +2 (6,4): -2.5062387948 -2.4664056961 -2.3910609395
  Nf 11 2Sz +1 (6,5): -2.4823594497 -2.3829029192 -2.3476863020
  Nf 11 2Sz +3 (7,4): -2.3336934719 -2.2230922358 -2.1894491882
global lowest -2.6219892521; Nf 9 2Sz 1 lowest -2.6208285831 (head energy -2.6208285831 for nh 7)
each sector's lowest minus the global lowest:
  (4,4) Nf 8: 0.000e+00
  (5,4) Nf 9: 1.161e-03
  (5,5) Nf 10: 8.837e-03
  (5,3) Nf 8: 8.321e-02
  (4,3) Nf 7: 1.044e-01
  (6,4) Nf 10: 1.158e-01
  (6,5) Nf 11: 1.396e-01
  (6,3) Nf 9: 1.417e-01
  (5,2) Nf 7: 2.394e-01
  (7,4) Nf 11: 2.883e-01

Nf 9: M=+1/2 lowest -2.620828583118 (next 7.970e-02 above), M=-1/2 lowest -2.620828583118
member and doublet poles in 35 s, Lanczos steps [800, 800, 800, 800], sum rules 1.000000000000 1.000000000000

head energy -2.6208285831 (ED -2.6208285831, diff 4.57e-12), TASK e0 -2.6208285831, head+tail 25 s
anchor keep 4000 in 7 s, sum rule 1.000000, omega_N 0.1059, E0 of the last shell -2.6219892488
anchor last shell, lowest levels (E - E0, label), DEG_TOL*omega_N = 1.06e-05:
   0.000000e+00  (8, 0)  <- ground manifold
   1.160669e-03  (9, 1)
   1.160669e-03  (9, -1)
   8.837000e-03  (10, 0)
   8.086292e-02  (9, 1)
   8.086292e-02  (9, -1)
   8.320581e-02  (8, 2)
   8.320581e-02  (8, -2)
   8.320581e-02  (8, 0)
   1.043617e-01  (7, -1)
anchor ground manifold: 1 states
ED ground manifold within DEG_TOL*omega_N of -2.6219892521: [((4, 4), 0)] (and their spin partners)
ED ground manifold members: [(4, 4, 0, '-2.6219892521')]

omega_k0 0.29; own omega0 of each set: anchor 0.000599, tail 0.00114, TASK 0.00116, joined 0.00114, ED member 0.00116, ED member half 0.00116, ED doublet 0.00116, ED global 0.00116; common omega0 (the anchor's) 0.000599

distance in units of the anchor's peak, own omega0:
   pair                          [0.125,0.25]  [0.25,0.5]  [0.5,1]  [1,2]  [2,8]   all
   TASK vs ED member                  0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
   TASK vs ED global                  0.5571       0.5255       0.2613       0.0096       0.0059   0.5571
   anchor vs ED global                0.0059       0.0073       0.0028       0.0024       0.0016   0.0073
   anchor vs ED member                0.5516       0.5191       0.2640       0.0072       0.0062   0.5516
   tail vs ED global                  0.0059       0.0073       0.0028       0.0024       0.0020   0.0073
   joined vs ED global                0.0058       0.0076       0.0073       0.0064       0.0054   0.0076
   ED member vs ED doublet            0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
   ED member vs ED global             0.5571       0.5255       0.2613       0.0096       0.0059   0.5571
   ED member vs ED member half        0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
   TASK vs anchor                     0.5516       0.5191       0.2640       0.0072       0.0062   0.5516

distance in units of the anchor's peak, common omega0:
   pair                          [0.125,0.25]  [0.25,0.5]  [0.5,1]  [1,2]  [2,8]   all
   TASK vs ED member                  0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
   TASK vs ED global                  0.5571       0.5255       0.2613       0.0096       0.0059   0.5571
   anchor vs ED global                0.0059       0.0073       0.0028       0.0024       0.0016   0.0073
   anchor vs ED member                0.5516       0.5191       0.2640       0.0072       0.0062   0.5516
   tail vs ED global                  0.0059       0.0073       0.0028       0.0024       0.0020   0.0073
   joined vs ED global                0.0058       0.0076       0.0073       0.0064       0.0054   0.0076
   ED member vs ED doublet            0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
   ED member vs ED global             0.5571       0.5255       0.2613       0.0096       0.0059   0.5571
   ED member vs ED member half        0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
   TASK vs anchor                     0.5516       0.5191       0.2640       0.0072       0.0062   0.5516

kernel-free: weight of the poles per band of |w|/omega_k0, electron (w > 0) / hole (w < 0):
   set               [0.125,0.25]        [0.25,0.5]        [0.5,1]        [1,2]        [2,8]        total
   anchor            -0.0000/-0.0000  0.0541/0.1101  0.1039/0.1634  0.3442/0.0778  0.1014/0.0448  1.000000
   tail              0.0000/-0.0000  0.0541/0.1101  0.1038/0.1634  0.3443/0.0777  0.1014/0.0448  1.000000
   TASK              0.0000/0.0000  0.0419/0.1477  0.0969/0.1240  0.3441/0.0804  0.1087/0.0497  1.000000
   joined            0.0000/-0.0000  0.0541/0.1101  0.1042/0.1647  0.3445/0.0795  0.1087/0.0497  1.015989
   ED member         0.0000/0.0000  0.0420/0.1514  0.0967/0.1211  0.3463/0.0802  0.1066/0.0491  1.000000
   ED member half    0.0000/0.0000  0.0420/0.1514  0.0967/0.1211  0.3463/0.0802  0.1066/0.0491  1.000000
   ED doublet        0.0000/0.0000  0.0420/0.1514  0.0967/0.1211  0.3463/0.0802  0.1066/0.0491  1.000000
   ED global         0.0000/0.0000  0.0541/0.1101  0.1039/0.1634  0.3438/0.0778  0.1019/0.0448  1.000000

lowest poles with weight > 1e-4 (w/omega_k0: weight):
   ED member  +0.0040:0.0002 +0.0265:0.0064 -0.2830:0.0854 -0.2830:0.0427 +0.3952:0.0279 +0.3952:0.0140 -0.4000:0.0110 -0.4991:0.0082 -0.4991:0.0041 +0.5326:0.0204
   ED global  +0.0040:0.0003 +0.2789:0.0441 -0.3599:0.1101 +0.4360:0.0100 +0.5323:0.0212 -0.5781:0.1430 +0.6655:0.0394 -0.7704:0.0187 +0.7766:0.0007 +0.8639:0.0102
   TASK       +0.0040:0.0002 +0.0265:0.0064 -0.2830:0.0854 -0.2830:0.0427 +0.3952:0.0279 +0.3953:0.0140 -0.4012:0.0114 -0.4991:0.0082 +0.5326:0.0204 +0.5331:0.0104
saved
```

`right_sector.py`:

```python
"""Lead of finding 5, second step: the same dimer on 7 Wilson sites with the
head in the ground sector of the chain (Nf 8, 2Sz 0, found by ed_dimer.py),
against the exact poles of ed_dimer.py (the global ground state, Nf 8
singlet, and the Nf 9 member). TASK alone, the tail alone and the joined
curve at the default join and at join_factor 0.5, for the heads in Nf 8 and
Nf 9; then the sector that charge_scan picks on this chain at maxm 256."""
import sys, time, warnings
sys.path.insert(0, "/l/ladovj1/night/lead/tests")
import numpy as np
from dmrgpy import nrgclustermps as ncm, nrgspectral
from test_impurity_cluster_nrg import CLUSTERS
from test_nrgclustermps import TD, hcluster, wilson

NH = 7
MU, k, TIPS = 0.3, "o0_up", {"o0": 0}
model = CLUSTERS["dimer"]
eps, t = wilson(NH)
d = np.load("/l/ladovj1/night/lead/lead_task/ed_dimer_nh%d.npz" % NH)
es, om0 = d["es"], float(d["om0"])
EXACT = {"ED global (Nf 8)": (d["ED_global_om"], d["ED_global_wt"]),
         "ED member (Nf 9)": (d["ED_member_om"], d["ED_member_wt"])}
B = ncm.CHECK_B
X = {n: nrgspectral.curve(es, *v, b=B) for n, v in EXACT.items()}
pk = np.max(np.abs(X["ED global (Nf 8)"]))
x = np.abs(es)/om0
bands = ((0.125, 0.25), (0.25, 0.5), (0.5, 1.0), (1.0, 2.0), (2.0, 8.0))
print("grid of ed_dimer.py, omega_k0 %.4g; units: the peak of the exact "
      "curve of the global ground state" % om0)
print("   %-44s" % "curve vs exact" + "".join("  [%.3g,%.3g]" % bd
                                              for bd in bands) + "     all")

def row(name, A, ref):
    dd = np.abs(A - X[ref])/pk
    print("   %-44s" % (name + " vs " + ref) + "".join(
        "  %11.4f" % np.max(dd[(x >= lo) & (x <= hi)]) for lo, hi in bands)
        + "  %7.4f" % np.max(dd), flush=True)

fc = ncm.cluster_head_chain(hcluster(model), [1.0, 0.0], TD, eps, t, mu=MU,
                            itensor_version=3, maxm=256, nsweeps=10)
for nf in (8, 9):
    np.random.seed(0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        c, e0 = ncm.sector_state(fc, nf)
    print("\nhead in Nf %d, 2Sz %d: energy %.10f" % (nf, nf % 2, e0))
    for jf in (None, 0.5):
        t0 = time.time()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r, info = ncm.head_tail_poles(c, 1, TIPS, keep=2000, Lambda=2.0,
                                          info=True, check_basis=False,
                                          join_factor=jf)
        A = nrgspectral.curve(es, *r.by_operator[k], b=B)
        At = nrgspectral.curve(es, *r.tail.by_operator[k], b=B)
        Ak = nrgspectral.curve(es, r.task[k]["omega"], r.task[k]["weight"],
                               b=B)
        tat = info["tail_against_task"]
        print("  join_factor %s (%.0f s): TASK e0 %.10f, tail_against_task "
              "%s, handover_change %.4f, converged %s"
              % (jf, time.time() - t0, r.task[k]["e0"],
                 None if tat is None else "%.4f" % tat["max"],
                 info["handover_change"]["max"], info["converged"]))
        for ref in EXACT:
            if jf is None:
                row("TASK alone", Ak, ref)
                row("tail alone", At, ref)
            row("joined, join_factor %s" % jf, A, ref)

print("\ncharge_scan of the head chain (maxm 256, default span and starts):")
t0 = time.time()
np.random.seed(0)
with warnings.catch_warnings(record=True) as wl:
    warnings.simplefilter("always")
    c, e0, energies = ncm.charge_scan(fc)
print("  head sector %s, energy %.10f (%.0f s)" % (c.head_sector, e0,
                                                  time.time() - t0))
for key in sorted(energies):
    print("  sector %s: %.10f" % (key, energies[key]))
for w in wl:
    if "Experimental" not in type(w.message).__name__:
        print("  warning:", str(w.message)[:160])
```

```
grid of ed_dimer.py, omega_k0 0.29; units: the peak of the exact curve of the global ground state
   curve vs exact                                [0.125,0.25]  [0.25,0.5]  [0.5,1]  [1,2]  [2,8]     all

head in Nf 8, 2Sz 0: energy -2.6219892521
  join_factor None (20 s): TASK e0 -2.6219892521, tail_against_task 0.0028, handover_change 0.2160, converged False
   TASK alone vs ED global (Nf 8)                     0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
   tail alone vs ED global (Nf 8)                     0.0060       0.0074       0.0028       0.0071       0.0027   0.0074
   joined, join_factor None vs ED global (Nf 8)       0.0060       0.0075       0.0033       0.0016       0.0002   0.0075
   TASK alone vs ED member (Nf 9)                     0.5600       0.5282       0.2627       0.0097       0.0059   0.5600
   tail alone vs ED member (Nf 9)                     0.5545       0.5218       0.2654       0.0079       0.0079   0.5545
   joined, join_factor None vs ED member (Nf 9)       0.5545       0.5218       0.2661       0.0080       0.0060   0.5545
  join_factor 0.5 (20 s): TASK e0 -2.6219892521, tail_against_task 0.0073, handover_change 0.2163, converged False
   joined, join_factor 0.5 vs ED global (Nf 8)        0.0055       0.0065       0.0032       0.0002       0.0000   0.0065
   joined, join_factor 0.5 vs ED member (Nf 9)        0.5549       0.5223       0.2659       0.0095       0.0059   0.5549

head in Nf 9, 2Sz 1: energy -2.6208285831
  join_factor None (21 s): TASK e0 -2.6208285831, tail_against_task 0.2634, handover_change 0.0010, converged True
   TASK alone vs ED global (Nf 8)                     0.5600       0.5282       0.2627       0.0097       0.0059   0.5600
   tail alone vs ED global (Nf 8)                     0.0060       0.0074       0.0028       0.0024       0.0020   0.0074
   joined, join_factor None vs ED global (Nf 8)       0.0058       0.0076       0.0073       0.0064       0.0054   0.0076
   TASK alone vs ED member (Nf 9)                     0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
   tail alone vs ED member (Nf 9)                     0.5545       0.5218       0.2654       0.0079       0.0079   0.5545
   joined, join_factor None vs ED member (Nf 9)       0.5546       0.5220       0.2701       0.0129       0.0007   0.5546
  join_factor 0.5 (21 s): TASK e0 -2.6208285831, tail_against_task 0.6056, handover_change 0.0011, converged True
   joined, join_factor 0.5 vs ED global (Nf 8)        0.0451       0.1383       0.1232       0.0068       0.0059   0.1383
   joined, join_factor 0.5 vs ED member (Nf 9)        0.5972       0.5819       0.1422       0.0120       0.0000   0.5972

charge_scan of the head chain (maxm 256, default span and starts):
  head sector {'Nf': 8, 'Sz': 0}, energy -2.6219892521 (28 s)
  sector (7, 1): -2.5173786155
  sector (8, 0): -2.6216462668
  sector (9, 1): -2.6205735872
  sector (10, 0): -2.6129915473
  warning: charge_scan: the state of the lowest sector Nf = 8 rests on a single solve at maxm = 256, so its spread over random starts is unknown (None in head_scan['spread
```

`ed_sector.py`:

```python
"""Lead of finding 5, third step: the exact diagonalization of ed_dimer.py
built sector by sector on occupation bit strings (so that 9 Wilson sites
fit), with its own Jordan-Wigner signs. Arguments: NH, MLAN (Lanczos
steps), ROUTES (1: also the dmrgpy routes, TASK on heads in Nf = nh + 2
and in the ground sector of the chain, the tail and the anchor at keep
4000; 0: the exact part only).

Prints the lowest energy of every sector around Nf = nh + 2, the exact T = 0
spectra of a^dag_{0 up} from the M >= 0 member of the lowest state of a
sector (up and dn averaged, which is the multiplet average), and with
ROUTES the distances of the routes to them per band of |w|/omega_k0."""
import sys, time, warnings
from itertools import combinations
sys.path.insert(0, "/l/ladovj1/night/lead/tests")
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from dmrgpy import nrgclustermps as ncm, nrgspectral, nrgmps
from test_impurity_cluster_nrg import CLUSTERS, cluster_shell
from test_nrgclustermps import TD, hcluster, wilson

NH, MLAN, ROUTES = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
MU, k, TIPS = 0.3, "o0_up", {"o0": 0}
model = CLUSTERS["dimer"]
eps, t = wilson(NH)
L = 2 + NH
NF = NH + 2
PC = np.array([bin(i).count("1") for i in range(1 << 12)], dtype=np.int64)

def popcount(x):
    return PC[x & 4095] + PC[(x >> 12) & 4095]

def UP(i):
    return 2*i

def DN(i):
    return 2*i + 1

# the terms: (coefficient, [(mode, dagger), ...] left to right)
terms = []

def add(cf, *ops):
    terms.append((float(cf), list(ops)))

def add_hc(cf, *ops):
    add(cf, *ops)
    add(cf, *[(m, not dg) for m, dg in reversed(ops)])

e, U = model["e"], model["U"]
for i in range(2):
    for m in (UP(i), DN(i)):
        add(e[i] - MU, (m, True), (m, False))
    add(U[i], (UP(i), True), (UP(i), False), (DN(i), True), (DN(i), False))
for (i, j), tt in model["hop"].items():
    for f in (UP, DN):
        add_hc(tt, (f(i), True), (f(j), False))
add_hc(model["Jp"], (UP(0), True), (UP(1), False), (DN(0), True),
       (DN(1), False))
JH = model["JH"]
for s0, f0 in ((1, UP), (-1, DN)):
    for s1, f1 in ((1, UP), (-1, DN)):
        add(-2*JH*0.25*s0*s1, (f0(0), True), (f0(0), False), (f1(1), True),
            (f1(1), False))
# -JH (S+_0 S-_1 + S-_0 S+_1), S+ = c^dag_up c_dn
add_hc(-JH, (UP(0), True), (DN(0), False), (DN(1), True), (UP(1), False))
for f in (UP, DN):
    add_hc(TD, (f(0), True), (f(2), False))
for m in range(NH):
    for f in (UP, DN):
        if eps[m] != 0.0:
            add(eps[m], (f(2 + m), True), (f(2 + m), False))
        if m < NH - 1:
            add_hc(t[m], (f(2 + m), True), (f(3 + m), False))

def basis(nu, nd):
    ups = [sum(1 << UP(i) for i in c) for c in combinations(range(L), nu)]
    dns = [sum(1 << DN(i) for i in c) for c in combinations(range(L), nd)]
    return np.sort((np.array(ups, dtype=np.int64)[:, None]
                    + np.array(dns, dtype=np.int64)[None, :]).ravel())

def apply(states, ops):
    """the product ops (left to right) on the basis states: (target states,
    amplitudes, source positions)."""
    s = states.copy()
    amp = np.ones(len(s))
    ok = np.ones(len(s), dtype=bool)
    for m, dg in reversed(ops):
        occ = (s >> m) & 1
        ok &= (occ == 0) if dg else (occ == 1)
        amp *= 1.0 - 2.0*(popcount(s & ((1 << m) - 1)) & 1)
        s = s ^ (1 << m)
    src = np.nonzero(ok)[0]
    return s[src], amp[src], src

def locate(target, states):
    pos = np.searchsorted(target, states)
    pos = np.minimum(pos, len(target) - 1)
    if not np.all(target[pos] == states):
        raise RuntimeError("a term leaves the sector")
    return pos

_H = {}

def hsec(nu, nd):
    if (nu, nd) not in _H:
        b = basis(nu, nd)
        rows, cols, data = [], [], []
        for cf, ops in terms:
            s2, amp, src = apply(b, ops)
            rows.append(locate(b, s2))
            cols.append(src)
            data.append(cf*amp)
        Hs = sp.csr_matrix((np.concatenate(data), (np.concatenate(rows),
                                                   np.concatenate(cols))),
                           shape=(len(b), len(b)))
        _H[(nu, nd)] = (b, Hs)
    return _H[(nu, nd)]

def lowest(nu, nd, kk=3):
    b, Hs = hsec(nu, nd)
    w, v = sla.eigsh(Hs, k=kk, which="SA", tol=1e-13)
    o = np.argsort(w)
    return w[o], v[:, o]

t0 = time.time()
print("nh %d, %d sites, Nf = nh + 2 = %d, Lanczos steps %d" % (NH, L, NF,
                                                               MLAN))
E = {}
for nf in range(NF - 2, NF + 3):
    for two_sz in (nf % 2, nf % 2 + 2):
        nu, nd = (nf + two_sz)//2, (nf - two_sz)//2
        if 0 <= nd <= nu <= L:
            E[(nu, nd)] = lowest(nu, nd)
            print("  Nf %2d 2Sz %+d (%d,%d) dim %6d: %s" % (
                nf, two_sz, nu, nd, len(hsec(nu, nd)[0]),
                " ".join("%.10f" % x for x in E[(nu, nd)][0])), flush=True)
emin_key = min(E, key=lambda q: E[q][0][0])
emin = E[emin_key][0][0]
print("sectors in %.0f s; each lowest minus the global lowest (%.10f in "
      "(%d,%d)):" % ((time.time() - t0, emin) + emin_key))
for key in sorted(E, key=lambda q: E[q][0][0]):
    print("  (%d,%d) Nf %d 2Sz %d: %.4e" % (key[0], key[1], sum(key),
                                           key[0] - key[1], E[key][0][0] - emin))
_H.clear()

def lanczos(Hs, v0, m):
    nrm = np.linalg.norm(v0)
    V = np.zeros((m, len(v0)))
    q = v0/nrm
    al, be = [], []
    for j in range(m):
        V[j] = q
        w = Hs @ q
        al.append(float(q @ w))
        for _ in range(2):
            w = w - V[:j + 1].T @ (V[:j + 1] @ w)
        bb = np.linalg.norm(w)
        if bb < 1e-12*max(1.0, abs(al[-1])) or j == m - 1:
            break
        be.append(bb)
        q = w/bb
    T = np.diag(al) + np.diag(be[:len(al) - 1], 1) + np.diag(
        be[:len(al) - 1], -1)
    th, Ut = np.linalg.eigh(T)
    return th, nrm**2*Ut[0]**2

def spectrum(key, m):
    """(up + dn)/2 of a^dag_0 from the lowest state of the sector key."""
    nu, nd = key
    b, Hs = hsec(nu, nd)
    w, v = sla.eigsh(Hs, k=3, which="SA", tol=1e-13)
    o = np.argsort(w)
    e0, g = w[o[0]], v[:, o[0]]
    om, wt = [], []
    for f in (UP, DN):
        for dg, sign in ((True, 1.0), (False, -1.0)):
            s2, amp, src = apply(b, [(f(0), dg)])
            dnu = (1 if dg else -1) if f is UP else 0
            dnd = (1 if dg else -1) if f is DN else 0
            tkey = (nu + dnu, nd + dnd)
            if not (0 <= tkey[0] <= L and 0 <= tkey[1] <= L):
                continue
            bt, Ht = hsec(*tkey)
            y = np.zeros(len(bt))
            np.add.at(y, locate(bt, s2), amp*g[src])
            th, ww = lanczos(Ht, y, m)
            om.append(sign*(th - e0))
            wt.append(0.5*ww)
            _H.pop(tkey, None)
    return np.concatenate(om), np.concatenate(wt), e0

member_key = ((NF + NF % 2)//2, (NF - NF % 2)//2)
EX = {}
for name, key in (("member", member_key), ("global", emin_key)):
    if name == "global" and key == member_key:
        EX[name] = EX["member"]
        continue
    t0 = time.time()
    om, wt, e0 = spectrum(key, MLAN)
    om2, wt2, _ = spectrum(key, MLAN//2)
    EX[name] = (om, wt)
    EX[name + " half"] = (om2, wt2)
    print("exact poles from the lowest state of (%d,%d), E0 %.10f: sum rule "
          "%.12f (%.0f s)" % (key + (e0, np.sum(wt), time.time() - t0)),
          flush=True)
    _H.clear()
np.savez("/l/ladovj1/night/lead/lead_task/ed_sector_nh%d.npz" % NH,
         **{n.replace(" ", "_") + "_om": v[0] for n, v in EX.items()},
         **{n.replace(" ", "_") + "_wt": v[1] for n, v in EX.items()})
if NH == 7:
    d = np.load("/l/ladovj1/night/lead/lead_task/ed_dimer_nh7.npz")
    es = d["es"]
    for n, m in (("member", "ED_member"), ("global", "ED_global")):
        A = nrgspectral.curve(es, *EX[n], b=ncm.CHECK_B)
        R = nrgspectral.curve(es, d[m + "_om"], d[m + "_wt"], b=ncm.CHECK_B)
        print("nh 7 check against ed_dimer.py, %s: max difference %.2e of "
              "the peak" % (n, np.max(np.abs(A - R))/np.max(np.abs(R))))
if not ROUTES:
    sys.exit(0)

# --- the routes -------------------------------------------------------------
st = cluster_shell(model, [1.0, 0.0], TIPS, mu=MU)
st = nrgspectral.StartShell(st.E, st.F, st.ops, st.shift, anti=st.anti,
                            omega=0.5, info=st.info)
t0 = time.time()
rr = nrgspectral.spectral_poles(st, eps, np.concatenate([[TD], t]),
                                keep=4000, T=0.0)
omN = float(rr.omega_n[-1])
o = np.argsort(rr.spectrum)
print("\nanchor keep 4000 (%.0f s), omega_N %.4g, DEG_TOL*omega_N %.3g; "
      "lowest levels of its last shell:" % (time.time() - t0, omN,
                                            nrgspectral.DEG_TOL*omN))
for i in o[:6]:
    print("   %.6e  %s" % (rr.spectrum[i], rr.labels[i]))
print("anchor ground manifold: %d states"
      % int(np.sum(rr.spectrum <= nrgspectral.DEG_TOL*omN)))
fc = ncm.cluster_head_chain(hcluster(model), [1.0, 0.0], TD, eps, t, mu=MU,
                            itensor_version=3, maxm=256, nsweeps=10)
bands = ((0.125, 0.25), (0.25, 0.5), (0.5, 1.0), (1.0, 2.0), (2.0, 8.0))
heads = [NF] + ([sum(emin_key)] if sum(emin_key) != NF else [])
for nf in heads:
    np.random.seed(0)
    t0 = time.time()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        c, e0 = ncm.sector_state(fc, nf)
        r, info = ncm.head_tail_poles(c, 1, TIPS, keep=2000, Lambda=2.0,
                                      info=True, check_basis=False)
    es = ncm._check_grid(c, r.tail)
    om0 = r.omega_k0
    x = np.abs(es)/om0
    B = ncm.CHECK_B
    X = {n: nrgspectral.curve(es, *EX[n], b=B) for n in EX}
    pk = np.max(np.abs(X["global"]))
    C = {"TASK": nrgspectral.curve(es, r.task[k]["omega"],
                                   r.task[k]["weight"], b=B),
         "tail": nrgspectral.curve(es, *r.tail.by_operator[k], b=B),
         "joined": nrgspectral.curve(es, *r.by_operator[k], b=B),
         "anchor": nrgspectral.curve(es, *rr.by_operator[k], b=B),
         "exact member": X["member"], "exact member half": X["member half"]}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        p = nrgmps.task_poles(c, [c.Cdagup[c.orbital_pos[0]]], nkry=90,
                              compress_h=True)
    n = p["dimension"]
    ws, wh = p["omega"][:n], p["weight"][n:]
    j = int(np.argmin(ws))
    tat = info["tail_against_task"]
    print("\nTASK of a^dag_0up alone (nrgmps.task_poles, nkry 90): lowest "
          "Ritz energy of P(H-E0)P %.6e (its hole weight %.2e, residual "
          "%.1e), %d Ritz energies below 0" % (ws[j], wh[j],
                                              p["residual"][j],
                                              int(np.sum(ws < 0))))
    print("head in Nf %d, 2Sz %d: energy %.10f (exact %.10f), TASK e0 "
          "%.10f, omega_k0 %.4g, tail_against_task %s, converged %s (%.0f s)"
          % (nf, nf % 2, e0, E[((nf + nf % 2)//2, (nf - nf % 2)//2)][0][0],
             r.task[k]["e0"], om0, None if tat is None else "%.4f"
             % tat["max"], info["converged"], time.time() - t0))
    print("   %-34s" % "units: peak of exact global" + "".join(
        "  [%.3g,%.3g]" % bd for bd in bands) + "     all")
    for a_, b_ in (("TASK", "member"), ("TASK", "global"),
                   ("anchor", "global"), ("anchor", "member"),
                   ("tail", "global"), ("joined", "global"),
                   ("exact member", "global"),
                   ("exact member half", "member")):
        dd = np.abs(C[a_] - X[b_])/pk
        print("   %-34s" % (a_ + " vs exact " + b_) + "".join(
            "  %11.4f" % np.max(dd[(x >= lo) & (x <= hi)])
            for lo, hi in bands) + "  %7.4f" % np.max(dd), flush=True)
```

```
nh 7, 9 sites, Nf = nh + 2 = 9, Lanczos steps 600
  Nf  7 2Sz +1 (4,3) dim  10584: -2.5176275404 -2.4543694616 -2.3985954412
  Nf  7 2Sz +3 (5,2) dim   4536: -2.3825653226 -2.3004181787 -2.2299054243
  Nf  8 2Sz +0 (4,4) dim  15876: -2.6219892521 -2.5387834461 -2.5048388479
  Nf  8 2Sz +2 (5,3) dim  10584: -2.5387834461 -2.4761164874 -2.4350932017
  Nf  9 2Sz +1 (5,4) dim  15876: -2.6208285831 -2.5411263373 -2.4955615144
  Nf  9 2Sz +3 (6,3) dim   7056: -2.4803207231 -2.3886742207 -2.3543307496
  Nf 10 2Sz +0 (5,5) dim  15876: -2.6131522520 -2.5062387948 -2.4854607160
  Nf 10 2Sz +2 (6,4) dim  10584: -2.5062387948 -2.4664056961 -2.3910609395
  Nf 11 2Sz +1 (6,5) dim  10584: -2.4823594497 -2.3829029192 -2.3476863020
  Nf 11 2Sz +3 (7,4) dim   4536: -2.3336934719 -2.2230922358 -2.1894491882
sectors in 1 s; each lowest minus the global lowest (-2.6219892521 in (4,4)):
  (4,4) Nf 8 2Sz 0: 0.0000e+00
  (5,4) Nf 9 2Sz 1: 1.1607e-03
  (5,5) Nf 10 2Sz 0: 8.8370e-03
  (5,3) Nf 8 2Sz 2: 8.3206e-02
  (4,3) Nf 7 2Sz 1: 1.0436e-01
  (6,4) Nf 10 2Sz 2: 1.1575e-01
  (6,5) Nf 11 2Sz 1: 1.3963e-01
  (6,3) Nf 9 2Sz 3: 1.4167e-01
  (5,2) Nf 7 2Sz 3: 2.3942e-01
  (7,4) Nf 11 2Sz 3: 2.8830e-01
exact poles from the lowest state of (5,4), E0 -2.6208285831: sum rule 1.000000000000 (13 s)
exact poles from the lowest state of (4,4), E0 -2.6219892521: sum rule 1.000000000000 (14 s)
nh 7 check against ed_dimer.py, member: max difference 7.52e-13 of the peak
nh 7 check against ed_dimer.py, global: max difference 2.42e-12 of the peak

anchor keep 4000 (7 s), omega_N 0.1059, DEG_TOL*omega_N 1.06e-05; lowest levels of its last shell:
   0.000000e+00  (8, 0)
   1.160669e-03  (9, 1)
   1.160669e-03  (9, -1)
   8.837000e-03  (10, 0)
   8.086292e-02  (9, 1)
   8.086292e-02  (9, -1)
anchor ground manifold: 1 states

TASK of a^dag_0up alone (nrgmps.task_poles, nkry 90): lowest Ritz energy of P(H-E0)P -1.160669e-03 (its hole weight 3.03e-04, residual 9.7e-16), 1 Ritz energies below 0
head in Nf 9, 2Sz 1: energy -2.6208285831 (exact -2.6208285831), TASK e0 -2.6208285831, omega_k0 0.29, tail_against_task 0.2634, converged True (55 s)
   units: peak of exact global         [0.125,0.25]  [0.25,0.5]  [0.5,1]  [1,2]  [2,8]     all
   TASK vs exact member                     0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
   TASK vs exact global                     0.5600       0.5282       0.2627       0.0097       0.0059   0.5600
   anchor vs exact global                   0.0060       0.0073       0.0028       0.0024       0.0016   0.0073
   anchor vs exact member                   0.5545       0.5219       0.2654       0.0073       0.0062   0.5545
   tail vs exact global                     0.0060       0.0074       0.0028       0.0024       0.0020   0.0074
   joined vs exact global                   0.0058       0.0076       0.0073       0.0064       0.0054   0.0076
   exact member vs exact global             0.5600       0.5282       0.2627       0.0097       0.0059   0.5600
   exact member half vs exact member        0.0000       0.0000       0.0000       0.0000       0.0000   0.0000

TASK of a^dag_0up alone (nrgmps.task_poles, nkry 90): lowest Ritz energy of P(H-E0)P 1.160669e-03 (its hole weight 8.28e-34, residual 8.0e-17), 0 Ritz energies below 0
head in Nf 8, 2Sz 0: energy -2.6219892521 (exact -2.6219892521), TASK e0 -2.6219892521, omega_k0 0.29, tail_against_task 0.0028, converged False (50 s)
   units: peak of exact global         [0.125,0.25]  [0.25,0.5]  [0.5,1]  [1,2]  [2,8]     all
   TASK vs exact member                     0.5600       0.5282       0.2627       0.0097       0.0059   0.5600
   TASK vs exact global                     0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
   anchor vs exact global                   0.0060       0.0073       0.0028       0.0024       0.0016   0.0073
   anchor vs exact member                   0.5545       0.5219       0.2654       0.0073       0.0062   0.5545
   tail vs exact global                     0.0060       0.0074       0.0028       0.0071       0.0027   0.0074
   joined vs exact global                   0.0060       0.0075       0.0033       0.0016       0.0002   0.0075
   exact member vs exact global             0.5600       0.5282       0.2627       0.0097       0.0059   0.5600
   exact member half vs exact member        0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
```

```
nh 9, 11 sites, Nf = nh + 2 = 11, Lanczos steps 300
  Nf  9 2Sz +1 (5,4) dim 152460: -2.7185422813 -2.6691554991 -2.6539185840
  Nf  9 2Sz +3 (6,3) dim  76230: -2.6194295392 -2.5736848495 -2.5493865156
  Nf 10 2Sz +0 (5,5) dim 213444: -2.7787043529 -2.7209539160 -2.7144439384
  Nf 10 2Sz +2 (6,4) dim 152460: -2.7209539160 -2.6795424126 -2.6564410374
  Nf 11 2Sz +1 (6,5) dim 213444: -2.7772719135 -2.7200023915 -2.7121929280
  Nf 11 2Sz +3 (7,4) dim 108900: -2.6661588805 -2.6368068341 -2.6038299215
  Nf 12 2Sz +0 (6,6) dim 213444: -2.7739712213 -2.7122210090 -2.7086971357
  Nf 12 2Sz +2 (7,5) dim 152460: -2.7122210090 -2.6644866557 -2.6425568830
  Nf 13 2Sz +1 (7,6) dim 152460: -2.7068394651 -2.6447882167 -2.6324713888
  Nf 13 2Sz +3 (8,5) dim  76230: -2.5842312596 -2.5567338757 -2.5102003070
sectors in 13 s; each lowest minus the global lowest (-2.7787043529 in (5,5)):
  (5,5) Nf 10 2Sz 0: 0.0000e+00
  (6,5) Nf 11 2Sz 1: 1.4324e-03
  (6,6) Nf 12 2Sz 0: 4.7331e-03
  (6,4) Nf 10 2Sz 2: 5.7750e-02
  (5,4) Nf 9 2Sz 1: 6.0162e-02
  (7,5) Nf 12 2Sz 2: 6.6483e-02
  (7,6) Nf 13 2Sz 1: 7.1865e-02
  (7,4) Nf 11 2Sz 3: 1.1255e-01
  (6,3) Nf 9 2Sz 3: 1.5927e-01
  (8,5) Nf 13 2Sz 3: 1.9447e-01
exact poles from the lowest state of (6,5), E0 -2.7772719135: sum rule 1.000000000000 (61 s)
exact poles from the lowest state of (5,5), E0 -2.7787043529: sum rule 1.000000000000 (61 s)

anchor keep 4000 (10 s), omega_N 0.05189, DEG_TOL*omega_N 5.19e-06; lowest levels of its last shell:
   0.000000e+00  (10, 0)
   1.432439e-03  (11, 1)
   1.432439e-03  (11, -1)
   4.733132e-03  (12, 0)
   5.775044e-02  (10, 2)
   5.775044e-02  (10, -2)
anchor ground manifold: 1 states

TASK of a^dag_0up alone (nrgmps.task_poles, nkry 90): lowest Ritz energy of P(H-E0)P -1.432439e-03 (its hole weight 9.76e-04, residual 7.9e-12), 1 Ritz energies below 0
head in Nf 11, 2Sz 1: energy -2.7772719112 (exact -2.7772719135), TASK e0 -2.7772719112, omega_k0 0.29, tail_against_task 0.1117, converged True (181 s)
   units: peak of exact global         [0.125,0.25]  [0.25,0.5]  [0.5,1]  [1,2]  [2,8]     all
   TASK vs exact member                     0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
   TASK vs exact global                     0.2505       0.1912       0.1141       0.0125       0.0053   0.4810
   anchor vs exact global                   0.0067       0.0069       0.0032       0.0013       0.0008   0.0069
   anchor vs exact member                   0.2454       0.1843       0.1119       0.0134       0.0060   0.4806
   tail vs exact global                     0.0067       0.0069       0.0044       0.0050       0.0011   0.0069
   joined vs exact global                   0.0067       0.0069       0.0077       0.0090       0.0037   0.0090
   exact member vs exact global             0.2505       0.1912       0.1141       0.0125       0.0053   0.4810
   exact member half vs exact member        0.0000       0.0000       0.0000       0.0000       0.0000   0.0000

TASK of a^dag_0up alone (nrgmps.task_poles, nkry 90): lowest Ritz energy of P(H-E0)P 1.432440e-03 (its hole weight 1.50e-31, residual 3.4e-12), 0 Ritz energies below 0
head in Nf 10, 2Sz 0: energy -2.7787043502 (exact -2.7787043529), TASK e0 -2.7787043502, omega_k0 0.29, tail_against_task 0.0043, converged True (170 s)
   units: peak of exact global         [0.125,0.25]  [0.25,0.5]  [0.5,1]  [1,2]  [2,8]     all
   TASK vs exact member                     0.2505       0.1912       0.1141       0.0125       0.0053   0.4810
   TASK vs exact global                     0.0000       0.0000       0.0000       0.0000       0.0000   0.0001
   anchor vs exact global                   0.0067       0.0069       0.0032       0.0013       0.0008   0.0069
   anchor vs exact member                   0.2454       0.1843       0.1119       0.0134       0.0060   0.4806
   tail vs exact global                     0.0067       0.0069       0.0043       0.0050       0.0011   0.0069
   joined vs exact global                   0.0068       0.0070       0.0028       0.0012       0.0005   0.0070
   exact member vs exact global             0.2505       0.1912       0.1141       0.0125       0.0053   0.4810
   exact member half vs exact member        0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
```

```
nh 5, 7 sites, Nf = nh + 2 = 7, Lanczos steps 300
  Nf  5 2Sz +1 (3,2) dim    735: -2.1485552724 -2.0066469487 -1.9330464805
  Nf  5 2Sz +3 (4,1) dim    245: -1.9194215878 -1.7898147752 -1.7170501186
  Nf  6 2Sz +0 (3,3) dim   1225: -2.2976966618 -2.2039125375 -2.1227853708
  Nf  6 2Sz +2 (4,2) dim    735: -2.2039125375 -2.0804845455 -2.0036047141
  Nf  7 2Sz +1 (4,3) dim   1225: -2.3001009823 -2.2043299679 -2.1323474555
  Nf  7 2Sz +3 (5,2) dim    441: -2.1323474555 -1.9181447186 -1.8744241726
  Nf  8 2Sz +0 (4,4) dim   1225: -2.2823461448 -2.1505619859 -2.0408565592
  Nf  8 2Sz +2 (5,3) dim    735: -2.1505619859 -2.0354509092 -1.9298522635
  Nf  9 2Sz +1 (5,4) dim    735: -2.0374901546 -1.9157496617 -1.8577203586
  Nf  9 2Sz +3 (6,3) dim    245: -1.8577203586 -1.6638638876 -1.6317952265
sectors in 0 s; each lowest minus the global lowest (-2.3001009823 in (4,3)):
  (4,3) Nf 7 2Sz 1: 0.0000e+00
  (3,3) Nf 6 2Sz 0: 2.4043e-03
  (4,4) Nf 8 2Sz 0: 1.7755e-02
  (4,2) Nf 6 2Sz 2: 9.6188e-02
  (5,3) Nf 8 2Sz 2: 1.4954e-01
  (3,2) Nf 5 2Sz 1: 1.5155e-01
  (5,2) Nf 7 2Sz 3: 1.6775e-01
  (5,4) Nf 9 2Sz 1: 2.6261e-01
  (4,1) Nf 5 2Sz 3: 3.8068e-01
  (6,3) Nf 9 2Sz 3: 4.4238e-01
exact poles from the lowest state of (4,3), E0 -2.3001009823: sum rule 1.000000000000 (0 s)

anchor keep 4000 (4 s), omega_N 0.2402, DEG_TOL*omega_N 2.4e-05; lowest levels of its last shell:
   0.000000e+00  (7, -1)
   0.000000e+00  (7, 1)
   2.404320e-03  (6, 0)
   1.775484e-02  (8, 0)
   9.577101e-02  (7, -1)
   9.577101e-02  (7, 1)
anchor ground manifold: 2 states

TASK of a^dag_0up alone (nrgmps.task_poles, nkry 90): lowest Ritz energy of P(H-E0)P 8.172244e-14 (its hole weight 6.84e-30, residual 3.1e-07), 0 Ritz energies below 0
head in Nf 7, 2Sz 1: energy -2.3001009823 (exact -2.3001009823), TASK e0 -2.3001009823, omega_k0 0.29, tail_against_task 0.0028, converged False (4 s)
   units: peak of exact global         [0.125,0.25]  [0.25,0.5]  [0.5,1]  [1,2]  [2,8]     all
   TASK vs exact member                     0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
   TASK vs exact global                     0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
   anchor vs exact global                   0.0019       0.0048       0.0025       0.0012       0.0001   0.0048
   anchor vs exact member                   0.0019       0.0048       0.0025       0.0012       0.0001   0.0048
   tail vs exact global                     0.0019       0.0046       0.0028       0.0200       0.0223   0.0223
   joined vs exact global                   0.0019       0.0047       0.0027       0.0015       0.0003   0.0051
   exact member vs exact global             0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
   exact member half vs exact member        0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
nh 6, 8 sites, Nf = nh + 2 = 8, Lanczos steps 300
  Nf  6 2Sz +0 (3,3) dim   3136: -2.3703434609 -2.3095373557 -2.2513030080
  Nf  6 2Sz +2 (4,2) dim   1960: -2.3095373557 -2.1896768699 -2.1492514223
  Nf  7 2Sz +1 (4,3) dim   3920: -2.4627574651 -2.3859522527 -2.3050571832
  Nf  7 2Sz +3 (5,2) dim   1568: -2.3050571832 -2.1844940870 -2.1175925553
  Nf  8 2Sz +0 (4,4) dim   4900: -2.5297586648 -2.4189255474 -2.3585187053
  Nf  8 2Sz +2 (5,3) dim   3136: -2.4189255474 -2.3438507496 -2.2754579512
  Nf  9 2Sz +1 (5,4) dim   3920: -2.4379099852 -2.3369328604 -2.2833351704
  Nf  9 2Sz +3 (6,3) dim   1568: -2.2833351704 -2.1187017515 -2.0979320578
  Nf 10 2Sz +0 (5,5) dim   3136: -2.3392003403 -2.2094477698 -2.1611016829
  Nf 10 2Sz +2 (6,4) dim   1960: -2.2094477698 -2.1508161288 -2.0398705328
sectors in 0 s; each lowest minus the global lowest (-2.5297586648 in (4,4)):
  (4,4) Nf 8 2Sz 0: 0.0000e+00
  (4,3) Nf 7 2Sz 1: 6.7001e-02
  (5,4) Nf 9 2Sz 1: 9.1849e-02
  (5,3) Nf 8 2Sz 2: 1.1083e-01
  (3,3) Nf 6 2Sz 0: 1.5942e-01
  (5,5) Nf 10 2Sz 0: 1.9056e-01
  (4,2) Nf 6 2Sz 2: 2.2022e-01
  (5,2) Nf 7 2Sz 3: 2.2470e-01
  (6,3) Nf 9 2Sz 3: 2.4642e-01
  (6,4) Nf 10 2Sz 2: 3.2031e-01
exact poles from the lowest state of (4,4), E0 -2.5297586648: sum rule 1.000000000000 (1 s)

anchor keep 4000 (5 s), omega_N 0.1591, DEG_TOL*omega_N 1.59e-05; lowest levels of its last shell:
   0.000000e+00  (8, 0)
   6.700120e-02  (7, -1)
   6.700120e-02  (7, 1)
   9.184868e-02  (9, -1)
   9.184868e-02  (9, 1)
   1.108331e-01  (8, -2)
anchor ground manifold: 1 states

TASK of a^dag_0up alone (nrgmps.task_poles, nkry 90): lowest Ritz energy of P(H-E0)P 6.700120e-02 (its hole weight 8.55e-02, residual 6.9e-13), 0 Ritz energies below 0
head in Nf 8, 2Sz 0: energy -2.5297586648 (exact -2.5297586648), TASK e0 -2.5297586648, omega_k0 0.29, tail_against_task 0.0038, converged False (15 s)
   units: peak of exact global         [0.125,0.25]  [0.25,0.5]  [0.5,1]  [1,2]  [2,8]     all
   TASK vs exact member                     0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
   TASK vs exact global                     0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
   anchor vs exact global                   0.0084       0.0110       0.0028       0.0028       0.0010   0.0110
   anchor vs exact member                   0.0084       0.0110       0.0028       0.0028       0.0010   0.0110
   tail vs exact global                     0.0088       0.0101       0.0038       0.0068       0.0065   0.0101
   joined vs exact global                   0.0088       0.0101       0.0037       0.0012       0.0002   0.0101
   exact member vs exact global             0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
   exact member half vs exact member        0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
nh 8, 10 sites, Nf = nh + 2 = 10, Lanczos steps 300
  Nf  8 2Sz +0 (4,4) dim  44100: -2.6492394940 -2.5884406232 -2.5659929032
  Nf  8 2Sz +2 (5,3) dim  30240: -2.5884406232 -2.5313593251 -2.5043679945
  Nf  9 2Sz +1 (5,4) dim  52920: -2.6942753033 -2.6331633702 -2.6039716064
  Nf  9 2Sz +3 (6,3) dim  25200: -2.5727768936 -2.5169851921 -2.4849013874
  Nf 10 2Sz +0 (5,5) dim  63504: -2.7338127877 -2.6534885390 -2.6425004425
  Nf 10 2Sz +2 (6,4) dim  44100: -2.6534885390 -2.6118921653 -2.5688592598
  Nf 11 2Sz +1 (6,5) dim  52920: -2.6856682519 -2.6084008926 -2.5930493054
  Nf 11 2Sz +3 (7,4) dim  25200: -2.5530354356 -2.5013050806 -2.4612320617
  Nf 12 2Sz +0 (6,6) dim  44100: -2.6351205340 -2.5481967045 -2.5414781526
  Nf 12 2Sz +2 (7,5) dim  30240: -2.5481967045 -2.5038898510 -2.4523145752
sectors in 2 s; each lowest minus the global lowest (-2.7338127877 in (5,5)):
  (5,5) Nf 10 2Sz 0: 0.0000e+00
  (5,4) Nf 9 2Sz 1: 3.9537e-02
  (6,5) Nf 11 2Sz 1: 4.8145e-02
  (6,4) Nf 10 2Sz 2: 8.0324e-02
  (4,4) Nf 8 2Sz 0: 8.4573e-02
  (6,6) Nf 12 2Sz 0: 9.8692e-02
  (5,3) Nf 8 2Sz 2: 1.4537e-01
  (6,3) Nf 9 2Sz 3: 1.6104e-01
  (7,4) Nf 11 2Sz 3: 1.8078e-01
  (7,5) Nf 12 2Sz 2: 1.8562e-01
exact poles from the lowest state of (5,5), E0 -2.7338127877: sum rule 1.000000000000 (17 s)

anchor keep 4000 (8 s), omega_N 0.07365, DEG_TOL*omega_N 7.36e-06; lowest levels of its last shell:
   0.000000e+00  (10, 0)
   3.953749e-02  (9, 1)
   3.953749e-02  (9, -1)
   4.814454e-02  (11, 1)
   4.814454e-02  (11, -1)
   8.032425e-02  (10, 0)
anchor ground manifold: 1 states

TASK of a^dag_0up alone (nrgmps.task_poles, nkry 90): lowest Ritz energy of P(H-E0)P 3.953749e-02 (its hole weight 2.16e-02, residual 3.6e-15), 0 Ritz energies below 0
head in Nf 10, 2Sz 0: energy -2.7338127870 (exact -2.7338127877), TASK e0 -2.7338127870, omega_k0 0.29, tail_against_task 0.0046, converged True (112 s)
   units: peak of exact global         [0.125,0.25]  [0.25,0.5]  [0.5,1]  [1,2]  [2,8]     all
   TASK vs exact member                     0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
   TASK vs exact global                     0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
   anchor vs exact global                   0.0098       0.0094       0.0046       0.0017       0.0009   0.0098
   anchor vs exact member                   0.0098       0.0094       0.0046       0.0017       0.0009   0.0098
   tail vs exact global                     0.0098       0.0094       0.0046       0.0020       0.0009   0.0098
   joined vs exact global                   0.0098       0.0094       0.0052       0.0007       0.0002   0.0098
   exact member vs exact global             0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
   exact member half vs exact member        0.0000       0.0000       0.0000       0.0000       0.0000   0.0000
```

`extra.py`:

```python
"""Lead of finding 5, last step. (A) nh 7: the anchor at keep 4000 and 2000
with 200 and 2000 bins per decade, and the tail of the head in its ground
sector (Nf 8) with 2000 bins, against the exact ground-state curve of
ed_sector.py: is their common 0.006 the mesh or the keep? (B) The heads in
their ground sector at nh 5, 6, 7: which certificate sets converged False.
(C) nh 9: the head in its ground sector (Nf 10) at join_factor 0.5 and at
the default join, against the exact ground-state curve."""
import sys, time, warnings
sys.path.insert(0, "/l/ladovj1/night/lead/tests")
import numpy as np
from dmrgpy import nrgclustermps as ncm, nrgspectral
from test_impurity_cluster_nrg import CLUSTERS, cluster_shell
from test_nrgclustermps import TD, hcluster, wilson

MU, k, TIPS = 0.3, "o0_up", {"o0": 0}
model = CLUSTERS["dimer"]
B = ncm.CHECK_B
bands = ((0.125, 0.25), (0.25, 0.5), (0.5, 1.0), (1.0, 2.0), (2.0, 8.0))
GROUND = {5: 7, 6: 8, 7: 8, 9: 10}

def exact(nh):
    d = np.load("/l/ladovj1/night/lead/lead_task/ed_sector_nh%d.npz" % nh)
    return d["global_om"], d["global_wt"]

def head(nh, nf):
    eps, t = wilson(nh)
    fc = ncm.cluster_head_chain(hcluster(model), [1.0, 0.0], TD, eps, t,
                                mu=MU, itensor_version=3, maxm=256,
                                nsweeps=10)
    np.random.seed(0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return ncm.sector_state(fc, nf)

def run(c, jf=None, **kw):
    t0 = time.time()
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        r, info = ncm.head_tail_poles(c, 1, TIPS, keep=2000, Lambda=2.0,
                                      info=True, check_basis=False,
                                      join_factor=jf, **kw)
    msgs = [str(w.message)[:150] for w in wl
            if "Experimental" not in type(w.message).__name__]
    return r, info, msgs, time.time() - t0

def certificates(info, msgs):
    tat = info["tail_against_task"]
    kr = info["task_krylov"][k]
    hc = info["handover_change"]
    print("   converged %s | handover_change %s | tail_against_task %s | "
          "task_missing %.1e | TASK krylov converged %s, blocks %s"
          % (info["converged"], None if hc is None else "%.4f" % hc["max"],
             None if tat is None else "%.4f" % tat["max"],
             info["task_missing"][k], kr["converged"], kr["blocks"]))
    for m in msgs:
        print("   warning:", m)

def row(name, A, X, x, pk):
    d = np.abs(A - X)/pk
    print("   %-44s" % name + "".join(
        "  %7.4f" % np.max(d[(x >= lo) & (x <= hi)]) for lo, hi in bands)
        + "  %7.4f" % np.max(d), flush=True)

hdr = "   %-44s" % "vs exact ground state, units of its peak" + "".join(
    "  [%.3g,%.3g]" % bd for bd in bands) + "  all"

# (A) nh 7: mesh or keep
nh = 7
d7 = np.load("/l/ladovj1/night/lead/lead_task/ed_dimer_nh7.npz")
es, om0 = d7["es"], float(d7["om0"])
x = np.abs(es)/om0
X = nrgspectral.curve(es, *exact(nh), b=B)
pk = np.max(np.abs(X))
eps, t = wilson(nh)
st = cluster_shell(model, [1.0, 0.0], TIPS, mu=MU)
st = nrgspectral.StartShell(st.E, st.F, st.ops, st.shift, anti=st.anti,
                            omega=0.5, info=st.info)
print("(A) nh 7, grid of ed_dimer.py, omega_k0 %.4g" % om0)
print(hdr)
for keep in (4000, 2000):
    for bpd in (200, 2000):
        t0 = time.time()
        rr = nrgspectral.spectral_poles(st, eps, np.concatenate([[TD], t]),
                                        keep=keep, T=0.0,
                                        bins_per_decade=bpd)
        row("anchor keep %d, %d bins/decade (%.0f s)"
            % (keep, bpd, time.time() - t0),
            nrgspectral.curve(es, *rr.by_operator[k], b=B), X, x, pk)
c, e0 = head(nh, GROUND[nh])
for bpd in (200, 2000):
    r, info, msgs, dt = run(c, bins_per_decade=bpd)
    row("tail of the Nf 8 head, keep 2000, %d bins" % bpd,
        nrgspectral.curve(es, *r.tail.by_operator[k], b=B), X, x, pk)
    row("joined, same", nrgspectral.curve(es, *r.by_operator[k], b=B), X,
        x, pk)

# (B) the certificates of the heads in their ground sector
print("\n(B) certificates of the heads in their ground sector, default join")
for nh in (5, 6, 7):
    c, e0 = head(nh, GROUND[nh])
    r, info, msgs, dt = run(c)
    print(" nh %d, head Nf %d (%.0f s):" % (nh, GROUND[nh], dt))
    certificates(info, msgs)

# (C) nh 9, the head in Nf 10 at join_factor 0.5 and the default
nh = 9
c, e0 = head(nh, GROUND[nh])
print("\n(C) nh 9, head Nf 10, energy %.10f" % e0)
print(hdr)
for jf in (None, 0.5):
    r, info, msgs, dt = run(c, jf=jf)
    es = ncm._check_grid(c, r.tail)
    x = np.abs(es)/r.omega_k0
    X = nrgspectral.curve(es, *exact(nh), b=B)
    pk = np.max(np.abs(X))
    row("joined, join_factor %s (%.0f s)" % (jf, dt),
        nrgspectral.curve(es, *r.by_operator[k], b=B), X, x, pk)
    certificates(info, msgs)
```

```
(A) nh 7, grid of ed_dimer.py, omega_k0 0.29
   vs exact ground state, units of its peak      [0.125,0.25]  [0.25,0.5]  [0.5,1]  [1,2]  [2,8]  all
   anchor keep 4000, 200 bins/decade (6 s)        0.0060   0.0073   0.0028   0.0024   0.0016   0.0073
   anchor keep 4000, 2000 bins/decade (6 s)       0.0004   0.0006   0.0004   0.0007   0.0009   0.0009
   anchor keep 2000, 200 bins/decade (1 s)        0.0060   0.0074   0.0028   0.0024   0.0020   0.0074
   anchor keep 2000, 2000 bins/decade (1 s)       0.0004   0.0006   0.0006   0.0016   0.0017   0.0017
   tail of the Nf 8 head, keep 2000, 200 bins     0.0060   0.0074   0.0028   0.0071   0.0027   0.0074
   joined, same                                   0.0060   0.0075   0.0033   0.0016   0.0002   0.0075
   tail of the Nf 8 head, keep 2000, 2000 bins    0.0005   0.0006   0.0025   0.0068   0.0026   0.0068
   joined, same                                   0.0005   0.0006   0.0005   0.0002   0.0002   0.0006

(B) certificates of the heads in their ground sector, default join
 nh 5, head Nf 7 (1 s):
   converged False | handover_change 0.7734 | tail_against_task 0.0028 | task_missing 0.0e+00 | TASK krylov converged True, blocks [30, 25]
   warning: head_tail_poles: below omega_k0/2 the tail curve of o0_up changes by 0.773 of the peak between the hand-over at k0=1 and at k0=2 (handover_change, pro
 nh 6, head Nf 8 (4 s):
   converged False | handover_change 0.8278 | tail_against_task 0.0038 | task_missing -1.1e-16 | TASK krylov converged True, blocks [25, 25]
   warning: head_tail_poles: below omega_k0/2 the tail curve of o0_up changes by 0.828 of the peak between the hand-over at k0=1 and at k0=2 (handover_change, pro
 nh 7, head Nf 8 (20 s):
   converged False | handover_change 0.2160 | tail_against_task 0.0028 | task_missing 8.9e-16 | TASK krylov converged True, blocks [35, 35]
   warning: head_tail_poles: below omega_k0/2 the tail curve of o0_up changes by 0.216 of the peak between the hand-over at k0=1 and at k0=2 (handover_change, pro

(C) nh 9, head Nf 10, energy -2.7787043503
   vs exact ground state, units of its peak      [0.125,0.25]  [0.25,0.5]  [0.5,1]  [1,2]  [2,8]  all
   joined, join_factor None (69 s)                0.0068   0.0070   0.0028   0.0012   0.0005   0.0070
   converged True | handover_change 0.0045 | tail_against_task 0.0043 | task_missing -1.7e-15 | TASK krylov converged True, blocks [35, 35]
   joined, join_factor 0.5 (69 s)                 0.0067   0.0071   0.0007   0.0002   0.0000   0.0071
   converged True | handover_change 0.0045 | tail_against_task 0.0069 | task_missing -1.7e-15 | TASK krylov converged True, blocks [35, 35]
   warning: head_tail_poles: join_factor=0.5 hands TASK the energies from 0.5 omega_k0 up, where no certificate compares it with the tail (basis_change reads the 
```

### 6. The check of single-precision products never reaches the result: `converged` stays True and `info` holds no certificate while the check reads 0.011 to 0.014 against its bound of 3e-4

`bug` &middot; severity **LOW** &middot; CONFIRMED, NARROWED &middot; lens `nrg-mps`

**Status**: FIXED in cb4fa940. `_tip_task_run` keeps the worst check of
its two spins as `precision`, `head_tail_poles` returns it per tip
operator as `info["task_precision"]` with its bound in `info["bounds"]`,
and a check above its bound makes `converged` False with a warning, as
every other bound of phase B does. The half head stays out of
`converged`, since its effect is inside `basis_change`.
`nrgmps.head_task_poles` returns the check as `precision`. Pinned by
the test of finding 4, which reads `info["task_precision"]`.

**Where**: `src/dmrgpy/nrgmps.py` (`task_poles_from_inputs` sets
`p["precision"]`), `src/dmrgpy/nrgclustermps.py` (`_tip_task_run` built
its output without it, `_phase_b` never read it).

**Expected**: the check in `info`, counted in `converged`, as the
docstring of `converged` says ("True when every certificate computed is
under its bound").

Repro: the run of finding 4, step 1 (`converged True` while two
warnings say 0.011 and 0.012 against 3e-4); the review searched `info`
for "precision", "far_band" and "single" in all 16 calls and found
nothing. The spin route drops the key too (`v3_small_review.py`,
finding 7, the line of `head_task_poles`).

**Reviewer (CONFIRMED, NARROWED)**: struck, the silence of the half head,
which `_half_task` mutes by design (its single error moved
`basis_change` by 2e-6). No other certificate failed in the run. On
size: the check read 0.011 to 0.014 where the joined curve moved by
8.4e-4 of its peak; these are not the same quantity (the check reads
the curve TASK feeds, in units of its own peak), so the check is not
shown to be off its calibration, and 8.4e-4 is itself above the bound
of 3e-4.

### 7. `finish_task` accepts another `TAIL_TASK_BAND` (tail_against_task 0.2175 against 0.1531) and another `nrgmps.SINGLE_SHARE`

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `nrg-mps`

**Status**: FIXED in cb4fa940. `_FINISH_CONSTANTS` holds `TAIL_TASK_BAND`
and `nrgmps.SINGLE_SHARE`, a dotted name read from its module. No number
moves. Not pinned by a test: the existing test checks that the saved
constants are the list.

**Where**: `src/dmrgpy/nrgclustermps.py` (`_FINISH_CONSTANTS`,
`_finish_constants`).

The finish refuses a pending object whose module constants differ from
its own, so that a first stage and a finish in two checkouts cannot
mix. The list missed the band of `tail_against_task`, added on
2026-12-17, and could not hold the bound of the single check, which
lives in `nrgmps`.

```python
"""(c) of r5_misc.py with a band that moves the number. Three small probes on the dimer head (6 Wilson sites, maxm 40, v3):
(a) padded against unpadded device kernels against NumPy, tip_task_poles
    with no stop at nkry = 8 (before Ritz pairs converge);
(b) nrgmps.task_poles, the TASK of the spin route, reads
    set_task_precision;
(c) finish_task accepts a pending object whose TAIL_TASK_BAND differs from
    the one of the finish."""
import sys, warnings, copy
sys.path.insert(0, "/l/ladovj1/night/hunt/tests")
import numpy as np
from dmrgpy import nrgclustermps as ncm, nrgmps, nrgspectral
from dmrgpy.pyitensor import backend, task
from test_impurity_cluster_nrg import CLUSTERS
from test_nrgclustermps import TD, hcluster, wilson

np.random.seed(0)
eps, t = wilson(6)
fc = ncm.cluster_head_chain(hcluster(CLUSTERS["dimer"]), [1.0, 0.0], TD,
                            eps, t, mu=0.3, itensor_version=3, maxm=40,
                            nsweeps=10)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    c, e0 = ncm.sector_state(fc, 8)
inp = ncm._head_task_inputs(c, [0])
print("bonds of the state:", [a.shape[2] for a in inp["Ms"]][:-1])
print("padded to:", [task._bucket(a.shape[2]) for a in inp["Ms"]][:-1])

# (c)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    pending = ncm.head_tail_poles(c, 1, {"o0": 0}, keep=None, Lambda=2.0,
                                  info=True, check_basis=False, task="defer")
    r1, i1 = ncm.finish_task(pending)
    saved = ncm.TAIL_TASK_BAND
    ncm.TAIL_TASK_BAND = (0.5, 0.6)
    try:
        r2, i2 = ncm.finish_task(pending)
        refused = False
    except ValueError as err:
        refused = str(err)
    finally:
        ncm.TAIL_TASK_BAND = saved
print("(c) TAIL_TASK_BAND in _FINISH_CONSTANTS:",
      "TAIL_TASK_BAND" in ncm._FINISH_CONSTANTS,
      "| SINGLE_SHARE in it:", "SINGLE_SHARE" in ncm._FINISH_CONSTANTS)
print("(c) finish with another TAIL_TASK_BAND refused:", refused)
if not refused:
    print("(c) tail_against_task of the first stage's band %.4f, of the "
          "finish's band %.4f" % (i1["tail_against_task"]["max"],
                                  i2["tail_against_task"]["max"]))
```

```
bonds of the state: [4, 16, 40, 39, 40, 16, 4]
padded to: [4, 16, 48, 48, 48, 16, 4]
(c) TAIL_TASK_BAND in _FINISH_CONSTANTS: False | SINGLE_SHARE in it: False
(c) finish with another TAIL_TASK_BAND refused: False
(c) tail_against_task of the first stage's band 0.2175, of the finish's band 0.1531
```

**Reviewer (CONFIRMED)**: it matters only for two checkouts, and the
band feeds a number with no bound; `kondo.md` says the pending object
carries the constants the finish reads, and the finish reads both. The
review script, which also holds the refusal of the hunter's fix of
finding 4 and the drop of finding 6 on the spin route:

```python
"""Review of F4 and F5 (lens nrg-mps), and one more case of the hunter's
fix of F1. The dimer head of the tests, 6 Wilson sites, maxm 40, v3.
(F4) finish_task with another TAIL_TASK_BAND or nrgmps.SINGLE_SHARE than
     the first stage: refused or not, and what changes.
(F5) nrgmps.task_poles and nrgmps.head_tail_poles (the spin route) under
     set_task_precision("single") on JAX: does the run take single, does
     the check run, with which scale.
(F1b) the hunter's fix (backend and precision in _tip_task_key), stage 1
     on NumPy and the finish on JAX, both in double."""
import sys, warnings, copy
sys.path.insert(0, "/l/ladovj1/night/hunt/tests")
import numpy as np
from dmrgpy import nrgclustermps as ncm, nrgmps, nrgspectral
from dmrgpy.pyitensor import backend
from test_impurity_cluster_nrg import CLUSTERS
from test_nrgclustermps import TD, hcluster, wilson

np.random.seed(0)
eps, t = wilson(6)
fc = ncm.cluster_head_chain(hcluster(CLUSTERS["dimer"]), [1.0, 0.0], TD,
                            eps, t, mu=0.3, itensor_version=3, maxm=40,
                            nsweeps=10)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    c, e0 = ncm.sector_state(fc, 8)

# (F4)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    pending = ncm.head_tail_poles(c, 1, {"o0": 0}, keep=None, Lambda=2.0,
                                  info=True, check_basis=False, task="defer")
    r1, i1 = ncm.finish_task(pending)
print("(F4) _FINISH_CONSTANTS:", ncm._FINISH_CONSTANTS)
for name, mod, val in (("TAIL_TASK_BAND", ncm, (0.5, 0.6)),
                       ("SINGLE_SHARE", nrgmps, 1e-6)):
    saved = getattr(mod, name)
    setattr(mod, name, val)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r2, i2 = ncm.finish_task(pending)
        refused = False
    except ValueError as err:
        refused = str(err)[:120]
    finally:
        setattr(mod, name, saved)
    print("(F4) finish with %s = %r refused: %s" % (name, val, refused))
    if not refused:
        print("     tail_against_task %.4f -> %.4f, converged %s -> %s, "
              "curves equal to the bit: %s"
              % (i1["tail_against_task"]["max"], i2["tail_against_task"]["max"],
                 i1["converged"], i2["converged"],
                 np.array_equal(r1.by_operator["o0_up"][1],
                                r2.by_operator["o0_up"][1])))

# (F5)
seen = []
real_check = nrgmps._single_precision_check

def spy(Hq, ends, p, scale):
    out = real_check(Hq, ends, p, scale)
    seen.append((type(scale).__name__, out["error"], out["bound"]))
    return out

nrgmps._single_precision_check = spy
s = c.orbital_pos[0]
for label, f in (("nrgmps.task_poles", lambda: nrgmps.task_poles(
                     c, [c.Cdagup[s]], nkry=10)),
                 ("nrgmps.head_task_poles(tol=TASK_TOL)",
                  lambda: nrgmps.head_task_poles(c, nkry=20,
                                                 tol=ncm.TASK_TOL,
                                                 w_join=0.2, window=2.0)),
                 ("nrgmps._task_certificate (head_task_poles with tol)",
                  lambda: nrgmps._task_certificate(
                      nrgmps.task_inputs(c, [c.Cdagup[s]]),
                      ncm._wilson_hmax(c), 20, ncm.TASK_TOL, 0.2, 2.0,
                      "fade", 0.0)[0])):
    seen.clear()
    backend.set_backend("jax")
    backend.set_task_precision("single")
    try:
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            try:
                p = f()
                err = None
            except Exception as e:
                p, err = {}, "%s: %s" % (type(e).__name__, str(e)[:150])
    finally:
        backend.set_backend("numpy")
        backend.set_task_precision("double")
    print("(F5) %s under single on JAX: error %s, precision key %s, checks "
          "(scale type, error, bound) %s"
          % (label, err, p.get("precision", {}).get("precision"), seen))
nrgmps._single_precision_check = real_check

# (F1b)
real_key = ncm._tip_task_key
ncm._tip_task_key = lambda *a: real_key(*a) + (backend.backend_name(),
                                                backend.task_precision())
try:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        pending = ncm.head_tail_poles(c, 1, {"o0": 0}, keep=None, Lambda=2.0,
                                      info=True, check_basis=False,
                                      task="defer")
        backend.set_backend("jax")
        try:
            ncm.finish_task(pending)
            print("(F1b) stage 1 NumPy double, finish JAX double: accepted")
        except ValueError as err:
            print("(F1b) stage 1 NumPy double, finish JAX double: refused, %s"
                  % str(err)[:90])
finally:
    backend.set_backend("numpy")
    ncm._tip_task_key = real_key
```

```
(F4) _FINISH_CONSTANTS: ('TASK_RESIDUAL', 'TASK_POLE_SHARE', 'TASK_GRID_REACH', 'TASK_EVERY', 'E0_TOL', 'CHECK_B', 'CHECK_POINTS', 'CHECK_LOW', 'BASIS_CHANGE_TOL', 'HANDOVER_CHANGE_TOL', 'ECUT_NEXT_MIN', 'TAIL_WEIGHT_TOL', 'TASK_MISSING_TOL')
(F4) finish with TAIL_TASK_BAND = (0.5, 0.6) refused: False
     tail_against_task 0.2175 -> 0.1531, converged False -> False, curves equal to the bit: True
(F4) finish with SINGLE_SHARE = 1e-06 refused: False
     tail_against_task 0.2175 -> 0.2175, converged False -> False, curves equal to the bit: True
(F5) nrgmps.task_poles under single on JAX: error None, precision key single, checks (scale type, error, bound) [('NoneType', 3.748359060606402e-07, 0.00030000000000000003)]
(F5) nrgmps.head_task_poles(tol=TASK_TOL) under single on JAX: error None, precision key None, checks (scale type, error, bound) [('_TaskStop', 6.844595244880205e-07, 0.00030000000000000003)]
(F5) nrgmps._task_certificate (head_task_poles with tol) under single on JAX: error None, precision key single, checks (scale type, error, bound) [('_TaskStop', 9.604440644754884e-07, 0.00030000000000000003)]
(F1b) stage 1 NumPy double, finish JAX double: refused, finish_task: the TASK inputs of orbital 0 were saved for (0, 90, 0.003, 0.2899593674599529
```

### 8. `set_task_precision` also reaches `nrgmps.task_poles` and the TASK of the spin route, while the rule file says no other TASK route reads it

`docs` &middot; severity **LOW** &middot; CONFIRMED, NARROWED &middot; lens `nrg-mps`

**Status**: FIXED in cb4fa940. `.claude/rules/pyitensor.md` and the
docstring of `set_task_precision` name every route through
`task_poles_from_inputs`. No number moves.

**Where**: `src/dmrgpy/nrgmps.py` (`task_poles`, `head_task_poles`),
`src/dmrgpy/pyitensor/backend.py` (`set_task_precision`).

Each of those routes runs the check (the lines of finding 7's review:
3.7e-7, 6.8e-7 and 9.6e-7 against 3e-4), so no number is wrong; the
statement was. The hunter's probe, part (b):

```python
"""Three small probes on the dimer head (6 Wilson sites, maxm 40, v3):
(a) padded against unpadded device kernels against NumPy, tip_task_poles
    with no stop at nkry = 8 (before Ritz pairs converge);
(b) nrgmps.task_poles, the TASK of the spin route, reads
    set_task_precision;
(c) finish_task accepts a pending object whose TAIL_TASK_BAND differs from
    the one of the finish."""
import sys, warnings, copy
sys.path.insert(0, "/l/ladovj1/night/hunt/tests")
import numpy as np
from dmrgpy import nrgclustermps as ncm, nrgmps, nrgspectral
from dmrgpy.pyitensor import backend, task
from test_impurity_cluster_nrg import CLUSTERS
from test_nrgclustermps import TD, hcluster, wilson

np.random.seed(0)
eps, t = wilson(6)
fc = ncm.cluster_head_chain(hcluster(CLUSTERS["dimer"]), [1.0, 0.0], TD,
                            eps, t, mu=0.3, itensor_version=3, maxm=40,
                            nsweeps=10)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    c, e0 = ncm.sector_state(fc, 8)
inp = ncm._head_task_inputs(c, [0])
print("bonds of the state:", [a.shape[2] for a in inp["Ms"]][:-1])
print("padded to:", [task._bucket(a.shape[2]) for a in inp["Ms"]][:-1])

# (a)
def run(label, name, step):
    backend.set_backend(name)
    task.KERNEL_BOND_STEP = step
    try:
        p = ncm._tip_task_run(inp, 0, nkry=8, tol=None)
    finally:
        backend.set_backend("numpy")
        task.KERNEL_BOND_STEP = 16
    return p

pn = run("numpy", "numpy", 16)
pp = run("jax padded", "jax", 16)
pu = run("jax unpadded", "jax", 0)
es = np.concatenate([-np.logspace(-3, 0, 200)[::-1], np.logspace(-3, 0, 200)])
An = nrgspectral.curve(es, pn["omega"], pn["weight"], b=0.5)
for label, p in (("jax padded", pp), ("jax unpadded", pu)):
    A = nrgspectral.curve(es, p["omega"], p["weight"], b=0.5)
    print("(a) %-13s against NumPy: max|d omega| = %.2e, max|d weight| = "
          "%.2e, curve %.2e of the peak, e0 %.2e"
          % (label, np.max(np.abs(np.sort(p["omega"]) - np.sort(pn["omega"]))),
             np.max(np.abs(np.sort(p["weight"]) - np.sort(pn["weight"]))),
             np.max(np.abs(A - An))/np.max(np.abs(An)), abs(p["e0"] - pn["e0"])))

# (b)
s = c.orbital_pos[0]
backend.set_backend("jax")
backend.set_task_precision("single")
try:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        p = nrgmps.task_poles(c, [c.Cdagup[s]], nkry=10)
finally:
    backend.set_backend("numpy")
    backend.set_task_precision("double")
print("(b) nrgmps.task_poles under set_task_precision('single') on JAX: "
      "precision key", p.get("precision"))

# (c)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    pending = ncm.head_tail_poles(c, 1, {"o0": 0}, keep=None, Lambda=2.0,
                                  info=True, check_basis=False, task="defer")
    r1, i1 = ncm.finish_task(pending)
    saved = ncm.TAIL_TASK_BAND
    ncm.TAIL_TASK_BAND = (0.25, 1.0)
    try:
        r2, i2 = ncm.finish_task(pending)
        refused = False
    except ValueError as err:
        refused = str(err)
    finally:
        ncm.TAIL_TASK_BAND = saved
print("(c) TAIL_TASK_BAND in _FINISH_CONSTANTS:",
      "TAIL_TASK_BAND" in ncm._FINISH_CONSTANTS,
      "| SINGLE_SHARE in it:", "SINGLE_SHARE" in ncm._FINISH_CONSTANTS)
print("(c) finish with another TAIL_TASK_BAND refused:", refused)
if not refused:
    print("(c) tail_against_task of the first stage's band %.4f, of the "
          "finish's band %.4f" % (i1["tail_against_task"]["max"],
                                  i2["tail_against_task"]["max"]))
```

```
bonds of the state: [4, 16, 40, 39, 40, 16, 4]
padded to: [4, 16, 48, 48, 48, 16, 4]
(a) jax padded    against NumPy: max|d omega| = 2.89e-14, max|d weight| = 1.44e-15, curve 2.21e-14 of the peak, e0 0.00e+00
(a) jax unpadded  against NumPy: max|d omega| = 3.82e-14, max|d weight| = 1.96e-15, curve 3.28e-14 of the peak, e0 4.44e-16
(b) nrgmps.task_poles under set_task_precision('single') on JAX: precision key {'precision': 'single', 'far_band': 1.2673816564571483e-08, 'resolution': 0.033811639599225424, 'error': 3.748359060606402e-07, 'bound': 0.00030000000000000003}
(c) TAIL_TASK_BAND in _FINISH_CONSTANTS: False | SINGLE_SHARE in it: False
(c) finish with another TAIL_TASK_BAND refused: False
(c) tail_against_task of the first stage's band 0.2175, of the finish's band 0.2175
```

### 9. `handover_change` reads the tail below omega_k0/2 whatever `join_factor`, and its warning names w_join/2

`docs` &middot; severity **LOW** &middot; CONFIRMED, NARROWED &middot; lens `nrg-mps`

**Status**: FIXED in part in cb4fa940: the warning names the band it reads,
omega_k0/2. `join_factor` above 1 is still accepted: on the 7-site head
with the tail at keep 2000, f = 2 and 4 were 0.0031 and 0.0023 off the
exact route, below the default join (the hunter's `r10`, on the head
forced into Nf = nh + 2 of finding 5, where a larger join gives the
wrong state's TASK less share). No number moves.

**Where**: `src/dmrgpy/nrgclustermps.py` (`_phase_b`, the band
|w| < 0.5 min(omega_k0, omega_k0') and the warning).

```python
"""Lead 3: handover_change reads the tail below half of omega_k0 whatever
join_factor, while join_factor moves the energies where the tail is used.
join_factor accepts any finite value > 0, so 2 and 4 are taken.

Head: the dimer on nh Wilson sites (mu = 0.3, Nf = nh + 2), v3, NumPy.
Reference: the same route on the same Wilson chain at a larger maxm, default
join (w_join = omega_k0)."""
import sys, warnings
sys.path.insert(0, "/l/ladovj1/night/hunt/tests")
import numpy as np
from dmrgpy import nrgclustermps as ncm, nrgmps, nrgspectral
from test_impurity_cluster_nrg import CLUSTERS
from test_nrgclustermps import TD, hcluster, wilson

NH, MAXM, MREF, K0 = (int(x) for x in sys.argv[1:5])
TIPS = {"o0": 0}
KW = dict(keep=300, Lambda=2.0)
eps, t = wilson(NH)

def head(maxm):
    np.random.seed(0)
    fc = ncm.cluster_head_chain(hcluster(CLUSTERS["dimer"]), [1.0, 0.0], TD,
                                eps, t, mu=0.3, itensor_version=3, maxm=maxm,
                                nsweeps=10)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return ncm.sector_state(fc, NH + 2)[0]

c = head(MAXM)
cref = c if MREF == MAXM else head(MREF)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    rref, iref = ncm.head_tail_poles(cref, K0, TIPS, info=True, **KW)
print("reference maxm %d: converged %s, basis_change %.3g, handover_change "
      "%.3g" % (MREF, iref["converged"], iref["basis_change"]["max"],
                iref["handover_change"]["max"]))
k = "o0_up"
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    t0 = ncm.tail_poles(c, K0, TIPS, keep=300)
    t1 = ncm.tail_poles(c, K0 + 1, TIPS, keep=300)
om0 = t0.omega_k0
for jf in (None, 0.5, 2.0, 4.0, 8.0):
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        r, info = ncm.head_tail_poles(c, K0, TIPS, info=True, join_factor=jf,
                                      **KW)
    es = ncm._check_grid(c, r.tail)
    A = nrgspectral.curve(es, *r.by_operator[k], b=ncm.CHECK_B)
    Aref = nrgspectral.curve(es, *rref.by_operator[k], b=ncm.CHECK_B)
    peak = np.max(np.abs(A))
    dev = np.max(np.abs(A - Aref))/np.max(np.abs(Aref))
    # the measure of handover_change (tail alone, k0 against k0 + 1, in
    # units of the peak of the joined curve), over three bands of |w|
    T0 = nrgspectral.curve(es, *t0.by_operator[k], b=ncm.CHECK_B)
    T1 = nrgspectral.curve(es, *t1.by_operator[k], b=ncm.CHECK_B)
    d = np.abs(T0 - T1)/peak
    wj = r.w_join
    bands = {"|w|<omega_k0/2 (read)": np.abs(es) < 0.5*min(om0, t1.omega_k0),
             "|w|<w_join/2 (warning text)": np.abs(es) < 0.5*wj,
             "|w|<w_join/window (tail share 1)": np.abs(es) < wj/r.window,
             "|w|<w_join*window (tail share >0)": np.abs(es) < wj*r.window}
    msg = [str(w.message)[:60] for w in wl
           if str(w.message).startswith("head_tail_poles")]
    print("join_factor %-4s w_join/omega_k0 %.3g: handover_change %.4f, "
          "basis_change %.4f, tail_against_task %s, converged %s, "
          "curve against the reference %.4f"
          % (jf, wj/om0, info["handover_change"]["max"],
             info["basis_change"]["max"],
             None if info["tail_against_task"] is None else
             "%.4f" % info["tail_against_task"]["max"], info["converged"],
             dev))
    for name, sel in bands.items():
        print("     tail k0 against k0+1 over %-36s %.4f"
              % (name, float(np.max(d[sel])) if np.any(sel) else 0.0))
    for m in msg:
        print("     warning:", m)
```

```
reference maxm 256: converged True, basis_change 0.00123, handover_change 0.0089
join_factor None w_join/omega_k0 1: handover_change 0.0159, basis_change 0.0139, tail_against_task 0.2542, converged True, curve against the reference 0.0010
     tail k0 against k0+1 over |w|<omega_k0/2 (read)                0.0159
     tail k0 against k0+1 over |w|<w_join/2 (warning text)          0.0159
     tail k0 against k0+1 over |w|<w_join/window (tail share 1)     0.0159
     tail k0 against k0+1 over |w|<w_join*window (tail share >0)    0.0788
join_factor 0.5  w_join/omega_k0 0.5: handover_change 0.0186, basis_change 0.0162, tail_against_task 0.6651, converged True, curve against the reference 0.1446
     tail k0 against k0+1 over |w|<omega_k0/2 (read)                0.0186
     tail k0 against k0+1 over |w|<w_join/2 (warning text)          0.0186
     tail k0 against k0+1 over |w|<w_join/window (tail share 1)     0.0186
     tail k0 against k0+1 over |w|<w_join*window (tail share >0)    0.0406
join_factor 2.0  w_join/omega_k0 2: handover_change 0.0159, basis_change 0.0517, tail_against_task 0.0859, converged False, curve against the reference 0.0712
     tail k0 against k0+1 over |w|<omega_k0/2 (read)                0.0159
     tail k0 against k0+1 over |w|<w_join/2 (warning text)          0.0348
     tail k0 against k0+1 over |w|<w_join/window (tail share 1)     0.0348
     tail k0 against k0+1 over |w|<w_join*window (tail share >0)    0.0790
     warning: head_tail_poles: the curve of o0_up changes by 0.0517 of its
join_factor 4.0  w_join/omega_k0 4: handover_change 0.0159, basis_change 0.0553, tail_against_task 0.0246, converged False, curve against the reference 0.0707
     tail k0 against k0+1 over |w|<omega_k0/2 (read)                0.0159
     tail k0 against k0+1 over |w|<w_join/2 (warning text)          0.0790
     tail k0 against k0+1 over |w|<w_join/window (tail share 1)     0.0790
     tail k0 against k0+1 over |w|<w_join*window (tail share >0)    0.0790
     warning: head_tail_poles: the curve of o0_up changes by 0.0553 of its
join_factor 8.0  w_join/omega_k0 8: handover_change 0.0159, basis_change 0.0549, tail_against_task None, converged False, curve against the reference 0.0707
     tail k0 against k0+1 over |w|<omega_k0/2 (read)                0.0159
     tail k0 against k0+1 over |w|<w_join/2 (warning text)          0.0790
     tail k0 against k0+1 over |w|<w_join/window (tail share 1)     0.0790
     tail k0 against k0+1 over |w|<w_join*window (tail share >0)    0.0790
     warning: head_tail_poles: the curve of o0_up changes by 0.0549 of its
```

**Reviewer (CONFIRMED, NARROWED)**: struck, any wrong verdict: where
the band of the warning text reads above 0.05 (f = 4 and 8 at maxm 96),
`converged` was already False through `basis_change`.

### 10. A head of `sector_state` in a charge that is not the lowest goes through `head_tail_poles` silently with `converged` True, while TASK reads a state 1.16e-3 below it and nothing looks

`bug` &middot; severity **LOW** &middot; CONFIRMED, NARROWED &middot; lens `nrg-mps`, found by the diagnosis of finding 5

**Status**: FIXED in 306da13f. `_tip_task_run`, which the inline route,
the deferred route and `finish_task` share, keeps the lowest Ritz
energy of P(H - E0)P over both spins as `lowest_ritz` and warns when it
is below -E0_TOL of the head energy, for a head with no record of
`charge_scan` (`scanned`, saved with the TASK inputs, so the deferred
route reads it too); a head of the scan is judged by the scan's own
warning, as the reviewer advised. The text names both causes, the
sector and a truncation error above the gap, and `converged` is left as
it is. `tests/test_nrgclustermps_sector.py::test_task_finds_a_lower_charge_below_a_head_chosen_by_hand`
(trimer on 6 Wilson sites at maxm 24, "python" and v3). No number moves.

**Where**: `src/dmrgpy/nrgclustermps.py` (`head_tail_poles`,
`tip_task_poles`, `finish_task`, all through `_tip_task_run`, which
read the head as given).

The docstring of `head_tail_poles` says that TASK is a T = 0 method on
the lowest sector, and nothing checks it. On the dimer of the tests on
7 Wilson sites (v3, maxm 256) the head of `sector_state(fc, 9)` lies
1.16e-3 above that of Nf = 8. Through `head_tail_poles` it gives no
warning and `converged` True. TASK sees the lower charge itself: the
lowest Ritz energy of the a^dag_up run is -1.1607e-3, E(8) - E(9), at
the Krylov stop of the route and at 90 blocks, a Rayleigh quotient of a
state of charge Nf - 1, so it proves a state below the head. With the
tail on the head's own chain the joined curve of the wrong head is
0.0077, 0.0065 and 0.0058 of the peak off the exact-shell route in
[1/2, 1], [1, 2] and [2, 8] omega_k0, against 0.0037, 0.0018 and 0.0024
for the head in Nf = 8; at `join_factor` 0.5, 0.138 against 0.007.

**Expected**: a warning when TASK finds a state below the head.

The public route, `cluster_poles(sector=(9, 1))`, and the direct route,
`sector_state(fc, 9)` with `head_tail_poles`, with the Ritz energies of
both TASK runs:

```python
"""Review of the sector candidate (hole hunt 2026-12-18, lead of finding 5).
The public route cluster_poles on the dimer of the tests (the chain of
wilson(n) and TD = 0.17: D 0.5, z 0.3, Lambda 2, mesh zp, Gamma = pi TD^2/
(2D)), nh 7, k0 1, n 12, mu 0.3, v3, maxm 256, keep 2000, T = 0, with
sector=None (free charge scan) and sector=(9, 1), the sector that is not the
lowest on 7 Wilson sites. Then the same wrong head through sector_state and
head_tail_poles directly. Prints every warning that is not Experimental,
converged, tail_against_task, the scan record, the lowest Ritz energy of the
TASK runs (both spins, nkry 90, no stop), and the joined curve against the
exact-shell route on the 12-site chain at keep 4000, per band of
|w|/omega_k0, in units of the peak of the exact route."""
import sys, time, warnings
sys.path.insert(0, "/l/ladovj1/night/lead/tests")
import numpy as np
from dmrgpy import nrgclustermps as ncm, nrgspectral, nrgmps
from test_impurity_cluster_nrg import CLUSTERS, cluster_shell
from test_nrgclustermps import TD, hcluster, wilson

NH, N, K0, MU, MAXM, KEEP = 7, 12, 1, 0.3, 256, 2000
D = 0.5
GAMMA = np.pi*TD**2/(2.0*D)
TIPS, k = {"o0": 0}, "o0_up"
model = CLUSTERS["dimer"]
eps, t = wilson(N)
e7, t7 = wilson(NH)
print("Gamma %.12f -> tD %.12f; eps[:7] - wilson(7) %.1e, t[:6] - wilson(7) "
      "%.1e" % (GAMMA, nrgspectral.bath_hopping(GAMMA, D=D, Lambda=2.0,
                                                mesh="zp"),
                np.max(np.abs(eps[:NH] - e7)), np.max(np.abs(t[:NH - 1] - t7))))

def show(msgs):
    for m in msgs:
        print("   warning [%s]: %s" % (m[0], m[1]))

def record(f):
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        out = f()
    msgs = [(type(w.message).__name__, str(w.message)) for w in wl
            if "Experimental" not in type(w.message).__name__]
    return out, msgs

def ritz(c):
    """The lowest Ritz energy of P(H-E0)P of each spin run of TASK on the
    head c, as _tip_task_run would read it (the inputs of
    _head_task_inputs, nkry 90, no stop): (value, residual, electron
    weight, hole weight)."""
    inp = ncm._head_task_inputs(c, [0])
    out = []
    for spin in inp["spins"][0]:
        x = dict(spin, Ms=inp["Ms"], Ws=inp["Ws"])
        p = nrgmps.task_poles_from_inputs(x, nkry=90)
        n = p["dimension"]
        ws = p["omega"][:n]
        j = int(np.argmin(ws))
        out.append((float(ws[j]), float(p["residual"][j]),
                    float(p["weight"][j]), float(p["weight"][n + j]),
                    int(np.sum(ws < 0.0))))
    return out

# the exact-shell route on the 12-site chain
st = cluster_shell(model, [1.0, 0.0], TIPS, mu=MU)
st = nrgspectral.StartShell(st.E, st.F, st.ops, st.shift, anti=st.anti,
                            omega=0.5, info=st.info)
t0 = time.time()
rr = nrgspectral.spectral_poles(st, eps, np.concatenate([[TD], t]),
                                keep=4000, T=0.0, bins_per_decade=2000)
o = np.argsort(rr.spectrum)
print("anchor keep 4000, 2000 bins/decade (%.0f s), sum rule %.6f; lowest "
      "levels of its last shell: %s" % (
          time.time() - t0, rr.sum_rule,
          ", ".join("%.3e %s" % (rr.spectrum[i], rr.labels[i])
                    for i in o[:4])))
bands = ((0.125, 0.25), (0.25, 0.5), (0.5, 1.0), (1.0, 2.0), (2.0, 8.0))

def errors(r):
    om0 = r.omega_k0
    x = np.logspace(np.log10(0.125), np.log10(8.0), 300)*om0
    es = np.concatenate([-x[::-1], x])
    X = nrgspectral.curve(es, *rr.by_operator[k], b=ncm.CHECK_B)
    A = nrgspectral.curve(es, *r.by_operator[k], b=ncm.CHECK_B)
    pk = np.max(np.abs(X))
    xa = np.abs(es)/om0
    d = np.abs(A - X)/pk
    return " ".join("%.4f" % np.max(d[(xa >= lo) & (xa <= hi)])
                    for lo, hi in bands)

print("\njoined curve against the exact-shell route, bands of |w|/omega_k0 "
      "%s" % (bands,))
for sector in (None, (9, 1)):
    np.random.seed(0)
    t0 = time.time()
    (r, info), msgs = record(lambda: ncm.cluster_poles(
        hcluster(model), [1.0, 0.0], GAMMA, TIPS, nh=NH, k0=K0, n=N,
        Lambda=2.0, D=D, z=0.3, mesh="zp", mu=MU, maxm=MAXM, keep=KEEP,
        T=0.0, itensor_version=3, info=True, sector=sector))
    tat = info["tail_against_task"]
    print("\ncluster_poles sector=%s (%.0f s): head sector %s, head energy "
          "%.10f" % (sector, time.time() - t0, r.sector, r.head_energy))
    print("   head_scan fixed %s, lowest %s" % (
        r.head_scan["fixed"], {kk: round(v, 10) for kk, v in
                               sorted(r.head_scan["lowest"].items())}))
    print("   converged %s | basis_change %s | handover_change %s | "
          "tail_against_task %s | TASK krylov converged %s"
          % (info["converged"],
             None if info["basis_change"] is None else
             "%.4f" % info["basis_change"]["max"],
             None if info["handover_change"] is None else
             "%.4f" % info["handover_change"]["max"],
             None if tat is None else "%.4f" % tat["max"],
             info["task_krylov"][k]["converged"]))
    print("   joined vs exact: %s" % errors(r))
    show(msgs)

# the same wrong head through sector_state and head_tail_poles
fc = ncm.cluster_head_chain(hcluster(model), [1.0, 0.0], TD, eps[:NH],
                            t[:NH - 1], mu=MU, itensor_version=3, maxm=MAXM,
                            nsweeps=20)
for nf in (9, 8):
    np.random.seed(0)
    (c, e0), msgs0 = record(lambda: ncm.sector_state(fc, nf))
    t0 = time.time()
    (r, info), msgs = record(lambda: ncm.head_tail_poles(
        c, K0, TIPS, wilson=(eps, t), keep=KEEP, Lambda=2.0, info=True))
    tat = info["tail_against_task"]
    print("\nsector_state(fc, %d) + head_tail_poles (%.0f s): head energy "
          "%.10f" % (nf, time.time() - t0, e0))
    print("   converged %s | basis_change %.4f | handover_change %.4f | "
          "tail_against_task %s" % (info["converged"],
                                    info["basis_change"]["max"],
                                    info["handover_change"]["max"],
                                    None if tat is None else
                                    "%.4f" % tat["max"]))
    print("   joined vs exact: %s" % errors(r))
    print("   warnings of sector_state: %d, of head_tail_poles: %d"
          % (len(msgs0), len(msgs)))
    show(msgs0 + msgs)
    for s, (w, res, we, wh, nneg) in zip(("up", "dn"), ritz(c)):
        print("   TASK run a^dag_0%s: lowest Ritz energy %.6e (residual "
              "%.1e, electron weight %.2e, hole weight %.2e), %d below 0"
              % (s, w, res, we, wh, nneg))
```

```
Gamma 0.090792027689 -> tD 0.170000000000; eps[:7] - wilson(7) 8.0e-17, t[:6] - wilson(7) 8.3e-17
anchor keep 4000, 2000 bins/decade (15 s), sum rule 1.000000; lowest levels of its last shell: 0.000e+00 (14, 0), 1.086e-02 (13, -1), 1.086e-02 (13, 1), 1.261e-02 (15, -1)

joined curve against the exact-shell route, bands of |w|/omega_k0 ((0.125, 0.25), (0.25, 0.5), (0.5, 1.0), (1.0, 2.0), (2.0, 8.0))

cluster_poles sector=None (92 s): head sector {'Nf': 8, 'Sz': 0}, head energy -2.6219892521
   head_scan fixed None, lowest {(7, 1): -2.5176275404, (8, 0): -2.6219892521, (9, 1): -2.6208285831, (10, 0): -2.613152252}
   converged False | basis_change 0.0040 | handover_change 0.1631 | tail_against_task 0.1373 | TASK krylov converged True
   joined vs exact: 0.0034 0.0048 0.0229 0.0302 0.0192
   warning [RuntimeWarning]: charge_scan: the state of the lowest sector Nf = 8 rests on a single solve at maxm = 256, so its spread over random starts is unknown (None in head_scan['spread']), and on a head of 34 sites at maxm 128 one start in four found the lowest state of a sector, the others up to 1e-2 above it; raise starts (starts=2; starts counts the scan solve at maxm = 32, so starts=3 gives two solves at maxm = 256)
   warning [RuntimeWarning]: head_tail_poles: below omega_k0/2 the tail curve of o0_up changes by 0.163 of the peak between the hand-over at k0=1 and at k0=2 (handover_change, provisional bound 0.05); raise maxm (maxm=256), since a later hand-over needs a larger basis

cluster_poles sector=(9, 1) (79 s): head sector {'Nf': 9, 'Sz': 1}, head energy -2.6208285831
   head_scan fixed (9, 1), lowest {(8, 0): -2.6219892521, (9, 1): -2.6208285831, (10, 0): -2.613152252}
   converged True | basis_change 0.0000 | handover_change 0.0011 | tail_against_task 0.1276 | TASK krylov converged True
   joined vs exact: 0.0034 0.0077 0.0177 0.0245 0.0163
   warning [RuntimeWarning]: charge_scan: the state of the sector (Nf, 2Sz) = (9, 1) of sector= rests on a single solve at maxm = 256, so its spread over random starts is unknown (None in head_scan['spread']), and on a head of 34 sites at maxm 128 one start in four found the lowest state of a sector, the others up to 1e-2 above it; raise starts (starts=2; starts counts the scan solve at maxm = 32, so starts=3 gives two solves at maxm = 256)
   warning [RuntimeWarning]: charge_scan: the sector (Nf, 2Sz) = (9, 1) of sector= is not the lowest of the sectors scanned: (8, 0) is 0.00116 below it, more than twice START_TOL (2.62e-07); the spread of the solves of one sector over their random starts was not measured, since no sector has two solves at one bond dimension, so the head solve may also have stopped high (raise starts); the head is solved in (9, 1), as asked

sector_state(fc, 9) + head_tail_poles (36 s): head energy -2.6208285831
   converged True | basis_change 0.0000 | handover_change 0.0011 | tail_against_task 0.1276
   joined vs exact: 0.0034 0.0077 0.0177 0.0245 0.0163
   warnings of sector_state: 0, of head_tail_poles: 0
   TASK run a^dag_0up: lowest Ritz energy -1.160669e-03 (residual 1.1e-15, electron weight 3.55e-33, hole weight 3.03e-04), 1 below 0
   TASK run a^dag_0dn: lowest Ritz energy -7.923764e-04 (residual 1.6e-03, electron weight 1.01e-32, hole weight 5.55e-32), 1 below 0

sector_state(fc, 8) + head_tail_poles (36 s): head energy -2.6219892521
   converged False | basis_change 0.0040 | handover_change 0.1631 | tail_against_task 0.1373
   joined vs exact: 0.0034 0.0048 0.0229 0.0302 0.0192
   warnings of sector_state: 0, of head_tail_poles: 1
   warning [RuntimeWarning]: head_tail_poles: below omega_k0/2 the tail curve of o0_up changes by 0.163 of the peak between the hand-over at k0=1 and at k0=2 (handover_change, provisional bound 0.05); raise maxm (maxm=256), since a later hand-over needs a larger basis
   TASK run a^dag_0up: lowest Ritz energy 1.160669e-03 (residual 1.3e-16, electron weight 3.03e-04, hole weight 6.77e-32), 0 below 0
   TASK run a^dag_0dn: lowest Ritz energy 1.160669e-03 (residual 1.8e-16, electron weight 3.03e-04, hole weight 2.47e-32), 0 below 0
```

**Reviewer (CONFIRMED, NARROWED, LOW)**: struck, that `cluster_poles`
and `cluster_didv` with `sector=` are not protected: `charge_scan`
solves both charge neighbours and warns that (8, 0) is 0.00116 below
the fixed sector, as its docstring and the rule file state, with
`head_scan["lowest"]` as the evidence. What is left is the low-level
route, a head of `sector_state` with a charge picked by hand. At the
default join the extra error is 0.004 to 0.006 of the peak, inside
every bound the route states; the 0.14 needs `join_factor` 0.5, whose
warning 09cbb292 removed. Not shown, and recorded as such: which head
is better once the tail is longer than the head (on n = 12 both heads
are about 0.02 off, from another cause, and the lowest head is itself
uncertified, `handover_change` 0.163). On the same run
`tail_against_task` reads 0.137 for the lowest head and 0.128 for the
other, so a bound on it is no sector check.

The size on the probe of finding 5, and a right head of 11 sites whose
truncation error is far above its gap:

```python
"""Review of the sector candidate, the size on the probe of finding 5: the
dimer of the tests on 7 Wilson sites, the tail on the head's own chain
(wilson=None), v3, maxm 256, k0 1, keep 2000, head in Nf 9 (not the lowest)
and in Nf 8 (the lowest), default join and join_factor 0.5, against the
exact-shell route at keep 4000 with 2000 bins per decade (0.0004 to 0.0009
of the peak off ED in the diagnosis). Bands of |w|/omega_k0, units of the
peak of the exact-shell route."""
import sys, time, warnings
sys.path.insert(0, "/l/ladovj1/night/lead/tests")
import numpy as np
from dmrgpy import nrgclustermps as ncm, nrgspectral
from test_impurity_cluster_nrg import CLUSTERS, cluster_shell
from test_nrgclustermps import TD, hcluster, wilson

NH, MU, TIPS, k = 7, 0.3, {"o0": 0}, "o0_up"
model = CLUSTERS["dimer"]
eps, t = wilson(NH)
st = cluster_shell(model, [1.0, 0.0], TIPS, mu=MU)
st = nrgspectral.StartShell(st.E, st.F, st.ops, st.shift, anti=st.anti,
                            omega=0.5, info=st.info)
rr = nrgspectral.spectral_poles(st, eps, np.concatenate([[TD], t]),
                                keep=4000, T=0.0, bins_per_decade=2000)
bands = ((0.125, 0.25), (0.25, 0.5), (0.5, 1.0), (1.0, 2.0), (2.0, 8.0))
fc = ncm.cluster_head_chain(hcluster(model), [1.0, 0.0], TD, eps, t, mu=MU,
                            itensor_version=3, maxm=256, nsweeps=10)
print("bands %s" % (bands,))
for nf in (9, 8):
    np.random.seed(0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        c, e0 = ncm.sector_state(fc, nf)
    for jf in (None, 0.5):
        t0 = time.time()
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            r, info = ncm.head_tail_poles(c, 1, TIPS, keep=2000, Lambda=2.0,
                                          info=True, join_factor=jf)
        msgs = [str(w.message)[:120] for w in wl
                if "Experimental" not in type(w.message).__name__]
        om0 = r.omega_k0
        x = np.logspace(np.log10(0.125), np.log10(8.0), 300)*om0
        es = np.concatenate([-x[::-1], x])
        X = nrgspectral.curve(es, *rr.by_operator[k], b=ncm.CHECK_B)
        A = nrgspectral.curve(es, *r.by_operator[k], b=ncm.CHECK_B)
        d = np.abs(A - X)/np.max(np.abs(X))
        xa = np.abs(es)/om0
        tat = info["tail_against_task"]
        print("Nf %d (E %.10f) join_factor %s (%.0f s): joined vs exact %s | "
              "converged %s, tail_against_task %s, handover_change %.4f"
              % (nf, e0, jf, time.time() - t0,
                 " ".join("%.4f" % np.max(d[(xa >= lo) & (xa <= hi)])
                          for lo, hi in bands), info["converged"],
                 None if tat is None else "%.4f" % tat["max"],
                 info["handover_change"]["max"]), flush=True)
        for m in msgs:
            print("   warning:", m)

# the sign test on a right head whose truncation error is far above its
# gap to the neighbour charge: dimer nh 11 in Nf 12 (the lowest, gap 9.68e-4
# to Nf 13 at maxm 256) at maxm 8 and 12, two seeds
from dmrgpy import nrgmps
E12 = -2.8569356835 # maxm 256, ritz_tol.log
eps, t = wilson(11)
fc = ncm.cluster_head_chain(hcluster(model), [1.0, 0.0], TD, eps, t, mu=MU,
                            itensor_version=3, maxm=256, nsweeps=10)
print("\ndimer nh 11, head in Nf 12 (right sector, gap 9.68e-4)")
for maxm in (8, 12):
    for seed in (0, 1):
        np.random.seed(seed)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            c, e = ncm.sector_state(fc, 12, maxm=maxm)
        dh = ncm._half_state(c).head_energy - e
        inp = ncm._head_task_inputs(c, [0])
        Rs = []
        for spin in inp["spins"][0]:
            p = nrgmps.task_poles_from_inputs(dict(spin, Ms=inp["Ms"],
                                                   Ws=inp["Ws"]), nkry=90)
            n = p["dimension"]
            j = int(np.argmin(p["omega"][:n]))
            Rs.append((p["omega"][j], p["residual"][j], p["weight"][j],
                       p["weight"][n + j]))
        print("   maxm %2d seed %d: dE %.3e, truncerr %.3e, dE_half %.3e, "
              "R up %+.4e (res %.1e, w_e %.1e, w_h %.1e), R dn %+.4e"
              % (maxm, seed, e - E12, c.head_sweep["truncerr"], dh,
                 Rs[0][0], Rs[0][1], Rs[0][2], Rs[0][3], Rs[1][0]),
              flush=True)
```

```
bands ((0.125, 0.25), (0.25, 0.5), (0.5, 1.0), (1.0, 2.0), (2.0, 8.0))
Nf 9 (E -2.6208285831) join_factor None (31 s): joined vs exact 0.0062 0.0082 0.0077 0.0065 0.0058 | converged True, tail_against_task 0.2634, handover_change 0.0010
Nf 9 (E -2.6208285831) join_factor 0.5 (28 s): joined vs exact 0.0503 0.1378 0.1227 0.0070 0.0062 | converged True, tail_against_task 0.6056, handover_change 0.0011
   warning: head_tail_poles: join_factor=0.5 hands TASK the energies from 0.5 omega_k0 up, where no certificate compares it with the
Nf 8 (E -2.6219892521) join_factor None (31 s): joined vs exact 0.0064 0.0079 0.0037 0.0018 0.0024 | converged False, tail_against_task 0.0028, handover_change 0.2160
   warning: head_tail_poles: below omega_k0/2 the tail curve of o0_up changes by 0.216 of the peak between the hand-over at k0=1 and
Nf 8 (E -2.6219892521) join_factor 0.5 (27 s): joined vs exact 0.0059 0.0069 0.0036 0.0009 0.0023 | converged False, tail_against_task 0.0073, handover_change 0.2163
   warning: head_tail_poles: join_factor=0.5 hands TASK the energies from 0.5 omega_k0 up, where no certificate compares it with the
   warning: head_tail_poles: below omega_k0/2 the tail curve of o0_up changes by 0.216 of the peak between the hand-over at k0=1 and

dimer nh 11, head in Nf 12 (right sector, gap 9.68e-4)
   maxm  8 seed 0: dE 3.688e-02, truncerr 6.851e-03, dE_half 8.381e-02, R up -5.2057e-03 (res 5.0e-05, w_e 7.1e-32, w_h 2.0e-31), R dn -5.2057e-03
   maxm  8 seed 1: dE 3.688e-02, truncerr 6.850e-03, dE_half 8.381e-02, R up -5.2019e-03 (res 6.4e-05, w_e 1.1e-32, w_h 9.4e-34), R dn -5.2020e-03
   maxm 12 seed 0: dE 1.240e-02, truncerr 1.566e-03, dE_half 4.868e-02, R up -5.5483e-04 (res 1.5e-13, w_e 3.6e-05, w_h 4.4e-32), R dn -4.6651e-04
   maxm 12 seed 1: dE 1.240e-02, truncerr 1.566e-03, dE_half 4.868e-02, R up -5.5483e-04 (res 1.5e-13, w_e 3.6e-05, w_h 2.7e-32), R dn -4.6651e-04
```

The tolerance of a guard. On 26 truncated right heads and 14 truncated
wrong ones (the dimer on 9 and 11 Wilson sites, the trimer on 6), the
lowest Ritz energy R was negative on every wrong head, a head whose
truncation error was above its gap included (nh 9, maxm 16, dE 4.75e-3,
R = -2.19e-3), and positive on 22 right heads, two with dE 3.5 and 6.0
times their gap. It was negative on 4 right heads, nh 11 at maxm 12 and
8, whose dE is 12.8 and 38 times their gap: R is about the gap plus the
error of the neighbour in the tangent space minus dE, and the neighbour
error was 0.8 to 0.9 of dE. So R < 0 always proves a state below the
head energy, but not always a wrong sector, and the text of the warning
names both causes. Neither estimate of dE the route has without a
reference makes a safe tolerance: the discarded weight is not a bound
(dE/truncerr 1.8 to 8.5), and the warm half head is 2.3 to 69 times dE
and misses 8 of the 14 wrong heads.

```python
"""Review of the sector candidate, the tolerance of the proposed guard. On
truncated heads, in the right sector and in the wrong one, the lowest Ritz
energy R of P(H-E0)P of the TASK runs (both spins, nkry 90, no stop, the
inputs _tip_task_run reads) against the energy error dE of the head (its
energy minus the exact energy of its sector) and against what the route
knows of dE without a reference: the discarded weight of the last sweep
(head_sweep), and E(maxm//2) - E(maxm), the warm half head of basis_change
(_half_state). R is a Rayleigh quotient of a vector of charge Nf +- 1, so a
neighbour lies at or below E_true(Nf) + dE + R; a neighbour below the true
E(Nf) is proven when R < -dE. Heads: the dimer of the tests (wilson(nh), TD,
mu 0.3, v = (1, 0)) on 9 and 11 Wilson sites, and the trimer of
test_nrgclustermps_backends (v = (0.6, 0, 0.8), mu 0.1, 6 Wilson sites of
the chain of n 30). References: ED for nh 9 (ed_sector.py), maxm 256 for
the others (exact on the 9 sites of the trimer)."""
import sys, time, warnings
sys.path.insert(0, "/l/ladovj1/night/lead/tests")
import numpy as np
from dmrgpy import nrgclustermps as ncm, nrgmps, wilsonchain
from test_impurity_cluster_nrg import CLUSTERS
from test_nrgclustermps import TD, hcluster, wilson

def quiet(f):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return f()

def ritz(c):
    inp = ncm._head_task_inputs(c, [0])
    out = []
    for spin in inp["spins"][0]:
        x = dict(spin, Ms=inp["Ms"], Ws=inp["Ws"])
        p = nrgmps.task_poles_from_inputs(x, nkry=90)
        n = p["dimension"]
        ws = p["omega"][:n]
        j = int(np.argmin(ws))
        out.append((float(ws[j]), float(p["residual"][j]),
                    float(p["weight"][j]), float(p["weight"][n + j])))
    return out

def head(fc, nf, maxm, seed):
    np.random.seed(seed)
    return quiet(lambda: ncm.sector_state(fc, nf, maxm=maxm))

def study(name, fc, ref, nf, maxms, seeds=(0,)):
    """ref: {Nf: exact (or maxm 256) energy of its 2Sz = Nf mod 2 sector}."""
    g = min(ref[x] for x in ref if abs(x - nf) == 1) - ref[nf]
    print("\n%s, head in Nf %d: E_ref %.10f, gap to the lower neighbour "
          "%+.4e (%s)" % (name, nf, ref[nf], g,
                          "right sector" if g > 0 else "WRONG sector"),
          flush=True)
    print("   maxm seed |  dE         | truncerr   dE_half    | R up        "
          "res      w_e      w_h      | R dn        | R+dE       verdict")
    for maxm in maxms:
        for seed in seeds:
            t0 = time.time()
            c, e = head(fc, nf, maxm, seed)
            dE = e - ref[nf]
            tr = (c.head_sweep or {}).get("truncerr")
            h = ncm._half_state(c)
            dh = h.head_energy - e
            rs = ritz(c)
            R = min(r[0] for r in rs)
            verdict = ("R < -dE: a neighbour below E_true(Nf), proven"
                       if R < -dE else "R >= -dE")
            print("   %4d %4d | %.3e | %.3e  %.3e | %+.4e %.1e %.1e %.1e | "
                  "%+.4e | %+.3e  %s (%.0f s)"
                  % (maxm, seed, dE, tr if tr is not None else np.nan, dh,
                     rs[0][0], rs[0][1], rs[0][2], rs[0][3], rs[1][0], R + dE,
                     verdict, time.time() - t0), flush=True)
            if seed == seeds[0] and maxm == maxms[0]:
                last = c.head_sweeps[-1] if c.head_sweeps else None
                print("      last sweep record: %s" % last, flush=True)

dimer = CLUSTERS["dimer"]
# nh 9: exact energies from ed_sector.py (ed_sector_9.log)
eps, t = wilson(9)
fc = ncm.cluster_head_chain(hcluster(dimer), [1.0, 0.0], TD, eps, t, mu=0.3,
                            itensor_version=3, maxm=256, nsweeps=10)
ref9 = {9: -2.7185422813, 10: -2.7787043529, 11: -2.7772719135,
        12: -2.7739712213}
study("dimer nh 9", fc, ref9, 10, (16, 24, 32, 64), seeds=(0, 1))
study("dimer nh 9", fc, ref9, 11, (16, 24, 32, 64), seeds=(0, 1))

# the trimer of test_nrgclustermps_backends
eps, t = wilsonchain.wilson_chain(30, Lambda=2.0, band=(-0.5, 0.5), z=0.0,
                                  mesh="zp")
fc = ncm.cluster_head_chain(hcluster(CLUSTERS["trimer"]), [0.6, 0.0, 0.8],
                            TD, eps[:6], t[:5], mu=0.1, itensor_version=3,
                            maxm=256, nsweeps=20)
t0 = time.time()
reft = {nf: head(fc, nf, 256, 0)[1] for nf in (8, 9, 10, 11)}
print("\ntrimer references at maxm 256 (%.0f s): %s"
      % (time.time() - t0, {k: "%.10f" % v for k, v in reft.items()}),
      flush=True)
nt = min(reft, key=lambda x: reft[x])
study("trimer nh 6", fc, reft, nt, (12, 24, 48), seeds=(0, 1))
wrong = min((x for x in reft if abs(x - nt) == 1), key=lambda x: reft[x])
if 1 <= wrong - min(reft) and wrong < max(reft):
    study("trimer nh 6", fc, reft, wrong, (12, 24, 48), seeds=(0,))

# nh 11: references at maxm 256
eps, t = wilson(11)
fc = ncm.cluster_head_chain(hcluster(dimer), [1.0, 0.0], TD, eps, t, mu=0.3,
                            itensor_version=3, maxm=256, nsweeps=10)
t0 = time.time()
ref11 = {nf: head(fc, nf, 256, 0)[1] for nf in (11, 12, 13, 14)}
print("\ndimer nh 11 references at maxm 256 (%.0f s): %s"
      % (time.time() - t0, {k: "%.10f" % v for k, v in ref11.items()}),
      flush=True)
n11 = min(ref11, key=lambda x: ref11[x])
study("dimer nh 11", fc, ref11, n11, (16, 24, 32, 64), seeds=(0, 1))
w11 = min((x for x in (n11 - 1, n11 + 1) if x in ref11 and x - 1 in ref11
           and x + 1 in ref11), key=lambda x: ref11[x])
study("dimer nh 11", fc, ref11, w11, (16, 32, 64), seeds=(0,))
```

```

dimer nh 9, head in Nf 10: E_ref -2.7787043529, gap to the lower neighbour +1.4324e-03 (right sector)
   maxm seed |  dE         | truncerr   dE_half    | R up        res      w_e      w_h      | R dn        | R+dE       verdict
     16    0 | 5.050e-03 | 6.890e-04  2.976e-02 | +4.2312e-04 2.8e-04 1.0e-33 2.0e-31 | +4.2066e-04 | +5.470e-03  R >= -dE (5 s)
      last sweep record: {'energy': -2.7736546788063627, 'emin': -2.775239176131763, 'emax': -2.7736544884343566, 'truncerr': 0.0006889789573250975, 'maxdim': 16.0}
     16    1 | 5.050e-03 | 6.890e-04  2.976e-02 | +4.2112e-04 1.3e-04 2.4e-32 4.4e-32 | +4.2066e-04 | +5.470e-03  R >= -dE (5 s)
     24    0 | 1.137e-03 | 1.409e-04  9.552e-03 | +1.2903e-03 9.6e-17 4.9e-04 3.6e-31 | +1.2777e-03 | +2.415e-03  R >= -dE (7 s)
     24    1 | 1.137e-03 | 1.409e-04  9.552e-03 | +1.2777e-03 8.0e-06 1.5e-35 4.8e-32 | +1.2777e-03 | +2.415e-03  R >= -dE (7 s)
     32    0 | 5.609e-04 | 8.133e-05  4.489e-03 | +1.3662e-03 7.6e-15 6.6e-04 2.1e-31 | +1.3337e-03 | +1.895e-03  R >= -dE (8 s)
     32    1 | 5.609e-04 | 8.133e-05  4.489e-03 | +1.3337e-03 1.6e-15 6.0e-04 5.2e-33 | +1.3635e-03 | +1.895e-03  R >= -dE (8 s)
     64    0 | 2.611e-05 | 3.731e-06  5.348e-04 | +1.4291e-03 6.0e-13 9.5e-04 1.0e-30 | +1.4289e-03 | +1.455e-03  R >= -dE (19 s)
     64    1 | 2.607e-05 | 3.720e-06  5.353e-04 | +1.4295e-03 7.1e-13 9.6e-04 4.9e-32 | +1.4286e-03 | +1.455e-03  R >= -dE (18 s)

dimer nh 9, head in Nf 11: E_ref -2.7772719135, gap to the lower neighbour -1.4324e-03 (WRONG sector)
   maxm seed |  dE         | truncerr   dE_half    | R up        res      w_e      w_h      | R dn        | R+dE       verdict
     16    0 | 4.752e-03 | 8.260e-04  2.905e-02 | -2.1907e-03 1.7e-17 2.1e-33 2.0e-03 | -2.1907e-03 | +2.561e-03  R >= -dE (5 s)
      last sweep record: {'energy': -2.772520356227417, 'emin': -2.7743447145472615, 'emax': -2.772520183937421, 'truncerr': 0.0008260221175968562, 'maxdim': 16.0}
     16    1 | 4.752e-03 | 8.260e-04  2.905e-02 | -2.1907e-03 1.9e-16 1.1e-33 2.0e-03 | -2.1907e-03 | +2.561e-03  R >= -dE (5 s)
     24    0 | 9.796e-04 | 1.450e-04  1.018e-02 | -1.6162e-03 7.1e-16 2.3e-34 1.4e-03 | -1.2965e-03 | -6.365e-04  R < -dE: a neighbour below E_true(Nf), proven (7 s)
     24    1 | 9.796e-04 | 1.450e-04  1.018e-02 | -1.6162e-03 8.8e-16 1.8e-33 1.4e-03 | -1.6071e-03 | -6.365e-04  R < -dE: a neighbour below E_true(Nf), proven (7 s)
     32    0 | 4.521e-04 | 6.971e-05  4.299e-03 | -1.5318e-03 1.3e-15 7.2e-34 1.3e-03 | -1.5084e-03 | -1.080e-03  R < -dE: a neighbour below E_true(Nf), proven (8 s)
     32    1 | 4.521e-04 | 6.971e-05  4.299e-03 | -1.5318e-03 1.3e-15 1.4e-35 1.3e-03 | -1.5284e-03 | -1.080e-03  R < -dE: a neighbour below E_true(Nf), proven (8 s)
     64    0 | 2.515e-05 | 4.266e-06  4.269e-04 | -1.4367e-03 6.3e-13 2.2e-33 1.0e-03 | +3.2932e-03 | -1.412e-03  R < -dE: a neighbour below E_true(Nf), proven (18 s)
     64    1 | 2.515e-05 | 4.266e-06  4.269e-04 | -1.4367e-03 6.3e-13 2.1e-35 1.0e-03 | +3.2932e-03 | -1.412e-03  R < -dE: a neighbour below E_true(Nf), proven (18 s)

trimer references at maxm 256 (32 s): {8: '-2.1286682129', 9: '-2.0884481813', 10: '-2.0457857474', 11: '-1.9039485379'}

trimer nh 6, head in Nf 8: E_ref -2.1286682129, gap to the lower neighbour +4.0220e-02 (right sector)
   maxm seed |  dE         | truncerr   dE_half    | R up        res      w_e      w_h      | R dn        | R+dE       verdict
     12    0 | 2.844e-03 | 7.934e-04  3.978e-02 | +3.9106e-02 2.5e-08 5.5e-28 8.0e-31 | +3.9106e-02 | +4.195e-02  R >= -dE (5 s)
      last sweep record: {'energy': -2.125823988274552, 'emin': -2.1267462112272737, 'emax': -2.125823988274552, 'truncerr': 0.0007934254984335158, 'maxdim': 12.0}
     12    1 | 2.844e-03 | 7.934e-04  3.978e-02 | +3.9106e-02 3.4e-17 5.6e-02 4.1e-32 | +3.9106e-02 | +4.195e-02  R >= -dE (5 s)
     24    0 | 5.079e-05 | 2.040e-05  2.793e-03 | +4.0207e-02 2.0e-17 6.0e-02 2.7e-31 | +4.0207e-02 | +4.026e-02  R >= -dE (7 s)
     24    1 | 5.650e-05 | 2.041e-05  2.788e-03 | +4.0206e-02 2.4e-17 6.0e-02 1.3e-33 | +4.0206e-02 | +4.026e-02  R >= -dE (7 s)
     48    0 | 8.073e-07 | 4.415e-07  5.570e-05 | +4.0220e-02 9.9e-17 6.0e-02 5.6e-31 | +4.0220e-02 | +4.022e-02  R >= -dE (11 s)
     48    1 | 8.073e-07 | 4.415e-07  5.570e-05 | +4.0220e-02 6.8e-16 6.0e-02 3.3e-30 | +4.0220e-02 | +4.022e-02  R >= -dE (12 s)

trimer nh 6, head in Nf 9: E_ref -2.0884481813, gap to the lower neighbour -4.0220e-02 (WRONG sector)
   maxm seed |  dE         | truncerr   dE_half    | R up        res      w_e      w_h      | R dn        | R+dE       verdict
     12    0 | 2.947e-03 | 8.629e-04  3.902e-02 | -4.0894e-02 3.2e-17 8.5e-33 5.2e-02 | -4.0894e-02 | -3.795e-02  R < -dE: a neighbour below E_true(Nf), proven (5 s)
      last sweep record: {'energy': -2.08550126307546, 'emin': -2.0866832157996913, 'emax': -2.08550126307546, 'truncerr': 0.0008628728764536609, 'maxdim': 12.0}
     24    0 | 9.852e-05 | 3.637e-05  2.848e-03 | -4.0248e-02 4.0e-17 4.2e-32 5.9e-02 | -4.0248e-02 | -4.015e-02  R < -dE: a neighbour below E_true(Nf), proven (7 s)
     48    0 | 7.774e-07 | 2.135e-07  9.775e-05 | -4.0220e-02 3.0e-17 1.0e-33 6.0e-02 | -4.0220e-02 | -4.022e-02  R < -dE: a neighbour below E_true(Nf), proven (12 s)

dimer nh 11 references at maxm 256 (54 s): {11: '-2.8255227101', 12: '-2.8569356835', 13: '-2.8559673047', 14: '-2.8544963723'}

dimer nh 11, head in Nf 12: E_ref -2.8569356835, gap to the lower neighbour +9.6838e-04 (right sector)
   maxm seed |  dE         | truncerr   dE_half    | R up        res      w_e      w_h      | R dn        | R+dE       verdict
     16    0 | 5.851e-03 | 8.180e-04  3.119e-02 | +2.1952e-04 1.0e-12 2.1e-04 3.1e-31 | +2.0050e-04 | +6.052e-03  R >= -dE (6 s)
      last sweep record: {'energy': -2.8510843454783275, 'emin': -2.8530915206703686, 'emax': -2.8510841745428674, 'truncerr': 0.0008180419541149075, 'maxdim': 16.0}
     16    1 | 5.851e-03 | 8.180e-04  3.119e-02 | +2.0050e-04 4.9e-12 4.4e-05 3.3e-32 | +2.1952e-04 | +6.052e-03  R >= -dE (6 s)
     24    0 | 1.228e-03 | 1.508e-04  1.117e-02 | +7.8596e-04 3.7e-12 3.1e-04 7.8e-32 | +7.8596e-04 | +2.014e-03  R >= -dE (9 s)
     24    1 | 1.228e-03 | 1.508e-04  1.117e-02 | +7.8596e-04 3.8e-12 3.1e-04 5.7e-32 | +7.8596e-04 | +2.014e-03  R >= -dE (9 s)
     32    0 | 6.292e-04 | 7.387e-05  5.222e-03 | +8.3395e-04 2.3e-11 4.6e-04 1.9e-31 | +8.7010e-04 | +1.463e-03  R >= -dE (11 s)
     32    1 | 6.292e-04 | 7.387e-05  5.222e-03 | +8.7010e-04 2.1e-11 5.1e-04 1.0e-32 | +8.3395e-04 | +1.463e-03  R >= -dE (11 s)
     64    0 | 3.481e-05 | 6.063e-06  5.965e-04 | +9.6160e-04 1.9e-09 8.6e-04 4.6e-31 | +9.6206e-04 | +9.964e-04  R >= -dE (25 s)
     64    1 | 3.481e-05 | 6.063e-06  5.965e-04 | +9.6206e-04 1.7e-09 8.7e-04 6.8e-31 | +9.6160e-04 | +9.964e-04  R >= -dE (25 s)

dimer nh 11, head in Nf 13: E_ref -2.8559673047, gap to the lower neighbour -9.6838e-04 (WRONG sector)
   maxm seed |  dE         | truncerr   dE_half    | R up        res      w_e      w_h      | R dn        | R+dE       verdict
     16    0 | 5.234e-03 | 8.873e-04  3.065e-02 | -1.3008e-03 1.1e-12 4.3e-34 1.4e-03 | +8.2175e-04 | +3.933e-03  R >= -dE (6 s)
      last sweep record: {'energy': -2.850733250621385, 'emin': -2.8526046317907907, 'emax': -2.8507330815710654, 'truncerr': 0.0008873139385795892, 'maxdim': 16.0}
     32    0 | 5.526e-04 | 7.443e-05  4.681e-03 | -1.0612e-03 1.7e-11 1.8e-38 1.2e-03 | +1.3637e-03 | -5.086e-04  R < -dE: a neighbour below E_true(Nf), proven (11 s)
     64    0 | 3.313e-05 | 6.263e-06  5.195e-04 | -9.7573e-04 1.4e-09 1.2e-33 9.6e-04 | +1.4618e-03 | -9.426e-04  R < -dE: a neighbour below E_true(Nf), proven (24 s)
```

The Krylov stop does not hide the signal: at the stop of the route the
run of a^dag_up gives the Ritz energy of 90 blocks. The leaked value of
the a^dag_dn run appears only at 90 blocks.

```python
"""Review of the sector candidate: the lowest Ritz energy of the TASK runs as
the proposed guard would read it inside _tip_task_run on the route, with the
Krylov stop at TASK_TOL and the default join of head_tail_poles at k0 1
(w_join = omega_k0 = 0.29 on these chains, window Lambda = 2, "fade"),
against the run of nkry 90 with no stop. Heads: the dimer of the tests, nh 7
in Nf 9 (not the lowest) and Nf 8 (the lowest) at maxm 256, nh 9 in Nf 11
(not the lowest) at maxm 16, nh 11 in Nf 12 (the lowest) at maxm 12."""
import sys, warnings
sys.path.insert(0, "/l/ladovj1/night/lead/tests")
import numpy as np
from dmrgpy import nrgclustermps as ncm
from test_impurity_cluster_nrg import CLUSTERS
from test_nrgclustermps import TD, hcluster, wilson

model = CLUSTERS["dimer"]
for nh, nf, maxm in ((7, 9, 256), (7, 8, 256), (9, 11, 16), (11, 12, 12)):
    eps, t = wilson(nh)
    fc = ncm.cluster_head_chain(hcluster(model), [1.0, 0.0], TD, eps, t,
                                mu=0.3, itensor_version=3, maxm=256,
                                nsweeps=10)
    np.random.seed(0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        c, e0 = ncm.sector_state(fc, nf, maxm=maxm)
    for tol, nkry in ((ncm.TASK_TOL, 90), (None, 90)):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            p = ncm.tip_task_poles(c, 0, nkry=nkry, tol=tol, w_join=0.29,
                                   window=2.0, join="fade")
        dims, om = p["dimension"], p["omega"]
        lows = [float(np.min(om[:dims[0]])),
                float(np.min(om[2*dims[0]:2*dims[0] + dims[1]]))]
        print("nh %2d Nf %2d maxm %3d, task_tol %s: blocks %s, lowest Ritz "
              "energy up %+.4e, dn %+.4e" % (nh, nf, maxm, tol,
                                             p["krylov"]["blocks"], lows[0],
                                             lows[1]), flush=True)
```

```
nh  7 Nf  9 maxm 256, task_tol 0.003: blocks [35, 30], lowest Ritz energy up -1.1607e-03, dn +7.6763e-03
nh  7 Nf  9 maxm 256, task_tol None: blocks [90, 90], lowest Ritz energy up -1.1607e-03, dn -1.1607e-03
nh  7 Nf  8 maxm 256, task_tol 0.003: blocks [35, 35], lowest Ritz energy up +1.1607e-03, dn +1.1607e-03
nh  7 Nf  8 maxm 256, task_tol None: blocks [90, 90], lowest Ritz energy up +1.1607e-03, dn +1.1607e-03
nh  9 Nf 11 maxm  16, task_tol 0.003: blocks [35, 35], lowest Ritz energy up -2.1907e-03, dn +2.2665e-03
nh  9 Nf 11 maxm  16, task_tol None: blocks [90, 90], lowest Ritz energy up -2.1907e-03, dn -2.1907e-03
nh 11 Nf 12 maxm  12, task_tol 0.003: blocks [35, 30], lowest Ritz energy up -5.5462e-04, dn -4.5643e-04
nh 11 Nf 12 maxm  12, task_tol None: blocks [90, 90], lowest Ritz energy up -5.5483e-04, dn -4.6651e-04
```

A lower state two charges away needs an E(N) that is not convex, which
these clusters do not have (the smallest second difference on the ED
tables of the diagnosis is 1.87e-3); the Ritz energy is also blind to a
lower state of the head's own charge with another spin, and to a
neighbour that a^dag_u|GS> cannot reach by symmetry. `charge_scan`
covers the spin case and scans Nf -+ 1 only, so it is blind two charges
away as well. No second guard was added.

**Suggested fix**: the reviewer's: read R in `_tip_task_run`, warn
below -E0_TOL of the head energy when the head carries no scan record,
with a text that names both causes, and leave `converged` and the verdict
of `charge_scan` alone. The hunter's tolerance, the discarded weight
times the bandwidth, is not a bound of dE and buys nothing over that
floor.

### 11. A weak hopping between the baths keeps the single warm sector solve: at t_b = 1e-7 the free-spin dimer ends 2.62e-2 above ED with the parity wrong in 16 of 16 draws on `"python"` and 10 of 11 on v3, with every certificate passing

`bug` &middot; severity **MEDIUM** (LOW defensible) &middot; CONFIRMED, NARROWED &middot; lens `post-frame`

**Status**: FIXED in 2e987123. `_block_coupling` returns "hopping" for a
term that moves an electron between two blocks, and
`_hopping_sector_solve` runs the single warm solve, reads <P_i> of every
block, and when one is definite to `PARITY_GATE` = 1e-8 solves the other
parity assignments of the sector pinned in the first stage, keeps the
lowest of all, the single solve included, and passes on only the
warnings of the kept start (the reviewer's gated option). NUMBERS
CHANGE: on the dimer below at t_b = 1e-7, sector 2Sz = 0 moves from
2.62e-2 above ED to ED, E_even - E_odd from +1.3092e-2 to -1.3092e-2.
Pinned by
`tests/test_ysr_parity.py::test_dimer_on_the_free_spin_side[weak-hopping-python]`;
the check of the fix on the cases of the review is at the end of this
finding.

**Where**: `src/dmrgpy/ysrtk/surrogate.py` (`_block_coupling`, which
skipped only an exactly zero coefficient and returned "charge" for any
term that moves one electron between blocks; `_sector_solve`, which
sent "charge" to the bare `_warm_sector_solve`), and every caller:
`sector_energies`, `paritystate._solve_sector`, so
`parity_ground_state`, `get_stm_spectrum(parity=True)` and
`zaverage.stm_poles(parity=True)` (the last by its code path, not run).

The fix `a46a6e38` chose the block charges before the solve for t_b = 0
and stated in `kondo.md` that "a hopping keeps the single warm solve",
which was measured at t_b = 0.01 and above only. A hopping t_b gives the
blocks an admixture of order (t_b/dE)^2. While it stays below the
truncation of the solve, the block parities are frozen as at t_b = 0,
and the single warm solve keeps the parities of its hopping stage,
which binds every spin into a singlet with its bath. On the free-spin
side near the crossing the ground state of sector 2Sz = 0 has odd
blocks, so that sector comes out wrong by the whole cost of the split.
The trapped state passes every check of the route: the sweep record
says converged (dE 3.5e-14 on `"python"`, 1.6e-15 on v3), the energy
variance is 1.00e-14 = t_b^2, the impurity charges are right, and every
block parity is +1 to rounding. The edge is set by the truncation, not
by t_b alone: at cutoff 1e-16 nothing misses at t_b = 1e-7 and 1e-6, at
cutoff 1e-8 the miss reaches t_b = 1e-5 on both backends and 1e-4 on
`"python"`. It stays near the crossing (no miss at J = 0.4 or 0.5). The
tests run at t_b = 0 and 0.01, on the two sides of the window, and the
docs, the guide and the example use t_b = 0 and 0.01 to 0.1; nothing
documents a lower bound, and a distance or log scan of t_b reaches it.
The default `parity="auto"` STM route was right where measured (the
plain solve is right, 1.8e-9 of the peak). On the tree of `865c8081`
t_b = 0 and 1e-8 both miss, so the defect is the edge of `a46a6e38`,
not of the commits of the night.

**Expected** (ED of the same chain, J = 0.6, L = 3, Delta = 0.1):
sector 2Sz = 0 at -1.4401063254, parity even, E_even - E_odd =
-1.3092e-2, Sz_ground 0.

Repro (the hunter's scan of t_b, on the frozen `0a91f79c` and on
`865c8081`):

```bash
d22run --mem 4G --cpus 1 -- bash -c "PYTHONPATH=<frozen 0a91f79c>/src python p8_tb_scan.py; echo ==== the tree of 865c8081; PYTHONPATH=<frozen 865c8081>/src python p8_tb_scan.py old"
```

```python
"""Probe D2: where the weak hopping t_b between the baths stops being
enough for the single warm solve that _block_coupling == "charge" keeps.
The dimer of tests/test_ysr_parity.py::test_dimer_on_the_free_spin_side
(J = 0.6, L = 3, Delta = 0.1, maxm 64, nsweeps 20), parity_ground_state
against its ED. A miss is a sector energy more than 1e-6 above ED."""
import sys, time, warnings
import numpy as np
from dmrgpy.ysrtk import surrogate, paritystate
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)
cases = [(0.0, 0.0), (1e-7, 0.0), (1e-6, 0.0), (1e-5, 0.0), (1e-8, 1e-3)]
if len(sys.argv) > 1: # the old tree: t_b = 1e-8 and t_b = 0 only
    cases = [(0.0, 0.0), (1e-8, 0.0)]
for t_b, J12 in cases:
    D = dict(J=0.6, J12=J12, t_b=t_b, Delta=0.1, L=3)
    _, ed = paritystate.parity_ground_state(
        surrogate.surrogate_kondo_chain(2, **D), mode="ED")
    print("t_b %g J12 %g: ED parity %s, sectors %s" % (t_b, J12, ed["parity"],
          {s: "%.10f" % e for s, e in ed["sectors"].items()}), flush=True)
    for v, draws in (("python", 5), (3, 4)):
        miss, wrong, dmax, warned = 0, 0, 0.0, 0
        for d in range(draws):
            fc = surrogate.surrogate_kondo_chain(2, itensor_version=v, **D)
            fc.maxm, fc.nsweeps = 64, 20
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                _, info = paritystate.parity_ground_state(fc)
            de = max(info["sectors"][s] - ed["sectors"][s]
                     for s in ed["sectors"])
            miss += de > 1e-6
            wrong += info["parity"] != ed["parity"]
            dmax = max(dmax, de)
            warned += len(w) > 0
        print("  %-6s: %d of %d draws miss (largest %.2e above ED), parity "
              "wrong in %d, warned in %d" % (v, miss, draws, dmax, wrong,
                                             warned), flush=True)
```

Observed:

```
dmrgpy from /l/ladovj1/night/hunt2/src/dmrgpy/__init__.py
t_b 0 J12 0: ED parity even, sectors {0: '-1.4401063254', 1: '-1.4270142336'}
  python: 0 of 5 draws miss (largest 4.22e-15 above ED), parity wrong in 0, warned in 0
  3     : 0 of 4 draws miss (largest 1.11e-15 above ED), parity wrong in 0, warned in 0
t_b 1e-07 J12 0: ED parity even, sectors {0: '-1.4401063254', 1: '-1.4270142336'}
  python: 5 of 5 draws miss (largest 2.62e-02 above ED), parity wrong in 5, warned in 0
  3     : 4 of 4 draws miss (largest 2.62e-02 above ED), parity wrong in 4, warned in 0
t_b 1e-06 J12 0: ED parity even, sectors {0: '-1.4401063254', 1: '-1.4270142336'}
  python: 3 of 5 draws miss (largest 2.62e-02 above ED), parity wrong in 3, warned in 0
  3     : 0 of 4 draws miss (largest 2.48e-12 above ED), parity wrong in 0, warned in 0
t_b 1e-05 J12 0: ED parity even, sectors {0: '-1.4401063257', 1: '-1.4270142338'}
  python: 0 of 5 draws miss (largest 9.13e-11 above ED), parity wrong in 0, warned in 0
  3     : 0 of 4 draws miss (largest 1.40e-12 above ED), parity wrong in 0, warned in 0
t_b 1e-08 J12 0.001: ED parity even, sectors {0: '-1.4406876493', 1: '-1.4270151488'}
  python: 5 of 5 draws miss (largest 2.68e-02 above ED), parity wrong in 5, warned in 0
  3     : 4 of 4 draws miss (largest 2.68e-02 above ED), parity wrong in 4, warned in 0
==== the tree of 865c8081
dmrgpy from /l/ladovj1/night/hunt/src/dmrgpy/__init__.py
t_b 0 J12 0: ED parity even, sectors {0: '-1.4401063254', 1: '-1.4270142336'}
  python: 5 of 5 draws miss (largest 2.62e-02 above ED), parity wrong in 5, warned in 0
  3     : 3 of 4 draws miss (largest 2.62e-02 above ED), parity wrong in 3, warned in 0
t_b 1e-08 J12 0: ED parity even, sectors {0: '-1.4401063254', 1: '-1.4270142336'}
  python: 5 of 5 draws miss (largest 2.62e-02 above ED), parity wrong in 5, warned in 0
  3     : 4 of 4 draws miss (largest 2.62e-02 above ED), parity wrong in 4, warned in 0
```

Which public results it reaches (`p9_reach.py`):

```python
"""Probe D3: which public results the weak-t_b miss reaches, on the dimer
of p8 at t_b = 1e-7 (J = 0.6, L = 3, Delta = 0.1, maxm 64, nsweeps 20).
sector_energies (E_even, E_odd) on DMRG against ED, and the plain solve
that surrogate.get_stm_spectrum(parity="auto") starts from."""
import warnings
import numpy as np
from dmrgpy.ysrtk import surrogate
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)
D = dict(J=0.6, J12=0.0, t_b=1e-7, Delta=0.1, L=3)
ed = surrogate.sector_energies(surrogate.surrogate_kondo_chain(2, **D),
                               mode="ED")
print("ED: E_even %.10f E_odd %.10f E_even - E_odd %+.4e Sz_ground %d"
      % (ed["E_even"], ed["E_odd"], ed["E_even"] - ed["E_odd"],
         ed["Sz_ground"]))
for v in ("python", 3):
    for d in range(3):
        fc = surrogate.surrogate_kondo_chain(2, itensor_version=v, **D)
        fc.maxm, fc.nsweeps = 64, 20
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            r = surrogate.sector_energies(fc)
            fc2 = surrogate.surrogate_kondo_chain(2, itensor_version=v, **D)
            fc2.maxm, fc2.nsweeps = 64, 20
            e_plain = float(np.real(fc2.gs_energy()))
        print("%-6s draw %d: E_even - E_odd %+.4e, Sz_ground %d | plain "
              "solve E - E0(ED) %.2e | warnings %d" % (v, d,
              r["E_even"] - r["E_odd"], r["Sz_ground"], e_plain - ed["E0"],
              len(w)), flush=True)
```

```
dmrgpy from /l/ladovj1/night/hunt2/src/dmrgpy/__init__.py
ED: E_even -1.4401063254 E_odd -1.4270142336 E_even - E_odd -1.3092e-02 Sz_ground 0
python draw 0: E_even - E_odd +1.3092e-02, Sz_ground 1 | plain solve E - E0(ED) 7.13e-14 | warnings 0
python draw 1: E_even - E_odd +1.3092e-02, Sz_ground 1 | plain solve E - E0(ED) 6.97e-14 | warnings 0
python draw 2: E_even - E_odd +1.3092e-02, Sz_ground 1 | plain solve E - E0(ED) 7.04e-14 | warnings 0
3      draw 0: E_even - E_odd +1.3092e-02, Sz_ground 1 | plain solve E - E0(ED) 4.46e-14 | warnings 0
3      draw 1: E_even - E_odd -1.3092e-02, Sz_ground 0 | plain solve E - E0(ED) 3.18e-14 | warnings 0
3      draw 2: E_even - E_odd -1.3092e-02, Sz_ground 0 | plain solve E - E0(ED) 4.71e-14 | warnings 0
```

**Reviewer (CONFIRMED, NARROWED)**: reproduced on both backends; not
noise (every miss is the same level, the cost of the (0, 0) split), not
the probe (cutoff 1e-16 gives ED to 1e-14 with the same script), not
documented. Struck: "whatever its size" (it needs the admixture below
the cutoff and J near the crossing), "parity='auto' when its probe
trips" (not shown; auto was right), and the hunter's fix option 1, a
parity scan without the single solve: 3.2e-8 and 3.0e-7 above ED on
`"python"` at t_b = 1e-3, where the single solve gives 2e-12, and 28.3 s
against 4.2 s on the four-spin chain at t_b = 0.05. A threshold on
|t_b| was rejected, since the edge moves with the cutoff and the
backend, and pinning the t_b = 0 split in the first stage was 1.1e-5 to
2.6e-5 above ED at t_b = 1e-2. The reviewer's repro:

```python
"""Review r1. (a) The miss at t_b = 1e-7 on the dimer of
test_dimer_on_the_free_spin_side (J = 0.6, L = 3, Delta = 0.1, maxm 64,
nsweeps 20): parity_ground_state against ED, 5 "python" and 4 v3 draws.
(b) What a certificate can see of the trapped state of sector 2Sz = 0:
its energy variance, the parity of block 0, gs_certificate.
(c) The public dI/dV with parity=True at t_b = 1e-7, against parity=True
at t_b = 0 (pinned against ED by the test) and the default parity="auto"."""
import copy, time, warnings
import numpy as np
from dmrgpy.ysrtk import surrogate, paritystate
from dmrgpy import vev
import dmrgpy
print("dmrgpy from", dmrgpy.__file__, flush=True)

D = dict(J=0.6, J12=0.0, t_b=1e-7, Delta=0.1, L=3)
_, ed = paritystate.parity_ground_state(
    surrogate.surrogate_kondo_chain(2, **D), mode="ED")
print("(a) ED parity %s sectors %s" % (ed["parity"],
      {s: "%.10f" % e for s, e in ed["sectors"].items()}), flush=True)
for v, draws in (("python", 5), (3, 4)):
    for d in range(draws):
        fc = surrogate.surrogate_kondo_chain(2, itensor_version=v, **D)
        fc.maxm, fc.nsweeps = 64, 20
        t0 = time.time()
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            _, info = paritystate.parity_ground_state(fc)
        print("  %-6s draw %d: parity %s, dE %s, %.1f s, %d warnings"
              % (v, d, info["parity"], {s: "%.2e" % (info["sectors"][s]
                 - ed["sectors"][s]) for s in ed["sectors"]},
                 time.time() - t0, len(w)), flush=True)

def block_parity(c, i):
    P = 1
    for k in surrogate._block_sites(c)[i]:
        P = P*(1 - 2*c.Nup[k])*(1 - 2*c.Ndn[k])
    return P

print("(b) the trapped state of sector 0", flush=True)
for v in ("python", 3):
    fc = surrogate.surrogate_kondo_chain(2, itensor_version=v, **D)
    fc.maxm, fc.nsweeps = 64, 20
    c = copy.deepcopy(fc)
    c.set_conserved_sector(Sz=0)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        c, e0 = surrogate._sector_solve(c, 0)
        var = float(np.real(vev.energy_variance(c, c.hamiltonian)))
    p0 = float(np.real(c.vev(block_parity(c, 0))))
    cert = c.gs_certificate
    print("  %-6s E - E_ED %.3e, variance %.2e (sqrt %.2e), <P_block0> "
          "%+.6f, certificate %s, %d warnings" % (v, e0 - ed["sectors"][0],
          var, np.sqrt(abs(var)), p0,
          None if cert is None else {k: cert[k] for k in cert
                                     if k in ("converged", "dE", "tol")},
          len(w)), flush=True)

print("(c) dI/dV, \"python\"", flush=True)
es = np.array([-0.05, -0.0131, -0.005, 0.0, 0.005, 0.0131, 0.05])
out = {}
for name, tb, par in (("t_b=0 parity=True", 0.0, True),
                      ("t_b=1e-7 parity=True", 1e-7, True),
                      ("t_b=1e-7 parity=auto", 1e-7, "auto")):
    fc = surrogate.surrogate_kondo_chain(2, itensor_version="python",
                                         **dict(D, t_b=tb))
    fc.maxm, fc.nsweeps = 64, 20
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        _, A = surrogate.get_stm_spectrum(fc, es, spin=0, delta=0.005,
                                          U=0.3, parity=par)
    out[name] = np.real(A)
    print("  %-22s %s (%d warnings)" % (name, " ".join("%.4f" % a for a in
          out[name]), len(w)), flush=True)
ref = out["t_b=0 parity=True"]
for name in out:
    print("  %-22s max|A - A(t_b=0)| / max A = %.3e" % (name,
          np.max(np.abs(out[name] - ref))/np.max(ref)))
```

```
dmrgpy from /l/ladovj1/night/hunt2/src/dmrgpy/__init__.py
(a) ED parity even sectors {0: '-1.4401063254', 1: '-1.4270142336'}
  python draw 0: parity odd, dE {0: '2.62e-02', 1: '1.29e-14'}, 1.8 s, 0 warnings
  python draw 1: parity odd, dE {0: '2.62e-02', 1: '1.24e-14'}, 1.8 s, 0 warnings
  python draw 2: parity odd, dE {0: '2.62e-02', 1: '1.20e-14'}, 1.8 s, 0 warnings
  python draw 3: parity odd, dE {0: '2.62e-02', 1: '1.20e-14'}, 1.8 s, 0 warnings
  python draw 4: parity odd, dE {0: '2.62e-02', 1: '1.20e-14'}, 1.8 s, 0 warnings
  3      draw 0: parity odd, dE {0: '2.62e-02', 1: '1.35e-14'}, 5.7 s, 0 warnings
  3      draw 1: parity even, dE {0: '3.18e-14', 1: '9.77e-15'}, 5.7 s, 0 warnings
  3      draw 2: parity odd, dE {0: '2.62e-02', 1: '1.11e-14'}, 6.4 s, 0 warnings
  3      draw 3: parity odd, dE {0: '2.62e-02', 1: '1.20e-14'}, 6.2 s, 0 warnings
(b) the trapped state of sector 0
  python E - E_ED 2.618e-02, variance 1.00e-14 (sqrt 1.00e-07), <P_block0> +1.000000, certificate {'tol': 1e-09, 'dE': 3.4861002973229915e-14, 'converged': True}, 0 warnings
  3      E - E_ED 2.618e-02, variance 1.00e-14 (sqrt 1.00e-07), <P_block0> +1.000000, certificate {'tol': 1e-09, 'dE': 1.5543122344752192e-15, 'converged': True}, 0 warnings
(c) dI/dV, "python"
  t_b=0 parity=True      0.1371 5.8889 1.8273 1.1444 1.2863 3.3464 0.1088 (0 warnings)
  t_b=1e-7 parity=True   0.2633 11.7672 3.6439 2.2780 2.5616 6.6816 0.2021 (0 warnings)
  t_b=1e-7 parity=auto   0.1371 5.8889 1.8273 1.1444 1.2863 3.3464 0.1088 (0 warnings)
  t_b=0 parity=True      max|A - A(t_b=0)| / max A = 0.000e+00
  t_b=1e-7 parity=True   max|A - A(t_b=0)| / max A = 9.982e-01
  t_b=1e-7 parity=auto   max|A - A(t_b=0)| / max A = 1.761e-09
```

The edge against the cutoff and J (`r2_edge.py`):

```python
"""Review r2. Where the edge in t_b sits, and what moves it. The dimer of
test_dimer_on_the_free_spin_side (L = 3, Delta = 0.1, maxm 64, nsweeps
20), parity_ground_state against ED, a miss above 1e-6.
A: J = 0.6 with the cutoff of the chain changed (default printed).
B: J = 0.4, deeper on the free-spin side, at the default cutoff."""
import time, warnings
import numpy as np
from dmrgpy.ysrtk import surrogate, paritystate
import dmrgpy
print("dmrgpy from", dmrgpy.__file__, flush=True)
for v in ("python", 3):
    print("default cutoff", v, surrogate.surrogate_kondo_chain(
        2, itensor_version=v, J=0.6, Delta=0.1, L=3).cutoff, flush=True)

cases = [("A", 0.6, 1e-7, 1e-16), ("A", 0.6, 1e-6, 1e-16),
         ("A", 0.6, 1e-5, 1e-8), ("A", 0.6, 1e-4, 1e-8),
         ("A", 0.6, 1e-3, 1e-8),
         ("B", 0.4, 1e-6, None), ("B", 0.4, 1e-5, None),
         ("B", 0.4, 1e-4, None), ("B", 0.4, 1e-3, None)]
for part, J, t_b, cut in cases:
    D = dict(J=J, J12=0.0, t_b=t_b, Delta=0.1, L=3)
    _, ed = paritystate.parity_ground_state(
        surrogate.surrogate_kondo_chain(2, **D), mode="ED")
    head = "%s J %g t_b %g cutoff %s: ED parity %s, sectors %s" % (part, J,
           t_b, cut, ed["parity"], {s: "%.10f" % e for s, e in
                                    ed["sectors"].items()})
    print(head, flush=True)
    for v, draws in (("python", 3), (3, 2)):
        res = []
        t0 = time.time()
        for d in range(draws):
            fc = surrogate.surrogate_kondo_chain(2, itensor_version=v, **D)
            fc.maxm, fc.nsweeps = 64, 20
            if cut is not None:
                fc.cutoff = cut
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                _, info = paritystate.parity_ground_state(fc)
            de = max(info["sectors"][s] - ed["sectors"][s]
                     for s in ed["sectors"])
            res.append("%.2e %s w%d" % (de, info["parity"], len(w)))
        print("  %-6s %s (%.1f s per draw)" % (v, "; ".join(res),
              (time.time() - t0)/draws), flush=True)
```

```
dmrgpy from /l/ladovj1/night/hunt2/src/dmrgpy/__init__.py
default cutoff python 1e-12
default cutoff 3 1e-12
A J 0.6 t_b 1e-07 cutoff 1e-16: ED parity even, sectors {0: '-1.4401063254', 1: '-1.4270142336'}
  python 1.35e-14 even w0; -4.44e-16 even w0; 2.22e-16 even w0 (2.5 s per draw)
  3      -2.22e-15 even w0; 1.09e-14 even w0 (9.7 s per draw)
A J 0.6 t_b 1e-06 cutoff 1e-16: ED parity even, sectors {0: '-1.4401063254', 1: '-1.4270142336'}
  python 2.91e-13 even w0; 6.77e-13 even w0; 7.22e-13 even w0 (2.9 s per draw)
  3      1.13e-13 even w0; 1.44e-14 even w0 (9.1 s per draw)
A J 0.6 t_b 1e-05 cutoff 1e-08: ED parity even, sectors {0: '-1.4401063257', 1: '-1.4270142338'}
  python 2.62e-02 odd w0; 2.62e-02 odd w0; 2.62e-02 odd w0 (1.8 s per draw)
  3      2.62e-02 odd w0; 2.62e-02 odd w0 (5.1 s per draw)
A J 0.6 t_b 0.0001 cutoff 1e-08: ED parity even, sectors {0: '-1.4401063582', 1: '-1.4270142493'}
  python 2.62e-02 odd w0; 2.62e-02 odd w0; 2.62e-02 odd w0 (1.8 s per draw)
  3      1.56e-08 even w0; 2.65e-08 even w0 (5.9 s per draw)
A J 0.6 t_b 0.001 cutoff 1e-08: ED parity even, sectors {0: '-1.4401096052', 1: '-1.4270157983'}
  python 2.82e-08 even w0; 3.85e-07 even w0; 2.82e-08 even w0 (2.5 s per draw)
  3      1.14e-08 even w0; 1.80e-08 even w0 (8.3 s per draw)
B J 0.4 t_b 1e-06 cutoff None: ED parity even, sectors {0: '-1.3982569307', 1: '-1.3449020490'}
  python 1.90e-12 even w0; 1.90e-12 even w0; 1.90e-12 even w0 (2.0 s per draw)
  3      1.91e-12 even w0; 1.57e-12 even w0 (7.5 s per draw)
B J 0.4 t_b 1e-05 cutoff None: ED parity even, sectors {0: '-1.3982569310', 1: '-1.3449020492'}
  python 1.24e-11 even w0; 1.36e-11 even w0; 1.30e-11 even w0 (2.3 s per draw)
  3      4.89e-12 even w0; 1.26e-11 even w0 (8.5 s per draw)
B J 0.4 t_b 0.0001 cutoff None: ED parity even, sectors {0: '-1.3982569548', 1: '-1.3449020680'}
  python 1.09e-09 even w0; 1.08e-09 even w0; 1.08e-09 even w0 (2.8 s per draw)
  3      1.40e-09 even w0; 1.08e-09 even w0 (9.5 s per draw)
B J 0.4 t_b 0.001 cutoff None: ED parity even, sectors {0: '-1.3982593370', 1: '-1.3449039475'}
  python 1.08e-07 even w0; 9.90e-08 even w0; 5.48e-08 even w0 (3.8 s per draw)
  3      1.08e-07 even w0; 1.08e-07 even w0 (10.6 s per draw)
```

The fix options (`r3_fix.py`):

```python
"""Review r3. The two fixes of the hunter, patched OUTSIDE the tree, on
parity_ground_state against ED, both sectors:
- "current": the code of the tree (a hopping keeps the single warm solve);
- "opt1": the parity scan also for a hopping between the blocks, with the
  warnings of each start caught and only those of the kept start passed on;
- "opt2": the single warm solve and the scan, the lowest kept, the same way.
Each start is logged (pin, energy, warnings), so the warnings the hunter's
plain patch would pass on are the sum over starts."""
import copy, itertools, sys, time, warnings
import numpy as np
from dmrgpy.ysrtk import surrogate, paritystate
import dmrgpy
print("dmrgpy from", dmrgpy.__file__, flush=True)
orig_solve, orig_kind = surrogate._sector_solve, surrogate._block_coupling
LOG = []

def scan(c, sz, single):
    n = len(c.impurities)
    fresh = copy.deepcopy(c)
    starts = ([None] if single else []) + [b for b in itertools.product(
        (0, 1), repeat=n) if (sum(b) - sz) % 2 == 0]
    best = None
    for k, odd in enumerate(starts):
        cc = c if k == 0 else copy.deepcopy(fresh)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            pin = None if odd is None else surrogate._parity_penalty(cc, odd)
            e0 = float(np.real(surrogate._warm_sector_solve(cc, pin)))
        LOG.append("%s:%.6f:w%d" % ("single" if odd is None else
                   "".join(map(str, odd)), e0, len(w)))
        if best is None or e0 < best[1]:
            best = (cc, e0, list(w))
    for x in best[2]:
        warnings.warn(x.message, x.category)
    return best[0], best[1]

def patched(single):
    def solve(c, sz):
        if orig_kind(c) == "charge" and len(c.impurities) > 1 and \
           getattr(c.hamiltonian, "op", None) is not None:
            return scan(c, sz, single)
        return orig_solve(c, sz)
    return solve

VARIANTS = {"current": orig_solve, "opt1": patched(False),
            "opt2": patched(True)}
CASES = [("free side, t_b 1e-7", dict(J=0.6, t_b=1e-7, Delta=0.1, L=3),
          (("python", 2), (3, 1))),
         ("free side, t_b 1e-2", dict(J=0.6, t_b=1e-2, Delta=0.1, L=3),
          (("python", 2), (3, 1))),
         ("test coupled dimer", dict(J=0.671, J12=0.01, t_b=0.01,
          Delta=0.1, L=3), (("python", 1), (3, 1))),
         ("example, t_b 0.1", dict(J=2.0, V=1.0, t_b=0.1, Delta=0.1, L=2),
          (("python", 1), (3, 1))),
         ("near crossing, t_b 1e-6", dict(J=0.671, t_b=1e-6, Delta=0.1,
          L=3), (("python", 1), (3, 1)))]
for name, D, runs in CASES:
    _, ed = paritystate.parity_ground_state(
        surrogate.surrogate_kondo_chain(2, **D), mode="ED")
    print("%s %s: ED parity %s sectors %s" % (name, D, ed["parity"],
          {s: "%.10f" % e for s, e in ed["sectors"].items()}), flush=True)
    for v, draws in runs:
        for d in range(draws):
            for var, fn in VARIANTS.items():
                surrogate._sector_solve = fn
                del LOG[:]
                fc = surrogate.surrogate_kondo_chain(2, itensor_version=v,
                                                     **D)
                fc.maxm, fc.nsweeps = 64, 20
                t0 = time.time()
                with warnings.catch_warnings(record=True) as w:
                    warnings.simplefilter("always")
                    _, info = paritystate.parity_ground_state(fc)
                dt = time.time() - t0
                surrogate._sector_solve = orig_solve
                de = max(info["sectors"][s] - ed["sectors"][s]
                         for s in ed["sectors"])
                print("  %-6s d%d %-7s miss %.2e parity %s %5.1f s, %d "
                      "warnings passed | starts %s" % (v, d, var, de,
                      info["parity"], dt, len(w), " ".join(LOG)),
                      flush=True)
```

```
dmrgpy from /l/ladovj1/night/hunt2/src/dmrgpy/__init__.py
free side, t_b 1e-7 {'J': 0.6, 't_b': 1e-07, 'Delta': 0.1, 'L': 3}: ED parity even sectors {0: '-1.4401063254', 1: '-1.4270142336'}
  python d0 current miss 2.62e-02 parity odd   1.9 s, 0 warnings passed | starts 
  python d0 opt1    miss 3.20e-14 parity even   3.8 s, 0 warnings passed | starts 00:-1.413922:w0 11:-1.440106:w0 01:-1.427014:w0 10:-1.427014:w0
  python d0 opt2    miss 3.20e-14 parity even   5.6 s, 0 warnings passed | starts single:-1.413922:w0 00:-1.413922:w0 11:-1.440106:w0 single:-1.427014:w0 01:-1.427014:w0 10:-1.427014:w0
  python d1 current miss 2.62e-02 parity odd   1.9 s, 0 warnings passed | starts 
  python d1 opt1    miss 3.29e-14 parity even   3.8 s, 0 warnings passed | starts 00:-1.413922:w0 11:-1.440106:w0 01:-1.427014:w0 10:-1.427014:w0
  python d1 opt2    miss 3.29e-14 parity even   5.6 s, 0 warnings passed | starts single:-1.413922:w0 00:-1.413922:w0 11:-1.440106:w0 single:-1.427014:w0 01:-1.427014:w0 10:-1.427014:w0
  3      d0 current miss 2.62e-02 parity odd   5.8 s, 0 warnings passed | starts 
  3      d0 opt1    miss 3.15e-14 parity even  10.2 s, 0 warnings passed | starts 00:-1.413922:w0 11:-1.440106:w0 01:-1.427014:w0 10:-1.427014:w0
  3      d0 opt2    miss 3.06e-14 parity even  16.7 s, 0 warnings passed | starts single:-1.413922:w0 00:-1.413922:w0 11:-1.440106:w0 single:-1.427014:w0 01:-1.427014:w0 10:-1.427014:w0
free side, t_b 1e-2 {'J': 0.6, 't_b': 0.01, 'Delta': 0.1, 'L': 3}: ED parity even sectors {0: '-1.4404333401', 1: '-1.4271707050'}
  python d0 current miss 8.59e-12 parity even   6.5 s, 0 warnings passed | starts 
  python d0 opt1    miss 4.90e-09 parity even  12.9 s, 0 warnings passed | starts 00:-1.440433:w0 11:-1.440419:w1 01:-1.427171:w0 10:-1.427171:w0
  python d0 opt2    miss 2.14e-11 parity even  19.5 s, 0 warnings passed | starts single:-1.440433:w0 00:-1.440433:w0 11:-1.440422:w1 single:-1.427171:w0 01:-1.427171:w0 10:-1.427171:w0
  python d1 current miss 2.85e-11 parity even   6.4 s, 0 warnings passed | starts 
  python d1 opt1    miss 1.02e-11 parity even  11.6 s, 0 warnings passed | starts 00:-1.440433:w0 11:-1.440426:w1 01:-1.427171:w0 10:-1.427171:w0
  python d1 opt2    miss 8.23e-11 parity even  19.1 s, 0 warnings passed | starts single:-1.440433:w0 00:-1.440433:w0 11:-1.440336:w1 single:-1.427171:w0 01:-1.427171:w0 10:-1.427171:w0
  3      d0 current miss 2.23e-12 parity even  12.4 s, 0 warnings passed | starts 
  3      d0 opt1    miss 4.91e-12 parity even  23.0 s, 0 warnings passed | starts 00:-1.440433:w0 11:-1.440391:w1 01:-1.427171:w0 10:-1.427171:w0
  3      d0 opt2    miss 2.35e-12 parity even  36.5 s, 0 warnings passed | starts single:-1.440433:w0 00:-1.440433:w0 11:-1.440385:w1 single:-1.427171:w0 01:-1.427171:w0 10:-1.427171:w0
test coupled dimer {'J': 0.671, 'J12': 0.01, 't_b': 0.01, 'Delta': 0.1, 'L': 3}: ED parity even sectors {0: '-1.4682181685', 1: '-1.4634320052'}
  python d0 current miss 6.33e-12 parity even  10.3 s, 0 warnings passed | starts 
  python d0 opt1    miss 5.77e-12 parity even  17.2 s, 0 warnings passed | starts 00:-1.468218:w0 11:-1.468218:w0 01:-1.463432:w0 10:-1.463432:w0
  python d0 opt2    miss 5.86e-12 parity even  26.6 s, 0 warnings passed | starts single:-1.468218:w0 00:-1.468218:w0 11:-1.468218:w0 single:-1.463432:w0 01:-1.463432:w0 10:-1.463432:w0
  3      d0 current miss 6.22e-12 parity even  17.0 s, 0 warnings passed | starts 
  3      d0 opt1    miss 6.22e-12 parity even  32.9 s, 0 warnings passed | starts 00:-1.468218:w0 11:-1.468218:w0 01:-1.463432:w0 10:-1.463432:w0
  3      d0 opt2    miss 6.22e-12 parity even  49.9 s, 0 warnings passed | starts single:-1.468218:w0 00:-1.468218:w0 11:-1.468218:w0 single:-1.463432:w0 01:-1.463432:w0 10:-1.463432:w0
example, t_b 0.1 {'J': 2.0, 'V': 1.0, 't_b': 0.1, 'Delta': 0.1, 'L': 2}: ED parity even sectors {0: '-0.6699768804', 1: '-0.6130646596'}
  python d0 current miss 1.67e-14 parity even   1.3 s, 0 warnings passed | starts 
  python d0 opt1    miss 1.53e-14 parity even   2.6 s, 0 warnings passed | starts 00:-0.669977:w0 11:-0.669977:w0 01:-0.613065:w0 10:-0.613065:w0
  python d0 opt2    miss 1.53e-14 parity even   3.9 s, 0 warnings passed | starts single:-0.669977:w0 00:-0.669977:w0 11:-0.669977:w0 single:-0.613065:w0 01:-0.613065:w0 10:-0.613065:w0
  3      d0 current miss 1.44e-14 parity even   5.5 s, 0 warnings passed | starts 
  3      d0 opt1    miss 1.23e-14 parity even  10.7 s, 0 warnings passed | starts 00:-0.669977:w0 11:-0.669977:w0 01:-0.613065:w0 10:-0.613065:w0
  3      d0 opt2    miss 1.13e-14 parity even  16.3 s, 0 warnings passed | starts single:-0.669977:w0 00:-0.669977:w0 11:-0.669977:w0 single:-0.613065:w0 01:-0.613065:w0 10:-0.613065:w0
near crossing, t_b 1e-6 {'J': 0.671, 't_b': 1e-06, 'Delta': 0.1, 'L': 3}: ED parity even sectors {0: '-1.4649238752', 1: '-1.4632150954'}
  python d0 current miss 1.15e-11 parity even   1.9 s, 0 warnings passed | starts 
  python d0 opt1    miss 1.15e-11 parity even   3.9 s, 0 warnings passed | starts 00:-1.464924:w0 11:-1.461506:w0 01:-1.463215:w0 10:-1.463215:w0
  python d0 opt2    miss 1.15e-11 parity even   5.6 s, 0 warnings passed | starts single:-1.464924:w0 00:-1.464924:w0 11:-1.461506:w0 single:-1.463215:w0 01:-1.463215:w0 10:-1.463215:w0
  3      d0 current miss 1.22e-12 parity even   7.3 s, 0 warnings passed | starts 
  3      d0 opt1    miss 1.46e-12 parity even  13.2 s, 0 warnings passed | starts 00:-1.464924:w0 11:-1.464924:w0 01:-1.463215:w0 10:-1.463215:w0
  3      d0 opt2    miss 1.22e-12 parity even  19.0 s, 0 warnings passed | starts single:-1.464924:w0 00:-1.464924:w0 11:-1.461506:w0 single:-1.463215:w0 01:-1.463215:w0 10:-1.463215:w0
```

The gated fix, patched outside the tree (`r8_gated.py`), with GATE =
1e-10; the reviewer suggested 1e-8, since a right state at t_b = 1e-6
read 3e-11 and the trapped states 3e-15 to 8e-12:

```python
"""Review r8. The gated fix, patched OUTSIDE the tree: for a hopping
between the blocks, the single warm solve of the tree first; if every
block parity of its state is definite to GATE (1 - |<P_i>| < GATE, the
hopping not felt), the other block-parity assignments of the sector are
solved too (pinned in the first stage, as the tree's parity scan does),
and the lowest of all is kept, with only the warnings of the kept start
passed on. Against ED (or the tree's t_b = 0 split route at L = 4).
Last: sector_energies of the tree at t_b = 1e-7 against ED."""
import copy, itertools, time, warnings
import numpy as np
from dmrgpy.ysrtk import surrogate, paritystate
import dmrgpy
print("dmrgpy from", dmrgpy.__file__, flush=True)
GATE = 1e-10
orig_solve, orig_kind = surrogate._sector_solve, surrogate._block_coupling
LOG = []

def P(c, i):
    out = 1
    for k in surrogate._block_sites(c)[i]:
        out = out*(1 - 2*c.Nup[k])*(1 - 2*c.Ndn[k])
    return out

def logged(cc, pin, tag):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        e0 = float(np.real(surrogate._warm_sector_solve(cc, pin)))
    LOG.append("%s:%.9f:w%d" % (tag, e0, len(w)))
    return e0, list(w)

def gated(c, sz):
    if not (orig_kind(c) == "charge" and len(c.impurities) > 1 and
            getattr(c.hamiltonian, "op", None) is not None):
        return orig_solve(c, sz)
    n = len(c.impurities)
    fresh = copy.deepcopy(c)
    e0, w = logged(c, None, "single")
    p = [float(np.real(c.vev(P(c, i)))) for i in range(n)]
    gate = max(1 - abs(x) for x in p)
    LOG.append("gate=%.1e" % gate)
    best = (c, e0, w)
    if gate < GATE:
        mine = tuple(int(x < 0) for x in p)
        for odd in itertools.product((0, 1), repeat=n):
            if (sum(odd) - sz) % 2 or odd == mine:
                continue
            cc = copy.deepcopy(fresh)
            e, w = logged(cc, surrogate._parity_penalty(cc, odd),
                          "".join(map(str, odd)))
            if e < best[1]:
                best = (cc, e, w)
    for x in best[2]:
        warnings.warn(x.message, x.category)
    return best[0], best[1]

def run(fn, make, call):
    surrogate._sector_solve = fn
    del LOG[:]
    fc = make()
    t0 = time.time()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        info = call(fc)
    surrogate._sector_solve = orig_solve
    return info, time.time() - t0, len(w), " ".join(LOG)

def maker(N, v, D):
    def make():
        fc = surrogate.surrogate_kondo_chain(N, itensor_version=v, **D)
        fc.maxm, fc.nsweeps = 64, 20
        return fc
    return make

pgs = lambda fc: paritystate.parity_ground_state(fc)[1]
cases = [(dict(J=0.6, t_b=t_b, Delta=0.1, L=3), (("python", 2), (3, 1)))
         for t_b in (1e-7, 1e-6, 1e-3, 1e-2)]
cases += [(dict(J=0.65, t_b=1e-6, Delta=0.1, L=3), (("python", 2), (3, 1))),
          (dict(J=0.6, t_b=1e-6, Delta=0.1, L=4), (("python", 1), (3, 1)))]
for D, runs in cases:
    if D["L"] == 4:
        _, ref = paritystate.parity_ground_state(maker(2, "python",
                                                       dict(D, t_b=0.0))())
        what = "split route at t_b = 0"
    else:
        _, ref = paritystate.parity_ground_state(
            surrogate.surrogate_kondo_chain(2, **D), mode="ED")
        what = "ED"
    print("%s: %s parity %s sectors %s" % (D, what, ref["parity"],
          {s: "%.10f" % e for s, e in ref["sectors"].items()}), flush=True)
    for v, draws in runs:
        for d in range(draws):
            info, dt, nw, log = run(gated, maker(2, v, D), pgs)
            de = {s: "%.2e" % (info["sectors"][s] - ref["sectors"][s])
                  for s in ref["sectors"]}
            print("  %-6s d%d gated dE %s parity %s %5.1f s, %d warnings "
                  "passed | %s" % (v, d, de, info["parity"], dt, nw, log),
                  flush=True)

F = dict(J=1.5, V=1.0, Delta=0.1, L=1, t_b=0.05)
ed = surrogate.sector_energies(surrogate.surrogate_kondo_chain(4, **F),
                               mode="ED")
print("four spins %s: ED sectors %s" % (F, {s: "%.10f" % e[0] for s, e in
      ed["sectors"].items()}), flush=True)
for name, fn in (("current", orig_solve), ("gated", gated)):
    info, dt, nw, log = run(fn, maker(4, "python", F),
                            surrogate.sector_energies)
    de = {s: "%.2e" % (info["sectors"][s][0] - ed["sectors"][s][0])
          for s in ed["sectors"]}
    print("  python %-7s dE %s %5.1f s, %d warnings passed | %s" % (name, de,
          dt, nw, log), flush=True)

D = dict(J=0.6, t_b=1e-7, Delta=0.1, L=3)
ed = surrogate.sector_energies(surrogate.surrogate_kondo_chain(2, **D),
                               mode="ED")
print("sector_energies %s, tree: ED E_even - E_odd %+.4e Sz_ground %d" % (D,
      ed["E_even"] - ed["E_odd"], ed["Sz_ground"]), flush=True)
for v in ("python", 3):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        r = surrogate.sector_energies(maker(2, v, D)())
    print("  %-6s E_even - E_odd %+.4e Sz_ground %d, %d warnings" % (v,
          r["E_even"] - r["E_odd"], r["Sz_ground"], len(w)), flush=True)
```

```
dmrgpy from /l/ladovj1/night/hunt2/src/dmrgpy/__init__.py
{'J': 0.6, 't_b': 1e-07, 'Delta': 0.1, 'L': 3}: ED parity even sectors {0: '-1.4401063254', 1: '-1.4270142336'}
  python d0 gated dE {0: '3.13e-14', 1: '1.18e-14'} parity even   2.8 s, 0 warnings passed | single:-1.413922142:w0 gate=-3.1e-15 11:-1.440106325:w0 single:-1.427014234:w0 gate=5.5e-07
  python d1 gated dE {0: '3.13e-14', 1: '1.11e-14'} parity even   2.8 s, 0 warnings passed | single:-1.413922142:w0 gate=-3.1e-15 11:-1.440106325:w0 single:-1.427014234:w0 gate=1.2e-02
  3      d0 gated dE {0: '3.00e-14', 1: '1.20e-14'} parity even   8.3 s, 0 warnings passed | single:-1.413922142:w0 gate=2.3e-13 11:-1.440106325:w0 single:-1.427014234:w0 gate=1.7e-08
{'J': 0.6, 't_b': 1e-06, 'Delta': 0.1, 'L': 3}: ED parity even sectors {0: '-1.4401063254', 1: '-1.4270142336'}
  python d0 gated dE {0: '3.28e-12', 1: '1.56e-12'} parity even   3.8 s, 0 warnings passed | single:-1.413922142:w0 gate=-3.1e-15 11:-1.440106325:w0 single:-1.427014234:w0 gate=-2.4e-15 10:-1.427014234:w0
  python d1 gated dE {0: '3.28e-12', 1: '1.29e-12'} parity even   2.9 s, 0 warnings passed | single:-1.413922142:w0 gate=-3.1e-15 11:-1.440106325:w0 single:-1.427014234:w0 gate=2.6e-01
  3      d0 gated dE {0: '8.14e-13', 1: '1.30e-12'} parity even  11.8 s, 0 warnings passed | single:-1.440106325:w0 gate=3.0e-11 00:-1.440106325:w0 single:-1.427014234:w0 gate=1.0e-06
{'J': 0.6, 't_b': 0.001, 'Delta': 0.1, 'L': 3}: ED parity even sectors {0: '-1.4401096052', 1: '-1.4270157983'}
  python d0 gated dE {0: '2.06e-12', 1: '2.85e-12'} parity even   3.6 s, 0 warnings passed | single:-1.440109605:w0 gate=1.2e-04 single:-1.427015798:w0 gate=6.2e-06
  python d1 gated dE {0: '2.25e-12', 1: '3.35e-12'} parity even   4.1 s, 0 warnings passed | single:-1.440109605:w0 gate=1.2e-04 single:-1.427015798:w0 gate=3.0e-01
  3      d0 gated dE {0: '1.29e-11', 1: '2.68e-12'} parity even  11.1 s, 0 warnings passed | single:-1.440109605:w0 gate=1.2e-04 single:-1.427015798:w0 gate=1.0e-01
{'J': 0.6, 't_b': 0.01, 'Delta': 0.1, 'L': 3}: ED parity even sectors {0: '-1.4404333401', 1: '-1.4271707050'}
  python d0 gated dE {0: '5.44e-11', 1: '2.59e-12'} parity even   6.8 s, 0 warnings passed | single:-1.440433340:w0 gate=1.2e-02 single:-1.427170705:w0 gate=5.8e-04
  python d1 gated dE {0: '1.47e-11', 1: '2.34e-12'} parity even   6.4 s, 0 warnings passed | single:-1.440433340:w0 gate=1.2e-02 single:-1.427170705:w0 gate=5.9e-02
  3      d0 gated dE {0: '6.31e-12', 1: '2.30e-12'} parity even  12.2 s, 0 warnings passed | single:-1.440433340:w0 gate=1.2e-02 single:-1.427170705:w0 gate=5.6e-04
{'J': 0.65, 't_b': 1e-06, 'Delta': 0.1, 'L': 3}: ED parity even sectors {0: '-1.4547842604', 1: '-1.4521514387'}
  python d0 gated dE {0: '8.52e-12', 1: '1.23e-12'} parity even   2.8 s, 0 warnings passed | single:-1.449518617:w0 gate=-3.1e-15 11:-1.454784260:w0 single:-1.452151439:w0 gate=2.4e-05
  python d1 gated dE {0: '8.52e-12', 1: '1.23e-12'} parity even   2.9 s, 0 warnings passed | single:-1.449518617:w0 gate=3.6e-12 11:-1.454784260:w0 single:-1.452151439:w0 gate=6.5e-03
  3      d0 gated dE {0: '8.30e-13', 1: '1.24e-12'} parity even   7.6 s, 0 warnings passed | single:-1.454784260:w0 gate=2.6e-09 single:-1.452151439:w0 gate=2.1e-07
{'J': 0.6, 't_b': 1e-06, 'Delta': 0.1, 'L': 4}: split route at t_b = 0 parity even sectors {0: '-2.2744929122', 1: '-2.2657718476'}
  python d0 gated dE {0: '1.28e-12', 1: '6.91e-13'} parity even   5.9 s, 0 warnings passed | single:-2.257050783:w0 gate=8.0e-12 11:-2.274492912:w0 single:-2.265771848:w0 gate=3.8e-08
  3      d0 gated dE {0: '1.02e-14', 1: '6.66e-15'} parity even  22.5 s, 0 warnings passed | single:-2.257050783:w0 gate=-7.0e-13 11:-2.274492912:w0 single:-2.265771848:w0 gate=1.7e-12 10:-2.265771848:w0
four spins {'J': 1.5, 'V': 1.0, 'Delta': 0.1, 'L': 1, 't_b': 0.05}: ED sectors {0: '-0.1685752458', 1: '-0.1664019953'}
  python current dE {0: '2.65e-13', 1: '6.28e-13'}   4.2 s, 0 warnings passed | 
  python gated   dE {0: '2.64e-13', 1: '6.28e-13'}   4.3 s, 0 warnings passed | single:-0.168575246:w0 gate=9.2e-01 single:-0.166401995:w0 gate=8.9e-01
sector_energies {'J': 0.6, 't_b': 1e-07, 'Delta': 0.1, 'L': 3}, tree: ED E_even - E_odd -1.3092e-02 Sz_ground 0
  python E_even - E_odd +1.3092e-02 Sz_ground 1, 0 warnings
  3      E_even - E_odd +1.3092e-02 Sz_ground 1, 0 warnings
```

**Suggested fix**: the gated scan, as applied.

The fix, checked on the cases of the review against ED (`check.py`, on
the fixed tree):

```python
"""The gated parity scan of surrogate._hopping_sector_solve (hole hunt of
2026-12-18, lens post-frame) on the cases of the review: the free-spin
dimer (Delta 0.1, maxm 64, nsweeps 20) at J = 0.6, t_b = 1e-7, 1e-6, 1e-3
and 1e-2 and at J = 0.65, t_b = 1e-6, on both backends, against ED; the
time of each call and the warnings passed on. Last, the four-spin chain
of test_ysr_surrogate.py at t_b = 0.05 (the common path)."""
import time, warnings
from dmrgpy.ysrtk import surrogate, paritystate
import dmrgpy
print("dmrgpy from", dmrgpy.__file__, flush=True)
cases = [dict(J=0.6, t_b=t, Delta=0.1, L=3) for t in (1e-7, 1e-6, 1e-3, 1e-2)]
cases.append(dict(J=0.65, t_b=1e-6, Delta=0.1, L=3))
for D in cases:
    _, ed = paritystate.parity_ground_state(
        surrogate.surrogate_kondo_chain(2, **D), mode="ED")
    for v in ("python", 3):
        fc = surrogate.surrogate_kondo_chain(2, itensor_version=v, **D)
        fc.maxm, fc.nsweeps = 64, 20
        t0 = time.time()
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            _, info = paritystate.parity_ground_state(fc)
        de = max(info["sectors"][s] - ed["sectors"][s] for s in ed["sectors"])
        msg = [str(x.message)[:70] for x in w
               if "experimental" not in str(x.message)]
        print("J %.2f t_b %g %-6s: largest dE %.2e, parity %s (ED %s), "
              "%.1f s, warnings %s" % (D["J"], D["t_b"], v, de, info["parity"],
                                       ed["parity"], time.time() - t0, msg),
              flush=True)
F = dict(J=1.5, V=1.0, Delta=0.1, L=1, t_b=0.05)
ed = surrogate.sector_energies(surrogate.surrogate_kondo_chain(4, **F),
                               mode="ED")
fc = surrogate.surrogate_kondo_chain(4, itensor_version="python", **F)
fc.maxm, fc.nsweeps = 64, 20
t0 = time.time()
r = surrogate.sector_energies(fc)
print("four spins t_b 0.05 python: dE %s, %.1f s" % (
    {s: "%.1e" % (r["sectors"][s][0] - ed["sectors"][s][0])
     for s in ed["sectors"]}, time.time() - t0), flush=True)
```

```
dmrgpy from /l/ladovj1/night/gate2/src/dmrgpy/__init__.py
J 0.60 t_b 1e-07 python: largest dE 3.13e-14, parity even (ED even), 2.9 s, warnings []
J 0.60 t_b 1e-07 3     : largest dE 3.09e-14, parity even (ED even), 8.4 s, warnings []
J 0.60 t_b 1e-06 python: largest dE 2.61e-12, parity even (ED even), 2.9 s, warnings []
J 0.60 t_b 1e-06 3     : largest dE 1.30e-12, parity even (ED even), 11.9 s, warnings []
J 0.60 t_b 0.001 python: largest dE 3.68e-10, parity even (ED even), 4.3 s, warnings []
J 0.60 t_b 0.001 3     : largest dE 2.84e-11, parity even (ED even), 11.2 s, warnings []
J 0.60 t_b 0.01 python: largest dE 9.88e-12, parity even (ED even), 7.0 s, warnings []
J 0.60 t_b 0.01 3     : largest dE 6.21e-12, parity even (ED even), 12.3 s, warnings []
J 0.65 t_b 1e-06 python: largest dE 8.52e-12, parity even (ED even), 2.9 s, warnings []
J 0.65 t_b 1e-06 3     : largest dE 1.24e-12, parity even (ED even), 11.6 s, warnings []
four spins t_b 0.05 python: dE {0: '2.7e-13', 1: '6.3e-13'}, 4.3 s
```

## New leads

- **The abelian cut splits Zeeman pairs at T > 0** (lens `nrg-exact`,
  refuted as a finding). `_truncate` snaps its cut at 1e-8 max(ecut,
  omega), so on the shells where B lies between that snap and omega_n
  it keeps the down copy of a quasi-degenerate pair and drops the up
  copy. On a decoupled level at keep 200 this loses up to 99% of the
  minority occupation with depth (n_up/exact 0.5268 at B = 2e-9, 0.2061
  at 2e-10); keeping whole pairs where 1.5 B < omega/10 gives 0.9851
  and 0.9767, and a snap of 1.5 B on every shell ran out of memory where
  B is about omega_n. At keep 400 the ratio is 0.988 and at keep 2000
  0.998, and at Gamma > 0 it is part of the ordinary keep error, so it
  is not a wrong number at the defaults.

```
L1/L3. Gamma 0, U 1, B/T 4, Lambda 4, keep 200, n 70, z 0
  B 2e-03: n_up/exact 0.9859 (n_dn 0.982268), nshells 20 | with whole Zeeman pairs kept: n_up/exact 0.9859, nshells 20
  B 2e-07: n_up/exact 0.9708 (n_dn 0.982538), nshells 34 | with whole Zeeman pairs kept: n_up/exact 0.9760, nshells 34
  B 2e-09: n_up/exact 0.5268 (n_dn 0.990524), nshells 40 | with whole Zeeman pairs kept: n_up/exact 0.9851, nshells 40
  L2. shells of B = 2e-9 (unpatched): n, omega_n, kept, imb = sum 2Sz*kept; the same with whole pairs
     0 1.00e+00 kept    4 imb   +0 | kept    4 imb   +0
     3 2.56e-01 kept  208 imb   +0 | kept  208 imb   +0
     6 3.38e-02 kept  220 imb   +0 | kept  220 imb   +0
     9 4.23e-03 kept  200 imb  -40 | kept  208 imb   +0
    12 5.28e-04 kept  204 imb  -16 | kept  220 imb   +0
    15 6.60e-05 kept  200 imb  -40 | kept  208 imb   +0
    18 8.26e-06 kept  204 imb  -16 | kept  220 imb   +0
    21 1.03e-06 kept  200 imb  -40 | kept  288 imb   +0
    24 1.29e-07 kept  204 imb  -16 | kept  220 imb   +0
    27 1.61e-08 kept  200 imb  -40 | kept  200 imb  -40
    30 2.02e-09 kept  207 imb  -35 | kept  207 imb  -35
    33 2.52e-10 kept  220 imb -180 | kept  200 imb -112
    36 3.15e-11 kept  216 imb -216 | kept  216 imb -216
    39 3.94e-12 kept  208 imb -208 | kept  208 imb -208
  B 2e-10: n_up/exact 0.2061 (n_dn 0.996293), nshells 43 | with whole Zeeman pairs kept: n_up/exact 0.9767, nshells 43
F1. Gamma 0, B 2e-09, z 0.0, keep 400: n_up/exact 0.9881
F1. Gamma 0, B 2e-11, z 0.5, keep 400: n_up/exact 0.9906
F2. chain_poles JK -0.2, B 2e-9, T 5e-10, w<0 weights up/dn: keep 200 0.027307/0.141032; keep 400 0.027329/0.141010; keep 1600 0.027341/0.140999; keep 400 whole pairs 0.027329/0.141010
E3. Gamma 0, B 2e-09, z 0.0: keep 200 n_up/exact 0.5268; keep 2000 n_up/exact 0.9985;
E3. Gamma 0, B 2e-10, z 0.0: keep 200 n_up/exact 0.2061; keep 2000 n_up/exact 0.9984;
E3. Gamma 0, B 2e-11, z 0.5: keep 200 n_up/exact 0.0082; keep 2000 n_up/exact 0.9980;
E3. Gamma 0.01, B 2e-9, T 5e-10: keep 200 n_up 0.026862 M -0.473138; keep 2000 n_up 0.029234 M -0.470766;
```

- **A decoupled level at the defaults of `impurity_poles`** (Lambda 2,
  keep 2000) has 0.915 of the exact minority occupation at B/T = 4, at
  any depth (0.93 at keep 3000), and the whole-pair cut does not change
  it: a separate keep error of thermal FDM at Lambda 2, 1.5e-3 of the
  total weight.

```
Gamma 0, B 2e-06, T 5.0e-07, Lambda 2: n_up keep 2000 0.016464, keep 3000 0.016717, keep 2000 whole pairs 0.016464 (exact 0.017986) (87 s)
Gamma 0, B 2e-09, T 5.0e-10, Lambda 2: n_up keep 2000 0.016427, keep 3000 0.016749, keep 2000 whole pairs 0.016427 (exact 0.017986) (117 s)
Gamma 0.01, B 2e-09, T 5.0e-10, Lambda 2: n_up keep 2000 0.026201, keep 3000 0.026494, keep 2000 whole pairs 0.026201 (123 s)
```

- **A zero-field shell built with `flip=False`** goes to the abelian
  route without the flip average (0.016870 at Gamma = 0.01 for 0.5).
  That is the result before `865c8081`, and `impurity_poles(...,
  flip=False)` gives it with a warning; the builder could warn the same
  way.
- **The cold sector solve of a chain with a hidden charge** (known, see
  Scope) is still silent; the three options are in the morning report
  of the night.
- **The tail at keep 300 on the 7-site head is 0.04 to 0.08 of the peak
  off the exact route with `converged` True** (lens `nrg-mps`, the
  hunter's `r8`, on the head forced into Nf = nh + 2 of finding 5), the
  keep of the tail, outside the lens.
- **The exact-shell anchor of finding 5 is 0.003 to 0.010 of the peak
  off the exact diagonalization below omega_k0 on 6 to 9 Wilson sites**
  at 200 bins per decade; on 7 sites this is the mesh (4e-4 to 9e-4 at
  2000 bins), on the other sizes mesh and keep were not separated.
- **At n = 16 `channel_critical_coupling` still accepts a bracket with
  an end within 1e-3 of J1c(16)** (lens `post-frame`): [0.9599, 0.9999]
  J1c(16) passes and returns 0.9956 J1c(16), and an upper end 1e-4 to
  3e-3 above J1c(16) returns 0.9958 to 0.9987 J1c(16). At n = 40 every
  such bracket returns J1c(40) to 1e-6 or is refused. On n = 40 at
  T = 4e-6 the impurity entropy is 0.3492 at J1c(16) and 0.3263 and
  0.3213 at the two returned couplings, 0.020 and 0.025 below ln sqrt2,
  under the bar of 0.05 the hunter set before the run.
- **On the short heads of the tests (5 and 6 Wilson sites)
  `handover_change` reads 0.77 to 0.86 while the curve is 0.002 to 0.005
  off the exact route**: a false alarm that warns and names maxm, from
  the Schmidt rank at k0 + 1 that the right part of a short head limits.
  Measured after the record on the 7-site head in its ground sector
  (Nf = 8 at maxm 256, an exact head): the hand-over basis holds 203
  states at k0 = 1 and 202 at k0 = 2, of 1024 in that block, both below
  maxm. Below omega_k0/2 the tail at k0 = 1 is 0.0078 of the peak off the
  exact-shell route (the mesh) and the one at k0 = 2 is 0.186 off, so
  `handover_change` (0.185) reads the poor later hand-over and raising
  maxm changes nothing. The doublet head (Nf = 9) joins its flip image
  and holds 444 states at k0 = 2, 0.0082 off. At nh 8 and 9 the right
  heads pass (0.0045 at nh 9, the diagnosis of finding 5). Since abff9adf
  the warning names nh as well as maxm; `converged` stays False, since
  without a reference the route cannot tell which hand-over is the poor
  one.

```python
"""Lead of finding 5: on the dimer of the tests on 7 Wilson sites (9 sites,
maxm 256 is exact: 4^4 at the middle bond) the head in the lowest sector
Nf = 8 has handover_change 0.16 to 0.22 while its joined curve is within
0.008 of the exact-shell route. Hypothesis: the block at k0 = 1 (2 cluster
orbitals + Wilson sites 0, 1: 4^4 = 256 states) is whole, so the hand-over
at k0 is exact, and the one at k0 + 1 = 2 (4^5 = 1024 states) is cut to
the Schmidt space of the state (at most 256 states). Then handover_change
measures the cut of the later hand-over, not an error of the result at k0.
Here: the tail of each hand-over alone (tail_poles, as handover_change
reads it), at
k0 = 1 and 2, against the exact-shell route below omega_k0/2, with the size
of the hand-over basis and whether shell 0 of the tail was cut."""
import sys, time, warnings
sys.path.insert(0, "/l/ladovj1/night/gate2/tests")
import numpy as np
from dmrgpy import nrgclustermps as ncm, nrgspectral
from test_impurity_cluster_nrg import CLUSTERS, cluster_shell
from test_nrgclustermps import TD, hcluster, wilson

NH, MU, TIPS, k = 7, 0.3, {"o0": 0}, "o0_up"
model = CLUSTERS["dimer"]
eps, t = wilson(NH)
st = cluster_shell(model, [1.0, 0.0], TIPS, mu=MU)
st = nrgspectral.StartShell(st.E, st.F, st.ops, st.shift, anti=st.anti,
                            omega=0.5, info=st.info)
rr = nrgspectral.spectral_poles(st, eps, np.concatenate([[TD], t]),
                                keep=4000, T=0.0, bins_per_decade=2000)
fc = ncm.cluster_head_chain(hcluster(model), [1.0, 0.0], TD, eps, t, mu=MU,
                            itensor_version=3, maxm=256, nsweeps=10)
for nf in (8, 9):
    np.random.seed(0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        c, e0 = ncm.sector_state(fc, nf)
    print("Nf %d: E %.10f, bond dimensions %s" % (
        nf, e0, [int(x) for x in getattr(c, "head_bonds", [])] or "n/a"),
        flush=True)
    A, om = {}, {}
    for k0 in (1, 2):
        t0 = time.time()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = ncm.tail_poles(c, k0, TIPS, keep=2000)
        A[k0], om[k0] = r, r.omega_k0
        print("   k0 %d (%.0f s): chi %s, start shell cut %s, nkept[:3] %s, "
              "omega_k0 %.4g" % (k0, time.time() - t0, r.chi,
                                 bool(r.cut[0]), list(r.nkept[:3]),
                                 r.omega_k0), flush=True)
    lo = 0.5*min(om[1], om[2])
    x = np.logspace(np.log10(lo/64), np.log10(lo), 300)
    es = np.concatenate([-x[::-1], x])
    X = nrgspectral.curve(es, *rr.by_operator[k], b=ncm.CHECK_B)
    pk = np.max(np.abs(X))
    C = {k0: nrgspectral.curve(es, *A[k0].by_operator[k], b=ncm.CHECK_B)
         for k0 in (1, 2)}
    print("   below omega_k0/2, in units of the exact peak: tail k0=1 vs "
          "exact %.4f, tail k0=2 vs exact %.4f, k0=1 vs k0=2 %.4f"
          % (np.max(np.abs(C[1] - X))/pk, np.max(np.abs(C[2] - X))/pk,
             np.max(np.abs(C[1] - C[2]))/pk), flush=True)
```

```
Nf 8: E -2.6219892521, bond dimensions n/a
   k0 1 (1 s): chi 203, start shell cut False, nkept[:3] [np.int64(203), np.int64(812), np.int64(2000)], omega_k0 0.29
   k0 2 (1 s): chi 202, start shell cut False, nkept[:3] [np.int64(202), np.int64(808), np.int64(2002)], omega_k0 0.2769
   below omega_k0/2, in units of the exact peak: tail k0=1 vs exact 0.0078, tail k0=2 vs exact 0.1857, k0=1 vs k0=2 0.1850
Nf 9: E -2.6208285831, bond dimensions n/a
   k0 1 (1 s): chi 256, start shell cut False, nkept[:3] [np.int64(256), np.int64(1024), np.int64(2000)], omega_k0 0.29
   k0 2 (1 s): chi 444, start shell cut False, nkept[:3] [np.int64(444), np.int64(1776), np.int64(2000)], omega_k0 0.2769
   below omega_k0/2, in units of the exact peak: tail k0=1 vs exact 0.0078, tail k0=2 vs exact 0.0082, k0=1 vs k0=2 0.0010
```

The warning with its new text on the same head:

```python
"""The hand-over warning on the right 7-site head (Nf = 8) of k0_whole.py,
read once with its new text."""
import sys, warnings
sys.path.insert(0, "/l/ladovj1/night/gate2/tests")
import numpy as np
from dmrgpy import nrgclustermps as ncm
from test_impurity_cluster_nrg import CLUSTERS
from test_nrgclustermps import TD, hcluster, wilson

eps, t = wilson(7)
fc = ncm.cluster_head_chain(hcluster(CLUSTERS["dimer"]), [1.0, 0.0], TD, eps,
                            t, mu=0.3, itensor_version=3, maxm=256, nsweeps=10)
np.random.seed(0)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    c, e0 = ncm.sector_state(fc, 8)
with warnings.catch_warnings(record=True) as wl:
    warnings.simplefilter("always")
    r, info = ncm.head_tail_poles(c, 1, {"o0": 0}, keep=2000, Lambda=2.0,
                                  info=True)
for w in wl:
    if "Experimental" not in type(w.message).__name__:
        print(type(w.message).__name__ + ":", w.message)
print("converged", info["converged"], "handover_change %.4f"
      % info["handover_change"]["max"])
```

```
RuntimeWarning: head_tail_poles: below omega_k0/2 the tail curve of o0_up changes by 0.216 of the peak between the hand-over at k0=1 and at k0=2 (handover_change, provisional bound 0.05); raise maxm (maxm=256), since a later hand-over needs a larger basis, or add Wilson sites to the head (nh=7) when the cut at k0=2 sits close to its end, where the few sites after it cap the hand-over basis below maxm
converged False handover_change 0.2160
```

## Ruled out

- `python-solve`: the block route against sector ED on ten models
  (Heisenberg at Sz 0 and 4, XXZ with D on spin 1, spin 2, mixed 1/2-1,
  1/r^2 XXZ, Hubbard with and without flux, t-V with flux and
  next-neighbour terms, Bose-Hubbard), three draws each, |dE| at most
  1.1e-11. The guard `extra_charge` on ten models built to fool it found
  every hidden charge (S^z at fixed Nf, Nf at fixed S^z, 2S^z mod 4,
  a parity per site, two halves linked by S^z S^z, pair hopping) and
  took the block route where there was none, all within 4e-12 of sector
  ED, and its cache followed `set_hamiltonian`. The block route passes
  no shift to Davidson, harmless up to C/S = 3700. The degenerate cut
  costs nothing on free fermions. The Lanczos first sweep fires only on
  a fresh start, and it lowers the misses (Hubbard, U = 4, n = 6: 3 of
  100 against 43 of 100 with Davidson). Excited states and the frozen
  spins in a sector: no miss in 100 and 300 draws.
- `nrg-exact`: the member layout of `member_spectrum` on S = 3/2 and
  S = 2 multiplets (8.2e-15 of the peak); auto against abelian on a U = 0
  dimer, a cut window and `stop_tol` (2.4e-14); a field above the
  tolerance falls back; the two-bath refusals of `impurity_didv`; the
  T = 0 carry on two baths (3.3e-16 of the largest weight); a bad
  bracket on a long chain raises.

- `nrg-mps`: the padded TASK kernels against the unpadded ones and
  NumPy (bonds 40 and 39 padded to 48, no stop at nkry 8), 2.2e-14 and
  3.3e-14 of the peak (`r5_misc.py`, part (a), above); an error of the
  float32 cast of H that the far band cannot see (a constant exact in
  float32 and one 0.49 ulp off, at -500 and -5000: the estimate stayed
  2.4 to 3.1 times the change); a zero width in the check (guarded, and
  above 0 on the cluster route by construction); a leak of the setting
  into the TASK of a chain or of the Kondo route (their tangent spaces
  take the default, read); `finish_task` with other settings (it takes
  none, read); the warm half head starts from its own head in its own
  sector on both backends (read); the refusals and the readers of
  `join_factor` (NaN, inf, 0, negative, bool and together with
  `w_join=` refused; the T warning, the TASK window, the cache key and
  the band of `tail_against_task` read the factored join).

- `post-frame`: three spins with J12 != 0 against sector ED (within
  1.2e-12, but v3 5.1e-6 at J12 = 1e-3 with the unconverged warning,
  documented); the `PARITY_SCAN_MAX` edge at four spins (worst 3.1e-8,
  no warnings); the split route in a field B = 0.02 on two and three
  spins over every 2Sz (7.3e-15); the plain solve of the free-spin dimer
  that `parity="auto"` starts from (0 of 18 draws off); the
  `SPLIT_TRIES` RuntimeError, never reached; the readers of
  `fc.penalized` (12f23e2a); the other sector routes on a surrogate
  chain; the field record of `0a91f79c` against every shell builder
  (a hand-made shell records nothing and falls back, by design); the
  shared bath, read only (the interleaved step with a w-dependent F was
  not run).
