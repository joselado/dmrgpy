# Audit, 2026-12-18: three-lens hole hunt over the work of the night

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
briefed to refute it. Refuted candidates are not reproduced here.

This file is the evidence, not a task list. Each finding keeps its repro
and gains a **Status** line. The outputs below are the outputs that ran,
with the job lines of the queue left out.

## The three lenses

| Lens | Brief |
|---|---|
| `python-solve` | the block-sparse sector solve and its guard, `START_MAXM`, the degenerate cut, the Lanczos first sweep, `check_frozen_charge` |
| `nrg-exact` | `nrgsu2`, the T = 0 carry, the interleaved NRG and the two-bath route, the SU(2) dispatch of `impurity_poles` and `impurity_didv` |
| `nrg-mps` | the warm half head, the TASK kernels and their padding, float32 TASK and its check, `join_factor`, `task="defer"` |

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

with at most three such processes at once across the agents.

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

### 5. `join_factor=0.5` on the exact dimer heads of 7 and 9 Wilson sites is 0.143 and 0.062 of the peak off the exact route with `converged` True, against 0.007 and 0.010 at the default join

`calibration` &middot; severity **MEDIUM** (LOW defensible) &middot; CONFIRMED, NARROWED &middot; lens `nrg-mps`

**Status**: WARNED in cb4fa940. `head_tail_poles` warns for `join_factor`
below 1 that TASK takes the energies from that scale up where no
certificate compares it with the tail. The README of
`docs/new_methods/impurity_cluster_nrg/` gives the five dimer heads
next to its own four. Whether a lowered join should count
`tail_against_task` in `converged`, and the default join itself, are
picks for the author (a bound on `tail_against_task` would fail the
default join: it reads 0.26 for an error of 0.007 on 7 sites). No
number moves. Not pinned by a test.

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
exact route, below the default join (finding 5, the hunter's
`r10`). No number moves.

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
- **TASK on the exact 7-site dimer head is about half the peak off the
  exact route below omega_k0/2** (lens `nrg-mps`, finding 5), with its
  Krylov stop passed and no missing weight; on 9 sites 0.11 to 0.25, on
  8 sites 0.005 to 0.010. The default join hides it, since the tail
  carries those energies. The cause was not looked for.
- **The tail at keep 300 on the 7-site head is 0.04 to 0.08 of the peak
  off the exact route with `converged` True** (lens `nrg-mps`, the
  hunter's `r8`), the keep of the tail, outside the lens.
- **On the short heads of the tests (5 and 6 Wilson sites)
  `handover_change` reads 0.77 to 0.86 while the curve is 0.002 to 0.005
  off the exact route**: a false alarm that warns and names maxm, from
  the Schmidt rank at k0 + 1 that the right part of a short head limits.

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
