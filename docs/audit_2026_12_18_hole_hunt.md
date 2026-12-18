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

### Lens `nrg-mps`: six candidates under review

The hunter of this lens returned six candidates, which are with their
reviewer while this record is written: the inline TASK cache of a
cluster head keyed without the precision of `set_task_precision`, the
verdict of the single-precision check missing from `info` and
`converged`, `join_factor=0.5` 0.143 of the peak off the exact-shell
route on a 7-site head with every certificate passing, `TAIL_TASK_BAND`
missing from `_FINISH_CONSTANTS`, `set_task_precision` reaching the spin
route, and `handover_change` not following `join_factor`. They enter
this record with their repros once reviewed.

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
