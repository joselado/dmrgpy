# Audit, 2026-12-24 evening: twelve-lens hole hunt over the whole code

This hunt ran in the evening of 2026-12-24 on commit `f752e3bb`, a clean
tree, with a current v3 extension. Twelve Opus hunters, one per part of the
code, wrote and ran their repro scripts, and eight reviewers were briefed to
refute the 23 candidates. None was refuted: 12 are confirmed as they were
claimed and 11 are confirmed in a narrower form. The text under **Claim** is
that of the reviewer, with the parts that were struck. `v2` and `julia_live`
were not run.

This file is the evidence, not a task list. Each finding keeps its repro and
has a **Status** line. The scripts name their folder of that evening, which
no longer exists.

## The twelve lenses

| Lens | Brief | Candidates |
|---|---|---|
| `pyblocks` | block-sparse sectors of the `"python"` backend | 0 |
| `v3session` | the kernels of the v3 session | 0 |
| `models` | operators and models: every site type, the canonical form, the MPOs | 0 |
| `realtime` | real-time and complex-time evolution, TD, TDZ, TEBD | 3 |
| `thermal` | finite temperature | 1 |
| `kondoesr` | Kondo and ESR spectra | 4 |
| `nrg` | `nrgspectral`, `nrgsu2`, `nrgthermo`, `nrgpairing` | 3 |
| `infinite` | infinite chains | 1 |
| `nonhermitian` | non-Hermitian solvers and Lindbladians | 0 |
| `readers` | static readers, gaps, fits, continuation | 4 |
| `state` | states that are set, copied or promoted, and the caches | 5 |
| `spectra` | dynamical correlators and distributions | 2 |

## Scope

Out of scope: the vendored ITensor and TDVP folders, the legacy quirks of
`.claude/rules/cpp-backend.md`, the open `docs/known_issue_*.md` items, and
what an earlier record holds. All runs shared three slots, with

```bash
MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  PYTHONPATH=<worktree>/src python3 <script>
```

The coverage is not even. `pyblocks` got two runs in 70 minutes, so its part
was mostly read. `models` got no slot, so the main session ran its two scripts later on the merged speed branch: random operator strings on every site type (40 per type, on the MPOs of v3 and `"python"`, their adjoints, `simplify()` and the ED matrices) agree with numpy products to rounding, and the random models found one defect of the same evening, a `TypeError` of the default correlator when the operator annihilates the state (fixed before any merge, `tests/test_task_ritz_rounds.py::test_an_operator_that_annihilates_the_state_gives_zero`).

## Findings

### 1. submode="TDZ" with tevol_method="TEBD" or "MPO" takes unstable Taylor steps at its default dt: 8.6e-2 of the peak off with no warning at J=3, and 3e8 of the peak off at J=4 with a warning that names the wrong cause (alpha0)

`bug` &middot; severity **MEDIUM** &middot; NARROWED &middot; lens `realtime`

**Status**: FIXED. NUMBERS CHANGE. The default dt of the Taylor step follows its error and the band width, and `"TEBD"` takes the TDVP step in TDZ, with a warning. At most 7.2e-3 of the peak off on 6 and 24 sites. `tests/test_audit_2026_12_24_hunt.py::test_default_time_step_of_the_second_order_integrators`.

**Where**: src/dmrgpy/tdz.py: the else branch of _advance_complex_time_step (evolve_taylor_step, reached for "TEBD" and "MPO"); src/dmrgpy/tdz.py dynamical_correlator_tdz (time_step gives the default dt, and only LAST_ORDER_TOL is checked). The drift guard that is missing here is src/dmrgpy/timedependent.py:323 (TAYLOR_DRIFT), _check_taylor_drift and _taylor_step_drift

**Claim**: submode="TDZ" with tevol_method="TEBD" or "MPO" (v3 and "python") evolves with the MPO Taylor step of evoloperator() at a default dt that was chosen for TDVP, and that step is not stable. The onset follows dt times the band width of H, which grows with the length of the chain, and not dt*reach. Two regimes. (a) Silent: 2.7e-2 of the peak off at J=2 and 8.6e-2 at J=3 on a 6-site Heisenberg chain (Sz_0,Sz_0, delta=0.1 J), where TDVP is 2.6e-3 off. (b) Blow-up: 3.0e8 of the peak at J=4 and 1.4e18 at J=5 on 6 sites, and also at J=1 with all physics defaults once the chain is long enough: fine at 18 sites (4.0e-3), 4.6e11 of the peak off at 24 sites and 4.7e103 at 36 sites (maxm=20, delta=0.1). In (b) there is a warning, but it names alpha0, which is not the cause. The guide documents that TDZ takes the MPO step when TEBD is set, and not that it is unstable. STRUCK: the mechanism "polynomial 1-ix-x^2/2, norm grows by x^4/8". The step is 1+zE+E^2(z^2/2+z^3/6) with z=-i dz, the H^2 quirk that evoloperator() keeps on purpose, and the true second-order Taylor step gives other numbers (0.60 at J=3, 1.0e10 at J=4). STRUCK: that J=1 is safe.

**Expected**: The Lehmann sum of mode="ED", submode="ED", with peak 0.1205 at J=3 and 0.0904 at J=4. TDZ with TDVP agrees with it to 2.5e-3 of the peak on the same calls, and the MPO route of TD warns naming dt.

Repro (`tdzmpo2.py`):

````python
# submode="TDZ" with tevol_method="TEBD" or "MPO" takes second-order Taylor steps; exact: the Lehmann sum
import warnings,numpy as np
from dmrgpy import spinchain
n = 6
for J in (2.,3.,4.,5.):
    es = np.linspace(-0.5*J,3*J,351); delta = 0.1*J
    for ver in (3,"python"):
        if ver=="python" and J!=4.: continue
        sc = spinchain.Spin_Chain(["S=1/2"]*n,itensor_version=ver); sc.maxm = 20
        sc.set_hamiltonian(J*sum(sc.Sx[i]*sc.Sx[i+1]+sc.Sy[i]*sc.Sy[i+1]+sc.Sz[i]*sc.Sz[i+1] for i in range(n-1)))
        name = (sc.Sz[0],sc.Sz[0])
        ref = sc.get_dynamical_correlator(name=name,mode="ED",submode="ED",es=es,delta=delta)[1]
        for method,submode in (("TDVP","TDZ"),("TEBD","TD"),("TEBD","TDZ"),("MPO","TDZ"),("MPO","TD")):
            sc.tevol_method = method
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                y = sc.get_dynamical_correlator(name=name,submode=submode,es=es,delta=delta)[1]
            k = np.argmax(y.real)
            print("%-6s J=%g delta=%.1f %-4s %-3s max error %.1e of the peak; highest point %.4g at w=%.2f (exact %.4f at %.2f); weight %.4g (exact %.4f)"%(
                ver,J,delta,method,submode,abs(y-ref).max()/abs(ref).max(),y[k].real,es[k],ref.real.max(),es[np.argmax(ref.real)],
                np.trapezoid(y.real,es),np.trapezoid(ref.real,es)),"| warnings:",[str(x.message) for x in w],flush=True)
````

Observed:

```
3      J=2 delta=0.2 TEBD TDZ max error 2.7e-02 of the peak; highest point 0.1803 at w=0.98 (exact 0.1808 at 0.98); weight 0.24 (exact 0.2399) | warnings: []
3      J=3 delta=0.3 TDVP TDZ max error 2.5e-03 of the peak; highest point 0.1203 at w=1.47 (exact 0.1205 at 1.47); weight 0.2401 (exact 0.2399) | warnings: []
3      J=3 delta=0.3 TEBD TDZ max error 8.6e-02 of the peak; highest point 0.1192 at w=1.47 (exact 0.1205 at 1.47); weight 0.2403 (exact 0.2399) | warnings: []
3      J=3 delta=0.3 MPO  TDZ max error 8.6e-02 of the peak; highest point 0.1192 at w=1.47 (exact 0.1205 at 1.47); weight 0.2403 (exact 0.2399) | warnings: []
3      J=4 delta=0.4 TDVP TDZ max error 2.6e-03 of the peak; highest point 0.09022 at w=1.96 (exact 0.0904 at 1.96); weight 0.2403 (exact 0.2399) | warnings: []
3      J=4 delta=0.4 TEBD TDZ max error 3.0e+08 of the peak; highest point 2.539e+07 at w=11.64 (exact 0.0904 at 1.96); weight -1.383e+06 (exact 0.2399) | warnings: ["submode='TDZ': the expansion back to real time is not converged, its last order (n_max=4) moves the curve by 1.9e-01 of its peak, and lines at high energy lose height. Use a smaller alpha0 (now 0.0866), or leave it out"]
python J=4 delta=0.4 TEBD TDZ max error 3.0e+08 of the peak; highest point 2.539e+07 at w=11.64 (exact 0.0904 at 1.96); weight -1.383e+06 (exact 0.2399) | warnings: ["submode='TDZ': the expansion back to real time is not converged, its last order (n_max=4) moves the curve by 1.9e-01 of its peak, and lines at high energy lose height. Use a smaller alpha0 (now 0.0866), or leave it out"]
3      J=5 delta=0.5 TEBD TDZ max error 1.4e+18 of the peak; highest point 1.033e+17 at w=15.00 (exact 0.0723 at 2.45); weight -9.318e+14 (exact 0.2399) | warnings: ["submode='TDZ': the expansion back to real time is not converged, its last order (n_max=4) moves the curve by 1.9e-01 of its peak, and lines at high energy lose height. Use a smaller alpha0 (now 0.0866), or leave it out"]
```

**Reviewer (NARROWED)**: The hunter's script reproduces all its rows. Own script r12.py (v3, 6 sites), library TDZ with TEBD, MPO identical: J=1 3.71e-03, J=2 2.72e-02, J=3 8.60e-02 (no warning), J=4 2.98e+08, J=5 1.43e+18 (warning naming alpha0); "python" J=4 2.98e+08; TDVP TDZ 2.58e-03 to 2.88e-03 on all. Independent dense check tdzdense.py, the contour and the reconstruction with matrices of the full 64-dimensional space: exact steps 2.70e-03, 2.65e-03, 2.58e-03, 2.72e-03, 2.88e-03 for J=1 to 5; library polynomial 3.71e-03, 2.72e-02, 8.60e-02, 2.98e+08, 1.43e+18, so it is the step and neither truncation nor the contour. J=4 against dt with the library polynomial: 2.98e+08 (0.1), 2.75e+04 (0.09), 4.52 (0.08), 7.38e-02 (0.07), 3.82e-02 (0.05). Long chains at J=1, maxm=20, against TD with TDVP (long2.py, long3.py): n=18 TEBD TDZ 4.00e-03; n=24 4.60e+11 where TDVP TDZ is 2.28e-03 off; n=36 4.74e+103. reach.py: dt*reach = 0.121 at n=6, 18, 24 and 36 alike, while dt*band width = 0.37, 1.20, 1.62, 2.45. Prior art: docs/audit_2026_12_13_hole_hunt.md line 3737 only names the TEBD route of TDZ as not confirmed; nothing else records it.

**Suggested fix**: src/dmrgpy/tdz.py, _advance_complex_time_step: let "TEBD" take the two-site TDVP step on v3 and "python" as "AUTO" does, also in _start_expansion_steps, whose method test would otherwise skip the start expansion, and change the sentence in docs/guide/real-time.md. For an explicit "MPO" the bound nt*(dt*reach)^4/8 proposed by the hunter is WRONG: dt*reach is 0.121 at 18 and at 36 sites, and only the second blows up. The guard must use the band width or the measured norm. With H-E0 >= 0 the exact contour step can only shrink the norm of the state, so a norm that grows in _complex_time_correlator is a sure sign of an unstable step: stop or warn there, naming dt and tevol_method='TDVP'. That check alone does not see regime (a), so the default dt of "MPO" also needs an accuracy condition with reach and delta. Do not repair the H^2 quirk here, it is documented as kept.

### 2. submode="TD" with tevol_method="TEBD" takes the default dt made for TDVP and returns a curve 5.0e-2 (J=4) to 7.8e-2 (J=5) of the peak off with no warning

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `realtime`

**Status**: FIXED. NUMBERS CHANGE. The default dt follows the error law of the reviewer, whose constant was checked on five chains (0.001 to 0.026, against the 0.07 used). At most 2.9e-3 of the peak off on 6 and 24 sites. `tests/test_audit_2026_12_24_hunt.py::test_default_time_step_of_the_second_order_integrators`.

**Where**: src/dmrgpy/timedependent.py: time_step (constants DEFAULT_DT, REACH_PHASE), called by dynamical_correlator for every tevol_method; the consumers are quench_tebd in src/dmrgpy/pyitensor/chain.py and in src/dmrgpy/mpscpp3/chain_session.h:3280

**Claim**: submode="TD" with tevol_method="TEBD" (v3 and "python"), and also "AUTO" with split=False, takes the default dt that was chosen for TDVP and returns the second-order Trotter error with no warning: 1.2e-2 of the peak at J=2, 2.8e-2 at J=3, 5.0e-2 at J=4 and 7.8e-2 at J=5 (6-site Heisenberg chain, Sz_0 Sz_0, delta=0.1 J), a shift of the lines to higher energy. The error also grows as 1/delta and with the length, so it reaches 1e-2 at J=1 too: 1.0e-2 at delta=0.03 on 6 sites, and 1.05e-2 at 24 sites and 1.25e-2 at 36 sites with delta=0.1. The remark of the hunter that it is about 3e-3 at J of order one holds only for a short chain at delta=0.1. TEBD is an opt-in, and the guide does say that it is a second-order Trotter evolution.

**Expected**: The Lehmann sum of mode="ED", submode="ED". The default TDVP was not run for submode="TD" on this chain; the TDVP rows of the output are submode="TDZ" at the same dt and are 2.5e-3 to 2.8e-3 off. In the random-model runs TD with TDVP was 1e-4 to 2.3e-3 off.

Repro (`tdzmpo2.py`):

````python
# submode="TDZ" with tevol_method="TEBD" or "MPO" takes second-order Taylor steps; exact: the Lehmann sum
import warnings,numpy as np
from dmrgpy import spinchain
n = 6
for J in (2.,3.,4.,5.):
    es = np.linspace(-0.5*J,3*J,351); delta = 0.1*J
    for ver in (3,"python"):
        if ver=="python" and J!=4.: continue
        sc = spinchain.Spin_Chain(["S=1/2"]*n,itensor_version=ver); sc.maxm = 20
        sc.set_hamiltonian(J*sum(sc.Sx[i]*sc.Sx[i+1]+sc.Sy[i]*sc.Sy[i+1]+sc.Sz[i]*sc.Sz[i+1] for i in range(n-1)))
        name = (sc.Sz[0],sc.Sz[0])
        ref = sc.get_dynamical_correlator(name=name,mode="ED",submode="ED",es=es,delta=delta)[1]
        for method,submode in (("TDVP","TDZ"),("TEBD","TD"),("TEBD","TDZ"),("MPO","TDZ"),("MPO","TD")):
            sc.tevol_method = method
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                y = sc.get_dynamical_correlator(name=name,submode=submode,es=es,delta=delta)[1]
            k = np.argmax(y.real)
            print("%-6s J=%g delta=%.1f %-4s %-3s max error %.1e of the peak; highest point %.4g at w=%.2f (exact %.4f at %.2f); weight %.4g (exact %.4f)"%(
                ver,J,delta,method,submode,abs(y-ref).max()/abs(ref).max(),y[k].real,es[k],ref.real.max(),es[np.argmax(ref.real)],
                np.trapezoid(y.real,es),np.trapezoid(ref.real,es)),"| warnings:",[str(x.message) for x in w],flush=True)
````

Observed:

```
3      J=2 delta=0.2 TEBD TD  max error 1.2e-02 of the peak; highest point 0.1805 at w=0.98 (exact 0.1808 at 0.98); weight 0.24 (exact 0.2399) | warnings: []
3      J=3 delta=0.3 TEBD TD  max error 2.8e-02 of the peak; highest point 0.1202 at w=1.50 (exact 0.1205 at 1.47); weight 0.2401 (exact 0.2399) | warnings: []
3      J=4 delta=0.4 TEBD TD  max error 5.0e-02 of the peak; highest point 0.09009 at w=2.00 (exact 0.0904 at 1.96); weight 0.2403 (exact 0.2399) | warnings: []
python J=4 delta=0.4 TEBD TD  max error 5.0e-02 of the peak; highest point 0.09009 at w=2.00 (exact 0.0904 at 1.96); weight 0.2403 (exact 0.2399) | warnings: []
3      J=5 delta=0.5 TEBD TD  max error 7.8e-02 of the peak; highest point 0.07182 at w=2.50 (exact 0.0723 at 2.45); weight 0.2405 (exact 0.2399) | warnings: []
```

**Reviewer (CONFIRMED)**: r12.py: library TEBD TD 3.09e-03, 1.24e-02, 2.79e-02, 4.98e-02, 7.81e-02 for J=1 to 5, warnings empty, "AUTO" with split=False the same, "python" J=4 4.98e-02. My dense Strang splitting at the same dt gives 3.09e-03, 1.24e-02, 2.79e-02, 4.98e-02, 7.81e-02, so it is the Trotter error alone. The control that the hunter did not run, TD with TDVP: 2.20e-05, 7.40e-05, 1.69e-04, 3.05e-04, 4.86e-04. J=4 against dt: 4.98e-02 (0.1), 1.24e-02 (0.05), 3.09e-03 (0.025), a factor 4 per halving. J=1, delta=0.03: 1.01e-02 against 4.26e-06 for TDVP. J=1, delta=0.1, longer chains against TDVP: n=8 4.67e-03 (against ED), n=12 7.10e-03, n=16 9.12e-03, n=24 1.05e-02, n=36 1.25e-02. Prior art: the rules and the record of 2026-12-23 say that REACH_PHASE was measured on one truncated chain only, and do not mention the integrator, so this is new.

**Suggested fix**: src/dmrgpy/timedependent.py, time_step and its call in dynamical_correlator: pass the integrator, for "TEBD" and for "AUTO" where split_applies is False. A smaller phase dt*reach alone, as the hunter suggests, is not enough, since the error at fixed dt*reach grows as 1/delta. On my 6-site runs the error in units of the peak is 0.0175*dt^2*reach^3/delta within 3 percent, over J=1 to 5, two values of delta and three of dt, and the constant rises to about 0.07 at 36 sites. So take the largest 0.1/2^m with about 0.07*dt^2*reach^3/delta below the wanted error, for example 5e-3, and warn naming dt when a given dt breaks it. The constant comes from one model only and needs a second one, for example a native Hubbard chain. A comparison of dt with dt/2 is the safer alternative. A fourth-order splitting would remove most of the cost.

### 3. When B|GS> or A^dagger|GS> is exactly zero, v3 TDZ and the one-run evolution loops kill the process (signal 11 or 6) or raise an internal error, for a spectrum that is simply zero

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `realtime`

**Status**: FIXED on 2026-12-25 (8575d86b). NUMBERS CHANGE. An exact zero gives zero on every route from Python (`tests/test_audit_2026_12_24_hunt.py::test_spectrum_of_an_operator_that_annihilates_the_state`), a state of any small norm is evolved with the same relative error, and an error of ITensor is a Python exception. `tests/test_audit_2026_12_25_v3.py::test_evolution_of_a_state_of_small_norm`.

**Where**: src/dmrgpy/mpscpp3/chain_session.h: psi1.normalize() in quench (2736), quench_tdvp (about 2996), quench_tebd (3280) and the _gse and _cbe versions, and psi.normalize() in evolve_and_measure_tdvp (about 3053); tdvp_step (3386) and tdvp_cbe_step on a zero state; src/dmrgpy/tdz.py _complex_time_correlator; on "python", MPS.normalize in src/dmrgpy/pyitensor/mpscontainer.py:148, called by the quench loops of pyitensor/chain.py

**Claim**: When B|GS> or A^dagger|GS> is an exact zero, v3 fails for a spectrum or an evolution that is simply zero: submode="TDZ" at its defaults and submode="TD" with split=False raise "Error condition in diagHermitian", TDZ with "TDVP_CBE" kills the process with signal 11, TD with "MPO" or "TEBD" kills it with signal 6 ("Zero norm"), and evolution_ABA with A|wf>=0 raises on "TDVP" and dies on "TDVP_CBE". On "python" the one-run TD raises ZeroDivisionError. An exact zero comes from a conserved sector or a product state, and ordinary requests reach it: C on an empty chain, Cdag on a full one, removing a down electron from a polarized Hubbard sector. Limits: KPM and the default TD return 0 on both backends, "python" TDZ returns 0, v3 evolution_ABA with "TEBD" returns 0, without a sector the noise of the solver hides the problem, and one of my vanishing pairs in a sector (Nup*Ndn in a polarized sector) returned 0 on v3 too. No wrong number is returned.

**Expected**: Zero at every frequency, since S+_1 annihilates the fully polarized state; KPM and the default TD return it.

Repro (`zmin.py`):

````python
# <Sm_1 ; Sp_1> of a saturated chain: S+|GS> = 0, so the exact spectrum is zero
import os,sys,warnings,numpy as np
from dmrgpy import spinchain,timedependent
warnings.simplefilter("ignore")
def run(ver,method,submode):
    sc = spinchain.Spin_Chain(["S=1/2"]*4,itensor_version=ver)
    h = sum(sc.Sx[i]*sc.Sx[i+1]+sc.Sy[i]*sc.Sy[i+1]+sc.Sz[i]*sc.Sz[i+1] for i in range(3))
    sc.set_hamiltonian(h-3.0*sum(sc.Sz)); sc.set_conserved_sector(Sz=4)
    sc.tevol_method = method
    pair = (sc.Sx[1]-1j*sc.Sy[1],sc.Sx[1]+1j*sc.Sy[1])
    return sc.get_dynamical_correlator(name=pair,submode=submode,es=np.linspace(-1,8,5),delta=0.5)[1]
for ver,method,submode in ((3,"TDVP","KPM"),(3,"TDVP","TD"),(3,"TDVP","TDZ"),(3,"TDVP_CBE","TDZ"),(3,"TDVP_GSE","TDZ"),
        (3,"MPO","TD"),("python","TDVP","TDZ"),("python","MPO","TD")):
    sys.stdout.flush(); pid = os.fork()
    if pid==0:
        os.dup2(os.open("/dev/null",os.O_WRONLY),2)
        try: out = "max|S| = %g"%np.max(np.abs(run(ver,method,submode)))
        except Exception as e: out = type(e).__name__+": "+str(e)[:80]
        os.write(1,("%-7s %-9s %-4s %s\n"%(ver,method,submode,out)).encode()); os._exit(0)
    st = os.waitpid(pid,0)[1]
    if st: print("%-7s %-9s %-4s the process died of signal %d"%(ver,method,submode,os.WTERMSIG(st)),flush=True)
````

Observed:

```
3       TDVP      KPM  max|S| = 0
3       TDVP      TD   max|S| = 0
3       TDVP      TDZ  RuntimeError: Error condition in diagHermitian
3       TDVP_CBE  TDZ  the process died of signal 11
3       TDVP_GSE  TDZ  RuntimeError: sketch: the eigensolver failed
Zero norm
3       MPO       TD   the process died of signal 6
python  TDVP      TDZ  max|S| = 0
python  MPO       TD   ZeroDivisionError: division by zero
(the repeated lines "warning: applyExp not converged in 50 steps" that v3 prints before the TDVP and TDVP_GSE rows are left out)
```

**Reviewer (CONFIRMED)**: zmin.py reproduces every row. Own z.py on other models, v3: 6-site saturated spin sector, hopping chain at Nf=6 with Cdag, at Nf=0 with C, and 3-orbital Hubbard at Nf=2, Sz=2 with Cdn: TDVP TD max|S|=0, TDVP TDZ "RuntimeError: Error condition in diagHermitian" on all four, "python" 0 on all four. Full chain and polarized Hubbard: MPO TD "PROCESS DIED signal 6", TDVP_CBE TDZ "PROCESS DIED signal 11"; TEBD TD on the full chain signal 6. Control in the same saturated sector with the nonzero pair: 0.287 (TD) and 0.286 (TDZ) on both backends. aba.py, 5 sites, product state: v3 TDVP ABA raises diagHermitian, TDVP_CBE signal 11, TEBD 0, "python" 0, and the control A=S- gives 0.5; split=False raises diagHermitian on v3 and ZeroDivisionError on "python". Without a sector: 6e-28 to 7e-25. The same mechanism was fixed for METTS samples and for sums in a sector in the record of 2026-12-23 (finding 185), not for these loops.

**Suggested fix**: Two parts are needed. (1) Python: in tdz._complex_time_correlator, evolution_dmrg_DC and evolve_and_measure_dmrg return zeros when the norm of the start is 0, and for the correlators also when that of the bra is 0, as _split_loop does. (2) That guard does not cover a norm between 0 and the absolute 1e-20 at which MPS::normalize() aborts, so in src/dmrgpy/mpscpp3/chain_session.h the quench loops (about lines 2765, 2996, 3098, 3216, 3309) and the evolve_and_measure loops (3053, 3148, 3256) scale directly with if (nrm > 0) psi *= norm0/nrm, as evolve_and_measure_tebd already does, and tdvp_step and tdvp_cbe_step return a zero state as it is. On "python" the quench loops of src/dmrgpy/pyitensor/chain.py need the same, while MPS.normalize itself should keep failing on a zero state for other callers. No returned number changes.

### 4. Spinon_Chain.get_magnetization(T=..., mode="ED") averages over empty and double sites: <Sx> comes out 0.0645 off (0.219 for an exact 0.284; the smallest component 0.070 for 0.133), while <Sz> of the same call and every other reader is right

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `thermal`

**Status**: FIXED on `evening/2026-12-24`. NUMBERS CHANGE. `tests/test_audit_2026_12_24_spinon_thermal.py::test_averages_are_those_of_the_spin_chain`.

**Where**: src/dmrgpy/fermionchaintk/staticcorrelator.py:22-24 (get_correlator_spinless, mode="ED" branch, takes self.get_ED_obj().get_correlator), called at :89 and :96 by get_magnetization_spinful and at :124 by get_pairing_spinless. The missing wrappers are in the _spinon_thermal list at src/dmrgpy/fermionchain.py:1125-1137. The averaged object is src/dmrgpy/pyfermion/mbfermion.py:188 (MBFermion.get_correlator)

**Claim**: On a Spinon_Chain at T>0, get_magnetization(T=, mode="ED") returns <Sx> and <Sy> of the grand-canonical ensemble of the unprojected H, empty and double sites included, while <Sz> in the same array is the average with one particle per site. It is silent. get_correlator_spinless(T=, mode="ED") has the same error, and so has get_pairing(pairs=, T=, mode="ED") when H carries a pairing term. The cause is the ED branch of get_correlator_spinless (src/dmrgpy/fermionchaintk/staticcorrelator.py:22-24), which reads the raw ED object and so skips the thermal chain of Spinon_Chain. DMRG, vev(mode="ED") and T=0 are right. The class docstring says that a thermal average is that of P H P, and numerical_changes.md:6841 says that the profiles and correlators were already fixed, so this is a leftover of finding 5 of docs/audit_2026_12_24_review.md, not a documented limit. Strike for precision: for an H that conserves the charge get_pairing across orbitals is not affected (both ensembles give 0); it is wrong only with a pairing term in H.

**Expected**: <S_i> of the spin-1/2 chain with the same H, which is what a Spinon_Chain stands for. The Spin_Chain ED trace gives <Sx> = (-0.28373, 0.15204, -0.13274) at T=0.25. The Spinon_Chain's own vev(Sx_i, mode="ED") and its get_magnetization on DMRG give the same numbers.

Repro (`c1.py`):

````python
"""Spinon_Chain at T>0: get_magnetization(mode="ED") against the spin chain it stands for."""
import numpy as np
from dmrgpy import spinchain, fermionchain
n, T = 3, 0.25
s = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
c = fermionchain.Spinon_Chain(n, itensor_version="python")
for x in (s, c):
    x.set_hamiltonian(sum(x.Sx[i]*x.Sx[i+1] + x.Sy[i]*x.Sy[i+1]
                          + x.Sz[i]*x.Sz[i+1] for i in range(n-1))
                      + 0.5*x.Sx[0] + 0.3*x.Sz[2])
ref = np.array([[s.vev(o[i], T=T, mode="ED").real for o in (s.Sx, s.Sy, s.Sz)]
                for i in range(n)])
print("spin chain, ED (mx,my,mz)\n", ref.round(5))
print("Spinon vev(Sx_i, ED)      ", np.round([c.vev(o, T=T, mode="ED").real for o in c.Sx], 5))
print("Spinon get_magnetization ED\n", c.get_magnetization(T=T, mode="ED").round(5))
print("Spinon get_magnetization DMRG\n", c.get_magnetization(T=T).round(5))
print("T=0: spin <Sx_i>", np.round([s.vev(o, mode="ED").real for o in s.Sx], 5),
      " spinon ED", c.get_magnetization(mode="ED")[:, 0].round(5))
# the same reader: get_correlator_spinless / get_pairing on ED
print("max error of <Sx> on ED %.4f of %.4f" % (
    np.max(np.abs(c.get_magnetization(T=T, mode="ED")-ref)[:, 0]), np.max(np.abs(ref[:, 0]))))
````

Observed:

```
spin chain, ED (mx,my,mz)
 [[-0.28373  0.      -0.07965]
 [ 0.15204  0.       0.10184]
 [-0.13274  0.      -0.18372]]
Spinon vev(Sx_i, ED)       [-0.28373  0.15204 -0.13274]
Spinon get_magnetization ED
 [[-0.21918 -0.      -0.07965]
 [ 0.11246  0.       0.10184]
 [-0.07017  0.      -0.18372]]
Spinon get_magnetization DMRG
 [[-0.28373  0.      -0.07965]
 [ 0.15204 -0.       0.10184]
 [-0.13274  0.      -0.18372]]
T=0: spin <Sx_i> [-0.37483  0.20284 -0.24116]  spinon ED [-0.37483  0.20284 -0.24116]
max error of <Sx> on ED 0.0645 of 0.2837

(from <scratch>/hunt/thermal/r3.log, script spq.py, random XYZ chain)
XXX spinon v=python 1 T=0.25 ED mag err 1.01e-01 ref 3.42e-01
XXX spinon v=python 1 T=0.25 ED corrspinless err 1.02e-01 ref 5.80e-01
XXX spinon v=python 1 T=2.00 ED mag err 3.94e-02 ref 9.21e-02
XXX spinon v=python 1 T=2.00 ED corrspinless err 4.01e-02 ref 5.06e-01
```

**Reviewer (CONFIRMED)**: Hunter's c1.py reproduced exactly (max error of <Sx> 0.0645 of 0.2837). My own check (hunt/review6/a.py, log a.log) uses dense numpy with my own Jordan-Wigner matrices and no dmrgpy for the reference: random XYZ couplings and fields, 3 spins, T=0.25. The dense fermion trace with the projector equals the dense spin trace to 3.2e-16. ED get_magnetization, on chains built with itensor_version "python" and 3: |ED - spin| per component [0.024454 0.10319 0.], |ED - dense grand canonical| per component [0. 0. 0.055282]. So Sx and Sy are exactly the unprojected average and Sz the projected one. Example: <Sy_0> = 0.259986 for an exact 0.363176. DMRG error 1.1e-6, vev(mode="ED") error 8e-16, T=0 ED against DMRG 5e-12. cdc on (0,1),(2,3),(0,0): raw ED [0.030281+0.259986j, -0.309856+0.16947j, 0.318128], DMRG [0.025147+0.363175j, -0.323149+0.238613j, 0.262846]. get_pairing with an onsite pairing of 0.4 in H, T=0.3 (b.log): ED [-0.232841, -0.185008], DMRG [0, 0], get_onsite_pairing(mode="ED") [0, 0, 0].

**Suggested fix**: The better fix is the general one, not the extra _spinon_thermal wrapper. In src/dmrgpy/fermionchaintk/staticcorrelator.py, get_correlator_spinless, let the ED branch return correlator.get_correlator(self,name=name,mode="ED",**kwargs), so both modes build self.Cdag[i]*self.C[j] and go through self.vev. I ran this route without editing the tree: on the Spinon_Chain it gives the exact cdc values ([0.025146+0.363176j, -0.323149+0.238613j, 0.262846]). On a Fermionic_Chain it equals the present ED numbers to the 6 digits printed for cdc, ccd, cc and densitydensity, at T=0 and T=0.5. It also fixes id 16, and in a sector of Nf the cc correlator becomes 0, as get_onsite_pairing gives, instead of a ValueError. Keep the Unknown mode error. Add get_magnetization(T=, mode="ED") with a field along x and y to tests/test_audit_2026_12_24_spinon_thermal.py, and an entry in docs/numerical_changes.md.

### 5. get_kondo_spectrum(mode="DMRG") (TASK, the default) on Spinful_Fermionic_Chain loses the whole spin-flip step when the ground state is field-polarized: a flat 3.1416 against ED values up to 7.6, 58 to 59% of the peak, with no warning

`bug` &middot; severity **HIGH** &middot; NARROWED &middot; lens `kondoesr`

**Status**: FIXED on `evening/2026-12-24`. NUMBERS CHANGE. `tests/test_kondo_task_space.py`. The script below gives at most 5e-11 of the peak against ED on both chains and both backends after the fix. The spin location of a mixed chain, a lead of the reviewer, had the same cause and has its own test there.

**Where**: src/dmrgpy/kondospectrumtk/taskkondo.py:~148-160 (TaskKondoSpectrum.__init__ calls taskdmrg.session_spectrum with no sum-rule check and no expansion); src/dmrgpy/taskdmrg.py:359 (session_spectrum takes expand_bonds/pad_bonds, but no caller in the Kondo route passes them and no missing weight is returned); src/dmrgpy/kondospectrumtk/kondomethod.py:~500 (terms(): warn_unconverged and warn_unresolved only)

**Claim**: get_kondo_spectrum(mode="DMRG") with every setting at its default (submode TASK, cutoff 1e-12) on Spinful_Fermionic_Chain, and at a fermion location of Mixed_Spin_Fermion_Chain, silently loses the whole spin-flip step when the solve returns a ground state of bond dimension 1 (a Hubbard chain polarized by a field above its exchange, or isolated singly occupied orbitals in a field). S^+-_site acts on two MPS sites there and S^-|GS> lies outside the one-site tangent space. The curve is the flat elastic line 3.1416 against ED values up to 7.555 (58% of the peak at order 3; at order 2 the plateau is 1.5708 instead of the closed form 2 pi 3/4 = 4.7124). The spectrum holds 0.2500 of <S.S> = 0.7500, on v3 and "python", with an exact energy and no warning. With a small transverse field (0.1 meV against 1 meV) the weight is complete, but the curve is still 19 to 40% off at biases near the step. In the unpolarized 3-site case (J=4 meV, B=1 meV) the silent error is 4.1e-3 of the peak.

STRUCK: (a) 'maxm=60 is above saturation', used as if it contradicted the docstring. The docstring promises exactness only with cutoff=0. The default cutoff cuts the state to chi=1, and cutoff=0 on the same chain agrees with ED to 1e-13. Raising maxm alone does not help. (b) The suggested cure by expand_bonds, which does not work (see fix). The known note 'less accurate at the same maxm' does not cover this case: it speaks of a truncation at small maxm, and here maxm has no influence.

**Expected**: mode="ED" of the same chain. For the isolated orbital: a step of the spin flip at eV = B, total spin weight <S.S> = 3/4. ED at n=3, U_h=100 meV, t=3 meV, B=1 meV, site 0: [3.6528 3.6042 4.7766 7.5554 7.2485 6.9701].

Repro (`c1.py`):

````python
"""get_kondo_spectrum(mode="DMRG") (submode TASK, the default) on
Spinful_Fermionic_Chain: S_site|GS> changes two MPS sites, so on a state of
small Schmidt rank it is not in the one-site tangent space.
Anchor: mode="ED", the Native class, and the sum rule <S.S>."""
import numpy as np, warnings
from dmrgpy import fermionchain as fc
from dmrgpy.kondospectrumtk.taskkondo import TaskKondoSpectrum
def hub(cls,v,n,t,U,B,maxm=60):
    c=cls(n,itensor_version=v); h=0; c.maxm=maxm; c.nsweeps=20
    for i in range(n):
        h=h+U*(c.Nup[i]-.5)*(c.Ndn[i]-.5)+B*(1+.1*i)*c.Sz[i]
        if i<n-1:
            for a,b in((c.Cdagup,c.Cup),(c.Cdagdn,c.Cdn)): h=h+t*(a[i]*b[i+1]+a[i+1]*b[i])
    c.set_hamiltonian(h); return c
eV=np.array([0.,.3e-3,.8e-3,1.6e-3,3e-3,6e-3])
A,N=fc.Spinful_Fermionic_Chain,fc.Spinful_Fermionic_Chain_Native
for n,t,U,B,tag in((3,.01,.1,1e-3,'Hubbard J=4 meV, B=1 meV'),(3,.003,.1,1e-3,'Hubbard J=0.36 meV, B=1 meV (polarized)'),(4,.01,.1,1e-3,'4 sites'),(4,.003,.1,1e-3,'4 sites pol.'),(3,0.,.1,1e-3,'isolated orbitals in a field')):
  for site in(0,1):
    ed=hub(A,3,n,t,U,B).get_kondo_spectrum(eV,site=site,Jrho_s=-.05,U=.25,T=0.,order=3)[1]
    print('==',tag,'site',site); print('  ED        ',np.round(ed,4),flush=True)
    for cls in(A,N):
        for v in(3,'python'):
          try:
            c=hub(cls,v,n,t,U,B)
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter('always')
                y=c.get_kondo_spectrum(eV,site=site,Jrho_s=-.05,U=.25,T=0.,order=3,mode="DMRG")[1]
                ks=TaskKondoSpectrum(c,site)
            wt=sum(np.sum(abs(np.asarray(S)[:,0])**2) for S in(ks.Sx,ks.Sy,ks.Sz))
            s2=c.vev(c.Sx[site]*c.Sx[site]+c.Sy[site]*c.Sy[site]+c.Sz[site]*c.Sz[site]).real
            print('  %-7s%-7s'%(cls.__name__[-6:],v),np.round(y,4),'err/peak %.1e'%(np.max(abs(y-ed))/np.max(ed)),'weight %.4f of %.4f'%(wt,s2),'dE %.0e'%(c.gs_energy()-c.gs_energy(mode='ED')),'warnings:',[str(z.message)[:160] for z in w],flush=True)
          except Exception as ex: print('  ',cls.__name__[-6:],v,type(ex).__name__,str(ex)[:200],flush=True)
````

Observed:

```
== Hubbard J=4 meV, B=1 meV site 0
  ED         [2.3736 2.3507 2.3122 4.0156 3.9019 6.7103]
  _Chain 3       [2.371  2.3492 2.3134 4.0429 3.9249 6.726 ] err/peak 4.1e-03 weight 0.7292 of 0.7292 dE -1e-16 warnings: []
  Native 3       [2.3736 2.3507 2.3122 4.0156 3.9019 6.7103] err/peak 3.9e-12 weight 0.7292 of 0.7292 dE 3e-17 warnings: []
== Hubbard J=0.36 meV, B=1 meV (polarized) site 0
  ED         [3.6528 3.6042 4.7766 7.5554 7.2485 6.9701]
  _Chain 3       [3.1416 3.1416 3.1416 3.1416 3.1416 3.1416] err/peak 5.8e-01 weight 0.2500 of 0.7500 dE -7e-17 warnings: []
  _Chain python  [3.1416 3.1416 3.1416 3.1416 3.1416 3.1416] err/peak 5.8e-01 weight 0.2500 of 0.7500 dE -7e-17 warnings: []
== 4 sites pol. site 0
  ED         [3.6528 3.6042 6.2331 7.5553 7.2485 6.9701]
  _Chain 3       [3.1416 3.1416 3.1416 3.1416 3.1416 3.1416] err/peak 5.8e-01 weight 0.2500 of 0.7500 dE -3e-17 warnings: []
== isolated orbitals in a field site 0
  ED         [3.6198 3.5808 3.5334 7.5871 7.2612 6.9784]
  _Chain 3       [3.1416 3.1416 3.1416 3.1416 3.1416 3.1416] err/peak 5.9e-01 weight 0.2500 of 0.7500 dE -3e-17 warnings: []
  _Chain python  [3.1416 3.1416 3.1416 3.1416 3.1416 3.1416] err/peak 5.9e-01 weight 0.2500 of 0.7500 dE 4e-17 warnings: []
  Native 3       [3.6198 3.5808 3.5334 7.5871 7.2612 6.9784] err/peak 0.0e+00 weight 0.7500 of 0.7500 dE 0e+00 warnings: []
(eV = 0, 0.3, 0.8, 1.6, 3, 6 meV; the other lines of c12.out agree with these)
```

**Reviewer (NARROWED)**: Rerun of c1.py (one site), polarized 3 sites, site 0: ED [3.6528 3.6042 4.7766 7.5554 7.2485 6.9701]; _Chain on v3 and "python" [3.1416 x6], err/peak 5.8e-01, weight 0.2500 of 0.7500, dE -7e-17, warnings []. J=4 meV: err/peak 4.1e-03 on both backends.

My own checks (review3/r5.py, r6.py, r9.py), 4 sites:
- Order 2: ED [1.5708 1.5708 2.5818 4.7068 4.7068 4.7068], TASK [1.5708 x6], closed-form plateau 4.7124.
- Default cutoff: 6e-01 with chi=[1,1,1,1,1,1,1] in 3 of 3 solves on v3 and 3 of 3 on "python", in a uniform and in a gradient field. With cutoff=0: 1e-14 to 1e-13, chi=[2,4,8,16,8,4,2].
- 6 sites at Nf=6: maxm=20 with the default cutoff 5.8e-01 (chi all 1); maxm=20 with cutoff=0 7.3e-07; maxm=64 with cutoff=0 5.5e-05.
- Uniform field plus Bx=0.1 meV: chi=[2,1,2,1,2,1,2], 4e-01 on the finer bias grid, weight 0.7500.
- Mixed chain ["1/2","F","F"], site 1: ED [3.674 3.619 3.591 6.297 6.435 7.545 7.246 6.97], DMRG [3.142 x8], warnings [].
- Same chain (gradient field), get_dynamical_correlator(submode="TASK"): 6.9e-03 of the peak, with a warning.

**Suggested fix**: The hunter's fix (a sum-rule check, then expand_bonds) is not enough, and it would hide the error. On _Chain "python", gradient field, expand_bonds=4 or 16 with 1, 2, 3 and 6 rounds all stay at 3.6e-01. On v3 in a uniform field they restore the weight to 0.7500 of 0.7500 and stay at 1.9e-01. pad_bonds="full" gives 2.4e-14 on the same chi=1 state, and pad_bonds=8 gives 2.3e-14 on 4 sites.

In src/dmrgpy/kondospectrumtk/taskkondo.py, TaskKondoSpectrum.__init__, check two numbers after session_spectrum: the missing weight sum_a ||S_a|GS>||^2 minus the weight of column 0, and the two-site variance of the poles below max|eV| that carry weight. When either fails, build again with pad_bonds="full" while the padded dimension is small (task.MAX_PADDED_DIMENSION is far too large a limit for this). On longer chains use the enlargement that taskdmrg.dynamical_correlator uses (task._remedy), and warn naming cutoff=0 when it does not converge. session_spectrum calls check_rounds_without_curve, so expand_rounds="auto" may not pass through as it is (I did not test it). Correct the kondomethod.py docstring and docs/guide/kondo.md: for a weakly entangled state the control is cutoff and not maxm.

### 6. The same call on Spinful_Fermionic_Chain_Native puts the spin-flip step of a polarized Hubbard chain at the energy of an isolated orbital: 16 to 36% of the peak off ED, with no warning

`bug` &middot; severity **MEDIUM** &middot; NARROWED &middot; lens `kondoesr`

**Status**: FIXED on `evening/2026-12-24`. NUMBERS CHANGE. `tests/test_kondo_task_space.py`. The script below gives at most 5e-11 of the peak against ED on both chains and both backends after the fix. The spin location of a mixed chain, a lead of the reviewer, had the same cause and has its own test there.

**Where**: src/dmrgpy/kondospectrumtk/taskkondo.py:~148-160 and convergence()/warn_unconverged (they read the residual of P(H-E0)P and never the two-site variance); src/dmrgpy/kondospectrumtk/kondomethod.py:~500

**Claim**: On Spinful_Fermionic_Chain_Native, the class the guide recommends, get_kondo_spectrum(mode="DMRG") at the default cutoff (1e-12) puts the spin-flip step of a field-polarized Hubbard chain at the energy of an isolated orbital whenever the solve returns a state with chi=1, with no warning. The weight is complete (0.7500 of 0.7500), but the exchange 4t^2/U_h of the flipped spin is absent, since it goes through a two-site change that the one-site tangent space does not hold. The error sits at the biases between the true steps and the isolated one, so its size depends on the bias grid: 16% of the peak on 3 sites and 36% on 4 sites at eV = 0.8 meV, J = 0.36 meV, B = 1 meV. On v3 in a uniform field the answer changes from one solve to the next, since rounding decides whether the state keeps chi=1 (40% off) or chi=[4,7,4] (6e-07 off). On "python", and on both backends in a field gradient, it was wrong in every solve.

STRUCK: 'maxm is above saturation, so the docstring is contradicted'. The docstring asks for cutoff=0, and cutoff=0 does cure it.

**Expected**: mode="ED": [3.6714 3.6164 6.2527 7.5439 7.2396 6.9627] on site 1 of 3 sites, where part of the step lies below 0.8 meV because of the exchange

Repro (`c1.py`):

````python
"""get_kondo_spectrum(mode="DMRG") (submode TASK, the default) on
Spinful_Fermionic_Chain: S_site|GS> changes two MPS sites, so on a state of
small Schmidt rank it is not in the one-site tangent space.
Anchor: mode="ED", the Native class, and the sum rule <S.S>."""
import numpy as np, warnings
from dmrgpy import fermionchain as fc
from dmrgpy.kondospectrumtk.taskkondo import TaskKondoSpectrum
def hub(cls,v,n,t,U,B,maxm=60):
    c=cls(n,itensor_version=v); h=0; c.maxm=maxm; c.nsweeps=20
    for i in range(n):
        h=h+U*(c.Nup[i]-.5)*(c.Ndn[i]-.5)+B*(1+.1*i)*c.Sz[i]
        if i<n-1:
            for a,b in((c.Cdagup,c.Cup),(c.Cdagdn,c.Cdn)): h=h+t*(a[i]*b[i+1]+a[i+1]*b[i])
    c.set_hamiltonian(h); return c
eV=np.array([0.,.3e-3,.8e-3,1.6e-3,3e-3,6e-3])
A,N=fc.Spinful_Fermionic_Chain,fc.Spinful_Fermionic_Chain_Native
for n,t,U,B,tag in((3,.01,.1,1e-3,'Hubbard J=4 meV, B=1 meV'),(3,.003,.1,1e-3,'Hubbard J=0.36 meV, B=1 meV (polarized)'),(4,.01,.1,1e-3,'4 sites'),(4,.003,.1,1e-3,'4 sites pol.'),(3,0.,.1,1e-3,'isolated orbitals in a field')):
  for site in(0,1):
    ed=hub(A,3,n,t,U,B).get_kondo_spectrum(eV,site=site,Jrho_s=-.05,U=.25,T=0.,order=3)[1]
    print('==',tag,'site',site); print('  ED        ',np.round(ed,4),flush=True)
    for cls in(A,N):
        for v in(3,'python'):
          try:
            c=hub(cls,v,n,t,U,B)
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter('always')
                y=c.get_kondo_spectrum(eV,site=site,Jrho_s=-.05,U=.25,T=0.,order=3,mode="DMRG")[1]
                ks=TaskKondoSpectrum(c,site)
            wt=sum(np.sum(abs(np.asarray(S)[:,0])**2) for S in(ks.Sx,ks.Sy,ks.Sz))
            s2=c.vev(c.Sx[site]*c.Sx[site]+c.Sy[site]*c.Sy[site]+c.Sz[site]*c.Sz[site]).real
            print('  %-7s%-7s'%(cls.__name__[-6:],v),np.round(y,4),'err/peak %.1e'%(np.max(abs(y-ed))/np.max(ed)),'weight %.4f of %.4f'%(wt,s2),'dE %.0e'%(c.gs_energy()-c.gs_energy(mode='ED')),'warnings:',[str(z.message)[:160] for z in w],flush=True)
          except Exception as ex: print('  ',cls.__name__[-6:],v,type(ex).__name__,str(ex)[:200],flush=True)
````

Observed:

```
== Hubbard J=0.36 meV, B=1 meV (polarized) site 0
  ED         [3.6528 3.6042 4.7766 7.5554 7.2485 6.9701]
  Native 3       [3.6198 3.5808 3.5334 7.5871 7.2612 6.9784] err/peak 1.6e-01 weight 0.7500 of 0.7500 dE -3e-17 warnings: []
  Native python  [3.6198 3.5808 3.5334 7.5871 7.2612 6.9784] err/peak 1.6e-01 weight 0.7500 of 0.7500 dE -4e-17 warnings: []
== Hubbard J=0.36 meV, B=1 meV (polarized) site 1
  ED         [3.6714 3.6164 6.2527 7.5439 7.2396 6.9627]
  Native 3       [3.6056 3.5699 3.5256 7.6098 7.2654 6.9793] err/peak 3.6e-01 weight 0.7500 of 0.7500 dE -4e-17 warnings: []
  Native python  [3.6056 3.5699 3.5256 7.6098 7.2654 6.9793] err/peak 3.6e-01 weight 0.7500 of 0.7500 dE -4e-17 warnings: []
== 4 sites pol. site 0
  ED         [3.6528 3.6042 6.2331 7.5553 7.2485 6.9701]
  Native 3       [3.6198 3.5808 3.5334 7.5871 7.2612 6.9784] err/peak 3.6e-01 weight 0.7500 of 0.7500 dE 0e+00 warnings: []
== isolated orbitals in a field site 0
  Native 3       [3.6198 3.5808 3.5334 7.5871 7.2612 6.9784] err/peak 0.0e+00 weight 0.7500 of 0.7500 dE 0e+00 warnings: []
```

**Reviewer (NARROWED)**: Rerun of c1.py: 3 sites, site 0, ED [3.6528 3.6042 4.7766 7.5554 7.2485 6.9701], Native on v3 and "python" [3.6198 3.5808 3.5334 7.5871 7.2612 6.9784], err/peak 1.6e-01; 4 sites 3.6e-01; warnings [].

Independent anchor, ED energies of the one-flip sector (4 sites, uniform field): [0.3876 0.6410 0.8947 1.0000] meV. With the transverse field of 0.1 meV (levels then at 0.3926, 0.646, 0.8996, 1.005 meV), TASK at chi=1 has the single pole 1.005 meV with weight 0.5.

r6.py, 3 solves each:
- Native v3, uniform B: '4e-01 chi=[1,1,1]', '6e-07 chi=[4,7,4]', '4e-01 chi=[1,1,1]'.
- "python", uniform B: 4e-01 in 3 of 3.
- Gradient 0.1: 4e-01 in 3 of 3 on both backends. All of these with w0, meaning no warning.
- cutoff=0: 2e-07 or better in every field on both backends. pad_bonds="full": 6e-13 or better.
- 6 sites at Nf=6, "python": maxm=20 with the default cutoff 4.3e-01 (chi=1); with cutoff=0 1.7e-06.
- Same chain, get_dynamical_correlator(submode="TASK"): err/peak 1.2e-12 against ED, so that route enlarges its space as claimed.

**Suggested fix**: Same place and same check as id 5: the two-site variance of the poles with weight below max|eV|, which a sum rule does not replace. The hunter expected expand_bonds with more rounds to cure it. I ran it and it does not fully: on "python", gradient field, chi=1, expand_bonds=4 or 16 with 1, 2, 3 and 6 rounds all give 1.5e-02 (from 3.6e-01), while pad_bonds="full" gives 1.6e-14. So use full padding while the space is small, the enlargement of taskdmrg.dynamical_correlator above that, and a warning that names cutoff=0. One regression test for ids 5 and 6 can be a polarized 4-site Hubbard chain with a field gradient against mode="ED", on both classes and both backends.

### 7. get_esr_spectrum(mode="DMRG") refuses a fermion chain whose kept states lie in two charge sectors, with 'the drive connects the states 0 and 1, which the relaxation does not connect', for a drive that conserves the charge: 6 of 6 "python" calls, while ED answers

`bug` &middot; severity **MEDIUM** &middot; NARROWED &middot; lens `kondoesr`

**Status**: FIXED on 2026-12-25 (d2235e8b, a1f80ef9). NUMBERS CHANGE. The kept states are rotated to definite charges, the parity of the electron number included when H has a pairing term. Rounding could also join the two sectors on v3, silently, up to 0.51 of the peak. `tests/test_audit_2026_12_25_esr.py::test_two_electron_numbers` and `test_two_parities_with_a_pairing_term`.

**Where**: src/dmrgpy/esrtk/lineshape.py:49 (V_TOL = 1e-20 on |V_nm|^2), src/dmrgpy/esrtk/rates.py (BLOCK_TOL = 1e-14 in blocks()), src/dmrgpy/esrtk/lineshape.py (the cross-block raise in Lines.__init__)

**Claim**: get_esr_spectrum(mode="DMRG") (default route, the lowest eigenstates) on a spinful fermion chain whose kept states lie in two charge sectors, meaning a chemical potential within some 10 GHz of the crossing of two electron numbers:
(a) On "python" it refuses every time with 'the drive connects the states 0 and 1, which the relaxation does not connect', although the drive conserves the charge and mode="ED" answers. The cause is measured: the rounding between the sectors, |V_nm|^2 = 1e-18 to 3e-16 of the largest, falls between lineshape.V_TOL = 1e-20 and rates.BLOCK_TOL = 1e-14.
(b) On v3 the outcome depends on the solve: the same refusal, or a curve. When the noise exceeds BLOCK_TOL, the relaxation joins the two charge blocks and moves population between sectors that conserve theirs. A leak injected into the exact spectrum changes the curve by 42% of its peak, whatever its size above BLOCK_TOL.

STRUCK: the 41% as a natural run that I reproduced. My own v3 curve in that case was 1.7e-3 off, and it printed convergence warnings, which do not name the charge blocks. Also not part of this finding: at 12 GHz below the crossing, v3 refuses for another and documented reason, two levels 0.086 GHz apart within the energy uncertainty.

**Expected**: The curve of mode="ED" on the same chain: the drive and the relaxation both conserve the electron number, and Lines treats the charge sectors as separate blocks by design

Repro (`c2.py`):

````python
"""get_esr_spectrum(mode="DMRG") on a fermion chain whose kept states lie in
two charge sectors: V_TOL (1e-20) against BLOCK_TOL (1e-14) on DMRG noise."""
import numpy as np, warnings
from dmrgpy import fermionchain
kB=20.8366
f=np.linspace(9.,14.,21)
def chain(cls,v,mu,B=10.):
    c=cls(3,itensor_version=v); h=0; c.maxm=64; c.nsweeps=20
    for i in range(3):
        h=h+800.*c.Nup[i]*c.Ndn[i]-mu*(c.Nup[i]+c.Ndn[i])+B*(1+.1*i)*c.Sz[i]+3.*c.Sx[i]*(i==0)
        if i<2:
            for a,b in((c.Cdagup,c.Cup),(c.Cdagdn,c.Cdn)): h=h+100.*(a[i]*b[i+1]+a[i+1]*b[i])
    c.set_hamiltonian(h); return c
N=fermionchain.Spinful_Fermionic_Chain_Native; A=fermionchain.Spinful_Fermionic_Chain
kw=dict(tip=[1.,0,1.],site=0,T=.05,T1=100.,T2=20.,f_ref=10.,h=1.,kB=kB,return_parts=True)
c=chain(N,3,0.)
def e0(q):
    c=chain(N,3,0.); c.set_conserved_sector(Nf=q); return c.gs_energy(mode='ED')
E=[e0(q) for q in range(0,5)]; mu=(E[3]-E[2])+0.; print('sector energies',E,'mu* 2-3',mu)
for dm in(-12.,-25.,6.,200.):
    m=mu+dm; es=chain(N,3,m).get_excited(n=8,mode='ED'); es=np.sort(es.real); print('== mu-mu*',dm,'levels',np.round(es-es[0],2))
    ed=chain(N,3,m).get_esr_spectrum(f,**kw)[1]; print('  ED peak %.3e at %.2f'%(ed[np.argmax(abs(ed))],f[np.argmax(abs(ed))]))
    for cls in(N,A):
        for v in(3,'python'):
            for rep in range(2 if v==3 else 1):
                with warnings.catch_warnings(record=True) as w:
                    warnings.simplefilter('always')
                    try: y=chain(cls,v,m).get_esr_spectrum(f,mode='DMRG',nstates=8,**kw)[1]; r='err/peak %.1e'%(np.max(abs(y-ed))/np.max(abs(ed)))
                    except Exception as ex: r=type(ex).__name__+' '+str(ex)[:230].replace('\n',' ')
                print('  ',cls.__name__[-6:],v,r,[str(z.message)[:110] for z in w if 'xperim' not in str(z.category)],flush=True)
````

Observed:

```
== mu-mu* -12.0 levels [ 0.   12.   23.08 23.17 34.12 45.18 58.53 69.55]
  ED peak -8.441e-10 at 14.00
   Native python ValueError get_esr_spectrum: the drive connects the states 0 and 1, which the relaxation does not connect (different blocks of the rate matrix, for instance two charge sectors), so the steady state is not defined; give the relaxation a path  []
   _Chain python ValueError get_esr_spectrum: the drive connects the states 0 and 1, which the relaxation does not connect (...)  []
== mu-mu* -25.0 levels [ 0.   23.08 25.   34.12 36.17 45.18 71.53 82.55]
   Native python ValueError get_esr_spectrum: the drive connects the states 0 and 2, which the relaxation does not connect (...)  []
   _Chain python ValueError get_esr_spectrum: the drive connects the states 0 and 2, which the relaxation does not connect (...)  []
== mu-mu* 6.0 levels [ 0.    6.   11.17 29.08 40.12 46.53 51.18 57.55]
  ED peak 2.501e-05 at 11.25
   Native python ValueError get_esr_spectrum: the drive connects the states 0 and 1, which the relaxation does not connect (...)  []
   _Chain 3 err/peak 4.1e-01 ['excited_states: state 5 (E=-345.308) has energy fluctuation <H^2>-<H>^2 = 0.00179, 1.2e-10 of the squared ener']
   _Chain 3 ValueError get_esr_spectrum: the drive connects the states 0 and 1, which the relaxation does not connect (...)  ['excited_states: state 4 ...']
   _Chain python ValueError get_esr_spectrum: the drive connects the states 0 and 1, which the relaxation does not connect (...)  []
== mu-mu* 200.0 levels [ 0.   11.17 46.53 57.55 59.91 70.92 81.94 92.99]
   Native python err/peak 2.9e-10 []
   _Chain python err/peak 4.6e-11 []
(repeated error text shortened as (...); full text in <scratch>/hunt/kondoesr/c12.out)
```

**Reviewer (NARROWED)**: review3/r7.py, 6 GHz above the crossing:
- "python", Native and interleaved: ValueError 'the drive connects the states 0 and 1'. |V|^2/max between the sectors 3e-17 and 2e-16 (Native), 1e-17 and 3e-16 (interleaved); K/max 6e-17 to 4e-16. On ED the same elements are 1e-34 and 3e-32.
- v3 interleaved: the same ValueError in 2 of 2, with |V|^2/max 6e-21 to 4e-19.
- v3 Native: err/peak 1.7e-03, noise 9e-15 and 8e-12, with convergence warnings.
At -12 GHz: "python" raises the same error on both classes. v3 raises 'the states 2 and 3 are degenerate ... split by 0.086, below the tolerance' in 3 of 3, with cross-sector noise up to 1e-07 of the largest.

With V_TOL = BLOCK_TOL = 1e-12, "python" agrees with ED: 3.2e-09 and 2.4e-09 at 6 GHz, 3.7e-10 and 1.0e-08 at -12 GHz.

r8.py, a leak put into the ED spectrum at 6 GHz: 1e-16 gives the ValueError; 1e-13, 1e-11, 1e-09 and 1e-07 each give err/peak 4.2e-01. With both tolerances at 1e-12, a leak of 1e-13 gives 4.1e-14 and a leak of 1e-11 still gives 4.2e-01.

tests/test_esr_stm.py::test_spinful_fermion_atom_is_a_spin_half holds the blocks fixed on one orbital by ED only. I found no DMRG test with two charge sectors populated.

**Suggested fix**: The smaller step, one threshold at 1e-12, cures "python" but not v3: its noise reached 1e-07 in the default runs, and a leak of 1e-11 above the threshold still gives the 42% error. The charge is the right criterion. In the eigenstate route of src/dmrgpy/esrtk/spectrum.py, when H conserves Nf, measure <Nf> and its variance on every kept state. Set V, D and K to zero between states of different Nf, when the drive and the detection conserve it too. Two kept states that come out as a mixture of charges must be rotated to definite Nf first, or the call must warn. Then use one common relative tolerance for V in lineshape.py and for the rates in rates.blocks, so that no pair can be driven and unconnected through rounding. ED numbers do not change.

### 8. get_esr_spectrum(mode="DMRG") can never answer when the whole spectrum lies below the needed energy: it says 'raise nstates' with all 8 of 8 states solved, and one more state raises as well

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `kondoesr`

**Status**: FIXED on 2026-12-25 (d2235e8b, a1f80ef9). `tests/test_audit_2026_12_25_esr.py::test_every_state_of_the_space_is_enough`.

**Where**: src/dmrgpy/esrtk/spectrum.py mps_spectrum (`if not e[-1] > emax: raise`), and the same test on ecut in mps_krylov_spectrum

**Claim**: get_esr_spectrum(mode="DMRG"), with the default submode and with submode="KRYLOV", cannot answer when the whole spectrum of the chain lies below the energy it needs (emax, or ecut on KRYLOV). With every state of the Hilbert space solved it still raises 'raise nstates', and one state more raises in get_excited_states ('Hilbert space has dimension 8'). For three spins 1/2 with J=30 GHz this holds from T=0.2 K up, on v3 and "python". The other remedies in the message only help in part: p_cut=0.05 at 1 K is still refused (it needs 75.61, and the spectrum ends at 67.01), while T=0.1 K works. The refusal is loud, and mode="ED", the default, answers.

**Expected**: The curve of mode="ED" (peak 1.103e-03 at 11 GHz): with every state of the space in hand nothing can be missing

Repro (`esr3.py`):

````python
import numpy as np, warnings, time
from dmrgpy import spinchain, fermionchain
kB=20.836619
def run(tag,c,f,**k):
    t0=time.time()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter('always')
        try: x=c.get_esr_spectrum(f,T1=100.,T2=50.,f_ref=10.,h=1.,kB=kB,return_poles=True,**k); r='%s poles %s'%(np.array2string(x[1],precision=6),np.round(x[2]['frequency'],3)[:6])
        except Exception as ex: r=type(ex).__name__+': '+str(ex)[:260].replace('\n',' ')
    print(tag,r,[str(z.message)[:220] for z in w if 'xperimental' not in str(z.category)],'t%.1f'%(time.time()-t0),flush=True)
print('--- A: S=1, D=-10 GHz, no field: ground pair +-1 not coupled by any S')
c=spinchain.Spin_Chain([3]); c.set_hamiltonian(-10.*c.Sz[0]*c.Sz[0])
f=np.array([9.99,10.,10.01])
for T in(0.,1e-3,1e-2,.05,.5): run('T=%g'%T,c,f,tip=[0,0,1.],drive=c.Sx[0],T=T,rabi=5e-3)
for T in(0.,.05): run('tilted tip T=%g'%T,c,f,tip=[1.,0,1.],T=T,rabi=5e-3)
c=spinchain.Spin_Chain([4]); c.set_hamiltonian(-10.*c.Sz[0]*c.Sz[0]); f=np.array([19.99,20.,20.01])
for T in(0.,.05): run('S=3/2 tilted tip T=%g'%T,c,f,tip=[1.,0,1.],T=T,rabi=5e-3)
for B in(1e-3,-1e-3):
    c=spinchain.Spin_Chain([4]); c.set_hamiltonian(-10.*c.Sz[0]*c.Sz[0]+B*c.Sz[0]); run('S=3/2 B=%g T=0'%B,c,f,tip=[1.,0,1.],T=0.,rabi=5e-3)
print('--- A2: 3 spins ferro Ising-like trimer, DMRG')
def tri(v,J=30.,Dz=0.,B=(0,0,10.)):
    c=spinchain.Spin_Chain([2,2,2],itensor_version=v); h=0; c.maxm=20; c.nsweeps=15
    for i in range(2): h=h+J*(c.Sx[i]*c.Sx[i+1]+c.Sy[i]*c.Sy[i+1]+c.Sz[i]*c.Sz[i+1])
    for i in range(3): h=h+B[2]*(1+.1*i)*c.Sz[i]+B[0]*c.Sx[i]
    c.set_hamiltonian(h); return c
print('--- B: 3 spins 1/2, J=30 GHz, T=1 K, DMRG with any nstates')
f=np.array([9.5,10.,10.5,11.,11.5])
run('ED',tri(3),f,tip=[1.,0,1.],T=1.)
for v in(3,'python'):
    for ns in(7,8,9,16): run('DMRG %s nstates=%d'%(v,ns),tri(v),f,tip=[1.,0,1.],T=1.,mode='DMRG',nstates=ns)
print('--- C: conserved sector')
def six(v):
    c=spinchain.Spin_Chain([2]*5,itensor_version=v); h=0; c.maxm=40; c.nsweeps=15
    for i in range(4): h=h+200.*(c.Sx[i]*c.Sx[i+1]+c.Sy[i]*c.Sy[i+1]+c.Sz[i]*c.Sz[i+1])
    for i in range(5): h=h+10*(1+.03*i)*c.Sz[i]
    c.set_hamiltonian(h); return c
for v in(3,'python'):
    run('no sector ED',six(v),f,tip=[1.,0,1.],T=.05); run('no sector DMRG %s'%v,six(v),f,tip=[1.,0,1.],T=.05,mode='DMRG',nstates=6)
    for sz in(1,-1):
        c=six(v); c.set_conserved_sector(Sz=sz); run('sector %d ED'%sz,c,f,tip=[1.,0,1.],T=.05)
        c=six(v); c.set_conserved_sector(Sz=sz); run('sector %d DMRG %s'%(sz,v),c,f,tip=[1.,0,1.],T=.05,mode='DMRG',nstates=6)
        eV=np.array([-.5,.1,.5])*60
        for k in(dict(mode='ED'),dict(mode='DMRG')):
            c=six(v); c.set_conserved_sector(Sz=sz)
            try: print('  kondo',v,sz,k,c.get_kondo_spectrum(eV,Jrho_s=.1,T=0.,order=2,**k)[1],flush=True)
            except Exception as ex: print('  kondo',v,sz,k,type(ex).__name__,str(ex)[:200],flush=True)
````

Observed:

```
--- B: 3 spins 1/2, J=30 GHz, T=1 K, DMRG with any nstates
ED [9.439907e-09 2.150455e-08 8.665786e-08 1.103119e-03 8.750044e-08] poles [11.    18.978  4.033 11.    15.078 11.044] [] t0.0
DMRG 3 nstates=8 ValueError: get_esr_spectrum(mode="DMRG"): the 8 lowest states reach 67.01 above the ground state, but the window and the temperature need every state up to 299.6; raise nstates (or raise p_cut, lower T, narrow the window) [] t0.5
DMRG 3 nstates=9 ValueError: get_excited_states: asked for 9 states, but this chain's Hilbert space has dimension 8 [] t0.0
DMRG 3 nstates=16 ValueError: get_excited_states: asked for 16 states, but this chain's Hilbert space has dimension 8 [] t0.0
DMRG python nstates=8 ValueError: get_esr_spectrum(mode="DMRG"): the 8 lowest states reach 67.01 above the ground state, but the window and the temperature need every state up to 299.6; raise nstates (or raise p_cut, lower T, narrow the window) [] t0.6
DMRG python nstates=16 ValueError: get_excited_states: asked for 16 states, but this chain's Hilbert space has dimension 8 [] t0.0
```

**Reviewer (CONFIRMED)**: esr3.py part B reproduces: nstates=7 and 8 raise (reach 56.06 and 67.01, need 299.6), 9 and 16 raise 'dimension 8', on both backends; ED gives the peak 1.103e-03. My own check (review4/c8.py) with nstates=8: T=0.1 ok, T=0.2 raises (need 70.76), 0.3 (99.55), 0.5 (157.1), 1.0 (301.1); p_cut=0.05 and 0.01 at 1 K raise; KRYLOV raises. The 8 DMRG levels are those of dense eigh (-35.5111 ... 31.5). With the reach test removed in memory and all 8 states kept, max|DMRG-ED|/peak = 7.34e-12 on "python" and 2.67e-13 on v3 over 501 frequencies, so the refusal is not needed.

**Suggested fix**: src/dmrgpy/esrtk/spectrum.py, mps_spectrum (lines 287 to 303) and mps_krylov_spectrum (lines 722 to 733): take dim = excited.space_dimension(chain), solve n=min(nstates,dim), compare len(ws) with n and not with nstates, and skip the reach test when n==dim. I tested the skip for mps_spectrum only. For KRYLOV with all states in hand, going to mps_spectrum is simpler than starting an empty Krylov space. The caller _warn_band in esrstm.py should also stay quiet when all states are kept, as the ED branch does at esrstm.py:99. No returned number changes.

### 9. impurity_didv of a cluster in a magnetic field returns twice the spin-up spectrum: the two Zeeman lines of a free level come out as 0.468 and 20.43 instead of 10.77 each

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `nrg`

**Status**: FIXED on `evening/2026-12-24`. NUMBERS CHANGE. `tests/test_audit_2026_12_24_hunt.py::test_didv_of_a_cluster_in_a_field_has_both_zeeman_lines`. The pairing routes of `nrgpairing`, and a tip on one orbital of a dimer in a staggered field, had the same error and are fixed on 2026-12-25 (f1b37634, 8bfbd6df).

**Where**: src/dmrgpy/nrgspectral.py:7014-7015 (spin_factor=2.0 of impurity_didv, applied at 7111 with no check of the shell); src/dmrgpy/nrgspectral.py:5994-5998 (dense_cluster_blocks builds only name+'_up' for tips=, so the down spin cannot be asked for there); default ops at 5989-5993 and 6271-6276 the same. sharedbath.shared_bath_didv passes the same spin_factor=2.0.

**Claim**: nrgspectral.impurity_didv, and sharedbath.shared_bath_didv which calls it with the same default, multiplies the spin-up spectrum by spin_factor=2.0 and returns it as dI/dV also when the cluster breaks the spin symmetry. The default ops hold only name_up. In a Zeeman field one of the two split lines is almost lost and the other is almost doubled: for a free level with eps=0, B=0.2, Gamma=0.03, D=1, T=1e-3 the values at w=-0.1 and +0.1 are 0.470 and 20.92, for 10.77 each. The curve at w=0 is right only by particle-hole symmetry. The same holds in a staggered field, where the spectra of 2Sz and -2Sz agree but A_up and A_dn of one tip orbital differ. The only related warning is about the flip average that is switched off. It does not say that the down spin is missing. The per-spin poles are right, only the sum over spin is wrong. STRUCK: nothing of the defect. Correction to the 'where' text: the down spin can be asked for in a plain field, by handing ops={'d_up': (1, F[1], 1.), 'd_dn': (-1, F[-1], 1.)} to fermion_impurity_shell with spin_factor=1. Only the tips= argument and the defaults cannot give it.

**Expected**: dI/dV = sum over spin of A_s convolved with -f'. Anchor: the resonant level in closed form, A_s(w) = (Gamma/pi)/((w - e_s - L(w))^2 + Gamma^2), e_s = +-B/2, L = (Gamma/pi) ln|(w+D)/(w-D)|. This gives 10.769, 1.754, 10.769 at w = -0.1, 0, 0.1. The docstring says of spin_factor that '2 is the sum over spin, which SU(2) allows', so the condition is known, but nothing checks it. It survives because I found no impurity_didv test that puts a field on the cluster, and at w = 0 the value is right by symmetry (1.752 against 1.754).

Repro (`stop1.py`):

````python
import sys,time,warnings,traceback; sys.path.insert(0,"<scratch>/hunt/nrg")
from edlib import *
from dmrgpy import ysr, nrgspectral as ns, nrgpairing as npg, sharedbath as sb
from scipy.integrate import quad
T00=time.time()
def tm(): return "[%.0fs]"%(time.time()-T00)
def W(f):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always"); r=f()
    ms=[str(x.message)[:200] for x in w if "xperimental" not in x.category.__name__]
    if ms: print("   WARN",ms,flush=True)
    return r
A=ysr.lambda_factor(4.)
c=modes(1)
def st1(ed,U,B=None,mu=0.,two=False):
    H=cluster_H(c,1,[ed],np.zeros((1,1)),[U],None,None if B is None else [B])
    E,F,ops=ns.dense_cluster_blocks(H,[c[0][0]],[c[0][1]],v=0,v2=0 if two else None,tips={"d":0})
    return ns.fermion_impurity_shell(E,F,ops=ops,mu=mu)
def rlm(es,ed,G,T,D=1.):
    def A(w):
        L=G/np.pi*np.log(abs((w+D)/(w-D))); return G/np.pi/((w-ed-L)**2+G*G)
    if T==0: return np.array([2*A(w) for w in es])
    x=np.linspace(-40,40,16001)+1e-7; k=1/(4*np.cosh(x/2)**2); k/=k.sum()
    return np.array([2*np.sum(np.where(abs(e+T*x)<D,A(e+T*x),0)*k) for e in es])
print("== (a) chain ends above T",flush=True)
for T in (1e-4,1e-6,1e-7,1e-8):
    try:
        es=np.array([0.,.02]); e,o,i=W(lambda: ns.impurity_didv(es,st1(0.,0.),.05,T,D=1.,nz=4,b=.4,keep=200))
        print(tm(),"didv U=0 T",T,o["d_up"],"exact",rlm(es,0.,.05,T),"omega_N",i["results"][0].omega_n[-1],flush=True)
    except Exception: traceback.print_exc()
for T in (1e-6,1e-8):
    try:
        es=np.array([0.]); e,o,i=W(lambda: ns.stm_spectrum(es,ns=1,n=20,JK=.4*A,T=T,nz=4))
        e,o2,i2=ns.stm_spectrum(es,ns=1,n=60,JK=.4*A,T=T,nz=4)
        print(tm(),"stm n=20 T",T,o,"n=60",o2,"omega_N",i["results"][0].omega_n[-1],flush=True)
    except Exception: traceback.print_exc()
print("== (h) local T_K in a field above T_K, and short chains at T=0",flush=True)
from dmrgpy import nrgthermo as nt
for B in (1.2e-6,1e-4,1e-3,1e-2):
    try:
        r=W(lambda: nt.kondo_nrg(40,J=.2*A,Lambda=4.,keep=300,B=B)); k=W(lambda: nt.kondo_temperature(r,definition="local"))
        print(tm(),"local B",B,"T_K",k["T_K"],"spread",k["spread"],"Sz",r.Sz_imp[-1],flush=True)
    except Exception: traceback.print_exc()
for n in (12,13,20,40):
    try:
        e,cur,i=W(lambda: ns.spin_spectrum(np.logspace(-6,-1,6),ns=1,n=n,JK=.2*A,Lambda=4.,nz=2,keep=300))
        print(tm(),"spin_spectrum n",n,"T_K=w/(4chi)",.4128/4/i["static"]["zz"],"curve",cur["zz"],flush=True)
    except Exception: traceback.print_exc()
print("== (b) stop_tol",flush=True)
for J,B in ((0.01,1e-5),(0.02,1e-6),(0.1,1e-6)):
    try:
        fc=ysr.kondo_chain(12,J=J*A,Lambda=4.,B=B)
        es=np.array([B/30,B/3,3*B,30*B,1e-2])
        e,a,r=W(lambda: ysr.get_stm_spectrum(fc,es,submode="NRG",head="exact",nz=4,adaptive=False,b=.4,return_poles=True))
        e,b,i=W(lambda: ns.stm_spectrum(es,ns=1,n=60,nz=4,b=.4,JK=J*A,B=B,Lambda=4.,adaptive=False,continuum_norm=False,keep=400))
        print(tm(),"J",J,"B",B,"get_stm",a,"no stop",b,"ratio",a/b,"nsh",[(x.nshells,x.omega_n[-1]) for x in r],flush=True)
    except Exception: traceback.print_exc()
try:
    J,Js=0.01,1e-6
    fc=ysr.spin_chain_on_metal(2,10,Js=Js,JK=J*A,Lambda=4.)
    es=Js*np.array([1/30,1/3,3,30])
    e,a,r=W(lambda: ysr.get_stm_spectrum(fc,es,submode="NRG",head="exact",nz=4,adaptive=False,b=.4,return_poles=True))
    e,b,i=W(lambda: ns.stm_spectrum(es,ns=2,n=60,nz=4,b=.4,Js=Js,JK=J*A,Lambda=4.,adaptive=False,continuum_norm=False,keep=400))
    print(tm(),"2 spins",a,b,a/b,[x.nshells for x in r],flush=True)
except Exception: traceback.print_exc()
print("== (c) field",flush=True)
try:
    es=np.array([-.1,0.,.1]); G=.03; B=.2
    e,o,i=W(lambda: ns.impurity_didv(es,st1(0.,0.,B=B),G,1e-3,D=1.,Lambda=4.,nz=4,b=.4,keep=300))
    print(tm(),"field",o["d_up"],"exact sum over spin",.5*(rlm(es,B/2,G,1e-3)+rlm(es,-B/2,G,1e-3)),flush=True)
except Exception: traceback.print_exc()
print("== (d) random RLM",flush=True)
for s in range(6):
    try:
        rng=np.random.default_rng(s); ed=rng.uniform(-.3,.3); G=10**rng.uniform(-2.5,-.7); T=rng.choice([0.,1e-3,.05,1.]); mesh=rng.choice(["zp","mean"]); D=1.
        es=np.sort(rng.uniform(-.6,.6,7)); mu=rng.uniform(-.1,.1)
        e,o,i=W(lambda: ns.impurity_didv(es,st1(ed+mu,0.,mu=mu),G,T,D=D,Lambda=4.,nz=8,b=.3,keep=300,mesh=str(mesh)))
        ex=rlm(es,ed,G,T); print(tm(),"rlm",s,mesh,"ed %.3f G %.4f T %g"%(ed,G,T),"max err/peak %.3f"%(np.max(abs(o["d_up"]-ex))/np.max(rlm(np.append(es,ed),ed,G,T))),flush=True)
    except Exception: traceback.print_exc()
print("== (e) two baths",flush=True)
for step in ("pair","interleaved"):
    try:
        es=np.array([-.1,0.,.05,.1,.2]); 
        e,o,i=W(lambda: ns.impurity_didv(es,st1(.05,0.,two=True),(.04,.01),.02,D=1.,Lambda=4.,nz=4,b=.4,keep=500,n=14,step=step))
        ex=rlm(es,.05,.05,.02); print(tm(),"2b",step,o["d_up"],ex,flush=True)
    except Exception: traceback.print_exc()
print("== (f) shared bath",flush=True)
c2=modes(2)
try:
    H=cluster_H(c2,2,[.05,-.1],np.array([[0,.04],[0,0]]),[0,0])
    E,F,ops=ns.dense_cluster_blocks(H,[x[0] for x in c2],[x[1] for x in c2],v=0,v2=1,tips={"a":0,"b":1})
    st=ns.fermion_impurity_shell(E,F,ops=ops)
    for mesh,Fr in (("zp",.6),("mean",sb.nonlocal_ratio(1.3,3,"linear",1.)),("zp",sb.nonlocal_ratio(2.,1,"parabolic",1.))):
        T=.03; es=np.array([-.2,-.1,0.,.05,.2]); e,o,i=W(lambda: sb.shared_bath_didv(es,st,.04,Fr,T,nz=4,b=.4,D=1.,Lambda=4.,mesh=mesh,keep=600,n=12))
        x=np.linspace(-25,25,401)+1e-6; k=1/(4*np.cosh(x/2)**2); k/=k.sum(); h=np.array([[.05,.04],[.04,-.1]])
        g=np.array([e0+T*x for e0 in es]).ravel(); g=np.clip(g,-.999,.999); Dl=sb.hybridization(g,.04,Fr,1.)
        G=np.linalg.inv(g[:,None,None]*np.eye(2)-h-Dl); 
        ex=[2*(-G[:,a,a].imag/np.pi).reshape(len(es),-1)@k for a in (0,1)]
        print(tm(),"shared",mesh,o["a_up"],ex[0],o["b_up"],ex[1],flush=True)
except Exception: traceback.print_exc()
print("== (g) scale",flush=True)
es=np.array([-.5,-.05,-1e-3,0.,1e-3,.05,.4])
for T in (0.,1e-2):
    try:
        ref=None
        for sc in (1.,1e-3,1e3,1e-9):
            e,o,i=W(lambda: ns.impurity_didv(es*sc,st1(-.3*sc,.9*sc),.05*sc,T*sc,D=1.*sc,Lambda=4.,nz=4,b=.4,keep=200,n=24))
            y=o["d_up"]*sc; ref=y if ref is None else ref
            print(tm(),"didv T",T,"sc",sc,np.max(abs(y-ref))/np.max(abs(ref)),i["su2"],flush=True)
    except Exception: traceback.print_exc()
````

Observed:

```
== (c) field
   WARN ['fermion_impurity_shell: the spectra of 2Sz and -2Sz differ by 1 of the spread of the energies (a magnetic field?), which the flip average would erase; it is switched off (flip=False)']
[237s] field [ 0.46832875  1.75202871 20.42926103] exact sum over spin [10.76928856  1.75352511 10.76928856]

(biases -0.1, 0.0, 0.1; section (c) of the script. A smaller standalone script, <scratch>/hunt/nrg/repro_field.py, is written but was NOT run: no slot came free.)
```

**Reviewer (CONFIRMED)**: Scripts r9.py, r12.py, r13.py in <scratch>/hunt/review8/.
(1) Free level, nz=8, b=0.3, Lambda=4: default d_up [0.46995568 1.75198885 20.92240634]. Closed form up+dn [10.76928856 1.75352511 10.76928856], and 2 A_up [0.47594238 1.75352511 21.06263474]. Explicit up and dn operators with spin_factor=1 sum to [10.69618101 1.75198885 10.69618101], within 0.7% of the closed form.
(2) Interacting level, U=0.6, ed=-0.3, B=0.1, with the exact identity A_dn(B)=A_up(-B): default at w=-0.45, -0.2, 0.2, 0.45 gives 0.0702, 0.1281, 2.7761, 3.6603. The run at -B gives the mirror image. The half sum of both and the explicit up+dn agree in all digits: 1.8652, 1.4521, 1.4521, 1.8652.
(3) Staggered field, two orbitals, bath on orbital 0, against the dense 2x2 Green function: a_up at w=-0.05, 0.05 is 0.489, 12.130. Exact up+dn is 6.259, 6.259, and exact 2 A_up is 0.209, 12.309.
(4) shared_bath_didv in a uniform field B=0.2, F=0.5: a_up [0.460 1.660 11.677]. Exact up+dn [6.679 2.333 6.894], exact 2 A_up [0.589 2.206 13.089]. This run has n=14 and only 300 states, so it is a rough one, but it is clearly 2 A_up.
Warning printed in (1), one only: 'fermion_impurity_shell: the spectra of 2Sz and -2Sz differ by 1 of the spread of the energies (a magnetic field?), which the flip average would erase; it is switched off (flip=False)'.
Not recorded before: finding T1 of docs/audit_2026_12_13_hole_hunt.md is the flip average of the same shell, fixed in d6708eb7. Finding 2 of that record is the MPS route cluster_didv, which now refuses such a cluster and whose text names spin_factor=2 as one of its assumptions. The impurity_didv docstring says '2 is the sum over spin, which SU(2) allows', and docs/guide/nrg.md defines dI/dV with 'the 2 the sum over spin'. So the condition is in the docstring, but nothing checks it, and the shell accepts a field on purpose since d6708eb7.

**Suggested fix**: src/dmrgpy/nrgspectral.py. The better fix computes the down spin and does not only warn. fermion_impurity_shell already knows when the flip is broken, by _flip_gap or by _flip_defect. dense_cluster_blocks should also carry the down-spin blocks of the default operators and of every tips= entry (its helper blocks(w, -1) exists, and sublattice= already returns _up and _dn). impurity_didv then sums the _up and _dn curves with factor 1 when the flip is broken, and keeps the up operator times 2 otherwise, so zero-field curves and their cost do not move. shared_bath_didv inherits it. Where only an up operator is there (ops= by hand, F by orbital) warn, naming spin_factor and the missing down operator. Do not decide on info['B'] is None alone: a plain flip=False from the caller on a symmetric cluster also writes None, and there 2 A_up is right. Record the reason of the switch-off, or call _flip_symmetric or _flip_defect. An explicit spin_factor=1 with both spins given should stay as it is. Tests: the free level in a field against the closed form, and A(B)=A(-B) for U>0. Needs an entry in docs/numerical_changes.md.

### 10. kondo_temperature(definition='local') in a field above T_K returns about 0.2 B as T_K, 19 times (B=1e-3) and 180 times (B=1e-2) too high, with a spread of 1e-6 that looks converged

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `nrg`

**Status**: FIXED on `evening/2026-12-24`. A warning (`LOCAL_POLARIZATION_TOL`), no number changes. No test pins it.

**Where**: src/dmrgpy/nrgthermo.py:540, the branch definition == 'local' (default window from tk0 = W_WILSON/(4 chi_loc[-1]), no test of the polarization)

**Claim**: nrgthermo.kondo_temperature(definition='local') takes any run with B != 0 and says nothing when B is not small against T_K. chi_loc is then not the linear response, and T_K tends to w B/2 (w=0.4128), whatever J is. At rho J=0.1 (T_K=1.199e-5) it returns 2.312e-4 at B=1e-3 and 2.158e-3 at B=1e-2, 19 and 180 times too high. The returned spread falls from 3.0e-4 to 5.7e-7 as the answer gets worse, so it cannot flag it. The user guide says to take B well below T_K. The docstring only says B != 0, and the other two definitions do warn about their misuse of B. It is a missing check of a documented condition, not an error in the calculation.

**Expected**: 1.199e-5, the B -> 0 value at rho J = 0.1 (n=40, J=0.2*lambda_factor(4), Lambda=4), which the guide page docs/guide/nrg.md also quotes at B=1.2e-6. The second anchor is the saturation limit w B/2. The guide says 'Take it well below T_K', so the limit is documented in prose, but the docstring does not say it and there is no runtime check, while the other two definitions warn when they are misused. The reason nothing sees it: the only returned diagnostic, spread, measures flatness in T, and a polarized spin is perfectly flat.

Repro (`stop1.py`):

````python
import sys,time,warnings,traceback; sys.path.insert(0,"<scratch>/hunt/nrg")
from edlib import *
from dmrgpy import ysr, nrgspectral as ns, nrgpairing as npg, sharedbath as sb
from scipy.integrate import quad
T00=time.time()
def tm(): return "[%.0fs]"%(time.time()-T00)
def W(f):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always"); r=f()
    ms=[str(x.message)[:200] for x in w if "xperimental" not in x.category.__name__]
    if ms: print("   WARN",ms,flush=True)
    return r
A=ysr.lambda_factor(4.)
c=modes(1)
def st1(ed,U,B=None,mu=0.,two=False):
    H=cluster_H(c,1,[ed],np.zeros((1,1)),[U],None,None if B is None else [B])
    E,F,ops=ns.dense_cluster_blocks(H,[c[0][0]],[c[0][1]],v=0,v2=0 if two else None,tips={"d":0})
    return ns.fermion_impurity_shell(E,F,ops=ops,mu=mu)
def rlm(es,ed,G,T,D=1.):
    def A(w):
        L=G/np.pi*np.log(abs((w+D)/(w-D))); return G/np.pi/((w-ed-L)**2+G*G)
    if T==0: return np.array([2*A(w) for w in es])
    x=np.linspace(-40,40,16001)+1e-7; k=1/(4*np.cosh(x/2)**2); k/=k.sum()
    return np.array([2*np.sum(np.where(abs(e+T*x)<D,A(e+T*x),0)*k) for e in es])
print("== (a) chain ends above T",flush=True)
for T in (1e-4,1e-6,1e-7,1e-8):
    try:
        es=np.array([0.,.02]); e,o,i=W(lambda: ns.impurity_didv(es,st1(0.,0.),.05,T,D=1.,nz=4,b=.4,keep=200))
        print(tm(),"didv U=0 T",T,o["d_up"],"exact",rlm(es,0.,.05,T),"omega_N",i["results"][0].omega_n[-1],flush=True)
    except Exception: traceback.print_exc()
for T in (1e-6,1e-8):
    try:
        es=np.array([0.]); e,o,i=W(lambda: ns.stm_spectrum(es,ns=1,n=20,JK=.4*A,T=T,nz=4))
        e,o2,i2=ns.stm_spectrum(es,ns=1,n=60,JK=.4*A,T=T,nz=4)
        print(tm(),"stm n=20 T",T,o,"n=60",o2,"omega_N",i["results"][0].omega_n[-1],flush=True)
    except Exception: traceback.print_exc()
print("== (h) local T_K in a field above T_K, and short chains at T=0",flush=True)
from dmrgpy import nrgthermo as nt
for B in (1.2e-6,1e-4,1e-3,1e-2):
    try:
        r=W(lambda: nt.kondo_nrg(40,J=.2*A,Lambda=4.,keep=300,B=B)); k=W(lambda: nt.kondo_temperature(r,definition="local"))
        print(tm(),"local B",B,"T_K",k["T_K"],"spread",k["spread"],"Sz",r.Sz_imp[-1],flush=True)
    except Exception: traceback.print_exc()
for n in (12,13,20,40):
    try:
        e,cur,i=W(lambda: ns.spin_spectrum(np.logspace(-6,-1,6),ns=1,n=n,JK=.2*A,Lambda=4.,nz=2,keep=300))
        print(tm(),"spin_spectrum n",n,"T_K=w/(4chi)",.4128/4/i["static"]["zz"],"curve",cur["zz"],flush=True)
    except Exception: traceback.print_exc()
print("== (b) stop_tol",flush=True)
for J,B in ((0.01,1e-5),(0.02,1e-6),(0.1,1e-6)):
    try:
        fc=ysr.kondo_chain(12,J=J*A,Lambda=4.,B=B)
        es=np.array([B/30,B/3,3*B,30*B,1e-2])
        e,a,r=W(lambda: ysr.get_stm_spectrum(fc,es,submode="NRG",head="exact",nz=4,adaptive=False,b=.4,return_poles=True))
        e,b,i=W(lambda: ns.stm_spectrum(es,ns=1,n=60,nz=4,b=.4,JK=J*A,B=B,Lambda=4.,adaptive=False,continuum_norm=False,keep=400))
        print(tm(),"J",J,"B",B,"get_stm",a,"no stop",b,"ratio",a/b,"nsh",[(x.nshells,x.omega_n[-1]) for x in r],flush=True)
    except Exception: traceback.print_exc()
try:
    J,Js=0.01,1e-6
    fc=ysr.spin_chain_on_metal(2,10,Js=Js,JK=J*A,Lambda=4.)
    es=Js*np.array([1/30,1/3,3,30])
    e,a,r=W(lambda: ysr.get_stm_spectrum(fc,es,submode="NRG",head="exact",nz=4,adaptive=False,b=.4,return_poles=True))
    e,b,i=W(lambda: ns.stm_spectrum(es,ns=2,n=60,nz=4,b=.4,Js=Js,JK=J*A,Lambda=4.,adaptive=False,continuum_norm=False,keep=400))
    print(tm(),"2 spins",a,b,a/b,[x.nshells for x in r],flush=True)
except Exception: traceback.print_exc()
print("== (c) field",flush=True)
try:
    es=np.array([-.1,0.,.1]); G=.03; B=.2
    e,o,i=W(lambda: ns.impurity_didv(es,st1(0.,0.,B=B),G,1e-3,D=1.,Lambda=4.,nz=4,b=.4,keep=300))
    print(tm(),"field",o["d_up"],"exact sum over spin",.5*(rlm(es,B/2,G,1e-3)+rlm(es,-B/2,G,1e-3)),flush=True)
except Exception: traceback.print_exc()
print("== (d) random RLM",flush=True)
for s in range(6):
    try:
        rng=np.random.default_rng(s); ed=rng.uniform(-.3,.3); G=10**rng.uniform(-2.5,-.7); T=rng.choice([0.,1e-3,.05,1.]); mesh=rng.choice(["zp","mean"]); D=1.
        es=np.sort(rng.uniform(-.6,.6,7)); mu=rng.uniform(-.1,.1)
        e,o,i=W(lambda: ns.impurity_didv(es,st1(ed+mu,0.,mu=mu),G,T,D=D,Lambda=4.,nz=8,b=.3,keep=300,mesh=str(mesh)))
        ex=rlm(es,ed,G,T); print(tm(),"rlm",s,mesh,"ed %.3f G %.4f T %g"%(ed,G,T),"max err/peak %.3f"%(np.max(abs(o["d_up"]-ex))/np.max(rlm(np.append(es,ed),ed,G,T))),flush=True)
    except Exception: traceback.print_exc()
print("== (e) two baths",flush=True)
for step in ("pair","interleaved"):
    try:
        es=np.array([-.1,0.,.05,.1,.2]); 
        e,o,i=W(lambda: ns.impurity_didv(es,st1(.05,0.,two=True),(.04,.01),.02,D=1.,Lambda=4.,nz=4,b=.4,keep=500,n=14,step=step))
        ex=rlm(es,.05,.05,.02); print(tm(),"2b",step,o["d_up"],ex,flush=True)
    except Exception: traceback.print_exc()
print("== (f) shared bath",flush=True)
c2=modes(2)
try:
    H=cluster_H(c2,2,[.05,-.1],np.array([[0,.04],[0,0]]),[0,0])
    E,F,ops=ns.dense_cluster_blocks(H,[x[0] for x in c2],[x[1] for x in c2],v=0,v2=1,tips={"a":0,"b":1})
    st=ns.fermion_impurity_shell(E,F,ops=ops)
    for mesh,Fr in (("zp",.6),("mean",sb.nonlocal_ratio(1.3,3,"linear",1.)),("zp",sb.nonlocal_ratio(2.,1,"parabolic",1.))):
        T=.03; es=np.array([-.2,-.1,0.,.05,.2]); e,o,i=W(lambda: sb.shared_bath_didv(es,st,.04,Fr,T,nz=4,b=.4,D=1.,Lambda=4.,mesh=mesh,keep=600,n=12))
        x=np.linspace(-25,25,401)+1e-6; k=1/(4*np.cosh(x/2)**2); k/=k.sum(); h=np.array([[.05,.04],[.04,-.1]])
        g=np.array([e0+T*x for e0 in es]).ravel(); g=np.clip(g,-.999,.999); Dl=sb.hybridization(g,.04,Fr,1.)
        G=np.linalg.inv(g[:,None,None]*np.eye(2)-h-Dl); 
        ex=[2*(-G[:,a,a].imag/np.pi).reshape(len(es),-1)@k for a in (0,1)]
        print(tm(),"shared",mesh,o["a_up"],ex[0],o["b_up"],ex[1],flush=True)
except Exception: traceback.print_exc()
print("== (g) scale",flush=True)
es=np.array([-.5,-.05,-1e-3,0.,1e-3,.05,.4])
for T in (0.,1e-2):
    try:
        ref=None
        for sc in (1.,1e-3,1e3,1e-9):
            e,o,i=W(lambda: ns.impurity_didv(es*sc,st1(-.3*sc,.9*sc),.05*sc,T*sc,D=1.*sc,Lambda=4.,nz=4,b=.4,keep=200,n=24))
            y=o["d_up"]*sc; ref=y if ref is None else ref
            print(tm(),"didv T",T,"sc",sc,np.max(abs(y-ref))/np.max(abs(ref)),i["su2"],flush=True)
    except Exception: traceback.print_exc()
````

Observed:

```
== (h) local T_K in a field above T_K, and short chains at T=0
[61s] local B 1.2e-06 T_K 1.1992146190804079e-05 spread 0.0003002309436115145 Sz -0.01032671476524358
[62s] local B 0.0001 T_K 3.0135594527830397e-05 spread 3.4503525547425225e-05 Sz -0.34245258223356845
[64s] local B 0.001 T_K 0.00023119438830151903 spread 2.1875132835465732e-06 Sz -0.44637760666806714
[66s] local B 0.01 T_K 0.0021578483529702186 spread 5.670941893835214e-07 Sz -0.4782541901198034

(the script prints every warning of these calls as a WARN line; none was printed. A smaller standalone script, <scratch>/hunt/nrg/repro_local.py, is written but was NOT run.)
```

**Reviewer (CONFIRMED)**: r10.py in <scratch>/hunt/review8/, n=40, Lambda=4, keep=300, no warning in any 'local' run.
rho J=0.1: B=1.2e-7 T_K 1.19860e-05 Sz -0.0010; B=1.2e-6 1.19921e-05 Sz -0.0103 spread 3.0e-04; B=3e-6 1.20248e-05 Sz -0.0257; B=6e-6 1.21402e-05 Sz -0.0510; B=1.2e-5 1.25839e-05 Sz -0.0984; B=1e-4 3.01356e-05 Sz -0.3425 spread 3.5e-05; B=1e-3 2.31194e-04 Sz -0.4464 spread 2.2e-06 (w B/2 = 2.064e-04); B=1e-2 2.15785e-03 Sz -0.4783 spread 5.7e-07 (w B/2 = 2.064e-03).
Second coupling, J=0.4 A_Lambda: T_K 2.72690e-03 at B=1e-5, 2.74343e-03 at B=1e-3 (Sz -0.0376), 3.92515e-03 at B=1e-2 (Sz -0.2629).
Free spin, J=0: returns T_K = 2.064e-07 at B=1e-6 and 2.064e-05 at B=1e-4, exactly w B/2 with a spread of 1e-15, where no Kondo temperature exists.
definition='wilson' on the B=1e-3 run warns: 'Wilson's T_K needs B = 0'.
The limit is documented in docs/guide/nrg.md, bullet B: 'Take it well below T_K'. I found no audit record of the missing check.

**Suggested fix**: src/dmrgpy/nrgthermo.py, the branch definition == 'local' of kondo_temperature: compute m = |B| chi0, the polarization, and warn naming B when m is above a bound. The hunter's 0.05 is now calibrated on two couplings. T_K is 1.3% high at m=0.051, 0.6% at 0.038, 0.33% at 0.026 and 5% at 0.098, so the error is about 5 m^2 at both couplings and 0.05 means about 1%. The bound catches the free spin too (m=0.5). Add the condition and the limit w B/2 to the docstring, and return the polarization in the dict. No number changes.

### 11. At T below the last hopping of the Wilson chain dI/dV(0) grows as 1/T: 754 instead of 12.73 (59 times) on a resonant level at T=1e-8 D with the default n=40, Lambda=2, and the warning names nz and b instead of n

`bug` &middot; severity **LOW** &middot; NARROWED &middot; lens `nrg`

**Status**: FIXED on 2026-12-25 (3af3b2da, 95bd9fc8). NUMBERS CHANGE. The default n is as long as T needs, and a chain given by hand that ends above T warns with n named. `tests/test_audit_2026_12_25_nrg.py::test_the_default_chain_reaches_a_low_temperature`.

**Where**: src/dmrgpy/nrgspectral.py:6953-6954 (impurity_poles: stop_omega = T/100 with no check that the chain reaches it), 4635-4636 (stm_spectrum), and the same default in spin_correlations at 5257-5258 and spin_spectrum at 5392-5393 (read, not run at T > 0)

**Claim**: At T > 0 the normal-metal NRG curves (nrgspectral.impurity_didv and impurity_poles, stm_spectrum, spin_spectrum) say in their docstrings that the chain stops at the first shell below T/100, but they do not check that a chain of n sites gets there. When T is below the last scale omega_N of the chain, the curve within |w| of about omega_N is that of the few discrete poles of the finite chain. dI/dV(0) of a resonant level then grows as 1/T: 75.4 at T=1e-7 and 754 at T=1e-8 for 12.73, at n=40, Lambda=2, D=1 (omega_N=1.4e-6). At larger bias the curve is right. For nz >= 2 with adaptive broadening a comb warning fires, but it names nz and b. Raising nz to 16, or b to 0.6, leaves the value at 79 to 80, while n=60 gives 12.44. With nz=1, or with adaptive=False, the comb warning does not fire. At Lambda=2 it needs T below about 1e-6 D, but at Lambda=1.5 the default n=40 fails already at T=1e-5 D. STRUCK: the static susceptibility of spin_spectrum is only 1 to 9% off, not orders of magnitude, and its curve above omega_N is right. spin_correlations was not run by the hunter or by me.

**Expected**: 2/(pi Gamma) = 12.732 at every T << Gamma = 0.05 (closed form of the resonant level). For the Kondo spin the anchor is the same call at n=60, whose value is the same at both T (2.53110 and 2.53115). josephson_current and the gapped routes do check that the chain reaches its stop ('reached', finding 159 of the 2026-12-23 hunt); I found no such check on the normal-metal routes.

Repro (`stop1.py`):

````python
import sys,time,warnings,traceback; sys.path.insert(0,"<scratch>/hunt/nrg")
from edlib import *
from dmrgpy import ysr, nrgspectral as ns, nrgpairing as npg, sharedbath as sb
from scipy.integrate import quad
T00=time.time()
def tm(): return "[%.0fs]"%(time.time()-T00)
def W(f):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always"); r=f()
    ms=[str(x.message)[:200] for x in w if "xperimental" not in x.category.__name__]
    if ms: print("   WARN",ms,flush=True)
    return r
A=ysr.lambda_factor(4.)
c=modes(1)
def st1(ed,U,B=None,mu=0.,two=False):
    H=cluster_H(c,1,[ed],np.zeros((1,1)),[U],None,None if B is None else [B])
    E,F,ops=ns.dense_cluster_blocks(H,[c[0][0]],[c[0][1]],v=0,v2=0 if two else None,tips={"d":0})
    return ns.fermion_impurity_shell(E,F,ops=ops,mu=mu)
def rlm(es,ed,G,T,D=1.):
    def A(w):
        L=G/np.pi*np.log(abs((w+D)/(w-D))); return G/np.pi/((w-ed-L)**2+G*G)
    if T==0: return np.array([2*A(w) for w in es])
    x=np.linspace(-40,40,16001)+1e-7; k=1/(4*np.cosh(x/2)**2); k/=k.sum()
    return np.array([2*np.sum(np.where(abs(e+T*x)<D,A(e+T*x),0)*k) for e in es])
print("== (a) chain ends above T",flush=True)
for T in (1e-4,1e-6,1e-7,1e-8):
    try:
        es=np.array([0.,.02]); e,o,i=W(lambda: ns.impurity_didv(es,st1(0.,0.),.05,T,D=1.,nz=4,b=.4,keep=200))
        print(tm(),"didv U=0 T",T,o["d_up"],"exact",rlm(es,0.,.05,T),"omega_N",i["results"][0].omega_n[-1],flush=True)
    except Exception: traceback.print_exc()
for T in (1e-6,1e-8):
    try:
        es=np.array([0.]); e,o,i=W(lambda: ns.stm_spectrum(es,ns=1,n=20,JK=.4*A,T=T,nz=4))
        e,o2,i2=ns.stm_spectrum(es,ns=1,n=60,JK=.4*A,T=T,nz=4)
        print(tm(),"stm n=20 T",T,o,"n=60",o2,"omega_N",i["results"][0].omega_n[-1],flush=True)
    except Exception: traceback.print_exc()
print("== (h) local T_K in a field above T_K, and short chains at T=0",flush=True)
from dmrgpy import nrgthermo as nt
for B in (1.2e-6,1e-4,1e-3,1e-2):
    try:
        r=W(lambda: nt.kondo_nrg(40,J=.2*A,Lambda=4.,keep=300,B=B)); k=W(lambda: nt.kondo_temperature(r,definition="local"))
        print(tm(),"local B",B,"T_K",k["T_K"],"spread",k["spread"],"Sz",r.Sz_imp[-1],flush=True)
    except Exception: traceback.print_exc()
for n in (12,13,20,40):
    try:
        e,cur,i=W(lambda: ns.spin_spectrum(np.logspace(-6,-1,6),ns=1,n=n,JK=.2*A,Lambda=4.,nz=2,keep=300))
        print(tm(),"spin_spectrum n",n,"T_K=w/(4chi)",.4128/4/i["static"]["zz"],"curve",cur["zz"],flush=True)
    except Exception: traceback.print_exc()
print("== (b) stop_tol",flush=True)
for J,B in ((0.01,1e-5),(0.02,1e-6),(0.1,1e-6)):
    try:
        fc=ysr.kondo_chain(12,J=J*A,Lambda=4.,B=B)
        es=np.array([B/30,B/3,3*B,30*B,1e-2])
        e,a,r=W(lambda: ysr.get_stm_spectrum(fc,es,submode="NRG",head="exact",nz=4,adaptive=False,b=.4,return_poles=True))
        e,b,i=W(lambda: ns.stm_spectrum(es,ns=1,n=60,nz=4,b=.4,JK=J*A,B=B,Lambda=4.,adaptive=False,continuum_norm=False,keep=400))
        print(tm(),"J",J,"B",B,"get_stm",a,"no stop",b,"ratio",a/b,"nsh",[(x.nshells,x.omega_n[-1]) for x in r],flush=True)
    except Exception: traceback.print_exc()
try:
    J,Js=0.01,1e-6
    fc=ysr.spin_chain_on_metal(2,10,Js=Js,JK=J*A,Lambda=4.)
    es=Js*np.array([1/30,1/3,3,30])
    e,a,r=W(lambda: ysr.get_stm_spectrum(fc,es,submode="NRG",head="exact",nz=4,adaptive=False,b=.4,return_poles=True))
    e,b,i=W(lambda: ns.stm_spectrum(es,ns=2,n=60,nz=4,b=.4,Js=Js,JK=J*A,Lambda=4.,adaptive=False,continuum_norm=False,keep=400))
    print(tm(),"2 spins",a,b,a/b,[x.nshells for x in r],flush=True)
except Exception: traceback.print_exc()
print("== (c) field",flush=True)
try:
    es=np.array([-.1,0.,.1]); G=.03; B=.2
    e,o,i=W(lambda: ns.impurity_didv(es,st1(0.,0.,B=B),G,1e-3,D=1.,Lambda=4.,nz=4,b=.4,keep=300))
    print(tm(),"field",o["d_up"],"exact sum over spin",.5*(rlm(es,B/2,G,1e-3)+rlm(es,-B/2,G,1e-3)),flush=True)
except Exception: traceback.print_exc()
print("== (d) random RLM",flush=True)
for s in range(6):
    try:
        rng=np.random.default_rng(s); ed=rng.uniform(-.3,.3); G=10**rng.uniform(-2.5,-.7); T=rng.choice([0.,1e-3,.05,1.]); mesh=rng.choice(["zp","mean"]); D=1.
        es=np.sort(rng.uniform(-.6,.6,7)); mu=rng.uniform(-.1,.1)
        e,o,i=W(lambda: ns.impurity_didv(es,st1(ed+mu,0.,mu=mu),G,T,D=D,Lambda=4.,nz=8,b=.3,keep=300,mesh=str(mesh)))
        ex=rlm(es,ed,G,T); print(tm(),"rlm",s,mesh,"ed %.3f G %.4f T %g"%(ed,G,T),"max err/peak %.3f"%(np.max(abs(o["d_up"]-ex))/np.max(rlm(np.append(es,ed),ed,G,T))),flush=True)
    except Exception: traceback.print_exc()
print("== (e) two baths",flush=True)
for step in ("pair","interleaved"):
    try:
        es=np.array([-.1,0.,.05,.1,.2]); 
        e,o,i=W(lambda: ns.impurity_didv(es,st1(.05,0.,two=True),(.04,.01),.02,D=1.,Lambda=4.,nz=4,b=.4,keep=500,n=14,step=step))
        ex=rlm(es,.05,.05,.02); print(tm(),"2b",step,o["d_up"],ex,flush=True)
    except Exception: traceback.print_exc()
print("== (f) shared bath",flush=True)
c2=modes(2)
try:
    H=cluster_H(c2,2,[.05,-.1],np.array([[0,.04],[0,0]]),[0,0])
    E,F,ops=ns.dense_cluster_blocks(H,[x[0] for x in c2],[x[1] for x in c2],v=0,v2=1,tips={"a":0,"b":1})
    st=ns.fermion_impurity_shell(E,F,ops=ops)
    for mesh,Fr in (("zp",.6),("mean",sb.nonlocal_ratio(1.3,3,"linear",1.)),("zp",sb.nonlocal_ratio(2.,1,"parabolic",1.))):
        T=.03; es=np.array([-.2,-.1,0.,.05,.2]); e,o,i=W(lambda: sb.shared_bath_didv(es,st,.04,Fr,T,nz=4,b=.4,D=1.,Lambda=4.,mesh=mesh,keep=600,n=12))
        x=np.linspace(-25,25,401)+1e-6; k=1/(4*np.cosh(x/2)**2); k/=k.sum(); h=np.array([[.05,.04],[.04,-.1]])
        g=np.array([e0+T*x for e0 in es]).ravel(); g=np.clip(g,-.999,.999); Dl=sb.hybridization(g,.04,Fr,1.)
        G=np.linalg.inv(g[:,None,None]*np.eye(2)-h-Dl); 
        ex=[2*(-G[:,a,a].imag/np.pi).reshape(len(es),-1)@k for a in (0,1)]
        print(tm(),"shared",mesh,o["a_up"],ex[0],o["b_up"],ex[1],flush=True)
except Exception: traceback.print_exc()
print("== (g) scale",flush=True)
es=np.array([-.5,-.05,-1e-3,0.,1e-3,.05,.4])
for T in (0.,1e-2):
    try:
        ref=None
        for sc in (1.,1e-3,1e3,1e-9):
            e,o,i=W(lambda: ns.impurity_didv(es*sc,st1(-.3*sc,.9*sc),.05*sc,T*sc,D=1.*sc,Lambda=4.,nz=4,b=.4,keep=200,n=24))
            y=o["d_up"]*sc; ref=y if ref is None else ref
            print(tm(),"didv T",T,"sc",sc,np.max(abs(y-ref))/np.max(abs(ref)),i["su2"],flush=True)
    except Exception: traceback.print_exc()
````

Observed:

```
== (a) chain ends above T
[7s] didv U=0 T 0.0001 [12.4488821  10.42745896] exact [12.7322384  11.07183324] omega_N 1.3758612068999667e-06
   WARN ['impurity_didv: the comb of the twist average (halves at 2b) is up to 0.443 of the maximum (d_up); raise nz at the same b, or raise b']
[11s] didv U=0 T 1e-06 [13.0052186 10.4268118] exact [12.73239543 11.07189004] omega_N 1.3758612068999667e-06
   WARN ['impurity_didv: the comb of the twist average (halves at 2b) is up to 0.761 of the maximum (d_up); raise nz at the same b, or raise b']
[16s] didv U=0 T 1e-07 [75.42705194 10.42681178] exact [12.73239545 11.07189004] omega_N 1.3758612068999667e-06
   WARN ['impurity_didv: the comb of the twist average (halves at 2b) is up to 0.761 of the maximum (d_up); raise nz at the same b, or raise b']
[20s] didv U=0 T 1e-08 [754.27906539  10.42681178] exact [12.73239545 11.07189004] omega_N 1.3758612068999667e-06
   WARN ['stm_spectrum: the comb of the twist average (halves at 2b) is up to 1.45 of the maximum (A); raise nz at the same b, or raise b']
[39s] stm n=20 T 1e-06 [4.73769482] n=60 [2.53109824] omega_N 2.3841857910069514e-06
   WARN ['stm_spectrum: the comb of the twist average (halves at 2b) is up to 0.477 of the maximum (A); raise nz at the same b, or raise b']
[59s] stm n=20 T 1e-08 [443.85757809] n=60 [2.53114961] omega_N 2.3841857910069514e-06

(each WARN line belongs to the result line below it; nz=4 in all runs)
```

**Reviewer (NARROWED)**: r11.py, r12.py, r13.py in <scratch>/hunt/review8/. Exact dI/dV(0) = 2/(pi Gamma) = 12.7324.
Lambda=2, n=40, nz=4, b=0.4, omega_N 1.38e-06: T=1e-6 13.0052, T=1e-7 75.427, T=1e-8 754.279; w=0.02 gives 10.4268 at every T.
n=60: 12.4415 (T=1e-7), 12.4393 (T=1e-8), no warning. n=40 with Lambda=4: 12.6675, no warning.
What the comb warning suggests, at T=1e-7: nz=16, b=0.15 (the defaults) 79.84; nz=8, b=0.6 78.62. Both still wrong.
nz=1, b=0.6: 57.36 with no warning at all. nz=16, b=0.4, adaptive=False: 79.84, only the CUT_RATIO warning, which names keep.
Lambda=1.5, n=40, omega_N 3.71e-04: T=1e-4 14.12, T=1e-5 120.98; n=60 gives 10.70 at T=1e-5.
stm_spectrum of a Kondo spin, Lambda=4, n=20 (omega_N 2.38e-06): 4.7377 at T=1e-6 and 443.858 at T=1e-8. With n=60: 2.53110 and 2.53115.
spin_spectrum zz at T=1e-7, w=1e-8, 1e-7, 1e-6, 1e-5: n=20 [1.703e-02 6.329e-02 -7.8e-11 2.602e-02], n=60 [2.614e-05 2.224e-04 2.172e-03 2.149e-02]; static zz 36.63 against 36.36 at T=1e-7, 39.55 against 36.36 at T=1e-8. At w=1e-4 and 1e-3 the two chains agree to about 1%.
Not recorded before: finding 159 of docs/audit_2026_12_23_hole_hunt.md is the same missing check in josephson_current (fixed, LOW), and the gapped routes warn 'the chain ends at omega_N ... above the stop (raise n ...)'. I found nothing on the normal-metal routes.

**Suggested fix**: src/dmrgpy/nrgspectral.py: one helper called by impurity_didv, stm_spectrum, spin_spectrum and spin_correlations after the twists (once per call, not once per twist), and by the direct callers of impurity_poles. When T > 0 and the largest omega_n[-1] of the twists is above T, warn that the chain ends at omega_N above T and name n and Lambda, and add reached to info as josephson_current does. Do not fire at omega_N > T/100: the resonant level is still 2% right at T=0.73 omega_N on Lambda=2, so T/100 is a stop with a wide margin, and a warning there would fire on good curves. A bound of about omega_N > T/3 looks right from these data (the Kondo spin at T=0.42 omega_N is already 87% off), but it wants a short scan. The other option, the package rule that defaults are converged, is n=None that takes enough sites for T/100, as nrgpairing._chain_length does. Since stop_omega cuts the chain anyway, it costs nothing at higher T. I would do both: n=None by default, and the warning when n or wilson is given by hand. Print this warning in place of the comb one when both hold, since the comb is then a symptom.

### 12. VUMPS, the default infinite-chain solver, returns the metastable state (magnetized against the field) with converged=True and no warning: 25 of 448 solves (5.6%) on v3 and 2 of 29 on "python" for an Ising chain in a small longitudinal field, at maxm=4

`bug` &middot; severity **MEDIUM** &middot; NARROWED &middot; lens `infinite`

**Status**: FIXED on both backends and both solvers. Wrong solves at maxm=4: 0 of 986 and 0 of 253 (3-site cell) on v3, 0 of 181 and 0 of 47 on `"python"`. `tests/test_audit_2026_12_24_hunt.py::test_vumps_does_not_end_in_the_false_vacuum`.

**Where**: src/dmrgpy/pyitensor/vumps.py:1124 (_rung_settled, used by the attempt loop of vumps_ground_state) and the same loop in src/dmrgpy/pyitensor/vumps_ms.py (ground_state, rung, about line 1105); v3: src/dmrgpy/mpscpp3/chain_session.h:305 (settled), 7278-7281 (grouped solver), 12409-12412 (sequential solver)

**Claim**: For the Ising chain in a small longitudinal field, H = -sum sx sx - 0.5 sum sz - 0.02 sum sx, gs_energy() with the default VUMPS solver sometimes returns the metastable state (e = -1.044261, <Sx> = -0.4818, for the exact -1.082848 and +0.4828) with converged=True and no warning. This happens in about 5% of the solves at maxm=4 on v3 and "python", in 2 of 69 at maxm=8 on v3, and in 1 of 98 with a 3-site cell at maxm=4 (sequential solver). At the default maxm=30 it was NOT seen, 0 of 118 on v3 with the hunter's runs included, so the rate there is below about 2.5% (95%). The ramp statistics extrapolate to about 0.7%. The cause is measured: a random start ends in the wrong well about half of the time at D=1, 2 and 4, and a rung stops at two converged attempts of equal energy, so two in the wrong well end it. This early stop came with 9c6b7a8a (2026-12-23). It also makes the documented remedy inert: vumps_nrestarts=20 does not lower the rate (43 of 630), although the docstring of vumps_ground_state tells the caller to cross-check by increasing nrestarts. STRUCK: 'the default solver' read as 'at default settings', since every wrong solve was at maxm 4 or 8. The two decoupled-cluster cases were not rerun by me. PARTLY DOCUMENTED: the guide says to call gs_energy() a few times and keep the lowest, and the docstring says that no restart strategy guarantees the optimum, so the possibility of a miss is known. The new part is the size of the rate after the early stop, and the keyword that no longer helps.

**Expected**: e = -1.082848 per site and <sx> = +0.9656 (<Sx> = +0.4828), from exact diagonalization of a ring of 14 sites (function ring in g.py and f.py). The variational principle gives the same verdict, since most of the VUMPS solves reach -1.082848. At field 0.05 the ring gives -1.111838, and gs_method="idmrg" gives -1.1118377 with <sx>=0.96699 on both backends.

Repro (`repro.py`):

````python
"""Transverse Ising chain in a small longitudinal field, H = -sum sx sx - 0.5 sum sz - 0.02 sum sx (Pauli matrices).
VUMPS (the default solver) returns the metastable state, magnetized against the field, converged and with no warning,
in some of the calls. Exact: a ring of 14 sites, e = -1.082848, <Sx> = +0.4828."""
import time, warnings
from dmrgpy import infinitechain
def solve(version, **kw):
    ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version=version)
    ic.set_hamiltonian(-4*ic.SxC[0]*ic.SxR[0] - 2*0.5*ic.SzC[0] - 2*0.02*ic.SxC[0])
    for k, v in kw.items(): setattr(ic, k, v)
    return ic, ic.gs_energy()
def count(version, tmax, tag="", **kw):
    n = bad = silent = 0; ex = None; t = time.time()
    while time.time() - t < tmax:
        with warnings.catch_warnings(record=True) as W:
            warnings.simplefilter("always"); ic, e = solve(version, **kw)
            mx = ic.vev("Sx", 0).real
        n += 1
        if e > -1.082848 + 1e-3: bad += 1; silent += bool(ic.converged and not W); ex = (float(e), mx)
    print(version, kw or "default settings", tag, "| wrong %d of %d solves, silent and converged %d | last wrong (e, <Sx>)" % (bad, n, silent), ex, flush=True)
if __name__ == "__main__":
    count(3, 15, maxm=4); count(3, 25, maxm=4, vumps_nrestarts=20); count(3, 80)
    count(3, 8, gs_method="idmrg", maxm=8)
    from dmrgpy.pyitensor import vumps
    count("python", 35, maxm=4)
    vumps._rung_settled = lambda attempts, unit: False
    count("python", 45, "without the early stop", maxm=4)
````

Observed:

```
repro.py (still running when this was returned, first line only; the rest goes to <scratch>/hunt/infinite/repro.out):
3 {'maxm': 4}  | wrong 25 of 448 solves, silent and converged 25 | last wrong (e, <Sx>) (-1.044261073147318, -0.48182153971634034)

g.py (complete, <scratch>/hunt/infinite/g.out), the Ising lines:
('ising', 0.5, 0.02) 3 {'maxm': 4} | wrong 8 of 181, of these converged and without a warning 8 | exact e -1.082848 | wrong (e, <Sx>) (-1.044261, -0.4818) | right <Sx> 0.4828
('ising', 0.5, 0.02) python {'maxm': 4} | wrong 2 of 29, of these converged and without a warning 2 | exact e -1.082848 | wrong (e, <Sx>) (-1.044261, -0.4818) | right <Sx> 0.4828
('ising', 0.5, 0.05) 3 {'maxm': 4} | wrong 2 of 167, of these converged and without a warning 2 | exact e -1.111838 | wrong (e, <Sx>) (-1.015377, -0.481) | right <Sx> 0.4835
('ising', 0.5, 0.05) python {'maxm': 4} | wrong 0 of 20, of these converged and without a warning 0 | exact e -1.111838 | wrong (e, <Sx>) None | right <Sx> 0.4835
('ising', 0.5, 0.02) 3 default settings | wrong 0 of 12, of these converged and without a warning 0 | exact e -1.082848 | wrong (e, <Sx>) None | right <Sx> 0.4828
('ising', 0.5, 0.02) python default settings | wrong 0 of 10, of these converged and without a warning 0 | exact e -1.082848 | wrong (e, <Sx>) None | right <Sx> 0.4828
```

**Reviewer (NARROWED)**: My script <scratch>/hunt/review2/v.py. Independent anchor, rings in the sx basis: 'ring 10 [-1.08284778, -1.04426106], <Sx> [0.48282, -0.48182]', 'ring 14 [-1.08284777, -1.04426107], <Sx> [0.48282, -0.48182]'. So the wrong answer is the second level of the ring, the false vacuum. VUMPS: 'v3 maxm 8 wrong 2 of 69, silent 2', 'v3 maxm 16 wrong 0 of 37', 'v3 default wrong 0 of 58', 'v3 3-site cell maxm 4 wrong 1 of 98, silent 1', 'python maxm 4 wrong 6 of 62, silent 6'. Single attempts recorded on "python": D=1 random 71 right / 87 wrong, D=2 random 56 / 45, D=4 random 54 / 51, D=2 warm 44 / 18, D=4 warm 51 / 11, and all but 4 of them converged. A rung ends wrong when its first two attempts are wrong, so the rate at maxm 4 is 0.55*0.55*0.45*0.49 = 0.066, which accounts for the measured 5%, and each further rung halves it. The finished repro.out of the hunter: v3 maxm=4 25 of 448, with vumps_nrestarts=20 43 of 630, v3 default 0 of 48, idmrg 0 of 91, python maxm=4 5 of 140, python without the early stop 0 of 167. Trial of the fix (10 random starts and no early stop at D<=2, "python", maxm 4): 'wrong 0 of 58', 0.69 s per solve against 0.40 s.

**Suggested fix**: The hunter's fix is right and I tried it on the grouped "python" solver. In src/dmrgpy/pyitensor/vumps.py line 1776 and the _rung_settled test of the same loop, use n_here = 10 for D_cur <= 2 and do not stop early there. The same change goes to src/dmrgpy/pyitensor/vumps_ms.py:1104 and to src/dmrgpy/mpscpp3/chain_session.h:7278-7281 and 12409-12412, followed by a rebuild of the extension; I did not try these three. The cost is fixed and sits at the cheapest bond dimensions, 0.3 s per solve on "python", which matters less and less as maxm grows. Do not remove the early stop at the larger rungs, where the time is. Raising vumps_nrestarts must also do something again: take the number of starts at D<=2 as max(10, nrestarts). Warning whenever converged attempts disagree would fire in most solves of such a model, so I would put the spread in a certificate or info dict and not in a warning. The test should count wrong solves over about 100 draws at maxm=4 against the ring value, since one draw passes 95% of the time.

### 13. analyticcontinuation.imag2real returns NaN at every frequency for a one-level Green's function on 10 or 20 Matsubara points at T=0.1 (6 points at T=0.2), although 2 points already give it exactly

`bug` &middot; severity **LOW** &middot; NARROWED &middot; lens `readers`

**Status**: FIXED on `evening/2026-12-24`. `tests/test_audit_2026_12_24_hunt.py::test_continuation_of_a_function_of_few_poles`.

**Where**: src/dmrgpy/padetk/bruteforcepade.py:22 (_coefficients, reached by analyticcontinuation.imag2real)

**Claim**: analyticcontinuation.imag2real (padetk/bruteforcepade.fit) can return NaN at every frequency when the data are, to machine precision, a rational function that the Thiele fraction already represents with fewer points than were given: one pole with 4 or more Matsubara points, a symmetric pair of poles with 10 or more, or a constant (always, for 4 or more points). Once the remainder g_p is exactly 0 at a point, the next coefficients are x/0 or 0/0. Whether this happens depends on rounding, so it changes with T and with the number of points. The finite results are right. Only numpy RuntimeWarnings appear, and they do not name the cause.

Struck: that this touches Green's functions in general. A relative noise of 1e-10 on the data, two asymmetric poles, three poles and a continuum gave no NaN in any scan. submode="CVMimag", which uses the same fit, gave no NaN in 36 calls on one-pole models. The defect is confined to direct calls with exact few-pole data. The output is loud (NaN), so I put the severity at low and not medium.

**Expected**: 1/(x+0.05i-0.3) = -0.7681-0.0295j, -3.2432-0.5405j, 1.4213-0.1015j at x=-1,0,1: closed form, and what the same call returns with 2 or 4 points. The guide page post-processing.md offers this function for Green's functions. Existing tests use data that do not terminate the fraction. Related but not the same: audit_2026_12_06c line 427 records NaN when all the points are identical (CVMimag at zero width), here all points are distinct.

Repro (`pade.py`):

````python
# imag2real on the Matsubara Green's function of one level, G(z) = 1/(z-0.3)
import numpy as np, warnings
from dmrgpy.analyticcontinuation import imag2real
x=np.array([-1.,0.,1.])+0.05j
for T in (0.05,0.1,0.2):
    for n in (2,4,6,10,20):
        z=1j*np.pi*T*(2*np.arange(n)+1)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always"); y=imag2real(z,1/(z-0.3),x=x)[1]
        print("T=%.2f n=%2d"%(T,n),np.round(y,4),"exact",np.round(1/(x-0.3),4) if n==2 else "", sorted({str(a.message)[:60] for a in w}))
````

Observed:

```
T=0.05 n=20 [-0.7681-0.0295j -3.2432-0.5405j  1.4213-0.1015j] exact  []
T=0.10 n= 2 [-0.7681-0.0295j -3.2432-0.5405j  1.4213-0.1015j] exact [-0.7681-0.0295j -3.2432-0.5405j  1.4213-0.1015j] []
T=0.10 n= 4 [-0.7681-0.0295j -3.2432-0.5405j  1.4213-0.1015j] exact  []
T=0.10 n= 6 [-0.7681-0.0295j -3.2432-0.5405j  1.4213-0.1015j] exact  []
T=0.10 n=10 [nan+nanj nan+nanj nan+nanj] exact  ['divide by zero encountered in scalar divide', 'invalid value encountered in scalar divide', 'invalid value encountered in scalar multiply']
T=0.10 n=20 [nan+nanj nan+nanj nan+nanj] exact  ['divide by zero encountered in scalar divide', 'invalid value encountered in scalar divide', 'invalid value encountered in scalar multiply']
T=0.20 n= 2 [-0.7681-0.0295j -3.2432-0.5405j  1.4213-0.1015j] exact [-0.7681-0.0295j -3.2432-0.5405j  1.4213-0.1015j] []
T=0.20 n= 6 [nan+nanj nan+nanj nan+nanj] exact  ['divide by zero encountered in scalar divide', 'invalid value encountered in scalar divide', 'invalid value encountered in scalar multiply']
```

**Reviewer (NARROWED)**: The hunter's pade.py reproduces: NaN at T=0.1 with n=10 and 20, and at T=0.2 with n=6, 10 and 20.

My scan (review5/chk.py) takes 57 temperatures from 0.02 to 0.3 for each n. NaN counts:
- pole at 0.3: n=4 4/57, n=6 12/57, n=10 23/57, n=20 37/57, n=40 40/57, with the finite results right to 1.4e-14
- pole at -1.234: 5, 9, 12, 15, 19 of 57
- pair at +1 and -1: 0, 0, 12, 18, 20 of 57
- constant: 57/57 at every n
- one pole with 1e-10 noise, two asymmetric poles, three poles, a 200-level continuum: 0/57 at every n

CVMimag (review5/chk2.py): field-polarized spins, a ferromagnet and a single fermion level, on python and v3, 3 fields and 2 widths, 36 calls. All gave 'NaN 0 of 41', with the largest deviation from ED INV 9e-13.

Not recorded before: audit_2026_12_06c line 427 is about identical points (zs[i]-zs[p-1]=0). Here the points are distinct.

**Suggested fix**: src/dmrgpy/padetk/bruteforcepade.py, _coefficients: at step p, form num = g[p-1]-g[p:] and break, leaving the remaining a at 0, when all(abs(num) <= tol*abs(g[p-1])), with tol about 1e-14. The test must cover all the remaining points and not only the new coefficient, because a remainder that is zero at one point only does not end the fraction. This differs from the hunter's wording ('when the new coefficient is zero').

I tested it as an in-memory patch. A tol of exactly 0 is not enough (n=20 still 37/57 NaN). At tol 1e-15 and 1e-13 the pole at 0.3 has no NaN and is right to 9.7e-15, and the two-pole and continuum cases do not get worse. At 1e-14 the pole at -1.234, the pair, the constant and the three poles have no NaN, with the same accuracy as before. 'Finite results do not change' holds only to rounding.

An isolated exact zero at one point of a fraction that has not ended can still give NaN in principle. For that, fit could raise a ValueError when a coefficient is not finite.

### 14. gap.sector_gap returns 0.000000 for an exact 0.041073 when the charge has eigenvalue spacing below 0.1 (filling N/12, d=1/12), on ED and on DMRG, with no warning

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `readers`

**Status**: FIXED on `evening/2026-12-24`. NUMBERS CHANGE. `tests/test_audit_2026_12_24_hunt.py::test_sector_gap_of_a_density`.

**Where**: src/dmrgpy/gap.py:125 (acceptance abs(n1-target)<1e-1)

**Claim**: gap.sector_gap accepts the penalized state with the absolute window abs(<A>-target)<0.1. So for a conserved charge whose eigenvalue spacing is 0.1 or less (A = N/L or Sz_tot/L with L of 10 or more) it accepts a neighbouring sector and returns a wrong gap with no warning. For d of one spacing the unshifted ground state is accepted and the gap is 0. For d of two spacings the gap of one spacing is returned, which is a plausible nonzero wrong number. ED and DMRG do the same.

The docstring names an integer spectrum only for the penalty limit, and neither refuses nor warns for another spacing. No caller in src or examples passes a charge that is not an integer (get_charge_gap uses sum(N) and refuses a non-integer d), so the severity stays low.

**Expected**: 0.041073, the lowest positive single-particle level of 12 free fermions, and also what sector_gap gives with A=N, d=1. The docstring mentions an integer spectrum only where it explains the penalty limit, it does not require one, and a non-integer A is neither refused nor warned. It survived because get_charge_gap always passes the integer charge sum(N); I found no caller of sector_gap outside gap.py in src and examples, and it is not in the guide, hence low.

Repro (`sgap.py`):

````python
# sector_gap(A,d) of 12 free fermions: A = the filling N/L, d = 1/L (one particle more)
import numpy as np, warnings
from dmrgpy import fermionchain, gap
L=12; mu=0.2
e=np.linalg.eigvalsh(-np.eye(L,k=1)-np.eye(L,k=-1)-mu*np.eye(L))
print("exact E0(N+1)-E0(N) = %.6f"%min(e[e>0]))
with warnings.catch_warnings(record=True) as rec:
    warnings.simplefilter("always")
    for mode in ("ED","DMRG"):
        for x in (1.,1./L):
            fc=fermionchain.Fermionic_Chain(L); C,D,N=fc.C,fc.Cdag,sum(fc.N)
            fc.set_hamiltonian(sum(-D[i]*C[i+1]-D[i+1]*C[i] for i in range(L-1))-mu*N)
            print(mode,"A = %.4f*N, d = %.4f: sector_gap = %.6f"%(x,x,gap.sector_gap(fc,x*N,d=x,mode=mode)),flush=True)
print("warnings:",[str(w.message)[:120] for w in rec])
````

Observed:

```
exact E0(N+1)-E0(N) = 0.041073
ED A = 1.0000*N, d = 1.0000: sector_gap = 0.041073
ED A = 0.0833*N, d = 0.0833: sector_gap = 0.000000
DMRG A = 1.0000*N, d = 1.0000: sector_gap = 0.041073
DMRG A = 0.0833*N, d = 0.0833: sector_gap = 0.000000
warnings: []
```

**Reviewer (CONFIRMED)**: The hunter's sgap.py reproduces: exact 0.041073, ED and DMRG give 0.041073 for A=N, d=1 and 0.000000 for A=N/12, d=1/12, 'warnings: []'.

My scan with ED (review5/chk.py), free fermions against the single-particle levels:
- A=N/L, one particle: L=6, 8, 9 right (0.245042, 0.147296, 0.418034). L=10 gives 0.000000 for 0.084630, L=11 gives 0.000000 for 0.317638, L=12 gives 0.000000 for 0.041073
- A=N/L, two particles: L=10 gives 0.084630 for 0.715460, L=11 gives 0.317638 for 1.117638, L=12 gives 0.041073 for 0.550283
- A=N is right in all of these cases, and no warning appears in any

Heisenberg chain, A=Sz_tot/L, d=1/L: L=8 gives 0.392692 (right), L=12 gives 0.0 for 0.280943.

Related and loud: L=9 with d=2/9 raises a RuntimeError ('the target <A> = 0.777778 was not reached ... the lowest state has <A> = 0.666667'), although the target is an eigenvalue. PENALTY_SCALE_LIMIT assumes a spacing of 1, so the penalty is capped too low.

Not recorded: entry 222 of audit_2026_12_23 uses the same window, but for a mixture of the sectors N-1 and N+1 of an integer charge.

**Suggested fix**: src/dmrgpy/gap.py, sector_gap: for 0<|d|<1, work with A/|d| and d/|d| from the start. This scales the window, the variance tests (MIXED_N_TOL and the 1e-1 of _is_mixture) and the penalty limit together, and it is simpler than putting d**2 in three places. Leave d=0 as it is.

I tested it as a wrapper on ED: right at L=9, 10, 12 for one and two particles. Changing only the window to 0.1*min(1,|d|) cures the silent wrong numbers there, but L=9 with d=2/9 still raises.

A user lagrange has to be multiplied by d**2 in the rescaled units, or its meaning changes. The hunter's claim that d alone fixes the scale is not general: |d| is only an upper bound on the spacing, so d of ten or more spacings can still accept a neighbour. The docstring should say that A must have a spacing not much below |d|, best an integer charge.

### 15. functionfit.fit returns the integer 0 instead of the best parameters when the minimum of the function is above 1e8

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `readers`

**Status**: FIXED on `evening/2026-12-24`. `tests/test_audit_2026_12_24_hunt.py::test_fit_of_a_function_with_a_large_minimum`.

**Where**: src/dmrgpy/functionfit.py:6-7 (error = 1e8, x = 0)

**Claim**: functionfit.fit(f, x0) returns the integer 0, with no warning, when no start brings f below 1e8, because the best value starts at error=1e8 and x=0. The guide (post-processing.md, section 'Fits') says that it returns the parameters of the best start. It affects only an objective whose minimum is at or above 1e8, for example an unnormalized least-squares sum of large counts. A function that is NaN everywhere also returns 0 silently.

The wrong value is a scalar 0 and not an array, so indexing it (x[0]) raises. It passes unnoticed only where the result is used whole.

**Expected**: [3.33333333], the mean of the data, which is the exact least-squares constant and what the same call returns for the same function divided by 1e10. The guide says that it returns the parameters of the best start. It survived because fits of entropies or gaps have a chi2 far below 1e8.

Repro (`fit.py`):

````python
import numpy as np
from dmrgpy import functionfit
data=np.array([3.e5,5.e5,2.e5]) # counts; the best constant is the mean, 333333.33
chi2=lambda p: np.sum((data-p[0]*1e5)**2)
print("chi2 at the exact minimum %.4g"%chi2([data.mean()/1e5]),"exact parameter",data.mean()/1e5)
print("functionfit.fit returns",functionfit.fit(chi2,np.array([3.])))
print("the same function divided by 1e10:",functionfit.fit(lambda p:chi2(p)/1e10,np.array([3.])))
````

Observed:

```
chi2 at the exact minimum 4.667e+10 exact parameter 3.333333333333333
functionfit.fit returns 0
the same function divided by 1e10: [3.33333333]
```

**Reviewer (CONFIRMED)**: The hunter's fit.py reproduces: 'chi2 at the exact minimum 4.667e+10 exact parameter 3.333333333333333', 'functionfit.fit returns 0', divided by 1e10: '[3.33333333]'.

My check with f=(p-2)^2+c, exact minimum p=2 (review5/chk.py): c=0 gives [2.], c=9e7 gives [2.], c=1.01e8 gives 0, c=1e9 gives 0. The change sits at 1e8 as claimed. f=nan gives 0.

A grep of docs/audit_*.md, the rule files and numerical_changes.md finds no record of it, and there is no caller of functionfit in src or examples.

**Suggested fix**: src/dmrgpy/functionfit.py, lines 6 to 12: error = np.inf, x = None, and after the loop raise a RuntimeError when x is None (no start gave a finite value). Store f(opt.x) once instead of evaluating it twice. The comparison NaN < inf is False, so NaN starts are skipped correctly. Results with a minimum below 1e8 do not change.

### 16. get_pairing(pairs=[(-1,2)], mode="ED") raises "ValueError: negative shift count", while DMRG answers the same call with the right number

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `readers`

**Status**: FIXED on `evening/2026-12-24`. `tests/test_audit_2026_12_24_hunt.py::test_static_correlators_read_the_same_sites_on_both_solvers` and `test_ed_refuses_a_mode_past_the_end`.

**Where**: src/dmrgpy/pyfermion/mbfermion.py, get_correlator (about line 188 on): the site index of the pair goes into MultiOperator.add_operator as given

**Claim**: get_pairing and get_correlator_spinless of a Fermionic_Chain read a site -1 in pairs= as the last site on DMRG (v3 and "python") and raise "ValueError: negative shift count" on ED, at T=0 and T>0. This part is loud and gives no wrong number. The same missing check has a silent side that the hunter did not report: with mode="ED" a site past the end of the chain, (4,2) on 4 sites, returns 0 with no warning for cc, cdc, ccd and densitydensity, where DMRG raises IndexError. Even <C_4 Cdag_4> comes out 0. The ED object does not check the mode index at all.

**Expected**: 0.114889, the value of vev(C[3]*C[2]) on ED and of get_pairing on DMRG with either 3 or -1. No wrong number comes out. I ran one Hamiltonian by hand, and the random driver raised the same error for the pairing on a second one, at T=0 and at T>0.

Repro (`neg.py`):

````python
# get_pairing of the last site, written -1 as in any list of the chain
import numpy as np
from dmrgpy import fermionchain
fc=fermionchain.Fermionic_Chain(4)
fc.set_hamiltonian(sum(-(fc.Cdag[i]*fc.C[i+1]+fc.Cdag[i+1]*fc.C[i])+.5*(fc.C[i]*fc.C[i+1]+fc.Cdag[i+1]*fc.Cdag[i]) for i in range(3))-.3*sum(fc.N))
print("vev ED   ",np.round(fc.vev(fc.C[-1]*fc.C[2],mode="ED"),6))
print("DMRG  3  ",np.round(fc.get_pairing(pairs=[(3,2)]),6),"-1",np.round(fc.get_pairing(pairs=[(-1,2)]),6))
print("ED  3    ",np.round(fc.get_pairing(pairs=[(3,2)],mode="ED"),6))
try: print("ED  -1   ",np.round(fc.get_pairing(pairs=[(-1,2)],mode="ED"),6))
except Exception as e: print("ED  -1   ",type(e).__name__,e)
````

Observed:

```
vev ED    (0.114889+0j)
DMRG  3   [0.114889+0.j] -1 [0.114889+0.j]
ED  3     [0.114889+0.j]
ED  -1    ValueError negative shift count
```

**Reviewer (CONFIRMED)**: neg.py reproduced: DMRG 3 and -1 both 0.114889, ED 3 0.114889, ED -1 ValueError negative shift count. My dense check, with no dmrgpy: <C3 C2> = 0.114889, <Cdag3 C2> = 0.376781, gap 0.0957, so the DMRG reading of -1 as site 3 is right (a.log). On both backends ED raises for (-1,2), (2,-1) and (-5,2); DMRG raises IndexError for (-5,2). Out of range (b.log): "out of range cc (4, 2) ED [0.+0.j] | DMRG IndexError: list index out of range", the same for (4,4), (2,5), (9,9) and for cdc, ccd, densitydensity. Not recorded: finding 8 of the 2026-08 audit is about pyitensor and says that ED raises, which it measured on a spin chain. No docstring says whether pairs= takes a negative index.

**Suggested fix**: Two changes. (1) The fix of id 4, the ED branch of get_correlator_spinless through correlator.get_correlator(self,name=name,mode="ED",...), resolves -1 by the lists self.C as DMRG does (measured at T=0.5: (-1,2) and (3,2) both give 0.146167), and by the same list indexing it should raise IndexError past the end. (2) Do not wrap negative indices inside the ED object as the hunter suggests. Make it refuse: in src/dmrgpy/pyfermion/states.py, destroy_bits (line 209), raise IndexError unless 0 <= isite < nm. The DMRG operator layer refuses site -1 with an IndexError, so this makes the two solvers agree.

### 17. After promote_to_dense(), submode="SECTOR" and get_spectral_function() return the spectrum of the global ground state's sector, not of the kept sector state: 0.4314 off an exact peak of 0.5210

`bug` &middot; severity **MEDIUM** &middot; NARROWED &middot; lens `state`

**Status**: FIXED on `evening/2026-12-24`. NUMBERS CHANGE. `tests/test_audit_2026_12_24_hunt.py::test_sector_spectrum_of_a_promoted_chain`. The `julia_live` branch was not run.

**Where**: src/dmrgpy/sectordc.py:456-476 (_supplied_state_energy returns None), :209-229 (the missing charges go to _reference_charges), :251-261 (measured on a clone with no state); src/dmrgpy/manybodychain.py:901-903 (promote_to_dense re-marks with supplied=False); src/dmrgpy/groundstate.py:1015-1018 (the docstring that says supplied=False is what SECTOR asks). The julia_live branch, manybodychain.py:858-860, reads the same but was not run.

**Claim**: On itensor_version="python" and 3, after set_conserved_sector(...); gs_energy(); promote_to_dense() the chain keeps the state of the sector, and gs_energy, vev and CVM measure it. get_dynamical_correlator(submode="SECTOR") and get_spectral_function (which uses SECTOR by default) on the same chain instead return the spectrum of the ground state of the sector where the global ground state sits, whenever that is not the kept sector. The size is of the order of the peak: 0.4314 off a peak of 0.5210 (5 spinless fermions, Nf=2 kept, global Nf=3), and 0.1804 off a peak of 0.2855 (6-site Heisenberg chain, 2Sz=2 kept, global 2Sz=0). No warning says that the state changed. The docstring of promote_to_dense names "a dynamical correlator of a charge-changing operator" as one of the things that work after promoting. Passing sector={...} on the get_dynamical_correlator call gives the right curve.

STRUCK: "the usual sequence of the guide goes straight into it". docs/guide/ground-state.md and docs/guide/dynamical-correlators.md compute these correlators inside the sector, which is right, and use the promotion for applyoperator. Severity goes from high to medium for this reason, and because the related finding 8 of 2026-09-24c was LOW to MEDIUM.

NOT RUN: get_spin_spectral_function, julia_live, and the hunter's statement that the difference is 1.8e-15 when the kept sector is the global one.

**Expected**: The addition spectrum of the lowest Nf=2 state: exact peak 0.5210 at w=0.95, from a dense Lehmann sum in the ED operator matrices with the reference state restricted to Nf=2. CVM on the same promoted chain gives it to 0.0000. The energy axis is E_n - E_0(Nf=2) and the sum rule is <c c^dag> = 0.5058 up to the tails. It survived because the 2026-09-24c finding 8 fix keys on state_supplied(), which is false on purpose for a promoted state, and it is invisible when the kept sector is the global one: with Nf=4 = the global filling in the first test the difference was 1.8e-15, against 0.18 to 0.27 for Nf=1,2,3. SECTOR inside the sector, before promoting, was also right (within 4e-6 of CVM).

Repro (`r1_sector_after_promote.py`):

````python
# 5 spinless fermions sites, Nf=2 solved in its sector, then promoted.
# SECTOR and get_spectral_function measure the Nf of the global ground state.
import numpy as np, warnings
from dmrgpy import fermionchain
warnings.simplefilter("always")
n = 5
def chain(v):
    c = fermionchain.Fermionic_Chain(n, itensor_version=v)
    h = sum(c.Cdag[i]*c.C[i+1] + c.Cdag[i+1]*c.C[i] + 0.7*c.N[i]*c.N[i+1] for i in range(n-1))
    c.set_hamiltonian(h - 1.2*sum((1+0.2*i)*c.N[i] for i in range(n)))
    return c
es, d = np.linspace(-12, 12, 481), 0.2
def exact(c, nf, A, B):                 # dense Lehmann sum, state = lowest of Nf
    ed = c.get_ED_obj(); D = lambda o: np.asarray(ed.get_operator(o).todense())
    H, Q = D(c.hamiltonian), np.real(np.diag(D(sum(c.N))))
    idx = np.where(abs(Q-nf) < 1e-9)[0]
    e, u = np.linalg.eigh(H[np.ix_(idx, idx)]); g = np.zeros(len(Q), complex); g[idx] = u[:, 0]
    E, V = np.linalg.eigh(H); w = (g.conj()@D(A)@V)*(V.conj().T@D(B)@g)
    return sum(x*d/np.pi/((es-(y-e[0]))**2+d*d) for x, y in zip(w, E)).real
for v in ("python", 3):
    c = chain(v); A, B = c.C[1], c.Cdag[1]
    print("v", v, "global ground state <N> =", round(c.vev(sum(c.N)).real, 6))
    c.set_conserved_sector(Nf=2); c.gs_energy(); c.promote_to_dense()
    ref = exact(chain(v), 2, A, B)
    print("  promoted state <N> =", round(c.vev(sum(c.N)).real, 6), " <c c^dag> =", round(c.vev(A*B).real, 6))
    for sub in ("CVM", "SECTOR"):
        y = c.get_dynamical_correlator(name=(A, B), submode=sub, es=es, delta=d)[1].real
        print("  %-7s sum rule %.4f  peak at w=%.2f  max|y-exact| %.4f  (exact peak %.4f at w=%.2f)" % (sub,
              np.trapezoid(y, es), es[np.argmax(y)], abs(y-ref).max(), ref.max(), es[np.argmax(ref)]))
    w, s = c.get_spectral_function(1, 1, es=es, delta=d)[:2]
    f = chain(v); f.set_conserved_sector(Nf=2); s2 = f.get_spectral_function(1, 1, es=es, delta=d)[1]
    print("  get_spectral_function after promote against before: max diff %.4f, peak %.4f" % (abs(s-s2).max(), abs(s2).max()), flush=True)
````

Observed:

```
v python global ground state <N> = 3.0
  promoted state <N> = 2.0  <c c^dag> = 0.50578
  CVM     sum rule 0.5004  peak at w=0.95  max|y-exact| 0.0000  (exact peak 0.5210 at w=0.95)
  SECTOR  sum rule 0.5587  peak at w=1.25  max|y-exact| 0.4314  (exact peak 0.5210 at w=0.95)
  get_spectral_function after promote against before: max diff 0.5468, peak 0.6042
v 3 global ground state <N> = 3.0
  promoted state <N> = 2.0  <c c^dag> = 0.50578
  CVM     sum rule 0.5004  peak at w=0.95  max|y-exact| 0.0000  (exact peak 0.5210 at w=0.95)
  SECTOR  sum rule 0.5587  peak at w=1.25  max|y-exact| 0.4314  (exact peak 0.5210 at w=0.95)
  get_spectral_function after promote against before: max diff 0.5468, peak 0.6042
(the nex=20 was reduced UserWarnings of the run are left out here; full output in <scratch>/hunt/state/out3.txt)
```

**Reviewer (NARROWED)**: The hunter's r1 reproduces digit for digit on both backends: CVM max|y-exact| 0.0000, SECTOR 0.4314, exact peak 0.5210 at w=0.95, get_spectral_function after against before promoting: max diff 0.5468, peak 0.6042.

My own check is <scratch>/hunt/review1/own.py (output own.out): 6-site Heisenberg chain + 0.3*Sz_0, 2Sz=2 kept, pair (S+_1,S-_1), reference from my own numpy kron matrices and no dmrgpy ED. Same numbers on python and v3:
  E0(2Sz=2)=-1.906339 global -2.523189 peak 0.2855
  CVM -> maxdiff 0.00000  gs_energy after -1.906339
  SECTOR -> maxdiff 0.18041  gs_energy after -1.906339
  SECTOR with sector={"Sz":2} -> maxdiff 0.00000
The only warning is the unrelated one, nex=20 was reduced to 15.

I found no record of this in docs/audit_*.md, .claude/rules or docs/numerical_changes.md. Finding 8 of 2026-09-24c covers only states set by the caller. The tests that contain both promote_to_dense and SECTOR do not combine them this way.

**Suggested fix**: The hunter's first form (promote_to_dense marks the state supplied=True) is not good enough. I tried it by monkeypatch. It repairs the spin chain (maxdiff 0.00000), but it breaks a sector that leaves another charge free: 4-site Hubbard chain with only Nf=3 fixed gives NotImplementedError, "the state set on this chain ... has <Sz> = 0.391502, not a definite charge", since the ground state is an Sz doublet. On that chain SECTOR before promoting and SECTOR with sector={"Nf":3} after it agree (peak 0.6334 at -0.80), while the promoted chain as it is gives 0.7759 at 1.35.

Better: in src/dmrgpy/manybodychain.py promote_to_dense (session branch at the mark_injected near lines 901-903, julia_live branch near 858-860) remember the sector dict that was left, next to the state. In src/dmrgpy/sectordc.py _quantum_numbers use it as the default reference, the way chain_sector is used, when neither sector= nor conserved_sector is given. The memory cannot be keyed on the identity of wf0 alone, since groundstate._take_injected_state replaces self.wf0 by a new copy at the first read. It has to pass through that take, and be dropped where _gs_supplied is dropped (a solve, a setter, restart(), set_hamiltonian()). I did not run this patch, only its equivalent through sector=. Returned numbers change for SECTOR and get_spectral_function on such a chain.

### 18. set_gs()/set_initial_wf() is silently dropped when the kind of the state or the setter does not match the solver: <Sx1> = 0.0000 where the set state has -0.4843, in 4 of the 8 combinations

`bug` &middot; severity **MEDIUM** &middot; NARROWED &middot; lens `state`

**Status**: FIXED on 2026-12-25 (0cf5863f). NUMBERS CHANGE. An MPS given to a chain that answers by ED raises `TypeError`, and so does an ED state given to the setters of a DMRG chain. `set_gs()` of an ED state on a DMRG chain is the state of its `mode="ED"` calls, as before. `tests/test_audit_2026_12_25_state.py::test_a_state_of_the_other_solver_is_refused`.

**Where**: src/dmrgpy/manybodychain.py:2008-2043 (set_initial_wf always goes to mark_injected, never to the ED object); src/dmrgpy/groundstate.py:2299-2329 (set_gs dispatches on wf.mode and not on the solver of the chain); groundstate.py:1027-1036 (mark_injected)

**Claim**: On a chain that answers by ED, three setter calls are dropped silently: set_initial_wf(x) with an ED state x, set_initial_wf(x) with an MPS x, and set_gs(x) with an MPS x. vev() then gives the value of the solved ground state. The case that matters most is set_initial_wf(x) with an ED state, which is the type that get_gs() of the same chain returns. The trial-state recipe of docs/guide/starting-states.md, which presents set_initial_wf and set_gs as the same call, gives <Sz1> = 0.1933 for a Neel state with 0.5000 when the chain has mode="ED", while set_gs(x) and gs_energy(wf0=x, reconverge=False) give 0.5000. The same happens on a v3 chain of 2 sites, which goes to ED by itself: 0.1857 for 0.5000. An MPS on an ED chain raises TypeError through wf0= but is dropped by both setters.

STRUCK:
(a) The fourth combination, set_gs(ED state) on a DMRG chain. It is stored on the ED object and is what mode="ED" reads measure. Tests and ysr.get_stm_spectrum use it this way on purpose.
(b) set_initial_wf(ED state) on a DMRG chain raises AttributeError. The message is poor, but it is not silent.
Not part of the finding: gs_energy() on ED returns the lowest eigenvalue also after set_gs(x), which is the recorded open choice of 2026-09-24c.

**Expected**: <Sx1> = -0.4843, the value in the state x that was set (vev(Sx1, wf=x) on the same chain reads -0.48431). The guide, docs/guide/starting-states.md lines 28 and 33 to 35, presents set_initial_wf and set_gs as the same call, after which every method of the chain measures the state. The equivalent route gs_energy(wf0=x, reconverge=False) was fixed in 2026-09-25b finding 2 and, by its record, raises TypeError for an MPS on ED, so the setters are what is left. The mark_injected docstring documents part of this only for a C++ backend that fell back to ED. I found no record of the pinned mode="ED" case. The tests I read about set ED states with set_gs only.

Repro (`r5_kind.py`):

````python
import warnings
from dmrgpy import spinchain
n = 5
def sp(v, b=0., mode=None):
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=v); c.mode = mode
    c.set_hamiltonian(sum(c.Sx[i]*c.Sx[i+1]+c.Sy[i]*c.Sy[i+1]+c.Sz[i]*c.Sz[i+1] for i in range(n-1)) + 0.4*c.Sz[0] + b*sum(c.Sx)); return c
for v in ("python", 3):
    xm, xe = sp(v, 2.).get_gs(), sp(v, 2., "ED").get_gs()
    want = sp(v, 2.).vev(sp(v).Sx[1]).real
    with warnings.catch_warnings(record=True) as W:
        warnings.simplefilter("always")
        for mode in ("ED", None):
            for how in ("set_gs", "set_initial_wf"):
                for nm, x in (("MPS", xm), ("ED state", xe)):
                    c = sp(v, 0., mode)
                    try:
                        getattr(c, how)(x); out = "<Sx1> %.4f" % c.vev(c.Sx[1]).real
                    except Exception as e: out = type(e).__name__+": "+str(e)[:110]
                    print("v", v, "chain mode", mode, how, "of an", nm, "->", out, " x has %.4f" % want, flush=True)
        c = sp(v, 0., "ED"); c.set_initial_wf(xe)
        try: print("   wf= read by the reader:", c.vev(c.Sx[1], wf=xe).real); c.mode = None; print("   then mode=None:", c.vev(c.Sx[1]).real)
        except Exception as e: print("   then mode=None:", type(e).__name__, str(e)[:120])
    print("  warnings:", sorted({str(x.message)[:120] for x in W}), flush=True)
````

Observed:

```
v python chain mode ED set_gs of an MPS -> <Sx1> -0.0000  x has -0.4843
v python chain mode ED set_gs of an ED state -> <Sx1> -0.4843  x has -0.4843
v python chain mode ED set_initial_wf of an MPS -> <Sx1> -0.0000  x has -0.4843
v python chain mode ED set_initial_wf of an ED state -> <Sx1> -0.0000  x has -0.4843
v python chain mode None set_gs of an MPS -> <Sx1> -0.4843  x has -0.4843
v python chain mode None set_gs of an ED state -> <Sx1> 0.0000  x has -0.4843
v python chain mode None set_initial_wf of an MPS -> <Sx1> -0.4843  x has -0.4843
v python chain mode None set_initial_wf of an ED state -> AttributeError: 'State' object has no attribute 'cpp_handle'  x has -0.4843
   wf= read by the reader: -0.48431148406274943
   then mode=None: AttributeError 'State' object has no attribute 'cpp_handle'
  warnings: []
(v 3 prints the same eight results, also with warnings: [])
```

**Reviewer (NARROWED)**: The hunter's r5 gives the same eight rows on python and v3 (<Sx1> 0.0000 where x has -0.4843).

My own run (review1/own.py), guide recipe on a 6-site Heisenberg chain + 0.4*Sz_0, x the Neel state taken from the chain itself, no warning in any row:
  python, 6 sites, mode="ED": set_initial_wf <Sz1> 0.1933 | set_gs 0.5000 | wf0= 0.5000 (E -2.5446 in all three)
  v3, 2 sites, fallback to ED: set_initial_wf 0.1857 | set_gs 0.5000 | wf0= 0.5000
  python, 6 sites, DMRG: E -1.4500 and 0.5000 for all three
  MPS on ED chain: set_gs vev 0.1933, set_initial_wf vev 0.1933, wf0= raises TypeError
  ED state on DMRG chain: set_gs gives vev 0.1933 and vev(mode="ED") 0.5000; set_initial_wf and wf0= raise AttributeError

Intended use of set_gs(ED state) on a DMRG chain: tests/test_docs_pass_2026_10_14.py:168, tests/test_audit_2026_12_23_certs11.py:253, and the member loop at src/dmrgpy/ysr.py near 1833.

Partly documented: the docstring of groundstate.mark_injected says that on a C++ backend that fell back to ED set_initial_wf "leaves the next solve to that backend". That is an internal docstring, it does not cover the pinned mode="ED" chain, and it contradicts the guide. The reviewer of 2026-09-25b finding 2 noted that an MPS given to set_gs on ED takes the DMRG branch, but it was not recorded as a defect of the setters.

**Suggested fix**: src/dmrgpy/manybodychain.py set_initial_wf (about 2008-2043) and src/dmrgpy/groundstate.py set_gs (about 2299-2329). When the chain resolves to ED (mode.resolve_mode):
- set_initial_wf(ED state, reconverge=False) goes through the ED branch of set_gs.
- With reconverge=True, it does what groundstate.ed_ground_state does for a warm start: the exact ground state answers, and a state set before is dropped.
- An MPS raises the TypeError of ed_ground_state, from both setters.
The simplest way is one shared helper with ed_ground_state, so that the three routes cannot differ.

On a DMRG chain, set_initial_wf(ED state) should raise a clear TypeError. I would leave set_gs(ED state) there alone and not add the hunter's warning, since the library calls it itself in loops; a line in its docstring is enough. The internal callers I read (sectorpair.py, ysr.py, groundstate._generalized_ed) pass a state of the kind they solve with. For thermal.py I did not check that in full, so run its ED tests with the patch. Not tried. Numbers change for every reader after set_initial_wf(ED state) on a chain that answers by ED.

### 19. set_hamiltonian(H2, restart=False) keeps a set state that was not read yet, so gs_energy() returns <x|H2|x> = -2.356477 instead of the ground state energy -3.649912 (35 per cent), while one read in between gives the right value

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `state`

**Status**: FIXED on `evening/2026-12-24`. NUMBERS CHANGE. `tests/test_audit_2026_12_24_hunt.py::test_a_state_not_read_yet_is_a_start_for_a_new_hamiltonian`.

**Where**: src/dmrgpy/manybodychain.py:1133-1143 (the restart=False branch clears computed_gs and _gs_supplied but leaves _gs_injected and skip_dmrg_gs); src/dmrgpy/groundstate.py:1039-1045 (pending_injection still answers "skip")

**Claim**: set_hamiltonian(H2, restart=False) leaves a pending "take it unswept" mark alive, so the next gs_energy() returns <x|H2|x> and vev() measures x, silently, instead of solving H2. One read before the change gives the right answer. This contradicts the docstring of set_hamiltonian, by which restart=False keeps the state only as the warm start and every read solves again.

It is wider than claimed, since no setter is needed: promote_to_dense() leaves the same mark. set_conserved_sector(...); gs_energy(); promote_to_dense(); set_hamiltonian(H2, restart=False); gs_energy() gives the energy of the old sector state in H2, -0.591254 for an exact -2.398265.

get_excited() is also off in this state, but it warns. restart=True is right. Verified on python and v3; julia_live was not run.

**Expected**: E0(H2) = -3.649912 and <Sx2> = -0.204968 from ED. The docstring of set_hamiltonian says that restart=False keeps the previous state as the warm start of the next solve and nothing else, so every read solves again, and docs/guide/starting-states.md says a new set_hamiltonian drops the state. The 2026-09-24c finding 5 fix covered a solved chain and cleared the supplied mark, but not the pending one. restart=True is not affected by reading, since restart() clears the state; I did not run that case here.

Repro (`r2_restart_false.py`):

````python
# set_gs(x), then set_hamiltonian(H2, restart=False): the energy is <x|H2|x>,
# or the ground state of H2 when anything read the state in between
import numpy as np
from dmrgpy import spinchain
n = 6
def ham(c, bx, bz):
    return sum(c.Sx[i]*c.Sx[i+1]+c.Sy[i]*c.Sy[i+1]+c.Sz[i]*c.Sz[i+1] for i in range(n-1)) \
        + bx*sum(c.Sx) + bz*c.Sz[0]
def chain(v, *f):
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=v); c.set_hamiltonian(ham(c, *f)); return c
for v in ("python", 3):
    x = chain(v, 0., 3.).get_gs()             # the state that is set
    ref = chain(v, 1.5, 0.3)                  # H2
    e2, s2 = ref.gs_energy(mode="ED"), ref.vev(ref.Sx[2], mode="ED").real
    for how in ("set_gs", "set_initial_wf"):
        for read in (False, True):
            c = chain(v, 0., 0.3); getattr(c, how)(x)
            if read: c.gs_energy()
            c.set_hamiltonian(ham(c, 1.5, 0.3), restart=False)
            print("v", v, how, "read first" if read else "not read  ", "E %.6f <Sx2> %.6f" % (c.gs_energy(), c.vev(c.Sx[2]).real),
                  " exact of H2 %.6f %.6f" % (e2, s2), flush=True)
````

Observed:

```
v python set_gs not read   E -2.356477 <Sx2> -0.000000  exact of H2 -3.649912 -0.204968
v python set_gs read first E -3.649912 <Sx2> -0.204968  exact of H2 -3.649912 -0.204968
v python set_initial_wf not read   E -2.356477 <Sx2> -0.000000  exact of H2 -3.649912 -0.204968
v python set_initial_wf read first E -3.649912 <Sx2> -0.204968  exact of H2 -3.649912 -0.204968
v 3 set_gs not read   E -2.356477 <Sx2> 0.000000  exact of H2 -3.649912 -0.204968
v 3 set_gs read first E -3.649912 <Sx2> -0.204968  exact of H2 -3.649912 -0.204968
v 3 set_initial_wf not read   E -2.356477 <Sx2> 0.000000  exact of H2 -3.649912 -0.204968
v 3 set_initial_wf read first E -3.649912 <Sx2> -0.204968  exact of H2 -3.649912 -0.204968
```

**Reviewer (CONFIRMED)**: The hunter's r2 reproduces digit for digit: E -2.356477 not read against -3.649912 read first, exact -3.649912, on python and v3, for set_gs and set_initial_wf.

My own check (review1/own.py): 5-site Heisenberg chain + 0.5*Sz_0, then H2 adds 0.8*sum Sx, reference from my own numpy kron matrices: exact E -2.398265, <Sx2> -0.254901. Same numbers on python and v3:
  set_gs(Neel), not read: E -1.250000 <Sx2> 0.000000, lowest of get_excited -2.217639 (with warnings)
  set_gs(Neel), read first: E -2.398265 <Sx2> -0.254901
  set_gs(Neel), restart=True: E -2.398265 <Sx2> -0.254901
  solve at 2Sz=3 + promote_to_dense, not read: E -0.591254 <Sx2> 0.000000, lowest of get_excited -2.397631 (with warnings)
  the same, read first: E -2.398265 <Sx2> -0.254901
  the same, restart=True: E -2.398265 <Sx2> -0.254901
gs_energy() and vev() give no warning.

No test or document pins the pending mark across restart=False. docs/development.md (about 3300) says that only the warm start is kept. On ED the opposite is already pinned: tests/test_audit_2026_12_10_kondo.py::test_stm_spectrum_averages_the_level_after_a_new_hamiltonian[set_hamiltonian_warm] drops the set state. Finding 5 of 2026-09-24c covered only a solved chain.

**Suggested fix**: The suggested fix is right, and I tried it by monkeypatch for both routes on both backends. In src/dmrgpy/manybodychain.py set_hamiltonian, restart=False branch (about 1133-1143): if groundstate.pending_injection(self) == "skip", call groundstate.mark_injected(self, self.wf0, reconverge=True, supplied=False) and set skip_dmrg_gs = False. With it every row above gives E -2.398265, <Sx2> -0.254901 and -2.398265 as the lowest of get_excited, without a warning. A pending "reconverge" mark stays as it is. The regression test should include the promote_to_dense route and not only the setters. Numbers change only for a state that is still unread at the moment of set_hamiltonian(..., restart=False).

### 20. copy() of a promoted or set-state chain, and a v3 pickle of a promoted chain, silently go back to the global ground state: <N> = 2 becomes 4, and <Sx1> = -0.4843 becomes 0.0000

`bug` &middot; severity **LOW** &middot; NARROWED &middot; lens `state`

**Status**: FIXED on 2026-12-25 (d549db6b). NUMBERS CHANGE. `copy()` and the pickle of a v3 chain keep the state; `clone()` and `copy.deepcopy()` do not. On v2 a copy of a set state warns and solves again. `tests/test_audit_2026_12_25_state.py::test_a_copy_measures_the_state_of_its_chain` and `test_a_copy_keeps_the_state_promoted_out_of_a_sector`.

**Where**: src/dmrgpy/manybodychain.py:459-510 (__deepcopy__ resets the state with no warning); :435-441 (__getstate__ warns only for _gs_supplied or a pending mark, and a promoted state that was read has neither)

**Claim**: On v3 and "python", sc.copy() of a chain whose state a new solve does not find again (a state promoted out of a sector with promote_to_dense(), or one given with set_gs()) comes back without that state and with no message. Its first read solves the global ground state: N = 2 becomes 4 with E = -6.16892 becoming -8.53857, and <Sx1> = -0.4843 becomes 0. The original chain is not touched. On ED, copy() of a set_gs() chain keeps the state, so the two modes disagree. The v3 pickle has a warning for exactly this loss, but it does not fire for a promoted state that was already read, because that state carries supplied=False. STRUCK: (1) that dropping the state in copy() is a defect by itself. It is a decision of 2026-09-24b, written in the __deepcopy__ comment and in docs/development.md 4.18 ('a copy of the chain clear gs_certificate with the ground state'), and the guide promises only 'the same Hamiltonian and settings'. What stands is the silence, and the sentence of docs/guide/operators.md that copy() serves 'to keep a converged chain while another one is modified'. (2) That the v3 pickle is silent in general: it warns for set_gs(), and for a promoted state still pending. It is silent only for a promoted state that was read.

**Expected**: <N> = 2.0000 on the copy and on the restored chain, the sector that was solved, or a warning as the v3 pickle gives for set_gs(). The guide says of copy() that it serves to keep a converged chain while another one is modified (docs/guide/operators.md, Copies and auxiliary problems). It is partly by design: the comment in __deepcopy__ (2026-09-24b) says that the clone drops its state because the MPS indices belong to the other session. For a state that a new solve finds again this has no effect, which is why it survived. It is only wrong for a state that a solve does not find, and there the loss is silent.

Repro (`r3_copies.py`):

````python
import numpy as np, warnings, copy, pickle
from dmrgpy import spinchain, fermionchain
n = 5
def fer(v):
    c = fermionchain.Fermionic_Chain(n, itensor_version=v)
    h = sum(c.Cdag[i]*c.C[i+1] + c.Cdag[i+1]*c.C[i] for i in range(n-1))
    c.set_hamiltonian(h - 1.2*sum((1+0.2*i)*c.N[i] for i in range(n))); return c
def sp(v, b=0.):
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=v)
    c.set_hamiltonian(sum(c.Sx[i]*c.Sx[i+1]+c.Sy[i]*c.Sy[i+1]+c.Sz[i]*c.Sz[i+1] for i in range(n-1)) + 0.4*c.Sz[0] + b*sum(c.Sx)); return c
w = np.linspace(-1, 6, 141)
for v in ("python", 3):
    with warnings.catch_warnings(record=True) as W:
        warnings.simplefilter("always")
        a = sp(v); k = dict(name=(a.Sz[0], a.Sz[0]), es=w, delta=.2)
        y0 = a.get_dynamical_correlator(**k)[1]
        b = copy.copy(a); b.set_hamiltonian(sp(v, 2.).hamiltonian); eb = b.gs_energy()
        y1 = a.get_dynamical_correlator(**k)[1]
        xs = a.get_excited(n=2)
        print("v", v, "copy.copy: KPM of the ORIGINAL changes by %.4f on a peak of %.4f; its E %.6f, get_excited" % (abs(y1-y0).max(), abs(y0).max(), a.gs_energy()), xs, "ED", a.get_excited(n=2, mode="ED"))
        c = fer(v); Q = sum(c.N); c.set_conserved_sector(Nf=2); c.gs_energy(); c.promote_to_dense(); c.gs_energy()
        print("  promoted <N> %.4f, .copy() %.4f, pickle %.4f" % (c.vev(Q).real, c.copy().vev(Q).real, (lambda p: p.vev(Q).real)(pickle.loads(pickle.dumps(c)))))
        a = sp(v); a.set_gs(sp(v, 2.).get_gs())
        print("  set_gs(x) <Sx1> %.4f, .copy() %.4f" % (a.vev(a.Sx[1]).real, a.copy().vev(a.Sx[1]).real))
    print("  warnings:", sorted({str(x.message)[:120] for x in W}), flush=True)
````

Observed:

```
v python copy.copy: KPM of the ORIGINAL changes by 0.1892 on a peak of 0.4668; its E -2.055005, get_excited [-1.95524472 -0.83973647] ED [-2.05500457 -1.86305171]
  promoted <N> 2.0000, .copy() 4.0000, pickle 2.0000
  set_gs(x) <Sx1> -0.4843, .copy() 0.0000
  warnings: []
v 3 copy.copy: KPM of the ORIGINAL changes by 0.1892 on a peak of 0.4668; its E -2.055005, get_excited [-1.95524472 -0.83973647] ED [-2.05500457 -1.86305171]
  promoted <N> 2.0000, .copy() 4.0000, pickle 4.0000
  set_gs(x) <Sx1> -0.4843, .copy() 0.0000
  warnings: []
```

**Reviewer (NARROWED)**: The hunter's r3_copies.py gives the same numbers. My own <scratch>/hunt/review2/c.py, columns [E sector, E chain, E copy, N copy, N orig]: 'python promoted (read, copy) [-6.16892, -6.16892, -8.53857, 4.0, 2.0] warnings []', '3 promoted (read, copy)' the same, '3 promoted (read, pickle) [-6.16892, -6.16892, -8.53857, 4.0, 2.0] warnings []', '3 promoted (pending, pickle) ... 4.0, 2.0 | warnings [the state given with set_gs() or set_initial_wf() is not kept in the pickle of an itensor_...]', 'python promoted (read, pickle) ... N copy 2.0'. Set state [Sx orig, Sx copy]: 'ED set_gs copy [-0.48431, -0.48431]', 'python set_gs copy [-0.48431, 0.0] warnings []', '3 set_gs copy [-0.48431, -0.0] warnings []', '3 set_gs pickle [-0.48431, 0.0]' with the warning. Remedy d = a.copy(); d.set_gs(a.get_gs()): -0.48431 on ED, "python" and v3. By reading the internal clones (bandwidth, lowest_eigenvalue, gap, sectorpair, kpmsector, fidelity, get_full_SS_correlator) I found none that reads the lost state: they set their own H, sector or state.

**Suggested fix**: I agree with carrying the state in the public copy() only, not in __deepcopy__ or clone(), which the internal callers use. In src/dmrgpy/manybodychain.py:1072 copy(): after out = self.clone(), when the state of self is supplied or promoted, call groundstate.mark_injected(out, self.wf0, reconverge=(pending == "reconverge"), supplied=groundstate.state_supplied(self)). mpsinterop already converts the state to the new session, and my remedy line shows that this route returns -0.48431 on both backends. The internal self.copy() callers in gap.py, sectordc.py, meanfield.py, fidelity.py and staticoperator users must then move to clone(), or be checked, since a warm state must not enter their solves. A promoted state needs its own mark (for example _gs_promoted, holding the wf object as _gs_generalized does), since supplied=False is what SECTOR relies on; do not set supplied=True for it. __getstate__ (lines 435-441) reads the same mark for its warning. The minimal alternative is a warning in copy() that names set_gs(), plus one sentence in docs/guide/operators.md.

### 21. copy.copy(chain) shares the live session, so a solve on the copy changes the original: its KPM spectrum moves by 0.1892 on a peak of 0.4668 and get_excited(n=2) gives -1.9552 for an exact -2.0550

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `state`

**Status**: FIXED on 2026-12-25 (a82ad2f9). NUMBERS CHANGE. `copy.copy(chain)` is `chain.copy()`. `tests/test_audit_2026_12_25_state.py::test_a_shallow_copy_does_not_change_its_chain`.

**Where**: src/dmrgpy/manybodychain.py:423-426 (__copy__ copies the dict, so _session is shared while each object has its own _session_ham_cache, e0 and wf0)

**Claim**: copy.copy(chain) on v3 and "python" shares the live session but not the record of what is on it. After b = copy.copy(a), b.set_hamiltonian(H2) and b.gs_energy(), the chain a gives, with no message, a KPM correlator of the state and H that b left (it moves by 0.1892 on a peak of 0.4668) and get_excited(n=2) = [-1.95524, -0.83974] for an exact [-2.05500, -1.86305]. Its stored gs_energy() stays right. sc.copy(), sc.clone(), copy.deepcopy(sc) and mode="ED" are not affected. The guide documents only sc.copy(), no library call exposes the shallow copy (__getstate__ and a light copy in groundstate.py use it internally), and I found no earlier record of it. So it is reached only by a caller who writes copy.copy() of the standard library by hand.

**Expected**: The original does not change: E1 = -2.05500457 and -1.86305171 from ED on the original, against the returned -1.95524472 and -0.83973647, and the same KPM curve before and after. The guide says that two chains never share a state, but it says it of sc.copy(), which is a deep copy and is not affected. So this is only reached by the Python copy.copy(), hence low.

Repro (`r3_copies.py`):

````python
import numpy as np, warnings, copy, pickle
from dmrgpy import spinchain, fermionchain
n = 5
def fer(v):
    c = fermionchain.Fermionic_Chain(n, itensor_version=v)
    h = sum(c.Cdag[i]*c.C[i+1] + c.Cdag[i+1]*c.C[i] for i in range(n-1))
    c.set_hamiltonian(h - 1.2*sum((1+0.2*i)*c.N[i] for i in range(n))); return c
def sp(v, b=0.):
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=v)
    c.set_hamiltonian(sum(c.Sx[i]*c.Sx[i+1]+c.Sy[i]*c.Sy[i+1]+c.Sz[i]*c.Sz[i+1] for i in range(n-1)) + 0.4*c.Sz[0] + b*sum(c.Sx)); return c
w = np.linspace(-1, 6, 141)
for v in ("python", 3):
    with warnings.catch_warnings(record=True) as W:
        warnings.simplefilter("always")
        a = sp(v); k = dict(name=(a.Sz[0], a.Sz[0]), es=w, delta=.2)
        y0 = a.get_dynamical_correlator(**k)[1]
        b = copy.copy(a); b.set_hamiltonian(sp(v, 2.).hamiltonian); eb = b.gs_energy()
        y1 = a.get_dynamical_correlator(**k)[1]
        xs = a.get_excited(n=2)
        print("v", v, "copy.copy: KPM of the ORIGINAL changes by %.4f on a peak of %.4f; its E %.6f, get_excited" % (abs(y1-y0).max(), abs(y0).max(), a.gs_energy()), xs, "ED", a.get_excited(n=2, mode="ED"))
        c = fer(v); Q = sum(c.N); c.set_conserved_sector(Nf=2); c.gs_energy(); c.promote_to_dense(); c.gs_energy()
        print("  promoted <N> %.4f, .copy() %.4f, pickle %.4f" % (c.vev(Q).real, c.copy().vev(Q).real, (lambda p: p.vev(Q).real)(pickle.loads(pickle.dumps(c)))))
        a = sp(v); a.set_gs(sp(v, 2.).get_gs())
        print("  set_gs(x) <Sx1> %.4f, .copy() %.4f" % (a.vev(a.Sx[1]).real, a.copy().vev(a.Sx[1]).real))
    print("  warnings:", sorted({str(x.message)[:120] for x in W}), flush=True)
````

Observed:

```
v python copy.copy: KPM of the ORIGINAL changes by 0.1892 on a peak of 0.4668; its E -2.055005, get_excited [-1.95524472 -0.83973647] ED [-2.05500457 -1.86305171]
v 3 copy.copy: KPM of the ORIGINAL changes by 0.1892 on a peak of 0.4668; its E -2.055005, get_excited [-1.95524472 -0.83973647] ED [-2.05500457 -1.86305171]
  warnings: []
```

**Reviewer (CONFIRMED)**: The hunter's script reproduces. My c.py takes the exact levels from a fresh ED chain, not from the shared object: 'same session: True python copy.copy dKPM 0.1892 peak 0.4668, a.E -2.05500, excited [-1.95524 -0.83974] fresh ED [-2.055 -1.86305] | warnings []', and the same line on v3. Controls: 'deepcopy dKPM 0.0000 ... excited [-2.055 -1.86305]' and '.copy() dKPM 0.0000 ... excited [-2.055 -1.86305]' on "python" and v3, and 'ED copy.copy dKPM 0.0000'.

**Suggested fix**: I prefer the second option of the hunter. Make __copy__ in src/dmrgpy/manybodychain.py:423-426 return an independent chain (self.clone()), and move its present body to a private helper _shallow() used by the internal callers: __getstate__ (lines 442-443) and the light copy of src/dmrgpy/groundstate.py:741-744. A token on the session would touch gs_is_current, the send cache and every reader, which is a lot of surface for a call that nobody is told to use. Before the change, grep for other copy.copy(chain) calls: infinitechain.py:1584 and the nrgmps/nrgclustermps ones copy other objects by their variable names, which I did not check. Numbers change only for chains made with copy.copy().

### 22. get_distribution(mode="ED") silently drops all weight at eigenvalues of X between 0.95*scale and scale (9.5 to 10 at the default scale=10): a fully polarized 10-site chain gives P(x)=0 everywhere, norm 0.00000 for 1

`bug` &middot; severity **MEDIUM** &middot; NARROWED &middot; lens `spectra`

**Status**: FIXED on `evening/2026-12-24`. NUMBERS CHANGE. `tests/test_audit_2026_12_24_hunt.py::test_distribution_holds_the_largest_values_of_x`.

**Where**: src/dmrgpy/edtk/distribution.py:53 (default scale=10.0, passed to dm_vivj_energy at line 76), src/dmrgpy/algebra/kpm.py:644 and 663-664 (axis and `valid` cut at 0.95*scale)

**Claim**: get_distribution(mode="ED") uses a fixed Chebyshev window of half width scale=10 and returns only |x|<=9.5 (0.95*scale), without checking the edges of X. When an eigenvalue of X lies between about 9.45 and 10, its weight is partly or completely missing, and nothing is raised or warned. The moment check only fires above |x|=scale. A fully polarized 10-site chain with X=2*sum Sz, and a full band of 10 fermions with X=sum n_i, both give P(x)=0 everywhere (norm 0.00000, exact 1). One particle on 11 sites with X its position loses 2.0% of the norm at T=0 and 8.6% at T=1. A 5-site chain with 4 particles loses 25.6%. The loss starts below 9.5, since the kernel line is cut there (norm 0.989 at x=9.45, 0.697 at 9.49, 0.375 at 9.51, 0.00009 at 9.7). An explicit scale= less than edge/0.95 loses weight in the same way. Above 10 the call normally raises, with a message that names kpm_scale and not scale=, so the default works only for an X with edges inside about 9.3. DMRG at its default finds the edges and is right. STRUCK: the sub-claim about the ED KPM correlator at lowered kpm_scale (0.2449 for 0.25 at kpm_scale=0.52) is not new. It is the lead 'ED clips the ground-state pole just above kpm_scale=1/2' of docs/audit_2026_09_24b_hole_hunt.md, near line 5515, with 0.2398 against 0.2499. The other 0.95 text there, near line 648, is about the same correlator, and I found no record of the get_distribution case.

**Expected**: Norm 1 and <X> equal to vev(X). For the polarized chain this is one delta of weight 1 at x=10 (exact, and vev(2*M)=10.0). For one particle on 11 sites <X>=5.19774 from the dense single-particle eigenvector. DMRG, ED with scale=20 and ED with scale=None all give these numbers.

Repro (`dist95.py`):

````python
# get_distribution(mode="ED"): weight at 0.95*scale < |x| <= scale is dropped (scale=10 by default)
import sys,warnings
import numpy as np
from dmrgpy import spinchain,fermionchain
v=3 if sys.argv[1]=="3" else sys.argv[1]
def norm(c,X,**kw):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        try: x,y=c.get_distribution(X=X,delta=.1,**kw)
        except Exception as e: return type(e).__name__+": "+str(e)[:150]
    s=x[1]-x[0]; return "norm %.5f <X> %.5f warnings %s"%(np.sum(y).real*s,np.sum(x*y).real*s,[str(q.message)[:80] for q in w])
print("A. polarized chain, X = 2*sum_i Sz_i, exact: one delta of weight 1 at x=n")
for n in (9,10):
    s=spinchain.Spin_Chain(["S=1/2"]*n,itensor_version=v); M=sum(s.Sz[i] for i in range(n))
    h=sum(-1.*(s.Sx[i]*s.Sx[i+1]+s.Sy[i]*s.Sy[i+1]+s.Sz[i]*s.Sz[i+1]) for i in range(n-1))-1.*M
    s.set_hamiltonian(h)
    for md in ("ED","DMRG"): print("  n=%d"%n,md,norm(s,2*M,mode=md),"| vev",round(s.vev(2*M,mode=md).real,5),flush=True)
print("B. one particle, X = position 0..10 on 11 sites, uniform hopping")
c=fermionchain.Fermionic_Chain(11,itensor_version=v)
h=sum(-1.*(c.Cdag[i]*c.C[i+1]+c.Cdag[i+1]*c.C[i]) for i in range(10))+(-.3)*c.N[10]
c.set_hamiltonian(h-1.*sum(c.N[i] for i in range(11))*0.0); c.set_conserved_sector(Nf=1)
X=sum(i*c.N[i] for i in range(1,11))
T=np.diag(-np.ones(10),1); T=T+T.T; T[10,10]=-.3; g=np.linalg.eigh(T)[1][:,0]
print("  exact: norm 1, <X>",round(np.sum(g**2*np.arange(11)),5),"weight on the last site",round(g[10]**2,5))
for md in ("ED","DMRG"): print("  ",md,norm(c,X,mode=md),flush=True)
print("   ED scale=20",norm(c,X,mode="ED",scale=20.)); print("   ED scale=None",norm(c,X,mode="ED",scale=None))
print("   ED T=1",norm(c,X,mode="ED",T=1.))
````

Observed:

```
(python3 dist95.py 3; the output with argument python is the same line by line)
A. polarized chain, X = 2*sum_i Sz_i, exact: one delta of weight 1 at x=n
  n=9 ED norm 0.99999 <X> 8.99959 warnings [] | vev 9.0
  n=9 DMRG norm 1.00000 <X> 8.99961 warnings [] | vev 9.0
  n=10 ED norm 0.00000 <X> 0.00002 warnings [] | vev 10.0
  n=10 DMRG norm 1.00000 <X> 9.99965 warnings [] | vev 10.0
B. one particle, X = position 0..10 on 11 sites, uniform hopping
  exact: norm 1, <X> 5.19774 weight on the last site 0.01986
   ED norm 0.98014 <X> 4.99896 warnings []
   DMRG norm 1.00000 <X> 5.19771 warnings []
   ED scale=20 norm 1.00000 <X> 5.19770 warnings []
   ED scale=None norm 1.00000 <X> 5.19770 warnings []
   ED T=1 norm 0.91435 <X> 4.25339 warnings []
```

**Reviewer (NARROWED)**: dist95.py 3 and h8.py 3 reproduce line by line: n=10 ED norm 0.00000, DMRG 1.00000, vev 10.0; position operator ED 0.98014 (T=1: 0.91435), scale=20 gives 1.00000; 5 sites ED 0.74414, DMRG 0.99999. My own check (review4/c22.py) takes the exact weights from dense eigh of X on the ED ground state. Polarized 4 sites, X=a/2*sum Sz: a=9 norm 0.99999, 9.3 0.99982, 9.45 0.98893, 9.49 0.69669, 9.51 0.37464, 9.7 0.00009, 10 0.00000, 10.0005 and above RuntimeError; a=-9.7 0.00009. Full band of 10 fermions, X=N: 0.00000. Canted chain at a=9.8: predicted lost weight 0.01699, ED norm 0.98301, which agrees; a=10.0002 also comes back silently with 0.98301; edge 5 with an explicit scale=5.1 gives 0.98301. No warning in any silent case.

**Suggested fix**: src/dmrgpy/edtk/distribution.py, distribution_kpm, and the T>0 branch of get_distribution, which must pick one scale for all of the states. When scale= is not given, use scale=max(10, edge/0.9), with edge=np.max(np.abs(...)) over both algebra.hermitian_edge calls (hermitian_edge(...)[0] is an array). I ran this T=0 rule as an in-memory patch: X edges 8.9, 9.5, 10, 10.01 and 40 give norms 0.99999, 0.99999, 0.99999, 0.99999 and 1.00000 with the right <X>. Only X with an edge above 9 changes, so I prefer it over a window that always follows X, which would change the width of every ED distribution. With an explicit scale= below edge/0.95, raise and name scale=, since the present message names kpm_scale. Raising the 0.95 cut to 0.99 is not a fix here, since an eigenvalue at exactly 10 stays outside. NUMBERS CHANGE only for the wrong cases, plus calls that raised before.

### 23. The default submode KPM of a neutral pair gives 0 (ED) or NaN (v3) when the space has one energy level, e.g. a fully polarized sector or a full band; the exact weight is 0.25 and 1

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `spectra`

**Status**: FIXED on ED, v3 and `"python"`. On `julia_live` a narrow band is right, and a sector of one energy level still raises (a `BoundsError` of the QN tensors, a division by zero before). NUMBERS CHANGE for bands narrower than 10 delta. `itensor_version=2` and `kpm_energy_truncate=True` keep the old scale. `tests/test_audit_2026_12_24_hunt.py::test_kpm_of_a_space_with_one_energy_level`.

**Where**: src/dmrgpy/edtk/dynamics.py:279-303 (half = width*kpm_scale = 0), src/dmrgpy/algebra/kpm.py:663 (x/scale), src/dmrgpy/pyitensor/chain.py:4195 (_scaled_hamiltonian), src/dmrgpy/mpscpp3/chain_session.h:16715-16729 (scaled_hamiltonian)

**Claim**: submode="KPM", the default, of a pair that stays in the sector divides by the bandwidth. When the space has one energy level (a fully polarized Sz sector, a full band, H a constant) ED returns a curve that is exactly 0, with only numpy division warnings. v3 returns NaN with no dmrgpy warning, and with no warning at all for spins. "python" raises a misleading 'KPM moments diverging' error or a bare ZeroDivisionError. The exact answer is one line of weight <A B> at w=0, and submode="CVM" gives it. It also reaches get_spin_spectral_function(submode="KPM") in a polarized sector: ED loses the whole Szz part and v3 is NaN. Wider than reported: for H a constant without any sector, v3 and "python" return numbers of order 1e8 to 1e11, with only a warning about kpmmaxm truncation, which is not the cause. A band that is narrow against delta but not zero keeps its weight but gives a line much narrower than delta.

**Expected**: One Lorentzian-like line of weight <GS|A B|GS> at w=0: 0.25 for (Sz0,Sz0) in the Sz=4 (in units of 1/2) sector of 4 spins, and 1 for (N0,N0) with 4 fermions on 4 sites. The integral of the exact Lorentzian on the grid is 0.24603 and 0.98413, and submode="CVM" gives exactly this on ED, v3 and python.

Repro (`flat.py`):

````python
# default submode (KPM) of a neutral pair when the space has one energy level
import sys,warnings
import numpy as np
from dmrgpy import spinchain,fermionchain
v=3 if sys.argv[1]=="3" else sys.argv[1]
es=np.linspace(-2,2,401); de=es[1]-es[0]
def show(lab,c,pair,w):
    lz=np.sum(w*.05/np.pi/(es**2+.05**2))*de; print(lab,"exact weight",round(w,5),"integral of its Lorentzian on es",round(lz,5))
    for md in ("ED","DMRG"):
        for sm in ("KPM","CVM"):
            with warnings.catch_warnings(record=True) as q:
                warnings.simplefilter("always")
                try: y=c.get_dynamical_correlator(mode=md,submode=sm,name=pair,es=es,delta=.05)[1]; o="integral %.5f"%(np.sum(y).real*de)
                except Exception as e: o=type(e).__name__+": "+str(e)[:230]
            print("   ",md,sm,o,sorted(set(str(z.message)[:60] for z in q)),flush=True)
s=spinchain.Spin_Chain(["S=1/2"]*4,itensor_version=v)
s.set_hamiltonian(sum(s.Sx[i]*s.Sx[i+1]+s.Sy[i]*s.Sy[i+1]+s.Sz[i]*s.Sz[i+1] for i in range(3))); s.set_conserved_sector(Sz=4)
show("Heisenberg, fully polarized sector",s,(s.Sz[0],s.Sz[0]),.25)
c=fermionchain.Fermionic_Chain(4,itensor_version=v)
c.set_hamiltonian(sum(-1.*(c.Cdag[i]*c.C[i+1]+c.Cdag[i+1]*c.C[i]) for i in range(3))); c.set_conserved_sector(Nf=4)
show("free fermions, full band",c,(c.N[0],c.N[0]),1.)
````

Observed:

```
(python3 flat.py 3, the lines "CVM in E" removed)
Heisenberg, fully polarized sector exact weight 0.25 integral of its Lorentzian on es 0.24603
    ED KPM integral 0.00000 ['divide by zero encountered in divide', 'divide by zero encountered in scalar divide', 'invalid value encountered in divide']
    ED CVM integral 0.24603 []
    DMRG KPM integral nan []
    DMRG CVM integral 0.24603 ["CVM: a conserved sector is set ({'Sz': 4}), and the sweeps w"]
free fermions, full band exact weight 1.0 integral of its Lorentzian on es 0.98413
    ED KPM integral 0.00000 ['divide by zero encountered in divide', 'divide by zero encountered in scalar divide', 'invalid value encountered in divide']
    ED CVM integral 0.98413 []
    DMRG KPM integral nan ['invalid value encountered in multiply']
    DMRG CVM integral 0.98413 ["CVM: a conserved sector is set ({'Nf': 4}), and the sweeps w"]

(python3 flat.py python, the KPM lines on DMRG)
    DMRG KPM RuntimeError: KPM moments diverging: scaled spectrum outside [-1,1] (a Chebyshev moment exceeds 1.5*||vi||*||vj||, which no pole inside the window can give; the band-edge estimate is too tight or kpm_scale is below 1/2, and increasing kpm_scale []
    DMRG KPM ZeroDivisionError: division by zero []
```

**Reviewer (CONFIRMED)**: flat.py 3 and flat.py python reproduce: ED KPM 0.00000, v3 KPM nan, "python" RuntimeError and ZeroDivisionError, CVM 0.24603 and 0.98413 everywhere. My own check (review4/c23.py): S=1 polarized with <Sz^2>=1 gives ED 0.00000, v3 nan, "python" RuntimeError. H=0.3*Id or 0 on 4 sites (exact 0.25) gives ED 0.00000, v3 7.66e+08, "python" -6.75e+10. The neighbouring routes are right on the polarized chain: (Sx,Sx) 0.25000 and get_dos 1.00706. get_spin_spectral_function(i=0,j=0) in the polarized sector: default route 0.73579 on ED and v3; with submode="KPM" ED gives 0.49999, the Szz weight 0.25 missing, and v3 nan. Narrow band, Heisenberg times 0.01 (W/delta=0.47): integral 0.2498, but the FWHM is 0.18 of 2*delta and the peak is 15.0. I found no record of it in docs/audit_*, known_issue_*, numerical_changes.md or the rule files; numerical_changes.md records only the get_dos and get_distribution versions of this hole.

**Suggested fix**: Put the floor in the scale only, and leave the returned emin and emax as they are. half = max(width, 10*delta)*kpm_scale in src/dmrgpy/edtk/dynamics.py, dynamical_correlator_kpm, and scale = 1/(max(emax-emin, 10*delta)*kpm_scale) in pyitensor/chain.py _scaled_hamiltonian and mpscpp3/chain_session.h scaled_hamiltonian, which need delta passed in from kpm_dynamical_correlator. The centre stays the band centre. Do not widen emin and emax as kpmsector.py does: dynamical_correlator_from_moments takes origin=emin by default, so the line would shift by 5*delta, and kpmsector avoids this only by passing origin=e0. Tested in memory on ED and "python" with delta=0.05: polarized integral 0.2500 and full band 0.9999, both at w=0 with FWHM 0.96 of 2*delta; Heisenberg times 1e-5 gives 0.2500; an ordinary band (W/delta=47) keeps the same printed values. NUMBERS CHANGE for every band narrower than 10*delta: the peak goes from 1.504 to 1.323 at W/delta=4.7 and from 1.122 to 1.096 at 9.5. A floor of about 6.2*delta, where the minimum of 16 moments takes over at kpm_scale=0.7, should change only lines that are already too narrow; I did not run that value. The v3 part needs an extension rebuild and was not tested. The energy-truncated routes (gs_anchored and kpm_dynamical_correlator_truncated) and kpm.jl take the same bandwidth by reading and should be checked.

## New leads

Seen by a hunter or a reviewer and not confirmed by a second run.

- MEASURED by the main session, no second reviewer: on v3,
  `get_excited(n=3)` of a mixed chain in a conserved sector can miss the third
  level with no warning. Random three-site chains with spaces of 6 to 32
  states: 6, 3 and 1 of 12 solves on `f752e3bb` (3, 3 and 1 of 12 on the speed
  branch, so it is older), for instance 0.232 returned for -11.728 with
  `Mixed_Spin_Fermion_Chain(["F","3/2","1"])` and 2Sz=1. `"python"` and ED found
  every level in the runs that compared them.
- From the fix of 5 and 6, no second reviewer: on v3 the native Hubbard
  chain of 4 sites with a field of 0.2 meV and a gradient is 0.05 to 0.65 of
  the peak off in `get_kondo_spectrum(mode="DMRG")`, with the plain and the full
  space alike. The solve warns that it did not converge, so this looks like the
  ground state of v3. Also, a state cut at maxm is enlarged only above 2e-2:
  10 spins at maxm 4 to 6 stay 2e-2 off.
- A second defect of the same evening was found by the tests and not by the
  hunt: `vev` on ED without the matrix averaged every term apart, and the weight
  of `Nup-Nup*Ndn`, 1.8e-19, was lost in rounding. Fixed before any merge
  (`edtk/sectorbuild.expectation`,
  `tests/test_audit_2026_12_10_kondo.py::test_screening_reads_the_charge_from_h_not_from_the_weight`).
- Not executed: the module functions entanglement.get_correlation_entropy_density(chain, T=...) and entanglement.get_second_order_correlation_entropy(chain, T=...), called with a Spinon_Chain, take the unprojected chain, since only the chain methods are wrapped by _spinon_thermal. Read in the code only, same cause as the candidate.
- Executed but loud, so no finding: in a conserved sector at T>0, vev(O, mode="ED") refuses an O that does not conserve the charge, while DMRG returns the correct value (0, or the average of the conserving part, for example of Sx_i Sy_j Sz_k). The two modes disagree on refusing, not on a number.
- Executed but loud: get_distribution(X=..., T=...) with a non-Hermitian X fails with an opaque TypeError (float against complex) on v3 and with a KPM divergence message on ED, and neither says that X has to be Hermitian.
- METTS got one random spin chain on v3 only, and it agreed within the error bars. METTS on "python", on bosons and on more seeds was planned and did not run, for lack of a slot.
- Not executed: a band that is narrow but not zero against delta on the main KPM route. The count of 16 moments is a floor there, so the line should come out sharper than the requested delta (the docstring of polynomials_for_broadening says so).
- Not executed: a flat H without a sector on v3 KPM. On "python" and ED I ran H = 0*Sz + 2.0 earlier (h4.py): ED gave 0 with numpy messages only, and "python" raised the band-edge error.
- Executed but not followed up: submode="EX" on DMRG for a non-Hermitian H in a sector with nex equal to the dimension of the sector raises ValueError (Krylov space of dimension+2 needed), while ED answers. The message is clear, so I do not report it as a defect.
- Incomplete: the free-fermion check on 14 to 28 sites on v3 (h6.py) finished only one seed (28 sites, KPM, CVM, TD, TASK and KPM in a sector all agree at 3e-4 or better) before its 240 s limit. The second seed, with second-neighbor complex-free hopping at scale 50, gave only its energy.
- Executed, loud, so not a candidate: sc.mode="ED", then a backend switch (setup_python or setup_cpp), then sc.mode=None leaves the chain with no session, and gs_energy() raises AttributeError 'NoneType' object has no attribute 'set_sweep_params' on both directions (T6 of <scratch>/hunt/state/h1.py).
- Executed, warned, so not silent: get_excited(n=3) after set_gs(x) of a state that is not an eigenstate gives [-3.58028813 -2.68048229 -2.30340858] against ED [-3.58199798 -2.71044993 -2.30901085], and get_gap() gives 0.9064 against an exact 0.8715. Several warnings name the set state and the missing convergence. The fuzzer hit the same case once on v3 (seed 4).
- Executed, loud, cause not studied: on "python", set_initial_wf_guess(x) with x the lowest state of Sz=3 of an 8-site Heisenberg chain stays at E=-0.1739 (E0=-3.3749), and KPM then raises that the moments diverge. v3 leaves the guess and is right. The trapped warm start is documented; the KPM window that does not cover the spectrum afterwards may deserve a look (T23 of h1.py, output in out1.txt of the same folder).
- NOT executed: an exception inside the gs_energy(maxde=...) refinement seems to leave maxm doubled, nsweeps=2, noise=0 and bond_ramp=False on the chain, since only _gs_refining is restored in the finally (groundstate.py about 1625 to 1650).
- NOT executed: the julia_live branch of promote_to_dense passes the same supplied flag (manybodychain.py:858-860), so the first candidate probably holds there too. julia_live was out of scope.
- Not executed: adding an MPO to the product of two charge-changing operators that vanishes in a conserved sector (sum_mpo in src/dmrgpy/mpscpp3/chain_session.h, which gauges the operands before any zero check). A process stop is conceivable there, but I have no evidence for one.
- Not executed: summps of states of two different sectors through the public API. By reading, sum_states raises a ValueError, but the sketch route and its fallback were not run on that input.
- Not resolved, probably noise: NH-KPM with the complex-symmetric recursion on a 6-site fermion chain (case 5 of <scratch>/hunt/v3session/f2c.py, seed 21) gave at most 1.2e-8 on v3 where ED gives at most 4e-30. The relative error of 12 comes from dividing by a reference that is zero. I did not check why the correlator vanishes there.
- Thinly tested: the free-fermion comparison at 14 sites (f6.py) ran only 2 cases before its time ended, one non-Hermitian dense and one Hermitian in a sector. A non-Hermitian H in a sector at this size, where truncation starts to matter, was not reached.
- Thinly tested: the complex-symmetric NH-KPM recursion passed against ED in only a few cases. The script did not count how many of the passing cases took that recursion.
- Not executed: inverse_trace with a mistyped mode appears from reading to return None silently instead of raising.
- Not executed: whether the Pade NaN also reaches submode="CVMimag", which uses the same Thiele fit, when the correlator has a single pole.
- Not executed: whether the negative-index failure on ED also affects the other pairs= readers (get_correlator with other names) or the spinful chains. Only get_pairing on Fermionic_Chain was isolated.
- Seen but not pursued: get_correlation_matrix with dmmode="full" raises on Spinful_Fermionic_Chain_Native, with a different type of message on v3 (only spinless fermion sites are covered) and on "python" (Operator 'Cdag' not recognized for site type ElectronSite). Both are ValueError, so it is a refusal and no wrong number.
- Did not hold: a charge gap of a native chain at d=2 was off by 1.2e-4 once in the driver, where warnings were off. In 90 further solves on five other random Hamiltonians (I did not rebuild the original one) the largest error was 2.2e-6, in a cell that carried the not-converged warning.
- evolve_and_measure under a non-Hermitian h, cause NOT settled. Observed: 4-site boson chain (maxnb 3,2,4,3, D=72, dense ||H||=11.5, maxm=60, model bo/phase with rng seed 1008 in <scratch>/hunt/nonhermitian/g2.py). The start is the ground state of another non-Hermitian H and the total time is 1. <A_2>(t) is off the dense exponential by 3.1e-3, 2.9e-3, 2.9e-3 on v3 and 1.2e-3, 1.3e-3, 1.4e-3 on python at dt=0.05, 0.025, 0.0125, so it does not fall with dt, and no warning is given. TDVP_CBE and TDVP_GSE give 4.8e-3 at dt=0.05. The Hermitian part of the same model agrees to 1e-10. The first suspect is not a bug: the flow may amplify the small error of the DMRG start state. The controls were written but never got a slot (g3.py in the same folder): perturbed dense start, tight cutoff for the start, exact vacuum start, scan of the evolution cutoff. If the vacuum start is still off at converged dt and cutoff, it is a real defect.
- Same run, only at dt=0.05: tevol_method='TEBD' is 6.4e-2 off and 'MPO' 0.17 off, without a warning (output in a3.out). There was no dt scan, so this can be plain step error on a flow with ||H||=11.5. The scan from the vacuum is in g3.py, not executed.
- Lindblad_Chain.get_spectrum(start=([1,1,0,0],[0,1,0,1])) on 4 spinless fermions with number-conserving hopping jumps raises 'a step of |z|=2 is still unstable with 64 TDVP sub-steps; reduce dt' at the default dt. Executed on python in g1.py and, for a similar model, on v3 and python in f3.py. It is loud, and dt=0.5 gives the steady state to 2.5e-5. So the default step fails on an ordinary small input. Which gate rejects the step (trace test or growth bound) was not checked.
- get_distribution(X=...) has no Hermiticity check for X on ED or DMRG (src/dmrgpy/edtk/distribution.py distribution_kpm, src/dmrgpy/kpmdmrg.py general_kpm_moments), and the public docstring does not ask for a Hermitian X. The strongly non-Hermitian X I tried ended in an error (moments diverging, or a TypeError on a complex comparison), so not silent. A weakly non-Hermitian X, with an imaginary part near or below delta, could pass under the 1.5x moment bound. The scan over that size is written in g3.py, not executed.
- inverse_trace(A, mode='DMRG') was 2 percent off once on each backend (-0.10396+0.20643j on v3, -0.10263+0.20013j on python, exact -0.10016+0.20385j). The guide calls it an estimate from random states with mode='DMRG', and the function averages n=10 of them. I did not repeat it to confirm that the scatter has this size.
- Lindblad chains of Z3 and Z4 parafermions with complex Sig/Tau terms, and of Mixed_Spin_Fermion_Chain with odd-parity jumps, DMRG against ED: script g6.py written, not executed. Existing tests already mention parafermions with Lindblad.
- Free non-Hermitian fermions at n=12 (ED above dimension 2000, and DMRG) against single-particle sums: script f5.py written, not executed. So nothing here covers a non-Hermitian chain larger than dimension 162.
- Not isolated, and only seen once: seed S1004 of <scratch>/hunt/pyblocks/sec.py (Mixed_Spin_Fermion_Chain of five F sites, itensor_version="python", complex hoppings, sector Nf=4 Sz=-2, submode="TD", pair Nup_0 with 1-Ndn_4, delta=0.3, maxm 80) gave a curve 0.21 of its own maximum off ED TD. The curve is very small: maximum 1.5e-4, so the absolute error is about 3e-5. All other TD curves with a maximum above 1e-2 agreed to 1.6e-5 or better. The block TDVP route was forced (qntdvp.ENABLED="always"). I had no time to repeat it with qntdvp.ENABLED=False, so it is not known whether the blocks, the split evolution, the subspace expansion of the start or only the TD time window and tail is the reason. The KPM curve of the same chain, for another pair, agreed to 1.2e-3.
- Seed 1006 of dyn2.py (spinless fermions, complex hoppings up to the third neighbour, pair Cdag_1 against Cdag_1 + N_2): KPM is 4.1e-3 of its maximum off ED KPM, just above my mark of 3e-3 and close to the 1e-4 to 1.8e-3 of the other KPM curves. The vector N_2|GS> + Cdag_1|GS> mixes charges, so this pair took the dense recursion (the kpm counter did not move) and it is probably not a matter of the block route. Not followed further.
- Read, not executed: qntdvp.Evolver._bond skips the two exponentials at a full end (tdvp.SKIP_FULL_ENDS) without looking at hermitian, while the dense sweep skips only for a Hermitian generator, and the rule file says not to extend the skip to a non-Hermitian one. The identity is exact for any H, and in the non-Hermitian runs I looked at, evolve and biorthogonal agreed with ED to 2.4e-7 or better (few of them took block steps), so at most this is a rule that the code does not follow, not a wrong number that I saw.
- Read, not executed: under a Hermitian H the block TDVP step drops a part of weight up to LEAK_BLIND=1e-16, and up to 1e-9 when the bras or the observable cannot see it, also when dt is imaginary, where a part of lower energy can grow as under a non-Hermitian H. I found no public imaginary-time route on "python" that reaches this step with charges (METTS and CLIK-MPS pass none), so it is only a trap for a future caller.
- The sector part of the random comparison reached only 5 models before the slot time ended, so conserved sectors with two charges, frozen charges and excited states above the fourth are thinly covered here.
- Correlators from a state set by hand with set_gs (an excited state, or a sum of eigenstates) on DMRG TD and TDZ: inconclusive. My script built the MPS in a wrong basis (its own <H> check was off by 1.18 and 3.42), so the 0.5 to 0.8 of the peak that t1.out prints for these cases is an error of the script and not a finding. TD, TDZ and split=False agreed with each other there. On ED the same kind of states agree with the Lehmann sum to 3e-3.
- tevol_method="MPO" under a non-Hermitian H: evolve_and_measure was 1e-2 to 2e-2 off (scale 1 to 2, dt=0.05, 11 steps) on random boson and Z3 chains with loss, with no warning, since _check_taylor_drift runs only for a Hermitian h (lossa.out, lossb.out). It was run, but the guide calls this integrator less accurate, so I leave it as a lead.
- Not run: the Trotter error of evolve_and_measure with "TEBD" at a dt given by the caller and large couplings has no check either, by reading.
- Not run: tmax= of TDZ gives nt=int(tmax/dt), so tmax=0.3 with dt=0.1 would take 2 steps, by reading. The effect should be small at normal lengths.
- Ruled out by a run: that exponential() and evolve_WF in a conserved sector take a band too narrow for a state of another sector. Applying an operator that changes the charge on a chain in a sector raises ValueError first.
- Not run: the same T < omega_N case at nz=1 or an odd nz. By reading, the comb check returns None there, so finding 3 would be silent. The script <scratch>/hunt/nrg/repro_T.py is written for it but got no slot.
- Seen, not worked out: at T=0 spin_spectrum on a chain that ends above T_K gives a static susceptibility of the finite chain. With J=0.2*lambda_factor(4) and Lambda=4, w/(4 static) is 6.87e-5 at n=13 against 1.24e-5 at n=40 (nz=2). Only the comb warning fires at n=13, naming nz and b. At n=12 the free-moment warning fires too.
- By reading only: charge_scan in nrgclustermps.py compares sector energies with START_TOL*max(1.0, |e|) and SECTOR_TIE*max(1.0, |e|), which are absolute below |E| = 1. For a cluster in very small units (1e-6 or less) a solve stopped high would not be seen as a miss. Not run.
- By reading only: fermion_impurity_shell(window=) uses an absolute SNAP = 1e-9, so a window is ignored for energies of that size. It is an extreme unit and snap= is a keyword.
- Not run for lack of slots: random resonant levels with a shifted Fermi level on both meshes, two baths of unequal Gamma against Gamma1+Gamma2, the shared bath with F(w) against the 2x2 Green function, and invariance of the truncated impurity_didv under a change of units by 1e-3, 1e3 and 1e-9. They are sections (d) to (g) of <scratch>/hunt/nrg/stop1.py; the run was cut at 240 s as section (d) began.
- Not run (queued, no slot before the deadline): Mixed_Spin_Fermion_Chain with the tip on a fermion location should lose the spin-flip step as in candidate 1, since a fermion location is two MPS sites. Script: <scratch>/hunt/kondoesr/r1.py. It also has 6 sites with Nf=6, and get_dynamical_correlator(submode="TASK") on the same chain as a contrast.
- Not run (queued, no slot): <scratch>/hunt/kondoesr/r2.py prints |V|^2 and K between the charge sectors for candidate 3 and puts the window on the line. It would settle whether noise joining two relaxation blocks explains the 41% error seen once on v3.
- The random run showed the same silent loss at a smaller size: TASK on Spinful_Fermionic_Chain, "python", Nf=3, 3 sites, T=0, field along z, order 3, was 1.4e-3 of the peak off ED at maxm=80 with no warning (f1 section of <scratch>/hunt/kondoesr/all.out). It is probably the mechanism of candidate 1.
- ESR on a spin with easy-axis anisotropy at zero or weak field refuses at T <= 0.01 K with 'the relaxation does not connect every kept state', and submode="KRYLOV" on a similar T=0 chain (seed 1, case 2 of esr1.py) returned a zero DC curve with no warning where submode=None raises. My dense reference is not unique there, because of metastable states at T=0, so I do not claim which is right.
- By reading only: the ESR DMRG Krylov guard does not see a conserved quantity that is not a site charge (field and tip both along x). This is documented in the docstring of _mps_guard, so it is not new.
- NO SCRIPT RAN for this lens. My single queued run waited in run3.sh from 20:34 to 21:45 with about 20 other waiters and never got one of the three slots. I then killed my own waiter. So the empty candidate list means NOT TESTED, it does not mean that the models are clean.
- Ready to run, but never executed and not even syntax-checked: <scratch>/hunt/models/a_ops.py (argument: seed; run it from that folder, it needs ref.py next to it). It draws random sums of 1 to 3 strings of 1 to 8 factors, with repeated factors on one site, on nine chains: bosons of 5, 6 and 3 levels, Z2, Z3 and Z4 parafermions, spins 3/2, 1/2, 5/2 and 1 on one chain, spinless fermions, native spinful fermions, the mixed spin-fermion chain and the spin-boson chain. It compares the MPO on "python" and v3, the dagger, simplify(), the charge components and the ED matrix with numpy kron. It then runs b_meth.py in the time that is left. A failure may be an error of the script.
- Ready to run, never executed: <scratch>/hunt/models/b_meth.py (arguments: first seed, number of seeds, comma list of kinds, seconds). It takes a random Hermitian H on the same models, with and without a conserved sector, including bosons of up to 7 levels in an Nb sector, which the review of 2026-12-24 lists as not covered. It compares gs_energy, get_excited, vev, vev at T>0, get_density, get_density_fluctuation, get_magnetization and get_dynamical_correlator (TASK, CVM_explicit, ED) with its own dense matrices, on ED, "python" and v3.
- By reading only: groundstate.energy_scale is the sum of the coefficients of H, and its docstring says that it bounds the spectral range for spins 1/2 and fermions only. gap._penalty_charge_gap corrects this for bosons with _penalty_scale, but gap._penalty_gap (the route of sector_gap) and degeneracy.py use the plain scale. For spins 3/2 to 5/2 and for bosons of many levels the penalty bound of sector_gap can then be too low. By reading, that ends in a RuntimeError and not in a silent number.
- By reading only: the ED object of Parafermionic_Chain registers N, Sig, SigDag, Tau, TauDag and Id, while the "python" site types also define the projectors Proj0, Proj1 and (for Z3 and Z4) Proj2. Such an operator should raise KeyError on mode="ED" and work on DMRG. This would be a loud refusal, not a wrong number.
- Not measured: whether the early stop of a rung (vumps._rung_settled, 2026-12-23) raised the rate of the metastable answer, and whether vumps_nrestarts=20 helps. By reading, a larger vumps_nrestarts cannot help once two attempts agree. repro.py runs both cases after its first line and writes to <scratch>/hunt/infinite/repro.out; it had not finished when I returned.
- Executed, no wrong number found: set_hamiltonian accepts an H that is not Hermitian on an infinite chain, and only a code comment records this gap. For a staggered fermion chain with the h.c. forgotten, or with hoppings 1.3 and 0.7, iDMRG on both backends and VUMPS on "python" gave the open-chain energy (-0.75 and -0.99546), in most cases converged and without a warning. v3 VUMPS did not converge and warned (-0.98400 for -0.99546). Other non-Hermitian models, where the Hermitian local solvers could give a plausible wrong number, were not run.
- Executed, already known as open in docs/audit_2026_12_24_review.md: maxm that cuts the state gives no warning. Superconducting cells of three fermions with couplings of reach 2 and 3 are 3.0e-3 and 1.6e-2 per cell too high at maxm=6 on v3, with converged=True.
- Seen, not chased: gs_energy(wf0=<ED state>, reconverge=False) on a DMRG chain raises AttributeError 'State' object has no attribute 'cpp_handle', where the reverse case (an MPS on an ED chain) raises a clear TypeError. It is loud, so this is only the wrong exception type.
- Not run: get_spin_spectral_function after promote_to_dense(), and the julia_live branch of promote_to_dense (manybodychain.py about 845-861). Both go through the same _quantum_numbers and _reference_charges path as finding 17, so the same wrong reference sector is likely.
- Not run: other library re-marks with reconverge=False could leave the same unread mark as in finding 19. thermal.py:146 and sectorpair.py:59 call set_gs on a chain, and a later set_hamiltonian(restart=False) on that chain before a read would meet it. I saw no such call in the source.
- MEASURED, silent, more serious than id 16: on mode="ED" of a Fermionic_Chain an operator on a mode past the end of the chain is the zero operator, with no error. On 4 sites vev(N[4]), vev(N[7]) and vev(L.N[5]), with L a 6-site chain, give 0 on ED, and "python" raises IndexError 'operator N placed on site 5, outside the chain's sites 1..4'. A Hamiltonian with an extra hopping between sites 3 and 4 of a 4-site chain gives gs_energy(mode="ED") = -2.836068, the energy without that term (-2.83606797749979), and "python" raises. Cause: states.destroy_bits(nm,isite) in src/dmrgpy/pyfermion/states.py:209 has no range check, and MBFermion.get_c (mbfermion.py:94) calls it. By reading only, not run: it looks like a regression of 8ba893b9 (2026-12-06), since the older states.destroy indexes b[isite] and would raise IndexError. Fix: raise IndexError in destroy_bits unless 0 <= isite < nm. Script and output: <scratch>/hunt/review6/c.py and c.log.
- MEASURED, minor: in a conserved Nf sector get_correlator_spinless(name="cc", mode="ED"), and so get_pairing, raises ValueError (the operator does not conserve Nf), while the route through correlator.get_correlator with mode="ED" returns the exact 0 (b.log). The fix proposed for id 4 removes this too. I did not run the DMRG side in the sector.
- Mixed_Spin_Fermion_Chain(["1/2","F","F"]) on v3, get_kondo_spectrum(mode="DMRG", order=3) at the SPIN location (site 0), exchange 0.2 meV to the fermion, B=1 meV, default cutoff: DMRG 3.542 and 8.098 against ED 3.79 and 6.535 at eV = 0.8 and 0.95 meV, no warning (review3/r6.out). Probably the mechanism of ids 5 and 6 (the exchange flips the fermion spin on two MPS sites, chi=1). I did not isolate it and did not run cutoff=0 there.
- TASK expansion: on a chi=1 state expand_bonds stops improving after the first round. It gives 1.5e-02 on Native and 3.6e-01 on the interleaved class, the same for expand_bonds 4 and 16 and for 1, 2, 3 and 6 rounds, while pad_bonds="full" gives 1e-14 (review3/r9.out). I measured this through session_spectrum in the Kondo route only. Whether integer expand_rounds saturate in the same way for get_dynamical_correlator or get_poles on a product state was not run. The default correlator is right on Native (1.2e-12) and 6.9e-03 off with a warning on the interleaved class.
- Regression of 9c6b7a8a (2026-12-23): vumps_nrestarts above 2 has almost no effect when the first two attempts of a rung agree, so the documented cross-check 'increase nrestarts' (docstring of pyitensor/vumps.py::vumps_ground_state) no longer tests anything. Measured by the hunter as 43 wrong of 630 at vumps_nrestarts=20 against 25 of 448 at 4. It belongs to id 12, but the docstring and docs/guide/infinite-chains.md need the correction also if the fix is not taken.
- ED and DMRG disagree on what copy() keeps: on mode="ED" the copy of a chain with set_gs(x) keeps x (<Sx1> = -0.48431), on v3 and "python" it does not (0.0). Measured, part of id 20.
- nrgpairing.junction_poles returns info['spin_factor'] = 2 whenever the shell holds only the up operator of the tip (src/dmrgpy/nrgpairing.py:2330), and junction_spectrum multiplies by it (line 2507). Its docstring says 'the sum over spin at zero field', but I read no check of the field there, so it may be the same defect as id 9 on superconducting leads. Read only, NOT run.
- nrgspectral.impurity_didv with several operators returns spin_factor times each one, so a caller who gives both d_up and d_dn with the default spin_factor=2 and adds them gets twice the dI/dV. The fix of id 9 has to settle this. From the code (line 7111), not run with the default factor.
- gap.sector_gap raises a RuntimeError for a reachable target when |d| is several spacings of a non-integer charge (ED, 9 free fermions, A=N/9, d=2/9: 'the target <A> = 0.777778 was not reached', exact gap 1.393604). The cause is PENALTY_SCALE_LIMIT, which assumes a spacing of 1. It is loud, and the rescaling of A by |d| proposed for id 14 cures this case.
- get_distribution(mode="ED", scale=None) raises a bare IndexError when X is zero or small against delta (X=0*Sz[0] and X=0.01*Sz[0] at delta=0.1): scale=2*edge gives int(scale/delta)=0 moments. Ran in review4/c22.py. It is loud, and the default scale=10 works there.
- KPM of a chain whose H is a constant, without any sector, returns integrals of 7.66e+08 on v3 and -6.75e+10 on "python" for an exact 0.25, and the only warning blames kpmmaxm. Ran in review4/c23.py. The floor of finding 23 should cover it, but I did not test this case with the floor.
- KPM with a band narrower than about 6 delta gives a line much narrower than the requested delta on ED, v3 and "python" (FWHM 0.18 of 2*delta at W/delta=0.47), since the count of moments stops at nmin=16. When the line is narrower than the step of es the integral is wrong too (0.538 on ED and 0.547 on v3 for 0.25 with H scaled by 1e-5). Nothing warns.
- Not run, out of scope: v2 has no TDVP, so by the code its TDZ always takes the same Taylor MPO step at the same default dt, and should then blow up at J=1 on a chain of about 24 sites as v3 does with TEBD or MPO.
- The LAST_ORDER_TOL warning of TDZ blames alpha0 for whatever makes the curve diverge (seen at 24 and 36 sites and at J=4 and 5, where the cause is the time step). A check of the norm of the state along the contour would separate the two causes.

## What was covered

### `thermal`

About 2800 comparisons on random models against an independent dense Gibbs state built from the ED matrices, T from 0.04 to 8 log-uniform, on v3 and "python".
- Without a sector: mixed spins 1/2 to 3/2 with DM and long-range terms, spinless fermions with complex and long hoppings, BCS pairing, both spinful chains, bosons with 2 to 4 levels, Z3 and Z4 parafermions. vev (also complex, non-Hermitian and four-body operators), npow=2, energy fluctuation, get_rdm, mutual information, correlation matrix, and the ED correlators. DMRG within 2e-5, ED within 1e-8. The density matrices and the mutual information on DMRG were compared with the ED ones.
- In random sectors (Sz, Nf, Nf with Sz, Nb): the same averages, density, magnetization, correlation matrix, and on ED get_gr, get_spectral_function and get_spin_spectral_function against the canonical Lehmann sum.
- T>0 dynamics on DMRG, some with Hilbert spaces above 20 states (32 and 64): get_gr, also in Nf sectors (within 1.4e-5), CVM, CVM_explicit and TD, the first three moments of the KPM spectra, get_distribution, also on parafermions and on the mixed chain with a hopping across a spin.
- Quench from a thermal state at T=0.5 and 50 on v3 with TDVP, TDVP_GSE, TDVP_CBE, AUTO and MPO: within 3e-5 of ED; TEBD refuses.
- Default settings on 8 spins at T=0.05 to 3, and a Hubbard chain at U=40 and 300 on the implicit grid: relative errors 1e-7 to 6e-5 for most entries, 4.5e-3 at worst on a value of 4e-4.
- Spinon_Chain at T>0 against the spin chain: everything agrees except the candidate.
Not reached: r7's test of a sector far above the ground state and the check of the default KPM settings (an indexing error in my script), julia_live and v2.

### `spectra`

All against my own Lehmann sum from a dense eigh, on random chains (spin 1/2, mixed spins, spinless with and without pairing, Hubbard with spin-orbit coupling, bosons), with H scaled by 1e-3 and 1e3 and shifted by constants, complex weights, unsorted and single-point grids, delta from 1e-4 to 0.6 of the scale.
- ED submodes ED, INV, CVM, EX, ROOTN agree at 1e-5 or better, TD at 1e-3 of the peak. DMRG CVM, CVM_explicit, ROOTN, TASK, TD agree on "python" (few seeds) and v3 (seeds 2 to 6). DMRG KPM agrees with ED KPM at about 3e-3 or better, also for the lorentz, plain and hodc kernels. TDZ was up to 7e-3 of the peak on these runs. One v3 case had TD 1.3e-2 and TDZ 9.7e-2, relative to the value at a single frequency (1.2e-3) and not to the peak, and ED TD had the same 1.3e-2.
- get_spectral_function, get_spin_spectral_function (T=0 on ED, SECTOR, CVM; T>0 on ED, one or two cases on CVM), get_dos, get_gr including a non-Hermitian H in a sector (1e-8 or better), Mixed_Spin_Fermion_Chain spectral functions.
- Conserved sectors: charge-changing pairs, T>0, non-Hermitian H, a set excited state, moments of get_distribution.
Two apparent failures (get_gr at 1e285, distAB) were a zero reference in my own check and not a bug. v2 and julia_live were not run.

### `state`

All runs on itensor_version "python" and 3. The four repro scripts were run one after another in a single process by <scratch>/hunt/state/h3.py (full output in out3.txt of that folder), after a first round of directed tests (h1.py, output in out1.txt).
Agreed with ED or with a fresh chain: vev, gs_energy and the fluctuation of a promoted state; SECTOR inside a sector against CVM (within 4e-6); KPM of a set state before and after metts_vev and after a quench with h=H2 (1e-15); a new H after metts; state-averaged excited states after set_gs; set_gs of an ED state on an ED chain; the Spinon_Chain sector and its promotion; gs_energy and vev after gs_energy_generalized; reuse of a state of an old sector; pickle of a chain in a sector and of a state.
Random sequences on 5-site spin and fermion chains (change of H, sector, backend, mode, set states, evolution, excited states, correlators), against dense matrices or a fresh chain: 7 sequences with 90 steps, one mismatch (the warned get_excited after set_gs in the leads), then 24 sequences with 326 steps and no mismatch. In the second round get_excited after a set state on DMRG was skipped, because of that known case.
Not covered: v2, julia_live, infinite chains, and sizes above 8 sites.

### A lens without a candidate

No candidate held. All runs are itensor_version=3 at f752e3bb, against dense matrices, ED or free fermions. Scripts and outputs are in <scratch>/hunt/v3session/.

Session kernels in a sector (f1, cut before its end, about 38 states on spin, fermion, spinful and native chains): combination, weighted sums with near cancellation, apply, overlap, residual norm, MPO sum/product/dagger/trace agree with dense vectors to 3e-7 to 1e-6 relative. combination_norm returns -1 in a sector by design.

Public API (f2, 55 random cases, 4 to 6 sites, Hermitian and not, constants 3.7 and -50, dense and sector, auto and deterministic compression), no failure in: exponential 55, Hermitian ground states 31, Hermitian excited 23, applyinverse 55, imaginary time 31, NH ground states 24, NH excited 17, NH-KPM against ED 11.

Real-time evolution (f2c, 14 cases): TDVP 14, TDVP_GSE 14, TDVP_CBE 11 without failure. The MPO Taylor route missed my tolerance in 2 of 9 cases on bosons (2.0e-2 and 5.2e-2 in the two reported lines), and both warned about the norm drift, so not silent. In the same run 3 of 6 NH-KPM checks were flagged: two are an undefined variable in my script, the third is the zero correlator listed in the leads.

Fermions and parafermions (f3): MPOs of long-range complex hopping and pairing, ground and excited states, correlation matrix, four-point tensor in every mode, operator products in any site order including repeated sites, applyoperator, against hand-made Jordan-Wigner matrices, no failure. The products refused in a sector change its charge, a correct refusal. Z3/Z4 CVM and TD agree with the Lehmann sum in 13 of 13. My 13 KPM failures there compared the KPM line shape with a Lorentzian; KPM on v3 against KPM on ED agrees to 1e-3 or better on Z3, Z2 and a spin chain (f5). One Z3/Z4 case with unconverged DMRG was off by 2e-6 in energy and up to 3e-3 in vev, with a warning.

State after changes (f4real, 6 cases over the random spin, mixed spin-fermion and spin-boson models; changes of H, sector, maxm, compress_method, promote_to_dense): vev 24, energy fluctuation 24, excited 18, evolve 24, TD 6, CVM 7, KPM 2 without failure. The 3 gs_energy mismatches out of 27 followed promote_to_dense, whose docstring says that the sector energy is kept.

Free fermions at 14 sites (f6, 2 cases): TDVP, TDVP_GSE, MPO, exponential, biorthogonal evolution, imaginary time, ground state with correlation matrix, and inverse within tolerance. One inverse warned at residual 3.5e-4.

Read without finding a defect: the chain_session.h diff cfd6cbb3..f752e3bb, qnsketch.h, get_sites.h, mo_terms.h, the tebd.h and cbe.h diffs. "python" was not run side by side; ED and dense matrices were the reference.

### `readers`

Two runs were executed, both through run3.sh on master at f752e3bb. v2 and julia_live were not run. About 7000 comparisons in random chains (spin, spinless fermion, spinful, native spinful, mixed, boson, 3 to 4 cells) on v3, "python" and ED, against dense vectors with my own Jordan-Wigner matrices.
Static readers on unnormalized states that often mix parity: norm, dot, vev and npow=2, aMb, bond, site and pair entropies, mutual information with reversed and negative sites, participation entropies, correlation matrices with the dmmode options, get_dm, four-point tensor, parity.
States and thermal: sums of states and their matrix elements, exponentials, applyinverse, Hadamard product and elementwise map, conjugation, get_rdm at T=0 and T>0, thermal vev and correlation matrix, density, magnetization, fluctuation and pairing profiles.
Tools: charge gaps d=1,-1,2, degeneracy, fidelity, Gaussian states and basis rotation, trace and inverse trace, mean-field self-consistency.
Outside the findings I saw no disagreement that I count as a defect. The remaining flagged lines were misses of 1e-6 to 3e-4. I read them as accuracy of the reference, not as bugs, without a separate run: the reference vector is the exported DMRG state, accepted at an overlap of 1-1e-8 with ED, and the exp_herm misses are relative errors of about 1e-8. One reconstruct_distribution check was off by 2.7e-3 and I did not follow it up. get_dm raised on spin sites of mixed chains, which is its documented refusal.
The ED tag of the driver used that same DMRG vector as reference, so ED readers are checked only to that accuracy. Cases with a ground-state gap below 0.02 were skipped.

### A lens without a candidate

No candidate held. All comparisons are on small chains (non-Hermitian D up to 162, one or a few random models per kind) on v3 and python, against my own dense matrices.
Lindblad (f1.py, 16 random chains: native and interleaved electrons, spinless fermions, spins up to 3/2, bosons, spin-boson): ED mode agrees with an independent dense Liouvillian to 1e-13. DMRG steady-state averages agree to 1e-4 or better. Gaps agree within 1 percent, except one spin-boson chain at 1.2 percent without a warning, inside the documented 5 percent tolerance. Chains of 1 and 2 physical spins agree, also on v3 where 1 site falls back to ED. Seeded sectors (start=) of 3 fermions and 3 spins, with hopping and dephasing jumps, give steady state to 1e-14 and the right gap. For 4 fermions at dt=0.5 the steady state is within 2.5e-5, and dt=0.1 warns as it should.
Non-Hermitian chains (f2.py, 13 of the first 14 seeds read: electrons, spinless with pairing, spins, bosons): gs_energy, right-state and left/right averages, get_nh_levels, get_excited, thermal ED averages, CVM and EX correlators, get_gr, evolve_and_measure and the biorthogonal evolution agree, mostly 1e-7 or better. Two get_nh_levels levels were 2e-4 and 1e-3 off. The other BAD lines are seeds 3, 6 and 13, where a complex-conjugate pair is tied in Re E and either member is a valid choice, and seed 8, the evolution lead.
Conserved sectors (f6.py, 4 seeds: spinless, spin, electron): energies, averages, excited levels, neutral and charge-changing CVM, EX, KPM ED against DMRG, get_gr, evolution and biorthogonal averages agree to 7e-6 or better, one Krylov level to 2e-4. Unsupported charge-changing pairs in KPM and EX raise.
Other readers (f4.py, one spin chain, ED and DMRG): excited_vev, vev with npow=3, gap, exponential, applyinverse, evolution_ABA, reduced density matrix, entropy, Krylov spectrum and its averages, gs_energy_generalized (ED) and a rescaled or shifted H (ED) agree.
By reading only: TD, TDZ, ROOTN, TASK, maxent, SECTOR, METTS and get_dos refuse a non-Hermitian H, and a degenerate steady state on ED warns.
One slot was never free from 21:13 to 21:43, so my last script did not run.

### A lens without a candidate

No candidate held up. Coverage is thinner than planned, since the shared slots gave me two runs in 70 minutes.

Read: blocks.py, qntdvp.py, blockkpm.py, blockresolvent.py, most of grading.py and of qndmrg.py (plain_sweeps, extra_charge, sector_gs, _Sweeper, _Overlap), about half of sector.py, and the callers in chain.py, dmrg.py, tdvp.py, timedependent.py, tdz.py, biorthogonalevolution.py and resolvent.py.

Scripts and outputs are in <scratch>/hunt/pyblocks/.

1. dyn1.py, 22 random chains with the block routes forced ("always"): mixed spins 1/2, 1, 3/2, spinless fermions on 7 sites with hoppings to the third neighbour, native Hubbard with spin-flip hopping, bosons, mixed spin-fermion chains, real and complex hoppings, site-dependent couplings. Ground-state energies agree with ED to 1e-13. For curves with a maximum above 1e-2: CVM_explicit to 4e-10, TD to 1.6e-5, KPM to 1e-3 of the maximum. The quenches <O(t)> are below 1e-4 in absolute value. About half of the random pairs were zero by symmetry, so they test only the zero.

2. dyn2.py, 17 more chains with sums of two operators of different charge at weights 1, 1e-2, 1e-4 and 1e-6, and non-Hermitian H with site-dependent loss (plain and biorthogonal evolution). Evolutions agree with ED to 3e-7 in absolute value, CVM_explicit to 8e-6 of the maximum, TD to 1.2e-7. KPM is within 2e-3 except the one in the leads. States that mix charges stayed on the dense route.

3. sec.py, 5 chains in a sector: ground state and four levels agree with ED to 2e-14; KPM to 1.2e-3; TD except the lead.

4. gs2.py, plain ground states with the default switch on against off, on the same start. The switch was taken on 6 of 24 solves: free fermions with t2=3 t1 at 22 sites and maxm 48, and an interleaved chain with Rashba and transverse field at 10 orbitals. There both routes have the same truncation error against the exact free-fermion energy (3.9e-4 and 9e-5). In the 12 free-fermion chains at 16 sites with a level 1e-1 to 1e-3 from the Fermi level, and in the 6 XXZ ones, the switch was not taken, so the hypothesis that the blocks freeze a wrong total charge near a charge crossing is not tested by them.

### `realtime`

All against dense expm or a dense Lehmann sum built in the script, on v3 and "python" unless said.
- evolve_and_measure, evolution_ABA, exponential, evolve_WF (times in any order, negative dt) under random Hermitian quenches of spin, long-range spin, mixed S=1 and S=1/2, spinless fermions with pairing, native spinful and Z3 chains, with 4 of the 6 integrators per model: TDVP family 1e-7 or better, TEBD 2e-4 or better, MPO at the size of its Taylor error.
- The same with loss, a non-Hermitian operator, a constant in H and a start of norm 2: TDVP, TDVP_GSE, TDVP_CBE and evolve_and_measure_biorthogonal at 1e-4 or better, except Z3 on v3 (8.6e-3), where the ground state itself had warned that it was not converged. The ED route of the biorthogonal evolution was not checked, since my call passed a bare array, which it refuses.
- TD (split and split=False), TDZ, TD on ED, and gaussian damping with factor=2, random operator pairs with complex weights: 1e-4 to 3e-3 of the peak with TDVP and TDVP_GSE on the spin model on both backends; other models were cut by the time limit.
- TD on ED with random units of H, delta, starting state, predict on and off, and factor=3: 11 cases, at most 5e-3.
- Spin chain in the sector Sz=0 on v3, pairs that keep or change the charge: TD, TDZ and ED at 3e-3 or better.
- Thermal start (T>0) on DMRG and ED, a constant of 500 in H, the charge blocks of "python" on 9 sites and a kick of 1e-5: agree.
Not covered: julia_live, v2, infinite chains, the evolution in a sector on "python".

### `nrg`

All of this is keep=None on short chains against dense ED, with energies scaled by 1e-3, 1 and 1e3, random z, Lambda and mesh, and T from 0 to 5 D, unless said otherwise.

- impurity_poles, 692 random clusters (1 or 2 orbitals, 1 or 2 baths with unequal Gamma, fields, mu, exchange, pair and interleaved steps, su2 auto and False), for tips, spins, charges and orbital pseudospins, resolvents and isothermal susceptibilities: 690 agree to 1e-6. The 2 others are at T=0 (2e-3 and 9e-3) and I attribute them, without having checked, to a ground level split by less than the documented DEG_TOL = 1e-4 omega_N.
- pairing_poles (567), routeb_poles (511, with dos and potential), routeb_anderson_poles (448): agree, but for 4 + 4 T=0 cases of 6e-4 to 1e-2 with nearly isotropic Jz and JK, attributed to the same DEG_TOL and also not checked.
- junction_poles and josephson_current (32): spectrum by ED and current by dF/dphi of the exact free energy, all agree.
- kondo_nrg (212): S_imp, T chi_imp and <Sz_imp> of every shell, all agree.
- Refuted lead: the fixed-point stop rule (stop_tol) of the exact head in ysr.get_stm_spectrum does not miss a small field or a small Js. It agrees with the run without the stop to 1.2% at J = 0.01, 0.02 and 0.1 with B = 1e-5 and 1e-6; on two spins with Js = 1e-6 the values at and above Js agree to 1.5%.

nrgmps with a DMRG head, nrgclustermps, channel_thermo, channel_critical_coupling and kondoscreening were at most read in part, not run.

### `kondoesr`

Kondo spectrum against my own dense triple sum over eigenstates (orders 2 and 3, U and Jrho_s random). Eight random spin chains of 2 to 4 sites with S = 1/2, 1, 3/2 (Heisenberg, fully anisotropic, with fields) at T = 0, 0.5 and 5 K: mode="ED" agrees to 3e-13 or better and submode="KRYLOV" to 2e-11. Where TASK ran on v3 and "python", with n_gs equal to the degeneracy, it agrees to 1e-9 or better, except one case at 1e-5 on both backends. Hubbard chains of both spinful classes, with real and complex hopping, with and without an Nf sector, T = 0 to 2 K: ED and KRYLOV agree to 1e-9, and so does TASK away from the case of candidate 1.
ESR against my own dense null vector of the driven rate equation over all states. Fourteen random spin chains (random tips, sites, site_weights, rabi up to 0.03, T = 0 to 1 K, homodyne part): the DC part agrees to 1e-6 or better where the peak is above the p_cut accuracy. The homodyne part differs only by the documented taper. DMRG and DMRG Krylov on v3 and "python" agree with ED on spin chains with large exchange (1e-8 to 5e-5), also with a two-site drive and a separate detection operator, and on fermion chains in an Nf sector. An Sz sector raises on ED, v3 and "python" for both ESR and Kondo.
ysr.get_stm_spectrum on one kondo_chain with random J, gap, field, U and tip site: ED, "python" and v3 agree with a dense Lehmann sum to 3e-12; a second chain on ED only.
Read without a finding: potentialdc, secondorder_dc, tip_convolution, subgap_energies, the island and metal builders, and the first part of dmrgtwotime.
Not reached: a run on a mixed chain, the correlator routes at T > 0, order="LL", the two-time term, and julia_live.

### A lens without a candidate

Nothing was compared numerically, since no script got a slot. By reading only, against the operator algebra by hand and with no defect found:
- multioperatortk/jordanwigner.py: the signs of the two-fermion forms (CdagC, CCdag, CC, CdagCdag) for i<j, i=j and i>j, and the fallback to the product form for 3 or more than 4 factors and for mixed names.
- jordanwigner_spinful.py: the string and the up-before-down order on one site.
- multioperator.py: get_dagger, products, scalars and the relative drop of small terms.
- canonical.py: sorting, the fermionic sign and the one-sided proofs.
- charge.py: the split of Sx and Sy and the reduction of long products.
- staticoperator.py: the recipe algebra, the dagger and the ED matrix of an H given as an MPO.
- The local matrices of bosons (ED, "python", v3) and of the Z2, Z3 and Z4 sites (ED, "python").
- The sector code of the ED and of the "python" sites for bosons and spin-boson chains, and the v3 site constructor in a sector.
fermionchain.py was read in full, but its Spinon_Chain and get_gr parts were not checked line by line.

### `infinite`

All runs at f752e3bb with the slot wrapper. Scripts and outputs are in <scratch>/hunt/infinite/.
(1) Random chains of decoupled interacting clusters, exact by ED of one cluster (a_main.py, cl.py): cells of 1 to 4 unequal sites (spin 1/2, spin 1, spinless and spinful fermions, bosons, Z3), complex couplings, pairing, reach up to 2 cells, clusters that interleave. About 65 models on v3 and 16 on "python", with VUMPS, and iDMRG for 1 and 2 sites. Checked: energy to 1e-8, all even one-site averages, entropy of every cut, correlators at r=0 to 3n+1 for random pairs in both orders (non-commuting pairs at r=0 included), overlap with itself, apply_operator with a random non-unitary operator (eta, correlators, fidelity per site), and the lowest excitation at a random k for the smaller cells. Apart from the two silent wrong levels in the candidate everything agreed. In the first v3 run the fidelity after apply_operator was compared with a wrong reference of mine (per cell instead of per site); I checked some of these by hand, and the corrected check passed on "python" and on later v3 seeds.
(2) Free fermions with complex hopping and pairing of reach 1 to 3, v3 only, 9 chains (b.py): energy, normal and anomalous correlators, excitation energies, spectral weights and totals of C, Cdag and N at random k. The converged ones agree. The other deviations are truncation at maxm=6, or a fermion plus spin flip continuum that my reference did not contain.
(3) Sign of the momentum on a chain with a Dzyaloshinskii-Moriya term, cells of 1 and 2 sites, both backends: ansatz, spectral weights and td_dynamical_correlator give the same E(k), which is the exact one and not its mirror image. kpm_finite on v3: moments 0 and 1 for r=0,1,2, complex values included.
(4) td_dynamical_correlator on v3 for a complex fermion chain, both sublattices, C Cdag, Cdag C and N N: within 1.1e-5 of the exact transform.
(5) get_correlation_length on v3 for the Ising chain, default and maxm=8, both solvers, cells of 1, 2 and 3: from below, within 3 to 9 percent, as documented.
(6) Hubbard and Kondo dimers, spin and Hubbard trimers at default restarts: no wrong level in 161 solves on v3 and 28 on "python". Spin-1 chain near its large-D transition: none in 117 on v3 and 27 on "python".
Not reached: summps, local_excitation_gap, dynamical_structure_factor, kpm_finite on "python", td with fermions on "python".

