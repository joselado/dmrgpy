# Audit, 2026-12-10: eight-lens hole hunt of the commits since the third record of 2026-12-06

On the evening of 2026-12-10 we ran a hole hunt over the 28 commits
`3249269a..88522a6e`, everything since `docs/audit_2026_12_06c_hole_hunt.md`.
Eight hunters, one per lens, ran their repros on the workstation through one
slot with a 4 GB cap, and on a Triton worker job, all against `88522a6e` with
both extensions current. They returned 16 candidates, and the METTS fixer turned up a seventeenth during the fix pass, which went to its own reviewer. On the morning of 2026-12-11 the measurement of the gate of the block-sparse sector route turned up an eighteenth, also reviewed on its own. Every candidate went to
a reviewer briefed to refute it; three reviewers took the candidates by group.
All agents ran on Opus. The reviewers refuted one candidate, narrowed eight and
confirmed the rest, so 15 findings of the hunt, the one of the fix pass and the one of the gate measurement, 17 in all, are below. The refuted one is listed under
"Refuted" with its reason.

This file is the evidence, not a task list. Each finding keeps its repro and
gets a `**Status**` line. Where a hunter's own output was not saved to disk,
the record carries the reviewer's run, which repeats the claim; this is said
under the finding. The scripts import `dmrgpy` from the tree under test.

## The eight lenses

| Lens | Brief |
|---|---|
| `sum-kondo` | the leading-log Kondo flow, its energy cut `e_cut` and the cut-error estimate |
| `kondo-spectrum` | the Kondo and STM spectrum routes (ED, KPM, TASK, Krylov) on short chains and after a state is set |
| `kondo-esr-nrg` | Kondo screening, the Kondo cloud, ESR and the NRG chains |
| `biorthogonal-tdvp` | the biorthogonal real-time evolution after a non-Hermitian quench, its drift certificate |
| `ed-device` | the ED switch to the GPU (jax) and its Lanczos |
| `defaults-kpm` | the defaults raised on 2026-12-06, the session parameters, the KPM truncation check |
| `excited-scale` | scales of the excited-state checks and of the degeneracy window |
| `boson-metts` | boson quadratures and the METTS guard and sampling |

## Scope

The window `3249269a..88522a6e`; probing next to a commit was welcome, so
older defects reached that way count. Out of scope: the vendored ITensor and
TDVP folders, the three legacy quirks of `.claude/rules/cpp-backend.md`, the
open `docs/known_issue_*.md` items, everything in an earlier record
(including its Refuted, Left open, leads and Ruled out sections), gaps
`ROADMAP.md` marks as absent, and `itensor_version="julia_live"`. Every repro
ran as

```bash
run1.sh <tree>/src python3 <script>      # workstation: flock slot, MemoryMax=4G, BLAS threads pinned to 1
trun.sh <name> <tree> 'python3 <script>' # Triton: one core per job step, BLAS threads pinned to 1
```

## Findings
### 1. The `e_cut` check of the leading-log flow is blind to dropped states two spin flips away: on the S=2 adatom it reports `cut_error=0` and no warning while the cut moves the curve by 7.2% of the peak

severity **MEDIUM** &middot; CONFIRMED, NARROWED &middot; lens `sum-kondo` &middot; id `sum-kondo-1`

**Status**: FIXED in `e0ccbe66`. `leadinglog._cut_error_second_order` adds the second-order error of the dropped states; `cut_error` is the growth of the coupling times the larger of the two orders, and `info` gains `cut_error_second_order`. On the adatom the estimate went from 0 to 9.6e-2 and the call warns; over omega0 0.4 to 20 meV, J -0.02 to -0.1, it is 0.9 to 1.5 of the true error. The dI/dV is unchanged to the bit. Pinned by `tests/test_audit_2026_12_10_kondo.py::test_the_cut_check_sees_states_two_spin_flips_away` and `::test_the_cut_check_tracks_the_error_of_the_adatom`.

**Where**: src/dmrgpy/kondospectrumtk/leadinglog.py (`_cut_error`, `_cut_weight`, about 1112 to 1380)

The cut keeps the states below `e_cut` and estimates its error from the first-order coupling of every dropped state to an occupied one through a single tip-spin operator. On an impurity that conserves S^z, a state with |dM| >= 2 is reached by no single S^a, so it gives exactly zero to `cut_error_first_order`, `cut_error` and `cut_weight`, while the flow still feels it at relative order J^2. The test of the cut (`tests/test_kondo_leading_log_cut.py`) breaks S^z conservation with a 3e-5 Sx field, which is why it passes.

**Expected**: an estimate of the same order as the error. With D Sz^2 + B Sz, D = 1 meV, B = 0.05 meV, e_cut = 2 meV, T = 0: 7.2% of the peak at omega0 = 20 meV and J = -0.05, 4.2% at omega0 = 2 meV and J = -0.1, both silent; the error grows as J^2 (2.4e-3 at J=-0.01, 9.9e-3 at -0.02).

Reviewer's probe, the cut against the full flow and a hand-built 3-state flow (`a_cut.py`):

```python
# Review of sum-kondo F1: e_cut check blind to states no single tip-spin
# operator reaches from the occupied states.
import warnings
from types import SimpleNamespace
import numpy as np
from dmrgpy.kondospectrumtk import leadinglog

KB = 8.617333262e-5

def spin(s):
    m = np.arange(s, -s-1, -1); d = len(m)
    Sp = np.zeros((d, d), complex)
    for a in range(1, d): Sp[a-1, a] = np.sqrt(s*(s+1) - m[a]*(m[a]+1))
    return [(Sp + Sp.T)/2, (Sp - Sp.T)/(2j), np.diag(m).astype(complex)]

def ks_of(e, Se, T=0.):
    e = e - e[0]
    p = (e <= 1e-9*e[-1]).astype(float)
    return SimpleNamespace(e=e, p=p/p.sum(), dim=len(e), T=T, kB=KB,
                           Sx=Se[0], Sy=Se[1], Sz=Se[2])

def flow(ks, J, omega0, e_cut=None):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        g, info = leadinglog.leading_log_dIdV(ks, eVs, J, U=0., omega0=omega0, Gamma0=1e-6,
                                              sz_blocks=False, return_info=True, e_cut=e_cut)
    return g, info, [str(x.message)[:70] for x in w]

eVs = np.linspace(-1.5e-3, 1.5e-3, 31) + 1.3e-6
S = spin(2)
H = 1e-3*S[2]@S[2] + 5e-5*S[2]
e, v = np.linalg.eigh(H)
Se = [v.conj().T @ s @ v for s in S]
ks = ks_of(e.copy(), Se)
occ = np.flatnonzero(ks.p > 0)
drop = np.flatnonzero(ks.e > 2e-3)
print("levels (meV):", np.round(ks.e*1e3, 4), " occupied", occ, " dropped by e_cut=2 meV", drop)
print("max |<c|S^a|i>| over dropped c, occupied i:",
      max(np.max(np.abs(s[np.ix_(occ, drop)])) for s in Se))
# the cut flow must equal the full flow of the 3-state model built by hand
keep = np.setdiff1d(np.arange(5), drop)
ks3 = ks_of(e[keep].copy(), [s[np.ix_(keep, keep)] for s in Se])
for omega0 in (20e-3, 2e-3, 4e-4):
    for J in (-0.01, -0.02, -0.05, -0.1):
        full, inf_f, w_f = flow(ks, J, omega0)
        cut, info, w_c = flow(ks, J, omega0, e_cut=2e-3)
        hand, _, _ = flow(ks3, J, omega0)
        above, _, _ = flow(ks, J, omega0, e_cut=1.0)
        fin = np.isfinite(full) & np.isfinite(cut)
        peak = np.max(np.abs(full[fin]))
        true = np.max(np.abs(cut - full)[fin])/peak
        print("w0=%g J=%5.2f kept %d  true err %.3e  cut_error %.1e  first %.1e  cut_weight %.1e"
              "  max_coupling %.3f  |cut-hand| %.1e  |e_cut=1 - full| %.1e  nan %d" % (
              omega0, J, info["n_kept"], true, info["cut_error"], info["cut_error_first_order"],
              info["cut_weight"], info["max_coupling"],
              np.nanmax(np.abs(cut-hand))/peak, np.nanmax(np.abs(above-full))/peak, np.sum(~fin)))
        print("     warnings full:", w_f, " cut:", w_c)
```

Output (`a_cut.out`):

```
[run1] waiting for the slot 19:26:38
[run1] start 19:29:50
levels (meV): [0.   0.95 1.05 3.9  4.1 ]  occupied [0]  dropped by e_cut=2 meV [3 4]
max |<c|S^a|i>| over dropped c, occupied i: 0.0
w0=0.02 J=-0.01 kept 3  true err 2.386e-03  cut_error 0.0e+00  first 0.0e+00  cut_weight 0.0e+00  max_coupling 0.011  |cut-hand| 0.0e+00  |e_cut=1 - full| 0.0e+00  nan 0
     warnings full: []  cut: []
w0=0.02 J=-0.02 kept 3  true err 9.860e-03  cut_error 0.0e+00  first 0.0e+00  cut_weight 0.0e+00  max_coupling 0.023  |cut-hand| 0.0e+00  |e_cut=1 - full| 0.0e+00  nan 0
     warnings full: []  cut: []
w0=0.02 J=-0.05 kept 3  true err 7.154e-02  cut_error 0.0e+00  first 0.0e+00  cut_weight 0.0e+00  max_coupling 0.079  |cut-hand| 0.0e+00  |e_cut=1 - full| 0.0e+00  nan 0
     warnings full: []  cut: []
w0=0.02 J=-0.10 kept 3  true err 4.996e-01  cut_error 0.0e+00  first 0.0e+00  cut_weight 0.0e+00  max_coupling 0.405  |cut-hand| 0.0e+00  |e_cut=1 - full| 0.0e+00  nan 0
     warnings full: []  cut: ['leading_log_dIdV: the running coupling reaches 0.56 at 2 bias points; ']
w0=0.002 J=-0.01 kept 3  true err 3.322e-04  cut_error 0.0e+00  first 0.0e+00  cut_weight 0.0e+00  max_coupling 0.010  |cut-hand| 0.0e+00  |e_cut=1 - full| 0.0e+00  nan 0
     warnings full: []  cut: []
w0=0.002 J=-0.02 kept 3  true err 1.349e-03  cut_error 0.0e+00  first 0.0e+00  cut_weight 0.0e+00  max_coupling 0.022  |cut-hand| 0.0e+00  |e_cut=1 - full| 0.0e+00  nan 0
     warnings full: []  cut: []
w0=0.002 J=-0.05 kept 3  true err 8.933e-03  cut_error 0.0e+00  first 0.0e+00  cut_weight 0.0e+00  max_coupling 0.064  |cut-hand| 0.0e+00  |e_cut=1 - full| 0.0e+00  nan 0
     warnings full: []  cut: []
w0=0.002 J=-0.10 kept 3  true err 4.154e-02  cut_error 0.0e+00  first 0.0e+00  cut_weight 0.0e+00  max_coupling 0.180  |cut-hand| 0.0e+00  |e_cut=1 - full| 0.0e+00  nan 0
     warnings full: []  cut: []
w0=0.0004 J=-0.01 kept 3  true err 4.350e-05  cut_error 0.0e+00  first 0.0e+00  cut_weight 0.0e+00  max_coupling 0.010  |cut-hand| 0.0e+00  |e_cut=1 - full| 0.0e+00  nan 0
     warnings full: []  cut: []
w0=0.0004 J=-0.02 kept 3  true err 1.757e-04  cut_error 0.0e+00  first 0.0e+00  cut_weight 0.0e+00  max_coupling 0.021  |cut-hand| 0.0e+00  |e_cut=1 - full| 0.0e+00  nan 0
     warnings full: []  cut: []
w0=0.0004 J=-0.05 kept 3  true err 1.138e-03  cut_error 0.0e+00  first 0.0e+00  cut_weight 0.0e+00  max_coupling 0.059  |cut-hand| 0.0e+00  |e_cut=1 - full| 0.0e+00  nan 0
     warnings full: []  cut: []
w0=0.0004 J=-0.10 kept 3  true err 4.927e-03  cut_error 0.0e+00  first 0.0e+00  cut_weight 0.0e+00  max_coupling 0.142  |cut-hand| 0.0e+00  |e_cut=1 - full| 0.0e+00  nan 0
     warnings full: []  cut: []
[run1] end 19:29:56 rc=0
```

Reviewer's probe with a small transverse term E (`a2_E.py`):

```python
# Review of sum-kondo F1: e_cut check blind to states no single tip-spin
# operator reaches from the occupied states.
import warnings
from types import SimpleNamespace
import numpy as np
from dmrgpy.kondospectrumtk import leadinglog

KB = 8.617333262e-5

def spin(s):
    m = np.arange(s, -s-1, -1); d = len(m)
    Sp = np.zeros((d, d), complex)
    for a in range(1, d): Sp[a-1, a] = np.sqrt(s*(s+1) - m[a]*(m[a]+1))
    return [(Sp + Sp.T)/2, (Sp - Sp.T)/(2j), np.diag(m).astype(complex)]

def ks_of(e, Se, T=0.):
    e = e - e[0]
    p = (e <= 1e-9*e[-1]).astype(float)
    return SimpleNamespace(e=e, p=p/p.sum(), dim=len(e), T=T, kB=KB,
                           Sx=Se[0], Sy=Se[1], Sz=Se[2])

def flow(ks, J, omega0, e_cut=None):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        g, info = leadinglog.leading_log_dIdV(ks, eVs, J, U=0., omega0=omega0, Gamma0=1e-6,
                                              sz_blocks=False, return_info=True, e_cut=e_cut)
    return g, info, [str(x.message)[:70] for x in w]

eVs = np.linspace(-1.5e-3, 1.5e-3, 31) + 1.3e-6
S = spin(2)
H = 1e-3*S[2]@S[2] + 5e-5*S[2]
eVs = np.linspace(-1.5e-3, 1.5e-3, 31) + 1.3e-6
S = spin(2)
for E in (1e-5, 1e-4):
    H = 1e-3*S[2]@S[2] + 5e-5*S[2] + E*(S[0]@S[0] - S[1]@S[1])
    e, v = np.linalg.eigh(H)
    ks = ks_of(e.copy(), [v.conj().T @ s @ v for s in S])
    for omega0 in (20e-3, 2e-3, 4e-4):
        for J in (-0.02, -0.05):
            full, _, w_f = flow(ks, J, omega0)
            cut, info, w_c = flow(ks, J, omega0, e_cut=2e-3)
            fin = np.isfinite(full) & np.isfinite(cut)
            true = np.max(np.abs(cut-full)[fin])/np.max(np.abs(full[fin]))
            print("E=%g w0=%g J=%.2f kept %d true err %.3e cut_error %.2e ratio %.0f cut_weight %.1e warnings %s"
                  % (E, omega0, J, info["n_kept"], true, info["cut_error"], true/max(info["cut_error"], 1e-300),
                     info["cut_weight"], w_f + w_c))
```

**Reviewer**: CONFIRMED and narrowed. The cut flow equals the full flow of a hand-built 3-state model to the bit, and `e_cut=1` gives the full flow, so the cut itself works. Struck: a silent 46% (that run warns on the running coupling 0.56); the ratio 80 to 360 restated as 16 to 143 at E=1e-5 and 1 to 7 at E=1e-4; any number at T=0.5 K, where `e_cut` is raised above the m=+-2 states with a warning. At omega0 = 0.4 meV the error is below CUT_TOL, but the reported 0 breaks the README claim that the estimate is 0.74 to 1.8 of the error above 1e-4.

**Suggested fix**: add the second-order term, the share of |<c|S^a S^b|i>|^2 on the dropped c, to the estimate. Only `info` and the warnings change, not the dI/dV.

### 2. `ysr.get_stm_spectrum` reads a stale `_injected_state` after `set_gs` and then `restart()` or `set_hamiltonian()`, so its first ED call skips the level average and is 0.26 to 0.33 of the peak off

severity **MEDIUM** &middot; CONFIRMED &middot; lens `kondo-spectrum` &middot; id `kondo-spectrum-1`

**Status**: FIXED in `a833d70b`, NUMBERS CHANGE: ysr reads `_injected_state` only when `fc.has_ED_obj` is true. The first ED call after `set_gs` and a new Hamiltonian went from 0.26 to 0.33 of the peak off the level average to 1e-9. Pinned by `tests/test_audit_2026_12_10_kondo.py::test_stm_spectrum_averages_the_level_after_a_new_hamiltonian`.

**Where**: src/dmrgpy/ysr.py:1370; manybodychain.py:911 (`restart` and `set_hamiltonian` clear `has_ED_obj` only)

After `set_gs(state)` the ED object carries `_injected_state=True`. `restart()` and `set_hamiltonian()` set `has_ED_obj=False` but leave the object and its flag. ysr reads the flag without checking `has_ED_obj`, so the first call after the new Hamiltonian treats a fresh single solve as the state the caller set and skips the average over the degenerate ground level that `.claude/rules/kondo.md` asks for. The second call is right. This also breaks the rule that `restart()` is a cold start.

**Expected**: the documented average over the degenerate lowest level, which a fresh chain gives to 5e-14 of the peak.

Reviewer's probe (`b_stale.py`):

```python
# Review of kondo-spectrum F1: ysr.get_stm_spectrum reads a stale
# ED_obj._injected_state after restart() and skips the ground-level average.
import warnings, copy
import numpy as np
warnings.simplefilter("ignore")
from dmrgpy import ysr
ES = np.linspace(-1.2, 1.2, 13); KW = dict(mode="ED", submode="CVM", delta=0.06)
fc = ysr.spin_chain_on_metal(3, 2, site=[0, 2], Js=0.5, JK=2.0, Delta=0.3, Upen=6.0)
imp = fc.impurities[0]
es, ws = fc.get_excited_states(mode="ED", n=4)
print("lowest ED levels:", np.round(np.real(es), 10))
members = ysr._ed_ground_level(fc)
print("members of the ground level:", len(members))
single = []
for wf in members:
    c = copy.deepcopy(fc); c.set_gs(wf)
    single.append(ysr.get_stm_spectrum(c, ES, imp=imp, ground_level=False, **KW)[1])
avg = sum(single)/len(single)
pk = np.max(np.abs(avg))
print("|member0-member1|/peak = %.3f" % (np.max(np.abs(single[0]-single[1]))/pk))
fresh = copy.deepcopy(fc); fresh.restart()
r0 = ysr.get_stm_spectrum(fresh, ES, imp=imp, **KW)[1]
print("fresh chain, default call: |r-avg|/peak = %.1e" % (np.max(np.abs(r0-avg))/pk))
for how in ("restart", "set_hamiltonian"):
    c = copy.deepcopy(fc)
    c.set_gs(members[1])
    if how == "restart": c.restart()
    else: c.set_hamiltonian(c.hamiltonian)
    print(how, ": has_ED_obj", c.has_ED_obj, " ED_obj._injected_state",
          getattr(getattr(c, "ED_obj", None), "_injected_state", None))
    a = ysr.get_stm_spectrum(c, ES, imp=imp, **KW)[1]
    b = ysr.get_stm_spectrum(c, ES, imp=imp, **KW)[1]
    print("   1st call |a-avg|/peak = %.3f  |a-m0| %.1e  |a-m1| %.1e ; 2nd call |b-avg|/peak = %.1e"
          % (np.max(np.abs(a-avg))/pk, np.max(np.abs(a-single[0]))/pk,
             np.max(np.abs(a-single[1]))/pk, np.max(np.abs(b-avg))/pk))
```

Output of the reviewer's batch on Triton (this finding and findings 3 to 5) (`bcde.out`):

```
[trun] kondo-review step start 19:26:44
===== b_stale
+ for s in b_stale c_short d_screen e_cloud
+ echo '===== b_stale'
+ grep -v 'two-site DMRG can'\''t handle'
+ python3 _extra/b_stale.py
lowest ED levels: [-3.95055453 -3.95055453 -3.94584353 -3.94584353]
members of the ground level: 2
|member0-member1|/peak = 0.668
fresh chain, default call: |r-avg|/peak = 5.0e-14
restart : has_ED_obj False  ED_obj._injected_state True
   1st call |a-avg|/peak = 0.326  |a-m0| 6.6e-01  |a-m1| 8.0e-03 ; 2nd call |b-avg|/peak = 5.0e-14
set_hamiltonian : has_ED_obj False  ED_obj._injected_state True
   1st call |a-avg|/peak = 0.262  |a-m0| 7.1e-02  |a-m1| 6.0e-01 ; 2nd call |b-avg|/peak = 3.1e-14
===== c_short
+ for s in b_stale c_short d_screen e_cloud
+ echo '===== c_short'
+ grep -v 'two-site DMRG can'\''t handle'
+ python3 _extra/c_short.py
U=0 levels [0.    0.    0.002]  p [0.5 0.5 0. ]
  n_gs=2 raises NotImplementedError n_gs>1 sets each member of the ground-state manifold as the ground state of this chain's M
  ED (average)           [18.0015 14.4426 16.4153 20.658  20.658  16.4153 14.4426 18.0015]  |avg terms - ED| 0.0e+00
  member <Sz>=-1 alone   [17.6853 19.2568 21.8871 27.544  27.544  21.8871 19.2568 17.6853]
  hybrid (2nd,pot of member; Kondo averaged) [18.0015 17.5842 19.5569 23.7996 23.7996 19.5569 17.5842 18.0015]
  KPM n_gs=1             [18.0015 17.5842 19.5569 23.7996 23.7996 19.5569 17.5842 18.0015]  |kpm-ED|/peak 0.152  |kpm-hybrid|/peak 8.9e-07  |kpm-member|/peak 0.181
  default TASK route     |task-ED|/peak 0.0e+00
U=0.3 levels [0.    0.    0.002]  p [0.5 0.5 0. ]
  n_gs=2 raises NotImplementedError n_gs>1 sets each member of the ground-state manifold as the ground state of this chain's M
  ED (average)           [20.5337 17.0447 18.7649 22.9222 22.9177 18.5896 16.3644 19.9931]  |avg terms - ED| 0.0e+00
  member <Sz>=-1 alone   [19.9472 21.5187 24.149  29.8059 29.8059 24.149  21.5187 19.9472]
  hybrid (2nd,pot of member; Kondo averaged) [20.2634 19.8461 21.8189 26.0615 26.0615 21.8189 19.8461 20.2634]
  KPM n_gs=1             [20.2634 19.8461 21.8189 26.0615 26.0615 21.8189 19.8461 20.2634]  |kpm-ED|/peak 0.152  |kpm-hybrid|/peak 1.0e-06  |kpm-member|/peak 0.163
  default TASK route     |task-ED|/peak 0.0e+00
+ for s in b_stale c_short d_screen e_cloud
===== d_screen
+ echo '===== d_screen'
+ grep -v 'two-site DMRG can'\''t handle'
+ python3 _extra/d_screen.py
kondo_chain(S=1) ED: <N_0+N_1> = 2.0000000000000004  max|raw block| = 7.2e-33  schmidt = [0.5932 0.5122 0.4643 0.4125]  sum of squares 1.000
anderson_chain(3) tD=0 ed=-3 ED: trace w = 2.58e-30  M_imp = 2.579e-30  schmidt = [0.9278 0.373 ]
anderson_chain(3) tD=1e-09 ed=-3 ED: trace w = 1.78e-19  M_imp = 1.778e-19  schmidt = [0.8708 0.4917]
anderson_chain(3) tD=0.2 ed=-3 ED: trace w = 1.07e-02  M_imp = 1.068e-02  schmidt = [0.7071 0.7071]
anderson_chain(3) tD=0.2 ed=-0.5 ED: trace w = 8.42e-01  M_imp = 8.417e-01  schmidt = [0.7071 0.7071]
===== e_cloud
+ for s in b_stale c_short d_screen e_cloud
+ echo '===== e_cloud'
+ grep -v 'two-site DMRG can'\''t handle'
+ python3 _extra/e_cloud.py
kondo_chain(S=1): impurity [0, 1]  channels [[2, 3, 4, 5, 6]]
  code, connected: mu = 0.1009  Sigma = [1.     0.5346 0.5527 0.3351 0.3386 0.1189]  sum_rule 0.1189  xi nan
  by hand, total impurity S^z: mu = 0.1779  Sigma = [1.     0.4718 0.4923 0.2454 0.2494 0.    ]
  by hand, site 0 only:       mu = 0.1009  Sigma = [1.     0.5346 0.5527 0.3351 0.3386 0.1189]
  <Sz_tot> fluctuation <Sz_tot^2>-<Sz_tot>^2 = -5.6e-17
anderson_lead(6, B=0.1) connected Sigma(L-1) = -2.22e-16
anderson_lead(6, B=0) connected Sigma(L-1) = 0.00e+00
anderson_lead(5, B=0.1) connected Sigma(L-1) = 8.88e-16
spin_chain_on_metal(2,5): impurity [0, 1]  tip_spin 1  channels [[2, 3, 4, 5, 6]]
[trun] kondo-review step end 19:28:17 rc=0
```

**Reviewer**: CONFIRMED. The size depends on which member of the level the fresh solve returns (a superposition inside the level), so half the spread between the two members is not a bound: 0.26 and 0.33 of the peak here, 0.063 and 0.136 in the hunter's run. The `restart=False` branch reaches the same state by reading.

**Suggested fix**: read the flag only when `fc.has_ED_obj` is true. The first call after a new Hamiltonian then returns the average, so that number changes.

### 3. The KPM route of `get_kondo_spectrum` on a chain that falls back to ED, or is pinned to ED, mixes two T=0 conventions: the result is 0.152 of the peak off the level average and 0.18 off the single-state answer, and `n_gs=2` raises there

severity **LOW** &middot; CONFIRMED &middot; lens `kondo-spectrum` &middot; id `kondo-spectrum-2`

**Status**: OPEN, the author's choice between (a) exact sums and (b) the level average for every term.

**Where**: src/dmrgpy/kondospectrumtk/kondomethod.py (the `submode="KPM"`, `order=3`, `T=0` route); the ED fallback of short chains in mode.py

On a single S=1 site (which falls back to ED) or a chain pinned to `mode="ED"`, the second-order and potential terms come from the ED correlator of one state, while the Kondo term is averaged over the degenerate level. The output equals this hybrid to 1e-6 of the peak, which is neither convention. The default TASK route on the same chain is exact, so two DMRG submodes disagree on one chain.

**Expected**: either the level average (`mode="ED"`) or the single converged state of the documented `n_gs=1` contract.

Reviewer's probe (`c_short.py`):

```python
# Review of kondo-spectrum F2: get_kondo_spectrum(mode="DMRG", submode="KPM",
# order=3, T=0) on a chain that falls back to ED mixes one state (2nd order,
# potential) with the level average (Kondo term).
import warnings
import numpy as np
warnings.simplefilter("ignore")
from dmrgpy import spinchain
from dmrgpy.kondospectrumtk.edkondo import KondoSpectrum
from dmrgpy.kondospectrumtk import conductance
Dz = 1e-3
EV = np.array([-3e-3, -1.5e-3, -5e-4, -1.3e-5, 1.3e-5, 5e-4, 1.5e-3, 3e-3])
J, G0, w0 = -0.1, 5e-5, 20e-3
def mk():
    sc = spinchain.Spin_Chain(["S=1"], itensor_version="python")
    sc.set_hamiltonian(Dz*sc.Sz[0]*sc.Sz[0] + Dz*sc.Sz[0])
    return sc
for U in (0.0, 0.3):
    KW = dict(site=0, Jrho_s=J, U=U, T=0., omega0=w0, Gamma0=G0, order=3)
    sc = mk()
    _, ed = sc.get_kondo_spectrum(EV, mode="ED", **KW)
    ks = KondoSpectrum(sc, 0, T=0.)
    print("U=%g levels" % U, np.round(ks.e, 6), " p", np.round(ks.p, 3))
    gsv = sc.get_ED_obj().get_gs_array()
    # which eigenstate is the ED ground vector
    from numpy.linalg import eigh
    # project: weights on the kept eigenbasis are read through <Sz>
    szgs = np.real(sc.vev(sc.Sz[0], mode="ED"))
    def parts(p):
        ks.p = p
        d2 = conductance.second_order_dIdV(ks, EV, U=U)
        d3 = conductance.third_order_kondo_dIdV(ks, EV, J, omega0=w0, Gamma0=G0)
        dp = conductance.third_order_potential_dIdV(ks, EV, J, U, omega0=w0, Gamma0=G0) if U else 0*EV
        return d2, d3, dp
    pavg = ks.p.copy()
    deg = np.flatnonzero(pavg > 0)
    szk = np.real(np.diag(ks.Sz))
    k = [i for i in deg if abs(szk[i]-szgs) < 1e-8][0]
    p1 = np.zeros(ks.dim); p1[k] = 1.
    a2, a3, ap = parts(pavg)
    m2, m3, mp = parts(p1)
    hybrid = m2 + a3 + mp
    sc = mk()
    _, kpm = sc.get_kondo_spectrum(EV, mode="DMRG", submode="KPM", delta=2e-6,
                                   es=np.linspace(-1e-3, 4e-3, 5001), **KW)
    sc = mk()
    try:
        _, kpm2 = sc.get_kondo_spectrum(EV, mode="DMRG", submode="KPM", delta=2e-6,
                                        es=np.linspace(-1e-3, 4e-3, 5001), n_gs=2, **KW)
    except Exception as ex:
        kpm2 = None; print("  n_gs=2 raises", type(ex).__name__, str(ex)[:90])
    sc = mk()
    _, task = sc.get_kondo_spectrum(EV, mode="DMRG", **KW)
    pk = np.max(ed)
    print("  ED (average)          ", np.round(ed, 4), " |avg terms - ED| %.1e" % (np.max(np.abs(a2+a3+ap-ed))/pk))
    print("  member <Sz>=%+.0f alone  " % szgs, np.round(m2+m3+mp, 4))
    print("  hybrid (2nd,pot of member; Kondo averaged)", np.round(hybrid, 4))
    print("  KPM n_gs=1            ", np.round(kpm, 4), " |kpm-ED|/peak %.3f  |kpm-hybrid|/peak %.1e  |kpm-member|/peak %.3f"
          % (np.max(np.abs(kpm-ed))/pk, np.max(np.abs(kpm-hybrid))/pk, np.max(np.abs(kpm-(m2+m3+mp)))/pk))
    print("  default TASK route    ", "|task-ED|/peak %.1e" % (np.max(np.abs(task-ed))/pk))
```

Reviewer's probe, pinned ED (`h_pinned.py`):

```python
# lead 2 on a chain pinned to ED (not short): 3 sites, python, mode="ED" set on the chain
import warnings
import numpy as np
warnings.simplefilter("ignore")
from dmrgpy import spinchain
Dz = 1e-3
EV = np.array([-3e-3, -1.5e-3, -5e-4, -1.3e-5, 1.3e-5, 5e-4, 1.5e-3, 3e-3])
ES2 = np.linspace(-1e-3, 6e-3, 5001)
KW = dict(site=0, Jrho_s=-0.1, U=0.0, T=0., omega0=20e-3, Gamma0=5e-5, order=3)
def mk(pin):
    sc = spinchain.Spin_Chain(["S=1", "S=1/2", "S=1/2"], itensor_version="python")
    h = Dz*sc.Sz[0]*sc.Sz[0] + Dz*sc.Sz[0]          # |0>,|-1> degenerate on site 0
    h = h + 2e-3*(sc.Sz[1] + sc.Sz[2]) + 0.5e-3*(sc.Sx[1]*sc.Sx[2] + sc.Sy[1]*sc.Sy[2] + sc.Sz[1]*sc.Sz[2])
    sc.set_hamiltonian(h)
    if pin: sc.mode = "ED"
    return sc
sc = mk(False)
_, ed = sc.get_kondo_spectrum(EV, mode="ED", **KW)
print("ED (average of the level):", np.round(ed, 4))
_, d_task = mk(True).get_kondo_spectrum(EV, mode="DMRG", **KW)
print("pinned ED, mode=DMRG default (TASK):", np.round(d_task, 4), " off %.3f" % (np.max(np.abs(d_task-ed))/np.max(ed)))
_, d_kpm = mk(True).get_kondo_spectrum(EV, mode="DMRG", submode="KPM", delta=2e-6, es=ES2, **KW)
print("pinned ED, mode=DMRG submode=KPM:   ", np.round(d_kpm, 4), " off %.3f" % (np.max(np.abs(d_kpm-ed))/np.max(ed)))
```

Output of the pinned run (findings 3 and 5 on Triton) (`fgh.out`):

```
[trun] kondo-review step start 19:33:57
srun: Job 22207010 step creation temporarily disabled, retrying (Requested nodes are busy)
srun: Step created for StepId=22207010.75
===== f_api
API T=0.0 U=0.00 J=-0.05 w0 default: max|cut-full|/peak = 7.120e-02  warnings: []
API T=0.0 U=0.25 J=-0.05 w0 default: max|cut-full|/peak = 6.830e-02  warnings: []
API T=0.5 U=0.00 J=-0.05 w0 default: max|cut-full|/peak = 0.000e+00  warnings: ['leading_log_dIdV: e_cut=0.002 drops an occupied state or a f']
API T=0.5 U=0.25 J=-0.05 w0 default: max|cut-full|/peak = 0.000e+00  warnings: ['leading_log_dIdV: e_cut=0.002 drops an occupied state or a f']
===== g_cloud_full
kondo_chain(S=1) connected=False: Sigma(L-1) = 0.3469  warnings: ["Sigma(L-1) = 3.47e-01, not 0: the state is not a total-spin singlet (odd L, a filling away from N = L, or a maxm too small), so the sum rule does not close and xi_a is not the paper's"]
kondo_chain(S=1) connected=True: Sigma(L-1) = 0.1189  warnings: 0
===== h_pinned
ED (average of the level): [18.0015 14.4426 16.4153 20.658  20.658  16.4153 14.4426 18.0015]
pinned ED, mode=DMRG default (TASK): [18.0015 14.4426 16.4153 20.658  20.658  16.4153 14.4426 18.0015]  off 0.000
pinned ED, mode=DMRG submode=KPM:    [18.0015 17.5842 19.5569 23.7995 23.7995 19.5569 17.5842 18.0015]  off 0.152
[trun] kondo-review step end 19:40:17 rc=0
```

**Reviewer**: CONFIRMED, with the size restated: 0.152 off the average, 0.181 (U=0) and 0.163 (U=0.3) off the member. The output of the short-chain run is in the batch output under finding 2.

**Suggested fix**: two options, both of which change numbers on this route at a degenerate level only: (a) exact sums for every term, (b) the average over the level for the correlator terms too. This is the author's choice.

### 4. `get_kondo_screening` divides by rounding noise when the impurity charge is frozen away from one: `kondo_chain(S="1")` returns Schmidt values [0.593 0.512 0.464 0.413] on ED and [1.088 0.300] on v3 for a block of 7e-33

severity **LOW** &middot; CONFIRMED &middot; lens `kondo-esr-nrg` &middot; id `kondo-esr-nrg-1`

**Status**: FIXED in `2a04ebda`, NUMBERS CHANGE: `_impurity_charge_frozen` reads the Nf charge every term of H moves on the impurity; when it is zero and the state holds a number other than one, Schmidt values and rho are zeros with a RuntimeWarning. `kondo_chain(4, S="1")` went from [0.593 0.512 0.464 0.413] (ED) and [1.088 0.300 0 0] (v3) to zeros; tD=1e-9 is still normalized. An H set as an MPO keeps the old path. Pinned by `tests/test_audit_2026_12_10_kondo.py::test_screening_of_a_frozen_charge_is_zero_and_warns`.

**Where**: src/dmrgpy/kondoscreening.py:108-113 (`w > 0.0`)

When the single-occupancy block of the impurity is exactly zero, the code still normalizes it, since the test is `w > 0.0`. The code's own `else` branch ("no single occupancy, nothing to decompose", zeros) is the intended answer. The sign of the rounding decides the output: "python" returned zeros only because its noise came out negative. It also reaches the documented single-level domain: a decoupled, doubly occupied level of `anderson_chain(3)` gives w = 2.6e-30 and Schmidt values [0.93, 0.37].

**Expected**: zeros, as the else branch returns.

Reviewer's probe (`d_screen.py`):

```python
# Review of kondo-esr-nrg F1: get_kondo_screening normalizes rounding noise
# when the single-occupancy block is exactly zero.
import warnings
import numpy as np
warnings.simplefilter("ignore")
from dmrgpy import ysr, wilsonchain, kondoscreening
# (1) the hunter's input, ED
fc = ysr.kondo_chain(4, J=0.4, Lambda=2.0, S="1")
raw = kondoscreening.single_occupancy_block(fc, fc.impurity, mode="ED")
r = fc.get_kondo_screening(mode="ED")
print("kondo_chain(S=1) ED: <N_0+N_1> =", np.real(fc.vev(fc.Nup[0]+fc.Ndn[0]+fc.Nup[1]+fc.Ndn[1], mode="ED")),
      " max|raw block| = %.1e" % np.max(np.abs(raw)), " schmidt =", np.round(r["schmidt"], 4),
      " sum of squares %.3f" % np.sum(r["schmidt"]**2))
# exact: P1 = projector on one electron in total on sites 0,1; <P1> from the ED vector
# (2) a single level, the documented domain: decoupled (tD=0), doubly occupied (ed deep)
for tD, ed in ((0.0, -3.0), (1e-9, -3.0), (0.2, -3.0), (0.2, -0.5)):
    fc = wilsonchain.anderson_chain(3, ed=ed, U=1.0, tD=tD, Lambda=2.0)
    for mode in ("ED",):
        r = fc.get_kondo_screening(mode=mode)
        rho = kondoscreening.single_occupancy_block(fc, fc.impurity, mode=mode)
        print("anderson_chain(3) tD=%g ed=%g %s: trace w = %.2e  M_imp = %.3e  schmidt = %s"
              % (tD, ed, mode, np.real(np.trace(rho)), r["M_imp"], np.round(r["schmidt"], 4)))
```

**Reviewer**: CONFIRMED; the output is in the batch output under finding 2. The hunter's absolute threshold is the wrong shape: at tD = 1e-9 the weight is 1.8e-19, equal to M_imp, so it is genuine, while DMRG noise is about 1e-16. The reviewer did not re-run the v3 and "python" numbers.

**Suggested fix**: refuse or warn when H conserves the impurity charge and the state holds a number other than one; numbers change from noise to zeros on such inputs only.

### 5. `get_kondo_cloud` on an impurity of several sites measures the spin of site 0 only: on `kondo_chain(S=1)` with `connected=True` it returns mu 0.1009 against 0.1779 for the impurity spin and xi = NaN, silently

severity **LOW** &middot; CONFIRMED, NARROWED &middot; lens `kondo-esr-nrg` &middot; id `kondo-esr-nrg-2`

**Status**: FIXED in `f2dc53ee` for chains with one channel, NUMBERS CHANGE: with `imp=None` the impurity spin is the sum over `fc.impurity` and the lead leaves the impurity sites out; the connected sum rule is checked only on an Sz_tot eigenstate. `kondo_chain(5, S=1, B=0.05)`: mu 0.1009 to 0.1779, Sigma(L-1) 0.119 to 0, xi NaN to 5. The default on chains with several channels is unchanged and left to the author. Pinned by the cloud section of `tests/test_audit_2026_12_10_kondo.py`.

**Where**: src/dmrgpy/kondocloud.py:26, 162, 165, 217

The defaults are `imp = fc.impurity[0]` and `lead = fc.channels[0]`, which leaves the other impurity sites out. So mu, Sigma and xi describe one spin-1/2 constituent. With `connected=True`, Sigma(L-1) is 0.1189, exactly -(connected <Sz0 Sz1>)/mu; with the summed impurity spin it closes to 0. The default `connected=False` path warns, but names the wrong cause. On `spin_chain_on_metal` the default `imp=0` is not even the spin coupled to the metal. The module docstring line that the connected form has no sum rule is wrong for an Sz_tot eigenstate.

**Expected**: the cloud of the impurity spin, with the sum rule closing on an Sz_tot eigenstate.

Reviewer's probe (`e_cloud.py`):

```python
# Review of kondo-esr-nrg F2: get_kondo_cloud on an impurity of several sites.
import warnings
import numpy as np
warnings.simplefilter("ignore")
from dmrgpy import ysr, kondocloud, ysr as _y
def sums(fc, Simp_z, lead):
    v = lambda op: np.real(fc.vev(op, mode="ED"))
    sz = v(Simp_z); mu = v(Simp_z*Simp_z) - sz**2
    corr = np.array([v(Simp_z*fc.Sz[i]) - sz*v(fc.Sz[i]) for i in lead])
    return mu, 1.0 + np.concatenate([[0.], np.cumsum(corr)])/mu
fc = ysr.kondo_chain(5, J=0.4, Lambda=2.0, S="1", B=0.05)
print("kondo_chain(S=1): impurity", fc.impurity, " channels", fc.channels)
c = fc.get_kondo_cloud(mode="ED", connected=True)
print("  code, connected: mu = %.4f  Sigma = %s  sum_rule %.4f  xi %s" % (c["mu"], np.round(c["Sigma"], 4), c["sum_rule"], c["xi"]))
Sx, Sy, Sz = _y.impurity_spin(fc, fc.impurity)
mu, sig = sums(fc, Sz, fc.channels[0])
print("  by hand, total impurity S^z: mu = %.4f  Sigma = %s" % (mu, np.round(sig, 4)))
mu0, sig0 = sums(fc, fc.Sz[0], fc.channels[0])
print("  by hand, site 0 only:       mu = %.4f  Sigma = %s" % (mu0, np.round(sig0, 4)))
v = lambda op: np.real(fc.vev(op, mode="ED"))
print("  <Sz_tot> fluctuation <Sz_tot^2>-<Sz_tot>^2 = %.1e" % (v(sum(fc.Sz)*sum(fc.Sz)) - v(sum(fc.Sz))**2))
# the documented model: anderson_lead, connected form in a field
for L, B in ((6, 0.1), (6, 0.0), (5, 0.1)):
    fa = kondocloud.anderson_lead(L, ed=-0.5, U=1.0, Gamma=0.5, B=B)
    c = fa.get_kondo_cloud(mode="ED", connected=True)
    print("anderson_lead(%d, B=%g) connected Sigma(L-1) = %.2e" % (L, B, c["sum_rule"]))
fm = ysr.spin_chain_on_metal(2, 5, JK=0.4, Js=0.3, Lambda=2.0, B=0.05)
print("spin_chain_on_metal(2,5): impurity", fm.impurity, " tip_spin", fm.tip_spin, " channels", fm.channels)
```

Reviewer's probe of the full form (`g_cloud_full.py`):

```python
import warnings
import numpy as np
from dmrgpy import ysr
fc = ysr.kondo_chain(5, J=0.4, Lambda=2.0, S="1", B=0.05)
with warnings.catch_warnings(record=True) as w:
    warnings.simplefilter("always")
    c = fc.get_kondo_cloud(mode="ED", connected=False)
print("kondo_chain(S=1) connected=False: Sigma(L-1) = %.4f  warnings: %s" % (c["sum_rule"], [str(x.message) for x in w]))
with warnings.catch_warnings(record=True) as w:
    warnings.simplefilter("always")
    c = fc.get_kondo_cloud(mode="ED", connected=True)
print("kondo_chain(S=1) connected=True: Sigma(L-1) = %.4f  warnings: %d" % (c["sum_rule"], len(w)))
```

**Reviewer**: CONFIRMED and narrowed to LOW: both chains are Wilson chains, where the guide says sites are energy shells, not positions. Struck: "default imp = tip_spin" as the fix, since it gives Sigma(L-1) = 0.92. The outputs are in the batch outputs under findings 2 and 3. Nearby: the odd-L doublet at B=0 of the 12-06b record (lead at its line 932), which is not an Sz_tot eigenstate.

**Suggested fix**: use the summed impurity spin when `len(fc.impurity) > 1`, check the connected sum rule only on an Sz_tot eigenstate, and correct the docstring and the warning. Numbers change on such chains only.

### 6. MPS sums and operator-times-MPS products truncate at a stale session `maxm`: 30 on a fresh v3 session (7.2% off <wf|H^2|wf> on 12 sites), and the previously pushed value after the user changes `maxm` (72% off on v3, 50% on "python")

severity **MEDIUM** &middot; CONFIRMED &middot; lens `defaults-kpm` &middot; id `defaults-kpm-1`

**Status**: FIXED in `54a983ff`, NUMBERS CHANGE: `mpsalgebra.push_sweep_params` sends maxm, cutoff and mpomaxm before `summps_dmrg`, `StaticOperator.__mul__` and `__add__`, `exponential_dmrg` and the random start; `truncation_override` keeps the CVM and block-Davidson routes at their own bond dimension and restores the session; the v3 default is `maxm_ = 64`. On 12 Heisenberg sites <wf|H(H wf)> went from 7.2% (fresh v3), 72% (v3) and 50% ("python") low to 1.5e-15. A fresh v3 `random_mps()` has bond 64. Pinned by `tests/test_audit_2026_12_10_kpm_session.py`. The CVM leftover of the lead at `docs/audit_2026_12_06_hole_hunt.md:3191` is closed by the same change.

**Where**: src/dmrgpy/mpscpp3/chain_session.h:14935 (`int maxm_ = 30`); mpsalgebra.py `summps_dmrg`; multioperatortk/staticoperator.py `__mul__`

Two parts. 62691083 raised the default `maxm` in manybodychain.py and pyitensor/chain.py but left `maxm_ = 30` in the v3 session, so arithmetic before any call that pushes the parameters truncates at 30. And on both backends, `summps_dmrg` and `StaticOperator.__mul__` never push the parameters, so after the user changes `sc.maxm` they read whatever was pushed last. `applyoperator_dmrg` does push. This is the measured form of the class the lead at `docs/audit_2026_12_06_hole_hunt.md:3191` predicted for CVM by reading.

**Expected**: products and sums at the chain's own `maxm`: the MPO bracket aMb gives <wf|H^2|wf> to 1e-15.

Reviewer's probe (`f1_maxm.py`):

```python
"""defaults-kpm F1: MPS arithmetic that does not push the sweep parameters.
Anchor: <wf|H^2|wf> from the MPO bracket aMb (no MPS truncation), and the
bit-identity with an explicit push of a given maxm."""
import os, tempfile, numpy as np, warnings
warnings.simplefilter("ignore")
from dmrgpy import spinchain
n = 12
def heis(b):
    sc = spinchain.Spin_Chain([2]*n, itensor_version=b); h = 0
    for i in range(n-1): h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    sc.set_hamiltonian(h); return sc, h
def push(sc, m): sc._session.set_sweep_params(m, sc.nsweeps, sc.cutoff, sc.noise)
for b in (3, "python"):
    sc, h = heis(b); H = sc.toMPO(h)
    np.random.seed(3); wf = sc.random_mps()
    ex = sc.aMb(wf, h*h, wf).real
    q = lambda: wf.dot(H*(H*wf)).real
    print("%-6s chain maxm %d | exact <wf|H^2|wf> %.13f" % (b, sc.maxm, ex), flush=True)
    a = q(); print("   fresh session, toMPO product      %.13f rel %.1e" % (a, abs(a-ex)/ex), flush=True)
    for m in (30, 64):
        push(sc, m); c = q(); print("   after explicit push maxm=%-3d      %.13f rel %.1e  bit-identical to fresh: %s" % (m, c, abs(c-ex)/ex, c == a), flush=True)
    # stale after a change of sc.maxm: push 8 through a public call, then raise sc.maxm
    sc.maxm = 8; sc.applyoperator(sc.Sz[0], wf); sc.maxm = 64
    c = q(); print("   sc.maxm 8 (pushed by applyoperator) then sc.maxm=64: %.13f rel %.1e" % (c, abs(c-ex)/ex), flush=True)
    c2 = sc.applyoperator(h, sc.applyoperator(h, wf)); c2 = wf.dot(c2).real
    print("   applyoperator twice right after (pushes 64):        %.13f rel %.1e" % (c2, abs(c2-ex)/ex), flush=True)
    # a loaded bond-64 state on a fresh chain: sum wf+wf, exact ||2wf||^2 = 4<wf|wf>
    st = sc.applyoperator(h, sc.applyoperator(h, sc.applyoperator(h, wf))).normalize()
    fn = os.path.join(tempfile.mkdtemp(), "st.npz"); fn = sc.save_state(st, fn) or fn
    sb, hb = heis(b); w = sb.load_state(fn); s = w + w
    print("   loaded state on a fresh chain: ||w+w||^2/(4<w|w>) - 1 = %.2e" % (s.dot(s).real/(4*w.dot(w).real) - 1), flush=True)
    # control: solve first, then the same arithmetic on a fresh chain
    sd, hd = heis(b); sd.gs_energy(); w = sd.load_state(fn); s = w + w
    print("   control, solve first then load: ||w+w||^2/(4<w|w>) - 1 = %.2e" % (s.dot(s).real/(4*w.dot(w).real) - 1), flush=True)
```

Output (`f1.out`):

```
[run1] waiting for the slot 20:03:00
[run1] start 20:03:00
3      chain maxm 64 | exact <wf|H^2|wf> 1.9944589497492
   fresh session, toMPO product      1.8514985197801 rel 7.2e-02
   after explicit push maxm=30       1.8514985197801 rel 7.2e-02  bit-identical to fresh: True
   after explicit push maxm=64       1.9944589497492 rel 1.8e-15  bit-identical to fresh: False
   sc.maxm 8 (pushed by applyoperator) then sc.maxm=64: 0.5546344697045 rel 7.2e-01
   applyoperator twice right after (pushes 64):        1.9944589497492 rel 1.8e-15
   loaded state on a fresh chain: ||w+w||^2/(4<w|w>) - 1 = -1.24e-02
   control, solve first then load: ||w+w||^2/(4<w|w>) - 1 = -2.78e-15
python chain maxm 64 | exact <wf|H^2|wf> 2.0996029541768
   fresh session, toMPO product      2.0996029541768 rel 2.7e-15
   after explicit push maxm=30       2.0652408318893 rel 1.6e-02  bit-identical to fresh: False
   after explicit push maxm=64       2.0996029541768 rel 2.7e-15  bit-identical to fresh: True
   sc.maxm 8 (pushed by applyoperator) then sc.maxm=64: 1.0584516923412 rel 5.0e-01
   applyoperator twice right after (pushes 64):        2.0996029541768 rel 2.7e-15
   loaded state on a fresh chain: ||w+w||^2/(4<w|w>) - 1 = -2.22e-15
   control, solve first then load: ||w+w||^2/(4<w|w>) - 1 = -2.22e-15
[run1] end 20:03:02 rc=0
```

**Reviewer**: CONFIRMED. A fresh v3 product is bit-identical to an explicit push at maxm=30. The probe of `isHermitian` and `energy_variance` restore the session, so they are not triggers.

**Suggested fix**: push the sweep parameters at the point of use in `summps_dmrg` and `StaticOperator.__mul__`, as `applyoperator_dmrg` does, and set the v3 default to the Python one. Numbers change.

### 7. `get_distribution` computes the KPM doubling gap and never reads it, and reads `maxm` instead of `kpm_bond_dimension`: 0.57% of the peak off at 64 sites with a gap 13 times `KPM_DOUBLING_TOL`, and 7.6% at maxm=8, all silent

severity **MEDIUM** &middot; CONFIRMED, NARROWED &middot; lens `defaults-kpm` &middot; id `defaults-kpm-2`

**Status**: FIXED in `c173a220`: the distribution routes take `kpm_bond_dimension(self)` and call `check_kpm_truncation`. With maxm=8 and kpmmaxm=64 the moments went from 0.10 of mu_0 off to 3e-7; with maxm=8 the 7.6% error now warns. Default numbers are unchanged. Pinned by `tests/test_audit_2026_12_10_kpm_session.py::test_the_distribution_follows_kpmmaxm_and_checks_it`.

**Where**: src/dmrgpy/kpmdmrg.py:401 (`get_distribution`, `get_distribution_moments`)

The correlator routes go through `kpm_bond_dimension` and `check_kpm_truncation`, which warns naming `kpmmaxm` when the doubling identity of the moments fails. The distribution routes compute the same gap on the accelerated recursion and drop it, and take `self.maxm`, so `kpmmaxm` has no effect there.

**Expected**: the exact Chebyshev moments of (X-shift)/scale in the dense ED ground state, or a warning when they are not reached.

Reviewer's probe (`f2_dist.py`):

```python
"""defaults-kpm F2: get_distribution and kpmmaxm / the doubling gap.
Part A (12 sites): anchor = exact Chebyshev moments of X'=(X-shift)/scale in
the dense ED ground state (unique ground state), computed by hand; no kernel.
Part B (argv[1]=='big'): 32 sites, maxm 64 (default) against 128."""
import sys, time, warnings, numpy as np
from numpy.polynomial import chebyshev as C
from dmrgpy import spinchain
def tfim(b, n, g):
    sc = spinchain.Spin_Chain([2]*n, itensor_version=b); h = 0
    for i in range(n-1): h = h - sc.Sz[i]*sc.Sz[i+1]
    for i in range(n): h = h - 0.5*g*sc.Sx[i]
    sc.set_hamiltonian(h); return sc
def gap(sc):
    g = getattr(sc._session, "kpm_doubling_gap", None); return g() if callable(g) else g
def call(sc, X, wf, moments):
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        out = (sc.get_distribution_moments if moments else sc.get_distribution)(X=X, wf=wf, delta=0.1)
    return out, len(wl)
if len(sys.argv) < 2:
    n = 12
    for g in (1.0, 1.2):
        sc0 = tfim(3, n, g); X0 = sum(sc0.Sz[i] for i in range(n))
        ed = sc0.get_ED_obj(); v = np.asarray(sc0.get_gs(mode="ED").v).reshape(-1)
        xd = np.real(np.diag(ed.get_operator(X0).toarray())) if hasattr(ed.get_operator(X0), "toarray") else np.real(np.diag(ed.get_operator(X0)))
        p = np.abs(v)**2
        for b in (3, "python"):
            sc = tfim(b, n, g); X = sum(sc.Sz[i] for i in range(n)); sc.maxm = 64
            with warnings.catch_warnings():
                warnings.simplefilter("ignore"); wf = sc.get_gs()
            ref = None
            for maxm, kpmmaxm in ((64, None), (8, None), (8, 64), (64, 4)):
                sc.maxm, sc.kpmmaxm = maxm, kpmmaxm
                (mus, shift, scale), nw = call(sc, X, wf, True)
                mus = np.real(np.array(mus)); K = len(mus)
                xp = (xd - shift)/scale
                exact = np.array([np.sum(p*C.chebval(xp, [0]*k+[1])) for k in range(K)])
                merr = np.max(np.abs(mus - exact))/exact[0]
                (xs, ys), nw2 = call(sc, X, wf, False); ys = np.real(ys)
                if ref is None: ref = ys
                print("g=%.1f %-6s maxm=%2d kpmmaxm=%-4s K=%d max|mu-mu_exact|/mu0 %.2e | max|P-P(64)|/peak %.2e | session gap %.2e | warnings %d,%d" % (
                    g, b, maxm, kpmmaxm, K, merr, np.max(np.abs(ys-ref))/np.max(np.abs(ref)), gap(sc), nw, nw2), flush=True)
else:
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 32
    sc = tfim(3, n, 1.0); X = sum(sc.Sz[i] for i in range(n)); sc.maxm = 128; sc.nsweeps = 20
    t0 = time.time()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore"); wf = sc.get_gs()
    print("n=%d gs at maxm 128 %.0fs" % (n, time.time()-t0), flush=True)
    ref = None
    for maxm in (128, 64):
        sc.maxm = maxm; t0 = time.time()
        (xs, ys), nw = call(sc, X, wf, False); ys = np.real(ys)
        if ref is None: ref = ys
        print("n=%d maxm=%d max|P-P(128)|/peak %.2e session gap %.2e warnings %d %.0fs" % (
            n, maxm, np.max(np.abs(ys-ref))/np.max(np.abs(ref)), gap(sc), nw, time.time()-t0), flush=True)
```

Output, ED anchor (`f2A.out`):

```
[run1] waiting for the slot 20:03:21
[run1] start 20:03:38
g=1.0 3      maxm=64 kpmmaxm=None K=226 max|mu-mu_exact|/mu0 2.52e-07 | max|P-P(64)|/peak 0.00e+00 | session gap 1.17e-07 | warnings 0,0
g=1.0 3      maxm= 8 kpmmaxm=None K=226 max|mu-mu_exact|/mu0 1.00e-01 | max|P-P(64)|/peak 7.57e-02 | session gap 4.04e-02 | warnings 0,0
g=1.0 3      maxm= 8 kpmmaxm=64   K=226 max|mu-mu_exact|/mu0 1.00e-01 | max|P-P(64)|/peak 7.57e-02 | session gap 4.04e-02 | warnings 0,0
g=1.0 3      maxm=64 kpmmaxm=4    K=226 max|mu-mu_exact|/mu0 2.52e-07 | max|P-P(64)|/peak 0.00e+00 | session gap 1.17e-07 | warnings 0,0
g=1.0 python maxm=64 kpmmaxm=None K=226 max|mu-mu_exact|/mu0 2.55e-07 | max|P-P(64)|/peak 0.00e+00 | session gap 1.17e-07 | warnings 0,0
g=1.0 python maxm= 8 kpmmaxm=None K=226 max|mu-mu_exact|/mu0 1.05e-01 | max|P-P(64)|/peak 7.36e-02 | session gap 5.12e-02 | warnings 0,0
g=1.0 python maxm= 8 kpmmaxm=64   K=226 max|mu-mu_exact|/mu0 1.05e-01 | max|P-P(64)|/peak 7.36e-02 | session gap 5.12e-02 | warnings 0,0
g=1.0 python maxm=64 kpmmaxm=4    K=226 max|mu-mu_exact|/mu0 2.55e-07 | max|P-P(64)|/peak 0.00e+00 | session gap 1.17e-07 | warnings 0,0
g=1.2 3      maxm=64 kpmmaxm=None K=226 max|mu-mu_exact|/mu0 2.95e-07 | max|P-P(64)|/peak 0.00e+00 | session gap 1.28e-07 | warnings 0,0
g=1.2 3      maxm= 8 kpmmaxm=None K=226 max|mu-mu_exact|/mu0 1.40e-01 | max|P-P(64)|/peak 7.71e-02 | session gap 4.15e-02 | warnings 0,0
g=1.2 3      maxm= 8 kpmmaxm=64   K=226 max|mu-mu_exact|/mu0 1.40e-01 | max|P-P(64)|/peak 7.71e-02 | session gap 4.15e-02 | warnings 0,0
g=1.2 3      maxm=64 kpmmaxm=4    K=226 max|mu-mu_exact|/mu0 2.95e-07 | max|P-P(64)|/peak 0.00e+00 | session gap 1.28e-07 | warnings 0,0
g=1.2 python maxm=64 kpmmaxm=None K=226 max|mu-mu_exact|/mu0 2.98e-07 | max|P-P(64)|/peak 0.00e+00 | session gap 1.27e-07 | warnings 0,0
g=1.2 python maxm= 8 kpmmaxm=None K=226 max|mu-mu_exact|/mu0 1.09e-01 | max|P-P(64)|/peak 7.61e-02 | session gap 3.57e-02 | warnings 0,0
g=1.2 python maxm= 8 kpmmaxm=64   K=226 max|mu-mu_exact|/mu0 1.09e-01 | max|P-P(64)|/peak 7.61e-02 | session gap 3.57e-02 | warnings 0,0
g=1.2 python maxm=64 kpmmaxm=4    K=226 max|mu-mu_exact|/mu0 2.98e-07 | max|P-P(64)|/peak 0.00e+00 | session gap 1.27e-07 | warnings 0,0
[run1] end 20:04:22 rc=0
```

Output, critical TFIM at 32 and 64 sites against maxm=128 (Triton) (`f2_big.out`):

```
[trun] general-review step start 19:44:49
n=32 gs at maxm 128 1s
n=32 maxm=128 max|P-P(128)|/peak 0.00e+00 session gap 5.37e-07 warnings 0 90s
n=32 maxm=64 max|P-P(128)|/peak 5.61e-05 session gap 6.21e-05 warnings 0 31s
[trun] general-review step end 19:46:54 rc=0
```

Output, the same at maxm=64 (`f2_big64.out`):

```
[trun] general-review step start 19:47:20
n=64 gs at maxm 128 3s
n=64 maxm=128 max|P-P(128)|/peak 0.00e+00 session gap 2.98e-04 warnings 0 682s
n=64 maxm=64 max|P-P(128)|/peak 5.69e-03 session gap 1.32e-02 warnings 0 155s
[trun] general-review step end 20:01:22 rc=0
```

**Reviewer**: CONFIRMED and narrowed: "ignores kpmmaxm" contradicts the docstring of `kpm_bond_dimension` ("Every reader goes through here") and the rule's reader list, but the guide lists `kpmmaxm` only under the correlator methods. MEDIUM by the precedent of 12-06 finding 8. `kpm_moments_wfa_wfb` (accelerate=False) was not re-measured.

**Suggested fix**: read `kpm_bond_dimension(self)` and call `check_kpm_truncation`. Default numbers do not move; an explicit `kpmmaxm` does.

### 8. On v3 at `kpmmaxm` 2 or 3, the truncated KPM recursion of a U(1)-symmetric chain closes on a single delta, so the doubling identity holds to 1e-14 and nothing warns while the spectrum is 1.5 to 1.95 of the peak off ED

severity **LOW** &middot; CONFIRMED, NARROWED &middot; lens `defaults-kpm` &middot; id `defaults-kpm-3`

**Status**: FIXED in `d7278ef9` (warning only): `kpmdmrg.check_kpm_first_moments` compares mu_0 and mu_1 of the recursion with the exact brackets, relative to KPM_DOUBLING_TOL with no floor, on every KPM route of v3 and "python" but `kpm_energy_truncate`. The XX and Heisenberg chains at kpmmaxm 2 and 3 now warn; at maxm=64 on 24 to 32 sites it adds no warning. An error beyond mu_1 stays invisible to it. Pinned by `tests/test_audit_2026_12_10_kpm_session.py::test_a_recursion_closed_on_one_delta_warns`.

**Where**: the v3 KPM recursion and its doubling check (`kpmdmrg.check_kpm_truncation`)

With the XX chain at `kpmmaxm=2` and the Heisenberg chain at 2 and 3, the state of the recursion stays in a space where H acts as one number, so every moment is T_k of the first one and the doubling identity is exact. The check is blind there. The TFIM warns at these values, "python" warns everywhere, and XX at 3 warns. This is below the measured range of the rule (maxm 10 to 64).

**Expected**: a warning naming `kpmmaxm`.

Reviewer's probe (`f3_blind.py`):

```python
"""defaults-kpm F3: is the v3 doubling check blind at kpmmaxm 2-3, and are the
moments then those of a single delta? Anchor: ED KPM spectrum on the same
calibration, and the moments at kpmmaxm=64 (exact bonds at 10 sites)."""
import warnings, numpy as np
from dmrgpy import spinchain, kpmdmrg
es = np.linspace(-0.5, 5.0, 221)
def chain(b, model, n=10):
    sc = spinchain.Spin_Chain([2]*n, itensor_version=b); h = 0
    for i in range(n-1):
        if model == "TFIM": h = h + sc.Sz[i]*sc.Sz[i+1] + 0.5*sc.Sx[i]
        else:
            h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
            if model == "heis": h = h + sc.Sz[i]*sc.Sz[i+1]
    if model == "TFIM": h = h + 0.5*sc.Sx[n-1]
    sc.set_hamiltonian(h); return sc
def gap(sc):
    g = getattr(sc._session, "kpm_doubling_gap", None); return g() if callable(g) else g
for model in ("XX", "heis", "TFIM"):
    for b in (3, "python"):
        sc = chain(b, model)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore"); sc.gs_energy()
        A = sc.Sz[5]
        _, ref = sc.get_dynamical_correlator(mode="ED", submode="KPM", name=(A, A), es=es, delta=0.1)
        ref = np.real(ref); pk = np.max(np.abs(ref)); m64 = None
        for m in (64, 2, 3, 4):
            sc.kpmmaxm = m
            with warnings.catch_warnings(record=True) as wl:
                warnings.simplefilter("always")
                _, y = sc.get_dynamical_correlator(submode="KPM", name=(A, A), es=es, delta=0.1)
            g = gap(sc); warned = any("kpmmaxm" in str(w.message) for w in wl)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                mus = np.real(np.array(kpmdmrg.dynamical_correlator_moments(sc, name=(A, A), delta=0.1)[0]))
            if m64 is None: m64 = mus
            x0 = mus[1]/mus[0]; k = np.arange(len(mus))
            onedelta = np.max(np.abs(mus/mus[0] - np.cos(k*np.arccos(np.clip(x0, -1, 1)))))
            print("%-4s %-6s kpmmaxm=%2d err/peak %.2f gap %.1e warned %-5s | mu1/mu0 %.4f (exact-bond %.4f) | max|mu_k/mu_0 - T_k(mu1/mu0)| %.1e" % (
                model, b, m, np.max(np.abs(np.real(y)-ref))/pk, g, warned, x0, m64[1]/m64[0], onedelta), flush=True)
```

Output (Triton) (`f3.out`):

```
[trun] general-review step start 20:03:04
srun: Step created for StepId=22207010.91
XX   3      kpmmaxm=64 err/peak 0.00 gap 6.9e-10 warned False | mu1/mu0 -0.4124 (exact-bond -0.4124) | max|mu_k/mu_0 - T_k(mu1/mu0)| 1.2e+00
XX   3      kpmmaxm= 2 err/peak 1.95 gap 8.9e-15 warned False | mu1/mu0 -0.3556 (exact-bond -0.4124) | max|mu_k/mu_0 - T_k(mu1/mu0)| 4.9e-14
XX   3      kpmmaxm= 3 err/peak 1.83 gap 9.3e-01 warned True  | mu1/mu0 -0.4086 (exact-bond -0.4124) | max|mu_k/mu_0 - T_k(mu1/mu0)| 1.7e+00
XX   3      kpmmaxm= 4 err/peak 0.86 gap 3.9e-01 warned True  | mu1/mu0 -0.4122 (exact-bond -0.4124) | max|mu_k/mu_0 - T_k(mu1/mu0)| 1.7e+00
XX   python kpmmaxm=64 err/peak 0.00 gap 5.2e-10 warned False | mu1/mu0 -0.4124 (exact-bond -0.4124) | max|mu_k/mu_0 - T_k(mu1/mu0)| 1.2e+00
XX   python kpmmaxm= 2 err/peak 0.94 gap 7.2e-01 warned True  | mu1/mu0 -0.3876 (exact-bond -0.4124) | max|mu_k/mu_0 - T_k(mu1/mu0)| 1.7e+00
XX   python kpmmaxm= 3 err/peak 1.25 gap 6.3e-01 warned True  | mu1/mu0 -0.4083 (exact-bond -0.4124) | max|mu_k/mu_0 - T_k(mu1/mu0)| 1.6e+00
XX   python kpmmaxm= 4 err/peak 0.67 gap 5.2e-01 warned True  | mu1/mu0 -0.4119 (exact-bond -0.4124) | max|mu_k/mu_0 - T_k(mu1/mu0)| 1.6e+00
heis 3      kpmmaxm=64 err/peak 0.00 gap 2.1e-10 warned False | mu1/mu0 -0.4549 (exact-bond -0.4549) | max|mu_k/mu_0 - T_k(mu1/mu0)| 1.5e+00
heis 3      kpmmaxm= 2 err/peak 1.49 gap 1.6e-14 warned False | mu1/mu0 -0.3833 (exact-bond -0.4549) | max|mu_k/mu_0 - T_k(mu1/mu0)| 1.4e-13
heis 3      kpmmaxm= 3 err/peak 1.49 gap 1.6e-14 warned False | mu1/mu0 -0.3833 (exact-bond -0.4549) | max|mu_k/mu_0 - T_k(mu1/mu0)| 1.4e-13
heis 3      kpmmaxm= 4 err/peak 1.12 gap 1.7e-01 warned True  | mu1/mu0 -0.4559 (exact-bond -0.4549) | max|mu_k/mu_0 - T_k(mu1/mu0)| 1.9e+00
heis python kpmmaxm=64 err/peak 0.00 gap 1.1e-09 warned False | mu1/mu0 -0.4549 (exact-bond -0.4549) | max|mu_k/mu_0 - T_k(mu1/mu0)| 1.5e+00
heis python kpmmaxm= 2 err/peak 1.11 gap 3.5e-01 warned True  | mu1/mu0 -0.4372 (exact-bond -0.4549) | max|mu_k/mu_0 - T_k(mu1/mu0)| 1.9e+00
heis python kpmmaxm= 3 err/peak 0.97 gap 6.1e-01 warned True  | mu1/mu0 -0.4430 (exact-bond -0.4549) | max|mu_k/mu_0 - T_k(mu1/mu0)| 1.9e+00
heis python kpmmaxm= 4 err/peak 1.12 gap 1.9e-01 warned True  | mu1/mu0 -0.4559 (exact-bond -0.4549) | max|mu_k/mu_0 - T_k(mu1/mu0)| 1.9e+00
TFIM 3      kpmmaxm=64 err/peak 0.00 gap 3.6e-08 warned False | mu1/mu0 -0.6352 (exact-bond -0.6352) | max|mu_k/mu_0 - T_k(mu1/mu0)| 1.5e+00
TFIM 3      kpmmaxm= 2 err/peak 0.23 gap 3.2e-01 warned True  | mu1/mu0 -0.6344 (exact-bond -0.6352) | max|mu_k/mu_0 - T_k(mu1/mu0)| 1.8e+00
TFIM 3      kpmmaxm= 3 err/peak 0.17 gap 1.2e-01 warned True  | mu1/mu0 -0.6350 (exact-bond -0.6352) | max|mu_k/mu_0 - T_k(mu1/mu0)| 1.8e+00
TFIM 3      kpmmaxm= 4 err/peak 0.04 gap 1.0e-01 warned True  | mu1/mu0 -0.6352 (exact-bond -0.6352) | max|mu_k/mu_0 - T_k(mu1/mu0)| 1.6e+00
TFIM python kpmmaxm=64 err/peak 0.00 gap 3.6e-08 warned False | mu1/mu0 -0.6352 (exact-bond -0.6352) | max|mu_k/mu_0 - T_k(mu1/mu0)| 1.5e+00
TFIM python kpmmaxm= 2 err/peak 0.24 gap 3.2e-01 warned True  | mu1/mu0 -0.6344 (exact-bond -0.6352) | max|mu_k/mu_0 - T_k(mu1/mu0)| 1.8e+00
TFIM python kpmmaxm= 3 err/peak 0.17 gap 1.5e-01 warned True  | mu1/mu0 -0.6350 (exact-bond -0.6352) | max|mu_k/mu_0 - T_k(mu1/mu0)| 1.8e+00
TFIM python kpmmaxm= 4 err/peak 0.04 gap 9.7e-02 warned True  | mu1/mu0 -0.6352 (exact-bond -0.6352) | max|mu_k/mu_0 - T_k(mu1/mu0)| 1.6e+00
[trun] general-review step end 20:05:53 rc=0
```

**Reviewer**: CONFIRMED and narrowed to the U(1) chains and kpmmaxm 2 to 3.

**Suggested fix**: compare mu_1 of the recursion with the exact bracket <a0|H~|a0> of the MPO, which is 0.057 to 0.071 of mu_0 off here; no floor. Only a warning changes.

### 9. The drift eps of the biorthogonal evolution can sit 110 times below the error, relative to max|O_LR|, once beta falls under about 1e-5, while the plan, the docstring and the guide say it measures the error

severity **LOW** &middot; CONFIRMED, NARROWED &middot; lens `biorthogonal-tdvp` &middot; id `biorthogonal-1`

**Status**: FIXED in `0a47de0f` (documentation): the plan, the module docstring and `docs/guide/real-time.md` say eps is a consistency check, with the error 8 to 15 times eps while beta is above 1e-4 and up to 110 times below 1e-5. No warning on eps/min(beta) (rule in `.claude/rules/dynamics.md`). No number changes.

**Where**: docs/biorthogonal_tdvp_plan.md:57-58; the module docstring of the biorthogonal evolution; docs/guide/real-time.md

A truncation error made early keeps its share of <L|R> from that time on, while its share of O_LR keeps growing as beta falls. So eps freezes while the error grows. On the 6-site non-normal XY chain (g=2.0, maxm 64, cutoff 1e-12) the relative error is 110 times eps. In every scanned run the warning decision was still right when the error is measured against |O_LR|; no silent percent-level error was found.

**Expected**: documentation that says eps is a consistency check, not an error bound, below beta of about 1e-5.

Reviewer's probe, the time series (`c1_time.py`):

```python
"""C1 time series at g=2.0: does eps(t) freeze while the error grows as 1/beta(t)?"""
import numpy as np
exec(open("c1_drift.py").read().split("cases = [")[0])
r, beta, ident = ref(2.0, 61, 0.05)
vals, rep, nw = mps("python", 2.0, 61, 0.05, 1e-12)
e = np.abs(vals - r)
for k in range(0, 61, 6):
    print("t=%.2f beta %.1e |ref| %6.2f err %.2e eps %.2e err*beta %.1e" % (k*0.05, beta[k], abs(r[k]), e[k], rep["eps"][k], e[k]*beta[k]), flush=True)
```

Output (`c1_time.out`):

```
[run1] waiting for the slot 19:58:07
[run1] start 20:00:33
t=0.00 beta 1.0e+00 |ref|   0.44 err 9.38e-15 eps 2.22e-16 err*beta 9.4e-15
t=0.30 beta 8.7e-01 |ref|   0.44 err 8.75e-08 eps 2.33e-08 err*beta 7.6e-08
t=0.60 beta 4.8e-01 |ref|   0.38 err 1.17e-06 eps 6.06e-08 err*beta 5.7e-07
t=0.90 beta 1.6e-01 |ref|   0.36 err 6.19e-06 eps 1.15e-06 err*beta 9.6e-07
t=1.20 beta 3.3e-02 |ref|   0.93 err 3.57e-05 eps 1.03e-06 err*beta 1.2e-06
t=1.50 beta 5.9e-03 |ref|   2.29 err 1.28e-04 eps 2.64e-06 err*beta 7.5e-07
t=1.80 beta 1.0e-03 |ref|   4.50 err 3.37e-04 eps 2.64e-06 err*beta 3.4e-07
t=2.10 beta 1.8e-04 |ref|   7.38 err 7.42e-04 eps 2.64e-06 err*beta 1.4e-07
t=2.40 beta 3.6e-05 |ref|  10.09 err 1.40e-03 eps 2.64e-06 err*beta 5.1e-08
t=2.70 beta 7.5e-06 |ref|  11.00 err 2.30e-03 eps 2.60e-06 err*beta 1.7e-08
t=3.00 beta 1.7e-06 |ref|   7.79 err 3.27e-03 eps 2.57e-06 err*beta 5.5e-09
[run1] end 20:00:35 rc=0
```

Reviewer's scan at 8 and 10 sites (`c1_scan2.py`):

```python
import numpy as np, time
exec(open("c1_drift.py").read().split("cases = [")[0])
for nn in (8, 10):
    n = nn
    for g in np.arange(0.8, 1.65, 0.1):
        t0 = time.time()
        r, beta, ident = ref(g, 61, 0.05); vals, rep, nw = mps("python", g, 61, 0.05, 1e-12)
        e = np.abs(vals-r); M = np.max(np.abs(r)); rel = np.max(e)/M; eps = rep["certificate"]
        print("n=%d g=%.2f cut=1e-12 T=3.0 rel %.2e eps %.2e rel/eps %.0f minbeta %.1e warned %d%s (%.0fs)" % (
            n, g, rel, eps, rel/max(eps,1e-300), np.min(beta), nw, "  <-- SILENT >1e-3" if (rel > 1e-3 and nw == 0) else "", time.time()-t0), flush=True)
```

Output (`c1_scan2.out`):

```
[run1] waiting for the slot 19:55:07
[run1] start 19:55:11
n=8 g=0.80 cut=1e-12 T=3.0 rel 8.86e-06 eps 1.95e-06 rel/eps 5 minbeta 2.7e-01 warned 0 (3s)
n=8 g=0.90 cut=1e-12 T=3.0 rel 1.10e-05 eps 5.04e-06 rel/eps 2 minbeta 1.7e-01 warned 0 (3s)
n=8 g=1.00 cut=1e-12 T=3.0 rel 3.53e-05 eps 9.69e-06 rel/eps 4 minbeta 8.5e-02 warned 0 (3s)
n=8 g=1.10 cut=1e-12 T=3.0 rel 4.25e-05 eps 2.27e-05 rel/eps 2 minbeta 3.4e-02 warned 0 (3s)
n=8 g=1.20 cut=1e-12 T=3.0 rel 8.07e-05 eps 5.03e-05 rel/eps 2 minbeta 1.1e-02 warned 0 (3s)
n=8 g=1.30 cut=1e-12 T=3.0 rel 1.37e-04 eps 1.11e-04 rel/eps 1 minbeta 2.5e-03 warned 0 (3s)
n=8 g=1.40 cut=1e-12 T=3.0 rel 4.87e-04 eps 4.75e-04 rel/eps 1 minbeta 4.5e-04 warned 0 (3s)
n=8 g=1.50 cut=1e-12 T=3.0 rel 4.35e-03 eps 4.33e-03 rel/eps 1 minbeta 6.9e-05 warned 1 (3s)
n=8 g=1.60 cut=1e-12 T=3.0 rel 2.64e-02 eps 2.66e-02 rel/eps 1 minbeta 9.0e-06 warned 1 (3s)
n=10 g=0.80 cut=1e-12 T=3.0 rel 9.68e-06 eps 1.41e-06 rel/eps 7 minbeta 2.4e-01 warned 0 (16s)
n=10 g=0.90 cut=1e-12 T=3.0 rel 3.07e-05 eps 2.33e-06 rel/eps 13 minbeta 1.3e-01 warned 0 (16s)
n=10 g=1.00 cut=1e-12 T=3.0 rel 6.46e-05 eps 5.86e-06 rel/eps 11 minbeta 5.7e-02 warned 0 (16s)
n=10 g=1.10 cut=1e-12 T=3.0 rel 1.39e-04 eps 1.41e-05 rel/eps 10 minbeta 1.9e-02 warned 0 (16s)
n=10 g=1.20 cut=1e-12 T=3.0 rel 1.13e-04 eps 6.23e-05 rel/eps 2 minbeta 4.3e-03 warned 0 (16s)
n=10 g=1.30 cut=1e-12 T=3.0 rel 5.75e-04 eps 5.84e-04 rel/eps 1 minbeta 7.0e-04 warned 0 (16s)
n=10 g=1.40 cut=1e-12 T=3.0 rel 4.70e-03 eps 4.56e-03 rel/eps 1 minbeta 7.8e-05 warned 1 (16s)
n=10 g=1.50 cut=1e-12 T=3.0 rel 1.84e-02 eps 1.70e-02 rel/eps 1 minbeta 6.0e-06 warned 1 (16s)
n=10 g=1.60 cut=1e-12 T=3.0 rel 1.04e-01 eps 1.09e-01 rel/eps 1 minbeta 3.4e-07 warned 1 (17s)
[run1] end 19:58:07 rc=0
```

**Reviewer**: CONFIRMED and narrowed to the documentation. Struck: "up to ~1200x", which is absolute error over eps for an observable that reaches 11; the implied silent percent-level error; the size outside this chain (at 8 and 10 sites eps follows the error within 1 to 13). The hunter's fix, a warning on eps/min(beta), would warn on validated runs (2.6e-3 at an error of 5.6e-5).

**Suggested fix**: reword the plan, the docstring and the guide. No number changes.

### 10. On v3, any MPS whose site indices are not the session's current ones aborts the whole process (SIGABRT) in `vev(wf=)` and `StaticOperator*MPS`: a state from another sector, from re-setting the same sector, from a deepcopy or from another chain

severity **LOW** &middot; CONFIRMED &middot; lens `biorthogonal-tdvp` &middot; id `biorthogonal-2`

**Status**: FIXED in `0b507074`: every v3 method that takes a ket checks its site indices (`require_sites`) and throws `std::invalid_argument`, a ValueError in Python, with the same message as "python" (`_check_wf_sites`). `overlap_mps` is left, so v3 `dot` across chains still works; on "python" it raises the clear ValueError, a difference left to the author. Pinned by `tests/test_audit_2026_12_10_low.py::test_a_state_of_another_site_set_raises_value_error`. No number changes.

**Where**: src/dmrgpy/mpscpp3/chain_session.h (`vev`, `apply_operator`, `apply_pure_operator`, `tdvp_step`)

`set_conserved_sector` always rebuilds `sites_`, so a state taken before it, even in the same sector, has foreign indices. ITensor then aborts inside `findIndex` or `applyMPO`. "python" raises, but with an unclear "scalar() called on a rank-24 ITensor" on a cross-chain or deepcopied state. The cpp-backend rule says the sector code throws rather than aborts, and the tier principle asks for the same exception type on v3 and "python".

**Expected**: a Python exception naming the cause, on both backends.

Reviewer's probe (`c2_sector.py`):

```python
"""C2: which calls with an MPS of another site set abort v3, and what does
"python" do? One subprocess per case, so an abort does not end the driver."""
import subprocess, sys
PRE = r'''
import numpy as np, warnings
warnings.simplefilter("ignore")
from dmrgpy import fermionchain
n = 6
def chain(v):
    fc = fermionchain.Fermionic_Chain(n, itensor_version=v); fc.maxm = 32
    fc.set_hamiltonian(sum(fc.Cdag[i]*fc.C[i+1]+fc.Cdag[i+1]*fc.C[i] for i in range(n-1)) + sum(0.3*(-1)**i*fc.N[i] for i in range(n)))
    return fc
fc = chain(V)
'''
CASES = {
 # the hunter's trigger: solved at Nf=2, chain moved to Nf=4
 "sector Nf=2 -> Nf=4, vev(wf=)": "fc.set_conserved_sector(Nf=2); wf = fc.get_gs(); fc.set_conserved_sector(Nf=4); print(fc.vev(fc.N[2], wf=wf).real)",
 "sector Nf=2 -> Nf=4, N*wf":     "fc.set_conserved_sector(Nf=2); wf = fc.get_gs(); fc.set_conserved_sector(Nf=4); print((fc.N[2]*wf).norm())",
 "sector Nf=2 -> cleared, vev":   "fc.set_conserved_sector(Nf=2); wf = fc.get_gs(); fc.set_conserved_sector(); print(fc.vev(fc.N[2], wf=wf).real)",
 "no sector -> Nf=3, vev":        "wf = fc.get_gs(); fc.set_conserved_sector(Nf=3); print(fc.vev(fc.N[2], wf=wf).real)",
 "Nf=3 -> Nf=3 again, vev":       "fc.set_conserved_sector(Nf=3); wf = fc.get_gs(); fc.set_conserved_sector(Nf=3); print(fc.vev(fc.N[2], wf=wf).real)",
 # positive control: promoted state, sector cleared, used
 "CONTROL promote, clear, vev":   "fc.set_conserved_sector(Nf=2); fc.gs_energy(); fc.promote_to_dense(); wf = fc.wf0; fc.set_conserved_sector(); print(fc.vev(fc.N[2], wf=wf).real, '(Nf=2 ref', fc.vev(sum(fc.N[i] for i in range(n)), wf=wf).real, ')')",
 # the :3212 class: an MPS from another chain, no sector anywhere
 "cross-chain, no sector, vev":   "wf = fc.get_gs(); fc2 = chain(V); print(fc2.vev(fc2.N[2], wf=wf).real, 'own', fc.vev(fc.N[2], wf=wf).real)",
 "cross-chain, no sector, dot":   "wf = fc.get_gs(); fc2 = chain(V); w2 = fc2.get_gs(); print(abs(wf.dot(w2)))",
 "cross-chain, both Nf=2, vev":   "fc.set_conserved_sector(Nf=2); wf = fc.get_gs(); fc2 = chain(V); fc2.set_conserved_sector(Nf=2); print(fc2.vev(fc2.N[2], wf=wf).real, 'own', fc.vev(fc.N[2], wf=wf).real)",
}
for V in ("3", '"python"'):
    for k, c in CASES.items():
        p = subprocess.run([sys.executable, "-c", "V = %s\n" % V + PRE + c],
                           capture_output=True, text=True, timeout=300)
        out = (p.stdout.strip().splitlines() or [""])[-1]
        err = [l for l in p.stderr.strip().splitlines() if l.strip()]
        print("v=%-8s %-32s rc=%4d out=%-40s err=%s" % (V, k, p.returncode, out[:40], (err[-1] if err else "")[:120]), flush=True)
```

Output (`c2.out`):

```
[run1] waiting for the slot 20:00:44
[run1] start 20:00:44
v=3        sector Nf=2 -> Nf=4, vev(wf=)    rc=  -6 out=In findIndex: more than one Index found, err=In findIndex: more than one Index found, consider using findInds instead
v=3        sector Nf=2 -> Nf=4, N*wf        rc=  -6 out=MPS and MPO have different site indices  err=MPS and MPO have different site indices in applyMPO method 'DensityMatrix'
v=3        sector Nf=2 -> cleared, vev      rc=  -6 out=In findIndex: more than one Index found, err=In findIndex: more than one Index found, consider using findInds instead
v=3        no sector -> Nf=3, vev           rc=  -6 out=In findIndex: more than one Index found, err=In findIndex: more than one Index found, consider using findInds instead
v=3        Nf=3 -> Nf=3 again, vev          rc=  -6 out=In findIndex: more than one Index found, err=In findIndex: more than one Index found, consider using findInds instead
v=3        CONTROL promote, clear, vev      rc=   0 out=0.26817431642860895 (Nf=2 ref 2.0 )      err=
v=3        cross-chain, no sector, vev      rc=  -6 out=In findIndex: more than one Index found, err=In findIndex: more than one Index found, consider using findInds instead
v=3        cross-chain, no sector, dot      rc=   0 out=0.9999999999999996                       err=
v=3        cross-chain, both Nf=2, vev      rc=  -6 out=In findIndex: more than one Index found, err=In findIndex: more than one Index found, consider using findInds instead
v="python" sector Nf=2 -> Nf=4, vev(wf=)    rc=   1 out=                                         err=ValueError: overlap: this wavefunction belongs to a different site set than the chain currently has -- it was built unde
v="python" sector Nf=2 -> Nf=4, N*wf        rc=   1 out=                                         err=ValueError: apply_operator: this wavefunction belongs to a different site set than the chain currently has -- it was bui
v="python" sector Nf=2 -> cleared, vev      rc=   1 out=                                         err=ValueError: overlap: this wavefunction belongs to a different site set than the chain currently has -- it was built unde
v="python" no sector -> Nf=3, vev           rc=   1 out=                                         err=ValueError: overlap: this wavefunction belongs to a different site set than the chain currently has -- it was built unde
v="python" Nf=3 -> Nf=3 again, vev          rc=   1 out=                                         err=ValueError: overlap: this wavefunction belongs to a different site set than the chain currently has -- it was built unde
v="python" CONTROL promote, clear, vev      rc=   0 out=0.2681743164284144 (Nf=2 ref 1.999999999 err=
v="python" cross-chain, no sector, vev      rc=   1 out=                                         err=ValueError: scalar() called on a rank-24 ITensor
v="python" cross-chain, no sector, dot      rc=   1 out=                                         err=ValueError: scalar() called on a rank-12 ITensor
v="python" cross-chain, both Nf=2, vev      rc=   1 out=                                         err=ValueError: vev: this wavefunction belongs to a different site set than the chain currently has -- it was built under a 
[run1] end 20:00:57 rc=0
```

Reviewer's probe, deepcopy (Triton) (`c2_copy.py`):

```python
import subprocess, sys
code = r'''
import copy, warnings
warnings.simplefilter("ignore")
from dmrgpy import fermionchain
n = 6
fc = fermionchain.Fermionic_Chain(n, itensor_version=V); fc.maxm = 32
fc.set_hamiltonian(sum(fc.Cdag[i]*fc.C[i+1]+fc.Cdag[i+1]*fc.C[i] for i in range(n-1)))
wf = fc.get_gs(); fc2 = copy.deepcopy(fc)
print(fc2.vev(fc2.N[2], wf=wf).real, fc.vev(fc.N[2], wf=wf).real)
'''
for V in ("3", '"python"'):
    p = subprocess.run([sys.executable, "-c", "V = %s\n" % V + code], capture_output=True, text=True, timeout=300)
    err = [l for l in p.stderr.strip().splitlines() if l.strip()]
    print("v=%-8s deepcopy, vev(wf=) of the original's state on the copy: rc=%d out=%s err=%s" % (V, p.returncode, p.stdout.strip()[-60:], (err[-1] if err else "")[:100]), flush=True)
```

**Reviewer**: CONFIRMED and broader than claimed: the trigger is any foreign site set, not a change of sector. First measured instance of the class of the lead at `docs/audit_2026_12_06_hole_hunt.md:3212`. The aborts of `evolve_and_measure(wf=)` and of the biorthogonal evolution rest on the hunter's run. v3 `dot` across chains works and must keep working.

**Suggested fix**: throw `std::invalid_argument` at those calls when the site indices differ from `sites_`. No number changes.

### 11. The device (jax) Lanczos stop is unreachable when the lowest level is at E=0: on the AKLT chain it runs its 5000-restart budget, about 205 s, against 0.09 s on the host, and then falls back

severity **LOW** &middot; CONFIRMED &middot; lens `ed-device` &middot; id `ed-device-1`

**Status**: FIXED in `efc2dbef`: the device stop is `res <= eps*max|theta|` over all of T. The AKLT chain with E0=0 converges in 14 restarts, 1.44 s, with levels 9.4e-17 from the host. Pinned by `tests/test_audit_2026_12_10_low.py::test_device_lanczos_converges_on_a_level_at_zero`. Numbers move at rounding only.

**Where**: the device Lanczos of the ED switch (src/dmrgpy/edtk/, jax route)

The stop needs beta*|y_m| below eps times |theta_0|. When theta_0 is 0 to roundoff, the bound is about 1e-27, while the Ritz estimate floors at 1e-19 to 1e-17. The formula is ARPACK's dsconv, but the docstring's "ARPACK's at tol=0" is not equivalent in behaviour. The answer is right, after the fallback, with a warning.

**Expected**: convergence in a few restarts, as at E0 = -0.1 (10 restarts).

Reviewer's probe (`e_device.py`):

```python
"""ed-device F1: does the device Lanczos stall on a wanted level at zero?
Anchor: AKLT with +1/3 per bond is a sum of spin-2 bond projectors, E0 = 0
exactly (4-fold on an open chain); dense eigvalsh as a check."""
import time, warnings, numpy as np
from dmrgpy import spinchain
from dmrgpy.algebra import algebra
from dmrgpy.edtk import device
import jax; print("jax", jax.__version__, jax.devices(), flush=True)
def aklt(n):
    sc = spinchain.Spin_Chain(["S=1"]*n); h = 0
    for i in range(n-1):
        ss = sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
        h = h + 0.5*ss + (1./6.)*ss*ss + 1./3.
    sc.set_hamiltonian(h); return sc.get_ED_obj().get_hamiltonian()
H = aklt(8); dim = H.shape[0]
Hd = H.toarray() if hasattr(H, "toarray") else np.asarray(H)
ev = np.linalg.eigvalsh(Hd)[:6]; del Hd
print("dim", dim, "MIN_DIM", device.MIN_DIM, "dense lowest", np.round(ev, 14), "||H||_inf", algebra._infinity_norm(H), flush=True)
eps = np.finfo(float).eps
orig = np.linalg.eigh; log = []
def spy(T):
    th, Y = orig(T); log.append((th.copy(), np.abs(Y[-1, :]).copy())); return th, Y
device.set_backend("jax")
hr = algebra._real_matrix(H)
M = device.upload(hr, np.float64)
for shift in (0.1, 0.0):
    Ms = device.upload(algebra._real_matrix(H - shift*__import__("scipy.sparse", fromlist=["x"]).identity(dim)), np.float64)
    device.LANCZOS_MAX_RESTARTS = 200
    log.clear(); np.linalg.eigh = spy
    t0 = time.time()
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        e, X = device.lowest_hermitian(Ms, np.zeros((dim, 1)), 0., 1, np.float64, lambda: ("FALLBACK", None))
    np.linalg.eigh = orig
    dtm = time.time() - t0
    print("E0 = %+.1f: restarts %d, %.2f s (%.3f s per restart), result %s, warnings %d" % (
        -shift, len(log), dtm, dtm/len(log), e if isinstance(e, str) else e, len(rec)), flush=True)
    # the Ritz residual of the wanted pair needs C[m,m-1]; read |y_m| and theta only
    ym = np.array([l[1][0] for l in log]); th0 = np.array([l[0][0] for l in log]); thmax = np.array([np.max(np.abs(l[0])) for l in log])
    print("   |theta_0| last %.2e, |y_m| min over restarts %.2e, last %.2e, max|theta| %.2f; stop needs beta*|y_m| <= %.2e, eps*max|theta| = %.2e" % (
        abs(th0[-1]), ym.min(), ym[-1], thmax[-1], eps*max(abs(th0[-1]), eps**(2/3)), eps*thmax[-1]), flush=True)
# the public path at a reduced budget: numbers right after the fallback?
device.LANCZOS_MAX_RESTARTS = 200
t0 = time.time()
with warnings.catch_warnings(record=True) as rec:
    warnings.simplefilter("always")
    es, vs = algebra.lowest_states(H, n=4)
print("jax lowest_states n=4 budget 200: %.1f s, levels %s, warnings %s" % (time.time()-t0, es, sorted(set(str(r.message)[:60] for r in rec))), flush=True)
device.set_backend("numpy")
t0 = time.time(); es, vs = algebra.lowest_states(H, n=4)
print("host lowest_states n=4: %.2f s, levels %s" % (time.time()-t0, es), flush=True)
```

Output (`e_device.out`):

```
[run1] waiting for the slot 20:01:08
[run1] start 20:01:19
jax 0.11.0 [CpuDevice(id=0)]
dim 6561 MIN_DIM 4096 dense lowest [-2.00000000e-14 -1.00000000e-14 -0.00000000e+00  1.00000000e-14
  3.79349133e-01  3.79349133e-01] ||H||_inf 9.333333333333334
E0 = -0.1: restarts 10, 1.21 s (0.121 s per restart), result [-0.1], warnings 0
   |theta_0| last 1.00e-01, |y_m| min over restarts 1.10e-18, last 1.10e-18, max|theta| 6.90; stop needs beta*|y_m| <= 2.22e-17, eps*max|theta| = 1.53e-15
E0 = -0.0: restarts 200, 8.15 s (0.041 s per restart), result FALLBACK, warnings 1
   |theta_0| last 4.35e-15, |y_m| min over restarts 1.46e-19, last 3.39e-17, max|theta| 7.00; stop needs beta*|y_m| <= 8.14e-27, eps*max|theta| = 1.55e-15
jax lowest_states n=4 budget 200: 7.8 s, levels [-2.06855391e-16 -1.97908594e-16 -1.49257556e-16 -1.19203641e-16], warnings ['device Lanczos: 200 restarts without convergence, this round']
host lowest_states n=4: 0.09 s, levels [-2.43258665e-16 -1.31832151e-16 -1.18122831e-16 -8.48744435e-17]
[run1] end 20:02:50 rc=0
```

Reviewer's window probe (`e_window.py`):

```python
"""ed-device: the window of E0/||H|| where one device round stalls (AKLT 8, shifted)."""
import time, warnings, numpy as np, scipy.sparse as sp
exec(open("e_device.py").read().split("eps = np.finfo")[0].replace('Hd = H.toarray() if hasattr(H, "toarray") else np.asarray(H)\nev = np.linalg.eigvalsh(Hd)[:6]; del Hd\n', 'ev = []\n'))
device.set_backend("jax"); device.LANCZOS_MAX_RESTARTS = 200
for shift in (1e-2, 1e-3, 1e-4, 1e-6):
    Ms = device.upload(algebra._real_matrix(H - shift*sp.identity(dim)), np.float64)
    calls = [0]; orig = np.linalg.eigh
    def spy(T): calls[0] += 1; return orig(T)
    np.linalg.eigh = spy; t0 = time.time()
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        e, X = device.lowest_hermitian(Ms, np.zeros((dim, 1)), 0., 1, np.float64, lambda: ("FALLBACK", None))
    np.linalg.eigh = orig
    print("E0=%+.0e |E0|/||H||_inf=%.1e restarts %d %.1fs %s" % (-shift, shift/9.333, calls[0], time.time()-t0, e if isinstance(e, str) else "converged %.15f" % e[0]), flush=True)
```

Output (`e_window.out`):

```
[run1] waiting for the slot 20:06:29
[run1] start 20:06:29
jax 0.11.0 [CpuDevice(id=0)]
dim 6561 MIN_DIM 4096 dense lowest [] ||H||_inf 9.333333333333334
E0=-1e-02 |E0|/||H||_inf=1.1e-03 restarts 37 2.4s converged -0.010000000000002
E0=-1e-03 |E0|/||H||_inf=1.1e-04 restarts 200 8.1s FALLBACK
E0=-1e-04 |E0|/||H||_inf=1.1e-05 restarts 200 8.2s FALLBACK
E0=-1e-06 |E0|/||H||_inf=1.1e-07 restarts 200 8.1s FALLBACK
[run1] end 20:06:57 rc=0
```

**Reviewer**: CONFIRMED with jax on the CPU; the GPU ratio was not run. The edge depends on the model: no convergence at |E0|/||H|| = 1.1e-4 here, convergence at 1.3e-4 in the hunter's Heisenberg case.

**Suggested fix**: floor the stop at eps*max(|theta_i|, max_j|theta_j|). No number changes.

### 12. METTS with the default basis is biased whenever H has a coupling that skips a site: two-site TDVP cannot open the bonds such a term crosses from a collapsed product state. 18.7% and 20.7% on star chains, 1.4 to 2.2% on periodic Heisenberg rings of 4 to 8 sites, silent

severity **MEDIUM** &middot; CONFIRMED, NARROWED (wider than claimed) &middot; lens `boson-metts` &middot; id `boson-metts-1`

**Status**: FIXED in `26a67c75` on "python" and v3, NUMBERS CHANGE on chains with a term that skips a site: each sample takes a global subspace expansion (Krylov order 3, cutoff 1e-8) before each of its first two imaginary-time steps, on the TDVP and the implicit route, when a term of H spans more than two neighbouring sites (`mettsvev.expansion_order`). Nearest-neighbour chains are unchanged bit for bit. Noise-free bias of <H>: spin-1/2 star +0.115 to 0.0000, spin-1 star +0.505 to 0.0000, rings of 4 and 6 sites +0.013 and +0.023 to 0.0000; implicit route on the spin-1 star +0.487 to -0.0002. Cost per sample at 40 sites on v3: 0.40 to 0.58 s. julia_live keeps the bias. Pinned by `tests/test_audit_2026_12_10_metts.py`.

**Where**: src/dmrgpy/pyitensor/metts.py:234-265 (`imaginary_time_evolve`); mpscpp3/chain_session.h:2426 (`metts_imaginary_evolve`); pyitensor/implicit.py

Each METTS sample starts from a product state and evolves it by exp(-beta H/2) with two-site TDVP. A two-site update can only grow a bond where a term of H acts on both of its sites. A term that skips a site (S0.S2 on a star, the closing bond of a ring) crosses bonds that stay at dimension 1, so the evolved sample is a mean-field projection. If the skipped site is touched only by an operator that commutes with H, the bias is worst. Every METTS test Hamiltonian is nearest-neighbour, where every bond grows.

**Expected**: the thermal expectation value. The reviewer built the METTS Markov chain exactly, with the library's own evolution: replacing that evolution by dense expm reproduces thermal ED to every printed digit, so the construction is right and the bias is the evolution's.

Reviewer's exact Markov chain, no statistics (`f1_exact_chain.py`):

```python
"""boson-metts F1, statistics-free: the METTS Markov chain of the default
basis ("Sz","Sx") built exactly on a 4-site chain. Every product state of
both bases is evolved by the library's own imaginary_time_evolve (the
"python" METTS step, TDVP at T=1 with the chain's default cutoff/maxm),
the transition matrices |<j|phi_i>|^2 are formed, and the stationary
estimator of <H> is computed with no sampling noise. Control: the same
chain with phi_i = exp(-beta H/2)|i> from dense expm, which must give the
exact thermal <H>. Anchor: thermal ED of my own dense H."""
import itertools, io, contextlib, time, sys, warnings
import numpy as np, scipy.linalg as sl
from dmrgpy import spinchain
from dmrgpy.pyitensor import metts as pm
from dmrgpy.pyitensor import backend as bk
from dmrgpy.pyitensor.gse import global_subspace_expand
from dmrgpy.pyitensor.tdvp import tdvp_step
warnings.simplefilter("ignore")
T = 1.0; beta = 1.0/T

def heis(X, Y, Z, i, j, mul, J=1.0):
    return J*(mul(X[i], X[j]) + mul(Y[i], Y[j]) + mul(Z[i], Z[j]))

def ham(X, Y, Z, mul, kind):
    if kind == "star-Ising":   # site 1 touched only by Sx1 (Sx2 and field)
        h = heis(X,Y,Z,0,2,mul) + heis(X,Y,Z,2,3,mul) + 0.8*mul(X[1], X[2])
    elif kind == "star-Heis":  # control: site 1 Heisenberg-coupled
        h = heis(X,Y,Z,0,2,mul) + heis(X,Y,Z,2,3,mul) + heis(X,Y,Z,1,2,mul,0.8)
    elif kind == "NN":         # control: nearest neighbours only
        h = heis(X,Y,Z,0,1,mul) + heis(X,Y,Z,1,2,mul) + heis(X,Y,Z,2,3,mul)
    return h + 0.4*sum(X[i] for i in range(4))

def dense_of(phi, n):
    full = phi.A(1)
    for i in range(2, n+1): full = full*phi.A(i)
    sinds = [next(x for x in phi.A(i).inds if x.hastags("Site")) for i in range(1, n+1)]
    return np.asarray(bk.to_host(full.transpose_to(sinds))).reshape(-1)

def run(spin, kind, evolve_kind):
    n = 4
    sc = spinchain.Spin_Chain([spin]*n, itensor_version="python")
    hm = ham(sc.Sx, sc.Sy, sc.Sz, lambda a, b: a*b, kind)
    sc.set_hamiltonian(hm)
    sess = sc._session
    with contextlib.redirect_stdout(io.StringIO()):
        sess.set_hamiltonian(sc.hamiltonian.to_terms())
    sites, H = sess.sites, sess.H
    cutoff, maxdim = sess.cutoff if hasattr(sess, "cutoff") else sc.cutoff, sc.maxm
    loc = {o: pm._site_operator_matrix(sites, o, 1) for o in ("Sx", "Sy", "Sz")}
    d = loc["Sz"].shape[0]
    def emb(o, i):
        M = np.ones((1, 1))
        for k in range(n): M = np.kron(M, o if k == i else np.eye(d))
        return M
    X = [emb(loc["Sx"], i) for i in range(n)]; Y = [emb(loc["Sy"], i) for i in range(n)]
    Z = [emb(loc["Sz"], i) for i in range(n)]
    Hd = ham(X, Y, Z, lambda a, b: a @ b, kind)
    assert np.allclose(Hd, Hd.conj().T)
    ev, U = np.linalg.eigh(Hd)
    w = np.exp(-beta*(ev - ev[0])); Eth = float(np.sum(w*ev)/np.sum(w))
    Eed = float(np.real(sc.vev(hm, mode="ED", T=T)))
    P = sl.expm(-0.5*beta*Hd)
    eig = pm._build_eigcache(sites, ("Sz", "Sx"))
    basis = {}
    for name in ("Sz", "Sx"):
        vecs = [eig[(name, i)][1] for i in range(1, n+1)]
        basis[name] = list(itertools.product(range(d), repeat=n)), vecs
    nsteps = max(1, int(np.ceil(0.5*beta/0.05)))
    phis, ovs = {}, {}
    for name in ("Sz", "Sx"):
        labels, vecs = basis[name]
        out, ov = [], []
        for lab in labels:
            vs = [vecs[k][:, lab[k]] for k in range(n)]
            v = np.ones(1)
            for x in vs: v = np.kron(v, x)
            u = P @ v; u = u/np.linalg.norm(u)
            if evolve_kind == "exact":
                a = u
            else:
                psi = pm.product_state(sites, vs)
                if evolve_kind == "gse-first":
                    psi = global_subspace_expand(H, psi, 3, cutoff, maxdim)
                phi = pm.imaginary_time_evolve(psi, H, 0.5*beta, nsteps, cutoff, maxdim)
                a = dense_of(phi, n); a = a/np.linalg.norm(a)
            out.append(a); ov.append(abs(np.vdot(u, a)))
        phis[name] = np.array(out); ovs[name] = np.array(ov)
    def B(name):
        labels, vecs = basis[name]
        rows = []
        for lab in labels:
            v = np.ones(1)
            for k in range(n): v = np.kron(v, vecs[k][:, lab[k]])
            rows.append(v)
        return np.array(rows)
    Bz, Bx = B("Sz"), B("Sx")
    Pzx = np.abs(phis["Sz"].conj() @ Bx.T)**2; Pzx /= Pzx.sum(1, keepdims=True)
    Pxz = np.abs(phis["Sx"].conj() @ Bz.T)**2; Pxz /= Pxz.sum(1, keepdims=True)
    M = Pzx @ Pxz
    vals, vecsL = np.linalg.eig(M.T)
    pz = np.real(vecsL[:, np.argmin(abs(vals - 1))]); pz /= pz.sum()
    px = pz @ Pzx
    Ez = np.real(np.einsum("ij,jk,ik->i", phis["Sz"].conj(), Hd, phis["Sz"]))
    Ex = np.real(np.einsum("ij,jk,ik->i", phis["Sx"].conj(), Hd, phis["Sx"]))
    est = 0.5*(pz @ Ez + px @ Ex)
    print("spin code %d %-10s evolve=%-9s thermal <H> %.5f (ED vev %.5f)  METTS chain <H> %.5f  bias %+.4f (%.1f%% of |<H>|)  "
          "min overlap Sz-starts %.4f Sx-starts %.4f  cutoff %g maxm %d" % (
          spin, kind, evolve_kind, Eth, Eed, est, est - Eth, 100*(est - Eth)/abs(Eth),
          ovs["Sz"].min(), ovs["Sx"].min(), cutoff, maxdim), flush=True)

t0 = time.time()
for spin, kind in ((3, "star-Ising"), (3, "star-Heis"), (3, "NN"), (2, "star-Ising"), (2, "star-Heis")):
    for ek in ("exact", "tdvp", "gse-first"):
        run(spin, kind, ek)
print("%.0fs" % (time.time() - t0))
```

Output (`f1_exact_chain.out`):

```
[trun] review3 step start 19:52:05
srun: Step created for StepId=22207010.87
spin code 3 star-Ising evolve=exact     thermal <H> -2.70117 (ED vev -2.70117)  METTS chain <H> -2.70117  bias +0.0000 (0.0% of |<H>|)  min overlap Sz-starts 1.0000 Sx-starts 1.0000  cutoff 1e-12 maxm 64
spin code 3 star-Ising evolve=tdvp      thermal <H> -2.70117 (ED vev -2.70117)  METTS chain <H> -2.19592  bias +0.5053 (18.7% of |<H>|)  min overlap Sz-starts 0.9328 Sx-starts 0.7430  cutoff 1e-12 maxm 64
spin code 3 star-Ising evolve=gse-first thermal <H> -2.70117 (ED vev -2.70117)  METTS chain <H> -2.69990  bias +0.0013 (0.0% of |<H>|)  min overlap Sz-starts 1.0000 Sx-starts 0.9993  cutoff 1e-12 maxm 64
spin code 3 star-Heis  evolve=exact     thermal <H> -3.08685 (ED vev -3.08685)  METTS chain <H> -3.08685  bias +0.0000 (0.0% of |<H>|)  min overlap Sz-starts 1.0000 Sx-starts 1.0000  cutoff 1e-12 maxm 64
spin code 3 star-Heis  evolve=tdvp      thermal <H> -3.08685 (ED vev -3.08685)  METTS chain <H> -3.03725  bias +0.0496 (1.6% of |<H>|)  min overlap Sz-starts 0.9654 Sx-starts 0.7859  cutoff 1e-12 maxm 64
spin code 3 star-Heis  evolve=gse-first thermal <H> -3.08685 (ED vev -3.08685)  METTS chain <H> -3.08685  bias +0.0000 (0.0% of |<H>|)  min overlap Sz-starts 1.0000 Sx-starts 1.0000  cutoff 1e-12 maxm 64
spin code 3 NN         evolve=exact     thermal <H> -3.38304 (ED vev -3.38304)  METTS chain <H> -3.38304  bias +0.0000 (0.0% of |<H>|)  min overlap Sz-starts 1.0000 Sx-starts 1.0000  cutoff 1e-12 maxm 64
spin code 3 NN         evolve=tdvp      thermal <H> -3.38304 (ED vev -3.38304)  METTS chain <H> -3.38288  bias +0.0002 (0.0% of |<H>|)  min overlap Sz-starts 1.0000 Sx-starts 1.0000  cutoff 1e-12 maxm 64
spin code 3 NN         evolve=gse-first thermal <H> -3.38304 (ED vev -3.38304)  METTS chain <H> -3.38304  bias +0.0000 (0.0% of |<H>|)  min overlap Sz-starts 1.0000 Sx-starts 1.0000  cutoff 1e-12 maxm 64
spin code 2 star-Ising evolve=exact     thermal <H> -0.55553 (ED vev -0.55553)  METTS chain <H> -0.55553  bias +0.0000 (0.0% of |<H>|)  min overlap Sz-starts 1.0000 Sx-starts 1.0000  cutoff 1e-12 maxm 64
spin code 2 star-Ising evolve=tdvp      thermal <H> -0.55553 (ED vev -0.55553)  METTS chain <H> -0.44029  bias +0.1152 (20.7% of |<H>|)  min overlap Sz-starts 0.9999 Sx-starts 0.9544  cutoff 1e-12 maxm 64
spin code 2 star-Ising evolve=gse-first thermal <H> -0.55553 (ED vev -0.55553)  METTS chain <H> -0.55553  bias -0.0000 (-0.0% of |<H>|)  min overlap Sz-starts 1.0000 Sx-starts 1.0000  cutoff 1e-12 maxm 64
spin code 2 star-Heis  evolve=exact     thermal <H> -0.63644 (ED vev -0.63644)  METTS chain <H> -0.63644  bias -0.0000 (-0.0% of |<H>|)  min overlap Sz-starts 1.0000 Sx-starts 1.0000  cutoff 1e-12 maxm 64
spin code 2 star-Heis  evolve=tdvp      thermal <H> -0.63644 (ED vev -0.63644)  METTS chain <H> -0.57966  bias +0.0568 (8.9% of |<H>|)  min overlap Sz-starts 0.9781 Sx-starts 0.9535  cutoff 1e-12 maxm 64
spin code 2 star-Heis  evolve=gse-first thermal <H> -0.63644 (ED vev -0.63644)  METTS chain <H> -0.63644  bias +0.0000 (0.0% of |<H>|)  min overlap Sz-starts 1.0000 Sx-starts 1.0000  cutoff 1e-12 maxm 64
109s
[trun] review3 step end 19:57:35 rc=0
```

Reviewer's probe of rings and J1-J2 (`f1e_pbc_trend.py`):

```python
"""boson-metts F1: size trend of the bias on the periodic spin-1/2 Heisenberg ring in a field 0.4 Sx at T=1, L=4 and 8, with and without one GSE(3) before the first step. Same exact-chain construction as f1_exact_chain.py."""
import itertools, io, contextlib, time, warnings
import numpy as np, scipy.linalg as sl
from dmrgpy import spinchain
from dmrgpy.pyitensor import metts as pm
from dmrgpy.pyitensor import backend as bk
from dmrgpy.pyitensor.gse import global_subspace_expand
warnings.simplefilter("ignore")

def model(kind, n):
    b = []  # (i, j, J, "H" Heisenberg or "X" Ising-x)
    if kind == "PBC":
        b = [(i, (i+1) % n, 1.0, "H") for i in range(n)]
    elif kind == "J1J2":
        b = [(i, i+1, 1.0, "H") for i in range(n-1)] + [(i, i+2, 0.5, "H") for i in range(n-2)]
    elif kind == "OBC":
        b = [(i, i+1, 1.0, "H") for i in range(n-1)]
    elif kind == "star-Ising":
        b = [(0, 2, 1.0, "H"), (2, 3, 1.0, "H"), (1, 2, 0.8, "X")]
    return b

def ham(X, Y, Z, mul, bonds, n, hx=0.4):
    h = 0
    for i, j, J, t in bonds:
        h = h + J*(mul(X[i], X[j]) + (mul(Y[i], Y[j]) + mul(Z[i], Z[j]) if t == "H" else 0*mul(X[i], X[j])))
    return h + hx*sum(X[i] for i in range(n))

def dense_of(phi, n):
    full = phi.A(1)
    for i in range(2, n+1): full = full*phi.A(i)
    sinds = [next(x for x in phi.A(i).inds if x.hastags("Site")) for i in range(1, n+1)]
    return np.asarray(bk.to_host(full.transpose_to(sinds))).reshape(-1)

def run(spin, kind, n, T):
    beta = 1.0/T
    bonds = model(kind, n)
    sc = spinchain.Spin_Chain([spin]*n, itensor_version="python")
    hm = ham(sc.Sx, sc.Sy, sc.Sz, lambda a, b: a*b, bonds, n)
    sc.set_hamiltonian(hm)
    sess = sc._session
    with contextlib.redirect_stdout(io.StringIO()):
        sess.set_hamiltonian(sc.hamiltonian.to_terms())
    sites, H = sess.sites, sess.H
    loc = {o: pm._site_operator_matrix(sites, o, 1) for o in ("Sx", "Sy", "Sz")}
    d = loc["Sz"].shape[0]
    def emb(o, i):
        M = np.ones((1, 1))
        for k in range(n): M = np.kron(M, o if k == i else np.eye(d))
        return M
    X = [emb(loc["Sx"], i) for i in range(n)]; Y = [emb(loc["Sy"], i) for i in range(n)]
    Z = [emb(loc["Sz"], i) for i in range(n)]
    Hd = ham(X, Y, Z, lambda a, b: a @ b, bonds, n)
    ev = np.linalg.eigvalsh(Hd)
    w = np.exp(-beta*(ev - ev[0])); Eth = float(np.sum(w*ev)/np.sum(w))
    Eed = float(np.real(sc.vev(hm, mode="ED", T=T)))
    P = sl.expm(-0.5*beta*Hd)
    eig = pm._build_eigcache(sites, ("Sz", "Sx"))
    nsteps = max(1, int(np.ceil(0.5*beta/0.05)))
    res = {}
    for ek in ("exact", "tdvp", "gse"):
        phis, B, ovmin = {}, {}, {}
        for name in ("Sz", "Sx"):
            vecs = [eig[(name, i)][1] for i in range(1, n+1)]
            out, rows, ov = [], [], []
            for lab in itertools.product(range(d), repeat=n):
                vs = [vecs[k][:, lab[k]] for k in range(n)]
                v = np.ones(1)
                for x in vs: v = np.kron(v, x)
                rows.append(v)
                u = P @ v; u = u/np.linalg.norm(u)
                if ek == "exact": a = u
                else:
                    psi0 = pm.product_state(sites, vs)
                    if ek == "gse": psi0 = global_subspace_expand(H, psi0, 3, sess.cutoff, sc.maxm)
                    phi = pm.imaginary_time_evolve(psi0, H, 0.5*beta,
                                                   nsteps, sess.cutoff, sc.maxm)
                    a = dense_of(phi, n); a = a/np.linalg.norm(a)
                out.append(a); ov.append(abs(np.vdot(u, a)))
            phis[name] = np.array(out); B[name] = np.array(rows); ovmin[name] = min(ov)
        Pzx = np.abs(phis["Sz"].conj() @ B["Sx"].T)**2; Pzx /= Pzx.sum(1, keepdims=True)
        Pxz = np.abs(phis["Sx"].conj() @ B["Sz"].T)**2; Pxz /= Pxz.sum(1, keepdims=True)
        vals, vl = np.linalg.eig((Pzx @ Pxz).T)
        pz = np.real(vl[:, np.argmin(abs(vals - 1))]); pz /= pz.sum(); px = pz @ Pzx
        E = {k: np.real(np.einsum("ij,jk,ik->i", phis[k].conj(), Hd, phis[k])) for k in phis}
        res[ek] = (0.5*(pz @ E["Sz"] + px @ E["Sx"]), ovmin)
    est, ov = res["tdvp"]
    print("   GSE(3) before the first step: chain <H> %.5f, bias %+.4f, min overlap %.4f/%.4f" % (res["gse"][0], res["gse"][0]-Eth, res["gse"][1]["Sz"], res["gse"][1]["Sx"]))
    print("spin code %d %-10s n=%d T=%g: thermal <H> %.5f (ED vev %.5f), exact-evolution chain %.5f, "
          "TDVP chain %.5f, bias %+.4f (%.1f%% of |<H>|), min overlap Sz/Sx starts %.4f/%.4f" % (
          spin, kind, n, T, Eth, Eed, res["exact"][0], est, est - Eth, 100*(est-Eth)/abs(Eth),
          ov["Sz"], ov["Sx"]), flush=True)

t0 = time.time()
for spin, kind, n, T in ((2, "PBC", 4, 1.0), (2, "PBC", 8, 1.0)):
    run(spin, kind, n, T)
print("%.0fs" % (time.time() - t0))
```

Output (`f1e_pbc_trend.out`):

```
[trun] review3 step start 20:20:25
srun: Job 22207010 step creation temporarily disabled, retrying (Requested nodes are busy)
srun: Job 22207010 step creation still disabled, retrying (Requested nodes are busy)
srun: Step created for StepId=22207010.100
   GSE(3) before the first step: chain <H> -0.92003, bias +0.0000, min overlap 1.0000/1.0000
spin code 2 PBC        n=4 T=1: thermal <H> -0.92003 (ED vev -0.92003), exact-evolution chain -0.92003, TDVP chain -0.90711, bias +0.0129 (1.4% of |<H>|), min overlap Sz/Sx starts 0.9994/0.9994
   GSE(3) before the first step: chain <H> -1.75403, bias -0.0000, min overlap 1.0000/1.0000
spin code 2 PBC        n=8 T=1: thermal <H> -1.75402 (ED vev -1.75402), exact-evolution chain -1.75402, TDVP chain -1.71530, bias +0.0387 (2.2% of |<H>|), min overlap Sz/Sx starts 0.9770/0.9596
281s
[trun] review3 step end 20:40:22 rc=0
```

Reviewer's v3 run through the public metts_vev (`f1c_v3.py`):

```python
"""boson-metts F1 on v3 through the public metts_vev, defaults: the spin-1
star chain S0.S2 + S2.S3 + 0.8 Sx1 Sx2 + 0.4 sum Sx at T=1. Anchors:
thermal ED, and the bias-free chain value of f1_exact_chain.py."""
import time, io, contextlib, warnings
import numpy as np
from dmrgpy import spinchain
warnings.simplefilter("ignore")
def model():
    sc = spinchain.Spin_Chain([3]*4, itensor_version=3)
    S = lambda i: (sc.Sx[i], sc.Sy[i], sc.Sz[i])
    hs = lambda i, j: sum(a*b for a, b in zip(S(i), S(j)))
    h = hs(0, 2) + hs(2, 3) + 0.8*sc.Sx[1]*sc.Sx[2] + 0.4*sum(sc.Sx[i] for i in range(4))
    sc.set_hamiltonian(h)
    return sc, h
sc, h = model()
ex = float(np.real(sc.vev(h, mode="ED", T=1.0)))
print("thermal ED <H> = %.5f; python exact-chain TDVP prediction -2.19592" % ex)
ms = []
for seed in (11, 12, 13, 14):
    sc, h = model(); t = time.time()
    with contextlib.redirect_stdout(io.StringIO()):
        m, s = sc.metts_vev(h, 1.0, nsamples=300, nwarmup=20, seed=seed)
    ms.append(np.real(m))
    print("v3 seed %d: %.4f +- %.4f (naive), off ED by %+.3f  %.0fs" % (seed, np.real(m), np.real(s), np.real(m) - ex, time.time() - t), flush=True)
ms = np.array(ms)
print("v3 mean of 4 seeds %.4f, seed-to-seed stderr %.4f, z vs ED %.1f, z vs TDVP-chain prediction %.1f" % (
    ms.mean(), ms.std(ddof=1)/2, (ms.mean() - ex)/(ms.std(ddof=1)/2), (ms.mean() + 2.19592)/(ms.std(ddof=1)/2)))
```

Output (`f1c_v3.out`):

```
[run1] waiting for the slot 20:03:55
[run1] start 20:04:22
thermal ED <H> = -2.70117; python exact-chain TDVP prediction -2.19592
v3 seed 11: -2.3205 +- 0.0537 (naive), off ED by +0.381  9s
v3 seed 12: -2.2354 +- 0.0522 (naive), off ED by +0.466  9s
v3 seed 13: -2.1125 +- 0.0589 (naive), off ED by +0.589  8s
v3 seed 14: -2.0903 +- 0.0601 (naive), off ED by +0.611  8s
v3 mean of 4 seeds -2.1897, seed-to-seed stderr 0.0540, z vs ED 9.5, z vs TDVP-chain prediction 0.1
[run1] end 20:04:56 rc=0
```

Hunter's mechanism probe: bonds and overlap of one evolved sample (`r13_mech.py`):

```python
"""Mechanism: a product state with site 1 in an Sx eigenvector, evolved by
exp(-beta H/2) with the "python" METTS evolution (TDVP, the default at
T=1), against the exact vector: bond dimensions and overlap. Star chain
S0.S2 + S2.S3 + 0.8 X1 X2 (Ising link) and, as control, 0.8 S1.S2."""
import warnings, io, contextlib
import numpy as np
import scipy.linalg as sl
from dmrgpy import spinchain
from dmrgpy.pyitensor import metts as pm
from dmrgpy.pyitensor.mpsalgebra import inner
warnings.simplefilter("ignore")
T = 1.0
s2 = 1/np.sqrt(2)
Sx = np.array([[0, s2, 0], [s2, 0, s2], [0, s2, 0]], dtype=complex)
Sy = np.array([[0, -1j*s2, 0], [1j*s2, 0, -1j*s2], [0, 1j*s2, 0]])
Sz = np.diag([1., 0, -1]).astype(complex)
def op(o, i, n=4):
    M = np.ones((1, 1))
    for k in range(n): M = np.kron(M, o if k == i else np.eye(3))
    return M
def build(sc, link):
    if sc is None:
        X = [op(Sx, i) for i in range(4)]; Y = [op(Sy, i) for i in range(4)]; Z = [op(Sz, i) for i in range(4)]
        mul = lambda a, b: a @ b
    else:
        X, Y, Z = sc.Sx, sc.Sy, sc.Sz
        mul = lambda a, b: a*b
    heis = lambda i, j, J=1.0: J*(mul(X[i], X[j]) + mul(Y[i], Y[j]) + mul(Z[i], Z[j]))
    h = heis(0, 2) + heis(2, 3) + 0.4*sum(X[i] for i in range(4))
    return h + (0.8*mul(X[1], X[2]) if link == "Ising" else heis(1, 2, 0.8))

xvecs = np.linalg.eigh(Sx)[1].T  # Sx eigenvectors, rows
zvecs = np.eye(3, dtype=complex)
for link in ("Ising", "Heis"):
    Hm = build(None, link)
    sc = spinchain.Spin_Chain([3]*4, itensor_version="python", maxm=30, nsweeps=10, cutoff=1e-12)
    sc.set_hamiltonian(build(sc, link))
    sess = sc._session
    with contextlib.redirect_stdout(io.StringIO()):
        sess.set_hamiltonian(sc.hamiltonian.to_terms())
    for a, b, c, d in [(0, 0, 2, 1), (1, 2, 0, 0), (2, 1, 1, 2)]:
        vecs = [zvecs[a], xvecs[b], zvecs[c], zvecs[d]]
        psi = pm.product_state(sess.sites, vecs)
        phi = pm.imaginary_time_evolve(psi, sess.H, 0.5/T, 10, 1e-12, 30)
        bonds = [phi.A(i).inds for i in range(1, 5)]
        dims = []
        for i in range(1, 4):
            common = [x for x in phi.A(i).inds if x in phi.A(i+1).inds]
            dims.append(int(np.prod([x.dim for x in common])))
        e_mps = np.real(inner(phi, sess.H, phi)/inner(phi, phi))
        v = np.ones(1)
        for w in vecs: v = np.kron(v, w)
        u = sl.expm(-0.5/T*Hm) @ v
        u = u/np.linalg.norm(u)
        e_ex = np.real(u.conj() @ Hm @ u)
        # overlap: dense vector of the MPS
        full = phi.A(1)
        for i in range(2, 5): full = full*phi.A(i)
        site_inds = [next(x for x in phi.A(i).inds if x.hastags("Site")) for i in range(1, 5)]
        from dmrgpy.pyitensor import backend as bk
        arr = np.asarray(bk.to_host(full.transpose_to(site_inds))).reshape(-1)
        arr = arr/np.linalg.norm(arr)
        ov = abs(np.vdot(u, arr))
        print("%-5s Sz(0)=%d Sx(1)=%d ...: bonds %s  <H> MPS %.4f exact %.4f  |<exact|MPS>| = %.4f" % (
            link, a, b, dims, e_mps, e_ex, ov))
```

Output (`r13.out`):

```
[run1] waiting for the slot 19:34:51
[run1] start 19:34:51
Ising Sz(0)=0 Sx(1)=0 ...: bonds [1, 1, 3]  <H> MPS -2.4438 exact -3.2295  |<exact|MPS>| = 0.9214
Ising Sz(0)=1 Sx(1)=2 ...: bonds [1, 1, 3]  <H> MPS 0.5241 exact -0.6572  |<exact|MPS>| = 0.8488
Ising Sz(0)=2 Sx(1)=1 ...: bonds [1, 1, 2]  <H> MPS -0.6819 exact -1.0797  |<exact|MPS>| = 0.9496
Heis  Sz(0)=0 Sx(1)=0 ...: bonds [3, 8, 3]  <H> MPS -3.4622 exact -3.4926  |<exact|MPS>| = 0.9998
Heis  Sz(0)=1 Sx(1)=2 ...: bonds [3, 6, 3]  <H> MPS -1.2667 exact -1.3313  |<exact|MPS>| = 0.9995
Heis  Sz(0)=2 Sx(1)=1 ...: bonds [3, 8, 3]  <H> MPS -2.0209 exact -2.0209  |<exact|MPS>| = 0.9997
[run1] end 19:34:52 rc=0
```

**Reviewer**: CONFIRMED and wider than claimed. Struck: "controls clean" (the Heisenberg-link star is biased 1.6% and 8.9%), the mechanism tied to an Sx-only site, and "16 to 31%" (noise-free 18.7% and 20.7%). Not documented: `docs/time_evolution_improvement_plan.md` names the projection error of two-site TDVP only as a motivation for CBE in real time. The `itime="implicit"` route rests on the hunter's run.

**Suggested fix**: one global subspace expansion (Krylov order 3) on each product state before its first step, on "python" and v3; it makes the rings exact and leaves 0.0013 on the spin-1 star. Numbers change on every chain with a site-skipping term.

### 13. At a boson cutoff of 17 or more, the METTS guard refuses a plain driven Bose-Hubbard chain with `("N",)` naming a kinetic constraint that is not there, after a witness of 26.7 s at 6 sites (132 s at 16); at cutoff 16 it accepts in 0.2 s

severity **LOW** &middot; CONFIRMED, NARROWED &middot; lens `boson-metts` &middot; id `boson-metts-2`

**Status**: FIXED in `4ab7d54f`: products on a support above 256 states are summed sparsely (`_SparsePiece`), so their moves are exact; only a group past 2^23 entries keeps the witness, and a refusal after an unread move says the guard cannot show the basis connected and names the cap. maxnb=17 at 16 sites: accepted in 0.75 s against a refusal after 132.5 s. No returned number changes. Pinned by `tests/test_audit_2026_12_10_metts.py` and the updated `tests/test_audit_2026_12_06c_metts.py::test_two_products_on_one_large_support_stay_inexact`.

**Where**: src/dmrgpy/vevtk/mettsvev.py:247-270 (`_split_by_support`), 645-662 (`touched_by_large`), 743-751 (the message), 917-933 (the witness)

A hopping Adag_i A_j + h.c. is two products on one support of 17^2 = 289 > 256 states, so it goes to `large`, its move is dropped from the closure, and the guard falls back to the random MPO witness. The refusal itself is documented as sufficient and not necessary. What is wrong is the message, which states a physical cause that does not exist, and the cost.

**Expected**: acceptance, as at cutoff 16; or, at worst, a refusal that names the support cap.

Reviewer's probe with its own sparse connectivity check (`f2_cliff.py`):

```python
"""boson-metts F2: the METTS guard on a driven Bose-Hubbard chain with
basis ("N",) at local dimension 16 against 17. Anchor: connectivity of
the number states under my own sparse H (scipy connected_components)."""
import time, warnings, io, contextlib
import numpy as np, scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from dmrgpy import bosonchain
from dmrgpy.vevtk.mettsvev import _check_basis
warnings.simplefilter("ignore")

def chain(n, d):
    bc = bosonchain.Bosonic_Chain(n, maxnb=[d]*n, itensor_version="python")
    h = sum(-1.0*(bc.Adag[i]*bc.A[i+1] + bc.Adag[i+1]*bc.A[i]) for i in range(n-1))
    h = h + sum(0.5*(bc.N[i]*bc.N[i] - bc.N[i]) - 0.2*bc.N[i] for i in range(n))
    h = h + 0.3*bc.X[0]
    bc.set_hamiltonian(h)
    return bc

def my_components(n, d):
    a = sp.diags(np.sqrt(np.arange(1, d)), 1, format="csr")
    I = sp.identity(d, format="csr")
    def emb(o, i):
        M = sp.identity(1, format="csr")
        for k in range(n): M = sp.kron(M, o if k == i else I, format="csr")
        return M
    A = [emb(a, i) for i in range(n)]
    H = sum(A[i].T @ A[i+1] + A[i+1].T @ A[i] for i in range(n-1)) + A[0] + A[0].T
    return connected_components(abs(H) > 0, directed=False)[0]

for n in (3, 6):
    for d in (16, 17):
        bc = chain(n, d)
        dim = bc._session.sites.dim(1) if hasattr(bc, "_session") and bc._session is not None else None
        t = time.time()
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                _check_basis(bc, ("N",))
            v = "accepted"
        except ValueError as e:
            v = "REFUSED: " + str(e)[:330]
        dt = time.time() - t
        t = time.time()
        with contextlib.redirect_stdout(io.StringIO()):
            _check_basis(bc, ("N", "X"))
        print("n=%d maxnb=%d (site dim %s): ('N',) %s  [%.1fs]; ('N','X') accepted [%.2fs]; my components of the N basis: %s"
              % (n, d, dim, v, dt, time.time() - t, my_components(n, d) if n == 3 else "-"), flush=True)
```

Output (`f2_cliff.out`):

```
[run1] waiting for the slot 20:03:09
[run1] start 20:03:09
n=3 maxnb=16 (site dim 16): ('N',) accepted  [0.2s]; ('N','X') accepted [0.01s]; my components of the N basis: 1
n=3 maxnb=17 (site dim 17): ('N',) REFUSED: metts_vev: H moves the collapse states of the sites [1, 2] only when other sites are in particular states (a kinetic constraint, as P Sx P), and the basis operators do not move them, so the guard cannot show that the samples reach every product state of the basis. A fragmented H keeps them in the fragment of the first sample, wi  [0.8s]; ('N','X') accepted [0.01s]; my components of the N basis: 1
n=6 maxnb=16 (site dim 16): ('N',) accepted  [0.4s]; ('N','X') accepted [0.01s]; my components of the N basis: -
n=6 maxnb=17 (site dim 17): ('N',) REFUSED: metts_vev: H moves the collapse states of the sites [1, 2, 3, 4, 5] only when other sites are in particular states (a kinetic constraint, as P Sx P), and the basis operators do not move them, so the guard cannot show that the samples reach every product state of the basis. A fragmented H keeps them in the fragment of the first s  [26.7s]; ('N','X') accepted [0.02s]; my components of the N basis: -
[run1] end 20:03:38 rc=0
```

**Reviewer**: CONFIRMED and narrowed: the false refusal is a documented boundary (the `_check_connected` docstring, the guide, `.claude/rules/thermal.md`). What survives is the wrong message and the cost. Only the non-default `("N",)` basis is hit; `("N","X")` is accepted in 0.01 s.

**Suggested fix**: read a group with few products on a large support sparsely, so its move is exact. No returned number changes.

### 14. The v3 session variance <HH>-2E<H>+E^2 has a roundoff of order eps*E^2, judged against S^2 with the constant left out: with a constant at C/S of about 470, states that match ED to 1e-11 all warn "not converged; raise maxm"

severity **LOW** &middot; CONFIRMED, NARROWED &middot; lens `excited-scale` &middot; id `excited-scale-B`

**Status**: FIXED in `7e19d2c3`, on the Python side: when H carries a constant C, `excited._variances_without_constant` measures each state against H-C. At C=1e4 the variances went from 1.3e-10 to 2e-10 S^2 with 3 warnings to at most 8e-18 S^2 with none. An H set as an MPO keeps the session variance. Pinned by `tests/test_audit_2026_12_10_low.py::test_v3_variance_does_not_see_a_constant_in_h`. Variances, warnings and the degeneracy accuracy change; no energy does.

**Where**: src/dmrgpy/mpscpp3/chain_session.h:14176 (`energy_fluctuation`); excited.py:47, 147; degeneracy.py:47, 105; groundstate.py:1421

Var(H+C) = Var(H) exactly, but the session formula cancels C^2 terms in floating point. The `_session_variances` docstring documents the eps*E^2 floor; the bound is in units of S^2 with the constant left out; the mismatch is the defect. At C/S of about 5e4 the variance widens the window of `get_gs_degeneracy` past a splitting, giving 1.85 to 1.99 against ED's 1, with a warning that names maxm and nsweeps.

**Expected**: a variance at the floor eps*S^2, as `vev.energy_variance` of H without its constant gives on the same states (1e-25 S^2).

Reviewer's probe (`b_constant.py`):

```python
"""excited-scale B: v3's session variance of an excited-state solve with a
constant C in H. Anchors: Var(H+C) = Var(H) exactly, measured on the same
v3 states by vev.energy_variance of h without the constant, and the ED
levels of h."""
import warnings, numpy as np
from dmrgpy import spinchain, vev
from dmrgpy.groundstate import energy_scale

def build(L, C, field):
    sc = spinchain.Spin_Chain(["S=1/2"]*L, itensor_version=3)
    h = 0
    for i in range(L-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    h = h + field(sc)
    sc.set_hamiltonian(h + C if C else h)
    return sc, h

L = 8
f8 = lambda sc: 0.3*sc.Sz[0]
ed = np.sort(np.real(build(L, 0.0, f8)[0].get_excited(n=3, mode="ED")))
print("8-site Heisenberg + 0.3 Sz0, ED levels:", np.round(ed, 9), " defaults maxm/nsweeps:",
      build(L, 0.0, f8)[0].maxm, build(L, 0.0, f8)[0].nsweeps)
for C in (0.0, 1e3, 1e4, 1e5):
    sc, h = build(L, C, f8)
    S = energy_scale(sc)
    with warnings.catch_warnings(record=True) as W:
        warnings.simplefilter("always")
        es, ws = sc.get_excited_states(n=3)
    sv = np.array(sc.excited_variances)
    ex = np.array([abs(vev.energy_variance(sc, h, wf=w)) for w in ws])
    msg = [str(x.message) for x in W]
    exc = [m for m in msg if "fluctuation" in m]
    print("C=%g  C/S=%.0f  E-C-ED = %s  session var/S^2 = %s  energy_variance(h)/S^2 = %s  "
          "eps*(E)^2/S^2 = %.1e  excited warnings %d of %d" % (C, C/S, ["%.1e" % x for x in np.array(es)-C-ed],
          ["%.1e" % x for x in sv/S**2], ["%.1e" % x for x in ex/S**2], 2.2e-16*(C+ed[0])**2/S**2,
          len(exc), len(msg)), flush=True)
    if exc: print("     ", exc[0][:230])
    others = [m for m in msg if "fluctuation" not in m]
    if others: print("      other:", others[0][:200])
# the count, hunter's 7-site chain with a field 1e-2
L7 = 7
f7 = lambda sc: sum(1e-2*sc.Sz[i] for i in range(L7))
sc0, _ = build(L7, 0.0, f7)
print("7-site Heisenberg + 0.01 sum Sz: ED levels - E0 =",
      np.round(np.sort(np.real(sc0.get_excited(n=4, mode="ED"))) - np.min(np.real(sc0.get_excited(n=4, mode="ED"))), 6),
      " ED count %.4f" % sc0.get_gs_degeneracy(mode="ED"))
for C in (0.0, 1e5, 1e6):
    sc, h = build(L7, C, f7)
    with warnings.catch_warnings(record=True) as W:
        warnings.simplefilter("always")
        g = sc.get_gs_degeneracy()
    acc = np.sqrt(np.max(sc.excited_variances))
    kinds = sorted(set(str(x.message)[:60] for x in W))
    print("v3 C=%g: get_gs_degeneracy = %.4f, sqrt(max var) = %.3g, %d warnings: %s" % (C, g, acc, len(W), kinds), flush=True)
```

Output (`b_constant.out`):

```
[run1] waiting for the slot 19:59:03
[run1] start 20:00:35
8-site Heisenberg + 0.3 Sz0, ED levels: [-3.40616313 -3.08848203 -2.98294187]  defaults maxm/nsweeps: 64 15
C=0  C/S=0  E-C-ED = ['3.1e-15', '-9.3e-15', '-8.0e-15']  session var/S^2 = ['7.8e-18', '0.0e+00', '7.8e-18', '0.0e+00', '7.8e-18']  energy_variance(h)/S^2 = ['2.8e-25', '2.2e-25', '2.4e-25']  eps*(E)^2/S^2 = 5.6e-18  excited warnings 0 of 0
C=1000  C/S=47  E-C-ED = ['8.5e-13', '-8.2e-13', '-6.3e-13']  session var/S^2 = ['0.0e+00', '1.5e-12', '2.6e-12', '5.1e-13', '0.0e+00']  energy_variance(h)/S^2 = ['5.5e-25', '4.3e-26', '5.1e-25']  eps*(E)^2/S^2 = 4.8e-13  excited warnings 0 of 0
C=10000  C/S=469  E-C-ED = ['-7.9e-12', '5.7e-12', '3.9e-13']  session var/S^2 = ['1.3e-10', '1.3e-10', '2.0e-10', '6.6e-11', '0.0e+00']  energy_variance(h)/S^2 = ['6.1e-26', '2.6e-25', '4.2e-25']  eps*(E)^2/S^2 = 4.8e-11  excited warnings 3 of 3
      excited_states: state 0 (E=9996.59) has energy fluctuation <H^2>-<H>^2 = 5.96e-08, 1.3e-10 of the squared energy scale of H, above the bound 1e-10: this ground state is not converged; raise maxm (now 64) or nsweeps (now 15)
C=100000  C/S=4695  E-C-ED = ['3.2e-11', '5.7e-11', '6.0e-11']  session var/S^2 = ['8.4e-09', '0.0e+00', '1.7e-08', '0.0e+00', '8.4e-09']  energy_variance(h)/S^2 = ['2.7e-24', '4.1e-25', '1.3e-23']  eps*(E)^2/S^2 = 4.8e-09  excited warnings 3 of 3
      excited_states: state 0 (E=99996.6) has energy fluctuation <H^2>-<H>^2 = 3.81e-06, 8.4e-09 of the squared energy scale of H, above the bound 1e-10: this ground state is not converged; raise maxm (now 64) or nsweeps (now 15)
7-site Heisenberg + 0.01 sum Sz: ED levels - E0 = [0.       0.01     0.557335 0.567335]  ED count 1.0000
v3 C=0: get_gs_degeneracy = 1.0000, sqrt(max var) = 0.000657, 1 warnings: ['excited_states: state 4 (E=-1.96639) has energy fluctuation ']
v3 C=100000: get_gs_degeneracy = 1.0000, sqrt(max var) = 0.00276, 3 warnings: ['excited_states: state 0 (E=99997.2) has energy fluctuation <', 'excited_states: state 2 (E=99997.7) has energy fluctuation <', 'excited_states: state 4 (E=99998) has energy fluctuation <H^']
v3 C=1e+06: get_gs_degeneracy = 1.0000, sqrt(max var) = 0.0349, 2 warnings: ['excited_states: state 3 (E=999998) has energy fluctuation <H', 'excited_states: state 4 (E=999998) has energy fluctuation <H']
[run1] end 20:00:44 rc=0
```

Reviewer's count probe (`b2_count.py`):

```python
"""excited-scale B, the count: get_gs_degeneracy on v3 of the 7-site
Heisenberg chain in a field 0.01 (ED count 1, gap 0.01) with H + 1e6,
repeated, since v3 starts from a random MPS. Anchor: ED count."""
import warnings, numpy as np
from dmrgpy import spinchain
from dmrgpy.degeneracy import level_scale
L = 7
def build(C):
    sc = spinchain.Spin_Chain(["S=1/2"]*L, itensor_version=3)
    h = 0
    for i in range(L-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    h = h + sum(1e-2*sc.Sz[i] for i in range(L))
    sc.set_hamiltonian(h + C if C else h)
    return sc
print("window tol*s = %.3g" % (1e-3*level_scale(build(0))))
for C in (1e6,):
    for rep in range(6):
        sc = build(C)
        with warnings.catch_warnings(record=True) as W:
            warnings.simplefilter("always")
            g = sc.get_gs_degeneracy()
        v = np.array(sc.excited_variances)
        kinds = sorted(set(str(x.message)[:48] for x in W))
        print("C=%g rep %d: count %.4f, sqrt(var) of the states = %s, warnings %d %s" % (
            C, rep, g, ["%.2g" % x for x in np.sqrt(v)], len(W), kinds), flush=True)
```

Output (`b2_count.out`):

```
[run1] waiting for the slot 20:05:05
[run1] start 20:05:05
window tol*s = 0.00258
C=1e+06 rep 0: count 1.9896, sqrt(var) of the states = ['0.016', '0.031', '0.027', '0.016', '0.031'], warnings 6 ['excited_states: state 0 (E=999997) has energy fl', 'excited_states: state 1 (E=999997) has energy fl', 'excited_states: state 2 (E=999998) has energy fl', 'excited_states: state 3 (E=999998) has energy fl', 'excited_states: state 4 (E=999998) has energy fl', 'get_gs_degeneracy: the levels are known to 0.031']
C=1e+06 rep 1: count 1.8455, sqrt(var) of the states = ['0.016', '0.016', '0.016', '0.027', '0.027'], warnings 7 ['excited_states: state 0 (E=999997) has energy fl', 'excited_states: state 1 (E=999997) has energy fl', 'excited_states: state 2 (E=999998) has energy fl', 'excited_states: state 3 (E=999998) has energy fl', 'excited_states: state 4 (E=999998) has energy fl', 'get_gs_degeneracy: the count 1.8455 is not close', 'get_gs_degeneracy: the levels are known to 0.015']
C=1e+06 rep 2: count 1.9896, sqrt(var) of the states = ['0.031', '0.022', '0', '0', '0'], warnings 3 ['excited_states: state 0 (E=999997) has energy fl', 'excited_states: state 1 (E=999997) has energy fl', 'get_gs_degeneracy: the levels are known to 0.031']
C=1e+06 rep 3: count 1.9815, sqrt(var) of the states = ['0.027', '0', '0.022', '0.031', '0'], warnings 4 ['excited_states: state 0 (E=999997) has energy fl', 'excited_states: state 2 (E=999998) has energy fl', 'excited_states: state 3 (E=999998) has energy fl', 'get_gs_degeneracy: the levels are known to 0.027']
C=1e+06 rep 4: count 1.9815, sqrt(var) of the states = ['0', '0.027', '0.016', '0.022', '0.016'], warnings 5 ['excited_states: state 1 (E=999997) has energy fl', 'excited_states: state 2 (E=999998) has energy fl', 'excited_states: state 3 (E=999998) has energy fl', 'excited_states: state 4 (E=999998) has energy fl', 'get_gs_degeneracy: the levels are known to 0.027']
C=1e+06 rep 5: count 1.9589, sqrt(var) of the states = ['0.022', '0', '0', '0.022', '0.016'], warnings 4 ['excited_states: state 0 (E=999997) has energy fl', 'excited_states: state 3 (E=999998) has energy fl', 'excited_states: state 4 (E=999998) has energy fl', 'get_gs_degeneracy: the levels are known to 0.022']
[run1] end 20:05:11 rc=0
```

**Reviewer**: CONFIRMED and narrowed. Struck: "silent"; the count is warned. No energy is wrong.

**Suggested fix**: compute the variance from H with its constant removed. Warnings and the degeneracy accuracy change; no energy does.

### 15. The "python" penalized Davidson stop is relative to a scale that includes the constant of H: at C/S of about 4700 excited energies sit 2 to 3e-8 of S off ED, and the warning names maxm and nsweeps, which change nothing

severity **LOW** &middot; CONFIRMED, NARROWED &middot; lens `excited-scale` &middot; id `excited-scale-C`

**Status**: FIXED in `f7b54b93`, NUMBERS CHANGE for H with a constant: the "python" solves take `shift=` from the identity terms of H and read their scale on theta-C and hdiag-C, floored at 10 eps of the scale with the constant. At C=1e5 the excited levels went from 6e-9 to 1e-8 of S off ED to 2e-11; at C=0 the results are bit-identical. CBE, `qndmrg` and the band edges keep the old stop. Pinned by `tests/test_audit_2026_12_10_low.py::test_python_excited_levels_do_not_move_with_a_constant`.

**Where**: src/dmrgpy/pyitensor/dmrg.py:498 (`_DAVIDSON_RTOL_PENALIZED = 1e-8`), 599 (`scale = max(abs(theta), dscale)`), 1191

With a large constant the stop is loose in absolute terms. Tightening the relative tolerance to 1e-12 closes the error to 2e-11 of S; raising maxm and nsweeps does not.

**Expected**: excited energies at the accuracy of the C=0 case.

Reviewer's probe (`c_davidson.py`):

```python
"""excited-scale C: "python" excited states of H + C. Discriminator: the
penalized Davidson stop rtol (dmrg._DAVIDSON_RTOL_PENALIZED, 1e-8 of a
scale that includes |theta|, so C) tightened to 1e-12 by monkeypatch at an
unchanged schedule. Anchor: ED levels of h (no constant)."""
import time, warnings, numpy as np
from dmrgpy import spinchain
from dmrgpy.pyitensor import dmrg as pyd
from dmrgpy.groundstate import energy_scale
L = 8
def build(C, seed):
    np.random.seed(seed)
    sc = spinchain.Spin_Chain(["S=1/2"]*L, itensor_version="python")
    h = 0
    for i in range(L-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    h = h + 0.3*sc.Sz[0]
    sc.set_hamiltonian(h + C if C else h)
    return sc
ed = np.sort(np.real(build(0, 0).get_excited(n=3, mode="ED")))
S = energy_scale(build(0, 0))
print("ED", np.round(ed, 10), " S = %.4g" % S)
for C in (0.0, 1e4, 1e5):
    for rtol in (1e-8, 1e-12):
        if C == 0.0 and rtol == 1e-12: continue
        pyd._DAVIDSON_RTOL_PENALIZED = rtol
        for seed in (1, 2):
            t = time.time()
            sc = build(C, seed)
            with warnings.catch_warnings(record=True) as W:
                warnings.simplefilter("always")
                es, ws = sc.get_excited_states(n=3)
            err = np.array(es) - C - ed
            ex = [str(x.message) for x in W if "fluctuation" in str(x.message)]
            print("C=%g rtol_pen=%g seed=%d  (E-C-ED)/S = %s  max |err|/S = %.1e  var/S^2 = %s  warnings %d %s  %.0fs" % (
                C, rtol, seed, ["%.1e" % (x/S) for x in err], np.max(abs(err))/S,
                ["%.1e" % (x/S**2) for x in sc.excited_variances[:3]], len(ex),
                ("'" + ex[0][90:200] + "'") if ex else "", time.time() - t), flush=True)
pyd._DAVIDSON_RTOL_PENALIZED = 1e-8
```

Output (`c_davidson.out`):

```
[run1] waiting for the slot 20:01:05
[run1] start 20:01:05
ED [-3.40616313 -3.08848203 -2.98294187]  S = 21.3
C=0 rtol_pen=1e-08 seed=1  (E-C-ED)/S = ['-2.1e-17', '-2.9e-16', '-1.0e-16']  max |err|/S = 2.9e-16  var/S^2 = ['9.3e-27', '1.4e-18', '8.1e-19']  warnings 0   1s
C=0 rtol_pen=1e-08 seed=2  (E-C-ED)/S = ['-2.1e-17', '-2.5e-16', '-1.0e-16']  max |err|/S = 2.5e-16  var/S^2 = ['1.1e-26', '1.3e-18', '1.1e-18']  warnings 0   1s
C=10000 rtol_pen=1e-08 seed=1  (E-C-ED)/S = ['1.4e-13', '1.4e-10', '1.6e-10']  max |err|/S = 1.6e-10  var/S^2 = ['1.7e-19', '1.1e-11', '1.9e-11']  warnings 0   1s
C=10000 rtol_pen=1e-08 seed=2  (E-C-ED)/S = ['1.4e-13', '2.3e-10', '1.2e-10']  max |err|/S = 2.3e-10  var/S^2 = ['1.4e-19', '1.3e-11', '1.4e-11']  warnings 0   1s
C=10000 rtol_pen=1e-12 seed=1  (E-C-ED)/S = ['1.4e-13', '6.9e-13', '-1.5e-13']  max |err|/S = 6.9e-13  var/S^2 = ['1.7e-19', '1.3e-19', '1.9e-19']  warnings 0   2s
C=10000 rtol_pen=1e-12 seed=2  (E-C-ED)/S = ['1.4e-13', '3.5e-13', '5.3e-13']  max |err|/S = 5.3e-13  var/S^2 = ['1.4e-19', '6.7e-20', '8.5e-20']  warnings 0   2s
C=100000 rtol_pen=1e-08 seed=1  (E-C-ED)/S = ['-2.6e-11', '1.7e-08', '2.0e-08']  max |err|/S = 2.0e-08  var/S^2 = ['2.1e-17', '1.6e-09', '1.3e-09']  warnings 4 ' of the squared energy scale of H, above the bound 1e-10: this excited state is not converged; raise maxm (now'  2s
C=100000 rtol_pen=1e-08 seed=2  (E-C-ED)/S = ['-2.3e-11', '1.7e-08', '2.7e-08']  max |err|/S = 2.7e-08  var/S^2 = ['1.9e-17', '9.3e-10', '2.1e-09']  warnings 4 ' of the squared energy scale of H, above the bound 1e-10: this excited state is not converged; raise maxm (now'  1s
C=100000 rtol_pen=1e-12 seed=1  (E-C-ED)/S = ['-2.6e-11', '-2.1e-11', '-1.9e-11']  max |err|/S = 2.6e-11  var/S^2 = ['2.1e-17', '1.2e-17', '1.1e-17']  warnings 0   2s
C=100000 rtol_pen=1e-12 seed=2  (E-C-ED)/S = ['-2.3e-11', '-2.1e-11', '-1.9e-11']  max |err|/S = 2.3e-11  var/S^2 = ['1.9e-17', '1.5e-17', '1.6e-17']  warnings 0   2s
[run1] end 20:01:19 rc=0
```

Reviewer's schedule probe (`c2_schedule.py`):

```python
"""excited-scale C: does the remedy the warning names (maxm, nsweeps) close
the error at C=1e5 on "python"? Anchor: ED levels of h."""
import warnings, numpy as np
from dmrgpy import spinchain
from dmrgpy.groundstate import energy_scale
L = 8
def build(C, maxm, nsw):
    np.random.seed(1)
    sc = spinchain.Spin_Chain(["S=1/2"]*L, itensor_version="python")
    h = 0
    for i in range(L-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    h = h + 0.3*sc.Sz[0]
    sc.set_hamiltonian(h + C if C else h); sc.maxm = maxm; sc.nsweeps = nsw
    return sc
ed = np.sort(np.real(build(0, 64, 15).get_excited(n=3, mode="ED"))); S = energy_scale(build(0, 64, 15))
for maxm, nsw in ((64, 15), (128, 30)):
    sc = build(1e5, maxm, nsw)
    with warnings.catch_warnings(record=True) as W:
        warnings.simplefilter("always")
        es, ws = sc.get_excited_states(n=3)
    print("C=1e5 maxm=%d nsweeps=%d (E-C-ED)/S = %s warnings %d" % (maxm, nsw,
          ["%.1e" % x for x in (np.array(es) - 1e5 - ed)/S], len(W)), flush=True)
```

Output (`c2_schedule.out`):

```
[run1] waiting for the slot 20:01:30
[run1] start 20:02:50
C=1e5 maxm=64 nsweeps=15 (E-C-ED)/S = ['-2.6e-11', '1.7e-08', '2.0e-08'] warnings 4
C=1e5 maxm=128 nsweeps=30 (E-C-ED)/S = ['-2.3e-11', '1.7e-08', '2.0e-08'] warnings 4
[run1] end 20:02:55 rc=0
```

**Reviewer**: CONFIRMED and narrowed. Struck: C=1e4 as harmful; its errors of 1.6 to 2.3e-10 of S sit inside the envelope `thresholds.md` documents.

**Suggested fix**: a scale without the constant in the stop (the spread of `hdiag`, or the terms scale). Excited energies move only for H with a large constant.

### 16. The global subspace expansion changes the state it should only enlarge when the state is near an eigenstate: `TDVP_GSE` at its defaults is off ED by up to 0.12 on a 6-site spin-1 ground state on v3, and by 1.9e-2 on "python"

severity **HIGH** &middot; CONFIRMED, NARROWED &middot; found by the METTS fixer and reviewed on its own &middot; id `gse-1`

**Status**: FIXED in `9e4f7db3` ("python") and `efed86fa` (v3), NUMBERS CHANGE for `TDVP_GSE`, CLIK and METTS runs from near-eigenstates: the new directions are kept above a floor of 100 eps of the Frobenius norm of the unprojected matrix, projected out of the old basis twice, and certified (1-F <= 1e-12, isometry <= 1e-10), or the input is returned with an `ExpansionWarning`. v3 runs dmrgpy's own copy of the construction in `chain_session.h` and no longer calls the vendored `addBasis()`. TDVP_GSE at the defaults on the 6-site spin-1 ground state went from up to 1.2e-1 off ED to 1.7e-10; one expansion of a ground state from 1-F up to 0.14 to 7.8e-16. A v3 expansion costs about 20% more. Pinned by `tests/test_audit_2026_12_10_gse.py`.

**Where**: src/dmrgpy/mpscpp3/chain_session.h (`Chain::global_subspace_expand`, which called the vendored `addBasis()` of `mpscpp3/TDVP/basisextension.h`, lines 72 to 90); src/dmrgpy/pyitensor/gse.py (`_gse_bond_step`); reached by `tevol_method="TDVP_GSE"`, CLIK-MPS (`cliksession.expand`, at `chain.cutoff`) and the METTS expansion of finding 13

The expansion takes its new directions from the eigenvectors of the density matrix of the Krylov vectors H|psi>, H^2|psi>, projected onto the complement of the state's support, and truncates them with a cutoff relative to the trace of that projected matrix. Near an eigenstate the projected matrix is rounding noise, so its kept eigenvectors are not orthogonal to the old basis. The enlarged site tensors are then not isometries, the bonds grow past any physical rank, and the state itself changes. The two backends share the construction and the defect. Every existing test of `TDVP_GSE` starts from a quench far from an eigenstate, where the projected matrix has real weight.

**Expected**: an expansion that leaves the state unchanged to rounding and only enlarges the bonds, so `TDVP_GSE` agrees with two-site TDVP (1e-10 off ED here).

Reviewer's probe, one expansion of a ground state against the cutoff (`p2_scan.py`):

```python
"""Fine cutoff scan of the expansion's fidelity loss, v3 and python, several states."""
import warnings; warnings.simplefilter("ignore")
import numpy as np
from dmrgpy import spinchain
rng = np.random.default_rng(2)
CUTS = [10.0**(-k) for k in range(15, 5, -1)]
def ham(sc):
    n = len(sc.Sx); h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    for i in range(n):
        h = h + 0.3*sc.Sx[i] + 0.1*(i+1)*sc.Sz[i]
    return h
for be in (3, "python"):
    for d, n, maxm in ((2, 8, 64), (2, 8, 6), (3, 6, 64), (3, 6, 10), (3, 5, 64)):
        sc = spinchain.Spin_Chain([d]*n, itensor_version=be)
        sc.set_hamiltonian(ham(sc)); sc.maxm = maxm; sc.nsweeps = 20
        gs = sc.get_gs()
        s = sc._session
        ht = sc.hamiltonian.to_terms(); H = s.build_operator(ht)
        F = lambda a, b: abs(s.overlap(a, b))/np.sqrt(abs(s.overlap(a, a)*s.overlap(b, b)))
        prod = s.mps_from_site_arrays([(rng.normal(size=(1, d, 1))+1j*rng.normal(size=(1, d, 1))) for _ in range(n)])
        states = {"gs": gs.cpp_handle, "prod+2tdvp": s.tdvp_step(H, s.tdvp_step(H, prod, 0.1, 2), 0.1, 2)}
        for name, st in states.items():
            bd = [x.shape[2] for x in s.mps_site_arrays(st)][:-1]
            for order in (2, 3):
                row = ["%.0e:%.1e" % (c, max(0.0, 1-F(st, s.global_subspace_expand(H, st, order, c)))) for c in CUTS]
                print(be, "d=%d n=%d maxm=%d" % (d, n, maxm), name, "bonds", bd, "order", order, flush=True)
                print("    cut:1-F ", "  ".join(row), flush=True)
```

Output (`p2_scan.out`):

```
[run1] waiting for the slot 01:06:08
[run1] start 01:06:08
3 d=2 n=8 maxm=64 gs bonds [2, 4, 8, 14, 8, 4, 2] order 2
    cut:1-F  1e-15:1.0e-01  1e-14:1.0e-01  1e-13:1.0e-01  1e-12:5.5e-02  1e-11:8.6e-02  1e-10:9.3e-02  1e-09:1.2e-01  1e-08:3.3e-16  1e-07:4.4e-16  1e-06:7.8e-16
3 d=2 n=8 maxm=64 gs bonds [2, 4, 8, 14, 8, 4, 2] order 3
    cut:1-F  1e-15:1.1e-16  1e-14:1.1e-16  1e-13:1.1e-16  1e-12:1.1e-16  1e-11:9.5e-02  1e-10:1.1e-01  1e-09:1.1e-01  1e-08:4.0e-11  1e-07:3.3e-15  1e-06:6.7e-16
3 d=2 n=8 maxm=64 prod+2tdvp bonds [2, 4, 4, 4, 4, 4, 2] order 2
    cut:1-F  1e-15:8.3e-11  1e-14:4.3e-11  1e-13:7.3e-14  1e-12:2.2e-16  1e-11:2.2e-16  1e-10:0.0e+00  1e-09:2.2e-16  1e-08:0.0e+00  1e-07:0.0e+00  1e-06:0.0e+00
3 d=2 n=8 maxm=64 prod+2tdvp bonds [2, 4, 4, 4, 4, 4, 2] order 3
    cut:1-F  1e-15:3.0e-11  1e-14:7.8e-14  1e-13:2.0e-14  1e-12:8.9e-16  1e-11:0.0e+00  1e-10:5.6e-16  1e-09:0.0e+00  1e-08:3.3e-16  1e-07:0.0e+00  1e-06:2.2e-16
3 d=2 n=8 maxm=6 gs bonds [2, 4, 6, 6, 6, 4, 2] order 2
    cut:1-F  1e-15:1.4e-01  1e-14:9.3e-02  1e-13:7.0e-02  1e-12:4.4e-16  1e-11:4.4e-16  1e-10:4.4e-16  1e-09:4.4e-16  1e-08:0.0e+00  1e-07:2.2e-16  1e-06:2.2e-16
3 d=2 n=8 maxm=6 gs bonds [2, 4, 6, 6, 6, 4, 2] order 3
    cut:1-F  1e-15:7.0e-02  1e-14:9.5e-02  1e-13:5.6e-02  1e-12:4.4e-16  1e-11:0.0e+00  1e-10:2.2e-16  1e-09:2.2e-16  1e-08:0.0e+00  1e-07:4.4e-16  1e-06:0.0e+00
3 d=2 n=8 maxm=6 prod+2tdvp bonds [2, 4, 4, 4, 4, 4, 2] order 2
    cut:1-F  1e-15:1.2e-11  1e-14:8.0e-13  1e-13:1.1e-13  1e-12:6.7e-16  1e-11:2.2e-16  1e-10:0.0e+00  1e-09:0.0e+00  1e-08:0.0e+00  1e-07:0.0e+00  1e-06:0.0e+00
3 d=2 n=8 maxm=6 prod+2tdvp bonds [2, 4, 4, 4, 4, 4, 2] order 3
    cut:1-F  1e-15:3.7e-11  1e-14:1.6e-13  1e-13:6.7e-16  1e-12:2.2e-16  1e-11:0.0e+00  1e-10:0.0e+00  1e-09:0.0e+00  1e-08:0.0e+00  1e-07:0.0e+00  1e-06:2.2e-16
3 d=3 n=6 maxm=64 gs bonds [3, 9, 27, 9, 3] order 2
    cut:1-F  1e-15:0.0e+00  1e-14:0.0e+00  1e-13:0.0e+00  1e-12:0.0e+00  1e-11:7.7e-02  1e-10:8.5e-02  1e-09:1.0e-01  1e-08:5.6e-16  1e-07:6.7e-16  1e-06:5.6e-16
3 d=3 n=6 maxm=64 gs bonds [3, 9, 27, 9, 3] order 3
    cut:1-F  1e-15:0.0e+00  1e-14:0.0e+00  1e-13:0.0e+00  1e-12:0.0e+00  1e-11:7.2e-02  1e-10:8.2e-02  1e-09:8.1e-02  1e-08:6.1e-11  1e-07:1.1e-14  1e-06:4.4e-16
3 d=3 n=6 maxm=64 prod+2tdvp bonds [3, 9, 11, 9, 3] order 2
    cut:1-F  1e-15:1.3e-12  1e-14:1.9e-12  1e-13:2.9e-13  1e-12:1.1e-14  1e-11:0.0e+00  1e-10:0.0e+00  1e-09:0.0e+00  1e-08:0.0e+00  1e-07:0.0e+00  1e-06:0.0e+00
3 d=3 n=6 maxm=64 prod+2tdvp bonds [3, 9, 11, 9, 3] order 3
    cut:1-F  1e-15:0.0e+00  1e-14:0.0e+00  1e-13:0.0e+00  1e-12:0.0e+00  1e-11:0.0e+00  1e-10:2.2e-16  1e-09:0.0e+00  1e-08:0.0e+00  1e-07:0.0e+00  1e-06:0.0e+00
3 d=3 n=6 maxm=10 gs bonds [3, 9, 10, 9, 3] order 2
    cut:1-F  1e-15:1.0e-01  1e-14:9.3e-02  1e-13:7.6e-02  1e-12:3.7e-02  1e-11:2.2e-16  1e-10:1.1e-16  1e-09:0.0e+00  1e-08:0.0e+00  1e-07:0.0e+00  1e-06:0.0e+00
3 d=3 n=6 maxm=10 gs bonds [3, 9, 10, 9, 3] order 3
    cut:1-F  1e-15:9.7e-02  1e-14:7.8e-02  1e-13:6.1e-02  1e-12:5.5e-02  1e-11:0.0e+00  1e-10:0.0e+00  1e-09:0.0e+00  1e-08:0.0e+00  1e-07:0.0e+00  1e-06:0.0e+00
3 d=3 n=6 maxm=10 prod+2tdvp bonds [3, 9, 10, 9, 3] order 2
    cut:1-F  1e-15:1.1e-11  1e-14:1.7e-11  1e-13:1.1e-13  1e-12:4.2e-14  1e-11:0.0e+00  1e-10:0.0e+00  1e-09:0.0e+00  1e-08:2.2e-16  1e-07:0.0e+00  1e-06:2.2e-16
3 d=3 n=6 maxm=10 prod+2tdvp bonds [3, 9, 10, 9, 3] order 3
    cut:1-F  1e-15:3.9e-14  1e-14:9.1e-15  1e-13:1.2e-14  1e-12:3.2e-14  1e-11:6.7e-16  1e-10:2.2e-16  1e-09:6.7e-16  1e-08:3.3e-16  1e-07:3.3e-16  1e-06:1.1e-16
3 d=3 n=5 maxm=64 gs bonds [3, 9, 9, 3] order 2
    cut:1-F  1e-15:4.4e-16  1e-14:4.4e-16  1e-13:4.4e-16  1e-12:4.4e-16  1e-11:4.4e-16  1e-10:4.4e-16  1e-09:4.4e-16  1e-08:4.4e-16  1e-07:4.4e-16  1e-06:4.4e-16
3 d=3 n=5 maxm=64 gs bonds [3, 9, 9, 3] order 3
    cut:1-F  1e-15:4.4e-16  1e-14:4.4e-16  1e-13:4.4e-16  1e-12:4.4e-16  1e-11:4.4e-16  1e-10:4.4e-16  1e-09:4.4e-16  1e-08:4.4e-16  1e-07:4.4e-16  1e-06:4.4e-16
3 d=3 n=5 maxm=64 prod+2tdvp bonds [3, 9, 9, 3] order 2
    cut:1-F  1e-15:0.0e+00  1e-14:0.0e+00  1e-13:0.0e+00  1e-12:0.0e+00  1e-11:0.0e+00  1e-10:0.0e+00  1e-09:1.1e-16  1e-08:2.2e-16  1e-07:0.0e+00  1e-06:0.0e+00
3 d=3 n=5 maxm=64 prod+2tdvp bonds [3, 9, 9, 3] order 3
    cut:1-F  1e-15:1.5e-07  1e-14:1.0e-11  1e-13:1.0e-11  1e-12:1.2e-14  1e-11:2.2e-16  1e-10:0.0e+00  1e-09:0.0e+00  1e-08:3.3e-16  1e-07:0.0e+00  1e-06:0.0e+00
python d=2 n=8 maxm=64 gs bonds [2, 4, 8, 14, 8, 4, 2] order 2
    cut:1-F  1e-15:2.3e-02  1e-14:2.3e-02  1e-13:2.3e-02  1e-12:5.6e-02  1e-11:1.1e-01  1e-10:8.2e-02  1e-09:7.0e-02  1e-08:0.0e+00  1e-07:1.1e-16  1e-06:1.1e-16
python d=2 n=8 maxm=64 gs bonds [2, 4, 8, 14, 8, 4, 2] order 3
    cut:1-F  1e-15:0.0e+00  1e-14:0.0e+00  1e-13:0.0e+00  1e-12:0.0e+00  1e-11:1.2e-01  1e-10:6.9e-02  1e-09:9.8e-02  1e-08:3.5e-11  1e-07:4.4e-16  1e-06:6.7e-16
python d=2 n=8 maxm=64 prod+2tdvp bonds [2, 4, 4, 4, 4, 3, 2] order 2
    cut:1-F  1e-15:2.9e-07  1e-14:6.5e-07  1e-13:2.4e-10  1e-12:4.1e-11  1e-11:1.9e-12  1e-10:8.8e-15  1e-09:1.2e-15  1e-08:6.7e-16  1e-07:4.4e-16  1e-06:1.0e-15
python d=2 n=8 maxm=64 prod+2tdvp bonds [2, 4, 4, 4, 4, 3, 2] order 3
    cut:1-F  1e-15:5.4e-04  1e-14:8.9e-09  1e-13:1.2e-06  1e-12:5.0e-11  1e-11:8.1e-13  1e-10:5.8e-15  1e-09:6.7e-16  1e-08:4.4e-16  1e-07:0.0e+00  1e-06:0.0e+00
python d=2 n=8 maxm=6 gs bonds [2, 4, 6, 6, 6, 4, 2] order 2
    cut:1-F  1e-15:5.6e-04  1e-14:4.5e-02  1e-13:4.5e-02  1e-12:4.5e-02  1e-11:1.6e-02  1e-10:5.6e-02  1e-09:5.6e-02  1e-08:2.9e-02  1e-07:7.0e-03  1e-06:9.3e-04
python d=2 n=8 maxm=6 gs bonds [2, 4, 6, 6, 6, 4, 2] order 3
    cut:1-F  1e-15:6.3e-12  1e-14:3.2e-13  1e-13:3.2e-13  1e-12:3.2e-13  1e-11:1.3e-13  1e-10:1.2e-12  1e-09:1.2e-12  1e-08:6.5e-12  1e-07:3.2e-12  1e-06:0.0e+00
python d=2 n=8 maxm=6 prod+2tdvp bonds [2, 4, 4, 4, 4, 4, 2] order 2
    cut:1-F  1e-15:2.2e-16  1e-14:2.2e-16  1e-13:0.0e+00  1e-12:6.7e-16  1e-11:4.4e-16  1e-10:0.0e+00  1e-09:0.0e+00  1e-08:0.0e+00  1e-07:0.0e+00  1e-06:0.0e+00
python d=2 n=8 maxm=6 prod+2tdvp bonds [2, 4, 4, 4, 4, 4, 2] order 3
    cut:1-F  1e-15:2.2e-16  1e-14:2.2e-16  1e-13:0.0e+00  1e-12:0.0e+00  1e-11:0.0e+00  1e-10:0.0e+00  1e-09:0.0e+00  1e-08:0.0e+00  1e-07:2.2e-16  1e-06:0.0e+00
python d=3 n=6 maxm=64 gs bonds [3, 9, 27, 9, 3] order 2
    cut:1-F  1e-15:3.3e-16  1e-14:3.3e-16  1e-13:3.3e-16  1e-12:3.3e-16  1e-11:7.2e-02  1e-10:7.7e-02  1e-09:6.3e-02  1e-08:1.1e-16  1e-07:0.0e+00  1e-06:2.2e-16
python d=3 n=6 maxm=64 gs bonds [3, 9, 27, 9, 3] order 3
    cut:1-F  1e-15:3.3e-16  1e-14:3.3e-16  1e-13:3.3e-16  1e-12:3.3e-16  1e-11:7.0e-02  1e-10:5.9e-02  1e-09:5.9e-02  1e-08:8.7e-12  1e-07:4.4e-16  1e-06:3.3e-16
python d=3 n=6 maxm=64 prod+2tdvp bonds [3, 9, 12, 9, 3] order 2
    cut:1-F  1e-15:3.2e-02  1e-14:1.8e-09  1e-13:8.1e-10  1e-12:4.6e-10  1e-11:4.0e-10  1e-10:1.2e-15  1e-09:7.8e-16  1e-08:3.3e-16  1e-07:0.0e+00  1e-06:0.0e+00
python d=3 n=6 maxm=64 prod+2tdvp bonds [3, 9, 12, 9, 3] order 3
    cut:1-F  1e-15:8.9e-12  1e-14:8.9e-12  1e-13:6.1e-11  1e-12:1.2e-11  1e-11:1.2e-13  1e-10:6.1e-15  1e-09:8.9e-16  1e-08:0.0e+00  1e-07:0.0e+00  1e-06:0.0e+00
python d=3 n=6 maxm=10 gs bonds [3, 9, 10, 9, 3] order 2
    cut:1-F  1e-15:5.7e-02  1e-14:4.7e-02  1e-13:4.0e-02  1e-12:4.0e-02  1e-11:5.0e-02  1e-10:5.0e-02  1e-09:3.9e-02  1e-08:1.7e-02  1e-07:1.3e-15  1e-06:1.2e-14
python d=3 n=6 maxm=10 gs bonds [3, 9, 10, 9, 3] order 3
    cut:1-F  1e-15:6.9e-03  1e-14:2.8e-04  1e-13:2.8e-03  1e-12:4.0e-04  1e-11:8.3e-03  1e-10:4.9e-03  1e-09:5.7e-13  1e-08:2.2e-13  1e-07:9.3e-14  1e-06:3.9e-13
python d=3 n=6 maxm=10 prod+2tdvp bonds [3, 9, 10, 9, 3] order 2
    cut:1-F  1e-15:2.2e-16  1e-14:0.0e+00  1e-13:7.8e-16  1e-12:2.2e-16  1e-11:3.3e-16  1e-10:0.0e+00  1e-09:5.6e-16  1e-08:2.2e-16  1e-07:3.3e-16  1e-06:2.2e-16
python d=3 n=6 maxm=10 prod+2tdvp bonds [3, 9, 10, 9, 3] order 3
    cut:1-F  1e-15:0.0e+00  1e-14:2.2e-16  1e-13:3.3e-16  1e-12:2.2e-16  1e-11:0.0e+00  1e-10:0.0e+00  1e-09:0.0e+00  1e-08:3.3e-16  1e-07:0.0e+00  1e-06:5.6e-16
python d=3 n=5 maxm=64 gs bonds [3, 9, 9, 3] order 2
    cut:1-F  1e-15:0.0e+00  1e-14:0.0e+00  1e-13:0.0e+00  1e-12:0.0e+00  1e-11:0.0e+00  1e-10:0.0e+00  1e-09:0.0e+00  1e-08:0.0e+00  1e-07:0.0e+00  1e-06:0.0e+00
python d=3 n=5 maxm=64 gs bonds [3, 9, 9, 3] order 3
    cut:1-F  1e-15:0.0e+00  1e-14:0.0e+00  1e-13:0.0e+00  1e-12:0.0e+00  1e-11:0.0e+00  1e-10:0.0e+00  1e-09:0.0e+00  1e-08:0.0e+00  1e-07:0.0e+00  1e-06:0.0e+00
python d=3 n=5 maxm=64 prod+2tdvp bonds [3, 9, 9, 3] order 2
    cut:1-F  1e-15:7.1e-04  1e-14:0.0e+00  1e-13:0.0e+00  1e-12:0.0e+00  1e-11:0.0e+00  1e-10:0.0e+00  1e-09:0.0e+00  1e-08:1.1e-16  1e-07:1.1e-16  1e-06:0.0e+00
python d=3 n=5 maxm=64 prod+2tdvp bonds [3, 9, 9, 3] order 3
    cut:1-F  1e-15:1.1e-09  1e-14:1.1e-09  1e-13:1.1e-09  1e-12:4.8e-11  1e-11:3.9e-14  1e-10:4.0e-15  1e-09:0.0e+00  1e-08:0.0e+00  1e-07:2.2e-16  1e-06:5.6e-16
[run1] end 01:06:15 rc=0
```

Reviewer's probe of the isometries (`p3_isometry.py`):

```python
"""Mechanism: is the enlarged basis still an isometry when the state changes?"""
import warnings; warnings.simplefilter("ignore")
import numpy as np
from dmrgpy import spinchain
def ham(sc):
    n = len(sc.Sx); h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    for i in range(n):
        h = h + 0.3*sc.Sx[i] + 0.1*(i+1)*sc.Sz[i]
    return h
def iso_err(arrs):
    # addBasis sweeps right to left and leaves the centre at site 1, so sites 2..N
    # should be right-orthonormal: sum_{s,r} A[l,s,r] conj(A[l',s,r]) = delta
    out = []
    for A in arrs[1:]:
        M = A.reshape(A.shape[0], -1)
        out.append(np.abs(M @ M.conj().T - np.eye(M.shape[0])).max())
    return out
for be in (3, "python"):
    for d, n, maxm, cut in ((2, 8, 64, 1e-10), (2, 8, 64, 1e-8), (3, 6, 64, 1e-10), (3, 6, 64, 1e-12), (2, 8, 6, 1e-14), (2, 8, 6, 1e-8)):
        sc = spinchain.Spin_Chain([d]*n, itensor_version=be)
        sc.set_hamiltonian(ham(sc)); sc.maxm = maxm; sc.nsweeps = 20
        st = sc.get_gs().cpp_handle; s = sc._session
        H = s.build_operator(sc.hamiltonian.to_terms())
        out = s.global_subspace_expand(H, st, 2, cut)
        F = abs(s.overlap(st, out))/np.sqrt(abs(s.overlap(st, st)*s.overlap(out, out)))
        a_in = s.mps_site_arrays(st); a_out = s.mps_site_arrays(out)
        print(be, "d=%d n=%d maxm=%d cut=%.0e  1-F=%.1e" % (d, n, maxm, cut, max(0, 1-F)), flush=True)
        print("   bonds in ", [x.shape[2] for x in a_in][:-1], " out", [x.shape[2] for x in a_out][:-1], flush=True)
        print("   max|A A^+ - 1| sites 2..N:", " ".join("%.0e" % e for e in iso_err(a_out)), flush=True)
```

Output (`p3_isometry.out`):

```
[run1] waiting for the slot 01:07:17
[run1] start 01:07:17
3 d=2 n=8 maxm=64 cut=1e-10  1-F=1.2e-01
   bonds in  [2, 4, 8, 14, 8, 4, 2]  out [24, 24, 20, 14, 8, 4, 2]
   max|A A^+ - 1| sites 2..N: 6e-01 5e-01 6e-01 1e-15 1e-15 2e-16 1e-16
3 d=2 n=8 maxm=64 cut=1e-08  1-F=1.6e-15
   bonds in  [2, 4, 8, 14, 8, 4, 2]  out [4, 8, 15, 14, 8, 4, 2]
   max|A A^+ - 1| sites 2..N: 2e-12 2e-11 2e-07 2e-15 7e-16 4e-16 2e-16
3 d=3 n=6 maxm=64 cut=1e-10  1-F=7.4e-02
   bonds in  [3, 9, 27, 9, 3]  out [55, 41, 27, 9, 3]
   max|A A^+ - 1| sites 2..N: 5e-01 6e-01 2e-15 1e-15 4e-16
3 d=3 n=6 maxm=64 cut=1e-12  1-F=2.2e-16
   bonds in  [3, 9, 27, 9, 3]  out [3, 9, 27, 9, 3]
   max|A A^+ - 1| sites 2..N: 2e-15 7e-16 2e-15 1e-15 8e-16
3 d=2 n=8 maxm=6 cut=1e-14  1-F=7.4e-02
   bonds in  [2, 4, 6, 6, 6, 4, 2]  out [2, 4, 6, 6, 6, 4, 2]
   max|A A^+ - 1| sites 2..N: 4e-16 4e-16 1e-15 1e-15 1e-15 7e-16 2e-16
3 d=2 n=8 maxm=6 cut=1e-08  1-F=3.3e-16
   bonds in  [2, 4, 6, 6, 6, 4, 2]  out [2, 4, 6, 6, 6, 4, 2]
   max|A A^+ - 1| sites 2..N: 3e-16 2e-16 2e-15 1e-15 4e-16 2e-16 2e-16
python d=2 n=8 maxm=64 cut=1e-10  1-F=8.9e-02
   bonds in  [2, 4, 8, 14, 8, 4, 2]  out [21, 20, 19, 14, 8, 4, 2]
   max|A A^+ - 1| sites 2..N: 4e-01 5e-01 3e-01 1e-15 1e-15 2e-16 0e+00
python d=2 n=8 maxm=64 cut=1e-08  1-F=0.0e+00
   bonds in  [2, 4, 8, 14, 8, 4, 2]  out [4, 8, 15, 14, 8, 4, 2]
   max|A A^+ - 1| sites 2..N: 5e-12 2e-11 4e-08 2e-15 1e-15 4e-16 0e+00
python d=3 n=6 maxm=64 cut=1e-10  1-F=8.6e-02
   bonds in  [3, 9, 27, 9, 3]  out [45, 35, 27, 9, 3]
   max|A A^+ - 1| sites 2..N: 5e-01 4e-01 2e-15 6e-16 3e-16
python d=3 n=6 maxm=64 cut=1e-12  1-F=0.0e+00
   bonds in  [3, 9, 27, 9, 3]  out [3, 9, 27, 9, 3]
   max|A A^+ - 1| sites 2..N: 4e-16 9e-16 2e-15 1e-15 3e-16
python d=2 n=8 maxm=6 cut=1e-14  1-F=1.3e-02
   bonds in  [2, 4, 6, 6, 6, 4, 2]  out [6, 6, 6, 6, 6, 4, 2]
   max|A A^+ - 1| sites 2..N: 1e-01 2e-08 4e-16 1e-15 9e-16 1e-15 1e-16
python d=2 n=8 maxm=6 cut=1e-08  1-F=2.5e-02
   bonds in  [2, 4, 6, 6, 6, 4, 2]  out [6, 6, 6, 6, 6, 4, 2]
   max|A A^+ - 1| sites 2..N: 4e-01 2e-08 7e-16 1e-15 9e-16 4e-16 9e-16
[run1] end 01:07:21 rc=0
```

Reviewer's probe of the public route at the defaults, 8 random starts (`p7_default_spread.py`):

```python
"""Spread over repeated runs at full library defaults, only tevol_method="TDVP_GSE" set: GS evolved under its own H."""
import warnings; warnings.simplefilter("ignore")
import numpy as np
from dmrgpy import spinchain
from dmrgpy.timedependent import evolve_and_measure
def ham(sc, hx):
    n = len(sc.Sx); h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    for i in range(n):
        h = h + hx*sc.Sx[i] + 0.1*(i+1)*sc.Sz[i]
    return h
nt, dt = 30, 0.05
for d, n in ((2, 8), (3, 6)):
    ed = spinchain.Spin_Chain([d]*n, itensor_version=3)
    ed.set_hamiltonian(ham(ed, 0.3))
    O = ed.Sz[0] + ed.Sx[n-1] + ed.Sz[n//2]
    ref = np.array(evolve_and_measure(ed, mode="ED", operator=O, nt=nt, dt=dt)[1])
    for be in (3, "python"):
        errs = []
        for rep in range(8):
            sc = spinchain.Spin_Chain([d]*n, itensor_version=be)
            sc.set_hamiltonian(ham(sc, 0.3)); sc.tevol_method = "TDVP_GSE"
            O = sc.Sz[0] + sc.Sx[n-1] + sc.Sz[n//2]
            v = np.array(evolve_and_measure(sc, mode="DMRG", operator=O, nt=nt, dt=dt)[1])
            errs.append(np.abs(v-ref).max())
        print("d=%d n=%d" % (d, n), be, "defaults (maxm=%d nsweeps=%d tdvp_gse_cutoff=%.0e)" % (sc.maxm, sc.nsweeps, sc.tdvp_gse_cutoff),
              "max|<O(t)>-ED| over 8 runs:", " ".join("%.1e" % e for e in errs), flush=True)
```

Output (`p7_default_spread.out`):

```
[run1] waiting for the slot 01:12:33
[run1] start 01:12:33
d=2 n=8 3 defaults (maxm=64 nsweeps=15 tdvp_gse_cutoff=1e-08) max|<O(t)>-ED| over 8 runs: 6.7e-06 2.5e-05 3.0e-06 2.1e-05 1.9e-06 2.1e-06 1.5e-06 1.9e-04
d=2 n=8 python defaults (maxm=64 nsweeps=15 tdvp_gse_cutoff=1e-08) max|<O(t)>-ED| over 8 runs: 1.8e-05 2.9e-05 4.7e-06 7.1e-06 1.0e-05 9.8e-06 2.3e-05 1.5e-05
d=3 n=6 3 defaults (maxm=64 nsweeps=15 tdvp_gse_cutoff=1e-08) max|<O(t)>-ED| over 8 runs: 8.0e-02 2.7e-02 3.1e-07 4.0e-07 1.5e-07 9.7e-02 3.5e-02 1.7e-07
d=3 n=6 python defaults (maxm=64 nsweeps=15 tdvp_gse_cutoff=1e-08) max|<O(t)>-ED| over 8 runs: 2.2e-07 1.9e-02 1.7e-07 7.0e-08 8.4e-08 1.8e-07 9.2e-08 6.4e-08
[run1] end 01:12:52 rc=0
```

Reviewer's probe with the expansion switched off (`p6_sweeps0.py`):

```python
"""Isolate the expansion: the p5 'same H' case at the default cutoff, tdvp_gse_sweeps=0 against 3."""
import warnings; warnings.simplefilter("ignore")
import numpy as np
from dmrgpy import spinchain
from dmrgpy.timedependent import evolve_and_measure
def ham(sc, hx):
    n = len(sc.Sx); h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    for i in range(n):
        h = h + hx*sc.Sx[i] + 0.1*(i+1)*sc.Sz[i]
    return h
nt, dt = 30, 0.05
for d, n in ((2, 8), (3, 6)):
    for label, hq in (("same H", None), ("quench hx 0.3->0.301", 0.301)):
        ed = spinchain.Spin_Chain([d]*n, itensor_version=3)
        ed.set_hamiltonian(ham(ed, 0.3))
        O = ed.Sz[0] + ed.Sx[n-1] + ed.Sz[n//2]
        ref = np.array(evolve_and_measure(ed, mode="ED", operator=O, h=None if hq is None else ham(ed, hq), nt=nt, dt=dt)[1])
        for be in (3, "python"):
            row = []
            for sw, cut in ((0, 1e-8), (3, 1e-8), (0, 1e-12), (3, 1e-12)):
                sc = spinchain.Spin_Chain([d]*n, itensor_version=be)
                sc.set_hamiltonian(ham(sc, 0.3)); sc.maxm = 64; sc.nsweeps = 20
                sc.tevol_method = "TDVP_GSE"; sc.tdvp_gse_sweeps = sw; sc.tdvp_gse_cutoff = cut
                O = sc.Sz[0] + sc.Sx[n-1] + sc.Sz[n//2]
                v = np.array(evolve_and_measure(sc, mode="DMRG", operator=O, h=None if hq is None else ham(sc, hq), nt=nt, dt=dt)[1])
                row.append("sweeps=%d cut=%.0e: %.1e" % (sw, cut, np.abs(v-ref).max()))
            print("d=%d n=%d %s" % (d, n, label), be, "max|<O(t)>-ED| ", " | ".join(row), flush=True)
```

Output (`p6_sweeps0.out`):

```
[run1] waiting for the slot 01:12:02
[run1] start 01:12:02
d=2 n=8 same H 3 max|<O(t)>-ED|  sweeps=0 cut=1e-08: 3.3e-10 | sweeps=3 cut=1e-08: 6.1e-05 | sweeps=0 cut=1e-12: 3.3e-10 | sweeps=3 cut=1e-12: 3.3e-10
d=2 n=8 same H python max|<O(t)>-ED|  sweeps=0 cut=1e-08: 1.7e-10 | sweeps=3 cut=1e-08: 1.0e-05 | sweeps=0 cut=1e-12: 1.8e-10 | sweeps=3 cut=1e-12: 1.8e-10
d=2 n=8 quench hx 0.3->0.301 3 max|<O(t)>-ED|  sweeps=0 cut=1e-08: 1.4e-10 | sweeps=3 cut=1e-08: 3.7e-08 | sweeps=0 cut=1e-12: 1.4e-10 | sweeps=3 cut=1e-12: 1.7e-01
d=2 n=8 quench hx 0.3->0.301 python max|<O(t)>-ED|  sweeps=0 cut=1e-08: 1.8e-10 | sweeps=3 cut=1e-08: 6.3e-08 | sweeps=0 cut=1e-12: 1.8e-10 | sweeps=3 cut=1e-12: 6.9e-02
d=3 n=6 same H 3 max|<O(t)>-ED|  sweeps=0 cut=1e-08: 1.6e-10 | sweeps=3 cut=1e-08: 8.7e-02 | sweeps=0 cut=1e-12: 1.6e-10 | sweeps=3 cut=1e-12: 1.7e-10
d=3 n=6 same H python max|<O(t)>-ED|  sweeps=0 cut=1e-08: 1.8e-11 | sweeps=3 cut=1e-08: 9.0e-08 | sweeps=0 cut=1e-12: 1.9e-11 | sweeps=3 cut=1e-12: 1.8e-11
d=3 n=6 quench hx 0.3->0.301 3 max|<O(t)>-ED|  sweeps=0 cut=1e-08: 1.7e-09 | sweeps=3 cut=1e-08: 1.3e-06 | sweeps=0 cut=1e-12: 1.7e-09 | sweeps=3 cut=1e-12: 1.2e-01
d=3 n=6 quench hx 0.3->0.301 python max|<O(t)>-ED|  sweeps=0 cut=1e-08: 1.6e-10 | sweeps=3 cut=1e-08: 3.3e-07 | sweeps=0 cut=1e-12: 2.0e-10 | sweeps=3 cut=1e-12: 1.4e-01
[run1] end 01:12:22 rc=0
```

**Reviewer**: CONFIRMED and narrowed. The candidate said "python" is immune, that the default cutoff 1e-8 is safe and that the trigger is a full end bond. All three are struck: "python" fails at the same sizes, 1e-8 fails at the defaults, and a 5-site spin-1 chain with every bond full is clean. The trigger is a state whose Krylov vectors have only rounding weight outside its support. With `tdvp_gse_sweeps=0` every case is back at 1e-10. Nothing in `docs/known_issue_*` or an earlier record covers it; finding 14 of `docs/audit_2026_09_24c_hole_hunt.md` was the Cutoff=0 sweep after the expansion, another mechanism.

**Suggested fix**: floor the kept eigenvalues against the norm of the unprojected matrix, project the new block out of the old basis twice, and certify the result by one overlap, returning the input with a warning when it fails. On v3 this goes into dmrgpy's own code rather than the vendored folder. Numbers change for runs that start near an eigenstate.

### 17. A fresh "python" ground-state solve in a conserved sector lands in the wrong block of a charge H conserves and the sector does not fix, silently: `kondo_chain(5, J=0.6, Delta=0.1)` at Sz=0 returns +0.865 for -2.407 in 5 of 200 draws, with converged=True and no warning

severity **HIGH** &middot; CONFIRMED, NARROWED &middot; found by the measurement of the `qndmrg` gate and reviewed on its own &middot; id `dense-miss-1`

**Status**: FIXED in `9acab9ef` (with `e07d793b`, `f7e2aa12`), on 2026-12-11: a fresh sector solve on "python" runs at full maxm from its first sweep (`chain.SECTOR_FULL_MAXM`), and `paritystate._solve_sector` checks the charge of a single impurity spin. Same draws on Triton against ED in the sector: `kondo_chain(5)` 8 of 400 to 0, the Kondo scan 11 of 900 to 0, the dimer 16 of 400 to 3 (silent, open). NUMBERS CHANGE: the missed draws move to ED; of the draws that passed, `kondo_chain(5)` is unchanged to 1e-12, and 14 of 889 scan solves move by at most 4.8e-7. It costs 1.7x to 2.3x on a fresh sector solve; the cost is the author's choice. Ported and not kept: the group solve of the block route (2 of 900 silent in the scan under the ramp, 35 of 400 on the dimer at full maxm). Pinned by `tests/test_audit_2026_12_10_dense_miss.py`. The dimer's 3 of 400 is the warm route of the surrogate tools (`paritystate._solve_sector`, J = 0.671, both sectors per draw), measured again on 2026-12-18 at 9acab9ef, f7e2aa12 and 517c38d2 on the same draws; it closed that day, when the surrogate tools began to choose the S^z split of a chain with t_b = 0 before the solve (`surrogate._sector_solve`, 0 of 400, `.claude/rules/kondo.md`). A cold sector solve of the dimer (`gs_energy` in the sector) misses in 34 of 200 draws at both commits and 22 of 60 on v3, silently; that is open.

**Where**: src/dmrgpy/pyitensor/chain.py (`Chain.gs_energy`, `_make_sweeps_ramped` on a fresh start); src/dmrgpy/pyitensor/sector.py (`sector_mps`, the start); reached by every `"python"` sector ground state, among them `ysr.kondo_chain`, `paritystate._solve_sector` and `surrogate._warm_sector_solve`

A sector holds the charges it names, Nf or Sz. H can conserve more: the occupation of a Kondo impurity (no term moves charge on or off it), or the S^z of each half of an uncoupled surrogate dimer. The dense route holds the sector by a penalty, and a block of such a charge keeps whatever weight the first sweeps leave it, since no Krylov local solve enters a block its start has no weight in. The start of `sector.sector_mps` puts 7 to 27% of its weight on the singly occupied impurity on every draw. The low bond dimensions of the ramp cut it, by the second sweep, in a few draws in a hundred, and the solve then converges to an exact eigenstate of the wrong block. Nothing sees it: the sweep check reads the energy change of the last sweep, `_settle_in_sector` grades on the sector's own charges, and the variance is that of an eigenstate. v3 had the same problem on the same dimer and runs a fresh sector solve at full maxm since 2026-12-06; the rule was never ported. The rule file said the dense route escapes such a block through rounding, which is false.

**Expected**: the ground state of the sector, as ED restricted to the sector gives it, on every draw, or a warning.

Reviewer's probe on the Kondo chain, ramp, no ramp and a start at full maxm (`probe_k5.py`):

```python
"""Independent probe: dense sector ground state of ysr.kondo_chain(5, J=0.6,
Delta=0.1) at Sz=0 on itensor_version="python", qndmrg.ENABLED left at
its default. Varies np.random.seed(k) before the chain is built.
usage: probe_k5.py <settings: default|m60> <k0> <k1>"""
import sys, time, warnings
import numpy as np
from dmrgpy import ysr
from dmrgpy.groundstate import energy_scale
from dmrgpy.pyitensor import qndmrg

mode, k0, k1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
print("qndmrg.ENABLED =", qndmrg.ENABLED, flush=True)
if mode == "fullstart":
    # keep the ramp, but build the sector start at the full maxm
    from dmrgpy.pyitensor import chain as pychain
    _orig = pychain.Chain._default_mps
    def _full(self, maxm=None, real=False):
        return _orig(self, None, real=real)
    pychain.Chain._default_mps = _full
fe = ysr.kondo_chain(5, J=0.6, Delta=0.1, itensor_version="python")
fe.set_conserved_sector(Sz=0)
ref = float(np.real(fe.gs_energy(mode="ED")))
scale = energy_scale(fe)
print("ED sector ref %.10f scale %.3f" % (ref, scale), flush=True)
t0 = time.time()
miss = 0
for k in range(k0, k1):
    np.random.seed(k)
    fc = ysr.kondo_chain(5, J=0.6, Delta=0.1, itensor_version="python")
    if mode == "m60":
        fc.maxm, fc.nsweeps = 60, 15
    elif mode == "big":
        fc.maxm, fc.nsweeps = 128, 40
    elif mode == "noramp":
        fc.bond_ramp = False
    fc.set_conserved_sector(Sz=0)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        e = float(np.real(fc.gs_energy()))
    cert = fc.gs_certificate or {}
    d = e - ref
    bad = d > 1e-6*scale
    miss += bad
    if bad or k < k0 + 3:
        nimp = fc.vev(fc.Nup[0] + fc.Ndn[0]).real
        nimp2 = fc.vev((fc.Nup[0] + fc.Ndn[0] - 1)*(fc.Nup[0] + fc.Ndn[0] - 1)).real
        var = fc.gs_energy_fluctuation() if hasattr(fc, "gs_energy_fluctuation") else None
        print("%s k=%d maxm=%s nsweeps=%s e=%.10f dE=%.3e N_imp=%.4f "
              "<(N_imp-1)^2>=%.4f var=%s converged=%s cert_dE=%s nwarn=%d %s" % (
                  "MISS" if bad else "ok", k, fc.maxm, fc.nsweeps, e, d, nimp,
                  nimp2, var, cert.get("converged"), cert.get("dE"), len(w),
                  [str(x.category.__name__) + ":" + str(x.message)[:100]
                   for x in w]), flush=True)
    elif w:
        print("ok-with-warnings k=%d %s" % (k, [str(x.message)[:100] for x in w]),
              flush=True)
print("SUMMARY mode=%s draws=%d misses=%d time=%.1f" % (
    mode, k1 - k0, miss, time.time() - t0), flush=True)
```

Output, the chain defaults (`k5_default_0_200.out`):

```
qndmrg.ENABLED = False
ED sector ref -2.4066866446 scale 34.734
ok k=0 maxm=64 nsweeps=15 e=-2.4066866446 dE=-1.332e-15 N_imp=1.0000 <(N_imp-1)^2>=0.0000 var=5.42618159122408e-12 converged=True cert_dE=5.773159728050814e-15 nwarn=0 []
ok k=1 maxm=64 nsweeps=15 e=-2.4066866446 dE=-8.882e-16 N_imp=1.0000 <(N_imp-1)^2>=0.0000 var=5.446445864882575e-12 converged=True cert_dE=8.881784197001252e-16 nwarn=0 []
ok k=2 maxm=64 nsweeps=15 e=-2.4066866446 dE=-2.665e-15 N_imp=1.0000 <(N_imp-1)^2>=0.0000 var=5.443648081478055e-12 converged=True cert_dE=4.440892098500626e-15 nwarn=0 []
MISS k=8 maxm=64 nsweeps=15 e=0.8649365940 dE=3.272e+00 N_imp=1.9783 <(N_imp-1)^2>=1.0000 var=1.5590586698813873e-09 converged=True cert_dE=1.2434497875801753e-14 nwarn=0 []
MISS k=49 maxm=64 nsweeps=15 e=0.8649365940 dE=3.272e+00 N_imp=0.4546 <(N_imp-1)^2>=1.0000 var=7.412645999147014e-10 converged=True cert_dE=4.9960036108132044e-15 nwarn=0 []
MISS k=91 maxm=64 nsweeps=15 e=0.8649365940 dE=3.272e+00 N_imp=1.6801 <(N_imp-1)^2>=1.0000 var=1.2287352879960942e-10 converged=True cert_dE=1.0436096431476471e-14 nwarn=0 []
MISS k=98 maxm=64 nsweeps=15 e=0.8649365940 dE=3.272e+00 N_imp=1.5202 <(N_imp-1)^2>=1.0000 var=3.3587873184902925e-10 converged=True cert_dE=1.2212453270876722e-15 nwarn=0 []
MISS k=144 maxm=64 nsweeps=15 e=0.8649365940 dE=3.272e+00 N_imp=1.8883 <(N_imp-1)^2>=1.0000 var=9.535791402618872e-11 converged=True cert_dE=2.4424906541753444e-15 nwarn=0 []
SUMMARY mode=default draws=200 misses=5 time=92.0
```

Output, without the ramp (`k5_noramp_0_200.out`):

```
qndmrg.ENABLED = False
ED sector ref -2.4066866446 scale 34.734
ok k=0 maxm=64 nsweeps=15 e=-2.4066866446 dE=-1.776e-15 N_imp=1.0000 <(N_imp-1)^2>=0.0000 var=4.527287890416399e-12 converged=True cert_dE=5.773159728050814e-15 nwarn=0 []
ok k=1 maxm=64 nsweeps=15 e=-2.4066866446 dE=-2.220e-15 N_imp=1.0000 <(N_imp-1)^2>=0.0000 var=1.5368716214639439e-12 converged=True cert_dE=8.881784197001252e-16 nwarn=0 []
ok k=2 maxm=64 nsweeps=15 e=-2.4066866446 dE=-2.220e-15 N_imp=1.0000 <(N_imp-1)^2>=0.0000 var=5.1460281176208035e-12 converged=True cert_dE=2.3092638912203256e-14 nwarn=0 []
SUMMARY mode=noramp draws=200 misses=0 time=126.2
```

Reviewer's probe of the start weight against the sweeps (`probe_start.py`):

```python
"""Does the dense sector start of kondo_chain(5, J=0.6, Delta=0.1) at Sz=0
carry weight on the singly occupied impurity, for miss and good draws? And
where is it lost: after sweep 1, 2, 3 (nsweeps=1,2,3 from the same draw)?
usage: probe_start.py k [k ...]"""
import sys, warnings
import numpy as np
from dmrgpy import ysr
from dmrgpy.pyitensor import chain as pychain

warnings.simplefilter("ignore")
orig = pychain.Chain._default_mps
starts = []


def wrapped(self, *a, **kw):
    m = orig(self, *a, **kw)
    starts.append(m.copy())
    return m


pychain.Chain._default_mps = wrapped


def chain(k, nsweeps, maxm=64):
    np.random.seed(k)
    fc = ysr.kondo_chain(5, J=0.6, Delta=0.1, itensor_version="python")
    fc.maxm, fc.nsweeps = maxm, nsweeps
    fc.set_conserved_sector(Sz=0)
    return fc


for k in map(int, sys.argv[1:]):
    row = []
    for ns in (1, 2, 3, 15):
        starts.clear()
        fc = chain(k, ns)
        e = float(np.real(fc.gs_energy()))
        op = (fc.Nup[0] + fc.Ndn[0] - 1)*(fc.Nup[0] + fc.Ndn[0] - 1)
        s = fc._session
        w_start = [float(np.real(s.vev(op.to_terms(), m))) for m in starts]
        row.append("ns=%d start=%s e=%.6f end=%.3e" % (
            ns, ["%.4f" % x for x in w_start], e, float(np.real(fc.vev(op)))))
    print("k=%d | %s" % (k, " | ".join(row)), flush=True)
```

Output (`start.out`):

```
k=8 | ns=1 start=['0.7042'] e=-2.379722 end=4.681e-06 | ns=2 start=['0.8541'] e=0.864938 end=1.000e+00 | ns=3 start=['0.8541'] e=0.864937 end=1.000e+00 | ns=15 start=['0.8541'] e=0.864937 end=1.000e+00
k=49 | ns=1 start=['0.6595'] e=-1.004582 end=6.902e-05 | ns=2 start=['0.8734'] e=0.864937 end=1.000e+00 | ns=3 start=['0.8734'] e=0.864937 end=1.000e+00 | ns=15 start=['0.8734'] e=0.864937 end=1.000e+00
k=91 | ns=1 start=['0.7154'] e=-1.579185 end=5.053e-08 | ns=2 start=['0.9335'] e=0.864937 end=1.000e+00 | ns=3 start=['0.9335'] e=0.864937 end=1.000e+00 | ns=15 start=['0.9335'] e=0.864937 end=1.000e+00
k=98 | ns=1 start=['0.6672'] e=-2.406611 end=1.353e-08 | ns=2 start=['0.7291'] e=0.864937 end=1.000e+00 | ns=3 start=['0.7291'] e=0.864937 end=1.000e+00 | ns=15 start=['0.7291'] e=0.864937 end=1.000e+00
k=144 | ns=1 start=['0.7427'] e=-2.403924 end=2.352e-07 | ns=2 start=['0.8914'] e=0.864937 end=1.000e+00 | ns=3 start=['0.8914'] e=0.864937 end=1.000e+00 | ns=15 start=['0.8914'] e=0.864937 end=1.000e+00
k=0 | ns=1 start=['0.6094'] e=-2.406653 end=1.058e-09 | ns=2 start=['0.9607'] e=-2.334694 end=7.540e-06 | ns=3 start=['0.9607'] e=-2.406677 end=1.998e-10 | ns=15 start=['0.9607'] e=-2.406687 end=5.551e-16
k=1 | ns=1 start=['0.6931'] e=-2.401368 end=2.564e-06 | ns=2 start=['0.7582'] e=-2.406463 end=6.570e-08 | ns=3 start=['0.7582'] e=-2.406687 end=5.551e-16 | ns=15 start=['0.7582'] e=-2.406687 end=5.551e-16
k=2 | ns=1 start=['0.6271'] e=-2.394015 end=1.481e-06 | ns=2 start=['0.6686'] e=-2.406686 end=5.551e-16 | ns=3 start=['0.6686'] e=-2.406687 end=5.551e-16 | ns=15 start=['0.6686'] e=-2.406687 end=5.551e-16
k=3 | ns=1 start=['0.7277'] e=-2.406522 end=1.511e-09 | ns=2 start=['0.8224'] e=-2.406655 end=4.266e-10 | ns=3 start=['0.8224'] e=-2.406687 end=5.551e-16 | ns=15 start=['0.8224'] e=-2.406687 end=5.551e-16
```

Reviewer's probe on the surrogate dimer through `paritystate._solve_sector` (`probe_dimer.py`):

```python
"""The surrogate dimer of tests/test_ysr_parity.py, sector 2Sz=0 solved as
parity_ground_state does (paritystate._solve_sector -> _warm_sector_solve),
on "python", qndmrg.ENABLED left at its default; warnings captured.
usage: probe_dimer.py <ramp|noramp> k0 k1"""
import sys, copy, time, warnings
import numpy as np
from dmrgpy.ysrtk import surrogate, paritystate
from dmrgpy.groundstate import energy_scale
from dmrgpy.pyitensor import qndmrg

mode, k0, k1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
print("qndmrg.ENABLED =", qndmrg.ENABLED, flush=True)
D = dict(J=0.671, Delta=0.1, L=3)
fe = surrogate.surrogate_kondo_chain(2, **D)
ref = {}
for sz in (0, 1):
    c = copy.deepcopy(fe); c.set_conserved_sector(Sz=sz)
    ref[sz] = float(np.real(c.gs_energy(mode="ED")))
scale = energy_scale(fe)
print("ED", ref, "scale %.2f" % scale, flush=True)
t0 = time.time(); miss = 0
for k in range(k0, k1):
    np.random.seed(k)
    fc = surrogate.surrogate_kondo_chain(2, itensor_version="python", **D)
    fc.maxm, fc.nsweeps = 64, 20
    if mode == "noramp":
        fc.bond_ramp = False
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        c, e, _ = paritystate._solve_sector(fc, 0, "DMRG")
    d = e - ref[0]
    bad = d > 1e-6*scale
    miss += bad
    if bad or w or k < k0 + 2:
        half = [sum(c.vev(c.Nup[i] - c.Ndn[i]).real for i in range(h*4, h*4 + 4))
                for h in (0, 1)]
        cert = c.gs_certificate or {}
        print("%s k=%d e=%.10f dE=%.3e 2Sz_halves=%.4f,%.4f converged=%s "
              "nwarn=%d %s" % ("MISS" if bad else "ok", k, e, d, half[0],
                               half[1], cert.get("converged"), len(w),
                               [str(x.message)[:100] for x in w]), flush=True)
print("SUMMARY mode=%s draws=%d misses=%d time=%.1f" % (
    mode, k1 - k0, miss, time.time() - t0), flush=True)
```

Output, ramp (`dimer_ramp_0_100.out`):

```
qndmrg.ENABLED = False
ED {0: -1.4649238782315086, 1: -1.4632150983839574} scale 52.85
ok k=0 e=-1.4649238782 dE=2.220e-15 2Sz_halves=-0.0000,0.0000 converged=True nwarn=0 []
ok k=1 e=-1.4649238782 dE=2.665e-15 2Sz_halves=-0.0000,-0.0000 converged=True nwarn=0 []
MISS k=10 e=-1.4615063185 dE=3.418e-03 2Sz_halves=1.0000,-1.0000 converged=True nwarn=0 []
MISS k=14 e=-1.4615063185 dE=3.418e-03 2Sz_halves=-1.0000,1.0000 converged=True nwarn=0 []
MISS k=21 e=-1.4615063185 dE=3.418e-03 2Sz_halves=1.0000,-1.0000 converged=True nwarn=0 []
MISS k=89 e=-1.4615063185 dE=3.418e-03 2Sz_halves=-1.0000,1.0000 converged=True nwarn=0 []
MISS k=90 e=-1.4615063185 dE=3.418e-03 2Sz_halves=1.0000,-1.0000 converged=True nwarn=0 []
SUMMARY mode=ramp draws=100 misses=5 time=101.3
```

Output, without the ramp (`dimer_noramp_0_100.out`):

```
qndmrg.ENABLED = False
ED {0: -1.46492387823151, 1: -1.4632150983839567} scale 52.85
ok k=0 e=-1.4649238782 dE=4.219e-15 2Sz_halves=0.0000,-0.0000 converged=True nwarn=0 []
ok k=1 e=-1.4649238782 dE=3.553e-15 2Sz_halves=0.0000,-0.0000 converged=True nwarn=0 []
SUMMARY mode=noramp draws=100 misses=0 time=329.1
```

Reviewer's probe of the STM spectrum of `test_surrogate_dimer_near_a_parity_degeneracy` (`probe_dimer_stm.py`):

```python
"""Consequence probe: the STM spectrum of test_surrogate_dimer_near_a_parity
_degeneracy on "python", per draw, against its ED reference.
usage: probe_dimer_stm.py k [k ...]"""
import sys, time, warnings
import numpy as np
from dmrgpy.ysrtk import surrogate

D = dict(J=0.671, Delta=0.1, L=3)
ES = np.array([-0.05, -0.0017088, 0.0, 0.0017088, 0.05])
fe = surrogate.surrogate_kondo_chain(2, **D)
_, ed = surrogate.get_stm_spectrum(fe, ES, spin=0, delta=0.005, U=0.3,
                                   mode="ED", submode="CVM")
print("ED", np.round(ed, 6), flush=True)
for k in map(int, sys.argv[1:]):
    t0 = time.time()
    np.random.seed(k)
    fc = surrogate.surrogate_kondo_chain(2, itensor_version="python", **D)
    fc.maxm, fc.nsweeps = 64, 20
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        _, A = surrogate.get_stm_spectrum(fc, ES, spin=0, delta=0.005, U=0.3,
                                          parity=True)
    err = np.max(np.abs(A - ed))/np.max(ed)
    print("k=%d rel_err=%.3e test_passes=%s A=%s nwarn=%d %s t=%.0fs" % (
        k, err, err < 1e-6, np.round(A, 6), len(w),
        [str(x.message)[:100] for x in w], time.time() - t0), flush=True)
```

Output, 40 draws (`dimer_stm_0_40.out`):

```
ED [ 0.190012 14.345071 16.148727 15.983229  0.197641]
k=0 rel_err=2.173e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=1 rel_err=1.463e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=2 rel_err=3.588e-12 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=3 rel_err=1.671e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=4 rel_err=1.291e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=5 rel_err=1.297e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=6 rel_err=1.402e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=7 rel_err=1.724e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=8 rel_err=1.838e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=9 rel_err=1.660e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=10 rel_err=4.996e-01 test_passes=False A=[0.101684 7.178643 8.080491 7.997765 0.107549] nwarn=0 [] t=3s
k=11 rel_err=3.972e-12 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=12 rel_err=6.653e-12 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=13 rel_err=1.106e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=14 rel_err=1.006e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=15 rel_err=1.403e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=16 rel_err=1.707e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=17 rel_err=2.629e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=18 rel_err=1.646e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=19 rel_err=9.254e-12 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=20 rel_err=1.688e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=21 rel_err=9.540e-08 test_passes=True A=[ 0.190012 14.34507  16.148725 15.983227  0.197641] nwarn=0 [] t=4s
k=22 rel_err=9.922e-12 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=23 rel_err=1.223e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=24 rel_err=4.404e-12 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=25 rel_err=3.592e-12 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=26 rel_err=1.466e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=27 rel_err=1.111e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=28 rel_err=1.473e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=29 rel_err=1.865e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=30 rel_err=1.683e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=31 rel_err=1.907e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=32 rel_err=1.660e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=33 rel_err=1.822e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=34 rel_err=1.646e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=35 rel_err=1.521e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=36 rel_err=1.315e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=37 rel_err=2.236e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=38 rel_err=1.974e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
k=39 rel_err=1.531e-11 test_passes=True A=[ 0.190012 14.345071 16.148727 15.983229  0.197641] nwarn=0 [] t=3s
```

**Reviewer**: CONFIRMED and narrowed. On the dimer, 5 of 100 draws at 2Sz=0 miss by 3.42e-3 with the halves at 2Sz=+1 and -1, and the STM spectrum of `test_surrogate_dimer_near_a_parity_degeneracy[python]` is half the ED one in 1 of 40 draws, so that test depends on the draw. Struck: the mechanism of the candidate (traced on the block route, through `qndmrg._Sweeper`; on the dense route the ramped sweeps lose the weight), "+3.2 to +4.9" for this chain (every miss is +3.272; the range is that of the Kondo scan), and any seed list as a pin (the miss seeds differ between machines). Not re-measured by the reviewer: the Kondo scan's 11 of 900 and the rates before tonight's commits, which stay the hunter's. No known issue or rule covers it; findings 1 and 3 of `docs/audit_2026_12_06b_hole_hunt.md` were a start with no weight on the charge, and here the start has it.

**Suggested fix**: run a fresh sector solve at full maxm from its first sweep, as v3 does, and extend the impurity charge check of `paritystate._solve_sector` to a single impurity spin.

## Refuted

- `excited-scale` A, "the degeneracy window of `get_gs_degeneracy` and `get_gs_manifold` is set by the largest local coupling, so the U=400 Hubbard chain of 4 sites counts 16 degenerate states where ED has 1". REFUTED: `docs/guide/excited-states.md` defines the window as tol times the local energy scale, which counts levels degenerate up to a small fraction of the local energy, and tells the user to choose `tol` against the splitting. The spin multiplet spans 0.024, 6e-5 of the scale, so 16 is the documented answer; at `tol=1e-5` the count is 1.0021 with a warning. The 2026-12-06b record set the precedent ("Not a hole: the guide documents the window"). A documentation lead stays for H with two separated scales, and `level_scale` divides by the number of spin-orbitals while the guide says sites.

## Left open, and new leads

- `boson-metts` lead: the basis `("Sz2","Sx2")` on spin 1 is refused by a symmetry on 19 of 18003 chains the exact oracle calls ergodic, since the guard uses operator commutation while the collapse takes eigh's vectors inside a degenerate eigenvalue.
- `boson-metts` lead: `("N",)` on a Bose-Hubbard chain driven on one site is accepted, but its integrated autocorrelation time is 7 to 10 against 1 to 2 for `("X",)`. The guard does not bound the mixing time.
- `boson-metts` lead: an N-conserving H written with quadratures in a sector raises on the MPS backends ("operator X carries no definite charge") while ED works, and the hint names the wrong operators. `lindblad` has no X or P in its transpose tables.
- `excited-scale` leads: the v3 ground-state sweep check false-alarms at C/S of about 5e4 (same root as finding 14); an injected non-eigenstate followed by `get_excited_states` takes its variance as the reference.
- `kondo-esr-nrg` finding 5: the default of the cloud on chains with several channels is left as it was; it needs a decision on what the lead is.
- `kondo-spectrum` finding 3 is the author's choice.
- `kpm-session` leads: an MPO sum still truncates at the MPS `maxm`, not `mpomaxm`; the first-moment check of finding 12 cannot see an error beyond mu_1, so the route with `kpm_accelerate=False` and `kpm_energy_truncate` still lack a full check; v2 keeps a session default of 30.
- `low-fixes` leads: `dot` across two chains works on v3 and raises a clear ValueError on "python"; an H set as an MPO keeps the session variance with its constant; CBE, the block-sparse sector route and the band edges pass no shift to the Davidson stop.
- METTS leads: `julia_live` METTS keeps the bias of finding 13; the implicit route has its own error of about 1.5e-3 on spin 1 at T=1; a near-polarized spin-1 start at T=0.3 keeps a residual of 2.1e-3 on both backends that the expansion does not explain.
- Finding 16 leads: the vendored `basisextension.h` still carries the construction, though nothing calls it; the expansion pins bonds at min(order d^b, d^(N-b)), not min(d^b, d^(N-b)), since the projected cutoff keeps genuine weak directions.
- Two older defects showed in the full suite of the night and were fixed the same morning, outside the numbering above since no hunter found them.
  `tests/test_gaussian_basis_anderson.py::test_measured_correlation_matrix_is_the_reference_at_U0` failed on another LAPACK build: on a bipartite chain at half filling an empty and a filled mode tie exactly in `gaussianmpstk/circuit.py`, and roundoff chose between them (V differed by 1.24). FIXED in `0a232459` by a tie rule (`circuit.pick_occupation`), NUMBERS CHANGE at the truncation level of DMRG in the rotated basis (3.3e-6 in a v3 energy at maxm=16); ED is unchanged. Pinned by `tests/test_audit_2026_12_10_gauss_sign.py`.
  A `"python"` sector solve raised in 1 to 2 of 100 draws (`test_nrgmps.py` handover, `test_audit_2026_11_15_sector.py` long chains), with <(Q-q)^2> of 1e-6 to 5e-5: a truncated dense split mixes charges inside a group of equal singular values. FIXED in `dbb84298`: the state is projected into its sector by its grading before its energy is read, warned above the loss its truncation explains, and raised above half of the weight. Passing solves return the same numbers. Pinned by `tests/test_audit_2026_12_10_sector_leak.py`. Left open: `excited_states` keeps its raise at 1e-6, and `qndmrg` on by default (no leak, 3.7x faster on a 100-site Heisenberg chain) waits for the gate of `.claude/rules/pyitensor.md`, which it did not pass on the dimer (13 of 400 block solves against 16 of 400 dense ones under the ramp).
- Finding 17 leads: three dimer draws in 400 still miss at full maxm, silent (one electron per spin site, a wrong S^z split); a direct `gs_energy()` of a Kondo chain in a sector has no impurity check; the full maxm costs 1.7x to 2.3x on a fresh sector solve, and a variant that drops the ramp only where a bond carries such a charge is the author's choice; `test_task_bond_padding.py::test_an_int_pad_inflates_the_pole_variances` depends on the random start through test order (2.7e-12 against 1e-12 in one sequence).
- The Triton runner of the night collected every test file twice through the `importnb` plugin of that Python stack, so the pass counts taken there before 05:30 are doubled; pass and fail are unaffected.
