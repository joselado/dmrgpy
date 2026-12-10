# Audit, 2026-12-06 (second): seven-lens hole hunt of the night's own work

In the early morning of 2026-12-06 we ran a second hole hunt, over the
commits of the night itself, `6541732e..9ce6153e`: the fixes of the first
hunt of that night (`docs/audit_2026_12_06_hole_hunt.md`), the real-arithmetic
route of `"python"`, the grading of bond bases and the new sector start,
the faster `"python"` sweep, the resolvent and correction-vector work, the
v3 sweep of static profiles and its strided export, the ED speedups, and
the closed leads. Seven hunters, one per lens, ran their repros on the
workstation d22 against master `9ce6153e` and against the tree before the
night, `6541732e`, both with v3 built; every candidate went to a reviewer
briefed to refute it, who ran its own counter-repro. All sixteen agents
ran on Opus. The hunters returned nine candidates; one was refuted, two
were the same defect seen from two lenses, and the rest are below as seven
findings, ordered by severity. Four of them are older than the night and
were found next to its changes.

This file is the evidence, not a task list. Each finding keeps its repro
and has a `**Status**` line.

## The seven lenses

| Lens | Brief |
|---|---|
| `realarith-task` | the float64 route of `"python"` and every consumer of a real state, the TASK export |
| `sector-start-grading` | the new sector start, the grading of bond bases, the retries of excited sector solves, the NRG head seed, the graded NH sweep, the exact penalty sum, `get_charge_gap` in a sector |
| `pyitensor-sweep` | the faster `"python"` sweep: Davidson row stores, right environments kept between sweeps, the in-place matvec, the thin split |
| `resolvent-cvm` | `CVMimag` and `CVM_explicit` of the night, the stored Krylov basis, the warm start, the local tolerance, the real-time Lanczos buffer |
| `v3-export-sweep` | `v3sweep.py`, the routing of `correlator.sweep_vevs` on v3, the strided `tensor_to_array` |
| `ed-paths` | the ED speedups, the one-solve ED ground state, the ED state fixes and the closed leads |
| `nh-metts-misc` | the non-Hermitian fixes, the METTS guard, MPSSum, the Gaussian-basis cloud, `get_charge_gap`, the ESR rounding |

## Scope

The window `6541732e..9ce6153e` and the behaviour next to it. Out of scope:
the vendored ITensor and TDVP folders, `julia_live` (the Julia environment
of d22 is too old), v2, the block-sparse sector route `pyitensor/qndmrg.py`
(off by default and under repair that night), everything the first record
of the night lists, the open `docs/known_issue_*.md` items and the open
items of CLAUDE.md. Every repro ran as

```bash
<scratch>/d22run.sh hunt2 <script>   # master 9ce6153e
<scratch>/d22run.sh night <script>   # 6541732e
```

with BLAS on one thread, the tree's `src` first on the path, a 4 GB cap and
a 420 s limit.

## Findings

### 1. python excited states in a sector skip every level of a conserved site charge that the start lacks: 3.30 off on ysr.kondo_chain(3) at Nf=4, Sz=0, 3.88 off at Nf=4, and 1.80 to 2.56 off on a fermion Kondo impurity chain, with no warning

severity **HIGH** &middot; CONFIRMED &middot; lens `sector-start-grading` &middot; id `sector-1` &middot; introduced by: older. p3_excited.py gives the same python numbers on the tree at 6541732e. The start family is unchanged for these sectors by 719a4d3f, since the per-site redraw cannot create a single at even Nf.

**Status**: FIXED on `"python"` in `f7f08409` and `993c2e01`, NUMBERS CHANGE; OPEN on v3. The `"python"` sector start draws half of its product states uniformly from the sector, so it reaches every charge H conserves that the sector does not fix: `get_excited(n=3)` of `ysr.kondo_chain(3, J=0.6)` at Nf=4, Sz=0 went from [-1.66255, 1.774427, 2.487214] to [-1.66255, -1.393188, -0.907766], equal to ED, over 3 seeds; an excited sector solve gets 10 starts before it raises. The v3 half (the 5-site fermion Kondo impurity at Nf=4, 1.80 off) is open with the next finding. Pinned by `tests/test_sector_start.py`.

**Where**: src/dmrgpy/pyitensor/chain.py excited_states (about lines 993-1045, the start self._default_mps and the retry of fd516e9c); src/dmrgpy/pyitensor/sector.py sector_mps / sector_state_arrangements; src/dmrgpy/pyitensor/dmrg.py dmrg_excited (no noise)

Each excited state starts from sector.sector_mps. At even Nf (or Sz=0) its summands contain only empty and doubly occupied sites (plan [1,1,4,4]), so none of them has the impurity singly occupied. The impurity occupation is conserved by H (exchange-only coupling; ysr.kondo_chain has no hopping onto the spin site), and dmrg_excited has no noise. The overlap penalty against the ground state does not mix occupations either. So the excited solve stays in the n_imp=0,2 sectors and returns their levels (the Upen levels 1.774 and 2.487 on kondo_chain) as the next states of the sector. The ground state escapes only through the first-sweep noise of gs_energy, or ysr's seed. Nothing warns. The returned states are exact eigenstates of other n_imp values, so the energy-fluctuation check reads zero. The retry of fd516e9c tests only <(Q-q)^2> of the fixed sector and redraws from the same start family. The ledger line on a start that misses a conserved charge is about the block route qndmrg (off and out of scope); this is the default dense route.

**Expected**: ED in the same sector: kondo_chain(3, J=0.6) at Nf=4, Sz=0 gives [-1.66255, -1.393188, -0.907766, -0.812614]. v3 gives the same to 3.6e-11.

Repro:

```bash
d22run.sh hunt2 p9_kondo_even.py ; d22run.sh hunt2 p3_excited.py ; d22run.sh night p3_excited.py
```

```python
import numpy as np
import warnings
from dmrgpy import ysr
from dmrgpy.pyitensor import sector as sec
for n, sector in [(3, dict(Nf=4, Sz=0)), (5, dict(Nf=6, Sz=0)), (3, dict(Nf=4))]:
    for version in ["python", 3]:
        fc = ysr.kondo_chain(n, J=0.6, Delta=0.0)
        if version == "python": fc.setup_python()
        else: fc.setup_cpp(version=3)
        fc.maxm, fc.nsweeps = 40, 12
        fc.set_conserved_sector(**sector)
        if version == "python":
            print(n, sector, "plan", sec.sector_state_plan(fc._session.sites, fc._session.sector))
        ref = np.array(fc.get_excited(n=4, mode="ED")).real
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            es = np.array(fc.get_excited(n=4)).real
        print(n, sector, version, "DMRG", np.round(es, 6))
        print(n, sector, version, "ED  ", np.round(ref, 6), "maxdiff %.2e warns %d" % (np.max(np.abs(np.sort(es)-ref)), len(w)))
```

Observed:

```
p9 (hunt2):
3 {'Nf': 4, 'Sz': 0} plan [1, 1, 4, 4]
3 {'Nf': 4, 'Sz': 0} python DMRG [-1.66255  -0.907766  1.774427  2.487214]
3 {'Nf': 4, 'Sz': 0} python ED   [-1.66255  -1.393188 -0.907766 -0.812614] maxdiff 3.30e+00 warns 0
3 {'Nf': 4, 'Sz': 0} 3 DMRG [-1.66255  -1.393188 -0.907766 -0.812614]
3 {'Nf': 4} python DMRG [-1.66255   1.774427  2.487213  2.487214]
3 {'Nf': 4} python ED   [-1.66255  -1.393188 -1.393188 -1.393188] maxdiff 3.88e+00 warns 0
5 {'Nf': 6, 'Sz': 0} python: matches ED to 2.5e-14 (plan [1,1,1,4,4,4]; this size escaped)
p3 (fermion Kondo impurity, n=5, identical on hunt2 and night):
{'Nf': 4} python DMRG [-6.233658 -4.472136 -3.236068 -3.236068 -3.236068]
{'Nf': 4} python ED   [-6.233658 -5.792261 -5.792261 -5.792261 -5.033918] maxdiff 2.56e+00 warns 0
{'Nf': 4, 'Sz': 0} python DMRG [-6.233658 -4.472136 -3.236068 -3.236068 -3.236068]
{'Nf': 4, 'Sz': 0} python ED   [-6.233658 -5.792261 -5.033918 -4.886136 -4.854013] maxdiff 1.80e+00 warns 0
(v3 on p3, hunt2 Nf=4 Sz=0: [-6.233658 -5.792261 -4.472136 -3.236068 -3.236068], 1.65 off, warns 0; night 2.7e-3 with warnings, so v3 is draw-dependent)
```

**Reviewer (CONFIRMED)**: On itensor_version="python", get_excited in a conserved sector skips every level whose value of a site-local charge that H conserves exactly is missing from the sector start. Every summand of sector.sector_mps is a permutation of the one plan of sector_state_plan, followed by a redraw among states of the same conserved charge. So at an even Nf with only empty and doubly occupied sites in the plan, no summand has a singly occupied impurity. dmrg_excited has no noise, so the excited solve stays in the n_imp=0,2 blocks. It returns their exact eigenstates as the next levels of the sector: the fluctuation is zero, no warning fires, and the retry of fd516e9c does not see it. Measured: ysr.kondo_chain(3, J=0.6) at Nf=4, Sz=0 returns [-1.66255, 1.774427, 2.487214] against ED [-1.66255, -1.393188, -0.907766]. That is 3.39 off at library defaults, the same for np seeds 0, 1 and 2 and at maxm=64, nsweeps=40, with 0 warnings. At Nf=4 alone it is 3.88 off. kondo_chain(2) at Nf=2, Sz=0 is 2.82 off, kondo_chain(3) at Nf=2, Sz=0 is 2.64 off, and the fermion Kondo impurity (p3, n=5) is 2.56 off at Nf=4 and 1.80 off at Nf=4, Sz=0. The returned states have n_imp = 0 or 2. At larger sizes the solve often escapes, through rounding growth: kondo_chain(4) at Nf=4, kondo_chain(5) at Nf=6 and kondo_chain(5) at Nf=4 are right to 1e-14. It is draw-dependent there: kondo_chain(5) at Nf=4, Sz=0 with the draw counter moved by 3 returns its 4th level at +1.70066 with n_imp=2, for -1.56301 (3.26 off). This is not a regression of tonight: p3 gives the same python numbers on the tree at 6541732e.

I re-ran both repros on d22 (hunt2 and night) and they reproduce exactly. My refutation attempts:
(1) Solver noise or an unconverged solve: no. Seeds 0, 1 and 2 give identical numbers, and so do maxm=64 with nsweeps=40 and the library defaults. With the chain's _sector_draws counter moved by 3, kondo_chain(3) still fails. The returned states have integer n_imp of 0 or 2 (vev of Nup[0]+Ndn[0]) and are exact eigenstates of other n_imp blocks, so this is structural and not a convergence artifact.
(2) Wrong reference: no. ED in the same sector agrees with v3 to 3.5e-11 on kondo_chain(3) at Nf=4, Sz=0.
(3) Documented: no. The ledger entry (numerical_changes.md, about line 3203) names a start that misses a charge H conserves, but only for the block route qndmrg, which is off. The CLAUDE.md rule "the start of a sector solve spans the charges the sector leaves free" (719a4d3f) covers redraws within one charge value, not the per-site charge distribution. docs/audit_2026_12_06_hole_hunt.md lists fd516e9c (the retry for a neighbouring sector) and nothing on a locally conserved charge. No known_issue file covers it, and neither do the guide or pyitensor.md.
(4) Invalid input: no. ysr.kondo_chain is a library builder, and get_excited in a sector is a supported, tier-1 combination.
Narrowing: the failure needs a site-local charge that H conserves exactly (no hopping or pairing onto that site) and a plan multiset with no amplitude in the value the target levels need. At 4 to 6 sites it is often hidden, because rounding dust grows into the missing block, so it is draw-dependent there and not universal.
The size is 1.8 to 3.9 in energy at 3 to 5 sites, with zero warnings. It is pre-existing: identical on 6541732e.

Reviewer's run:

```
r1_sizes.py (hunt2):
2 {'Nf': 2, 'Sz': 0} shift 0 plan [1, 1, 4] DMRG [-0.83496  2.06611  3.2      3.2    ] ED [-0.83496 -0.49689  0.38496  0.64689] maxdiff 2.82e+00 warns 0 n_imp [1.0, 0.0, 2.0, 0.0]
3 {'Nf': 4, 'Sz': 0} shift 0 plan [1, 1, 4, 4] DMRG [-1.66255 -0.90777  1.77443  2.48721] ED [-1.66255 -1.39319 -0.90777 -0.81261] maxdiff 3.30e+00 warns 0 n_imp [1.0, 1.0, 2.0, 2.0]
3 {'Nf': 4, 'Sz': 0} shift 3 plan [1, 1, 4, 4] DMRG [-1.66255 -0.90777  1.77443  1.77443] ED [...] maxdiff 2.68e+00 warns 0 n_imp [1.0, 1.0, 0.0, 2.0]
3 {'Nf': 2, 'Sz': 0} shift 0 plan [1, 1, 1, 4] DMRG [-0.90777  1.77443  2.48721  2.48721] ED [-0.90777 -0.67029 -0.15178  0.05454] maxdiff 2.64e+00 warns 0 n_imp [1.0, 0.0, 0.0, 0.0]
4 {'Nf': 4, 'Sz': 0} shift 0/3 maxdiff 4.66e-15
5 {'Nf': 6, 'Sz': 0} shift 0/3 maxdiff 2.5e-14
5 {'Nf': 4, 'Sz': 0} shift 0 maxdiff 1.60e-14 ; shift 3 DMRG [-2.00336 -1.8581 -1.64358 1.70066] ED [... -1.56301] maxdiff 3.26e+00 warns 0 n_imp [1.0, 1.0, 1.0, 2.0]
r2_defaults.py (hunt2, kondo_chain(3) Nf=4 Sz=0, n=3):
defaults seed 0/1/2 DMRG [-1.66255 1.774427 2.487214] ED [-1.66255 -1.393188 -0.907766] maxdiff 3.39e+00 warns 0
maxm64 ns40 seed 0/1/2 DMRG [-1.66255 1.774427 2.487214] ED [-1.66255 -1.393188 -0.907766] maxdiff 3.39e+00 warns 0
p9_kondo_even.py (hunt2): python Nf=4,Sz=0 maxdiff 3.30e+00 warns 0; v3 matches ED to 3.53e-11; python Nf=4 maxdiff 3.88e+00 warns 0; n=5 Nf=6 Sz=0 python 2.49e-14
p3_excited.py hunt2 and night (python identical): {'Nf': 4} python DMRG [-6.233658 -4.472136 -3.236068 -3.236068 -3.236068] ED [-6.233658 -5.792261 -5.792261 -5.792261 -5.033918] maxdiff 2.56e+00 warns 0; {'Nf': 4, 'Sz': 0} python maxdiff 1.80e+00 warns 0. v3 {'Nf': 4}: DMRG [-6.233658 -5.792261 -5.792261 -4.472136 -3.236068] maxdiff 1.80e+00 warns 0 on both trees; v3 {'Nf': 4, 'Sz': 0}: hunt2 3.66e-07 (2 fluctuation warnings), night 1.65e+00 warns 0.
```

**Suggested fix** (hunter): The same start fix as the first candidate: summands drawn by a random walk over the DP, so every per-site charge has amplitude in the start. Also make the excited-state retry test that the returned level is not above a level found by ED-sized checks, which is not possible in general. A cheap guard is to warn when the start has zero weight in a conserved local charge that H's terms never change. Do not add noise to dmrg_excited (pyitensor.md forbids widening _noisy_start).

Other defects the reviewer met:

- v3 has the same hole on the p3 fermion Kondo impurity (n=5): at Nf=4 alone it returns [-6.233658, -5.792261, -5.792261, -4.472136, -3.236068] for ED [..., -5.792261, -5.033918], 1.80 off with 0 warnings, on both 9ce6153e and 6541732e. At Nf=4, Sz=0 it is draw-dependent: 1.65 off on night, 3.7e-7 on hunt2. The candidate mentions it only in parentheses, and v3 is a tier-1 backend, so it deserves its own line in the finding or a sibling finding.

### 2. The 719a4d3f fix of the sector start does not hold at even Nf. The plan has no singly occupied site, so every summand has 2Sz=0, and the v3 ground state of a native Hubbard chain at Nf=4 in a field stays at 2Sz=0: -2.3474265216 for -3.1005432961, 0.7531 or 24% too high, 12 of 12 draws, no warning. The new sector route of get_charge_gap passes this on as 1.6294 for 2.3825.

severity **MEDIUM** &middot; NARROWED &middot; lens `sector-start-grading` &middot; id `sector-2` &middot; introduced by: older. The tree at 6541732e gives the same -2.3474265216 in every draw, and 719a4d3f did not reach this case although the record lists the class as FIXED. The get_charge_gap surface is new in 81e0a759: before it the sector case hung or aborted (the night run of get_charge_gap did not finish in 420 s), and now it returns the silently wrong 1.6293925329 on v3.

**Status**: FIXED on 2026-12-10, after a PARTIAL fix in `f7f08409` and `f05c7a21` (random coefficients and a seed base new for every session). Half of the product states of the v3 start are now drawn from the sector, stratified by the charges the sites carry and the sector does not fix, as on `"python"` (`Chain::sector_state_arrangements`), and a fresh v3 sector solve runs at the full `maxm` from its first sweep (`Chain::gs_energy`). The start alone was not enough: under the bond-dimension ramp it stopped the uncoupled surrogate dimer of `test_ysr_parity.py` at 2Sz=0 in a wrong S^z split, 3.4e-3 or 0.235 above ED with no warning, in 5 of 8 draws; at full `maxm` in 0 of 18. The Hubbard chains in a field at n=4, Nf=4 (U=2, 3, 4) are at ED in 18 of 18 draws each, U=1 reaches 2Sz=-2 and needs 30 sweeps for 1e-8 (warned at 12), and get_charge_gap gives the ED 2.3825093073 (`tests/test_sector_start.py`). Open: at n=6, Nf=5, U=2, B=1, where 2Sz=-5 and 2Sz=-3 are 3.3e-4 apart, 8 of 26 draws were more than 2e-5 off after 20 sweeps, each with a convergence warning (xfail, and a passing test that such a draw warns). A fresh v3 sector solve costs 1.45 to 1.5 times more (n=20, `maxm=128`). The impurity instance (p3) was not reproduced here and stays unverified: `ysr.kondo_chain(3)` and `(5)` with J=0.6 passed on v3 before the fix too, so the new v3 excited-state test on `kondo_chain` does not show it fixed.

**Where**: src/dmrgpy/mpscpp3/chain_session.h sector_state_arrangements (about lines 6874-6916) and sector_state_plan; the same shape in src/dmrgpy/pyitensor/sector.py sector_state_arrangements (lines 319-353); src/dmrgpy/gap.py _shifted_sector_gap (new in 81e0a759)

sector_state_plan keeps one representative per partial charge. At even Nf on native spinful sites it returns only empty and doubly occupied states ([1,1,4,4] at n=4, Nf=4; [1,1,1,1,4,4,4,4] at n=8). The start then permutes this multiset among the sites, and the per-site redraw of 719a4d3f picks a random state with the same conserved charges. Empty is alone at Nf=0 and UpDn is alone at Nf=2, so the redraw changes nothing. Every summand has zero singly occupied sites and 2Sz=0. H conserves Sz and v3 has QN indices with no noise that can change Sz, so the solve stays at 2Sz=0 unless rounding inside Davidson escapes. The same start defect hits a charge that H conserves on one site, the impurity occupation of a fermion Kondo impurity coupled only by exchange. In the {Nf=4, Sz=0} sector the start never has n_imp=1, and v3 returned -4.4721359550 for -6.2336581793 (n_imp=0, 1.76 off, no warning). This happened in 2 of 10 and then 0 of 30 draws on hunt2, and 0 of 10 and then 6 of 30 on night. The rate is ITensor-internal randomness, since the v3 start is deterministic per new chain. The test of 719a4d3f, test_a_sector_that_fixes_only_nf_reaches_every_sz, runs only n=3, Nf=3, which is odd and so always has a single in the plan. The record's FIXED line is wider than the fix.

**Expected**: For the Nf=4 sector, ED gives E0 = -3.1005432961 at 2Sz=-2. The python backend also gives -3.1005432961 at 2Sz=-2, in 3 of 3 draws on both trees. ED gives E(Nf=5)-E(Nf=4) = 2.3825093073, and python's get_charge_gap gives 2.3825093073.

Repro:

```bash
d22run.sh hunt2 repro_A_v3_even_nf_field.py ; d22run.sh night repro_A_v3_even_nf_field.py nogap  (impurity instance: p2_rate_full.py 5 30 in the same folder)
```

```python
# v3 ground state at an even Nf sector of a native Hubbard chain in a field:
# the start has no singly occupied site, so 2Sz=0 in every summand, and the
# QN solve never leaves 2Sz=0 although H prefers 2Sz=-2.
import numpy as np
import warnings
from dmrgpy import fermionchain
from dmrgpy.pyitensor import sector as sec
import sys
n, B = 4, 0.7
GAP = len(sys.argv) < 2
def build(version):
    fc = fermionchain.Spinful_Fermionic_Chain_Native(n)
    if version == "python": fc.setup_python()
    else: fc.setup_cpp(version=3)
    h = 0
    for i in range(n-1): h = h + fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagdn[i]*fc.Cdn[i+1]
    h = h + h.get_dagger()
    for i in range(n): h = h + 3.0*fc.Nup[i]*fc.Ndn[i] + B*(fc.Nup[i]-fc.Ndn[i])
    fc.set_hamiltonian(h); fc.maxm, fc.nsweeps = 40, 12
    fc.set_conserved_sector(Nf=4)
    return fc
fp = build("python")
print("python start plan", sec.sector_state_plan(fp._session.sites, fp._session.sector))
for version in [3, "python"]:
    for draw in range(3):
        fc = build(version)
        ref = fc.gs_energy(mode="ED")
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            e = fc.gs_energy()
            sz2 = sum(fc.vev(fc.Nup[i]-fc.Ndn[i]).real for i in range(n))
            g = fc.get_charge_gap() if GAP else float("nan")
        print("v=%s draw %d: E=%.10f ED(Nf=4)=%.10f diff=%.4f 2Sz=%.3f charge_gap=%.10f warnings=%d"
              % (version, draw, e, ref, e-ref, sz2, g, len(w)))
# the gap a correct solve gives: ED in the sectors Nf=4 and Nf=5
fc = build(None)
e4 = fc.gs_energy(mode="ED"); fc.set_conserved_sector(Nf=5); e5 = fc.gs_energy(mode="ED")
print("ED E(Nf=5)-E(Nf=4) = %.10f" % (e5-e4))
```

Observed:

```
HUNT2
python start plan [1, 1, 4, 4]
v=3 draw 0: E=-2.3474265216 ED(Nf=4)=-3.1005432961 diff=0.7531 2Sz=-0.000 charge_gap=1.6293925329 warnings=0
v=3 draw 1: E=-2.3474265216 ED(Nf=4)=-3.1005432961 diff=0.7531 2Sz=-0.000 charge_gap=1.6293925329 warnings=0
v=3 draw 2: E=-2.3474265216 ED(Nf=4)=-3.1005432961 diff=0.7531 2Sz=0.000 charge_gap=1.6293925329 warnings=0
v=python draw 0: E=-3.1005432961 ED(Nf=4)=-3.1005432961 diff=0.0000 2Sz=-2.000 charge_gap=2.3825093073 warnings=0
...
ED E(Nf=5)-E(Nf=4) = 2.3825093073
NIGHT
v=3 draw 0: E=-2.3474265216 ED(Nf=4)=-3.1005432961 diff=0.7531 2Sz=-0.000 charge_gap=nan warnings=0  (same for draws 1, 2)
p7 (12 draws each, both trees): n=4 Nf=4 v=3: wrong 12 of 12, worst 0.7531; n=6 Nf=6 v=3: 12 of 12 at -4.6688524301 for -4.6688904952 (3.8e-5, 2Sz=-3.998, warned as unconverged); n=5 Nf=3 v=3: 0 of 12.
p8 (hunt2, n=8, maxm 60): plan [1,1,1,1,4,4,4,4], v3 reaches 2Sz=-4 and ED to 5e-12 in 4 of 4 draws (Nf=8 and Nf=6). The deterministic failure is at small size, and v3 escapes from 8 sites.
Impurity instance (p2_rate_full.py, v3, n=5, Nf=4, Sz=0): '{'Nf': 4, 'Sz': 0} 1 E=-4.4721359550 ED=-6.2336581793 n_imp=0.0000'; SUMMARY wrong 2 of 10 (hunt2), 0 of 30 (hunt2), 0 of 10 (night), 6 of 30 (night), worst 1.7615.
```

**Reviewer (NARROWED)**: The 719a4d3f per-site redraw has no effect at even Nf on native spinful sites. The plan has only empty and doubly occupied sites ([1,1,4,4] at n=4, Nf=4), so every summand of the v3 start has 2Sz=0. At odd Nf the start has exactly one single, so 2Sz is ±1. When H conserves Sz, v3 can leave that value only through rounding. Whether it does is deterministic at fixed (H, maxm, nsweeps) and erratic in those settings. When it does not, v3 returns the bottom of the start's Sz sector with no warning. Measured at default settings (maxm=30, nsweeps=15), Hubbard with t=1, n=4, Nf=4, B=0.5: U=1, 2, 4 give errors of 0.0214, 0.2112 and 0.4598 against ED. These are exactly the ED {Nf=4, Sz=0} levels where checked. The 18 n=4 Nf=4 cases are wrong in 3 cases and the 36-case grid in 4, with identical numbers on 6541732e. The odd-Nf form: n=6, Nf=5, U=2, B=1 sits at the 2Sz=-3 bottom, -6.8016065 for -6.8019377 (3.3e-4, no warning). It is still at 2Sz=-3.001 after 40 sweeps at maxm=60. The candidate's own case (n=4, Nf=4, U=3, B=0.7) is wrong by 0.7531 at maxm=40/nsweeps=12 and at 100/12. It escapes at the defaults, at 40/30 and at 20/12. Even Nf at n=6, 8 and 10 escaped in every probe. The bug is pre-existing and was not introduced tonight. What tonight changed: 719a4d3f's FIXED line and the ledger sentence "the start spans the charges the sector leaves free" are false at even Nf and for |2Sz|>=3. get_charge_gap (81e0a759, inside the range) passes the error on, 1.6294 for 2.3825, by the same mechanism. On python the defect of the plan is shared, but noise or penalty lets the solve escape. Its one off case (U=1, 2.5e-4) warns, so the silently wrong number is v3 only.

I reran the candidate's repro on hunt2 and got the same numbers byte for byte. I then tried to refute it four ways.

(a) Unconverged? No. The v3 energy equals ED restricted to {Nf=4, Sz=0} to 10 digits. The n=4, U=1 value -3.5753656204 is the same at B=0.5 and B=0.7, which is the signature of a pinned Sz=0 state. In the n=6, Nf=5 case v3 matches the ED 2Sz=-3 bottom, -6.8016065058.

(b) Solver noise of random starts? The v3 start is deterministic per new chain: the seed counter starts at 1234. So "12 of 12 draws" is one draw repeated, and I discount it. Escape depends on maxm/nsweeps through rounding. The candidate's case escapes at the defaults (30/15), at 40/30, at 40/60 and at 20/12, and stays at 40/12 and 100/12. Even so, three other n=4 Nf=4 Hamiltonians fail at the defaults on both trees, so the defect is not an artifact of the probe settings.

(c) Documented? No. The ledger entry and the record's FIXED line for 719a4d3f claim the start spans the free charges. Their test only runs n=3, Nf=3, and no rule file or known_issue covers even Nf.

(d) Smaller than claimed? Yes. At even Nf every probe from n=6 up (n=6/Nf=4, n=6/Nf=2, n=8/Nf=4, n=10/Nf=4) reached the right Sz. So the large even-Nf errors are small-chain (n=4) only. Instead, I found an odd-Nf instance at n=6 with 3.3e-4.

The impurity instance is rare and nondeterministic. I saw 0 of 20 on hunt2 and 1 of 10 on night (-4.4721359550 for -6.2336581793). It is a weak lead on the current tree and I do not count it in the claim.

The suggested fix is sound: sample each summand over all reachable DP edges so that the number of singles and Sz vary.

Reviewer's run:

```
repro_A (hunt2):
python start plan [1, 1, 4, 4]
v=3 draw 0: E=-2.3474265216 ED(Nf=4)=-3.1005432961 diff=0.7531 2Sz=-0.000 charge_gap=1.6293925329 warnings=0
v=3 draw 1: E=-2.3474265216 ED(Nf=4)=-3.1005432961 diff=0.7531 2Sz=-0.000 charge_gap=1.6293925329 warnings=0
v=3 draw 2: E=-2.3474265216 ED(Nf=4)=-3.1005432961 diff=0.7531 2Sz=0.000 charge_gap=1.6293925329 warnings=0
v=python draw 0..2: E=-3.1005432961 diff=0.0000 2Sz=-2.000 charge_gap=2.3825093073 warnings=0
ED E(Nf=5)-E(Nf=4) = 2.3825093073

r1_sizes (hunt2):
n=4 Nf=4 B=0.7 maxm=40 nsweeps=12 v3 E=-2.3474265216 2Sz=-0.000 warn=0 ED(Nf)=-3.1005432961 ED(Nf,Sz=0)=-2.3474265216 diff=7.531e-01
n=4 Nf=4 B=0.7 maxm=100 nsweeps=60 v3 E=-3.1005432961 2Sz=-2.000 diff=8.882e-16
n=4 Nf=2 / n=6 Nf=4 / n=6 Nf=2 / n=8 Nf=4: diff <= 1e-14, correct 2Sz; n=10 Nf=4 B=1.0: 2Sz=-4.000

r2_grid (hunt2, n=4 Nf=4 U=3 B=0.7):
defaults: E=-3.1005432961 2Sz=-2.000 (escapes)
maxm=40 nsweeps=30: escapes
maxm=40 nsweeps=60: escapes
maxm=100 nsweeps=12: E=-2.3474265216 diff=7.531e-01
maxm=20 nsweeps=12: escapes
other defaults: U=1 B=0.7: E=-3.5753656204 ED=-3.9967221176 diff=4.214e-01 2Sz=-0.000 warn=0

r3_defaults (defaults, 36 cases, both trees identical):
WRONG n=4 Nf=4 U=1.0 B=0.5 E=-3.5753656204 ED=-3.5967221176 diff=0.0214 2Sz=-0.000 warn=0
WRONG n=4 Nf=4 U=2.0 B=0.5 E=-2.8759428090 ED=-3.0871544575 diff=0.2112 2Sz=0.000 warn=0
WRONG n=4 Nf=4 U=4.0 B=0.5 E=-1.9531453087 ED=-2.4128986959 diff=0.4598 2Sz=-0.000 warn=0
WRONG n=6 Nf=5 U=2.0 B=1.0 E=-6.8016065478 ED=-6.8019377358 diff=0.0003 2Sz=-3.000 warn=0
SUMMARY wrong 4 of 36, worst 0.4598   (night: same four, same digits except -6.8016065067)

r4_check (hunt2):
ED n=6 Nf=5 2Sz=-5 E0=-6.8019377358 ; 2Sz=-3 E0=-6.8016065058 ; 2Sz=-1 E0=-5.9377307696
v3 n=6 Nf=5 nsweeps=40 maxm=60 E=-6.8016067172 2Sz=-3.001
python n=4 Nf=4 U=1.0 B=0.5 seeds 0-2 E=-3.5964701383 diff=2.52e-04 warn=1
python U=2.0 and U=4.0: diff <= 4.4e-14 warn=0

p2_rate_full.py 5 10 (impurity): hunt2 0 of 10 and 0 of 10 in both sectors over two runs; night: {'Nf': 4, 'Sz': 0} 5 E=-4.4721359550 ED=-6.2336581793 n_imp=0.0000, wrong 1 of 10
```

**Suggested fix** (hunter): Draw each summand of the start by a random walk over every reachable edge of the DP (sample a state at each site among all states that keep the remaining target reachable) instead of permuting one representative multiset. The summands then vary the number of singly occupied sites, the per-site occupations and Sz together. The same change is needed on v3 and in pyitensor/sector.py. Add an even-Nf case with a field (n=4, Nf=4, B=0.7) and an exchange-coupled impurity case to test_sector_conservation.py. Do not widen the first-sweep noise.

Other defects the reviewer met:

- The v3 sector start is identical for every new chain (the seed counter starts at 1234 per session), so repeated v3 sector solves are not independent draws. This cuts against the principle 'random starts stay random, report the spread', and a test over 'several seeds' on v3 sector chains only repeats one start.
- Odd-Nf form of the same defect: the start's single gives 2Sz=±1 only, so a ground state at |2Sz|>=3 is reached only through rounding. n=6 Nf=5 U=2 B=1 on v3 sits at the 2Sz=-3 bottom, 3.3e-4 above ED, with no warning, on both trees.
- The python sector solve at n=4 Nf=4 U=1 B=0.5 ends 2.5e-4 above ED in 3 of 3 seeds. It warns, so this is in policy, but it is a deterministic convergence shortfall on a 4-site chain.

### 3. The METTS collapse-basis guard misses a symmetry whose charge is weighted per site. With basis_ops=("Sz",), a 4-site Ising chain with a three-spin Sx term freezes: <4Sz1Sz2> = 1.000 at stderr 0 against an exact -0.4621, and <H> = 0.25 at stderr 0 against an exact -0.3599. A Kondo-like Ising spin on a TFIM chain gives <2Sz0> = +-1 by seed against an exact 0

severity **MEDIUM** &middot; CONFIRMED &middot; lens `nh-metts-misc` &middot; id `metts-1` &middot; introduced by: older. The night tree (6541732e) prints byte-identical output for metts_miss.py, and its guard also accepts c5 in metts_oracle.py. Tonight's 7f997338 and 442be413 widened the uniform test to Z_m and do not cover charges weighted per site. No docs/audit_*.md or known_issue file lists this class.

**Status**: FIXED in `88218579`. `mettsvev._check_weighted` reads the label changes of the pieces of H and of the collapse as a lattice (`_Lattice`, exact Hermite form); a form that is not the identity is a U(1) or Z_m with weights per site that freezes the basis, and the guard refuses before any sampling, naming a witness character. The Ising impurity and the triples chain are refused on `"python"` and v3 through both calls; the default basis never reads H; 0.05 to 0.21 s on 100 sites. Pinned by `tests/test_audit_2026_12_06b_metts.py`.

**Where**: src/dmrgpy/vevtk/mettsvev.py:267-421 (_check_basis). The charge list holds only the sector charges and each basis name's uniform sum, and _shift_gcd:219-256 reduces every change to the scalar sum_k n_k

_check_basis tests only charges of the form Q = sum_k q_k, which means the chain's sector charges and each basis name summed uniformly over the sites. _shift_gcd reads each change of the labels as the scalar d = sum_k (change of n_k), so it can only find a U(1) or Z_m of that uniform sum. A symmetry whose charge is weighted per site is never tested, for example a product of 2Sz over a subset of sites, or a single-site Sz that H keeps. That symmetry commutes with the basis on every site, so the Markov chain stays in its sector. Take H = sum SzSz + 0.5 sum Sx_i Sx_i+1 Sx_i+2 on 4 sites. In the Sz basis it flips the triples {0,1,2} and {1,2,3}, which conserves the Z2 x Z2 generated by 4Sz1Sz2 and 8Sz0Sz2Sz3. That is 4 sectors, the same as the 4 connected components of the exact transition graph |<j|exp(-H/2)|i>| > 0 over Sz product states. The uniform label changes are +-1 and +-3, so gcd = 1 and the guard accepts. Second model: H = sum SzSz + 0.8 sum_{i>=1} Sx_i, a TFIM on sites 1..3 with an Ising-coupled spin at site 0. H conserves Sz0 alone, and the field changes the uniform sum by 1, so the guard accepts again. The default basis ("Sz","Sx") is safe because Sz and Sx commute with no nontrivial operator on a site. Only a basis of a single name, or of commuting names, is exposed.

**Expected**: ValueError from _check_basis before sampling, as for the uniform Z_m cases, or else thermal values. Exact ED at T=0.5: xxx3 <4Sz1Sz2> = -0.4621, <H> = -0.3599. isingimp <2Sz0> = 0.0000, <H> = -0.9983.

Repro:

```bash
<scratch>/d22run.sh hunt2 <scratch>/hunt2/nh-metts-misc/metts_miss.py   (python backend, T=0.5, nsamples=30, nwarmup=5, basis_ops=("Sz",); rows are [<obs>, stderr] and [<H>, stderr]). The guard verdict against the exact oracle is in metts_oracle.py in the same folder (case c5: guard=accept, components=4).
```

```python
import numpy as np, warnings, io, contextlib, time
from dmrgpy import spinchain
warnings.simplefilter("ignore")
T = 0.5
def model(kind, v):
    n = 4
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=v, maxm=16, nsweeps=4, cutoff=1e-12)
    if kind=="xxx3":
        h = sum(sc.Sz[i]*sc.Sz[i+1] for i in range(n-1)) + sum(0.5*sc.Sx[i]*sc.Sx[i+1]*sc.Sx[i+2] for i in range(n-2))
        obs = 4*sc.Sz[1]*sc.Sz[2]
    else: # transverse-field Ising chain on sites 1..3 with an Ising-coupled spin at site 0
        h = sum(sc.Sz[i]*sc.Sz[i+1] for i in range(n-1)) + sum(0.8*sc.Sx[i] for i in range(1,n))
        obs = 2*sc.Sz[0]
    sc.set_hamiltonian(h)
    return sc, h, obs
for kind in ["xxx3","isingimp"]:
    sc,h,obs = model(kind,"python")
    sc2,_,obs2 = model(kind,"python"); sc2.mode="ED"
    with contextlib.redirect_stdout(io.StringIO()):
        ex_o = sc2.vev(obs2, T=T).real; ex_h = sc2.vev(sc2.hamiltonian, T=T).real
    for seed in [1,2,3]:
        t=time.time()
        with contextlib.redirect_stdout(io.StringIO()):
            r = sc.metts_vev([obs, h], T, nsamples=30, nwarmup=5, basis_ops=("Sz",), seed=seed)
        print(kind, "seed",seed,"metts",np.round(np.real(r),4) if not isinstance(r,tuple) else r, "t=%.0f"%(time.time()-t), flush=True)
    print(kind, "exact <obs>=%.4f <H>=%.4f"%(ex_o,ex_h), flush=True)
```

Observed:

```
xxx3 seed 1 metts [[1.   0.  ]
 [0.25 0.  ]] t=2
xxx3 seed 2 metts [[1.   0.  ]
 [0.25 0.  ]] t=2
xxx3 seed 3 metts [[1.   0.  ]
 [0.25 0.  ]] t=2
xxx3 exact <obs>=-0.4621 <H>=-0.3599
isingimp seed 1 metts [[-1.      0.    ]
 [-1.0195  0.0273]] t=2
isingimp seed 2 metts [[ 1.      0.    ]
 [-0.9621  0.0366]] t=2
isingimp seed 3 metts [[ 1.      0.    ]
 [-0.9465  0.0226]] t=2
isingimp exact <obs>=-0.0000 <H>=-0.9983
(oracle: c5 Ising+XXX3  Sz  guard=accept  components=4   <-- MISMATCH)
```

**Reviewer (CONFIRMED)**: The METTS collapse-basis guard (mettsvev._check_basis with _shift_gcd) only tests the chain's sector charges and each basis name summed uniformly over the sites. So it accepts a single-name (or commuting-names) basis that commutes with a symmetry H keeps whose charge is weighted per site. Examples are a single-site Sz0, or the Z2 x Z2 generated by 4Sz1Sz2 and 8Sz0Sz2Sz3. The Markov chain then freezes in one sector and returns a stderr-0 average that is not thermal. This holds on both "python" and v3. Measured at T=0.5 on 4 sites with basis_ops=("Sz",). On Ising+0.5 SxSxSx (triples), <4Sz1Sz2> is +-1.000 at stderr 0 against an exact -0.4621, and <H> is 0.25, 0.75 or -0.75 by seed against an exact -0.3599, which is off by 0.39 to 1.11. On the Ising-coupled spin with a TFIM on sites 1..3, <2Sz0> is +-1 at stderr 0 by seed against an exact 0. <H> stays near the exact -0.998 there, because the two sectors are related by the global spin flip. The bug predates tonight: the 6541732e tree prints the same values. The default basis ("Sz","Sx") mixes correctly in both models. The guide (finite-temperature.md:180-182) promises that METTS "raises if the samples cannot leave one sector of a charge or a parity that H conserves", so this breaks a documented promise. It is not an intended limit.

I re-ran the repro on d22 against master 9ce6153e on both "python" and v3. I used 4 seeds, 40 samples and 6 sweeps, with ED as the reference and the default basis as a control. The freeze is not solver noise or an unconverged probe. Every ("Sz",) run has stderr exactly 0 on the conserved observable, and the seeds land in different sectors with values +-1. The default ("Sz","Sx") basis on the same chains gives values within 1 to 2 stderr of ED (xxx3: -0.53+-0.09, -0.58+-0.08, -0.38+-0.11, -0.48+-0.10 against -0.46; isingimp: 0.2+-0.11, 0.05+-0.11, -0.2+-0.11, 0.15+-0.11 against 0). So the reference and the setup are right. The symmetries are exact. For isingimp, the canonical form proves [H,2Sz0]=0 (is_zero True). For xxx3, each SxSxSx triple flips two of the sites in {1,2} and two of {0,2,3}, so 4Sz1Sz2 and 8Sz0Sz2Sz3 commute with H. The canonical form does not prove this (is_zero False), since the proof is one-sided, but the stderr-0 freeze confirms it. I looked for documentation that would make this intended. The docstring of _check_basis lists only uniform charges as tested. But the guide states the general promise to raise for any conserved charge or parity. thermal.md says "finds every Z_m that H keeps of a charge it breaks", meaning the tested charges only. docs/audit_2026_12_06_hole_hunt.md (finding metts-1, its leads and its ruled-out list), the earlier records and the known_issue files never mention charges weighted per site, staggered charges or single-site charges. The night tree (6541732e) gives the same frozen output, so tonight's commits 7f997338 and 442be413 did not cause this. They widened the uniform test and left this class out. So it is a pre-existing hole in a guard that was rewritten tonight, not a regression. Exposure needs a non-default basis made of commuting names. On isingimp, <H> is not discriminating, because the global flip relates the two sectors. On xxx3, <H> itself is wrong by up to 1.11, against an exact |<H>| of 0.36. I keep MEDIUM, the same class and exposure as the metts-1 finding of the same record. Pre-existing would also justify LOW.

Reviewer's run:

```
master 9ce6153e (d22run.sh hunt2 rev1.py):
xxx3 [H,Q] canonical zero: False
xxx3 exact <obs>=-0.4621 <H>=-0.3599
xxx3 python ('Sz',) seed 1 [[1.0, 0.0], [0.25, 0.0]] t=3
xxx3 python ('Sz',) seed 2 [[1.0, 0.0], [0.25, 0.0]] t=2
xxx3 python ('Sz',) seed 3 [[1.0, 0.0], [0.25, 0.0]] t=3
xxx3 python ('Sz',) seed 4 [[1.0, 0.0], [0.75, 0.0]] t=2
xxx3 python ('Sz', 'Sx') seed 1 [[-0.5311, 0.0913], [-0.4118, 0.0398]] t=3
xxx3 python ('Sz', 'Sx') seed 2 [[-0.5811, 0.0831], [-0.3618, 0.0508]] t=3
xxx3 3 ('Sz',) seed 1 [[1.0, 0.0], [0.75, 0.0]] t=1
xxx3 3 ('Sz',) seed 2 [[1.0, 0.0], [0.75, 0.0]] t=1
xxx3 3 ('Sz',) seed 3 [[-1.0, 0.0], [-0.75, 0.0]] t=1
xxx3 3 ('Sz',) seed 4 [[-1.0, 0.0], [-0.75, 0.0]] t=1
xxx3 3 ('Sz', 'Sx') seed 1 [[-0.3811, 0.1088], [-0.3417, 0.0522]] t=1
xxx3 3 ('Sz', 'Sx') seed 2 [[-0.4811, 0.0981], [-0.4015, 0.0379]] t=1
isingimp [H,Q] canonical zero: True
isingimp exact <obs>=-0.0000 <H>=-0.9983
isingimp python ('Sz',) seed 1 [[-1.0, 0.0], [-1.0464, 0.0252]] t=3
isingimp python ('Sz',) seed 2 [[1.0, 0.0], [-0.9883, 0.0288]] t=3
isingimp python ('Sz',) seed 3 [[1.0, 0.0], [-1.0046, 0.0243]] t=3
isingimp python ('Sz',) seed 4 [[1.0, 0.0], [-0.9592, 0.0185]] t=3
isingimp python ('Sz', 'Sx') seed 1 [[0.2, 0.1086], [-0.9874, 0.0582]] t=3
isingimp python ('Sz', 'Sx') seed 2 [[0.05, 0.1129], [-1.0475, 0.0453]] t=3
isingimp 3 ('Sz',) seed 1 [[1.0, 0.0], [-0.9197, 0.0242]] t=1
isingimp 3 ('Sz',) seed 2 [[-1.0, 0.0], [-1.04, 0.0196]] t=1
isingimp 3 ('Sz',) seed 3 [[-1.0, 0.0], [-1.0217, 0.0258]] t=1
isingimp 3 ('Sz',) seed 4 [[-1.0, 0.0], [-0.9847, 0.0195]] t=1
isingimp 3 ('Sz', 'Sx') seed 1 [[-0.2, 0.1086], [-0.9558, 0.0565]] t=1
isingimp 3 ('Sz', 'Sx') seed 2 [[0.15, 0.1107], [-1.0232, 0.0496]] t=1

night tree 6541732e (d22run.sh night rev_night.py, python, 20 samples):
xxx3 night seed 1 [[1.0, 0.0], [0.25, 0.0]]
xxx3 night seed 2 [[1.0, 0.0], [0.25, 0.0]]
isingimp night seed 1 [[-1.0, 0.0], [-1.0817, 0.0287]]
isingimp night seed 2 [[1.0, 0.0], [-0.9432, 0.0391]]
```

**Suggested fix** (hunter): In _shift_gcd, keep each matrix element's label change as a vector in Z^L (per-site n_k[a]-n_k[b] over the support) instead of its sum. Take the Smith normal form of the lattice these vectors span. A rank below L, or an invariant factor above 1, means H keeps a U(1) or Z_m with charge sum_k w_k n_k. Refuse when the basis commutes on every site with the matching local phases exp(2 pi i w_k n_k / m). Today's gcd is this test projected onto w = (1,...,1). For a single-name basis, a cheap and exact alternative on small supports is the connectivity of the label graph that the pieces generate.

Other defects the reviewer met:

- Lead, not probed: the isingimp case has a single-site charge (2Sz0) that the canonical form proves conserved (C.is_zero() True). Testing each one-site q_k as a charge, before any Smith-normal-form machinery, would catch the Kondo-like and partial-field cases cheaply. The product-of-sites Z2 (4Sz1Sz2) needs the vector-of-label-changes test.
- Doc mismatch: docs/guide/finite-temperature.md:180-182 promises a refusal for any conserved charge or parity, while .claude/rules/thermal.md and the _check_basis docstring scope the guard to uniform sums. One of the two should change with the fix.

### 4. CVMimag's leave-one-out certificate stays silent on curves 0.21 to 0.46 of the peak away from ED on an 8-site Heisenberg chain. At default es and delta, 0 of 6 runs warn.

severity **MEDIUM** &middot; NARROWED &middot; lens `resolvent-cvm` &middot; id `cvmimag-1` &middot; introduced by: ae9f3076 introduced the certificate and the guide claim 'the runs further off warn'. The error is older. On the night tree (6541732e) the same calls are 0.27 to 0.52 off, once 1.356, with no warning at all (repro_cvmimag_cert_old.py). This is not covered by the record's Left open entry, which is about 10 sites at delta=0.05, where the certificate does warn.

**Status**: FIXED in `15d43473` and `f99f30ca`, as a certificate. `CVMimag` also solves 20 points at 20 delta (`cvm.CHECK_HEIGHT`) and continues through both grids; the distance to the returned curve is `info["bias"]`, warned above 0.1 of the peak with the spread. Over 140 runs every curve more than 0.1 off ED warned (77 of 77), the 6-site delta=0.05 cases stayed silent, and 8 of 63 runs under 0.1 warned, all at 8 sites and delta=0.05. The returned curve does not change; the solves double. The height of the grid stays an author's pick. Pinned by `tests/test_audit_2026_12_06b_cvmimag.py`.

**Where**: src/dmrgpy/cvm.py, dynamical_correlator_analytic_continuation: the spread = median over points of max|loo - out| / peak, warned only above CONTINUATION_SPREAD = 0.1. The claim it contradicts is in docs/guide/correlator-methods.md (CVMimag item): 'the runs further off warn'.

The certificate measures how much the Pade fit changes when one of its 20 points is removed. That shows the variance of the fit. It cannot show the bias of the fit, and the bias is what dominates on 8 sites. With exact ED resolvent values substituted for the 20 inputs (monkeypatched cvm._continuation_inputs, p6_floor.py), the continuation is still 0.23 to 0.53 of the peak off. One such exact-input run was 0.499 off with spread 0.094 and no warning. So the inputs are not the cause; the continuation from Im z = 40 delta is biased and the spread does not see it. The test docstring calibrates the threshold on 6 sites only ('over 48 fresh chains every run above 0.1 of the peak warned'). On 6 sites the spread happens to track the error.

**Expected**: Either a curve within about 0.1 of the peak of the exact Lehmann density (mode='ED', submode='ED'), or the 'ill conditioned' RuntimeWarning, as the guide promises. The exact reference is the ED curve on the same es and delta. At 8 sites maxm=64 truncates nothing, and the inputs are converged to about 1e-12.

Repro:

```bash
d22run.sh hunt2 .../resolvent-cvm/repro_cvmimag_default.py   (wider sweep: d22run.sh hunt2 .../resolvent-cvm/repro_cvmimag_cert.py python|3; floor with exact inputs: .../resolvent-cvm/p6_floor.py)
```

```python
"""submode="CVMimag" at its default es and delta on an 8-site Heisenberg chain"""
import numpy as np, sys, warnings
from dmrgpy import spinchain
for version in ["python",3]:
  for n in [6,8]:
    line=[]
    for seed in range(3):
        sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
        h = 0
        for i in range(n-1): h = h + sc.Sx[i]*sc.Sx[i+1]+sc.Sy[i]*sc.Sy[i+1]+sc.Sz[i]*sc.Sz[i+1]
        sc.set_hamiltonian(h); sc.maxm, sc.nsweeps = 64, 12
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            es,y,rep = sc.get_dynamical_correlator(submode="CVMimag",name=(sc.Sz[0],sc.Sz[0]),info=True)
        warned = any("ill conditioned" in str(w.message) for w in wl)
        _,ye = sc.get_dynamical_correlator(mode="ED",submode="ED",name=(sc.Sz[0],sc.Sz[0]),es=es,delta=0.1)
        y,ye=np.asarray(y),np.asarray(ye)
        line.append("err %.3f spread %.3f warn %s"%(np.max(np.abs(y-ye))/np.max(np.abs(ye)),rep["spread"],"Y" if warned else "N"))
    print("v=%s n=%d es=[%g,%g] %d pts | "%(version,n,es[0],es[-1],len(es))+" | ".join(line))
```

Observed:

```
repro_cvmimag_default.py (Heisenberg, (Sz0,Sz0), default es=[0,5] 300 pts, delta=0.1, three fresh chains each):
v=python n=6 es=[0,5] 300 pts | err 0.023 spread 0.025 warn N | err 0.017 spread 0.026 warn N | err 0.020 spread 0.066 warn N
v=python n=8 es=[0,5] 300 pts | err 0.234 spread 0.034 warn N | err 0.249 spread 0.031 warn N | err 0.223 spread 0.062 warn N
v=3 n=6 es=[0,5] 300 pts | err 0.051 spread 0.129 warn Y | err 0.031 spread 0.029 warn N | err 0.025 spread 0.057 warn N
v=3 n=8 es=[0,5] 300 pts | err 0.240 spread 0.057 warn N | err 0.213 spread 0.047 warn N | err 0.259 spread 0.028 warn N

repro_cvmimag_cert.py (8 sites, H with 0.1*Sz0, three chains each):
v=python (Sz3,Sz3) es=0.5..1.5 d=0.05   | err 0.401 spread 0.030 warn N | err 0.404 spread 0.064 warn N | err 0.401 spread 0.047 warn N
v=python (Sz3,Sz5) es=0..4 d=0.1        | err 0.461 spread 0.066 warn N | err 0.447 spread 0.070 warn N | err 0.453 spread 0.144 warn Y
v=python (Sz0,Sz0) es=0..5 d=0.1        | err 0.428 spread 0.111 warn Y | err 0.414 spread 0.066 warn N | err 0.377 spread 0.024 warn N
v=3 (Sz3,Sz3) es=-3..8 d=0.1       | err 0.240 spread 0.033 warn N | err 0.227 spread 0.072 warn N | err 0.246 spread 0.018 warn N
v=3 (Sz3,Sz3) es=0.5..1.5 d=0.05   | err 0.401 spread 0.044 warn N | err 0.402 spread 0.040 warn N | err 0.403 spread 0.053 warn N
v=3 (Sz3,Sz5) es=0..4 d=0.1        | err 0.430 spread 0.077 warn N | err 0.452 spread 0.056 warn N | err 0.457 spread 0.123 warn Y
v=3 (Sz0,Sz0) es=0..5 d=0.1        | err 0.411 spread 0.060 warn N | err 0.412 spread 0.082 warn N | err 0.380 spread 0.011 warn N

p6_floor.py (exact ED inputs substituted):
SzSz narrow  inputs exact  err/peak 0.531 spread 0.629 warned True
SzSz off     inputs exact  err/peak 0.499 spread 0.094 warned False
SzSz wide    inputs exact  err/peak 0.264 spread 0.062 warned False
```

**Reviewer (NARROWED)**: At its default delta=0.1, submode="CVMimag" on 8-site chains returns curves 0.21 to 0.28 of the peak away from the exact Lehmann sum, and the leave-one-out certificate stays silent in most runs. Heisenberg (Sz0,Sz0) at default es: 7 of 8 runs silent ("python" and v3). Interacting fermion chain (C1,Cdag1): 3 of 6 runs silent at 0.27 to 0.28 off. The error is a bias of the continuation from the grid at Im z = 40 delta = 4, and the median leave-one-out spread cannot see it. With exact, noise-free resolvent values substituted for the 20 inputs, the 8-site Heisenberg curve is still 0.16 of the peak off with spread 0.055 and no warning. The same grid at 20 delta gives 0.013. This contradicts the guide ("the runs further off warn") and ROADMAP ("noise limited at larger delta"). At delta=0.05 on 8 sites the error is 0.05 to 0.15 and the certificate warns on the larger ones, so the hole is at the default delta and larger. The error itself predates tonight; what is new tonight is the certificate and the guide's claim about it.

I re-ran the default repro with my own dense Lehmann sum as the reference (r1.py). My reference agrees with mode="ED" submode="ED" to 4e-14 of the peak. E0 agrees with ED to 1e-14. The sweeps' last relative change is about 3e-15, and maxm=64 truncates nothing at 8 sites, so the inputs are converged. Result at n=8 with default es=[0,5] (300 points) and delta=0.1: the error is 0.220/0.284/0.247/0.229 on "python" and 0.206/0.211/0.227/0.210 on v3, over 4 seeds each. Only one of the 8 runs warned (v3, spread 0.108). The weight is exact (0.237). The error is smoothing: the main peak comes out 0.23 against an exact 0.30, and the L1 error is 0.11 to 0.15. At n=6 the error is 0.015 to 0.039, so the 6-site calibration of the test holds there.

Floor with exact inputs (r2.py). With noise-free inputs the 8-site curve is 0.167 off with spread 0.060. Through the library call with the inputs monkeypatched it is 0.162 off with spread 0.055 and no warning. At 30 points it is still 0.152 off, and at a grid height of 20 delta it is 0.013. So the cause is the 40 delta grid, not the inputs and not noise, and leave-one-out cannot detect a bias that 19 and 20 points share.

Second model (r3.py): the 8-site interacting fermion chain (C1,Cdag1) at delta=0.1 is 0.239 to 0.280 off over 6 runs on "python" and v3, and 3 of the 6 are silent.

What narrows: the candidate's "0 of 6 runs warn" is sample-specific, and I saw 1 of 8 and 3 of 6 warn. I did not re-run the candidate's 0.38 to 0.46 numbers (H+0.1 Sz0 with other pairs), so the size I confirm is 0.21 to 0.28. At delta=0.05 on 8 sites (r3.py) the error is 0.054 to 0.147, and the runs above about 0.1 warn. The hole is therefore tied to the default delta=0.1, where the grid sits at Im z = 4.

Refutation attempts:
- Documented? Partly. The padetk docstring says a continuation from far above the axis "loses its sharp features". But the guide promises that "the runs further off warn", and ROADMAP calls larger delta "noise limited". Neither holds here, because the error is a bias.
- Already listed? The Left open entry of the audit record is 10 sites at delta=0.05 "which its certificate now warns about". The record's reviewer calls delta=0.1 "noise limited" on 6 sites. None of this covers 8 sites at the default delta.
- An artifact of the probe? No: the reference is checked two ways, the inputs are converged, and the result holds over several seeds on two backends and two models.

I did not run the night tree myself.

Reviewer's run:

```
r1.py (hunt2, Heisenberg Sz0Sz0, default es/delta, own Lehmann reference):
v=python n=6 seed 0 | err 0.018 at w=1.54 (y 0.111 ref 0.105 peak 0.360) L1/|ref|1 0.008 weight 0.237/0.237 | ED-route vs mine 1.5e-14 | e0-E0 -4.0e-15 | spread 0.026 warn N | maxchange 2.3e-15
v=python n=6 seed 3 | err 0.036 ... spread 0.103 warn Y
v=python n=8 seed 0 | err 0.220 at w=1.27 (y 0.145 ref 0.212 peak 0.304) L1/|ref|1 0.125 weight 0.237/0.237 | ED-route vs mine 3.7e-14 | e0-E0 8.0e-15 | spread 0.031 warn N | maxchange 4.8e-15
v=python n=8 seed 1 | err 0.284 at w=0.87 (y 0.218 ref 0.304 peak 0.304) L1/|ref|1 0.147 | spread 0.085 warn N
v=python n=8 seed 2 | err 0.247 at w=0.87 (y 0.229 ref 0.304) | spread 0.016 warn N
v=python n=8 seed 3 | err 0.229 at w=0.87 (y 0.235 ref 0.304) | spread 0.054 warn N
v=3 n=6 seeds 0-3 | err 0.024 0.015 0.029 0.032 | spread 0.059 0.016 0.062 0.080 | warn N N N N
v=3 n=8 seed 0 | err 0.206 at w=0.89 (y 0.236 ref 0.298) | spread 0.108 warn Y
v=3 n=8 seed 1 | err 0.211 | spread 0.074 warn N
v=3 n=8 seed 2 | err 0.227 | spread 0.055 warn N
v=3 n=8 seed 3 | err 0.210 | spread 0.062 warn N

r2.py (exact noise-free inputs, Heisenberg Sz0Sz0, es=[0,5], delta=0.1):
n=6 poles with weight>1e-3: 10 | N=20 h=40: err 0.020 spread 0.003 | N=30 h=40: err 0.025 spread 0.001 | N=20 h=20: err 0.003 spread 0.002 | N=20 h=10: err 0.000 spread 0.000 |
   library, exact inputs: err 0.020 spread 0.005 warned False
n=8 poles with weight>1e-3: 10 | N=20 h=40: err 0.167 spread 0.060 | N=30 h=40: err 0.152 spread 0.032 | N=20 h=20: err 0.013 spread 0.003 | N=20 h=10: err 0.332 spread 0.334 |
   library, exact inputs: err 0.162 spread 0.055 warned False
n=10 poles with weight>1e-3: 14 | N=20 h=40: err 0.262 spread 0.029 | N=30 h=40: err 0.279 spread 0.030 | N=20 h=20: err 0.038 spread 0.044 | N=20 h=10: err 0.031 spread 0.017 |
   library, exact inputs: err 0.210 spread 0.146 warned True

r3.py (8 sites, three fresh chains each):
heis d=0.05 v=python n=8 | err 0.054 spread 0.134 warn Y | err 0.067 spread 0.068 warn N | err 0.054 spread 0.161 warn Y
heis d=0.05 v=3 n=8 | err 0.058 spread 0.037 warn N | err 0.147 spread 0.133 warn Y | err 0.056 spread 0.103 warn Y
ferm d=0.1 v=python n=8 | err 0.276 spread 0.031 warn N | err 0.258 spread 0.111 warn Y | err 0.271 spread 0.095 warn N
ferm d=0.1 v=3 n=8 | err 0.280 spread 0.123 warn Y | err 0.239 spread 0.147 warn Y | err 0.276 spread 0.077 warn N
```

**Suggested fix** (hunter): Make the certificate see bias as well as variance. Solve 2 or 3 frequencies directly at w + i*delta with the CVM_explicit sweeps, for example at the maximum of the returned curve and at its largest slope, and warn when the curve differs from them by more than 0.1 of the peak. Otherwise, correct the guide and the test docstring to say the spread is calibrated on 6 sites only.

Other defects the reviewer met:

- ROADMAP.md line 125 and the record's reviewer call CVMimag 'noise limited at larger delta'. With exact noise-free inputs the 8-site Heisenberg curve is still 0.16 of the peak off at delta=0.1, so the limit is the bias of the 40 delta grid, not noise. Same root as this finding; a documentation correction.
- The guide line 'on a 10-site Heisenberg chain ... every call warns' is for delta=0.05. At the default delta=0.1, my hand-made leave-one-out on exact inputs at 10 sites gave err 0.262 with spread 0.029, which would be silent. The library call with exact inputs gave err 0.210 with spread 0.146 and warned. The two disagree, so this is a lead only (single run).

### 5. The finite-T ED readers now refuse n= at or above the dimension of the space: vev(op, T=0.5, mode="ED", n=20) on 4 spins (dim 16) and get_correlation_matrix(T=0.5, n=20) raise ValueError. At 6541732e both returned the exact Boltzmann sum (-0.0789251613, equal to n=16 and to dense numpy)

severity **LOW** &middot; CONFIRMED &middot; lens `ed-paths` &middot; id `small-1` &middot; introduced by: cc36b029 (Raise when ED is asked for more states than its space holds)

**Status**: FIXED in `c58d7665`. The finite-T ED sums (`thermal_vev_ex`, `get_correlation_matrix_finiteT`) take n= as a cap again: above the space or the sector it is the whole sum. Pinned by `tests/test_audit_2026_12_06b_small.py`.

**Where**: src/dmrgpy/vevtk/thermalvev.py thermal_vev_ex (n_used = n_requested, then MB.get_excited_states(**kwargs)); src/dmrgpy/entropytk/correlationentropy.py get_correlation_matrix_finiteT (n_used = n, then get_excited_states(mode="ED", n=n_used)); the new refusal is EDchain._check_states_fit in src/dmrgpy/edtk/edchain.py

In both thermal sums n= is a cap on how many eigenstates are summed. Each caller already handles n >= dim as "no truncation": truncated = n_used < dim. Commit cc36b029 made the ED get_excited_states raise when n > dim. It added a clamp to the callers that grow n (dcex.get_cached_excited_states clamps n to the dimension, and so do gs_degeneracy_simple, get_gs_manifold and ysr._ed_ground_level), but not to these two thermal callers. A valid request for the full sum, for instance n set to the full-space dimension on a chain in a sector, now raises. Before, it returned the exact answer.

**Expected**: The exact Boltzmann sum, -0.0789251613: the same as n=None and n=16, and the same as the dense-numpy value printed by the script. For the correlation matrix the trace is 1.9458434077, as with n=None.

Repro:

```bash
<scratch>/d22run.sh hunt2 <scratch>/hunt2/ed-paths/p4_thermal_cap.py   (and the same with night)
```

```python
import numpy as np
import warnings; warnings.simplefilter("ignore")
from dmrgpy import spinchain, fermionchain
def P(tag,f):
    try: r=f()
    except Exception as ex: r="ERR %s: %s"%(type(ex).__name__,str(ex)[:150])
    if isinstance(r,(complex,float,np.floating,np.complexfloating)): r="%.10f"%np.real(r)
    print(tag,r)
# 4 spins, dim 16
sc=spinchain.Spin_Chain([2]*4); sc.mode="ED"; h=0
for i in range(3): h=h+sc.Sx[i]*sc.Sx[i+1]+sc.Sy[i]*sc.Sy[i+1]+sc.Sz[i]*sc.Sz[i+1]
h=h+0.3*sc.Sz[0]; sc.set_hamiltonian(h)
Sz=sum(sc.Sz)
# exact Boltzmann sum by dense numpy
H=np.array(sc.get_ED_obj().get_hamiltonian().todense()); O=np.array(sc.get_ED_obj().get_operator(Sz).todense())
e,v=np.linalg.eigh(H); p=np.exp(-(e-e[0])/0.5); p/=p.sum()
print("exact %.10f"%np.real(np.sum(p*np.einsum("ik,ij,jk->k",v.conj(),O,v))))
P("vev T=0.5 n=None",lambda: sc.vev(Sz,T=0.5,mode="ED"))
P("vev T=0.5 n=16",lambda: sc.vev(Sz,T=0.5,mode="ED",n=16))
P("vev T=0.5 n=20",lambda: sc.vev(Sz,T=0.5,mode="ED",n=20))
# fermions, correlation matrix at T>0
fc=fermionchain.Fermionic_Chain(4); fc.mode="ED"; h=0
for i in range(3): h=h+fc.Cdag[i]*fc.C[i+1]
h=h+h.get_dagger()+0.2*fc.N[0]; fc.set_hamiltonian(h)
P("cm T=0.5 n=None trace",lambda: np.trace(fc.get_correlation_matrix(T=0.5)))
P("cm T=0.5 n=20 trace",lambda: np.trace(fc.get_correlation_matrix(T=0.5,n=20)))
# ED state on a v3 chain through readers other than vev
sc=spinchain.Spin_Chain([2]*4); sc.setup_cpp(version=3); sc.set_hamiltonian(h if False else sum(sc.Sx[i]*sc.Sx[i+1]+sc.Sz[i]*sc.Sz[i+1] for i in range(3))+0.3*sc.Sz[0])
g=sc.get_gs(mode="ED")
P("v3 vev(wf=ED)",lambda: sc.vev(sc.Sz[0],wf=g))
P("v3 get_magnetization(wf=ED)",lambda: sc.get_magnetization(wf=g)[2][0])
P("v3 gs_energy_fluctuation(wf=ED)",lambda: sc.gs_energy_fluctuation(wf=g))
```

Observed:

```
master (hunt2):
exact -0.0789251613
vev T=0.5 n=None -0.0789251613
vev T=0.5 n=16 -0.0789251613
vev T=0.5 n=20 ERR ValueError: get_excited_states: asked for 20 states, but the space of this chain (conserved sector none (the full space)) has dimension 16
cm T=0.5 n=None trace 1.9458434077
cm T=0.5 n=20 trace ERR ValueError: get_excited_states: asked for 20 states, but the space of this chain (conserved sector none (the full space)) has dimension 16
night (6541732e):
exact -0.0789251613
vev T=0.5 n=None -0.0789251613
vev T=0.5 n=16 -0.0789251613
vev T=0.5 n=20 -0.0789251613
cm T=0.5 n=None trace 1.9458434077
cm T=0.5 n=20 trace 1.9458434077
(The same refusal on 6 spins, dim 64, n=100, in p2b_sequences.py: master "g.T_n100 ERR ValueError ...", night "g.T_n100 -0.4795010166", equal to n=64.)
```

**Reviewer (CONFIRMED)**: Since cc36b029 the two finite-T ED Boltzmann sums raise ValueError when n= is above the dimension of the ED space (the sector, if one is set), where at 6541732e they returned the exact sum. The two sums are vev(op, T>0, mode="ED", n=...) through thermalvev.thermal_vev_ex, and get_correlation_matrix(T>0, n=...) through correlationentropy.get_correlation_matrix_finiteT. In both sums n= is a cap on how many eigenstates are summed, and both callers already read n >= dim as "no truncation" (truncated = n_used < dim). The failure is loud, not a silent wrong number: a valid request is refused. It belongs to the in-scope class "a guard that refuses a valid input", at LOW severity.

I re-ran the candidate's repro on both trees and got the same numbers. On 4 spins (dim 16), vev T=0.5 with n=20 and the correlation matrix with n=20 raise on master, and on 6541732e they return -0.0789251613 and trace 1.9458434077. Those values equal n=None, n=16 and dense numpy. I also checked the sector case the candidate points to. On 6 spins with Sz=0 (sector dim 20), vev(Sz_0, T=0.7, mode="ED", n=64) raises on master, and on 6541732e it gives -0.0943539830, the same as n=None and n=20. So asking for the full-space dimension on a chain in a sector is refused.

I tried to refute it in three ways.
(1) Documented? docs/numerical_changes.md lists the new ValueError only for ED get_excited/get_excited_states, the cut of the eigenstate list itself. It says nothing about vev(T>0) or the thermal correlation matrix. The audit record's edstate lead is about get_excited_states too. The docstring of get_correlation_matrix_finiteT says n "controls how many eigenstates are summed over". Its RuntimeError tells the user to "pass a larger n=", so n is a cap, not a request for exactly n states.
(2) Intended? The commit added a clamp to every caller where n above the dimension means "the whole spectrum". dcex says so in its own comment: "nex above the dimension of the space is the whole spectrum, the exact answer". The same reasoning holds for the two thermal sums, and they were missed.
(3) A probe artifact? No. Both paths are ED, deterministic and exact, there is no random start, and the old value equals dense numpy to 1e-10.

What keeps the severity LOW: the failure is a ValueError whose message names the dimension and the sector, so no wrong number reaches the user. The input that triggers it (n above the dim) is an unusual call, because the default n=None already sums the full space whenever dim <= maxsize. The thermal readers are ED-only, and DMRG vev raises at T>0 anyway, so no other route is affected. The fix is n_used = min(n, dim) in both callers, as dcex.get_cached_excited_states does.

Reviewer's run:

```
master (d22run.sh hunt2, r1.py = copy of p4_thermal_cap.py):
exact -0.0789251613
vev T=0.5 n=None -0.0789251613
vev T=0.5 n=16 -0.0789251613
vev T=0.5 n=20 ERR ValueError: get_excited_states: asked for 20 states, but the space of this chain (conserved sector none (the full space)) has dimension 16
cm T=0.5 n=None trace 1.9458434077
cm T=0.5 n=20 trace ERR ValueError: get_excited_states: asked for 20 states, but the space of this chain (conserved sector none (the full space)) has dimension 16
night (6541732e):
exact -0.0789251613
vev T=0.5 n=None -0.0789251613
vev T=0.5 n=16 -0.0789251613
vev T=0.5 n=20 -0.0789251613
cm T=0.5 n=None trace 1.9458434077
cm T=0.5 n=20 trace 1.9458434077
r2.py (6 spins, sector Sz=0, dim 20, T=0.7), master:
sector Sz=0 n= None -0.0943539830
sector Sz=0 n= 20 -0.0943539830
sector Sz=0 n= 64 ERR ValueError get_excited_states: asked for 64 states, but the space of this chain (conserved sector {'Sz': 0}) has dimension 20
night:
sector Sz=0 n= None -0.0943539830
sector Sz=0 n= 20 -0.0943539830
sector Sz=0 n= 64 -0.0943539830
```

**Suggested fix** (hunter): In thermal_vev_ex and get_correlation_matrix_finiteT, take n_used = min(n, dim) before calling get_excited_states, as dcex.get_cached_excited_states does. truncated = n_used < dim already gives the right meaning. Alternatively, raise on purpose with a message that n is a cap, but the old answer was exact.

Other defects the reviewer met:

- Ruled out: SECTOR (sectordc._sector_states) passes nex to get_excited_states, but _cap_nex already clips it to the target-sector dimension, and SECTOR has no ED fallback, so cc36b029 does not affect it.
- Lead, not probed: effectivehamiltonian.get_manifold calls get_excited_states(n=n+1) inside a bare except. With n = dim on ED it now takes the warning branch, where before it got dim states back with no word. This looks like an improvement, but the bare except also swallows any other error of the first solve.
- Seen in the repro's extra lines, outside this candidate: on master, get_magnetization(wf=<ED state>) and gs_energy_fluctuation(wf=<ED state>) on a v3 chain still raise AttributeError 'State' object has no attribute 'cpp_handle'. Only vev(wf=) was moved to the ED value (it gives -0.3096859976 on master and raised on night). This may already be covered by the 2026-12-06 edstate cluster.

### 6. get_magnetization, get_correlator and get_density on v3 (and python) return NaN for a zero wf= state, where vev() now raises ValueError: the sweep route skips the unit_copy check that 8f54d199 added to multi_vev

severity **LOW** &middot; NARROWED &middot; lens `v3-export-sweep` &middot; id `small-2` &middot; introduced by: 8f54d199 (refusal added in multi_vev only) together with 2b0d2135 (v3 profiles now bypass multi_vev); not a regression against 6541732e, where v3 also returned NaN, but the new check does not cover the new route

**Status**: FIXED in `c58d7665`. `correlator.sweep_vevs` raises ValueError on a state of zero norm, as `groundstate.unit_copy` does, on v3 and `"python"`. Pinned by `tests/test_audit_2026_12_06b_small.py`.

**Where**: src/dmrgpy/correlator.py _route (wf taken from kwargs as is, wf.cpp_handle) and sweep_vevs (divides by session.overlap(wf,wf).real); src/dmrgpy/v3sweep.py V3Sweep.overlap

Tonight 8f54d199 made vev.multi_vev read an explicit wf= as groundstate.unit_copy(wf), so a zero state raises ValueError on every backend (record 2026-12-06, edstate-1, CLAUDE.md rule 'An explicit state is read as its ray'). 2b0d2135 then routed the v3 profile and pair callers through correlator.sweep_vevs, which takes wf.cpp_handle directly and normalizes by <wf|wf>; with norm 0 it divides 0 by 0 and returns NaN with no error. The python sweep route has the same gap. The same _route also skips the ED-state dispatch of cb3266c9: vev(op, wf=ED_state) now answers by ED, but get_magnetization(wf=ED_state) and get_correlator(..., wf=ED_state) raise AttributeError 'State' object has no attribute 'cpp_handle' (loud, and they raised on the night tree too).

**Expected**: ValueError 'the state given has norm^2 = 0.0, so it names no state', as sc.vev(sc.Sz[0], wf=0*gs) raises on the same tree; for an ED state, the ED values (Sz profile 0.054464, -0.044502, 0.07703; SS(0,1) -0.63037, SS(2,3) -0.585974).

Repro:

```bash
d22run.sh hunt2 p4_wf.py 3 ; d22run.sh hunt2 p4_wf.py python ; d22run.sh night p4_wf.py 3
```

```python
import numpy as np, os, sys
from dmrgpy import spinchain, correlator
os.chdir(os.environ.get("TMPDIR", "/tmp"))
version = sys.argv[1] if len(sys.argv) > 1 else "3"
version = int(version) if version.isdigit() else version

def chain():
    sc = spinchain.Spin_Chain(["S=1/2"]*6, itensor_version=version)
    h = sum(sc.SS(i, i+1) for i in range(5)) + 0.3*sc.Sx[0] + 0.2*sc.Sz[5]
    sc.maxm = 100; sc.nsweeps = 20
    sc.set_hamiltonian(h)
    sc.gs_energy()
    return sc

def show(tag, f):
    try:
        r = f()
        print(tag, "->", np.round(np.atleast_1d(np.asarray(r, dtype=complex))[:3], 6) if r is not None else None)
    except Exception as e:
        print(tag, "-> raised", type(e).__name__, str(e)[:100])

sc = chain()
gs = sc.get_gs()
z = 0.0*gs
show("vev(Sz0, wf=0*gs)", lambda: sc.vev(sc.Sz[0], wf=z))
show("sweep_vevs(Sz, wf=0*gs)", lambda: correlator.sweep_vevs(sc, sc.Sz, wf=z))
show("get_magnetization(wf=0*gs)[2]", lambda: sc.get_magnetization(wf=z)[2])
show("get_correlator SS (wf=0*gs)", lambda: correlator.get_correlator(sc, pairs=[(0, 1), (2, 3)], name="SS", wf=z))
# an ED state on a DMRG chain
eds = sc.get_gs(mode="ED")
show("vev(Sz0, wf=ED state)", lambda: sc.vev(sc.Sz[0], wf=eds))
show("get_magnetization(wf=ED state)[2]", lambda: sc.get_magnetization(wf=eds)[2])
show("get_correlator SS (wf=ED state)", lambda: correlator.get_correlator(sc, pairs=[(0, 1), (2, 3)], name="SS", wf=eds))
show("reference ED SS", lambda: [sc.vev(sc.SS(0, 1), mode="ED"), sc.vev(sc.SS(2, 3), mode="ED")])
show("reference ED Sz", lambda: [sc.vev(sc.Sz[i], mode="ED") for i in range(3)])
```

Observed:

```
hunt2, v3:
vev(Sz0, wf=0*gs) -> raised ValueError the state given has norm^2 = 0.0, so it names no state: a set or start state is taken as the ray x/|
sweep_vevs(Sz, wf=0*gs) -> [nan+nanj nan+nanj nan+nanj]
get_magnetization(wf=0*gs)[2] -> [nan+0.j nan+0.j nan+0.j]
get_correlator SS (wf=0*gs) -> [nan+nanj nan+nanj]
vev(Sz0, wf=ED state) -> [0.054464+0.j]
get_magnetization(wf=ED state)[2] -> raised AttributeError 'State' object has no attribute 'cpp_handle'
get_correlator SS (wf=ED state) -> raised AttributeError 'State' object has no attribute 'cpp_handle'
(hunt2 python: the same lines)
night, v3:
vev(Sz0, wf=0*gs) -> [nan+0.j]
sweep_vevs(Sz, wf=0*gs) -> None
get_magnetization(wf=0*gs)[2] -> [nan+0.j nan+0.j nan+0.j]
```

**Reviewer (NARROWED)**: On master 9ce6153e, an explicitly zero wf= passed to the one-sweep profile and pair readers on v3 and "python" returns NaN, with only a numpy RuntimeWarning ("invalid value encountered in scalar divide" at correlator.py:129/132) and no ValueError. The readers are get_magnetization, get_density, get_correlator and correlator.sweep_vevs, and through the same function also the boson density and the Kondo cloud. On the same tree, vev() and gs_energy_fluctuation() raise ValueError for that state through groundstate.unit_copy. This contradicts the documented rule "a zero state raises ValueError everywhere" (.claude/rules/session.md, the docs/numerical_changes.md entry, the edstate-1 Status line). The cause is correlator._route: it takes wf.cpp_handle as given, and sweep_vevs then divides by session.overlap(wf,wf)=0. A nonzero state that is not of unit norm is handled correctly (2*gs gives the gs density exactly). So only an exactly zero or non-finite state is affected. This is not a regression against 6541732e: there v3 get_magnetization and get_correlator also gave NaN, and the "python" sweep gave NaN. The ED-state half of the candidate is struck. get_magnetization(wf=ED state) and get_correlator(wf=ED state) raise AttributeError, which is loud, and they raised identically at 6541732e. It extends the lead the record already lists ("sc.vev(h, wf=ed_state) on a DMRG chain raises AttributeError"). Severity LOW.

I re-ran the hunter's p4_wf.py myself on d22, for hunt2 v3, hunt2 python, night v3 and night python. Every line of the hunter's output reproduces. I added a probe of a 6-site spinless fermion chain. There get_density(wf=0*gs) gives [nan nan nan] on v3 and on "python". vev(N0, wf=0) raises ValueError. get_density(wf=2*gs) equals get_density() to 6 digits, so normalization of a nonzero state is right and the gap is the zero (or NaN) state only.

I tried to refute the claim and could not. The behaviour is not intended, since the documentation says the opposite. The edstate-1 Status line says "a zero state raises ValueError on ED, v3 and python". session.md says "a zero state raises ValueError everywhere". The ledger entry names get_magnetization(wf=x) among the readers covered. The finding's suggested regression test even listed get_magnetization(wf=) together with the zero-state case. The test that pins it, test_zero_state_raises_value_error_on_every_backend, checks only vev and gs_energy_fluctuation, which is why the gap survived. It is not a probe artifact: the state is exactly 0*gs, so its norm is exactly 0 and the result is deterministic, with no solver noise involved.

Three things narrow the claim. First, NaN is not a plausible number, and numpy prints a RuntimeWarning, so the result is not fully silent. Second, it is not a regression against 6541732e. Third, the ED-state AttributeError half is loud, pre-existing, and an extension of a lead the record already lists, so it falls outside the scope of the hunt. What survives is an inconsistency: one input gets a NaN on one route and a ValueError on another, against a documented rule. The fix is small: pass wf through groundstate.unit_copy in correlator._route, or check its norm there.

Reviewer's run:

```
== hunt2 3
<d22-master>/src/dmrgpy/correlator.py:129: RuntimeWarning: invalid value encountered in scalar divide
  total += c*one[(p, s)]/norm
<d22-master>/src/dmrgpy/correlator.py:132: RuntimeWarning: invalid value encountered in scalar divide
  total += c*two[(p, q, i, j)]/norm
vev(Sz0, wf=0*gs) -> raised ValueError the state given has norm^2 = 0.0, so it names no state: a set or start state is taken as the ray x/|
sweep_vevs(Sz, wf=0*gs) -> [nan+nanj nan+nanj nan+nanj]
get_magnetization(wf=0*gs)[2] -> [nan+0.j nan+0.j nan+0.j]
get_correlator SS (wf=0*gs) -> [nan+nanj nan+nanj]
vev(Sz0, wf=ED state) -> [0.054464+0.j]
get_magnetization(wf=ED state)[2] -> raised AttributeError 'State' object has no attribute 'cpp_handle'
get_correlator SS (wf=ED state) -> raised AttributeError 'State' object has no attribute 'cpp_handle'
reference ED SS -> [-0.63037 +0.j -0.585974+0.j]
reference ED Sz -> [ 0.054464+0.j -0.044502+0.j  0.07703 +0.j]
== hunt2 python
(same lines as hunt2 3)
== night 3
vev(Sz0, wf=0*gs) -> [nan+0.j]
sweep_vevs(Sz, wf=0*gs) -> None
get_magnetization(wf=0*gs)[2] -> [nan+0.j nan+0.j nan+0.j]
get_correlator SS (wf=0*gs) -> [nan+0.j nan+0.j]
vev(Sz0, wf=ED state) -> raised AttributeError 'State' object has no attribute 'cpp_handle'
get_magnetization(wf=ED state)[2] -> raised AttributeError 'State' object has no attribute 'cpp_handle'
get_correlator SS (wf=ED state) -> raised AttributeError 'State' object has no attribute 'cpp_handle'
== night python
vev(Sz0, wf=0*gs) -> raised ZeroDivisionError float division by zero
sweep_vevs(Sz, wf=0*gs) -> [nan+nanj nan+nanj nan+nanj]
get_magnetization(wf=0*gs)[2] -> [nan+0.j nan+0.j nan+0.j]
get_correlator SS (wf=0*gs) -> [nan+nanj nan+nanj]
vev(Sz0, wf=ED state) -> raised AttributeError 'State' object has no attribute 'cpp_handle'
get_magnetization(wf=ED state)[2] -> raised AttributeError ...
get_correlator SS (wf=ED state) -> raised AttributeError ...
--- r_dens.py (6-site spinless fermions), hunt2 3 and hunt2 python identical:
vev(N0, wf=0) -> raised ValueError the state given has norm^2 = 0.0, so it names no state: a set or start
get_density(wf=0) -> [nan nan nan]
get_density(wf=2gs) -> [0.399526 0.554606 0.488184]
get_density(gs) -> [0.399526 0.554606 0.488184]
```

**Suggested fix** (hunter): In correlator._route, when wf= is given: return None for an edtk State (so the caller's per-term vev reads it by ED), and pass any other state through groundstate.unit_copy (or check its norm) before taking cpp_handle, so a zero state raises the same ValueError as vev().

Other defects the reviewer met:

- tests/test_audit_2026_12_06_edstate.py::test_zero_state_raises_value_error_on_every_backend checks only vev and gs_energy_fluctuation, not get_magnetization, get_density or get_correlator, although the edstate-1 suggested regression test named get_magnetization(wf=) with the zero-state case: a test gap that let this route through.

### 7. On the real route, dmrg_method="CBE" silently drops the imaginary part of its bond-expansion directions (up to 4.1% of |Bt|^2), issues 5 to 59 ComplexWarnings per solve and gains no speed; the converged energy does not move

severity **LOW** &middot; NARROWED &middot; lens `realarith-task` &middot; id `small-3` &middot; introduced by: eb2078dd (Sweep a real Hamiltonian in float64 on python). It turned real_arithmetic on around _gs_sweeps, which includes the CBE branch. At 6541732e every array was complex128 and the cast was a no-op.

**Status**: FIXED in `c58d7665`. CBE concatenates its expansion in the promoted dtype (`xp.result_type`), so no imaginary part is dropped and no ComplexWarning is raised. Pinned by `tests/test_audit_2026_12_06b_small.py`.

**Where**: src/dmrgpy/pyitensor/cbe.py:367 (expand_bond_right: Bex = xp.concatenate([B, Bt.astype(B.dtype)], axis=0)) and cbe.py:402 (expand_bond_left: Aex = xp.concatenate([A, At.astype(A.dtype)], axis=2)), reached from Chain._gs_sweeps inside backend.real_arithmetic() since eb2078dd

Chain.gs_energy now runs CBE inside real_arithmetic() from a float64 random start. cbe._split builds S with astype(complex) (cbe.py:293), and the zero stores at 184/218/229/237 are complex, so the expansion isometry Bt/At comes out complex128. The neighbour B/A that has not been touched yet is still float64. The expansion is cast to that neighbour's dtype, which is the pattern the rules forbid ("never a dtype taken from one input"), so NumPy drops the imaginary part. That part is genuinely nonzero, because the SVD of a real-valued complex matrix returns its singular vectors with arbitrary phases and as mixtures inside degenerate subspaces. Each expansion direction is therefore scaled by cos(theta), or lost altogether when it is purely imaginary, and is no longer an isometry. The sweep still converges, because the expanded tensor becomes the centre and is re-solved. The sweep also leaves float64 at the first expansion, so the stated 2x speedup does not reach CBE.

**Expected**: The expansion keeps its directions whole, with no ComplexWarning and the same expansion as the complex route. Two fixes do this: concatenate with a promoted dtype (xp.result_type, or backend.zeros_for), or keep _split real under real_arithmetic(). The old tree 6541732e gives 0 warnings on the same solve.

Repro:

```bash
d22run.sh hunt2 p11_cbe_imag.py ; d22run.sh hunt2 p5_cbe.py ; d22run.sh night p5_cbe.py ; d22run.sh hunt2 p5b_cbe_where.py ; d22run.sh hunt2 p12_cbe_effect.py ; d22run.sh hunt2 p5c_cbe_time.py (all in the same scratchpad folder)
```

```python
import numpy as np, warnings
from dmrgpy import spinchain
from dmrgpy.pyitensor import cbe
rec = []
oR, oL = cbe.expand_right_isometry, cbe.expand_left_isometry
def wR(L, Wl, Wr, R, C, B, *a, **k):
    Bt = oR(L, Wl, Wr, R, C, B, *a, **k)
    if not np.iscomplexobj(B) and np.iscomplexobj(Bt): rec.append(float(np.max(np.abs(Bt.imag), initial=0.)))
    return Bt
def wL(L, Wl, Wr, R, A, C, *a, **k):
    At = oL(L, Wl, Wr, R, A, C, *a, **k)
    if not np.iscomplexobj(A) and np.iscomplexobj(At): rec.append(float(np.max(np.abs(At.imag), initial=0.)))
    return At
cbe.expand_right_isometry, cbe.expand_left_isometry = wR, wL
warnings.simplefilter("ignore")
for n in (12, 30):
    rec.clear()
    sc = spinchain.Spin_Chain(["1/2"]*n, itensor_version="python")
    h=0
    for i in range(n-1): h = h + sc.SS(i,i+1)
    h = h + 0.3*sc.Sz[0] + 0.2*sc.Sx[n-1]
    sc.set_hamiltonian(h); sc.maxm=32 if n==12 else 64; sc.nsweeps=8; sc.dmrg_method="CBE"
    np.random.seed(5); sc.gs_energy()
    print("n",n,"casts complex->float64:",len(rec),"max |imag| dropped:",max(rec) if rec else None, flush=True)
```

Observed:

```
p11 (hunt2): n 12 casts complex->float64: 23 max |imag| dropped: 0.0019939480195689955 / n 30 casts complex->float64: 59 max |imag| dropped: 0.42404410079743005
p12 (hunt2, 30 sites, maxm 32): drop run: casts 46 max fraction of |Bt|^2 in imag 0.041, mean 0.004; E-ref, drop vs lossless-phase control: nsweeps 2 seed 1 drop 1.439e-07 fix 1.556e-07; nsweeps 3 seed 2 drop -2.039e-09 fix -1.327e-09; nsweeps 5 seed 1 drop -2.521e-09 fix -2.519e-09
p5 (hunt2, 12 sites): flag True dE=1.39e-11 t=0.6s real_route True / warn 5 ('ComplexWarning', 'Casting complex values to real discards the imaginary part') / flag False dE=1.39e-11 t=0.6s real_route False
p5 (night): flag True dE=1.39e-11 t=0.3s real_route False / flag False dE=1.39e-11 t=0.3s real_route False (no warnings)
p5c (hunt2, 30 sites maxm 64): flag True t=4.1s real_route True, warn 23 ComplexWarning, E=-13.164905027560 / flag False t=4.0s, E=-13.164905027560, wf0 complex128 on both
p5b traceback: cbe.py line 367, in expand_bond_right: Bex = xp.concatenate([B, Bt.astype(B.dtype)], axis=0) numpy.exceptions.ComplexWarning: Casting complex values to real discards the imaginary part
```

**Reviewer (NARROWED)**: On the real route (eb2078dd), dmrg_method="CBE" in Chain.gs_energy casts complex expansion isometries to the float64 dtype of the untouched neighbour (cbe.py:367 Bt.astype(B.dtype), cbe.py:402 At.astype(A.dtype)). This breaks both conditions of the real-arithmetic rule in .claude/rules/pyitensor.md: every input of the sweep must be real, but cbe.svd makes St complex with astype(complex); and a store must never take its dtype from one input. The cast happens only in the first sweep. The dropped part reaches up to 47% of |Bt|^2 for one expansion (n=30, seed 3; 9% at n=12), more than the 4.1% claimed. Each solve gives 1 to 23 ComplexWarnings under "always" (the 59 in p11 counts casts, not warnings), and 2 under Python's default filter. After the first split the state is complex128 for the rest of the solve, so CBE gets none of the float64 speedup. No converged number moves. At nsweeps=4 the energies match 6541732e to about 1e-11 at 12 sites (against ED) and 30 sites (against two-site maxm=64), over three seeds. The returned energy equals <H> to 1e-13 in every run. From the same start, the unconverged differences (drop against phase-fixed control) are within the solver spread: 1e-8 at 2 sweeps, 7e-10 at 3 sweeps, 2e-12 at 5 sweeps. Severity LOW: it breaks a durable rule, gives visible warning noise and loses an optimization, but no number is wrong.

I re-ran p11 and p5 on both trees and got the candidate's output. p11 gives 23 and 59 casts, max |imag| 0.0020 and 0.424. p5 gives 5 ComplexWarnings on hunt2, 0 on night, and dE=1.39e-11 on both. My probe r1_sweeps.py hooks _cbe_sweep to count casts per sweep. Every cast falls in sweep 0 ({0: 2}, {0: 10}, {0: 38}, {0: 46}). The reason is that cbe.svd builds St complex, so (S V)*A(i+1) and all later centers are complex128. Only the neighbours not yet touched in the first half-sweeps are still float64. As a result CBE leaves float64 at once, and the timings are the same as the old tree (0.7 s against 0.7 to 0.8 s at n=30, ns=4).

The damage to the expansion is real. Re(Bt) stays orthogonal to the real B, but the new rows are no longer orthonormal, so the first-sweep local solves run in a skewed basis. The next solves repair it: the energy is always the Rayleigh quotient of the true state (<H>-E at 1e-14). At ns=4 the energies agree with 6541732e to about 1e-11 at both sizes and for all seeds. Across trees, ns=1 and 2 cannot be compared seed by seed, because hunt2 draws a real start and night a complex one. For a same-start comparison I re-ran p12. Drop against the phase-fixed control differ by about 1e-8 at 2 sweeps, which is the size of the unconverged spread and goes either way. They differ by 7e-10 at 3 sweeps and 2e-12 at 5 sweeps. The phase fix is not fully lossless: 5e-6 of the weight stays imaginary.

Nothing documents this as intended. The only CBE exemption in the rules is for the block-sparse sector route, not for real arithmetic. tests/test_python_real_arithmetic.py has no CBE case, and pytest has no filterwarnings=error. So the finding stands as a rule violation with warning noise and a lost speedup. It is not a wrong number.

Reviewer's run:

```
r1_sweeps.py, hunt2 (RuntimeWarning lines of unconverged ns=2 omitted):
n 12 ref ED -5.190990700969
 ns 1 seed 1 E-ref +1.248e-07  <H>-E +1.15e-14  CW 1 casts/sweep {0: 2} maxfrac 0.000 t 0.1s
 ns 1 seed 2 E-ref +3.020e-07  <H>-E -5.33e-15  CW 1 casts/sweep {0: 2} maxfrac 0.000 t 0.1s
 ns 1 seed 3 E-ref +2.246e-08  <H>-E -2.93e-14  CW 1 casts/sweep {0: 2} maxfrac 0.000 t 0.1s
 ns 2 seed 1 E-ref +1.425e-11  <H>-E -1.42e-14  CW 5 casts/sweep {0: 10} maxfrac 0.000 t 0.1s
 ns 2 seed 2 E-ref +1.853e-11  <H>-E +1.33e-14  CW 5 casts/sweep {0: 10} maxfrac 0.092 t 0.1s
 ns 2 seed 3 E-ref +1.622e-11  <H>-E -2.66e-15  CW 5 casts/sweep {0: 10} maxfrac 0.000 t 0.1s
 ns 4 seed 1 E-ref +1.387e-11  <H>-E -1.24e-14  CW 5 casts/sweep {0: 10} maxfrac 0.000 t 0.1s
 ns 4 seed 2 E-ref +1.388e-11  <H>-E -1.15e-14  CW 5 casts/sweep {0: 10} maxfrac 0.092 t 0.1s
 ns 4 seed 3 E-ref +1.387e-11  <H>-E -5.33e-15  CW 5 casts/sweep {0: 10} maxfrac 0.000 t 0.1s
n 30 ref 2site m64 -13.164905027564
 ns 1 seed 1 E-ref +1.677e-05  <H>-E -4.09e-14  CW 19 casts/sweep {0: 38} maxfrac 0.000 t 0.4s
 ns 1 seed 2 E-ref +7.411e-06  <H>-E -2.84e-14  CW 19 casts/sweep {0: 38} maxfrac 0.000 t 0.3s
 ns 1 seed 3 E-ref +2.177e-06  <H>-E +4.09e-14  CW 19 casts/sweep {0: 38} maxfrac 0.000 t 0.3s
 ns 2 seed 1 E-ref +2.922e-07  <H>-E -6.57e-14  CW 23 casts/sweep {0: 46} maxfrac 0.041 t 0.3s
 ns 2 seed 2 E-ref +4.918e-07  <H>-E -1.03e-13  CW 23 casts/sweep {0: 46} maxfrac 0.013 t 0.3s
 ns 2 seed 3 E-ref +6.556e-07  <H>-E -6.04e-14  CW 23 casts/sweep {0: 46} maxfrac 0.469 t 0.3s
 ns 4 seed 1 E-ref +1.459e-07  <H>-E -2.84e-14  CW 23 casts/sweep {0: 46} maxfrac 0.041 t 0.7s
 ns 4 seed 2 E-ref +1.459e-07  <H>-E -1.12e-13  CW 23 casts/sweep {0: 46} maxfrac 0.013 t 0.7s
 ns 4 seed 3 E-ref +1.459e-07  <H>-E -6.22e-14  CW 23 casts/sweep {0: 46} maxfrac 0.469 t 0.7s

r1_sweeps.py, night (6541732e), every line CW 0 casts/sweep {}:
n 12: ns 1 E-ref +1.132e-07 +7.745e-08 +1.587e-08; ns 2 +1.109e-11 +1.126e-11 +1.104e-11; ns 4 +1.387e-11 +1.387e-11 +1.386e-11; <H>-E <= 1.6e-14
n 30: ns 1 +6.747e-06 +5.397e-06 +4.276e-06; ns 2 +3.818e-07 +2.752e-07 +2.025e-07; ns 4 +1.459e-07 +1.459e-07 +1.458e-07 (t 0.7-0.8s); <H>-E <= 7.5e-14

p11 (hunt2): n 12 casts complex->float64: 23 max |imag| dropped: 0.0019939480195689955 / n 30 casts complex->float64: 59 max |imag| dropped: 0.42404410079743005
p5 (hunt2): flag True dE=1.39e-11 t=0.6s real_route True / warn 5 ('ComplexWarning', 'Casting complex values to real discards the imaginary part') / flag False dE=1.39e-11 t=0.4s real_route False
p5 (night): flag True dE=1.39e-11 t=0.4s real_route False / flag False dE=1.39e-11 t=0.4s real_route False
p12 (hunt2): ref two-site maxm32 E=-13.1649048792
nsweeps 2 seed 1 E-ref drop 1.439e-07 fix 1.556e-07 ; seed 2 drop 3.435e-07 fix 3.383e-07
nsweeps 3 seed 1 drop -2.016e-09 fix -2.311e-09 ; seed 2 drop -2.039e-09 fix -1.327e-09
nsweeps 5 seed 1 drop -2.521e-09 fix -2.519e-09 ; seed 2 drop -2.524e-09 fix -2.523e-09
drop run: casts 46 max fraction of |Bt|^2 in imag 0.041, mean 0.004
```

**Suggested fix** (hunter): In expand_bond_right/left, concatenate with dt = xp.result_type(B, Bt) (or allocate Bex with backend.zeros_for([B, Bt]) and setblock), or keep CBE off the real route (real=False when dmrg_method == "CBE") until _split keeps S real under real_ok(), as svd.py does. Add a test that runs CBE under warnings-as-errors for ComplexWarning.

Other defects the reviewer met:

- Lead, not run: task.py:1148 `store = store.astype(w.dtype)` takes a dtype from one input. It may be reached by the real TASK export of 3c0dbb29; check whether a complex store can meet a float64 w there.
- Ruled out by reading: svd.py:237 `S2.astype(S.dtype)` (both are singular values, real) and backend.py:234 (JAX setrow, device path only, never inside real_arithmetic on host).
- Lost optimization, not a wrong number: CBE cannot stay float64 under real_arithmetic while cbe.svd (cbe.py:293) builds St with astype(complex). Every CBE solve is complex128 from the first split on, so the stated 2x does not reach dmrg_method="CBE".

A second hunter (lens `pyitensor-sweep`) found the same defect; its reviewer: With dmrg_method="CBE" on a real H from a real start on "python", the float64 route that eb2078dd added reaches cbe.py:367 and cbe.py:402. There, `Bt.astype(B.dtype)` drops the imaginary part of the complex expansion directions, because cbe.svd gives a complex St and so C turns complex. On a ramped first sweep the expanded right tensor is then not an isometry (||B B^dag - 1|| up to 0.59 on spin-1 with 10 sites, 5.4e-4 on J1-J2 with 14 sites), and the local solves of that half-sweep run in the wrong metric. This breaks the store-dtype rule of .claude/rules/pyitensor.md. Every CBE solve of a real H now also shows a user-visible ComplexWarning from cbe.py:367, which 6541732e does not emit. No returned number moves beyond solver noise. Over 6 seeds the final E-ED means agree to within the seed spread: spin-1 with 10 sites at ns=3 gives cast 1.2981e-3, promote 1.3009e-3, complex 1.2979e-3, and at ns=8 all three give 1.2930e-3 on every seed. J1-J2 with 14 sites gives cast 3.447e-7 against complex 3.442e-7. <H> recomputed equals the returned energy to 4e-14, and no sweep record goes below ED. The only measurable cost is a slower intermediate sweep 2 on some seeds, for example seed 1 on spin-1: 5.26e-3 against 4.65e-3 with promotion.

## Refuted

- lens `resolvent-cvm`: The warm start of 57ffb759 also runs inside CVMimag. It moves the continued curve by 0.09 to 0.19 of the peak, from inputs only 2.2e-12 relative apart, and it worsens the error against ED from 0.135 to 0.174 (cold) to 0.21 to 0.26 (warm) on 8 of 8 chains at 8 sites.. Reviewer: What survives does not depend on the warm start. At 7 to 8 sites and delta=0.1, the CVMimag curve moves by 0.1 to 0.2 of the peak when its 20 inputs change at the 1e-12 level, and the warm start of 57ffb759 is one such change. Its sign is not fixed. The warm start does not make the inputs worse: they are closer to the exact ED resolvent than the cold ones. This is the 1e-12 noise limit of the continuation. docs/audit_2026_12_06_hole_hunt.md already records it, as the lead on CVMimag being noise limited at delta=0.1 and as the Left open item on the grid height, so it is out of scope. Starting cold does not make CVMimag correct. It only makes the result repeat the code before 57ffb759.

## Left open, and new leads

- The v3 sector start (finding `sector-2`): fixed on 2026-12-10 except the slow case at n=6, Nf=5, U=2, B=1, which warns (xfail in `tests/test_sector_start.py`).
- The block-sparse sector route of `"python"` stays off by default: it conserves exactly every charge H conserves, and the first local solve that holds such a charge decides its block for good; no start measured that night was right on every case (the Kondo impurity occupation and the S^z split of the uncoupled surrogate dimer pull in opposite directions).
- `CVMimag`: the height of its grid (40 delta) is an author's pick; the bias certificate warns where it matters.
- `tests/test_nrgmps.py::test_cut_and_fade_joins_of_tail_and_task` compares two TASK runs at 1e-14 and passes only when they are bit identical; a relative 2e-16 change of the head moves single pole weights by 1e-2.


## The hunters' leads, not reviewed


### `realarith-task`

- A state of another python chain, passed to set_initial_wf_guess or set_gs, goes through _check_wf_sites (ungraded site sets are let through) and contracts as an outer product. At 6 sites maxm 20 it raises a cryptic ValueError (tuple.index(x): x not in tuple, kernels.py:351). At 8 sites maxm 40 it is killed at 4 GB. The same happens on night (6541732e), so it is pre-existing and not tonight's (p3_otherchain.py, p3b_otherchain8.py).
- KPM with kpm_energy_truncate on python depends on rounding at 1e-3 of the peak on any route. A global phase on the injected state, mathematically invariant, moves the complex route by 7.5e-4 (phase 0.3) and 1.08e-3 (phase 1.1). The real route against the complex route differs by 1.08e-3 to 2.7e-3, so tonight's real route adds no error beyond that noise. The sensitivity itself may belong to the open kpm_energy_truncate window item (p13*.py).
- Cosmetic, no number moves: for a state with exact real arrays and a complex H, taskdmrg.real_gauge_state now returns dropped=None where 6541732e returned 0.0, because the REAL_GAUGE and task.real_mpo checks moved ahead of the realness test (3c0dbb29). TaskKondoSpectrum.imaginary_dropped then reads None for such a state.
- TASK correlator against ED-KPM on a 6-site XXZ chain peaks 0.75 times as high (126 against 168, max diff 0.31 to 0.54 of the peak), at the same argmax. It is identical on python and v3 and on both trees, so it is most likely the Lorentzian TASK line against the Jackson-kernel ED line (dynamics.md: Jackson peaks about 1.5x higher than a Lorentzian of equal FWHM). Not tonight's; worth a check that the guide says so (p10_taskcorr.py).
- The JAX backend's setrow (backend.py:234, v.astype(a.dtype)) would drop an imaginary part silently, with no warning, if a complex vector ever reached a float64 Davidson store. I found no route that does this; not run on JAX.

### `sector-start-grading`

- 0fb0bcc4 changed test_ysr_parity.py at cutoff=0 to pad_bonds="full" because the TASK spectrum of a promoted sector state moved with the start draw (3e-2 off for S=3/2 once 719a4d3f changed the start). A user who calls get_stm_spectrum or TASK at cutoff=0 on a sector state without pad_bonds still gets a draw-dependent spectrum. Not run by me.
- On v3, n=6, Nf=6, B=0.7, the solve stops 3.8e-5 above ED at 2Sz=-3.998 in 12 of 12 draws (it warns as unconverged at 12 sweeps). It is probably the slow escape from the 2Sz=0 start of the first candidate. I did not check whether more sweeps close it.
- I did not find why ysr.kondo_chain(5) at Nf=6, Sz=0 escapes on python excited states while kondo_chain(3) at Nf=4 does not. Rounding in Davidson or the gs projector may leak amplitude into n_imp=1. The size at which the second candidate stops happening was not mapped.
- Not probed: the graded python NH-DMRG sweep (add2e941) with a conserved site charge that the graded start lacks. The masked Krylov solves would keep a zero block at zero exactly, so the same start defect may be deterministic there.

### `pyitensor-sweep`

- CBE under real_arithmetic may never really run in float64: cbe.svd() builds St with astype(complex), so the center turns complex after the first split (p5: L env and C complex128, B and W float64). Not timed, so I make no claim that CBE gets no speedup from the real route.
- An mpomaxm-truncated MPO can lose Hermiticity at a degenerate singular-value cut, for example S+ and S- of equal weight. The new Davidson builds the Rayleigh matrix from one triangle <v_i|A v_m> and mirrors it, where the old one took (M+M^H)/2, so the two differ by the anti-Hermitian part of such an MPO. Not probed. For a MultiOperator H the witness probe already sends any anti-Hermitian part above about 1e-10 relative to the non-Hermitian route.
- Davidson row stores allocate niter rows up front (20 for the penalized excited solve). At maxm=128 on a Hubbard chain that is about 2 x 20 x 4 MB per local solve whatever the step count. It is a memory shape change, not a wrong number, and was not measured.
- Spin-1 excited states at 10 sites and maxm 32 are 5.7e-6 to 1.25e-5 above ED on both trees (pre-existing and truncation-limited), and levels 2 and 3 move between 5.0e-6 and 9.2e-6 across the sweep toggles. This is solver noise of an unconverged penalized solve, not tied to one commit.

### `resolvent-cvm`

- CVM_explicit conjugation shortcut (conjugation_symmetry) accepts a state whose imaginary part eps meets 2 eps <= 0.1*cvm_weight_tol, so eps up to 5e-4 at the default. I measured this with an injected state gs + 1j*eps*q, where q is built from Sz2 gs and Sz3 Sz6 gs, on an 8-site Heisenberg chain with pair (Sz3,Sz5). At eps=4.5e-4 the mirror result differs from the forced two solves by 1.72e-4 of the peak. At w=1.00, where |C| is 1/170 of the peak, it differs by 1.72e-2 relative, above cvm_weight_tol=1e-2, while converged=True. The docstring says 'the weight moves by about eps', but per frequency it moved 38 eps. The trigger is an injected complex state, so this stays a lead (p2_injected.py).
- pyitensor/tdvp.py _eigh_tridiagonal_robust (2c4f2842): with an inf in alphas, the direct stevd returns eigenvalues [nan nan nan] with info=0. The old eigh_tridiagonal raised ValueError ('array must not contain infs or NaNs'). NaN still raises. This is reachable only after the Lanczos recurrence has overflowed (p7_stevd.py).
- 6e69a990 says a mode='ED' chain 'now takes the applyinverse route' for CVM_explicit and CVMimag. Through get_dynamical_correlator, both submodes raise NotImplementedError ('has no ED implementation') on a mode='ED' chain on python and v3. They raise the same on v3 with 2 sites and on python with 1 site, at 6541732e and at HEAD alike. The failure is loud and older than tonight, so the docstring claim cannot be reached from the public call (p3_short.py, p9_edmode.py).
- CVMimag calls one continuation per pair (2 solves per point) for a non-adjoint pair of a real model, for example (Sz3,Sz5), where the conjugation symmetry of CVM_explicit would prove one set of solves enough. This costs time and is not wrong.

### `v3-export-sweep`

- correlator.sweep_vevs on v3 now raises ValueError for a pair i>j across site types, where at 6541732e it returned None and the per-term vev answered. Measured on SpinBoson_Chain(['S=1/2','B3','S=1/2']) with Sx_2*A_1: hunt2 raises "ValueError Operator 'A' not recognized for site type SpinHalfSite", while the per-term vev gives -0.38618596243457354 (night: sweep_vevs -> None, vev -0.38618596243461056). The cause is V3Sweep.sweep_measure's adj(site), which builds both matrices na and nb on the site type of each end. serves() only checks each name on its own site. pyitensor Chain._sweep_adjoint has the same code, so python is pre-existing. I found no public caller that builds such a pair: get_magnetization, get_correlator, get_density and kondo_cloud use one site type, or names defined on every site. A fix is to treat a ValueError in _adjoint as False, or to check with serves() first. Repro: <scratch>/hunt2/v3-export-sweep/p6_crosstype.py
- get_kondo_cloud(connected=True) on anderson_lead(5), which has an odd L, differs from ED by 0.955 (interleaved) and 0.045 (native) in Sigma. The sweep route and the per-term route agree, so this is not the sweep. The likely cause is the Sz doublet of an odd chain at B=0: the code warns 'L = 5 sites is odd' and the state the solver picks differs from ED's. Not chased.

### `ed-paths`

- vev(op, wf=ed_state) on a v3 chain now goes to the ED reader (cb3266c9), but get_magnetization(wf=ed_state) and gs_energy_fluctuation(wf=ed_state) on the same chain still raise AttributeError 'State' object has no attribute 'cpp_handle' (correlator._route reads wf.cpp_handle, and vev.energy_variance goes through multi_vev). Measured in p4_thermal_cap.py on master. They raise rather than return a number, so this is not silent, only inconsistent with vev.
- effectivehamiltonian.get_manifold calls get_excited_states(n=n+1) inside a try. With n equal to the dimension it now catches the new ValueError and warns that the cut 'could not be checked', where the whole space is trivially a clean cut. Before, it was silent. Read only, not run.
- ysrtk/surrogate.sector_energies calls c.get_excited(n=nstates, mode=mode) in every 2Sz sector, which includes the extreme sectors |2Sz|=N+1 at B!=0. If one of those sectors on ED is smaller than nstates, it now raises where it used to return a short list. Read only, not run.
- fidelity.py fmode='PT' calls get_excited_states(n=n). With n above the dimension on ED it now raises, where it used to sum over the whole space, which was correct. Same class as the candidate. Read only.

### `nh-metts-misc`

- kondoscreening.original_orbitals says every consumer of fc.channels goes through it. nrgmps._layout (nrgmps.py:74), ysr.py:1184 and ysrtk/subgapscan.py:228 read fc.channels raw, so a ysr/kondo chain on which set_gaussian_basis was called would take rotated modes for Wilson sites. Not run. Those builders do not set a Gaussian basis themselves.
- The ED reader accepts set_conserved_sector(Sz=0) on Spinful_Fermionic_Chain, and gives the right charge gap, while python and v3 refuse it ('no site in this chain carries the quantum number Sz'). That is a sector capability mismatch between ED and DMRG, outside this lens (cgap.py output).
- The METTS guard's _local_groups multiplies the factors on one site in term order. A mis-ordered product of non-commuting factors could only change which elements vanish (for example P_up S+ against S+ P_up). Not reproduced, and contrived.

## Ruled out by the hunters


### `realarith-task`

- Complex H stays off the real route and agrees with ED on gs, vev, excited (n=3) and KPM: Heisenberg+DM (dE 1.5e-14), Peierls ring of spinless fermions (2.2e-14), weak field along y 1e-3 (4.4e-16, <Sy> to 4.5e-14); KPM 5e-4 to 9e-4 of the peak, the usual KPM level (p1_complex_battery.py)
- Warm starts with set_hamiltonian(restart=False): real H to complex H (dE 2.7e-15, <Sy2> to 9e-13) and complex to real (dE 8.9e-16, real route taken) (p2_warm.py)
- Excited states after set_gs of a phase-rotated real gs (9.3e-15), after a real gs (1.1e-14), and for a complex H (1.6e-14) against ED (p4_excited.py)
- Degenerate spectra on the real route: SU(2) Heisenberg chains of 7 and 8 sites, 5 levels, 3 seeds, real and complex routes both at 1e-14 of ED (p8_degenerate.py)
- Other site types: Z3 clock at phi=0 (real route, dE 8e-12) and at phi=0.3 (complex route, 8.8e-12, complex <Sig^dag Sig> to 7e-11); spin-1 with Sx^2-Sy^2 anisotropy (real route, 1.7e-14); Hubbard with i*sigma_x SOC (complex, 1.8e-15) (p7_sitetypes.py)
- KPM real route against complex route on one state: (SySy)(SySy), (Sx,Sz), (Sy,Sy), and the imaginary cross pair (Sx,Sy) at 3e-13 to 4e-12 of the peak, the imaginary part kept (0.119 against ED 0.119) (p6_kpm.py)
- TASK Kondo with python against ED at saturation, unique gs: 3.3e-13 hunt2, 1.8e-13 night, imaginary_dropped=0.0; Kramers doublet n_gs=2: 6.6e-10 hunt2 against 4.9e-10 night (p9_task.py)
- _real_mpo is exact by construction. With r == b every column of M lies in the real span, so M = Q Q^T M. The left isometries are real and orthonormal, so an imaginary part on the last tensor is the imaginary part of the operator. The only loss is below 1e-13 relative, and a redundant bond returns None and goes to the complex route.
- _real_operator cache: keyed on the identity of self.H, which is only reassigned (set_hamiltonian, line 797), never mutated in place by any setter; the python session has no set_hamiltonian_mpo.
- Davidson stores (zeros_for on v and av), sum_many (zeros_for), svd S dtype and _noisy_start (real noise on a real x0) cannot receive a complex value on the real route; kpm_energy_truncation uses complex stores.

### `sector-start-grading`

- Grading changes a solved state: on Heisenberg Sz=0 (12 sites at maxm 6 and 12, 20 sites at maxm 10), the energy before and after Chain._grade differs by at most 1.4e-14 and 1-|overlap| is at most 1.6e-15, for ground and excited states. On a native Hubbard chain at Nf=8 it lowers E by 4e-9, the projection of a 6e-10 leak (p5_grade_change.py).
- get_charge_gap's Sz targets in a sector are correct where the solve is right: native Hubbard with B=0 and 0.7 at Nf=4, {Nf=4,Sz=0} and {Sz=0} agree on ED and python; Spinful_Fermionic_Chain at Nf=4 agrees on ED, python and v3 (p6_charge_gap.py). The only wrong value is v3 at Nf=4 in a field, from the first candidate.
- The 719a4d3f case itself: odd Nf (n=5, Nf=3, B=0.7) gives the ED energy in 12 of 12 draws on v3 and python.
- The python ground state in the sectors of both candidates is right in every draw (first-sweep noise), on both trees.
- ysr.kondo_chain excited states at Nf=5,Sz=1 and Delta=0.3 at Sz=1 and Sz=0 match ED on python and v3 (p4_kondo_excited.py).

### `pyitensor-sweep`

- 01c791db (right environments kept between sweeps): forcing envs=None in hunt2 gives bit-identical energies on 5 seeds of a 24-site spin-1 chain (-30.8759869417 mean, same per-seed digits) and the same excited levels. envs is a local dict of each dmrg() call, so a change of H, maxm, sector or noise, restart(), set_initial_wf_guess and gs_energy_generalized (which passes no envs) all start fresh. dmrg_excited's sweep_i==0 env reuse dates from f012e3116 (2026-11-15), not tonight.
- 39c31e63 (Davidson row stores): swapping in the reference column_stack Davidson (cbe's import patched too) stays inside the seed spread on the 24-site spin-1 chain at maxm 32 over seeds 1-5: means -30.87599 against -30.87601, spreads 1.2e-4 against 6.7e-5. One reference-code seed stalled at 6.6e-3 above, which is the old code, not a regression. With ComplexWarning raised as an error, the real-route ground state and excited states run clean, so no complex value goes into a float64 row store.
- 90932418 (in-place matvec plan): plan disabled -> mean -30.87601, spread 5.8e-5, inside the spread. ED agreement at 1e-13 to 1e-14 on spin-1/2, spin-1, mixed 1/2,1,3/2 with Sx Sy terms, Z3 parafermions with complex couplings, bosons (maxnb 3), long-range complex hopping and Peierls fermions, ground and excited states, both trees.
- 2d857253 (thin SVD, no Gram attempt): _DMRG_SPLIT_GRAM=True -> mean -30.87601, spread 1.4e-4, inside the spread. maxm=1 and cutoff=0 on a product-state field Hamiltonian match ED at 1e-15 on both trees. The gram=False path is the old fallback SVD path verbatim.
- All four sweep commits off together: mean -30.87601, spread 6.7e-5, the same as each single toggle. No systematic shift beyond the seed spread of an unconverged 6-sweep solve.
- Sector solves (dense penalty route, Sz=2 Heisenberg and Nf=3 complex Peierls), a warm start after set_hamiltonian(restart=False) with a changed H, and CBE energies against ED all agree at 1e-11 or better on 9ce6153e and 6541732e alike, ComplexWarning-clean except CBE (the candidate).

### `resolvent-cvm`

- Conjugation shortcut of CVM_explicit on real models matches ED and the forced two solves to 1e-10 to 1e-8 of the peak on python and v3: the XYZ chain with field ((Sx0,Sy2) s=-1, (Sy1,Sz3), (Sy0,Sy3)), and the interacting fermion chain with pairing ((C0,Cdag2), (C0,C3)) (p1_mirror.py). The derivation G(z*) = sA sB conj G(z) checks out, and the names in _CONJUGATION_SIGN are real or imaginary in every pyitensor site type (the parafermion Tau and the X/Y/Z names are not listed).
- Spin-1 rows of p1 (mirror-ED 1e4 to 1e6 in relative units): the exact correlator is about 1e-14 there, and the mirror and the two solves give the same noise of about 1e-8, so this is not a mirror defect.
- An injected state that is not real up to a phase (eps=3e-2) is refused by the overlap test (symmetry None, two solves).
- The warm start of CVM_explicit at cvm_weight_tol=1e-2 on a 10-site Heisenberg chain with delta=0.05 and a grid of 0.6 delta: warm and cold agree to 1.1e-10 on the certified points and are bit-identical on the uncertified ones; errors against ED are equal (p4_warm.py).
- v3 and python agree on the warm-start gate: same sign test, same certificate (100*discarded <= tol and change <= 0.1 tol), and change is NaN or None after one sweep on both.
- The stored Krylov basis (62314064): the basis holds exactly the kk vectors the second pass would rebuild, nothing is aliased in place, and the cap fallback reruns the old recurrence; v3 is the same.
- Local tolerance tied to cvm_weight_tol (a6a8f8ec): at delta=0.01 on 10 sites, the certified points match ED to 5e-8 with local tol 1e-8 and with 1e-10, on python and v3 (p8_localtol.py). CVMimag keeps 1e-10, since local_tolerance clips 1e-6*1e-10 to 1e-10.
- stevd direct call: k=1 would raise ValueError, but _exp_first_column handles k==1 before the call, so it is unreachable. For k=2, 5 and 30 the result is bit-identical to eigh_tridiagonal, and degenerate or near-zero betas are fine (scipy 1.18.0).

### `v3-export-sweep`

- Strided export (fa67ebfd) is bit-identical to night on the same deterministic input. I compared SHA-256 hashes of mpo_site_arrays(build_operator(H)) on a mixed-spin chain, a native electron chain, and a native chain in an Nf=4,Sz=0 sector (QN MPO). The same holds for mps_site_arrays of a seeded MPS, of H|wf> (apply_operator) and of wf+H|wf> (sum_mps). Every hash matches, so the USESCALE and stride branch changes no value (p3_export.py).
- Mixed_Spin_Fermion_Chain on v3 agrees with per-term to at most 2.4e-16 and with ED to at most 3.3e-12. Covered: Jordan-Wigner strings crossing a spin site, both orders of Cdag/C pairs, spin-mixing C pairs, C C pairs, spin-spin pairs in both orders, spin-fermion pairs, and Sx/Sy/Sz at fermion and spin locations (p1_mixed.py).
- Spin-1 chain in an Sz=0 sector: SS ladder, Sz Sz, S+S- and Sz^2 all agree with per-term to at most 4.4e-16 and with ED to at most 1.35e-11. Mixed spins 1/2 and 1 at Sz=1: SS and Sz agree to at most 1.1e-16, and to ED at 1.1e-13 (p2_cases.py).
- Spin-2 chain at Sz=0, SS through the ladder: the sweep serves it, |new-ED| 3.15e-12 and |new-perterm| 3.55e-15 (p5b.py).
- Bosons at maxnb=2 and 5 (codes 102 and 105, which the test file does not cover): N, A, N_k projectors, A Adag, Adag A, A A and N N on all pairs agree with per-term to at most 3.6e-15 and with ED to 1.6e-10. get_density agrees with per-term to 1.6e-15 (p2_cases.py).
- Native spinful chain in an Nf=4,Sz=0 sector (promote_mps): Nup, Ndn Nup, Cdagup Cup, Cdn Cdagdn, Sz Sz and one-site product pairs agree with per-term to 1.2e-16 and with ED to 4.8e-12 (p2_cases.py).
- kondo_cloud on v3, interleaved and native, connected=False: the sweep matches ED to 1.5e-12. Its vev closure carries no wf=, so the sweep measures the same state as before.
- The conjugate path (how=2) and the minus-sign path for i>j: algebra checked by reading the code, and every all-pairs probe above includes i>j.
- promote_mps (replaceSiteInds by position) cannot pick up a state of another session; the sweep reads only values and dims, which the shape check guards.
- Thermal_Spin_Chain does not subclass a chain and never reaches sweep_vevs. Spinon_Chain overrides get_gs, which _route also calls.
- The mps_from_site_arrays round trip is not exact on both trees (night and hunt2 alike), and H|wf> hashes match, so this is not tonight's change. It is likely a gauge or normalization step in the constructor.

### `ed-paths`

- Commits 8ba893b9 and 4b88fb89 (fermion destroy_bits and the pychain spin operators): ground energy, vevs, 4 lowest levels and KPM/ED/CVM correlators agree with night to every printed digit on spinless (6 sites with a longer-range hop), spinful, native spinful, spin 1/2, spin 1, mixed spins and spin-fermion chains (p1_battery.py).
- ae3535ff (MO2matrix starts from c*F1): the same battery on all 8 chain classes, boson and parafermion included, is identical to night. Every get_identity is csc, so the format branch and the dense-identity case cannot change the type.
- 227e32ed (2*(m@a)) and 9786ad4a (get_kpm_emax with n=1): KPM sums are identical to night on every class. The emax of the 12-site ferromagnet (degenerate top multiplet) is 7.8920906328 on both trees.
- 24f964d8 (one ED solve, n=1, e0 reset): set_gs(excited) after a solve and on a fresh chain, set_hamiltonian with restart=False and True, wf0= with reconverge False then True, get_gs before gs_energy, a sector change Sz=2 to -2 to cleared, gs_energy(mode='ED') on a v3 chain across set_hamiltonian, and the v3 two-site ED fallback all match night (p2_sequences.py, p2b_sequences.py, p3_edges.py). A Many_Body_Chain sector change calls restart, so the ED object is always fresh. The ED object's own set_conserved_sector is only reached on a new object.
- Degenerate ground state above maxsize (12-site ferromagnet, dim 4096, 13-fold): e0 -2.75, eigen-residual 0, vev(H) -2.75 on both trees. Non-Hermitian ED gs_energy, vev and 3 levels are identical to night. gs_energy and get_gs now come from one solve, which is more consistent than before.
- Stale ED objects behind set_hamiltonian overrides: Thermal_Spin_Chain.set_hamiltonian skips the parent's resets, but get_gs rebuilds through MBChain.set_hamiltonian on every purification, and pychainwrapper's pychain_object is never set (dead code). No reachable stale e0.
- Non-Hermitian vev convention: ED and DMRG both read <R|op|R>/<R|R> (vev.py has no left state), so no mismatch between the routes.
- e8d0f23c delta checks: no caller in src, tests or examples passes delta=None, an array, or a value <= 0 to get_dynamical_correlator apart from the test that pins the refusal. Kondo sets 2e-6 before passing it, and iets defaults to 1e-3.
- The cc36b029 loops: gs_degeneracy, get_gs_manifold, EX and gap on 1- and 2-site chains (dim 2 and 4) all match night, and the dim-2 infinite-loop case now terminates.
- gs_degeneracy reads 1.99 for a gap of 0.033 and 30.85 for the 13-fold ferromagnet on both trees. Not a hole: the guide documents a window of sqrt(delta), 0.1 at the default delta.
- The dcex ED matrices built once (26593d4c) use EDchain.MO2matrix, which restricts to the sector, so the numbers are the same as aMb. EX on 1 and 2 sites matches night.

### `nh-metts-misc`

- NH get_gs_degeneracy (194208f8): non-reciprocal 4-site chain gives 2.0102 for H and H+3 on ED, python and v3. PT-XX 6 sites gives 4.0 globally and 1.0 at Sz=2 on all three, matching exact eigvals. The night tree's python count in the Sz=2 sector was 4.0 against 1.0, so tonight fixed it. Hermitian g=0: 1.0 on both trees.
- get_gs_degeneracy scale dependence: 1.0, 3.64 and 21.9 at H scaled by 1, 0.2 and 0.05 on a non-degenerate XX chain. This is pre-existing and already listed as ruled out in docs/audit_2026_12_06_hole_hunt.md (an absolute window of sqrt(delta), documented in the guide).
- get_charge_gap (81e0a759): 4-site Hubbard, U=2, mu=0.3, B=0 and 0.2, with no sector and with an Nf=4 sector, on ED, python and v3. All agree with exact sector ED to 1e-13 (0.506407, 0.306407).
- METTS guard against an exact ergodicity oracle (components of the |<j|exp(-H/2)|i>| graph over basis product states): 12 of 13 spin cases and 5 of 5 boson cases agree on the new tree, with no valid basis refused. The night tree missed the Z_p cases c3, c4, c6, c8 and c9, which the new tree refuses correctly.
- dcex left-state and excited-state caches across a sector change: set_conserved_sector calls restart(), which drops has_ED_obj, so the EDchain that holds _dcex_excited_cache and _dcex_left_cache is rebuilt. The left cache is keyed on the identity of the cached basis tuple, which it keeps alive. By reading.
- dcex ED operator cache: algebra.is_hermitian(mats['h']) is the same test as EDchain.is_hermitian (same rtol). _ed_elements forms the same sums as State.aMb on vectors of the same sector. By reading.
- nhdmrg and nhlevels backward-error choice (ce482d73): _measure gives the old _certificate and backward_error values from the same residuals, certificate_scales matches nhdmrg's own scales, and _nh_last_backward is set on every return path. By reading.
- _biorthogonal_coefficients: the new test s(G^-1/2 M) < 1/KAPPA_MAX on unit vectors is the square root of the old threshold KAPPA_MAX^-2 on M^dag G^+ M, without its rounding. It does not refuse a valid group. By reading.
- StaticOperator coefficient_scale: no MPO handle is produced outside staticoperator.py (grep for cpp_handle assignments and __new__ on operators), and _with covers scalar, sum, product and dagger. The grep is not exhaustive for handles made in other ways.
- MPSSum.exact_sum: mps_site_arrays is (left, site, right) on v3 and python, so the cap of the sum of bond dimensions reads shape[2] correctly. By reading.
- ESR 053d4225: a constant replaced by _roundoff(chain), with no other change. By reading.
